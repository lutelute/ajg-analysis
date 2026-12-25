/* 除去時間の窓の図。K(kit.js)の後に読む。計算は classical.scan と同じ RK4 をその場で解く */
const SW=(()=>{
const NS='http://www.w3.org/2000/svg',R2=180/Math.PI,TAU=2*Math.PI;
const el=(t,a={},...c)=>{const n=document.createElement(t);for(const k in a)k==='style'?n.style.cssText=a[k]:k in n?n[k]=a[k]:n.setAttribute(k,a[k]);n.append(...c.filter(x=>x!=null));return n};
const sv=(t,a={},x)=>{const n=document.createElementNS(NS,t);for(const k in a)n.setAttribute(k,a[k]);if(x!=null)n.textContent=x;return n};
const f4=v=>v.toFixed(4);
/* 動揺方程式。戻り値 {t,d(行 = 時刻、列 = 発電機),slip(相差角が 2π 開いた時刻、除去から),max,kc(除去の番号)} */
function sim(N,tc,T,h=.005){const n=N.M.length,d=Float64Array.from(N.d0),w=new Float64Array(n),t=[0],D=[d.slice()];
 const acc=(S,d,w,o)=>{for(let i=0;i<n;i++){let p=S.P[i]-N.damp*N.M[i]*w[i];const K=S.K[i],L=S.L[i];for(let j=0;j<n;j++)if(j!==i){const a=d[i]-d[j];p-=K[j]*Math.cos(a)+L[j]*Math.sin(a)}o[i]=p/N.M[i]}};
 const k=[0,1,2,3].map(()=>[new Float64Array(n),new Float64Array(n)]),x=new Float64Array(n),y=new Float64Array(n);
 const step=(S,h)=>{const c=[0,h/2,h/2,h];for(let q=0;q<4;q++){for(let i=0;i<n;i++){x[i]=d[i]+(q?c[q]*k[q-1][0][i]:0);y[i]=w[i]+(q?c[q]*k[q-1][1][i]:0);k[q][0][i]=y[i]}acc(S,x,y,k[q][1])}
  for(let i=0;i<n;i++){d[i]+=h/6*(k[0][0][i]+2*k[1][0][i]+2*k[2][0][i]+k[3][0][i]);w[i]+=h/6*(k[0][1][i]+2*k[1][1][i]+2*k[2][1][i]+k[3][1][i])}};
 const m=Math.max(1,Math.ceil(tc/.001));for(let q=1;q<=m;q++){step(N.fault,tc/m);if(q%5===0||q===m){t.push(tc*q/m);D.push(d.slice())}}
 const kc=t.length-1;let slip=null,mx=0;const see=(at)=>{let a=-1e9,b=1e9;for(let i=0;i<n;i++){const z=d[i]-N.d0[i];if(z>a)a=z;if(z<b)b=z}if(slip===null)mx=Math.max(mx,a-b);if(a-b>=TAU&&slip===null)slip=at};
 const M=Math.round(T/h);see(0);for(let q=1;q<=M;q++){step(N.post,h);see(q*h);if(q%2===0){t.push(tc+q*h);D.push(d.slice())}}
 const Mt=N.M.reduce((a,b)=>a+b),rel=D.map(r=>{let c=0;for(let i=0;i<n;i++)c+=r[i]*N.M[i];c/=Mt;return r.map(v=>v-c)});
 return{t,d:rel,slip,max:mx*R2,kc,tc}}
/* 母線の電圧の大きさ */
function volt(N,s,i){const U=i<s.kc?N.Uf:N.Up,r=s.d[i],c=r.map(Math.cos),q=r.map(Math.sin);return U.map(u=>{if(!u)return 0;let a=0,b=0;for(let g=0;g<c.length;g++){const x=u[2*g],y=u[2*g+1];a+=x*c[g]-y*q[g];b+=x*q[g]+y*c[g]}return Math.hypot(a,b)})}
/* その除去時間について証明で言えること */
function proof(N,tc){for(const w of N.windows)if(tc>=w.from&&tc<=w.to)return{v:w.verdict,how:'この除去時間を含む区間ごと証明済み'};
 for(const p of N.points)if(Math.abs(p.tc-tc)<5e-7)return{v:p.verdict,how:`${p.tc.toFixed(6)} s の点で証明済み`};return null}
const VC={安定:'var(--good)',脱調:'var(--bad)'};
let uid=0;
function hatch(s){const id='h'+(++uid),df=sv('defs'),p=sv('pattern',{id,width:7,height:7,patternUnits:'userSpaceOnUse',patternTransform:'rotate(45)'});p.append(sv('rect',{width:7,height:7,style:'fill:var(--bad)'}),sv('rect',{width:2.2,height:7,style:'fill:var(--surface);opacity:.38'}));df.append(p);s.append(df);return`url(#${id})`}
function swing(box,N,o={}){box=typeof box==='string'?document.querySelector(box):box;box.classList.add('sw');
 const T=o.T||13,Q=new URLSearchParams(location.search);let tc=+(Q.get('tc')||o.tc||.135),now=0,play=false,S,last=0,speed=2;
 const verdict=el('div',{className:'sw-v'}),clock=el('div',{className:'sw-clock'}),netBox=el('div',{className:'sw-net'}),plot=el('div',{className:'sw-plot'}),band=el('div',{className:'sw-band'});
 const btn=el('button',{type:'button',className:'sw-play',onclick:()=>{if(now>=T-.02)now=0;run(!play)}},'再生');
 const pick=el('div',{className:'sw-pick',role:'group',ariaLabel:'除去時間を選ぶ'});
 for(const v of N.pick)pick.append(el('button',{type:'button',onclick(){set(v);now=0;run(!still())}},f4(v)+' s'));
 const range=el('input',{type:'range',min:N.range[0],max:N.range[1],step:.0001,ariaLabel:'除去時間(秒)',oninput(){set(+range.value);if(!play){now=S.slip!==null?Math.min(T,S.slip+tc):T;frame()}}});
 const time=el('input',{type:'range',min:0,max:T,step:.01,className:'sw-time',ariaLabel:'事故からの時刻(秒)',oninput(){run(false);now=+time.value;frame()}});
 box.append(el('div',{className:'sw-head'},verdict,clock),el('div',{className:'sw-two'},el('div',{},el('div',{className:'sw-cap'},'網と発電機の角(線と母線は、電圧が低い所ほど赤い)'),netBox),el('div',{},el('div',{className:'sw-cap'},'発電機の角(全体の慣性の中心からの差、度)'),plot,time)),el('div',{className:'sw-bar'},btn,pick),band);
 const still=()=>matchMedia('(prefers-reduced-motion:reduce)').matches;
 // 網
 const g=sv('svg',{viewBox:N.view.join(' '),role:'img','aria-label':'New England 39 母線の網(配置は模式)'});netBox.append(g);
 const ix=Object.fromEntries(N.buses.map((b,i)=>[b,i])),P=N.pos,lines=N.lines.map(([a,b])=>{const cut=N.trip.includes(a)&&N.trip.includes(b),l=sv('line',{x1:P[a][0],y1:P[a][1],x2:P[b][0],y2:P[b][1],'stroke-width':cut?2.2:3,'stroke-linecap':'round'});g.append(l);return{l,a:ix[a],b:ix[b],cut}});
 const dots=N.buses.map(b=>{if(N.gens.includes(b))return null;const c=sv('circle',{cx:P[b][0],cy:P[b][1],r:5.2,stroke:'var(--surface)','stroke-width':1.6});c.append(sv('title',{},`母線 ${b}`));g.append(c);return c});
 const F=P[N.fault_bus],bolt=sv('g',{});bolt.append(sv('path',{d:'M3 -13 L-6 2 L0 2 L-3 13 L7 -3 L1 -3 Z',transform:`translate(${F[0]} ${F[1]}) scale(1.25)`,style:'fill:var(--bad);stroke:var(--surface)','stroke-width':1.4}));
 const rot=N.gens.map(b=>{const G=sv('g',{transform:`translate(${P[b][0]} ${P[b][1]})`}),c=sv('circle',{r:16,'stroke-width':2.4}),n=sv('line',{x1:0,y1:0,x2:0,y2:-13,'stroke-width':3.2,'stroke-linecap':'round'});G.append(c,n,sv('circle',{r:2.4,style:'fill:var(--ink)'}));const right=P[b][0]>N.view[0]+N.view[2]*.86;G.append(sv('text',{x:right?-20:20,y:5,'text-anchor':right?'end':'start',class:'s'},String(b)));g.append(G);return{c,n}});
 g.append(bolt);
 // 波形
 let X,Y,cur,clip,dotsG=[];
 // 滑った時刻の角を並べ、いちばん大きいすき間で 2 組に分ける。少ないほうの組に印を付ける
 const group=at=>{const n=N.gens.length;if(at===null)return Array(n).fill(false);const q=[...S.d[at]].map((v,i)=>[v,i]).sort((a,b)=>a[0]-b[0]);let k=0,g=-1;for(let i=1;i<n;i++)if(q[i][0]-q[i-1][0]>g){g=q[i][0]-q[i-1][0];k=i}
  const low=k<=n/2,set=new Set((low?q.slice(0,k):q.slice(k)).map(v=>v[1]));return N.gens.map((_,i)=>set.has(i))};
 let odd=[];
 const draw=()=>{const w=plot.clientWidth;if(!w)return;const h=Math.max(250,Math.min(400,w*.62)),m={l:46,r:44,t:10,b:26},s=sv('svg',{height:h,viewBox:`0 0 ${w} ${h}`,role:'img','aria-label':'発電機の角の時間変化'});plot.textContent='';
  const lo=-180,hi=360;X=v=>m.l+v/T*(w-m.l-m.r);Y=v=>m.t+(hi-v)/(hi-lo)*(h-m.t-m.b);
  for(let v=lo;v<=hi;v+=90)s.append(sv('line',{x1:m.l,x2:w-m.r,y1:Y(v),y2:Y(v),stroke:'var(--line)','stroke-width':v===0?1.6:.8}),sv('text',{x:m.l-8,y:Y(v)+4,'text-anchor':'end'},String(v)));
  for(let v=0;v<=T;v+=2)s.append(sv('text',{x:X(v),y:h-6,'text-anchor':'middle'},v+(v===0?' 秒':'')));
  const id='c'+(++uid),df=sv('defs'),cp=sv('clipPath',{id}),cq=sv('clipPath',{id:id+'q'});clip=sv('rect',{x:0,y:m.t,width:0,height:h-m.t-m.b});cp.append(clip);cq.append(sv('rect',{x:m.l,y:m.t,width:w-m.l-m.r,height:h-m.t-m.b}));df.append(cp,cq);s.append(df);
  const ghost=sv('g',{'clip-path':`url(#${id}q)`,opacity:.2}),G=sv('g',{'clip-path':`url(#${id})`}),end=S.d[S.d.length-1];odd=group(S.slip===null?null:S.t.findIndex(v=>v>=S.slip+S.tc));
  N.gens.forEach((b,i)=>{let d='';for(let q=0;q<S.t.length;q+=1){const v=Math.max(-900,Math.min(900,S.d[q][i]*R2));d+=(q?'L':'M')+X(S.t[q]).toFixed(1)+' '+Y(v).toFixed(1)}
   const a={d,fill:'none','stroke-width':odd[i]?2.8:1.6,style:`stroke:${odd[i]?'var(--bad)':'var(--sub)'}`,'stroke-linejoin':'round'};ghost.append(sv('path',a));G.append(sv('path',a))});
  s.append(ghost,G);cur=sv('line',{y1:m.t,y2:h-m.b,stroke:'var(--ink)','stroke-width':1.2});s.append(cur);
  if(S.slip!==null){const x=X(S.slip+S.tc);if(x<w-m.r)s.append(sv('line',{x1:x,x2:x,y1:m.t,y2:h-m.b,style:'stroke:var(--bad)','stroke-dasharray':'4 4'}),sv('text',{x:x-6,y:h-m.b-8,'text-anchor':'end',class:'s'},'360° 開く'))}
  if(S.slip===null){const e=N.gens.map((b,i)=>[b,end[i]*R2]).sort((a,b)=>b[1]-a[1]);s.append(sv('text',{x:w-m.r+6,y:Y(e[0][1])+4,class:'s'},String(e[0][0])),sv('text',{x:w-m.r+6,y:Y(e[e.length-1][1])+10,class:'s'},String(e[e.length-1][0])))}
  else{const L=N.gens.filter((_,i)=>odd[i]);s.append(sv('text',{x:w-m.r,y:m.t+16,'text-anchor':'end',class:'s'},`母線 ${L.join('・')} の ${L.length} 機と残り ${N.gens.length-L.length} 機の間で滑る`))}
  plot.append(s)};
 // 除去時間の帯
 let hand;
 const drawBand=()=>{const w=band.clientWidth;if(!w)return;band.textContent='';const h=100,m={l:10,r:10},s=sv('svg',{height:h,viewBox:`0 0 ${w} ${h}`,role:'img','aria-label':'除去時間ごとの判定'}),[a,b]=N.range,x=v=>m.l+(v-a)/(b-a)*(w-m.l-m.r),ha=hatch(s);
  const E=[a,...N.edges,b];let v='安定';for(let i=0;i<E.length-1;i++){s.append(sv('rect',{x:x(E[i]),y:40,width:Math.max(1,x(E[i+1])-x(E[i])-1.5),height:26,rx:3,style:`fill:${VC[v]};opacity:.22`}));const c=(x(E[i])+x(E[i+1]))/2,W=x(E[i+1])-x(E[i]);if(W>60)s.append(sv('text',{x:c,y:33,'text-anchor':'middle',class:'s'},v));v=v==='安定'?'脱調':'安定'}
  for(const q of N.windows)s.append(sv('rect',{x:x(q.from),y:40,width:Math.max(1.5,x(q.to)-x(q.from)),height:26,rx:3,fill:q.verdict==='脱調'?ha:'var(--good)'}));
  for(const q of N.points)if(q.tc>=a&&q.tc<=b)s.append(sv('circle',{cx:x(q.tc),cy:53,r:4.6,style:`fill:${VC[q.verdict]};stroke:var(--surface);stroke-width:1.6`}));
  if(N.edges.length>2&&w>640){let g=1;for(let i=1;i+1<N.edges.length;i+=2)if(N.edges[i+1]-N.edges[i]>N.edges[g+1]-N.edges[g])g=i;const c=x((N.edges[g]+N.edges[g+1])/2);s.append(sv('line',{x1:c,x2:c,y1:17,y2:38,stroke:'var(--sub)'}),sv('text',{x:c,y:12,'text-anchor':'middle',class:'s'},`また安定になる帯(幅 ${((N.edges[g+1]-N.edges[g])*1e3).toFixed(2)} ms)`))}
  for(let q=Math.ceil(a*200)/200;q<=b+1e-9;q+=.005)s.append(sv('text',{x:x(q),y:h-4,'text-anchor':q-a<1e-6?'start':b-q<1e-6?'end':'middle'},q.toFixed(3)+(b-q<1e-6?' s':'')));
  hand=sv('path',{d:'M0 70 L-7 82 L7 82 Z',style:'fill:var(--ink)'});const l=sv('line',{x1:0,x2:0,y1:36,y2:72,style:'stroke:var(--ink)','stroke-width':2});const G=sv('g',{});G.append(l,hand);s.append(G);hand=v=>G.setAttribute('transform',`translate(${x(v)} 0)`);hand(tc);
  range.style.cssText=`left:${m.l-8}px;width:${w-m.l-m.r+16}px`;band.append(s,range,el('div',{className:'sw-key'},...[['c','安定','var(--good)'],['c','脱調','var(--bad)']].map(([k,n,c])=>el('span',{},el('i',{style:`background:${c}`,className:k}),n+'(点で証明)')),el('span',{},el('i',{className:'r',style:'background:repeating-linear-gradient(135deg,var(--bad) 0 4px,color-mix(in oklab,var(--bad) 60%,var(--surface)) 4px 6px)'}),'脱調(区間を丸ごと証明)'),el('span',{},el('i',{className:'r',style:'background:var(--good);opacity:.3'}),'薄い色は模擬の判定')))};
 const frame=()=>{const t=Math.min(T,now);let i=S.t.findIndex(v=>v>=t);if(i<0)i=S.t.length-1;const V=volt(N,S,i),mix=v=>`color-mix(in oklab,var(--bad) ${Math.round(100*Math.max(0,Math.min(1,(.95-v)/.75)))}%,var(--netline))`;
  lines.forEach(q=>{if(q.cut&&i>=S.kc&&i>0){q.l.setAttribute('stroke-dasharray','2 6');q.l.style.stroke='var(--sub)'}else{q.l.removeAttribute('stroke-dasharray');q.l.style.stroke=mix(Math.min(V[q.a],V[q.b]))}});
  dots.forEach((c,k)=>{if(c)c.style.fill=mix(V[k])});
  const past=S.slip!==null&&t>=S.slip+S.tc-.35;S.d[i].forEach((a,k)=>{const out=past&&odd[k];rot[k].n.setAttribute('transform',`rotate(${(a*R2).toFixed(1)})`);rot[k].n.style.stroke=out?'var(--bad)':'var(--ink)';rot[k].c.style.cssText=`fill:var(--surface);stroke:${out?'var(--bad)':'var(--sub)'}`});
  bolt.style.visibility=i<S.kc?'visible':'hidden';clip&&clip.setAttribute('width',X(t));cur&&(cur.setAttribute('x1',X(t)),cur.setAttribute('x2',X(t)));time.value=t;
  clock.textContent=t<S.tc?`${t.toFixed(3)} 秒 事故中`:`${t.toFixed(2)} 秒 ${S.slip!==null&&t>=S.slip+S.tc?'脱調した後':'除去の後'}`};
 const set=v=>{tc=Math.max(N.range[0],Math.min(N.range[1],v));S=sim(N,tc,T);range.value=tc;const p=proof(N,tc),v2=S.slip===null?'安定':'脱調';verdict.textContent='';
  verdict.append(el('b',{},`除去 ${f4(tc)} 秒`),el('span',{className:'sw-chip '+(v2==='安定'?'ok':'ng')},(v2==='安定'?'○ ':'✕ ')+v2),el('small',{},p?p.how:`模擬の判定(${T} 秒まで)`));
  [...pick.children].forEach((b,i)=>b.ariaPressed=String(Math.abs(N.pick[i]-tc)<5e-5));draw();hand&&hand(tc);frame()};
 const run=v=>{play=v;btn.textContent=v?'止める':'再生';if(v){last=performance.now();requestAnimationFrame(tick)}};
 const tick=n=>{if(!play)return;now+=(n-last)/1000*(now<S.tc+.25?.25:speed);last=n;if(now>=T){now=T;frame();run(false);return}frame();requestAnimationFrame(tick)};
 set(tc);let W=0;new ResizeObserver(()=>{if(box.clientWidth!==W){W=box.clientWidth;draw();drawBand();frame()}}).observe(box);drawBand();
 if(Q.has('t')||still()){now=+(Q.get('t')||T);frame()}else run(true);return{set,run}}
/* 事故ごとの窓: 横軸は、最初に脱調する除去時間からの差(ms) */
function windowsMap(box,o){const hold=typeof box==='string'?document.querySelector(box):box,f={plot:el('div',{className:'k-plot'}),tip:el('div',{className:'k-tip'})};hold.className='k';
 hold.append(el('figcaption',{},o.title),el('div',{className:'cap'},o.cap),el('div',{className:'k-bar'},el('div',{className:'k-leg'},el('span',{},el('i',{className:'d',style:'--c:var(--good);border-radius:2px;opacity:.38'}),'安定(模擬)'),el('span',{},el('i',{className:'d',style:'--c:var(--bad);border-radius:2px;opacity:.38'}),'脱調(模擬)'),el('span',{},el('i',{className:'d',style:'--c:var(--bad);border-radius:2px'}),'脱調(区間を丸ごと証明、斜線)'),el('span',{},el('i',{className:'d',style:'--c:var(--before)'}),'前: 二分探索が返した CCT'),el('span',{},el('i',{style:'--c:var(--ink);width:3px;height:14px'}),'後: 見つけた中で最初の境(両側の点を証明)'))),f.plot);
 const draw=()=>{const w=f.plot.clientWidth;if(!w)return;f.plot.textContent='';const R=o.rows,rh=36,narrow=w<620,m={l:narrow?134:150,r:narrow?14:96,t:4,b:40},h=R.length*rh+m.t+m.b,a=-5.5,b=15,X=v=>m.l+(v-a)/(b-a)*(w-m.l-m.r),s=sv('svg',{height:h,viewBox:`0 0 ${w} ${h}`,role:'img','aria-label':o.title}),ha=hatch(s);
  for(let v=-5;v<=15;v+=5)s.append(sv('line',{x1:X(v),x2:X(v),y1:m.t,y2:h-m.b+4,stroke:'var(--line)'}),sv('text',{x:X(v),y:h-22,'text-anchor':'middle'},(v>0?'+':'')+v));s.append(sv('text',{x:X(5),y:h-4,'text-anchor':'middle'},'見つけた中で最初の境からの差(ms)'));
  R.forEach((r,i)=>{const y=m.t+i*rh,z=v=>(v-r.edges[0])*1e3,E=[r.edges[0]+a/1e3,...r.edges,r.edges[0]+b/1e3];let v='安定';s.append(sv('text',{x:0,y:y+22,class:'s'},r.name));
   for(let k=0;k<E.length-1;k++){const x1=X(z(E[k])),x2=X(z(E[k+1]));s.append(sv('rect',{x:x1,y:y+7,width:Math.max(1.6,x2-x1-1),height:20,rx:2,style:`fill:${v==='脱調'?'var(--bad)':'var(--good)'};opacity:.38`}));v=v==='安定'?'脱調':'安定'}
   for(const[p,q]of r.proven||[]){const x1=X(Math.max(a,z(p))),x2=X(Math.min(b,z(q)));if(x2>x1)s.append(sv('rect',{x:x1,y:y+7,width:Math.max(1.2,x2-x1),height:20,fill:ha}))}
   s.append(sv('line',{x1:X(0),x2:X(0),y1:y+2,y2:y+32,style:'stroke:var(--ink)','stroke-width':3}));
   const d=z(r.bisect);s.append(sv('circle',{cx:X(d),cy:y+17,r:7,style:'fill:var(--before);stroke:var(--surface);stroke-width:2.4'}));
   if(!narrow)s.append(sv('text',{x:w,y:y+22,'text-anchor':'end',class:'s'},(d>0?'+':'−')+Math.abs(d).toFixed(1)+' ms'));
   const hit=sv('rect',{x:0,y,width:w,height:rh,fill:'transparent',tabindex:0});hit.onpointermove=hit.onfocus=()=>{f.tip.textContent='';f.tip.append(el('div',{},el('b',{},r.name)),el('div',{},`見つけた中で最初の境 ${r.edges[0].toFixed(6)} s`),el('div',{},`境の数 ${r.edges.length}`),el('div',{},`二分探索 ${r.bisect.toFixed(4)} s(境より ${Math.abs(d).toFixed(1)} ms ${d>0?'長い':'短い'})`));f.tip.style.cssText=`visibility:visible;left:${Math.min(w-230,X(d)+14)}px;top:${Math.max(0,y-70)}px`};hit.onpointerleave=hit.onblur=()=>f.tip.style.visibility='hidden';s.append(hit)});
  f.plot.append(s,f.tip)};let W=0;new ResizeObserver(()=>{if(f.plot.clientWidth!==W){W=f.plot.clientWidth;draw()}}).observe(f.plot);
 hold.append(el('details',{},el('summary',{},'表で見る'),el('div',{className:'scroll'},el('table',{},el('tr',{},...['事故','境(s)','二分探索(s)','外れ(ms)'].map(t=>el('th',{},t))),...o.rows.map(r=>el('tr',{},el('td',{},r.name),el('td',{},r.edges.map(e=>e.toFixed(5)).join(' / ')),el('td',{},r.bisect.toFixed(4)),el('td',{},((r.bisect-r.edges[0])*1e3).toFixed(1))))))))}
/* 0〜0.6 s を覆った証明 */
function coverMap(box,o){const hold=typeof box==='string'?document.querySelector(box):box;if(!o){hold.remove();return}const plot=el('div',{className:'k-plot'}),pub=o.rows.some(r=>r.pub!=null),top=o.max,thin=!!o.thin;hold.className='k';
 const leg=(c,t,bar)=>el('span',{},el('i',bar?{style:`--c:${c};width:3px;height:14px`}:{className:'d',style:`--c:${c};border-radius:2px`}),t);
 hold.append(el('figcaption',{},o.title),el('div',{className:'cap'},o.cap),el('div',{className:'k-bar'},el('div',{className:'k-leg'},leg('var(--good)','全部安定と証明'),leg('var(--bad)','全部脱調と証明(斜線)'),...(pub?[leg('var(--ref)','公表の CCT',1)]:[]))),plot);
 const draw=()=>{const w=plot.clientWidth;if(!w)return;plot.textContent='';const R=o.rows,rh=thin?15:32,bh=thin?10:18,y0=thin?2:6,m={l:thin?116:112,r:thin?64:92,t:4,b:40},h=R.length*rh+m.t+m.b,X=v=>m.l+v/top*(w-m.l-m.r),s=sv('svg',{height:h,viewBox:`0 0 ${w} ${h}`,role:'img','aria-label':o.title}),ha=hatch(s),fs=thin?'font-size:11px':'';
  for(let v=0;v<=top+1e-4;v+=w<560?.2:.1)s.append(sv('line',{x1:X(v),x2:X(v),y1:m.t,y2:h-m.b+4,stroke:'var(--line)'}),sv('text',{x:X(v),y:h-22,'text-anchor':'middle'},v.toFixed(1)));s.append(sv('text',{x:X(top/2),y:h-4,'text-anchor':'middle'},'除去時間(秒)'));
  R.forEach((r,i)=>{const y=m.t+i*rh,g=sv('g',{});g.append(sv('title',{},`${r.name}: ${r.stable.toFixed(6)} 秒まで安定、${r.slip.toFixed(6)} 秒から脱調`),sv('text',{x:0,y:y+(thin?11:20),class:'s',style:fs},r.name),...r.runs.map(([v,a,b])=>sv('rect',{x:X(a),y:y+y0,width:Math.max(.6,X(b)-X(a)-(b<top?1:0)),height:bh,rx:thin?1:2,fill:v===1?'var(--good)':ha})),...(r.pub!=null?[sv('line',{x1:X(r.pub),x2:X(r.pub),y1:y+1,y2:y+29,style:'stroke:var(--ref)','stroke-width':3})]:[]),sv('text',{x:w,y:y+(thin?11:20),'text-anchor':'end',style:fs},thin?`${r.stable.toFixed(4)} s`:`間 ${((r.slip-r.stable)*1e6).toFixed(0)} µs`));s.append(g)});plot.append(s)};
 let W=0;new ResizeObserver(()=>{if(plot.clientWidth!==W){W=plot.clientWidth;draw()}}).observe(plot);
 hold.append(el('details',{},el('summary',{},'表で見る'),el('div',{className:'scroll'},el('table',{},el('tr',{},...['事故','ここまで安定(s)','ここから脱調(s)',...(pub?['公表の CCT(s)']:[]),'未決の合計(µs)','区間の数'].map(t=>el('th',{},t))),...o.rows.map(r=>el('tr',{},el('td',{},r.name),el('td',{},r.stable.toFixed(6)),el('td',{},r.slip.toFixed(6)),...(pub?[el('td',{},r.pub.toFixed(3))]:[]),el('td',{},r.open_us.toFixed(0)),el('td',{},String(r.cells))))))))}
return{sim,volt,proof,swing,windowsMap,coverMap}})();
if(typeof module!=='undefined')module.exports=SW;
