/* kaizen-1225 の共通の図。依存なし。<script> に写して使う。使い方は gallery.html のソース */
const K=(()=>{
const NS='http://www.w3.org/2000/svg',C={before:'var(--before)',after:'var(--after)',ref:'var(--ref)',limit:'var(--sub)'},NAME={before:'前',after:'後',ref:'確かめ',limit:'限度'};
const el=(t,a={},...c)=>{const n=document.createElement(t);for(const k in a)k==='style'?n.style.cssText=a[k]:k in n&&k!=='list'?n[k]=a[k]:n.setAttribute(k,a[k]);n.append(...c.filter(x=>x!=null));return n};
const sv=(t,a={},x)=>{const n=document.createElementNS(NS,t);for(const k in a)n.setAttribute(k,a[k]);if(x!=null)n.textContent=x;return n};
const get=t=>typeof t==='string'?document.querySelector(t):t;
const ok=v=>typeof v==='number'&&isFinite(v);
const fmt=(v,u='')=>!ok(v)?'—':(Math.abs(v)>=1000?Math.round(v).toLocaleString('ja-JP'):String(+v.toPrecision(Math.abs(v)<100?3:4)))+u;
const ticks=(a,b,n=5)=>{if(a===b)b=a+1;const r=(b-a)/n,p=10**Math.floor(Math.log10(r)),s=[1,2,2.5,5,10].find(k=>k*p>=r)*p,o=[];for(let v=Math.ceil(a/s-1e-9)*s;v<=b+s*1e-9;v+=s)o.push(+v.toPrecision(12));return o};
const ext=a=>{let lo=Infinity,hi=-Infinity;for(const v of a)if(ok(v)){if(v<lo)lo=v;if(v>hi)hi=v}return lo>hi?[0,1]:[lo,hi]};
function frame(t,o){const box=get(t);box.className='k';box.textContent='';
 const bar=el('div',{className:'k-bar'}),plot=el('div',{className:'k-plot'}),tip=el('div',{className:'k-tip'});
 box.append(el('figcaption',{textContent:o.title||''}));if(o.cap)box.append(el('div',{className:'cap',textContent:o.cap}));box.append(bar,plot);
 const leg=(items,dot)=>bar.append(el('div',{className:'k-leg'},...items.map(([n,c])=>el('span',{},el('i',{className:dot?'d':'',style:'--c:'+c}),n))));
 const seg=(opts,on,cb)=>{const s=el('div',{className:'k-seg'});opts.forEach(([v,n])=>s.append(el('button',{type:'button',textContent:n,ariaPressed:String(v===on),onclick(){[...s.children].forEach(b=>b.ariaPressed=String(b===this));cb(v)}})));bar.append(s);return s};
 const show=(x,y,head,rows)=>{tip.textContent='';if(head)tip.append(el('div',{},el('span',{textContent:head})));rows.forEach(([v,n,c])=>tip.append(el('div',{},c?el('i',{style:'--c:'+c}):'',el('b',{textContent:v}),el('span',{textContent:n}))));tip.style.visibility='visible';
  const w=plot.clientWidth;tip.style.left=Math.max(0,x+14+tip.offsetWidth>w?x-14-tip.offsetWidth:x+14)+'px';tip.style.top=Math.max(0,y-tip.offsetHeight-8)+'px'};
 const hide=()=>tip.style.visibility='hidden';
 const table=(head,rows)=>{if(rows.length>400)rows=rows.slice(0,400);const d=el('details',{},el('summary',{textContent:'表で見る'}));d.addEventListener('toggle',()=>{if(d.children.length<2)d.append(el('div',{className:'scroll'},el('table',{},el('tr',{},...head.map(h=>el('th',{textContent:h}))),...rows.map(r=>el('tr',{},...r.map(v=>el('td',{textContent:typeof v==='number'?fmt(v):v??'—'})))))))});box.append(d)};
 const live=draw=>{let w=0;const run=()=>{w=plot.clientWidth;if(w){plot.textContent='';draw(w);plot.append(tip);hide()}};new ResizeObserver(()=>plot.clientWidth!==w&&run()).observe(plot);run();return run};
 return{box,bar,plot,leg,seg,show,hide,table,live}}
function axes(s,X,Y,m,w,h,o){for(const v of Y.t){s.append(sv('line',{x1:m.l,x2:w-m.r,y1:Y(v),y2:Y(v),stroke:'var(--line)'}),sv('text',{x:m.l-8,y:Y(v)+4,'text-anchor':'end'},fmt(v)))}
 for(const v of X.t)s.append(sv('text',{x:X(v),y:h-m.b+20,'text-anchor':'middle'},o.xt?o.xt(v):fmt(v)));
 if(o.y)s.append(sv('text',{x:0,y:13},o.y));if(o.x)s.append(sv('text',{x:w-m.r,y:h-2,'text-anchor':'end'},o.x))}
const scale=(d,r,n)=>{const f=v=>r[0]+(v-d[0])/(d[1]-d[0]||1)*(r[1]-r[0]);f.t=ticks(d[0],d[1],n);f.inv=p=>d[0]+(p-r[0])/(r[1]-r[0])*(d[1]-d[0]);return f};
const roleC=s=>s.color||C[s.role]||C.ref,roleN=s=>s.name||NAME[s.role];
const views=[['both','重ねる'],['before','前'],['after','後']],vis=(r,v)=>v==='both'||r!==(v==='before'?'after':'before');
/* 線: {x:[],series:[{role,name,y:[],lo:[],hi:[]}],x軸名 xl,y軸名 yl,unit,zero,play} */
function lines(t,o){const f=frame(t,o),S=o.series;let v='both',k=1;f.leg(S.map(s=>[roleN(s),roleC(s)]));
 let run;if(S.some(s=>s.role==='before')&&S.some(s=>s.role==='after'))f.seg(views,v,x=>{v=x;run()});
 run=f.live(w=>{const h=o.h||300,m={l:54,r:18,t:24,b:o.xl?42:28},all=S.flatMap(s=>[...s.y,...(s.lo||[]),...(s.hi||[])]);let[a,b]=ext(all);if(o.zero)a=Math.min(0,a);if(o.ylim)[a,b]=o.ylim;else{const p=(b-a||1)*.06;if(!(o.zero&&a===0))a-=p;b+=p}
  const X=scale(ext(o.x),[m.l,w-m.r],w<480?4:7),Y=scale([a,b],[h-m.b,m.t],5),s=sv('svg',{height:h,viewBox:`0 0 ${w} ${h}`,role:'img','aria-label':o.title||''});axes(s,X,Y,m,w,h,{x:o.xl,y:o.yl,xt:o.xt});
  const N=Math.max(2,Math.ceil(o.x.length*k)),path=y=>{let d='',pen=0;for(let i=0;i<N;i++){if(!ok(y[i])){pen=0;continue}d+=(pen?'L':'M')+X(o.x[i]).toFixed(1)+' '+Y(y[i]).toFixed(1);pen=1}return d};
  for(const q of S)if(vis(q.role,v)){if(q.lo&&q.hi){let d='';for(let i=0;i<N;i++)d+=(i?'L':'M')+X(o.x[i])+' '+Y(q.hi[i]);for(let i=N-1;i>=0;i--)d+='L'+X(o.x[i])+' '+Y(q.lo[i]);s.append(sv('path',{d:d+'Z',fill:roleC(q),opacity:.16}))}
   s.append(sv('path',{d:path(q.y),fill:'none',stroke:roleC(q),'stroke-width':q.role==='limit'?1.5:q.role==='after'?2.6:2,'stroke-dasharray':q.role==='limit'?'6 4':'none','stroke-linejoin':'round'}))}
  const cur=sv('line',{y1:m.t,y2:h-m.b,stroke:'var(--sub)',visibility:'hidden'});s.append(cur);f.plot.append(s);
  s.onpointermove=e=>{const x=X.inv((e.clientX-s.getBoundingClientRect().left));let i=0;o.x.forEach((q,j)=>{if(Math.abs(q-x)<Math.abs(o.x[i]-x))i=j});const px=X(o.x[i]);cur.setAttribute('x1',px);cur.setAttribute('x2',px);cur.setAttribute('visibility','visible');f.show(px,m.t+70,(o.xt?o.xt(o.x[i]):fmt(o.x[i]))+(o.xl?' '+o.xl:''),S.filter(q=>vis(q.role,v)).map(q=>[fmt(q.y[i],o.unit),roleN(q),roleC(q)]))};s.onpointerleave=()=>{f.hide();cur.setAttribute('visibility','hidden')}});
 if(o.play){const b=el('button',{type:'button',textContent:'再生'});b.onclick=()=>{if(matchMedia('(prefers-reduced-motion:reduce)').matches)return;const t0=performance.now(),T=o.play===true?4000:o.play;const go=n=>{k=Math.min(1,(n-t0)/T);run();if(k<1)requestAnimationFrame(go)};requestAnimationFrame(go)};f.bar.append(el('div',{className:'k-seg',style:'margin-left:0'},b))}
 f.table([o.xl||'x',...S.map(roleN)],o.x.map((x,i)=>[o.xt?o.xt(x):x,...S.map(s=>s.y[i])]));return f}
/* 前後の点: {rows:[{name,before,after,ref}],unit,better:'low'|'high',log} */
function dumbbell(t,o){const f=frame(t,o);f.leg([['前',C.before],['後',C.after],...(o.rows.some(r=>ok(r.ref))?[[o.refName||'確かめ',C.ref]]:[])],1);
 f.live(w=>{const R=o.rows,rh=34,lw=Math.min(w*.38,240),m={t:6,b:28},h=R.length*rh+m.t+m.b,L=v=>o.log?Math.log10(v):v,vs=R.flatMap(r=>[r.before,r.after,r.ref]).filter(v=>ok(v)&&(!o.log||v>0)).map(L);let[a,b]=ext(vs);if(!o.log&&a>0&&!o.nozero)a=0;
  const X=scale([a,b],[lw+10,w-(w<480?122:132)],w<480?3:6),s=sv('svg',{height:h,viewBox:`0 0 ${w} ${h}`,role:'img','aria-label':o.title||''});
  for(const v of X.t)s.append(sv('line',{x1:X(v),x2:X(v),y1:m.t,y2:h-m.b,stroke:'var(--line)'}),sv('text',{x:X(v),y:h-8,'text-anchor':'middle'},o.log?fmt(10**v):fmt(v)));
  R.forEach((r,i)=>{const y=m.t+i*rh+rh/2,g=sv('g',{tabindex:0}),good=ok(r.before)&&ok(r.after)&&r.after!==r.before&&o.better?(r.after<r.before)===(o.better==='low'):null;g.append(sv('rect',{x:0,y:y-rh/2,width:w,height:rh,fill:'transparent'}));
   const n=sv('text',{x:0,y:y+5,class:'s'},r.name);g.append(n);
   if(ok(r.before)&&ok(r.after))g.append(sv('line',{x1:X(L(r.before)),x2:X(L(r.after)),y1:y,y2:y,stroke:C.after,'stroke-width':3,opacity:.45}));
   for(const q of['ref','before','after'])if(ok(r[q]))g.append(sv('circle',{cx:X(L(r[q])),cy:y,r:q==='ref'?5:7,fill:C[q],stroke:'var(--page)','stroke-width':2}));
   const e=ok(r.after)?r.after:r.before,tv=sv('text',{x:w,y:y+5,'text-anchor':'end'},fmt(r.before,ok(r.after)?'':o.unit)+(ok(r.after)?' → ':''));if(ok(r.after)){const z=sv('tspan',{'font-weight':700},fmt(r.after,o.unit));z.style.fill='var(--ink)';tv.append(z)}g.append(tv);
   g.onpointermove=g.onfocus=()=>f.show(X(L(e)),y,r.name,[['before','前'],['after','後'],['ref',o.refName||'確かめ']].filter(([q])=>ok(r[q])).map(([q,z])=>[fmt(r[q],o.unit),z,C[q]]).concat(good===null?[]:[[good?'良くなった':'悪くなった','']]));g.onpointerleave=g.onblur=f.hide;s.append(g);
   requestAnimationFrame(()=>{let tx=r.name;while(n.getComputedTextLength()>lw&&tx.length>2)n.textContent=(tx=tx.slice(0,-1))+'…'})});f.plot.append(s)});
 f.table(['項目','前','後',o.refName||'確かめ'],o.rows.map(r=>[r.name,r.before,r.after,r.ref]));return f}
/* 升目: {rows:[],cols:[],before:[[]],after:[[]],max,unit,yl,xl} 値が大きいほど濃い。null は「データ無し」 */
function grid(t,o){const f=frame(t,o),mx=o.max??ext([...o.before,...o.after].flat())[1];let v='after',run;f.bar.append(el('div',{className:'k-leg'},el('span',{textContent:'0'}),el('span',{style:'width:120px;height:10px;border-radius:5px;background:linear-gradient(90deg,color-mix(in oklab,var(--ref) 8%,var(--surface)),var(--ref))'}),el('span',{textContent:fmt(mx,o.unit)}),el('span',{},el('i',{className:'d',style:'--c:transparent;border:1px dashed var(--sub);border-radius:2px'}),'データ無し')));
 f.seg(views.slice(1),v,x=>{v=x;run()});
 run=f.live(w=>{const lw=o.lw||Math.min(130,w*.26),n=o.cols.length,cw=(w-lw)/n,ch=o.ch||Math.max(18,Math.min(26,cw)),h=o.rows.length*ch+26,s=sv('svg',{height:h,viewBox:`0 0 ${w} ${h}`,role:'img','aria-label':o.title||''}),D=o[v],gap=cw>5?2:cw>2.5?.6:0;
  o.rows.forEach((r,i)=>{if(ch>=14||i%2===0)s.append(sv('text',{x:0,y:i*ch+ch/2+4},r));D[i].forEach((q,j)=>s.append(sv('rect',{x:lw+j*cw,y:i*ch,width:Math.max(.5,cw-gap),height:ch-2,rx:cw>8?2:0,...(ok(q)?{style:`fill:color-mix(in oklab,var(--ref) ${Math.round(8+92*Math.min(1,q/mx))}%,var(--surface))`}:{fill:'none',stroke:'var(--sub)','stroke-dasharray':'2 2','stroke-width':.6})})))});
  const st=Math.ceil(n/(w<500?4:9));o.cols.forEach((c,j)=>{if(j%st===0)s.append(sv('text',{x:lw+j*cw,y:h-6},c))});f.plot.append(s);
  s.onpointermove=e=>{const b=s.getBoundingClientRect(),j=Math.floor((e.clientX-b.left-lw)/cw),i=Math.floor((e.clientY-b.top)/ch);if(j<0||j>=n||i<0||i>=o.rows.length)return f.hide();f.show(lw+j*cw,i*ch,o.rows[i]+' '+o.cols[j],[[fmt(o.before[i][j],o.unit),'前',C.before],[fmt(o.after[i][j],o.unit),'後',C.after]])};s.onpointerleave=f.hide});
 f.table(['行','列','前','後'],o.rows.flatMap((r,i)=>o.cols.map((c,j)=>[r,c,o.before[i][j],o.after[i][j]])));return f}
/* 散布: {before:[[x,y]],after:[[x,y]],xl,yl,diag:true,names:[]} */
function scatter(t,o){const f=frame(t,o);let v='both',run;f.leg([['前',C.before],['後',C.after]],1);f.seg(views,v,x=>{v=x;run()});
 run=f.live(w=>{const h=o.h||Math.min(w,420),m={l:54,r:14,t:24,b:42},P=[...o.before,...o.after],ex=ext(P.map(p=>p[0])),ey=ext(P.map(p=>p[1])),d=o.diag?ext([...ex,...ey]):0,X=scale(d||ex,[m.l,w-m.r],w<480?4:6),Y=scale(d||ey,[h-m.b,m.t],5),s=sv('svg',{height:h,viewBox:`0 0 ${w} ${h}`,role:'img','aria-label':o.title||''});axes(s,X,Y,m,w,h,{x:o.xl,y:o.yl});
  if(o.diag)s.append(sv('line',{x1:X(d[0]),y1:Y(d[0]),x2:X(d[1]),y2:Y(d[1]),stroke:'var(--sub)','stroke-dasharray':'6 4','stroke-width':1.5}));const r=P.length>800?2:P.length>200?3:4.5;
  for(const q of['before','after'])if(vis(q,v))for(const p of o[q])s.append(sv('circle',{cx:X(p[0]),cy:Y(p[1]),r,fill:C[q],opacity:P.length>200?.55:.9}));f.plot.append(s);
  s.onpointermove=e=>{const b=s.getBoundingClientRect(),x=e.clientX-b.left,y=e.clientY-b.top;let best=null,bd=900;for(const q of['before','after'])if(vis(q,v))o[q].forEach((p,i)=>{const z=(X(p[0])-x)**2+(Y(p[1])-y)**2;if(z<bd){bd=z;best=[q,p,i]}});best?f.show(X(best[1][0]),Y(best[1][1]),(o.names?.[best[2]]||'')+' '+NAME[best[0]],[[fmt(best[1][0]),o.xl||'x'],[fmt(best[1][1]),o.yl||'y']]):f.hide()};s.onpointerleave=f.hide});
 f.table(['','前後',o.xl||'x',o.yl||'y'],['before','after'].flatMap(q=>o[q].map((p,i)=>[o.names?.[i]||String(i+1),NAME[q],...p])));return f}
/* 分布: {before:[],after:[],bins:30,xl,unit} 同じ区切りで上下に向かい合わせる */
function dist(t,o){const f=frame(t,o),[a,b]=o.range||ext([...o.before,...o.after]),n=o.bins||30,cnt=v=>{const c=Array(n).fill(0);v.forEach(q=>{if(ok(q))c[Math.max(0,Math.min(n-1,Math.floor((q-a)/(b-a||1)*n)))]++});return c.map(q=>q/v.length*100)},B=cnt(o.before),A=cnt(o.after),mx=Math.max(...A,...B),med=v=>{const s=v.filter(ok).sort((p,q)=>p-q);return s[s.length>>1]};f.leg([['前',C.before],['後',C.after]],1);
 f.live(w=>{const h=300,mid=h/2-8,m=8,X=scale([a,b],[m,w-m],w<480?4:7),bw=(w-2*m)/n,s=sv('svg',{height:h,viewBox:`0 0 ${w} ${h}`,role:'img','aria-label':o.title||''});
  [[A,-1,'after',o.after],[B,1,'before',o.before]].forEach(([c,d,q,raw])=>{c.forEach((p,i)=>{const z=p/mx*(mid-22);s.append(sv('rect',{x:m+i*bw+1,y:d<0?mid-z:mid+2,width:Math.max(1,bw-2),height:z,rx:Math.min(3,z/2),fill:C[q]}))});const M=med(raw);s.append(sv('line',{x1:X(M),x2:X(M),y1:d<0?12:mid+2,y2:d<0?mid:h-30,stroke:'var(--ink)','stroke-width':1.5}),sv('text',{x:X(M)+(X(M)>w*.7?-6:6),y:d<0?20:h-34,'text-anchor':X(M)>w*.7?'end':'start',class:'s'},NAME[q]+'の中央値 '+fmt(M,o.unit)))});
  for(const v of X.t)s.append(sv('text',{x:X(v),y:h-10,'text-anchor':'middle'},fmt(v)));if(o.xl)s.append(sv('text',{x:w-m,y:h+6,'text-anchor':'end'},o.xl));f.plot.append(s);
  s.onpointermove=e=>{const i=Math.floor((e.clientX-s.getBoundingClientRect().left-m)/bw);if(i<0||i>=n)return f.hide();const z=(b-a)/n;f.show(m+i*bw,60,fmt(a+i*z)+' 〜 '+fmt(a+(i+1)*z,o.unit),[[fmt(A[i],'%'),'後',C.after],[fmt(B[i],'%'),'前',C.before]])};s.onpointerleave=f.hide});
 f.table(['区切りの下端','前 %','後 %'],A.map((q,i)=>[a+(b-a)/n*i,B[i],q]));return f}
/* 地図: {before:{lines:[[lon,lat,lon,lat..]],points:[[lon,lat,値?]]},after:{…},base:{lines},cap} 背景の地図は読まない。押して拡大、ホイールで拡大縮小、引いて移動 */
function map(t,o){const f=frame(t,o);let v='after',run,z=1,cx=0,cy=0;f.leg([['前',C.before],['後',C.after],...(o.base?[[o.baseName||'土台','var(--line)']]:[])]);f.seg(views,v,x=>{v=x;run()});
 const pts=[];for(const g of[o.before,o.after,o.base])if(g){(g.lines||[]).forEach(l=>{for(let i=0;i<l.length;i+=2)pts.push(l[i],l[i+1])});(g.points||[]).forEach(p=>pts.push(p[0],p[1]))}
 const[lx,hx]=ext(pts.filter((_,i)=>i%2===0)),[ly,hy]=ext(pts.filter((_,i)=>i%2)),kx=Math.cos((ly+hy)/2*Math.PI/180);cx=(lx+hx)/2;cy=(ly+hy)/2;
 run=f.live(w=>{const h=o.h||Math.max(280,Math.min(560,w*(hy-ly)/((hx-lx)*kx||1))),c=el('canvas',{style:`width:${w}px;height:${h}px;touch-action:pan-y;cursor:grab;border-radius:8px;background:var(--soft)`}),r=devicePixelRatio||1;c.width=w*r;c.height=h*r;f.plot.append(c);
  const g=c.getContext('2d'),col=n=>{const d=el('i',{style:`color:var(--${n})`});f.box.append(d);const q=getComputedStyle(d).color;d.remove();return q},CC={before:col('before'),after:col('after'),base:col('line')};
  const draw=()=>{const k=Math.min(w/((hx-lx)*kx||1),h/(hy-ly||1))*.95*z,X=q=>w/2+(q-cx)*kx*k,Y=q=>h/2-(q-cy)*k;g.setTransform(r,0,0,r,0,0);g.clearRect(0,0,w,h);g.lineJoin='round';
   for(const q of['base','before','after']){const L=o[q];if(!L||(q!=='base'&&!vis(q,v)))continue;g.strokeStyle=g.fillStyle=CC[q];g.lineWidth=q==='after'?1.8:q==='before'?1.6:1;g.beginPath();for(const l of L.lines||[]){g.moveTo(X(l[0]),Y(l[1]));for(let i=2;i<l.length;i+=2)g.lineTo(X(l[i]),Y(l[i+1]))}g.stroke();for(const p of L.points||[]){g.beginPath();g.arc(X(p[0]),Y(p[1]),Math.min(6,2+z*.4),0,7);g.fill()}}return k};
  let k=draw(),drag=null;c.onwheel=e=>{if(!e.ctrlKey&&!e.metaKey&&z===1&&e.deltaY>0)return;e.preventDefault();z=Math.max(1,Math.min(60,z*(e.deltaY<0?1.2:1/1.2)));k=draw()};c.onpointerdown=e=>{drag=[e.clientX,e.clientY,cx,cy];c.setPointerCapture(e.pointerId)};c.onpointermove=e=>{if(drag){cx=drag[2]-(e.clientX-drag[0])/k/kx;cy=drag[3]+(e.clientY-drag[1])/k;draw()}};c.onpointerup=()=>drag=null;c.ondblclick=()=>{z=1;cx=(lx+hx)/2;cy=(ly+hy)/2;k=draw()}});
 matchMedia('(prefers-color-scheme:dark)').addEventListener('change',()=>run());const n=g=>g?[(g.lines||[]).length,(g.points||[]).length]:[0,0];f.table(['','線の本数','点の数'],[['前',...n(o.before)],['後',...n(o.after)]]);return f}
/* 画像の見比べ: compare('#a','前.png','後.png',{title,cap}) */
function compare(t,b,a,o={}){const f=frame(t,o),c=el('div',{className:'k-cmp'},el('img',{src:b,alt:'前'}),el('img',{src:a,alt:'後'}),el('b',{textContent:'前'}),el('b',{textContent:'後'}),el('i'),el('input',{type:'range',min:0,max:100,value:50,ariaLabel:'前と後の境',oninput(){c.style.setProperty('--p',this.value+'%')}}));f.bar.remove();f.plot.append(c);return f}
return{lines,dumbbell,grid,scatter,dist,map,compare,fmt}})();
