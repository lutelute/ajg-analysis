"""同じ例題を ANDES(別の道具: 微分代数方程式の台形法)で解き、古典機の動揺と安定・脱調を突き合わせる。

ANDES の GENCLS(E' 一定)に、台帳の網・負荷(定インピーダンス)・H・X'd・D をそのまま入れる。
縮約はせず、母線の電圧も毎時刻解く。事故は小さいリアクタンス xf の 3 相短絡、除去と同時に線を外す。

電力の釣り合いの式は、電圧が 0 の母線でも成り立つ。ANDES は除去のあと、電圧の大きさだけを事故の前の値に戻して解き始めるので、
事故中に意味の無かった角のせいで「電圧 0 のまま」の偽の解に落ちるか、収束しないことがある(39 母線の母線 5・6 など)。
そこで、除去の瞬間の反復の出発点だけを、そのときの回転子の角から線形の式で求めた電圧と電流にする。解く式は変えない。
除去のあと滑るまでの全部の時刻で、ANDES の電圧がその線形の式の答えと合うかも見る(v_err)。
"""
from __future__ import annotations

import contextlib
import io
import math

import numpy as np

from . import classical


def system(net: classical.Net, fault_bus: int, trip: tuple | None, tc: float, damp: float = 0.1, xf: float = 1e-6,
           t0: float = 0.1):
    import andes
    andes.config_logger(stream_level=50)
    ss = andes.System(no_output=True, default_config=True)
    ss.config.freq = net.freq_hz
    V = classical.power_flow(net)
    B = net.buses
    ix = {b: i for i, b in enumerate(B)}
    for b in B:
        ss.add("Bus", dict(idx=b, name=str(b), Vn=345.0, v0=abs(V[ix[b]]), a0=float(np.angle(V[ix[b]]))))
    for k, (b, p, q) in enumerate(net.load):
        ss.add("PQ", dict(idx=f"PQ{k}", bus=b, Vn=345.0, p0=p / net.base_mva, q0=q / net.base_mva, vmax=1.5, vmin=0.5))
    E, Pm = classical.internal(net, V)
    for g, (b, p, v) in enumerate(net.gen):
        d = dict(idx=g + 1, bus=b, Sn=net.base_mva, Vn=345.0, v0=v, p0=float(Pm[g]), pmax=99.0, pmin=-99.0, qmax=99.0, qmin=-99.0,
                 ra=0.0, xs=net.xd1[b])
        if b == net.slack:
            ss.add("Slack", dict(d, a0=0.0))
        else:
            ss.add("PV", d)
        M = 2 * net.H[b]
        # ANDES の速度は pu。D(pu·s/rad)= damp·2H/ω_s に対して、pu の速度への係数は D·ω_s = damp·2H
        ss.add("GENCLS", dict(idx=g + 1, bus=b, gen=g + 1, Sn=net.base_mva, Vn=345.0, fn=net.freq_hz, M=M, D=damp * M,
                              ra=0.0, xl=0.0, xd1=net.xd1[b]))
    for k, (f, t, r, x, b, tap) in enumerate(net.branch):
        ss.add("Line", dict(idx=f"L{k}", bus1=f, bus2=t, Sn=net.base_mva, Vn1=345.0, Vn2=345.0, fn=net.freq_hz, r=r, x=x, b=b,
                            tap=tap or 1.0, trans=1 if tap else 0))
    ss.add("Fault", dict(idx="F", bus=fault_bus, tf=t0, tc=t0 + tc, xf=xf, rf=0.0))
    if trip is not None:
        ss.add("Toggle", dict(idx="T", model="Line", dev=f"L{classical.branch_index(net, trip)}", t=t0 + tc))
    ss.PQ.config.pq2z = 0          # 潮流の側で勝手にインピーダンスへ変えない
    ss.setup()
    for c in ("p", "q"):
        setattr(ss.PQ.config, f"{c}2p", 0.0)
        setattr(ss.PQ.config, f"{c}2i", 0.0)
        setattr(ss.PQ.config, f"{c}2z", 1.0)
    return ss


def post_voltage(net: classical.Net, trip) -> np.ndarray:
    """除去のあとの母線の電圧 V = W·e^{jδ} の W(線を外した網、定インピーダンス負荷)。"""
    V = classical.power_flow(net)
    E, _ = classical.internal(net, V)
    ix = {b: i for i, b in enumerate(net.buses)}
    Y = classical.ybus(net, classical.branch_index(net, trip))
    for b, p, q in net.load:
        Y[ix[b], ix[b]] += complex(p, -q) / net.base_mva / abs(V[ix[b]]) ** 2
    R = np.zeros((len(ix), len(net.gens)), complex)
    for g, b in enumerate(net.gens):
        y = 1 / (1j * net.xd1[b])
        Y[ix[b], ix[b]] += y
        R[ix[b], g] = y * abs(E[g])
    return np.linalg.solve(Y, R)


def run(net: classical.Net, fault_bus: int, trip, tc: float, damp: float = 0.1, t_end: float = 15.0, h: float = 1 / 240, tol: float = 1e-6,
        **kw) -> dict:
    """除去のあとの相差角の開き(事故の前からの変化)の最大と、2π を越えた時刻。"""
    W, off, seen = post_voltage(net, trip), kw.get("t0", 0.1) + tc, []
    Ei, xd1 = np.abs(classical.internal(net, classical.power_flow(net))[0]), np.array([net.xd1[b] for b in net.gens])
    at = [list(net.buses).index(b) for b in net.gens]

    def start(t, s):                                   # 除去のあとの最初の 1 歩だけ、反復の出発点を与える
        if not seen and t > off - 1e-9 and s.Fault.uf.v[0] == 0:
            seen.append(float(t))
            d = s.dae.x[s.GENCLS.delta.a]
            m = d.mean()
            v = W @ np.exp(1j * (d - m))
            s.dae.y[s.Bus.v.a], s.dae.y[s.Bus.a.a] = np.abs(v), m + np.angle(v)
            z = v[at] * np.exp(-1j * (d - m))              # 端子の電圧を回転子の軸で見る: vq + j·(−vd)
            vq, vd = z.real, -z.imag
            i_d, i_q = (Ei - vq) / xd1, vd / xd1
            pe, qe = vd * i_d + vq * i_q, vq * i_d - vd * i_q
            for name, x in dict(vd=vd, vq=vq, psid=vq, psiq=-vd, Id=i_d, Iq=i_q, te=pe, Pe=pe, Qe=qe).items():
                s.dae.y[getattr(s.GENCLS, name).a] = x
            s.vars_to_models()                             # 部品の側の写しにも伝える(これが無いと、古い電圧の残差で 1 回目を解く)

    with contextlib.redirect_stdout(io.StringIO()):
        ss = system(net, fault_bus, trip, tc, damp, **kw)
        ss.PFlow.run()
        ss.TDS.callpert = start
        c = ss.TDS.config
        c.tf, c.tstep, c.fixt, c.shrinkt, c.criteria, c.no_tqdm, c.tol, c.max_iter = t_end, h, 1, 1, 0, 1, tol, 30
        ss.TDS.run()
    t = np.asarray(ss.dae.ts.t)
    d = ss.dae.ts.x[:, ss.GENCLS.delta.a]
    z = d - d[0]
    z = z.max(1) - z.min(1)
    hit = np.flatnonzero(z >= 2 * math.pi)
    late = (t > off + 1e-3) & (np.arange(len(t)) <= (hit[0] if len(hit) else len(t)))      # 滑ったあとは、電圧が 0 を通るので見ない
    v_err = float(np.abs(ss.dae.ts.y[late][:, ss.Bus.v.a] - np.abs(np.exp(1j * d[late]) @ W.T)).max()) if late.any() else None
    return {"tc": tc, "ok": bool(ss.PFlow.converged), "t_end": float(t[-1]), "slip": float(t[hit[0]] - kw.get("t0", 0.1) - tc) if len(hit) else None,
            "max_deg": float(np.degrees(z.max() if not len(hit) else z[:hit[0] + 1].max())), "v_err": v_err, "t": t, "delta": d}
