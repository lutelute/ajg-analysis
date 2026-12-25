"""1 つの事故について、除去時間の「安定」「脱調」の切り替わりを探し(浮動小数点)、両側の点を証明する(kernel)。

探すのは浮動小数点なので、窓を見落とすことはある。証明した点の判定は、丸めと打ち切りの誤差まで含めて成り立つ。
"""
from __future__ import annotations

import hashlib
import json
import math
import time
import tomllib
from dataclasses import dataclass

import numpy as np

from .. import classical
from . import code_hash, enclose, kernel, roa

GRID = kernel.GRID
VERDICT = {kernel.STABLE: "安定", kernel.SLIP: "脱調", kernel.UNDECIDED: "未決"}
DEFAULT = {"N": 20, "Np": 40, "tol": 1e-26, "hmax": 0.1, "wide": 0.5}


def snap(t: float) -> float:
    """時刻を 2^-40 秒の格子に載せる(1e-12 秒の刻み)。"""
    return round(t * GRID) / GRID


def data_hash(name: str) -> str:
    """例題の定数の指紋(出典などの文は除き、値だけ)。証明がどの定数に対するものかを固定する。"""
    d = tomllib.loads((classical.DATA / f"{name}.toml").read_text(), parse_float=str)
    v = {k: d[k] for k in ("base_mva", "freq_hz", "slack", "load", "gen", "branch")} | {"machine": d["machine"]["table"]}
    return hashlib.sha256(json.dumps(v, sort_keys=True).encode()).hexdigest()[:16]


def up(x: float, k: int) -> float:
    """小数点以下 k 桁に切り上げる(上限を丸めで下げない)。"""
    return math.ceil(x * 10 ** k * (1 + 1e-12)) / 10 ** k


@dataclass
class Problem:
    """証明に使う組(定数の球・釣り合いに戻る範囲・直交化の座標)。"""
    net: str
    fault_bus: int
    trip: tuple | None
    damp: str
    par: tuple
    basin: roa.Basin | None
    frame: tuple
    case: classical.Case

    @property
    def id(self) -> str:
        return self.case.id


def problem(net: str, fault_bus: int, trip: tuple | None, damp: str = "0.1") -> Problem:
    """damp は一様な D/M(1/s、10 進の文字列)。"0" だと安定の証明(釣り合いに戻る)はできない。"""
    n = classical.load_net(net)
    x = enclose.enclose_case(n, fault_bus, trip, damp)
    sep = roa.sep_float(x)
    b = roa.basin(x) if float(damp) > 0 else None
    par = (x.par("fault"), x.par("post"), x.par_dd("fault"), x.par_dd("post"), x.d0_dd())
    return Problem(net, fault_bus, trip, damp, par, b, roa.modal(x, sep), classical.make_case(n, fault_bus, trip, float(damp)))


def _sep(p: Problem):
    if p.basin:
        b = p.basin
        return b.sep, b.G, b.rho
    n = classical.load_net(p.net)
    x = enclose.enclose_case(n, p.fault_bus, p.trip, p.damp)
    th, w = enclose.equilibrium(x, roa.sep_float(x))
    d = 2 * x.n - 1
    return (*enclose.balls(th), *enclose.ball(w)), np.zeros((d, d)), 0.0


def prove(p: Problem, ta: float, tb: float | None = None, tmax: float = 200.0, **kw) -> dict:
    """除去の時刻 ta(tb があれば [ta, tb] の全部)の判定を証明する。"""
    o = {**DEFAULT, **kw}
    a = snap(ta)
    b = a if tb is None else snap(tb)
    sep, G, rho = _sep(p)
    t0 = time.time()
    v, t, k, dev, gz = kernel.prove_cell(*p.par, a, b, sep, G, rho, *p.frame, o["N"], o["Np"], o["tol"], o["hmax"], tmax, o["wide"])
    out = {"tc": a, "tc_ticks": int(a * GRID), "verdict": VERDICT[v], "t_after": round(t, 3), "steps": k,
           "max_sep_deg": up(math.degrees(dev), 2), "seconds": round(time.time() - t0, 1)}
    if v == kernel.UNDECIDED and dev < 2 * math.pi:
        out["no_slip_until"] = math.floor(t * 1000) / 1000        # 釣り合いに戻るとは言えないが、ここまでは滑っていないことは示してある
    if tb is not None:
        out["tc_to"], out["tc_to_ticks"] = b, int(b * GRID)
    if v == kernel.STABLE:
        out["gz"], out["rho"] = gz, rho
    return out


def transitions(c: classical.Case, tmax_tc: float = 0.8, step: float = 0.001, t_end: float = 40.0, h: float = 0.005,
                width: float = 2e-6, t_from: float = 0.0) -> list[dict]:
    """浮動小数点の模擬で、安定と脱調が入れ替わる除去時間を探す(step 刻みで見て、入れ替わった所を width まで絞る)。"""
    def slipped(t):
        return np.isfinite(classical.scan(c, t, t_end=t_end, h=h)["slip"])
    grid = np.arange(t_from, tmax_tc + step / 2, step)
    u = slipped(grid)
    out = []
    for k in np.flatnonzero(u[1:] != u[:-1]):
        a, b, ua = grid[k], grid[k + 1], u[k]
        while b - a > width:
            g = np.linspace(a, b, 12)
            s = slipped(g)
            j = int(np.flatnonzero(s != ua)[0])          # ua と違う最初の点(窓が細かく割れていれば、いちばん手前)
            a, b = g[j - 1], g[j]
        out.append({"tc": float((a + b) / 2), "to": "脱調" if not ua else "安定"})
    return out


def certify(net: str, fault_bus: int, trip: tuple | None, damp: str = "0.1", margin: float = 2e-5, tries: int = 5,
            tmax: float = 200.0, log=None, **scan) -> dict:
    """切り替わりを探し、それぞれの両側 margin の点を証明する。

    証明できないか、模擬と判定が食い違ったら、margin を 2 倍にして tries 回まで試す(食い違った点は float_was_wrong に残す)。
    """
    t0 = time.time()
    p = problem(net, fault_bus, trip, damp)
    tr = transitions(p.case, **scan)
    rows = []
    for k, s in enumerate(tr):
        side = {}
        for sign, want in ((-1, "脱調" if s["to"] == "安定" else "安定"), (1, s["to"])):
            m, seen = margin, []
            for _ in range(tries):
                near = tr[k + sign]["tc"] if 0 <= k + sign < len(tr) else math.inf
                if abs(near - s["tc"]) < 2 * m:           # 隣の切り替わりをまたがない
                    m = abs(near - s["tc"]) / 2
                r = prove(p, s["tc"] + sign * m, tmax=tmax)
                if log:
                    log(f"{p.id} D/M={damp} {r['tc']:.6f} {r['verdict']} ({r['seconds']} s)")
                if r["verdict"] == want:
                    break
                if r["verdict"] != "未決":                # 模擬の切り替わりの位置がずれている。証明の判定のほうを残す
                    seen.append(r)
                m *= 2
            side["before" if sign < 0 else "after"] = r
            if seen:
                side["float_was_wrong"] = side.get("float_was_wrong", []) + seen
        rows.append({"float_tc": s["tc"], "to": s["to"], **side})
    return {"id": p.id, "net": net, "data_sha256": data_hash(net), "fault_bus": fault_bus,
            "trip": list(trip) if trip else None, "damp": damp, "rho": p.basin.rho if p.basin else None,
            "transitions": rows, "seconds": round(time.time() - t0, 1)}
