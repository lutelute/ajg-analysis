"""1 機無限大母線(古典機)の動揺と等面積法。デモ(docs/demos/swing.html)の物差し。

    発電機(古典機・E' 一定)─ 変圧器 ─ 2 回線 ─ 無限大母線
    回線 2 で 3 相短絡が起き、回線 2 を外して除去する(事故点は回線 2 の送り端から m の割合)

    2H/ω_s · d²δ/dt² = Pm − Pmax·sin δ        (抵抗と減衰は入れない)

臨界除去時間(CCT)は原理の違う 2 つの道で出す。
  1. 等面積法: 臨界除去角 δcr の閉じた式 → 事故中の道で δcr に着く時刻(事故中の出力が 0 なら閉じた式)
  2. RK4 の模擬: 除去の時刻を二分探索し、最初の振れで δu を越えるかで分ける

定数(SYSTEM)は Kundur『Power System Stability and Control』(1994)の例 13.1 の値。講義資料に載る本のページの画像で、
定数と答え(CCT 0.0865 ± 0.0005 s)を照合した(2026-12-26。registry/cct_published.toml)。標準ライブラリだけで動く。
"""
from __future__ import annotations

import math
from dataclasses import asdict, dataclass

SOURCE = ("Kundur『Power System Stability and Control』(McGraw-Hill, 1994)の例 13.1 の 1 機無限大母線。"
          "本の答え(臨界除去時間 0.0865 ± 0.0005 秒)と 0.3 ms の差で合う")


@dataclass(frozen=True)
class System:
    """定数(pu は 2220 MVA の基準)。"""
    f: float = 60.0      # 周波数 Hz
    H: float = 3.5       # 慣性定数 MW·s/MVA
    xd: float = 0.3      # 過渡リアクタンス X'd
    xt: float = 0.15     # 変圧器
    x1: float = 0.5      # 回線 1
    x2: float = 0.93     # 回線 2(事故が起きて外す回線)
    P: float = 0.9       # 事故の前の有効電力
    Q: float = 0.436     # 事故の前の無効電力
    Et: float = 1.0      # 事故の前の端子電圧


SYSTEM = System()
DT = 5e-4          # RK4 の刻み(秒)


def base(s: System = SYSTEM) -> dict:
    """事故の前の潮流から E'・無限大母線の電圧・相差角 δ0 を出す(端子電圧を角度の基準に)。"""
    i = complex(s.P, -s.Q) / s.Et                                  # I = (P − jQ)/Et*
    e = s.Et + 1j * s.xd * i                                       # E' = Et + jX'd·I
    eb = s.Et - 1j * (s.xt + s.x1 * s.x2 / (s.x1 + s.x2)) * i     # EB = Et − j(XT + X1∥X2)·I
    return {"E": abs(e), "EB": abs(eb), "d0": math.atan2(e.imag, e.real) - math.atan2(eb.imag, eb.real)}


def x_pre(s: System = SYSTEM) -> float:
    return s.xd + s.xt + s.x1 * s.x2 / (s.x1 + s.x2)


def x_post(s: System = SYSTEM) -> float:
    return s.xd + s.xt + s.x1


def x_fault(m: float, s: System = SYSTEM) -> float:
    """回線 2 の送り端から m の所で 3 相短絡したときの、E' と無限大母線の間の伝達リアクタンス(m=0 で無限大)。"""
    if m <= 1e-12:
        return math.inf
    a, b, c = s.xd + s.xt, s.x1, m * s.x2          # 高圧の母線を星形 → 三角形で消す
    return (a * b + b * c + c * a) / c


@dataclass(frozen=True)
class Case:
    H: float = SYSTEM.H
    Pm: float = SYSTEM.P
    m: float = 0.0       # 事故点(回線 2 の送り端からの割合)


def curves(c: Case, s: System = SYSTEM) -> dict:
    """3 つの電力の曲線の最大(事故の前・事故中・除去の後)と、δ0・δu。"""
    b = base(s)
    k = b["E"] * b["EB"]
    p1, p2, p3 = k / x_pre(s), k / x_fault(c.m, s), k / x_post(s)
    return {"P1": p1, "P2": p2, "P3": p3, "d0": math.asin(c.Pm / p1), "du": math.pi - math.asin(c.Pm / p3)}


def _acc(c: Case, pmax: float, d: float, ws: float) -> float:
    return ws / (2 * c.H) * (c.Pm - pmax * math.sin(d))


def _rk4(c: Case, pmax: float, d: float, w: float, h: float, ws: float) -> tuple[float, float]:
    k1d, k1w = w, _acc(c, pmax, d, ws)
    k2d, k2w = w + h / 2 * k1w, _acc(c, pmax, d + h / 2 * k1d, ws)
    k3d, k3w = w + h / 2 * k2w, _acc(c, pmax, d + h / 2 * k2d, ws)
    k4d, k4w = w + h * k3w, _acc(c, pmax, d + h * k3d, ws)
    return d + h / 6 * (k1d + 2 * k2d + 2 * k3d + k4d), w + h / 6 * (k1w + 2 * k2w + 2 * k3w + k4w)


def at_clearing(c: Case, tc: float, s: System = SYSTEM) -> tuple[float, float]:
    """除去の時刻の δ と dδ/dt(rad/s)。刻みを tc に合わせて事故中を積む。"""
    q = curves(c, s)
    ws = 2 * math.pi * s.f
    n = max(1, math.ceil(tc / DT))
    d, w = q["d0"], 0.0
    for _ in range(n if tc > 0 else 0):
        d, w = _rk4(c, q["P2"], d, w, tc / n, ws)
    return d, w


def first_swing(c: Case, tc: float, s: System = SYSTEM, horizon: float = 5.0) -> dict:
    """除去の後の最初の振れ。stable: δu を越えずに戻る。dmax: その振れの最大の δ(脱調なら δu を越えた所)。"""
    q = curves(c, s)
    ws = 2 * math.pi * s.f
    d, w = at_clearing(c, tc, s)
    dc, t, was_pos = d, 0.0, w > 0
    dmax = d
    while t < horizon:
        if d > q["du"]:
            return {"stable": False, "dmax": d, "dc": dc}
        d2, w2 = _rk4(c, q["P3"], d, w, DT, ws)
        if was_pos and w2 <= 0:
            return {"stable": True, "dmax": max(dmax, d2), "dc": dc}
        was_pos = was_pos or w2 > 0
        d, w, t = d2, w2, t + DT
        dmax = max(dmax, d)
    return {"stable": True, "dmax": dmax, "dc": dc}


def cct_rk4(c: Case, s: System = SYSTEM, hi: float = 0.5, tol: float = 1e-5) -> float | None:
    """模擬の二分探索の CCT(秒)。5 ms おきに初めて脱調する所を探し、その間を二分する。hi まで脱調しなければ None。"""
    lo, t = 0.0, 0.0
    while t <= hi + 1e-12:
        if not first_swing(c, t, s)["stable"]:
            break
        lo, t = t, t + 0.005
    else:
        return None
    a, b = lo, t
    while b - a > tol:
        mid = (a + b) / 2
        a, b = (mid, b) if first_swing(c, mid, s)["stable"] else (a, mid)
    return (a + b) / 2


def eac(c: Case, s: System = SYSTEM) -> dict:
    """等面積法の臨界除去角 δcr と、そこに着く時刻 tcr(事故中の出力が 0 なら閉じた式、そうでなければ事故中の道を積む)。"""
    q = curves(c, s)
    d0, du, p2, p3 = q["d0"], q["du"], q["P2"], q["P3"]
    cos_cr = (c.Pm * (du - d0) + p3 * math.cos(du) - p2 * math.cos(d0)) / (p3 - p2)
    out = {**q, "dcr": None, "tcr": None, "closed": p2 == 0}
    if not -1 <= cos_cr <= 1:
        return out
    dcr = math.acos(cos_cr)
    out["dcr"] = dcr
    ws = 2 * math.pi * s.f
    if p2 == 0:   # δ(t) = δ0 + ω_s·Pm/(4H)·t²
        out["tcr"] = math.sqrt(4 * c.H * (dcr - d0) / (ws * c.Pm))
        return out
    d, w, t = d0, 0.0, 0.0
    while t < 2.0:
        d2, w2 = _rk4(c, p2, d, w, DT, ws)
        if d2 >= dcr:
            out["tcr"] = t + DT * (dcr - d) / (d2 - d)
            return out
        if w2 <= 0 and t > 0:   # 事故中に戻り始めた = δcr に着かない
            return out
        d, w, t = d2, w2, t + DT
    return out


def areas(c: Case, dc: float, s: System = SYSTEM) -> dict:
    """除去の角 dc のときの加速の面積 A1 と、減速に使える面積 A2(どちらも pu·rad)。"""
    q = curves(c, s)
    a1 = c.Pm * (dc - q["d0"]) + q["P2"] * (math.cos(dc) - math.cos(q["d0"]))
    a2 = q["P3"] * (math.cos(dc) - math.cos(q["du"])) - c.Pm * (q["du"] - dc)
    return {"A1": a1, "A2": a2}


def summary(c: Case = Case(), s: System = SYSTEM) -> dict:
    """デモに埋め込む照合の値(角は度、時間は秒)。"""
    e = eac(c, s)
    t = cct_rk4(c, s)
    deg = math.degrees
    return {"case": asdict(c), "P1": e["P1"], "P2": e["P2"], "P3": e["P3"], "d0_deg": deg(e["d0"]), "du_deg": deg(e["du"]),
            "dcr_deg": deg(e["dcr"]) if e["dcr"] is not None else None, "cct_eac": e["tcr"], "cct_rk4": t,
            "eac_closed": e["closed"]}
