"""多機の古典機モデル: 例題の網 → 潮流 → 内部母線まで縮約 → 動揺の式。

    M_i dω_i/dt = Pm_i − D_i ω_i − Σ_j E_i E_j [ G_ij cos(δ_i − δ_j) + B_ij sin(δ_i − δ_j) ],   dδ_i/dt = ω_i

事故は母線の 3 相短絡(抵抗 0)で、線を 1 本外して(または外さずに)除去する。負荷は事故の前の電圧での定アドミタンス。
ここは浮動小数点の計算(探索用)。同じ系を丸めの誤差まで含めて包むのは `ajg_analysis.cert`。
"""
from __future__ import annotations

import math
import tomllib
from dataclasses import dataclass, field, replace
from pathlib import Path

import numpy as np

DATA = Path(__file__).resolve().parent / "data"


@dataclass(frozen=True)
class Net:
    """例題の網と機械の定数(どれも data/*.toml の 10 進の値のまま)。"""
    name: str
    base_mva: float
    freq_hz: float
    slack: int
    load: tuple            # (bus, Pd MW, Qd Mvar)
    gen: tuple             # (bus, Pg MW, Vg pu)
    branch: tuple          # (from, to, r, x, b, 変圧比)
    H: dict = field(default_factory=dict)      # 慣性定数(s、base_mva の基準)
    xd1: dict = field(default_factory=dict)    # 過渡リアクタンス(pu、base_mva の基準)
    source: str = ""

    @property
    def buses(self) -> list[int]:
        return sorted({b[0] for b in self.branch} | {b[1] for b in self.branch})

    @property
    def gens(self) -> list[int]:
        return [g[0] for g in self.gen]


def load_net(name: str) -> Net:
    with open(DATA / f"{name}.toml", "rb") as f:
        d = tomllib.load(f)
    m = d["machine"]
    return Net(name=d["name"], base_mva=d["base_mva"], freq_hz=d["freq_hz"], slack=d["slack"],
               load=tuple(map(tuple, d["load"])), gen=tuple(map(tuple, d["gen"])), branch=tuple(map(tuple, d["branch"])),
               H={r[0]: r[1] for r in m["table"]}, xd1={r[0]: r[2] for r in m["table"]}, source=m["source"])


def ybus(net: Net, skip: int | None = None) -> np.ndarray:
    """母線アドミタンス行列(負荷なし)。skip は外す枝の番号。"""
    ix = {b: i for i, b in enumerate(net.buses)}
    Y = np.zeros((len(ix), len(ix)), complex)
    for k, (f, t, r, x, b, tap) in enumerate(net.branch):
        if k == skip:
            continue
        y, a, i, j = 1 / complex(r, x), tap or 1.0, ix[f], ix[t]
        Y[i, i] += (y + 0.5j * b) / a ** 2
        Y[j, j] += y + 0.5j * b
        Y[i, j] -= y / a
        Y[j, i] -= y / a
    return Y


def power_flow(net: Net, tol: float = 1e-13, it: int = 30) -> np.ndarray:
    """ニュートン法の潮流(極座標)。母線の電圧(複素数、net.buses の順)。無効電力の限界は見ない。"""
    B = net.buses
    ix = {b: i for i, b in enumerate(B)}
    n, Y = len(B), ybus(net)
    S = np.zeros(n, complex)
    for b, p, q in net.load:
        S[ix[b]] -= complex(p, q) / net.base_mva
    vm, th = np.ones(n), np.zeros(n)
    pv = []
    for b, p, v in net.gen:
        vm[ix[b]] = v
        if b != net.slack:
            S[ix[b]] += p / net.base_mva
            pv.append(ix[b])
    sl = ix[net.slack]
    pq = [i for i in range(n) if i != sl and i not in pv]
    ang = [i for i in range(n) if i != sl]
    for _ in range(it):
        V = vm * np.exp(1j * th)
        I = Y @ V
        mis = V * I.conj() - S
        F = np.r_[mis.real[ang], mis.imag[pq]]
        if np.abs(F).max() < tol:
            return V
        dth = 1j * np.diag(V) @ (np.diag(I) - Y @ np.diag(V)).conj()
        dvm = np.diag(V) @ (Y @ np.diag(V / vm)).conj() + np.diag(I.conj()) @ np.diag(V / vm)
        J = np.block([[dth.real[np.ix_(ang, ang)], dvm.real[np.ix_(ang, pq)]],
                      [dth.imag[np.ix_(pq, ang)], dvm.imag[np.ix_(pq, pq)]]])
        d = np.linalg.solve(J, -F)
        th[ang] += d[:len(ang)]
        vm[pq] += d[len(ang):]
    if np.abs(F).max() < 1e-10:
        return V
    raise RuntimeError(f"{net.name}: 潮流が収束しない(残差 {np.abs(F).max():.1e})")


@dataclass(frozen=True)
class Swing:
    """縮約した動揺の式の定数。K_ij = E_i E_j G_ij、L_ij = E_i E_j B_ij(対角は 0)、P0 = Pm − E_i² G_ii。"""
    K: np.ndarray
    L: np.ndarray
    P0: np.ndarray


@dataclass(frozen=True)
class Case:
    """1 つの事故(母線 fault_bus の 3 相短絡、枝 trip を外して除去。trip=None は外さない)。"""
    net: str
    fault_bus: int
    trip: tuple | None
    M: np.ndarray          # 2H/ω_s(pu·s²/rad)
    D: np.ndarray          # pu·s/rad
    d0: np.ndarray         # 事故の前の内部の角(rad、スラックの端子が 0)
    fault: Swing
    post: Swing
    gens: tuple = ()

    @property
    def id(self) -> str:
        return f"{self.net}:{self.fault_bus}:" + ("-".join(map(str, self.trip)) if self.trip else "none")


def _reduced(net: Net, V: np.ndarray, E: np.ndarray, skip=None, fault: int | None = None) -> np.ndarray:
    """内部母線まで縮約したアドミタンス行列。"""
    B = net.buses
    ix = {b: i for i, b in enumerate(B)}
    Y = ybus(net, skip)
    for b, p, q in net.load:
        i = ix[b]
        Y[i, i] += complex(p, -q) / net.base_mva / abs(V[i]) ** 2
    g = [ix[b] for b in net.gens]
    yg = np.array([1 / (1j * net.xd1[b]) for b in net.gens])
    Y[g, g] += yg
    keep = [i for i in range(len(B)) if fault is None or i != ix[fault]]
    C = np.zeros((len(B), len(g)), complex)
    C[g, range(len(g))] = -yg
    return np.diag(yg) - C[keep].T @ np.linalg.solve(Y[np.ix_(keep, keep)], C[keep])


def _swing(Yr: np.ndarray, E: np.ndarray, Pm: np.ndarray) -> Swing:
    e = np.abs(E)
    K, L = np.outer(e, e) * Yr.real, np.outer(e, e) * Yr.imag
    P0 = Pm - np.diag(K)
    K, L = K - np.diag(np.diag(K)), L - np.diag(np.diag(L))
    return Swing(K, L, P0)


def internal(net: Net, V: np.ndarray) -> tuple[np.ndarray, np.ndarray]:
    """内部の電圧 E∠δ と機械の入力 Pm(事故の前の発電 = 端子の有効電力)。"""
    ix = {b: i for i, b in enumerate(net.buses)}
    S = V * (ybus(net) @ V).conj()
    for b, p, q in net.load:
        S[ix[b]] += complex(p, q) / net.base_mva
    g = [ix[b] for b in net.gens]
    x = np.array([net.xd1[b] for b in net.gens])
    I = (S[g] / V[g]).conj()
    return V[g] + 1j * x * I, S[g].real


def branch_index(net: Net, trip: tuple | None) -> int | None:
    if trip is None:
        return None
    hit = [k for k, b in enumerate(net.branch) if {b[0], b[1]} == set(trip)]
    if len(hit) != 1:
        raise ValueError(f"{net.name}: 枝 {trip} は 1 本に決まらない({len(hit)} 本)")
    return hit[0]


def make_case(net: Net, fault_bus: int, trip: tuple | None, damp: float = 0.0, D: np.ndarray | None = None) -> Case:
    """damp は一様な D_i/M_i(1/s)。D(pu·s/rad)を渡すとそちらを使う。"""
    V = power_flow(net)
    E, Pm = internal(net, V)
    M = np.array([2 * net.H[b] for b in net.gens]) / (2 * math.pi * net.freq_hz)
    return Case(net=net.name, fault_bus=fault_bus, trip=trip, M=M, D=damp * M if D is None else np.asarray(D, float),
                d0=np.angle(E), gens=tuple(net.gens),
                fault=_swing(_reduced(net, V, E, fault=fault_bus), E, Pm),
                post=_swing(_reduced(net, V, E, skip=branch_index(net, trip)), E, Pm))


def lines(net: Net) -> list[tuple[int, tuple]]:
    """(事故の母線, 外す線)の全部の組。変圧器(変圧比があるか、機械の母線につながる r=0 の枝)は入れない。外すと島が分かれる線も除く。"""
    out = []
    for k, (f, t, r, x, b, tap) in enumerate(net.branch):
        if tap or b == 0:
            continue
        adj: dict[int, set] = {}
        for m, e in enumerate(net.branch):
            if m != k:
                adj.setdefault(e[0], set()).add(e[1])
                adj.setdefault(e[1], set()).add(e[0])
        seen, st = {f}, [f]
        while st:
            for v in adj.get(st.pop(), ()):
                if v not in seen:
                    seen.add(v)
                    st.append(v)
        if t in seen:
            out += [(f, (f, t)), (t, (f, t))]
    return out


def accel(sw: Swing, M, D, d, w):
    """dω/dt。d, w は (..., n)。"""
    c, s = np.cos(d), np.sin(d)
    p = c @ sw.K.T - s @ sw.L.T
    q = s @ sw.K.T + c @ sw.L.T
    return (sw.P0 - D * w - c * p - s * q) / M


def rk4(sw: Swing, M, D, d, w, h):
    k1d, k1w = w, accel(sw, M, D, d, w)
    k2d, k2w = w + h / 2 * k1w, accel(sw, M, D, d + h / 2 * k1d, w + h / 2 * k1w)
    k3d, k3w = w + h / 2 * k2w, accel(sw, M, D, d + h / 2 * k2d, w + h / 2 * k2w)
    k4d, k4w = w + h * k3w, accel(sw, M, D, d + h * k3d, w + h * k3w)
    return d + h / 6 * (k1d + 2 * k2d + 2 * k3d + k4d), w + h / 6 * (k1w + 2 * k2w + 2 * k3w + k4w)


def scan(c: Case, tcs: np.ndarray, t_end: float = 20.0, h: float = 0.005, limit: float = 2 * math.pi) -> dict:
    """除去の時刻 tcs(等間隔で昇順)をまとめて模擬する。limit は、対の相差角が事故の前から開いた大きさのしきい値。

    out["slip"][k] = 初めて limit を越えた時刻(越えなければ inf)、out["spread"][k] = 相差角の開きの最大。
    """
    tcs = np.asarray(tcs, float)
    n = len(c.M)
    X, d, w, t = [], c.d0.copy(), np.zeros(n), 0.0
    for tc in tcs:                      # 事故中は 1 本の道なので、つないで積む
        m = max(1, math.ceil((tc - t) / 1e-3)) if tc > t else 0
        for _ in range(m):
            d, w = rk4(c.fault, c.M, c.D, d, w, (tc - t) / m)
        t = tc
        X.append((d.copy(), w.copy()))
    d, w = np.array([x[0] for x in X]), np.array([x[1] for x in X])
    slip, spread = np.full(len(tcs), math.inf), np.zeros(len(tcs))
    for k in range(int(round(t_end / h)) + 1):
        z = d - c.d0
        z = z.max(1) - z.min(1)
        spread = np.maximum(spread, z)
        slip = np.where((z >= limit) & np.isinf(slip), k * h, slip)
        d, w = rk4(c.post, c.M, c.D, d, w, h)
    return {"tc": tcs, "slip": slip, "spread": spread, "d": d, "w": w}


def bisect_cct(c: Case, lo: float = 0.01, hi: float = 1.0, t_end: float = 4.9, h: float = 0.005, limit: float = math.pi,
               tol: float = 1e-3) -> dict:
    """よくある二分探索の臨界故障除去時間(CCT)。安定と脱調の境が 1 つだけだと決めてかかる(比べるための道具)。

    範囲・幅・判定は AJG の過渡安定度の道具(find_cct)の説明にある値に合わせた(find_cct そのものは既定の引数では NaN。scripts/check_parent_cct.py): 対の相差角が limit を越えたら脱調、[lo, hi] を幅 tol まで半分にして中点を返す。
    """
    tried = []
    while hi - lo >= tol:
        m = 0.5 * (lo + hi)
        d, w = c.d0.copy(), np.zeros(len(c.M))
        k = max(1, math.ceil(m / 1e-3))
        for _ in range(k):
            d, w = rk4(c.fault, c.M, c.D, d, w, m / k)
        ok = True
        for _ in range(int(round((t_end - m) / h))):
            if d.max() - d.min() >= limit:
                ok = False
                break
            d, w = rk4(c.post, c.M, c.D, d, w, h)
        ok = ok and d.max() - d.min() < limit
        tried.append((m, ok))
        lo, hi = (m, hi) if ok else (lo, m)
    return {"cct": 0.5 * (lo + hi), "lo": lo, "hi": hi, "tried": tried}


def with_damping(c: Case, damp: float) -> Case:
    return replace(c, D=damp * c.M)
