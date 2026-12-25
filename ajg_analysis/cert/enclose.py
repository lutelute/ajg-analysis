"""例題の 10 進の値から、動揺の式の定数を厳密に包む(python-flint の Arb。丸めの誤差は球の半径に入る)。

1. 潮流: 高い桁のニュートン法の解のまわりで Krawczyk の判定をし、本当の解がその箱の中に 1 つだけあることを示す
2. 縮約: 事故の前の電圧から負荷を定アドミタンスにし、内部母線まで縮約する(区間のまま)
3. 釣り合い: 除去の後の釣り合い(相差角と、共通の速度のずれ ω∞)も Krawczyk で示す
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from ..classical import Net, branch_index
from .dd import splits

PREC = 256


def dec(x) -> arb:
    """台帳の値を 10 進の数として読む(repr は元の 10 進に戻る)。"""
    return arb(repr(float(x)))


def ball(x: arb) -> tuple[float, float]:
    """arb → 倍精度の中心と、それを必ず包む半径。"""
    m = float(x.mid())
    r = abs(x - arb(m)).upper()
    return m, float(r) * (1 + 1e-14) + 1e-300


def balls(a) -> tuple[np.ndarray, np.ndarray]:
    z = [ball(x) for x in a]
    return np.array([m for m, _ in z]), np.array([r for _, r in z])


def mat_balls(A: arb_mat) -> tuple[np.ndarray, np.ndarray]:
    m, r = balls([A[i, j] for i in range(A.nrows()) for j in range(A.ncols())])
    return m.reshape(A.nrows(), A.ncols()), r.reshape(A.nrows(), A.ncols())


def krawczyk(F, J, x0: list[arb], width: float = 1e-40) -> list[arb]:
    """F(x)=0 の解が x0 のまわりにただ 1 つあることを示し、それを包む箱を返す。F・J は arb の列で受ける。

    K(X) = x0 − Y F(x0) + (I − Y J(X))(X − x0) が X の内側に入れば、X の中に解がちょうど 1 つある。
    """
    n = len(x0)
    c = [arb(v.mid()) for v in x0]
    for _ in range(60):                       # 高い桁のニュートン法(近似)
        f = arb_mat(n, 1, [v.mid() for v in F(c)])
        A = arb_mat(n, n, [v.mid() for r in J(c) for v in r])
        d = A.solve(f)
        c = [arb((c[i] - d[i, 0]).mid()) for i in range(n)]
        if all(float(abs(d[i, 0]).upper()) < width * 1e-12 for i in range(n)):
            break
    Y = arb_mat(n, n, [v.mid() for r in J(c) for v in r]).inv()
    Y = arb_mat(n, n, [Y[i, j].mid() for i in range(n) for j in range(n)])
    fc = Y * arb_mat(n, 1, F(c))
    rad = width
    for _ in range(40):
        X = [arb(c[i], rad) for i in range(n)]
        R = arb_mat(n, n, [int(i == j) for i in range(n) for j in range(n)]) - Y * arb_mat(n, n, [v for r in J(X) for v in r])
        K = arb_mat(n, 1, [X[i] - c[i] for i in range(n)])
        K = R * K
        out = [c[i] - fc[i, 0] + K[i, 0] for i in range(n)]
        if all(X[i].contains_interior(out[i]) for i in range(n)):
            return out
        rad *= 10
        if rad > 1e-6:
            break
    raise RuntimeError("Krawczyk の判定が通らない")


def _ybus(net: Net, skip=None) -> acb_mat:
    ix = {b: i for i, b in enumerate(net.buses)}
    Y = acb_mat(len(ix), len(ix))
    for k, (f, t, r, x, b, tap) in enumerate(net.branch):
        if k == skip:
            continue
        y = 1 / acb(dec(r), dec(x))
        a = dec(tap) if tap else arb(1)
        sh = acb(0, dec(b) / 2)
        i, j = ix[f], ix[t]
        Y[i, i] += (y + sh) / a ** 2
        Y[j, j] += y + sh
        Y[i, j] -= y / a
        Y[j, i] -= y / a
    return Y


def power_flow(net: Net, V0: np.ndarray) -> list[acb]:
    """潮流の解を包む(直交座標。未知数はスラックの他の母線の実部と虚部)。V0 は浮動小数点の解。"""
    B = net.buses
    n = len(B)
    ix = {b: i for i, b in enumerate(B)}
    Y = _ybus(net)
    G = [[Y[i, j].real for j in range(n)] for i in range(n)]
    H = [[Y[i, j].imag for j in range(n)] for i in range(n)]
    nz = [[j for j in range(n) if not (Y[i, j].real == 0 and Y[i, j].imag == 0)] for i in range(n)]
    base = dec(net.base_mva)
    P, Q, vg = [arb(0)] * n, [arb(0)] * n, {}
    for b, p, q in net.load:
        P[ix[b]] -= dec(p) / base
        Q[ix[b]] -= dec(q) / base
    for b, p, v in net.gen:
        vg[ix[b]] = dec(v)
        if b != net.slack:
            P[ix[b]] += dec(p) / base
    s = ix[net.slack]
    un = [i for i in range(n) if i != s]
    pos = {i: k for k, i in enumerate(un)}
    N = len(un)

    def split(x):
        e, f = [arb(0)] * n, [arb(0)] * n
        e[s] = vg[s]
        for i in un:
            e[i], f[i] = x[pos[i]], x[N + pos[i]]
        return e, f

    def cur(e, f):
        a = [sum((G[i][j] * e[j] - H[i][j] * f[j] for j in nz[i]), arb(0)) for i in range(n)]
        b = [sum((G[i][j] * f[j] + H[i][j] * e[j] for j in nz[i]), arb(0)) for i in range(n)]
        return a, b

    def F(x):
        e, f = split(x)
        a, b = cur(e, f)
        out = [e[i] * a[i] + f[i] * b[i] - P[i] for i in un]
        out += [e[i] ** 2 + f[i] ** 2 - vg[i] ** 2 if i in vg else f[i] * a[i] - e[i] * b[i] - Q[i] for i in un]
        return out

    def J(x):
        e, f = split(x)
        a, b = cur(e, f)
        M = [[arb(0)] * (2 * N) for _ in range(2 * N)]
        for i in un:
            r = pos[i]
            for j in nz[i]:
                if j == s:
                    continue
                c = pos[j]
                M[r][c] = e[i] * G[i][j] + f[i] * H[i][j]
                M[r][N + c] = -e[i] * H[i][j] + f[i] * G[i][j]
                if i not in vg:
                    M[N + r][c] = f[i] * G[i][j] - e[i] * H[i][j]
                    M[N + r][N + c] = -f[i] * H[i][j] - e[i] * G[i][j]
            M[r][r] += a[i]
            M[r][N + r] += b[i]
            if i in vg:
                M[N + r][r] = 2 * e[i]
                M[N + r][N + r] = 2 * f[i]
            else:
                M[N + r][r] -= b[i]
                M[N + r][N + r] += a[i]
        return M

    V0 = V0 * np.exp(-1j * np.angle(V0[s]))
    x = krawczyk(F, J, [arb(float(V0[i].real)) for i in un] + [arb(float(V0[i].imag)) for i in un])
    e, f = split(x)
    return [acb(e[i], f[i]) for i in range(n)]


@dataclass
class Exact:
    """球で包んだ定数。K・L・P0 は事故中(f)と除去の後(p)。"""
    n: int
    im: list
    D: list
    d0: list
    Kf: arb_mat
    Lf: arb_mat
    Pf: list
    Kp: arb_mat
    Lp: arb_mat
    Pp: list

    def par(self, which: str):
        """kernel に渡す組。"""
        K, L, P = (self.Kf, self.Lf, self.Pf) if which == "fault" else (self.Kp, self.Lp, self.Pp)
        return (*mat_balls(K), *mat_balls(L), *balls(self.im), *balls(self.D), *balls(P))

    def par_dd(self, which: str):
        """dd.taylor に渡す組。"""
        K, L, P = (self.Kf, self.Lf, self.Pf) if which == "fault" else (self.Kp, self.Lp, self.Pp)
        n = self.n
        m = lambda A: np.array(splits([A[i, j] for i in range(n) for j in range(n)])).reshape(3, n, n)  # noqa: E731
        v = lambda a: np.array(splits(a))  # noqa: E731
        return m(K), m(L), v(self.im), v(self.D), v(P)

    def d0_dd(self) -> np.ndarray:
        return np.array(splits(self.d0))


_PF: dict = {}


def enclose_case(net: Net, fault_bus: int, trip, damp: str | None = None, D: list | None = None) -> Exact:
    """damp: 一様な D/M(1/s、10 進の文字列)。D: 機ごとの D(pu·s/rad、10 進の文字列)。"""
    from ..classical import power_flow as pf
    ctx.prec = PREC
    key = (net.base_mva, net.slack, net.load, net.gen, net.branch)       # 名前だけで引くと、定数を変えた網に古い電圧を渡してしまう
    if key not in _PF:
        _PF[key] = power_flow(net, pf(net))
    V = _PF[key]
    B = net.buses
    ix = {b: i for i, b in enumerate(B)}
    g = [ix[b] for b in net.gens]
    n, base = len(g), dec(net.base_mva)
    # 機械の入力と内部の電圧
    Yb = _ybus(net)
    E, Pm = [], []
    for b, i in zip(net.gens, g):
        I = sum((Yb[i, j] * V[j] for j in range(len(B))), acb(0))
        for lb, p, q in net.load:
            if lb == b:
                I += (acb(dec(p), dec(q)) / base / V[i]).conjugate()
        E.append(V[i] + acb(0, dec(net.xd1[b])) * I)
        Pm.append((V[i] * I.conjugate()).real)
    e = [abs(v) for v in E]

    def reduced(skip, fault):
        Y = _ybus(net, skip)
        for lb, p, q in net.load:
            i = ix[lb]
            Y[i, i] += acb(dec(p), -dec(q)) / base / (V[i].real ** 2 + V[i].imag ** 2)
        yg = [1 / acb(0, dec(net.xd1[b])) for b in net.gens]
        for k, i in enumerate(g):
            Y[i, i] += yg[k]
        keep = [i for i in range(len(B)) if i != fault]
        A = acb_mat(len(keep), len(keep), [Y[i, j] for i in keep for j in keep])
        C = acb_mat(len(keep), n, [(-yg[k] if g[k] == i else 0) for i in keep for k in range(n)])
        R = C.transpose() * A.solve(C)
        K, L, P = arb_mat(n, n), arb_mat(n, n), []
        for i in range(n):
            for j in range(n):
                y = -R[i, j]
                if i == j:
                    P.append(Pm[i] - e[i] ** 2 * (y + yg[i]).real)
                else:
                    K[i, j], L[i, j] = e[i] * e[j] * y.real, e[i] * e[j] * y.imag
        return K, L, P

    ws = 2 * arb.pi() * dec(net.freq_hz)
    im = [ws / (2 * dec(net.H[b])) for b in net.gens]
    Dv = [arb(str(x)) for x in D] if D is not None else [arb(damp or "0") / im[k] for k in range(n)]
    d0 = [v.arg() for v in E]
    Kf, Lf, Pf = reduced(None, ix[fault_bus])
    Kp, Lp, Pp = reduced(branch_index(net, trip), None)
    return Exact(n, im, Dv, d0, Kf, Lf, Pf, Kp, Lp, Pp)


def equilibrium(x: Exact, start: np.ndarray) -> tuple[list, arb]:
    """除去の後の釣り合い (δ*_i(δ_n は事故の前の値に固定)、ω∞)。start は浮動小数点の近似(相差角 n−1 個と ω∞)。

    減衰が 0 のときは速度がそろったまま増え続けるので、ω∞ の代わりに共通の加速度(1/s²)を返す(角は同じ式で決まる)。
    """
    n = x.n
    D = x.D if any(bool(d > 0) for d in x.D) else [1 / v for v in x.im]

    def full(v):
        return [v[i] for i in range(n - 1)] + [arb(0)]

    def F(v):
        t = full(v)
        out = []
        for i in range(n):
            s = x.Pp[i] - D[i] * v[n - 1]
            for j in range(n):
                if j != i:
                    a = t[i] - t[j]
                    s -= x.Kp[i, j] * a.cos() + x.Lp[i, j] * a.sin()
            out.append(s)
        return out

    def J(v):
        t = full(v)
        M = [[arb(0)] * n for _ in range(n)]
        for i in range(n):
            for j in range(n):
                if j == i:
                    continue
                a = t[i] - t[j]
                g = -x.Kp[i, j] * a.sin() + x.Lp[i, j] * a.cos()     # ∂Pe_i/∂θ_ij
                if i < n - 1:
                    M[i][i] -= g
                if j < n - 1:
                    M[i][j] += g
            M[i][n - 1] = -D[i]
        return M

    v = krawczyk(F, J, [arb(float(s)) for s in start], width=1e-45)
    return full(v), v[n - 1]
