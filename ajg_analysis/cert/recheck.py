"""証明の独立の検査。kernel・enclose・roa とは式も方法も別に作った、遅くて短い検査器(python-flint の Arb だけを使う)。

違い:
  状態    角ではなく内部電圧の複素数 E_i を解く。E_i' = jω_i E_i、M_i ω_i' = Pm_i − Re(E_i·conj(Σ Y_ij E_j)) − D_i ω_i。三角関数が無い
  剰余    複素円板 |t| ≤ R の中で解が留まる範囲を示し、Cauchy の評価で K 次より先を押さえる(kernel は実の区間の包み込み)
  膨張    向きの工夫をせず、桁を増やして吸収する(kernel は平均値形と直交化)
  潮流    母線の電圧の直角座標で区間 Newton。縮約も自前
  戻る範囲 Lyapunov 方程式の解 P を使った 2 次形式(roa は固有モードの座標)
"""
from __future__ import annotations

import math
import time
import tomllib

import numpy as np
from flint import acb, acb_mat, arb, arb_mat, ctx

from .. import classical

TICKS = 2 ** 40


def _mid(x: arb) -> arb:
    return arb(x.mid())


def _newton(F, J, x0, tries: int = 60) -> list[arb]:
    """区間 Newton。解がただ 1 つ入る箱を返す(示せなければ例外)。"""
    n = len(x0)
    x = [arb(v) for v in x0]
    for _ in range(tries):                                   # 浮動小数点の解から、作業の桁まで詰める(証明ではない)
        x = [_mid(v) for v in x]
        s = arb_mat(J(x)).solve(arb_mat(n, 1, F(x)))
        x = [x[i] - s[i, 0] for i in range(n)]
        if max(float(abs(s[i, 0]).upper()) for i in range(n)) < 2.0 ** (-ctx.prec * 0.8):
            break
    x = [_mid(v) for v in x]
    fx = arb_mat(n, 1, F(x))
    r = arb(2) ** int(-ctx.prec * 0.6)
    X = [v + arb(0, r) for v in x]
    s = arb_mat(J(X)).solve(fx)
    Y = [x[i] - s[i, 0] for i in range(n)]
    if not all(X[i].contains(Y[i]) for i in range(n)):
        raise ArithmeticError("区間 Newton で解の存在を示せない")
    return Y


class System:
    """1 つの事故の、縮約後の定数(全部 Arb の球)。"""

    def __init__(self, net: str, fault_bus: int, trip, damp: str):
        d = tomllib.loads((classical.DATA / f"{net}.toml").read_text(), parse_float=str)
        N = classical.load_net(net)                          # 番号の並びだけに使う(値は文字列から読み直す)
        A = lambda s: arb(str(s))
        base = A(d["base_mva"])
        B = list(N.buses)
        ix = {b: i for i, b in enumerate(B)}
        nb = len(B)
        gen = [(int(b), A(p) / base, A(v)) for b, p, v in d["gen"]]
        load = {int(b): (A(p) / base, A(q) / base) for b, p, q in d["load"]}
        br = [(ix[int(e[0])], ix[int(e[1])], A(e[2]), A(e[3]), A(e[4]), A(e[5]) if len(e) > 5 and float(e[5]) else arb(1)) for e in d["branch"]]
        out = None
        if trip is not None:
            hit = [k for k, e in enumerate(d["branch"]) if {int(e[0]), int(e[1])} == set(trip)]
            assert len(hit) == 1
            out = hit[0]
        H, X = self._machine(d)

        def ymat(skip):
            Y = [[acb(0)] * nb for _ in range(nb)]
            for k, (f, t, r, x, b, a) in enumerate(br):
                if k == skip:
                    continue
                y, sh = acb(1) / acb(r, x), acb(0, b / 2)
                Y[f][f] += (y + sh) / (a * a)
                Y[t][t] += y + sh
                Y[f][t] -= y / a
                Y[t][f] -= y / a
            return Y
        Y0 = ymat(None)
        # 潮流: 未知数は、基準の母線を除く e(実部)と f(虚部)
        sl = ix[int(d["slack"])]
        vset = {ix[b]: v for b, _, v in gen}
        pg = {ix[b]: p for b, p, _ in gen}
        un = [i for i in range(nb) if i != sl]
        m = len(un)
        V0 = classical.power_flow(N)

        def volt(z):
            V = [acb(0)] * nb
            V[sl] = acb(vset[sl])
            for k, i in enumerate(un):
                V[i] = acb(z[k], z[m + k])
            return V

        def cur(V):
            return [sum((Y0[i][j] * V[j] for j in range(nb)), acb(0)) for i in range(nb)]

        def F(z):
            V = volt(z)
            I = cur(V)
            P, Q = [], []
            for i in un:
                S = V[i] * I[i].conjugate()
                pl, ql = load.get(B[i], (arb(0), arb(0)))
                P.append(S.real - (pg.get(i, arb(0)) - pl))
                Q.append(V[i].real ** 2 + V[i].imag ** 2 - vset[i] ** 2 if i in vset else S.imag + ql)
            return P + Q

        def J(z):
            V = volt(z)
            I = cur(V)
            rows = [[arb(0)] * (2 * m) for _ in range(2 * m)]
            for a, i in enumerate(un):
                for b, j in enumerate(un):
                    for part, dv in ((0, acb(1)), (1, acb(0, 1))):
                        dS = V[i] * (Y0[i][j] * dv).conjugate() + (dv * I[i].conjugate() if i == j else acb(0))
                        rows[a][part * m + b] = dS.real
                        if i in vset:
                            rows[m + a][part * m + b] = 2 * (V[i].real if part == 0 else V[i].imag) if i == j else arb(0)
                        else:
                            rows[m + a][part * m + b] = dS.imag
            return rows
        z = _newton(F, J, [V0[i].real for i in un] + [V0[i].imag for i in un])
        V = volt(z)
        I = cur(V)
        # 内部電圧と機械入力
        self.gens = [b for b, _, _ in gen]
        n = self.n = len(gen)
        self.E0, self.Pm = [], []
        for b, _, _ in gen:
            i = ix[b]
            pl, ql = load.get(b, (arb(0), arb(0)))
            Ig = I[i] + acb(pl, -ql) / V[i].conjugate()
            e = V[i] + acb(0, X[b]) * Ig
            self.E0.append(e)
            self.Pm.append((e * Ig.conjugate()).real)
        ws = 2 * arb.pi() * A(d["freq_hz"])
        self.M = [2 * H[b] / ws for b in self.gens]
        self.damp = A(damp)

        def reduce(skip, short):
            Y = ymat(skip)
            for b, (pl, ql) in load.items():
                i = ix[b]
                Y[i][i] += acb(pl, -ql) / (V[i].real ** 2 + V[i].imag ** 2)
            yg = [acb(1) / acb(0, X[b]) for b in self.gens]
            for g, b in enumerate(self.gens):
                Y[ix[b]][ix[b]] += yg[g]
            keep = [i for i in range(nb) if not (short and B[i] == fault_bus)]
            pos = {i: k for k, i in enumerate(keep)}
            R = acb_mat(len(keep), n)                        # 内部節点に電圧 1 を掛けたときの母線の電圧を解く
            for g, b in enumerate(self.gens):
                if ix[b] in pos:
                    R[pos[ix[b]], g] = yg[g]
            U = acb_mat([[Y[i][j] for j in keep] for i in keep]).solve(R)
            out_ = [[acb(0)] * n for _ in range(n)]
            for g, b in enumerate(self.gens):
                for h in range(n):
                    u = U[pos[ix[b]], h] if ix[b] in pos else acb(0)
                    out_[g][h] = yg[g] * ((acb(1) if g == h else acb(0)) - u)
            return out_
        self.Y = {"fault": reduce(None, True), "post": reduce(out, False)}

    @staticmethod
    def _machine(d):
        rows = d["machine"]["table"]
        return {int(r[0]): arb(str(r[1])) for r in rows}, {int(r[0]): arb(str(r[2])) for r in rows}


def _up(x: arb) -> arb:
    return arb(x.upper())


def _top(xs) -> arb:
    """球のどれよりも小さくない球(倍精度に直して比べると、最後の桁で取り違える)。"""
    xs = list(xs)
    m = xs[0]
    for x in xs[1:]:
        m = m.max(x)
    return _up(m)


def spread(dl, w, sep, h, q) -> arb:
    """1 歩の間([0, h])の、対の相差角の釣り合いからの開きの上限。|ω − ω(0)| ≤ q を使う。"""
    n = len(dl)
    return _top(_up(abs(dl[i] - dl[j] - sep[i] + sep[j]) + h * (abs(w[i] - w[j]) + 2 * q)) for i in range(n) for j in range(i))


def step(s: System, Y, E, w, dl, order: int, tleft=None):
    """1 歩。E: 内部電圧(複素数の球)、w: 速度、dl: 角(ω の積分)。戻り値 (h, E, w, dl, 歩の間の |ω − ω(0)| の上限)。"""
    n = s.n
    wc = _mid(sum(w, arb(0)) / n)                            # 共通の回転は電力に効かないので、回る座標で解く
    aE = [_up(abs(e)) for e in E]
    a0 = _top(_up(abs(v - wc)) for v in w)
    ab = _top(_up(abs(v)) for v in w)
    S = [sum((_up(abs(Y[i][j])) * aE[j] for j in range(n)), arb(0)) * aE[i] for i in range(n)]
    # |t| ≤ R で |ω − ω(0)| ≤ q となる R。|E_i(t)| ≤ |E_i|·exp(R(a0+q))
    R, q, ok = arb(0.15), arb(0), False
    for _ in range(80):
        for qq in (2.0, 4.0, 8.0, 16.0):
            q = arb(qq)
            g = (2 * R * (a0 + q)).exp()
            if all(bool(R * ((abs(s.Pm[i]) + S[i] * g) / s.M[i] + s.damp * (ab + q)) < q) for i in range(n)):
                ok = True
                break
        if ok:
            break
        R = R * arb(0.85)
    if not ok:
        raise ArithmeticError("複素円板の包み込みができない")
    h = _mid(R / 8)
    h = arb(math.floor(float(h) * TICKS)) / TICKS
    if tleft is not None and bool(h > tleft):
        h = tleft
    x = _up(h / R)
    tail = _up(x ** (order + 1) / (1 - x))
    grow = _up((R * (a0 + q)).exp())
    # Taylor 係数
    Ec = [[e] for e in E]
    Ic = [[] for _ in range(n)]
    wk = [[v] for v in w]
    vk = [[v - wc] for v in w]
    j = acb(0, 1)
    for k in range(order + 1):
        for i in range(n):
            Ic[i].append(sum((Y[i][m] * Ec[m][k] for m in range(n)), acb(0)).conjugate())
        if k == order:
            break
        for i in range(n):
            p = (acb_mat(1, k + 1, Ec[i]) * acb_mat(k + 1, 1, Ic[i][::-1]))[0, 0].real
            c = -p / s.M[i] - s.damp * wk[i][k]
            if k == 0:
                c += s.Pm[i] / s.M[i]
            Ec[i].append(j * (acb_mat(1, k + 1, [acb(v) for v in vk[i]]) * acb_mat(k + 1, 1, Ec[i][::-1]))[0, 0] / (k + 1))
            wk[i].append(c / (k + 1))
            vk[i].append(c / (k + 1))
    E2, w2, d2 = [], [], []
    for i in range(n):
        e, v, a = acb(0), arb(0), arb(0)
        for k in range(order, -1, -1):
            e = e * h + Ec[i][k]
            v = v * h + wk[i][k]
            a = a * h + wk[i][k] / (k + 1)
        re = _up(aE[i] * grow * tail)
        rv = _up(q * tail)
        E2.append(e + acb(arb(0, re), arb(0, re)))
        w2.append(v + arb(0, rv))
        d2.append(dl[i] + a * h + arb(0, _up(rv * h)))       # ∫(ω の剰余)
    return h, E2, w2, d2, q


def equilibrium(s: System):
    """除去後の釣り合い(角は最後の機械を 0)と、そろった速度。"""
    n = s.n
    Y = s.Y["post"]
    aE = [abs(e) for e in s.E0]
    damp = s.damp if bool(s.damp > 0) else arb(1)            # 減衰 0 では、速度の代わりに共通の加速度が未知数になる

    def parts(z):
        th = list(z[:n - 1]) + [arb(0)]
        return [acb(a * t.cos(), a * t.sin()) for a, t in zip(aE, th)], z[n - 1]

    def F(z):
        E, w = parts(z)
        return [s.Pm[i] - (E[i] * sum((Y[i][k] * E[k] for k in range(n)), acb(0)).conjugate()).real - damp * s.M[i] * w for i in range(n)]

    def J(z):
        E, _ = parts(z)
        rows = []
        for i in range(n):
            I = sum((Y[i][k] * E[k] for k in range(n)), acb(0))
            r = []
            for k in range(n - 1):
                dE = acb(0, 1) * E[k]
                v = E[i] * (Y[i][k] * dE).conjugate() + (dE * I.conjugate() if i == k else acb(0))
                r.append(-v.real)
            rows.append(r + [-damp * s.M[i]])
        return rows
    from scipy.optimize import fsolve
    f = lambda v: [float(x.mid()) for x in F([arb(float(a)) for a in v])]
    d0 = [float(e.arg().mid()) for e in s.E0]
    z0 = fsolve(f, [d0[i] - d0[-1] for i in range(n - 1)] + [0.0], xtol=1e-13)
    z = _newton(F, J, z0)
    if not all(float(abs(v).upper()) < math.pi for v in z[:n - 1]):
        raise ArithmeticError("釣り合いの角が ±180° を超えた")
    return z


def lyapunov(s: System, z):
    """V = yᵀPy < c なら釣り合いに戻る、という c と P。y = (相手機からの角のずれ n−1 個, 速度のずれ n 個)。"""
    from scipy.linalg import solve_continuous_lyapunov
    n = s.n
    d = 2 * n - 1
    Y = s.Y["post"]
    aE = [abs(e) for e in s.E0]
    th = list(z[:n - 1]) + [arb(0)]
    A = [[arb(0)] * d for _ in range(d)]
    for i in range(n - 1):
        A[i][n - 1 + i] = arb(1)
        A[i][d - 1] = arb(-1)
    c2 = arb(0)                                              # |剰余の成分| ≤ ½ Σ_j |Y_ij|E_iE_j/M_i·(y_i−y_j)²
    for i in range(n):
        row = arb(0)
        for k in range(n):
            if k == i:
                continue
            G, Bk = Y[i][k].real * aE[i] * aE[k], Y[i][k].imag * aE[i] * aE[k]
            t = th[i] - th[k]
            g = (-G * t.sin() + Bk * t.cos()) / s.M[i]       # dPe_i/d(θi−θk) ÷ M_i
            if i < n - 1:
                A[n - 1 + i][i] -= g
            if k < n - 1:
                A[n - 1 + i][k] += g
            row += abs(Y[i][k]) * aE[i] * aE[k] / s.M[i]     # (y_i−y_k)² ≤ 2|y|²
        c2 += row * row
        A[n - 1 + i][n - 1 + i] -= s.damp
    c2 = _up(c2.sqrt())
    Af = np.array([[float(v.mid()) for v in r] for r in A])
    # 角と速度の目盛りをそろえて、剰余に対する余裕を大きくする
    sc = np.r_[np.ones(n - 1), np.full(n, 1 / max(1.0, np.abs(np.linalg.eigvals(Af)).max()))]
    P = solve_continuous_lyapunov(Af.T, -np.diag(sc ** 2))
    P = 0.5 * (P + P.T)
    Pa, Aa = arb_mat([[arb(float(v)) for v in r] for r in P]), arb_mat(A)
    Q = -(Aa.transpose() * Pa + Pa * Aa)
    Sg = np.diag(sc ** 2)

    def pd(M):
        """対称行列が正定か。消去の軸が全部正(球の下限で)なら True。"""
        m = M.nrows()
        a = [[M[i, k] for k in range(m)] for i in range(m)]
        for k in range(m):
            if not bool(a[k][k] > 0):
                return False
            for i in range(k + 1, m):
                f = a[i][k] / a[k][k]
                for j in range(k, m):
                    a[i][j] -= f * a[k][j]
        return True

    def shift(M, W, t, sg=1):
        return arb_mat([[sg * (M[i, k] - arb(t) * arb(float(W[i, k]))) for k in range(d)] for i in range(d)])
    q = 0.98
    if not pd(shift(Q, Sg, q)):
        raise ArithmeticError("Lyapunov の式の右辺が負定でない")
    # 剰余は速度の成分だけ: |2yᵀP r| ≤ 2√V √(rᵀPr) ≤ 2√V √pw |r|、|r| ≤ c2 |y_δ|²。pw は P の速度の部分の最大固有値の上限
    pw = max(np.linalg.eigvalsh(P[n - 1:, n - 1:])) * 1.0001
    W = arb_mat([[arb(pw if i == k else 0) - arb(float(P[n - 1 + i, n - 1 + k])) for k in range(n)] for i in range(n)])
    if not (pd(Pa) and pd(W)):
        raise ArithmeticError("P の評価ができない")
    # V' ≤ −q yᵀS y + 2√pw c2 √V |y_δ|² ≤ −|y_δ|²(q − 2√pw c2 √V) − q|速度|²·sc² < 0 ⇔ √V < q/(2√pw c2)
    # (y_i−y_k)² ≤ 2|y_δ|² を使うので、½·2 = 1 で c2 のまま
    root = arb(q) / (2 * arb(pw).sqrt() * c2)
    return Pa, arb((root * root).lower())


def check(net: str, fault_bus: int, trip, damp: str, ticks: int, want: str, bits: int = 700, order: int = 90, tmax: float = 60.0,
          system: System | None = None, log=None) -> dict:
    """除去時間 ticks/2^40 秒の判定(want = 安定 / 脱調)を示せたら ok=True。"""
    t0 = time.time()
    old = ctx.prec
    ctx.prec = bits
    try:
        s = system or System(net, fault_bus, trip, damp)
        n = s.n
        z = equilibrium(s)
        sep = list(z[:n - 1]) + [arb(0)]
        E, w = list(s.E0), [arb(0)] * n
        dl = [e.arg() for e in E]
        left, k, wide = arb(ticks) / TICKS, 0, arb(0)
        two = 2 * arb.pi()
        while bool(left > 0):
            h, E, w1, d1, q = step(s, s.Y["fault"], E, w, dl, order, left)
            wide = wide.max(spread(dl, w, sep, h, q))
            w, dl = w1, d1
            left = arb(0) if h is left else left - h
            k += 1
        P, c = lyapunov(s, z) if want == "安定" else (None, None)
        t, ok = arb(0), False
        while float(t) < tmax:
            h, E, w1, d1, q = step(s, s.Y["post"], E, w, dl, order)
            wide = wide.max(spread(dl, w, sep, h, q))
            w, dl = w1, d1
            t += h
            k += 1
            if want == "脱調":
                if any(bool(abs(dl[i] - dl[j] - sep[i] + sep[j]) >= two) for i in range(n) for j in range(i)):
                    ok = True
                    break
            else:
                y = arb_mat(2 * n - 1, 1, [dl[i] - dl[-1] - sep[i] for i in range(n - 1)] + [v - z[n - 1] for v in w])
                if not bool(wide < two):                     # 途中で 2π 以上開いたかもしれない
                    break
                if bool((y.transpose() * P * y)[0, 0] < c):
                    ok = True
                    break
            if log and k % 100 == 0:
                log(f"  {k} 歩 t={float(t):.3f} 半径 {max(float(x.rad()) for x in dl):.1e}")
            if max(float(x.rad()) for x in w) > 1:
                break                                        # 桁が足りない
        return {"tc_ticks": ticks, "want": want, "ok": ok, "t_after": round(float(t), 3), "steps": k, "bits": bits, "order": order,
                "radius": float(max(float(x.rad()) for x in dl)), "seconds": round(time.time() - t0, 1)}
    finally:
        ctx.prec = old
