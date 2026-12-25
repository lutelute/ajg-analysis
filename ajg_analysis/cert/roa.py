"""釣り合いに必ず戻る範囲(閉じた式)。

z = (θ_i − θ*_i (i<n), ω_i − ω∞) と y = G z をとる。除去の後の式は  ż = A z + N(z)、N は速度の行だけにあり

    N_i = −(1/M_i) R_i,   |R_i| ≤ ½ Σ_j a_ij θ_ij²,   a_ij = E_i E_j |Y_ij|     (sin・cos の 2 階微分は 1 以下)

V = |y|² の時間微分は  V̇ ≤ −λ|y|² + Γ|y|³、ここで

    λ = −λ_max(G A G⁻¹ + (G A G⁻¹)ᵀ),   Γ = λ_max( Σ_i (‖G e_ωi‖/M_i) Σ_j a_ij w_ijᵀ w_ij ),   θ_ij = w_ij y

なので |y| < ρ = λ/Γ に入った解は、指数的に釣り合いへ戻る。λ の下限と Γ の上限は Arb の球で出す。
"""
from __future__ import annotations

from dataclasses import dataclass

import numpy as np
from flint import arb, arb_mat, ctx
from scipy.optimize import minimize

from .enclose import PREC, Exact, ball, balls, equilibrium


@dataclass
class Basin:
    sep: tuple            # kernel に渡す (δ* 中心, 半径, ω∞ 中心, 半径)
    G: np.ndarray
    rho: float
    lam: float
    gam: float


def _floats(x: Exact):
    n = x.n
    K = np.array([[float(x.Kp[i, j].mid()) for j in range(n)] for i in range(n)])
    L = np.array([[float(x.Lp[i, j].mid()) for j in range(n)] for i in range(n)])
    f = lambda v: np.array([float(a.mid()) for a in v])  # noqa: E731
    return K, L, f(x.Pp), f(x.im), f(x.D), f(x.d0)


def sep_float(x: Exact) -> np.ndarray:
    """事故の前の角から始めたニュートン法(刻みの制限つき)の釣り合い。無ければ RuntimeError。"""
    K, L, P, im, D, d0 = _floats(x)
    n = x.n
    if not D.any():
        D = 1 / im                          # 減衰 0: ω∞ の代わりに共通の加速度
    v = np.r_[d0[:-1] - d0[-1], 0.0]
    for _ in range(200):
        t = np.r_[v[:-1], 0.0]
        a = t[:, None] - t[None]
        F = P - D * v[-1] - (K * np.cos(a) + L * np.sin(a)).sum(1)
        g = -K * np.sin(a) + L * np.cos(a)
        J = g.copy()
        np.fill_diagonal(J, 0)
        J[np.arange(n), np.arange(n)] = -g.sum(1) + np.diag(g)
        J = np.c_[J[:, :-1], -D]
        s = np.linalg.solve(J, -F)
        v = v + s * min(1.0, 0.3 / max(np.abs(s[:-1]).max(), 1e-300))
        if np.abs(s).max() < 1e-13:
            return v
    raise RuntimeError("除去の後の釣り合いが見つからない")


def modal(x: Exact, sep: np.ndarray | None = None) -> tuple[np.ndarray, np.ndarray]:
    """揺れの固有モードの座標 T(状態 = T y)とその逆。包みの直交化に使う近似の行列。sep を省くと事故の前の角で作る。"""
    K, L, P, im, D, d0 = _floats(x)
    t = d0 if sep is None else np.r_[sep[:-1], 0.0]
    a = t[:, None] - t[None]
    g = -K * np.sin(a) + L * np.cos(a)
    g = (g + g.T) / 2
    M = 1 / im
    H = np.diag(g.sum(1) - np.diag(g)) - (g - np.diag(np.diag(g)))
    s = np.sqrt(M / M.mean())
    w2, X = np.linalg.eigh(H / np.outer(s, s) / M.mean())
    w = np.sqrt(np.maximum(w2, 1.0))
    Z = np.zeros_like(X)
    T = np.block([[X / s[:, None], Z], [Z, X / s[:, None] * w]])
    Ti = np.block([[X.T * s, Z], [Z, X.T * s / w[:, None]]])
    return T, Ti


def _gershgorin_max(S: arb_mat) -> arb:
    """対称な球の行列の最大固有値の上限。"""
    n = S.nrows()
    best = None
    for i in range(n):
        v = S[i, i]
        for j in range(n):
            if j != i:
                v += abs(S[i, j])
        u = v.upper()
        best = u if best is None or bool(u > best) else best
    return best


def basin(x: Exact) -> Basin:
    """釣り合いの証明と、戻る範囲の半径。減衰が 0 の機があると λ > 0 にならず、RuntimeError。"""
    ctx.prec = PREC
    n = x.n
    d = 2 * n - 1
    ths, winf = equilibrium(x, sep_float(x))
    # 線形化(球)
    A = arb_mat(d, d)
    a_ij = [[arb(0)] * n for _ in range(n)]
    for i in range(n - 1):
        A[i, n - 1 + i] = 1
        A[i, d - 1] -= 1
    for i in range(n):
        for j in range(n):
            if j == i:
                continue
            t = ths[i] - ths[j]
            g = -x.Kp[i, j] * t.sin() + x.Lp[i, j] * t.cos()
            a_ij[i][j] = (x.Kp[i, j] ** 2 + x.Lp[i, j] ** 2).sqrt()
            if i < n - 1:
                A[n - 1 + i, i] -= x.im[i] * g
            if j < n - 1:
                A[n - 1 + i, j] += x.im[i] * g
        A[n - 1 + i, n - 1 + i] -= x.im[i] * x.D[i]
    Af = np.array([[float(A[i, j].mid()) for j in range(d)] for i in range(d)])
    lamf, T = np.linalg.eig(Af)
    if lamf.real.max() >= -1e-9:
        raise RuntimeError(f"釣り合いが漸近安定でない(固有値の実部の最大 {lamf.real.max():.2e})")
    cols, blocks = [], []
    M = 1 / np.array([float(v.mid()) for v in x.im])
    for k in np.argsort(-np.abs(lamf.imag)):
        if lamf[k].imag < 0:
            continue
        v = T[:, k]
        v = v / np.sqrt((M * np.abs(v[n - 1:]) ** 2).sum())
        cols += [v.real] if lamf[k].imag == 0 else [v.real, v.imag]
        blocks += [len(blocks) and blocks[-1] + 1] * (1 if lamf[k].imag == 0 else 2)
    blocks = np.array(blocks)
    T = np.array(cols).T
    Ti = np.linalg.inv(T)
    aF = np.array([[float(v.mid()) for v in r] for r in a_ij])
    pr = [(i, j) for i in range(n) for j in range(n) if i != j]

    def gamma(s):
        G, Gi = Ti * s[:, None], T / s
        W = np.vstack([Gi[:n - 1], np.zeros(d)])
        w = np.array([W[i] - W[j] for i, j in pr])
        c = np.array([np.linalg.norm(G[:, n - 1 + i]) / M[i] * aF[i, j] for i, j in pr])
        return np.linalg.eigvalsh((w * c[:, None]).T @ w)[-1], G

    nb = blocks.max() + 1
    # 全体の動きのモードは Γ に効かず倍率が走るので、倍率のばらつきに罰則をつける(どの倍率でも証明は成り立つ)
    f = lambda u: np.log(gamma(np.exp(u - u.mean())[blocks])[0]) + 0.02 * ((u - u.mean()) ** 2).sum()  # noqa: E731
    u = minimize(f, np.zeros(nb), method="Nelder-Mead", options={"maxiter": 400 * nb, "xatol": 1e-3, "fatol": 1e-4}).x
    _, G = gamma(np.exp(u - u.mean())[blocks])
    # ここから厳密: G は倍精度の値をそのまま「決めた行列」とみなす
    Ga = arb_mat(d, d, [arb(float(v)) for v in G.ravel()])
    Gi = Ga.inv()
    S = Ga * A * Gi
    S = arb_mat(d, d, [S[i, j] + S[j, i] for i in range(d) for j in range(d)])
    lam = -_gershgorin_max(S)
    W = arb_mat(d, d)
    rows = [[Gi[i, k] for k in range(d)] if i < n - 1 else [arb(0)] * d for i in range(n)]
    for i in range(n):
        nrm = sum((Ga[k, n - 1 + i] ** 2 for k in range(d)), arb(0)).sqrt() * x.im[i]
        for j in range(n):
            if j == i:
                continue
            w = [rows[i][k] - rows[j][k] for k in range(d)]
            c = nrm * a_ij[i][j]
            for p in range(d):
                cp = c * w[p]
                for q in range(d):
                    W[p, q] += cp * w[q]
    Wf = np.array([[float(W[i, j].mid()) for j in range(d)] for i in range(d)])
    _, X = np.linalg.eigh((Wf + Wf.T) / 2)
    Xa = arb_mat(d, d, [arb(float(v)) for v in X.ravel()])
    XtX = Xa.transpose() * Xa
    off = max(float(sum((abs(XtX[i, j] - int(i == j)) for j in range(d)), arb(0)).upper()) for i in range(d))
    gam = _gershgorin_max(Xa.transpose() * W * Xa) / (1 - arb(off * (1 + 1e-10)))       # ‖X⁻¹‖² ≤ 1/(1 − ‖XᵀX − I‖)
    if not bool(lam > 0):
        raise RuntimeError("λ > 0 を示せない(減衰が足りない)")
    rho = float((lam / gam).lower()) * (1 - 1e-12)
    dm, dr = balls(ths)
    wm, wr = ball(winf)
    # kernel は δ* を事故の前と同じ葉で見るので、相差角だけを使う(δ*_n = 0 と置いてよい)
    return Basin((dm, dr, wm, wr), G, rho, float(lam.lower()), float(gam.upper()))
