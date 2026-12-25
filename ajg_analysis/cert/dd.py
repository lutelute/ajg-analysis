"""double-double(約 32 桁)の球: 中心は 2 つの倍精度の和 (h + l)、半径 r は |真の値 − (h + l)| の上限。

足し算と掛け算の誤差は、誤差なし変換(two_sum・two_prod)で落とした分だけを、その場で数えて半径に入れる。
"""
from __future__ import annotations

import math

import numpy as np
from numba import njit

U = 2.0 ** -53
TINY = 1e-290


def split(x) -> tuple[float, float, float]:
    """arb → (h, l, r)。"""
    from flint import arb
    h = float(x.mid())
    l = float((x - arb(h)).mid())
    return h, l, float(abs(x - arb(h) - arb(l)).upper()) * (1 + 1e-14) + 1e-300


def splits(a):
    z = np.array([split(x) for x in a])
    return z[:, 0].copy(), z[:, 1].copy(), z[:, 2].copy()


def _tables():
    from flint import arb, ctx
    old, ctx.prec = ctx.prec, 300
    f, inv = arb(1), []
    for j in range(40):
        f = f * max(j, 1)
        inv.append(1 / f)
    a = splits(inv)
    pi2, P = arb.pi() / 2, []
    for _ in range(3):
        P.append(float(pi2.mid()))
        pi2 -= arb(P[-1])
    err = float(abs(pi2).upper())
    ctx.prec = old
    return a, np.array(P), err


(_FH, _FL, _FR), _P, _PERR = _tables()
_NF = 36            # 級数の項の数。|r| ≤ 0.8 で 0.8^36/36! < 1e-45


@njit(cache=True, inline="always")
def two_sum(a, b):
    s = a + b
    t = s - a
    return s, (a - (s - t)) + (b - t)


@njit(cache=True, inline="always")
def two_prod(a, b):
    p = a * b
    c = 134217729.0 * a
    ah = c - (c - a)
    al = a - ah
    c = 134217729.0 * b
    bh = c - (c - b)
    bl = b - bh
    return p, ((ah * bh - p) + ah * bl + al * bh) + al * bl


@njit(cache=True, inline="always")
def add(ah, al, bh, bl):
    """(h, l, この足し算の誤差の上限)"""
    s, e = two_sum(ah, bh)
    t = al + bl
    e2 = e + t
    er = U * (abs(t) + abs(e2)) * (1 + 8 * U)
    h, l = two_sum(s, e2)
    return h, l, er


@njit(cache=True, inline="always")
def mul(ah, al, bh, bl):
    p, e = two_prod(ah, bh)
    t1 = ah * bl
    t2 = al * bh
    t = t1 + t2
    e2 = e + t
    er = (U * (abs(t1) + abs(t2) + abs(t) + abs(e2)) + abs(al * bl)) * (1 + 16 * U) + TINY
    h, l = two_sum(p, e2)
    return h, l, er


@njit(cache=True)
def cossin(h, l):
    """点 h + l の cos と sin の球: (ch, cl, cr, sh, sl, sr)"""
    k = np.rint(h / 1.5707963267948966)
    er = abs(k) * _PERR
    for i in range(3):
        p, e = two_prod(k, _P[i])
        h, l, q = add(h, l, -p, -e)
        er += q
    ch, cl, cr, sh, sl, sr = 1.0, 0.0, 0.0, 0.0, 0.0, 0.0
    ph, pl, pr = 1.0, 0.0, 0.0              # r^j
    for j in range(1, _NF):
        a = abs(h) * (1 + 4 * U)
        oh = abs(ph)
        ph, pl, q = mul(ph, pl, h, l)
        pr = (pr * a + q) * (1 + 16 * U)
        th, tl, q = mul(ph, pl, _FH[j], _FL[j])
        tr = (pr * _FH[j] * (1 + 4 * U) + (oh * a + pr) * _FR[j] * (1 + 16 * U) + q) * (1 + 16 * U)
        if j % 4 >= 2:
            th, tl = -th, -tl
        if j % 2 == 0:
            ch, cl, q = add(ch, cl, th, tl)
            cr += (tr + q) * (1 + 64 * U)
        else:
            sh, sl, q = add(sh, sl, th, tl)
            sr += (tr + q) * (1 + 64 * U)
    er = (er + 1e-45) * (1 + 64 * U)        # 角の誤差と級数の残り
    cr = (cr + er) * (1 + 128 * U)
    sr = (sr + er) * (1 + 128 * U)
    q = int(k) % 4
    if q == 0:
        return ch, cl, cr, sh, sl, sr
    if q == 1:
        return -sh, -sl, sr, ch, cl, cr
    if q == 2:
        return -ch, -cl, cr, -sh, -sl, sr
    return sh, sl, sr, -ch, -cl, cr


@njit(cache=True)
def _acc(o, i, ah, al, ar, bh, bl, br, sg):
    """o[:, i] の球に sg·a·b を足す(o は 3 行: h, l, r)。"""
    h, l, e = mul(ah, al, bh, bl)
    h2, l2, e2 = add(o[0, i], o[1, i], sg * h, sg * l)
    o[0, i], o[1, i] = h2, l2
    o[2, i] += (abs(ah) * br * (1 + 4 * U) + ar * (abs(bh) * (1 + 4 * U) + br) + e + e2) * (1 + 32 * U)


@njit(cache=True)
def taylor(par, h0, l0, N):
    """点 h0 + l0 から出る解の、時間のテイラー係数 0..N の球(h, l, r、どれも (N+1, 2n))。par は dd の定数。"""
    K, L, im, D, P = par                    # K・L: (3, n, n)、ほか (3, n)
    n = len(h0) // 2
    x = np.zeros((N + 1, 3, 2 * n))
    c, s, p, q = np.zeros((N + 1, 3, n)), np.zeros((N + 1, 3, n)), np.zeros((N + 1, 3, n)), np.zeros((N + 1, 3, n))
    x[0, 0], x[0, 1] = h0, l0
    t = np.zeros((3, 1))
    inflate = 1 + 1e-12                     # 半径の足し算の丸め(項の数は 1000 以下)
    for i in range(n):
        c[0, 0, i], c[0, 1, i], c[0, 2, i], s[0, 0, i], s[0, 1, i], s[0, 2, i] = cossin(h0[i], l0[i])
    for k in range(N + 1):
        for i in range(n):
            for j in range(n):
                if j == i:
                    continue
                kh, kl, kr, lh, ll, lr = K[0, i, j], K[1, i, j], K[2, i, j], L[0, i, j], L[1, i, j], L[2, i, j]
                _acc(p[k], i, kh, kl, kr, c[k, 0, j], c[k, 1, j], c[k, 2, j], 1.0)
                _acc(p[k], i, lh, ll, lr, s[k, 0, j], s[k, 1, j], s[k, 2, j], -1.0)
                _acc(q[k], i, kh, kl, kr, s[k, 0, j], s[k, 1, j], s[k, 2, j], 1.0)
                _acc(q[k], i, lh, ll, lr, c[k, 0, j], c[k, 1, j], c[k, 2, j], 1.0)
            p[k, 2, i] *= inflate
            q[k, 2, i] *= inflate
        if k == N:
            break
        # 1/(k+1) を dd で
        g = 1.0 / (k + 1.0)
        a, b = two_prod(g, k + 1.0)
        gl = ((1.0 - a) - b) / (k + 1.0)
        gr = 4 * U * U * g
        for i in range(n):
            wi = n + i
            t[:] = 0.0
            _acc(t, 0, x[k, 0, wi], x[k, 1, wi], x[k, 2, wi], g, gl, gr, 1.0)
            x[k + 1, 0, i], x[k + 1, 1, i], x[k + 1, 2, i] = t[0, 0], t[1, 0], t[2, 0] * inflate
            t[:] = 0.0
            for l in range(k + 1):
                _acc(t, 0, x[l, 0, wi], x[l, 1, wi], x[l, 2, wi], s[k - l, 0, i], s[k - l, 1, i], s[k - l, 2, i], -1.0)
            u0, u1, u2 = t[0, 0], t[1, 0], t[2, 0] * inflate
            _acc(c[k + 1], i, u0, u1, u2, g, gl, gr, 1.0)
            t[:] = 0.0
            for l in range(k + 1):
                _acc(t, 0, x[l, 0, wi], x[l, 1, wi], x[l, 2, wi], c[k - l, 0, i], c[k - l, 1, i], c[k - l, 2, i], 1.0)
            u0, u1, u2 = t[0, 0], t[1, 0], t[2, 0] * inflate
            _acc(s[k + 1], i, u0, u1, u2, g, gl, gr, 1.0)
            t[:] = 0.0
            if k == 0:
                t[0, 0], t[1, 0], t[2, 0] = P[0, i], P[1, i], P[2, i]
            _acc(t, 0, D[0, i], D[1, i], D[2, i], x[k, 0, wi], x[k, 1, wi], x[k, 2, wi], -1.0)
            for l in range(k + 1):
                _acc(t, 0, c[l, 0, i], c[l, 1, i], c[l, 2, i], p[k - l, 0, i], p[k - l, 1, i], p[k - l, 2, i], -1.0)
                _acc(t, 0, s[l, 0, i], s[l, 1, i], s[l, 2, i], q[k - l, 0, i], q[k - l, 1, i], q[k - l, 2, i], -1.0)
            u0, u1, u2 = t[0, 0], t[1, 0], t[2, 0] * inflate
            t[:] = 0.0
            _acc(t, 0, u0, u1, u2, im[0, i], im[1, i], im[2, i], 1.0)
            u0, u1, u2 = t[0, 0], t[1, 0], t[2, 0] * inflate
            t[:] = 0.0
            _acc(t, 0, u0, u1, u2, g, gl, gr, 1.0)
            x[k + 1, 0, wi], x[k + 1, 1, wi], x[k + 1, 2, wi] = t[0, 0], t[1, 0], t[2, 0] * inflate
    return x


@njit(cache=True)
def polyval(x, h):
    """Σ x_k h^k(h は倍精度の数ちょうど)の球。Horner。(中心 h, 中心 l, 半径)"""
    N, d = x.shape[0] - 1, x.shape[2]
    oh, ol, or_ = x[N, 0].copy(), x[N, 1].copy(), x[N, 2].copy()
    for k in range(N - 1, -1, -1):
        for i in range(d):
            a, b, e = mul(oh[i], ol[i], h, 0.0)
            a, b, e2 = add(a, b, x[k, 0, i], x[k, 1, i])
            oh[i], ol[i] = a, b
            or_[i] = (or_[i] * abs(h) + e + e2 + x[k, 2, i]) * (1 + 32 * U)
    return oh, ol, or_
