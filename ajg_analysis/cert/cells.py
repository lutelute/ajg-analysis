"""除去時間の区間 [a, b] をまるごと包んで、全部の除去時間について安定か脱調かを示す。

集合の持ち方: x(s) = Σ_{k=0..K} P_k s^k + B·e、s∈[-1,1] は区間の中の位置、|e_i| ≤ r_i は誤差。

1 歩は φ(p(s) + B e) = φ(p(s)) + Dφ(ξ)·B e(平均値の定理)。φ(p(s)) は s の K 次の多項式の算術で時間のテイラー係数を出し、
K 次を越えた項は半径に落とす。Dφ は集合全体の球の上で包む(kernel.taylor の変分)。
"""
from __future__ import annotations

import math

import numpy as np
from numba import njit

from .kernel import (COND, GRID, RV, SLIP, STABLE, TINY, TWO_PI_UP, U, UNDECIDED, _maxh, _mm, _orth, _polyval,
                     _solve_box, advance, cossin, enclose, fin, hull, taylor)


@njit(cache=True)
def _pmul(o, a, b, K, sg, nt):
    """o += sg·a·b。a・b・o は [係数 0..K, 半径 (K+1), |項| の和 (K+2)]。K 次を越えた項は半径へ(|s| ≤ 1)。nt は項の数。"""
    ra, rb = a[K + 1], b[K + 1]
    sa = 0.0
    sb = 0.0
    for i in range(K + 1):
        ai = a[i]
        sa += abs(ai)
        sb += abs(b[i])
        for j in range(K + 1):
            p = ai * b[j]
            if i + j <= K:
                o[i + j] += sg * p
                o[K + 2] += abs(p)
            else:
                o[K + 1] += abs(p)
    o[K + 1] += sa * rb + ra * (sb + rb)


@njit(cache=True)
def _close(o, K, nt):
    """積和を閉じて、半径だけの球に直す。nt は足した積の数(1 つの積に (K+1)² 項以下)。"""
    m = nt * (K + 1) * (K + 1)
    o[K + 1] = (o[K + 1] + (m + 3) * U * o[K + 2] + TINY) * (1.0 + (m + 16) * 4 * U)
    o[K + 2] = 0.0


@njit(cache=True)
def _cossin_poly(p, K):
    """多項式 p(s) + 半径 の cos と sin。v = p − p0 について cos(p0+v) をテイラー展開し、K 次まで残す。"""
    c0, cr, s0, sr = cossin(p[0], p[K + 1])
    C, S = np.zeros(K + 3), np.zeros(K + 3)
    C[0], S[0] = c0, s0
    C[K + 1], S[K + 1] = cr, sr
    v = np.zeros(K + 3)
    v[1:K + 1] = p[1:K + 1]
    av = 0.0
    for k in range(1, K + 1):
        av += abs(v[k])
    av *= 1 + 32 * U
    w = np.zeros(K + 3)
    w[0] = 1.0
    f = 1.0
    amp = 0.0                               # Σ |v|^j/j!(係数の半径 cr・sr に掛かる)
    tail = 1.0
    c1, s1 = np.zeros(K + 3), np.zeros(K + 3)
    c1[0], s1[0] = c0, s0
    ab = 0.0
    for j in range(1, K + 9):
        z = np.zeros(K + 3)
        _pmul(z, w, v, K, 1.0, 1)
        _close(z, K, 1)
        w = z                               # w = v^j(K 次まで + 半径)
        f *= j                              # 18! まで誤差なし
        tail = tail * av / j
        amp += tail
        cj, sj = (c0, s0) if j % 2 == 0 else (-s0, c0)       # j 階微分: cos → −sin → −cos …、sin → cos → −sin …
        g = 1.0 if j % 4 in (0, 1) else -1.0
        for k in range(K + 1):
            c1[k] += g * cj * w[k] / f
            s1[k] += g * sj * w[k] / f
            ab += abs(w[k]) / f
        c1[K + 1] += w[K + 1] / f
        s1[K + 1] += w[K + 1] / f
    tail = tail * av                        # 残り Σ_{j>J} |v|^j/j! ≤ tail·(1 + …)
    ex = (tail * 1.2 + (cr + sr) * amp + 64 * U * (1 + ab)) * (1 + 1e-12) if av < 1.0 else 1e300
    for k in range(K + 1):
        C[k], S[k] = c1[k], s1[k]
    C[K + 1] = (cr + c1[K + 1] + ex) * (1 + 1e-12)
    S[K + 1] = (sr + s1[K + 1] + ex) * (1 + 1e-12)
    return C, S


@njit(cache=True)
def taylor_poly(par, P, K, N):
    """p(s) から出る解の、時間のテイラー係数 0..N。戻り値の形は (N+1, 2n, K+3)(係数 0..K、半径、作業用)。"""
    Km, Kr, Lm, Lr, im, ir, Dm, Dr, Pm, Pr = par
    n = P.shape[0] // 2
    x = np.zeros((N + 1, 2 * n, K + 3))
    c, s, p, q = np.zeros((N + 1, n, K + 3)), np.zeros((N + 1, n, K + 3)), np.zeros((N + 1, n, K + 3)), np.zeros((N + 1, n, K + 3))
    x[0] = P
    for i in range(n):
        c[0, i], s[0, i] = _cossin_poly(P[i], K)
    con = np.zeros(K + 3)
    for k in range(N + 1):
        for i in range(n):
            for j in range(n):
                if i == j:
                    continue
                a, ar, b, br = Km[i, j], Kr[i, j], Lm[i, j], Lr[i, j]
                sc = c[k, j, K + 1]
                ss = s[k, j, K + 1]
                ac = sc
                as_ = ss
                for e in range(K + 1):
                    u1, u2 = a * c[k, j, e], b * s[k, j, e]
                    v1, v2 = a * s[k, j, e], b * c[k, j, e]
                    p[k, i, e] += u1
                    p[k, i, e] -= u2
                    q[k, i, e] += v1
                    q[k, i, e] += v2
                    p[k, i, K + 2] += abs(u1) + abs(u2)
                    q[k, i, K + 2] += abs(v1) + abs(v2)
                    ac += abs(c[k, j, e])
                    as_ += abs(s[k, j, e])
                p[k, i, K + 1] += abs(a) * sc + ar * ac + abs(b) * ss + br * as_
                q[k, i, K + 1] += abs(a) * ss + ar * as_ + abs(b) * sc + br * ac
            _close(p[k, i], K, 2 * n)
            _close(q[k, i], K, 2 * n)
        if k == N:
            break
        kk = k + 1.0
        for i in range(n):
            w = n + i
            for e in range(K + 1):
                x[k + 1, i, e] = x[k, w, e] / kk
            sa = 0.0
            for e in range(K + 1):
                sa += abs(x[k + 1, i, e])
            x[k + 1, i, K + 1] = (x[k, w, K + 1] / kk + 2 * U * sa + TINY) * (1 + 64 * U)
            for tgt, src, sg in ((c, s, -1.0), (s, c, 1.0)):
                con[:] = 0.0
                for l in range(k + 1):
                    _pmul(con, x[l, w], src[k - l, i], K, sg, 1)
                _close(con, K, k + 1)
                sa = 0.0
                for e in range(K + 1):
                    tgt[k + 1, i, e] = con[e] / kk
                    sa += abs(tgt[k + 1, i, e])
                tgt[k + 1, i, K + 1] = (con[K + 1] / kk + 2 * U * sa + TINY) * (1 + 64 * U)
            con[:] = 0.0
            for l in range(k + 1):
                _pmul(con, c[l, i], p[k - l, i], K, -1.0, 1)
                _pmul(con, s[l, i], q[k - l, i], K, -1.0, 1)
            sa = x[k, w, K + 1]
            for e in range(K + 1):
                u1 = Dm[i] * x[k, w, e]
                con[e] -= u1
                con[K + 2] += abs(u1)
                sa += abs(x[k, w, e])
            con[K + 1] += abs(Dm[i]) * x[k, w, K + 1] + Dr[i] * sa
            if k == 0:
                con[0] += Pm[i]
                con[K + 2] += abs(Pm[i])
                con[K + 1] += Pr[i]
            _close(con, K, 2 * k + 6)
            sa = 0.0
            sb = 0.0
            for e in range(K + 1):
                x[k + 1, w, e] = con[e] * im[i] / kk
                sa += abs(x[k + 1, w, e])
                sb += abs(con[e])
            x[k + 1, w, K + 1] = (((abs(im[i]) + ir[i]) * con[K + 1] + ir[i] * sb) / kk + 4 * U * sa + TINY) * (1 + 64 * U)
    return x


@njit(cache=True)
def _hull(P, B, r, K, ref):
    """集合の球(中心, 半径)。ref ≥ 0 なら角は基準機からの相対。"""
    d = P.shape[0]
    n = d // 2
    m, o = np.zeros(d), np.zeros(d)
    for i in range(d):
        g = ref >= 0 and i < n
        if g and i == ref:
            continue
        s = 0.0
        for k in range(1, K + 1):
            s += abs(P[i, k] - (P[ref, k] if g else 0.0))
        for j in range(d):
            s += abs(B[i, j] - (B[ref, j] if g else 0.0)) * r[j]
        m[i] = P[i, 0] - (P[ref, 0] if g else 0.0)
        o[i] = (s + 2 * U * abs(m[i]) + TINY) * (1 + (d + K + 12) * 4 * U)
    return m, o


@njit(cache=True)
def _ref(P, B, r, K):
    best, q = 1e300, 0
    n = P.shape[0] // 2
    for i in range(n):
        _, o = _hull(P, B, r, K, i)
        if o[:n].max() < best:
            best, q = o[:n].max(), i
    return q


@njit(cache=True)
def _step(par, P, B, R, r, T, Ti, K, N, tol, hmax):
    """区間の集合の 1 歩。戻り値: (ok, h, P, B, R, r, Zm, Zr)"""
    d = P.shape[0]
    n = d // 2
    q = _ref(P, B, r, K)
    mr, X = _hull(P, B, r, K, q)
    bm, br, vm, vr = taylor(par, mr[:n], X[:n], mr[n:], X[n:], B, np.zeros((d, d)), N)
    want = tol + 1e-4 * r.max() + 1e-7 * X.max()
    x = taylor_poly(par, P, K, N)
    h = min(_maxh(x[:, :, 0], x[:, :, 1], vm, N, want, hmax), hmax)
    ok = done = False
    rv0 = 1e-7
    for _ in range(24):
        h = math.floor(h * GRID) / GRID
        if not h > 0:
            break
        ok, Zm, Zr, rz, rv = enclose(par, bm, br, vm, vr, h, N, 1)
        if not ok:
            h *= 0.6
            continue
        qq = max(rz.max() / want, rv.max() / rv0)
        if qq <= 1.0:
            done = True
            break
        h *= max(0.4, 0.9 * qq ** (-1.0 / (N + 1)))
    if not done:                            # 回数が尽きたら失敗にする(kernel.advance と同じ)
        return False, 0.0, P, B, R, r, mr, X
    # φ(p(s)): 係数ごとに Σ_k x_k h^k
    P2 = np.zeros((d, K + 3))
    fr = np.zeros(d)
    for i in range(d):
        sr = 0.0
        sa = 0.0
        H = 1.0
        for k in range(N + 1):
            for e in range(K + 1):
                u = x[k, i, e] * H
                P2[i, e] += u
                sa += abs(u) * (2 * k + 4)
            sr += x[k, i, K + 1] * H
            H = H * h
        fr[i] = (sr + rz[i] + (N + K + 8) * U * sa + TINY) * (1 + (4 * N + 32) * 4 * U)
    Jm, Jr = _polyval(vm.reshape(N + 1, d * d), vr.reshape(N + 1, d * d), h, N, 0)
    Bm, Br = Jm.reshape(d, d), (Jr.reshape(d, d) + rv) * (1 + 4 * U)
    y, yr = np.zeros((d, d + 1)), np.zeros((d, d + 1))
    y[:, :d], yr[:, :d] = Bm, Br
    yr[:, d] = fr
    B2, flat = Bm.copy(), True
    Mb = _mm(Ti, Bm)
    if np.isfinite(Mb).all():
        scale = math.sqrt((Mb ** 2).sum())
        if scale > 0 and abs(np.linalg.det(Mb / scale * math.sqrt(d))) > 1e-30:
            R2 = np.linalg.inv(Bm)
            flat = not (scale * math.sqrt((_mm(R2, T) ** 2).sum()) < COND * d)
    if flat:
        Q = _orth(Mb, r + 1e-300)
        B2, R2 = _mm(T, Q), _mm(Q.T.copy(), Ti)
    qm, qr, g = _solve_box(R2, B2, y, yr)
    r2 = np.zeros(d)
    big = 0.0
    for i in range(d):
        s = abs(qm[i, d]) + qr[i, d]
        for j in range(d):
            s += (abs(qm[i, j]) + qr[i, j]) * r[j]
        r2[i] = s * (1 + (d + 8) * 4 * U)
        big = max(big, r2[i])
    for i in range(d):
        r2[i] = (r2[i] + g * big) * (1 + 16 * U)
    if not np.isfinite(r2).all():
        return False, 0.0, P, B, R, r, mr, X
    return True, h, P2, B2, R2, r2, Zm, Zr


@njit(cache=True)
def _dev(n, m, o, sm, sr, low):
    """対の相差角の、釣り合いからのずれの下限の最大(low)か上限の最大。m・o は角の球(対の差は独立とみる)。"""
    best = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            c = (m[i] - m[j]) - (sm[i] - sm[j])
            e = (4 * U * (abs(m[i]) + abs(m[j]) + abs(sm[i]) + abs(sm[j])) + sr[i] + sr[j] + o[i] + o[j]) * (1 + 32 * U)
            best = max(best, abs(c) - e if low else (abs(c) + e) * (1 + 8 * U))
    return best


@njit(cache=True)
def _lyap(n, P, B, r, K, sm, sr, wm, wr, G):
    """|G z| の上限(kernel._lyap と同じ。s の多項式の係数ごとに |G T P_k| を足す)。"""
    d = 2 * n - 1
    l = n - 1
    nc = K + 2 * n
    zc, ze, T = np.zeros(d), np.zeros(d), np.zeros((d, nc))
    for i in range(d):
        a = i if i < l else n + (i - l)
        ref = i < l
        zc[i] = P[a, 0] - (P[l, 0] if ref else 0.0) - (sm[i] - sm[l] if ref else wm)
        if ref:
            ze[i] = (6 * U * (abs(P[a, 0]) + abs(P[l, 0]) + abs(sm[i]) + abs(sm[l])) + sr[i] + sr[l]) * (1 + 16 * U)
        else:
            ze[i] = (2 * U * abs(zc[i]) + wr) * (1 + 16 * U)
        for k in range(1, K + 1):
            T[i, k - 1] = P[a, k] - (P[l, k] if ref else 0.0)
        for k in range(2 * n):
            T[i, K + k] = (B[a, k] - (B[l, k] if ref else 0.0)) * r[k]
    tot = 0.0
    for i in range(d):
        s = 0.0
        a = 0.0
        e = 0.0
        for j in range(d):
            p = G[i, j] * zc[j]
            s += p
            a += abs(p)
            e += abs(G[i, j]) * ze[j]
        v = abs(s) + fin(e, a, d)
        for k in range(nc):
            s = 0.0
            a = 0.0
            for j in range(d):
                p = G[i, j] * T[j, k]
                s += p
                a += abs(p)
            v += abs(s) + fin(0.0, a, d + 3)
        v *= 1 + (nc + 12) * 4 * U
        tot += v * v
    return math.sqrt(tot) * (1 + (d + 8) * 4 * U)


@njit(cache=True)
def prove_range(pf, pp, pfd, d0, ta, tb, sep, G, rho, T, Ti, K, N, tol, hmax, tmax, wide):
    """[ta, tb] の全部の除去時間について安定(1)か脱調(2)を示す。示せなければ 0。引数は kernel.prove_cell と同じ。

    戻り値: (判定, 除去からの時刻, 歩数, 相差角の開きの上限)
    """
    n = d0.shape[1]
    d = 2 * n
    sm, sr, wm, wr = sep
    tm, hw = 0.5 * (ta + tb), 0.5 * (tb - ta)
    m, ml, C, B, R, r = np.zeros(d), np.zeros(d), np.zeros(d), np.eye(d), np.eye(d), np.zeros(d)
    m[:n], ml[:n], r[:n] = d0[0], d0[1], d0[2]
    t = 0.0
    k = 0
    dev = 0.0                               # 相差角の開きの上限。事故の始まりから、全部の時刻で見る
    while t < tm:
        ok, h, m, ml, C, B, R, r, Zm, Zr = advance(pf, pfd, m, ml, C, B, R, r, T, Ti, N, N, 1e-15, tm - t, hmax)
        k += 1
        if not ok or k > 100000:
            return UNDECIDED, 0.0, k, 0.0
        t += h
        dev = max(dev, _dev(n, Zm, Zr, sm, sr, False))
    X = hull(m, C, B, r)
    for i in range(d):
        X[i] = (X[i] + abs(ml[i])) * (1 + 4 * U)
    E0 = np.zeros((d, 0))
    am, ar, em, er = taylor(pf, m[:n], X[:n], m[n:], X[n:], E0, E0, N)
    ok, Zm, Zr, rz, _ = enclose(pf, am, ar, em, er, max(hw, 1e-12), N, 2)
    if not ok:
        return UNDECIDED, 0.0, k, 0.0
    dev = max(dev, _dev(n, Zm, Zr, sm, sr, False))
    P = np.zeros((d, K + 3))
    y, yr = np.zeros((d, 1)), np.zeros((d, 1))
    P[:, 0] = m
    H = 1.0
    for e in range(1, N + 1):
        H = H * hw
        for i in range(d):
            if e <= K:
                P[i, e] = am[e, i] * H
                yr[i, 0] += ar[e, i] * H + (2 * e + 4) * U * abs(P[i, e])
            else:
                yr[i, 0] += (abs(am[e, i]) + ar[e, i]) * H * (1 + (2 * e + 4) * U)
    for i in range(d):                      # C は事故中 0。中心の下の桁 ml もここへ
        yr[i, 0] = (yr[i, 0] + rz[i] + abs(ml[i]) + abs(C[i]) + TINY) * (1 + 256 * U)
    _, qr, g = _solve_box(R, B, y, yr)
    r = (r + qr[:, 0] + g * qr[:, 0].max()) * (1 + 32 * U)
    t = 0.0
    while t < tmax:
        ok, h, P, B, R, r, Zm, Zr = _step(pp, P, B, R, r, T, Ti, K, N, tol, hmax)
        k += 1
        if not ok:
            return UNDECIDED, t, k, dev
        t += h
        dev = max(dev, _dev(n, Zm, Zr, sm, sr, False))
        for i in range(n):                  # 対ごとに、その相手を基準にした球で見る
            mm, o = _hull(P, B, r, K, i)
            for j in range(n):
                if j == i:
                    continue
                c = mm[j] - (sm[j] - sm[i])
                e = (4 * U * (abs(P[i, 0]) + abs(P[j, 0]) + abs(sm[i]) + abs(sm[j])) + sr[i] + sr[j] + o[j]) * (1 + 32 * U)
                if abs(c) - e >= TWO_PI_UP:
                    return SLIP, t, k, dev
        _, X = _hull(P, B, r, K, 0)
        if X.max() > wide:
            return UNDECIDED, t, k, dev
        if rho > 0 and dev < 6.283185307179586 and _lyap(n, P, B, r, K, sm, sr, wm, wr, G) < rho:
            return STABLE, t, k, dev
    return UNDECIDED, t, k, dev


def cover(p, a: float, b: float, w0: float = 4e-4, wmin: float = 2e-6, K: int = 6, N: int = 20, tol: float = 1e-14,
          hmax: float = 0.1, tmax: float = 200.0, wide: float = 3.0, log=None) -> dict:
    """[a, b] を端から順に小さい区間で覆い、区間ごとに安定か脱調かを証明する(p は prove.problem の戻り値)。

    幅 wmin でも示せない所は「未決」として残す。同じ判定の続く区間はまとめて返す。隣り合う区間は端を共有するので、
    判定の付いた区間の中に抜けは無い。
    """
    import time

    from . import prove as P
    sep, G, rho = P._sep(p)
    t0 = time.time()
    a, b = P.snap(a), P.snap(b)
    q = 1.0 / GRID
    x, w, n = a, w0, 0
    runs = []                                             # [判定, 左端, 右端, 区間の数, 脱調までの最長/安定までの最長, 相差角の最大]
    while x < b:
        y = min(b, x + max(q, math.floor(w / q) * q))
        # 中点が格子に載るように、幅は格子の偶数個にする
        if round((y - x) / q) % 2 and y - x > q:
            y -= q
        v, t, _, dev = prove_range(p.par[0], p.par[1], p.par[2], p.par[4], x, y, sep, G, rho, *p.frame, K, N, tol, hmax, tmax, wide)
        n += 1
        if v == UNDECIDED and y - x > wmin:
            w = max(wmin, (y - x) * 0.7)
            continue
        if runs and {runs[-1][0], v} == {STABLE, SLIP}:                     # 端の点 x が両方に入ってしまう
            raise ArithmeticError(f"{p.id}: 除去時間 {x} が安定と脱調の両方になった")
        if runs and runs[-1][0] == v:
            r = runs[-1]
            r[2], r[3], r[4], r[5] = y, r[3] + 1, max(r[4], t), max(r[5], dev)
        else:
            runs.append([v, x, y, 1, t, dev])
            if log:
                log(f"{p.id} D/M={p.damp} {x:.6f} から {P.VERDICT[v]}(幅 {y - x:.1e}、{time.time() - t0:.0f} s)")
        x = y
        w = min(w0, w * (1.0 if v == UNDECIDED else 1.12))
    return {"id": p.id, "damp": p.damp, "range": [a, b], "runs": _rows(runs), "cells_tried": n, "seconds": round(time.time() - t0, 1),
            "data": P.data_hash(p.net), "code": P.code_hash(), "poly_degree": K, "wmin": wmin}


def _rows(runs) -> list[dict]:
    from . import prove as P
    out = []
    for v, u, y, k, t, dev in runs:
        r = {"verdict": P.VERDICT[v], "from": u, "to": y, "cells": k}
        if v != UNDECIDED:
            r["t_after_max"] = P.up(t, 3)
        if v == STABLE:
            r["max_sep_deg"] = P.up(math.degrees(dev), 2)
        out.append(r)
    return out


def refine(p, cov: dict, wmin: float = 1e-7, log=None, **kw) -> dict:
    """cover の結果の「未決」の所だけを、もっと細かい区間で覆い直す。"""
    rows, t, n = [], 0.0, 0
    for r in cov["runs"]:
        part = [r]
        if r["verdict"] == "未決":
            q = cover(p, r["from"], r["to"], w0=cov.get("wmin", 2e-6), wmin=wmin, log=log, **kw)
            part, t, n = q["runs"], t + q["seconds"], n + q["cells_tried"]
        for x in part:
            if rows and rows[-1]["verdict"] == x["verdict"]:
                y = rows[-1]
                y["to"], y["cells"] = x["to"], y["cells"] + x["cells"]
                for k in ("t_after_max", "max_sep_deg"):
                    if k in x:
                        y[k] = max(y[k], x[k])
            else:
                rows.append(dict(x))
    return {**cov, "runs": rows, "cells_tried": cov["cells_tried"] + n, "seconds": round(cov["seconds"] + t, 1), "wmin": wmin}
