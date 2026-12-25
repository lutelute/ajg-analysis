"""動揺の式の解を、丸めの誤差まで含めて包む積分(テイラー法 + 平均値形 + Lohner の QR)。numba で動く。

数の持ち方は「中心 m と半径 r の球」。基本演算は IEEE 754 の最近接丸めで、1 回の誤差は |fl| · U 以下(U = 2^-53)。
積和は中心をふつうに足し、半径に (項の数 + 3)·U·Σ|項| を足して包む(足す順番によらない、FMA でも成り立つ)。
libm の sin・cos は使わない(自前の級数で包む)。fastmath は使わない。

集合の持ち方: x = m + C·s + B·e(s∈[-1,1] は除去時間の中の位置、|e_i| ≤ r_i は誤差)。
中心 m だけは double-double(dd.py、約 32 桁)で運ぶ。時刻は 2^-40 秒の格子に載せるので、足し算に丸めが無い。
"""
from __future__ import annotations

import math

import numpy as np
from numba import njit

from . import dd

GRID = 2.0 ** 40                                # 時刻の格子(1/s)
U = 2.0 ** -53
TINY = 1e-290
PIO2_1 = float.fromhex("0x1.921fb544p+0")       # π/2 の上の 33 bit
PIO2_2 = float.fromhex("0x1.0b4611a6p-34")      # 次の 33 bit
PIO2_3 = float.fromhex("0x1.3198a2e037073p-69")  # 残り
PIO2_ERR = 1e-36                                # 3 つの和と π/2 の差の上限(試験で確かめる)
TWO_PI_UP = 6.283185307179587                   # 2π より大きい double

RV = 1e-11                                      # 1 歩で入る変分の剰余の目安(条件数の倍だけ効くので小さくする)
COND = 200.0                                    # 直交化し直す目安(固有モードの座標での条件数)

UNDECIDED, STABLE, SLIP = 0, 1, 2


@njit(cache=True)
def fin(sr, sa, cnt):
    """積和の半径を閉じる。sr: 半径の和、sa: |項| の和、cnt: 項の数。"""
    return (sr + (cnt + 3) * U * sa + TINY) * (1.0 + (cnt + 8) * 4 * U)


@njit(cache=True)
def cossin(xm, xr):
    """球 x の cos と sin の球。(cm, cr, sm, sr)"""
    k = np.rint(xm / 1.5707963267948966)
    if abs(k) > 1e5 or not (xr < 1e3):
        return 0.0, 1.0, 0.0, 1.0
    r1 = xm - k * PIO2_1                    # k·PIO2_1, k·PIO2_2 は誤差なし(33 bit × 17 bit)
    r2 = r1 - k * PIO2_2
    t3 = k * PIO2_3
    r = r2 - t3
    e = (U * (abs(r1) + abs(r2) + abs(t3) + abs(r)) + abs(k) * PIO2_ERR + TINY) * (1 + 32 * U)
    # |r| < 0.79。t_j = r^j/j! を足す。t_j の相対誤差は 3j·U 以下
    c, s, t, ac, as_ = 1.0, 0.0, 1.0, 1.0, 0.0
    ec = 0.0
    es = 0.0
    for j in range(1, 24):
        t = t * r / j
        a = abs(t)
        if j % 4 == 0:
            c += t
        elif j % 4 == 1:
            s += t
        elif j % 4 == 2:
            c -= t
        else:
            s -= t
        if j % 2 == 0:
            ac += a
            ec += 3 * j * U * a
        else:
            as_ += a
            es += 3 * j * U * a
    tail = abs(t)                           # |r|^24/24! の和より大きい(|r| < 1)
    ec = (ec + 14 * U * ac + tail + e) * (1 + 256 * U)
    es = (es + 14 * U * as_ + tail + e) * (1 + 256 * U)
    q = int(k) % 4
    if q == 0:
        cm, cr, sm, sr = c, ec, s, es
    elif q == 1:
        cm, cr, sm, sr = -s, es, c, ec
    elif q == 2:
        cm, cr, sm, sr = -c, ec, -s, es
    else:
        cm, cr, sm, sr = s, es, -c, ec
    if xr > 0:                              # |cos(x+e) − cos x| ≤ min(|sin x|·|e| + e²/2, 2)
        dc = min((abs(sm) + sr) * xr + 0.5 * xr * xr, 2.0)
        ds = min((abs(cm) + cr) * xr + 0.5 * xr * xr, 2.0)
        cr = (cr + dc) * (1 + 16 * U) + TINY
        sr = (sr + ds) * (1 + 16 * U) + TINY
    return cm, cr, sm, sr


@njit(cache=True)
def _lin(n, Am, Ar, Bm, Br, sgn, xm, xr, ym, yr, om, or_):
    """o = A·x + sgn·B·y(行列 × ベクトルの球)。"""
    for i in range(n):
        sm = 0.0
        sr = 0.0
        sa = 0.0
        for j in range(n):
            p = Am[i, j] * xm[j]
            q = sgn * Bm[i, j] * ym[j]
            sm += p
            sm += q
            sa += abs(p) + abs(q)
            sr += (abs(Am[i, j]) + Ar[i, j]) * xr[j] + Ar[i, j] * abs(xm[j])
            sr += (abs(Bm[i, j]) + Br[i, j]) * yr[j] + Br[i, j] * abs(ym[j])
        om[i] = sm
        or_[i] = fin(sr, sa, 2 * n)


@njit(cache=True)
def _linv(n, m, Am, Ar, Bm, Br, sgn, xm, xr, ym, yr, om, or_):
    """_lin の、右辺が m 列の版。"""
    for i in range(n):
        for a in range(m):
            om[i, a] = 0.0
            or_[i, a] = 0.0
        sa = np.zeros(m)
        for j in range(n):
            am, ar, bm, br = Am[i, j], Ar[i, j], sgn * Bm[i, j], Br[i, j]
            aa, ab = abs(am), abs(bm)
            for a in range(m):
                p = am * xm[j, a]
                q = bm * ym[j, a]
                om[i, a] += p
                om[i, a] += q
                sa[a] += abs(p) + abs(q)
                or_[i, a] += (aa + ar) * xr[j, a] + ar * abs(xm[j, a]) + (ab + br) * yr[j, a] + br * abs(ym[j, a])
        for a in range(m):
            or_[i, a] = fin(or_[i, a], sa[a], 2 * n)


@njit(cache=True)
def _conv(k, xm, xr, ym, yr, i):
    """Σ_{l=0..k} x_l[i]·y_{k-l}[i] の (和, 半径の和, |項| の和)。"""
    sm = 0.0
    sr = 0.0
    sa = 0.0
    for l in range(k + 1):
        p = xm[l, i] * ym[k - l, i]
        sm += p
        sa += abs(p)
        sr += (abs(xm[l, i]) + xr[l, i]) * yr[k - l, i] + xr[l, i] * abs(ym[k - l, i])
    return sm, sr, sa


@njit(cache=True)
def _convv(k, m, xm, xr, ym, yr, i, om, or_, oa, sgn):
    """Σ x_l[i]·y_{k-l}[i, a] を o に足す(x はスカラー、y は m 列)。"""
    for l in range(k + 1):
        c = sgn * xm[l, i]
        ac, cr = abs(c), xr[l, i]
        for a in range(m):
            y = ym[k - l, i, a]
            p = c * y
            om[a] += p
            oa[a] += abs(p)
            or_[a] += (ac + cr) * yr[k - l, i, a] + cr * abs(y)


@njit(cache=True)
def taylor(par, dm0, dr0, wm0, wr0, Vm0, Vr0, N):
    """時刻 0 の球 (δ, ω) と変分 V(2n×m)から、時間のテイラー係数 0..N の球を出す。

    戻り値: xm, xr (N+1, 2n)、vm, vr (N+1, 2n, m)
    """
    Km, Kr, Lm, Lr, im, ir, Dm, Dr, Pm, Pr = par
    n, m = len(dm0), Vm0.shape[1]
    xm, xr = np.zeros((N + 1, 2 * n)), np.zeros((N + 1, 2 * n))
    cm, cr, sm, sr = np.zeros((N + 1, n)), np.zeros((N + 1, n)), np.zeros((N + 1, n)), np.zeros((N + 1, n))
    pm, pr, qm, qr = np.zeros((N + 1, n)), np.zeros((N + 1, n)), np.zeros((N + 1, n)), np.zeros((N + 1, n))
    vm, vr = np.zeros((N + 1, 2 * n, m)), np.zeros((N + 1, 2 * n, m))
    wm, wr = xm[:, n:], xr[:, n:]
    xm[0, :n], xr[0, :n], xm[0, n:], xr[0, n:] = dm0, dr0, wm0, wr0
    vm[0], vr[0] = Vm0, Vr0
    z3 = (N + 1, n, m)
    dcm, dcr, dsm, dsr = np.zeros(z3), np.zeros(z3), np.zeros(z3), np.zeros(z3)
    dpm, dpr, dqm, dqr = np.zeros(z3), np.zeros(z3), np.zeros(z3), np.zeros(z3)
    om, or_, oa = np.zeros(m), np.zeros(m), np.zeros(m)
    for i in range(n):
        cm[0, i], cr[0, i], sm[0, i], sr[0, i] = cossin(dm0[i], dr0[i])
    for k in range(N + 1):
        _lin(n, Km, Kr, Lm, Lr, -1.0, cm[k], cr[k], sm[k], sr[k], pm[k], pr[k])
        _lin(n, Km, Kr, Lm, Lr, 1.0, sm[k], sr[k], cm[k], cr[k], qm[k], qr[k])
        if m:
            for i in range(n):              # dc = −s·dδ、ds = c·dδ
                om[:] = 0.0
                or_[:] = 0.0
                oa[:] = 0.0
                _convv(k, m, sm, sr, vm, vr, i, om, or_, oa, -1.0)
                for a in range(m):
                    dcm[k, i, a], dcr[k, i, a] = om[a], fin(or_[a], oa[a], k + 1)
                om[:] = 0.0
                or_[:] = 0.0
                oa[:] = 0.0
                _convv(k, m, cm, cr, vm, vr, i, om, or_, oa, 1.0)
                for a in range(m):
                    dsm[k, i, a], dsr[k, i, a] = om[a], fin(or_[a], oa[a], k + 1)
            _linv(n, m, Km, Kr, Lm, Lr, -1.0, dcm[k], dcr[k], dsm[k], dsr[k], dpm[k], dpr[k])
            _linv(n, m, Km, Kr, Lm, Lr, 1.0, dsm[k], dsr[k], dcm[k], dcr[k], dqm[k], dqr[k])
        if k == N:
            break
        kk = k + 1.0
        for i in range(n):
            xm[k + 1, i] = wm[k, i] / kk
            xr[k + 1, i] = (wr[k, i] / kk + U * abs(xm[k + 1, i]) + TINY) * (1 + 16 * U)
            a, b, c = _conv(k, wm, wr, sm, sr, i)
            cm[k + 1, i] = -a / kk
            cr[k + 1, i] = (fin(b, c, k + 1) / kk + U * abs(a / kk) + TINY) * (1 + 16 * U)
            a, b, c = _conv(k, wm, wr, cm, cr, i)
            sm[k + 1, i] = a / kk
            sr[k + 1, i] = (fin(b, c, k + 1) / kk + U * abs(a / kk) + TINY) * (1 + 16 * U)
            a, b, c = _conv(k, cm, cr, pm, pr, i)
            a2, b2, c2 = _conv(k, sm, sr, qm, qr, i)
            dw = Dm[i] * wm[k, i]
            f = -(a + a2) - dw
            fr = b + b2 + (abs(Dm[i]) + Dr[i]) * wr[k, i] + Dr[i] * abs(wm[k, i])
            fa = c + c2 + abs(dw)
            if k == 0:
                f += Pm[i]
                fr += Pr[i]
                fa += abs(Pm[i])
            fr = fin(fr, fa, 2 * k + 6)
            g = f * im[i] / kk
            wm[k + 1, i] = g
            wr[k + 1, i] = (((abs(im[i]) + ir[i]) * fr + ir[i] * abs(f)) / kk + 2 * U * abs(g) + TINY) * (1 + 32 * U)
        for i in range(n if m else 0):
            for a in range(m):
                y = vm[k, n + i, a] / kk
                vm[k + 1, i, a] = y
                vr[k + 1, i, a] = (vr[k, n + i, a] / kk + U * abs(y) + TINY) * (1 + 16 * U)
                y = Dm[i] * vm[k, n + i, a]
                om[a] = y
                oa[a] = abs(y)
                or_[a] = (abs(Dm[i]) + Dr[i]) * vr[k, n + i, a] + Dr[i] * abs(vm[k, n + i, a])
            _convv(k, m, pm, pr, dcm, dcr, i, om, or_, oa, 1.0)
            _convv(k, m, cm, cr, dpm, dpr, i, om, or_, oa, 1.0)
            _convv(k, m, qm, qr, dsm, dsr, i, om, or_, oa, 1.0)
            _convv(k, m, sm, sr, dqm, dqr, i, om, or_, oa, 1.0)
            for a in range(m):
                fr = fin(or_[a], oa[a], 4 * k + 6)
                g = -om[a] * im[i] / kk
                vm[k + 1, n + i, a] = g
                vr[k + 1, n + i, a] = (((abs(im[i]) + ir[i]) * fr + ir[i] * abs(om[a])) / kk
                                       + 2 * U * abs(g) + TINY) * (1 + 32 * U)
    return xm, xr, vm, vr


@njit(cache=True)
def _polyval(cm, cr, h, N, sym):
    """Σ_{k≤N} c_k t^k の球。sym=0: t = h ちょうど、1: t∈[0,h] の全部、2: t∈[-h,h] の全部。cm は (N+1, d)。"""
    d = cm.shape[1]
    om, or_ = np.zeros(d), np.zeros(d)
    for i in range(d):
        sm = cm[0, i]
        sa = abs(sm)
        sr = cr[0, i]
        H = 1.0
        for k in range(1, N + 1):
            H = H * h                       # 相対誤差 k·U 以下 → 下の (2k+4)·U に含める
            a = abs(cm[k, i])
            if sym == 0:
                p = cm[k, i] * H
                sm += p
                sr += cr[k, i] * H + (2 * k + 4) * U * abs(p)
                sa += abs(p)
            elif sym == 1:
                p = cm[k, i] * (0.5 * H)
                sm += p
                sr += 0.5 * a * H + cr[k, i] * H + (2 * k + 4) * U * a * H
                sa += abs(p)
            else:
                sr += (a + cr[k, i]) * H * (1 + (2 * k + 4) * U)
        om[i] = sm
        or_[i] = fin(sr, sa, 2 * N + 4)
    return om, or_


@njit(cache=True)
def enclose(par, xm, xr, vm, vr, h, N, sym):
    """高階の包み込みの確かめ: |t| ≤ h の間、解と変分が多項式の幅 + eps の中にいることを示す。

    示せたら (True, Z の球, 解の剰余の上限, 変分の剰余の上限)。剰余は (N+1) 次の係数 × h^{N+1}。
    """
    d, m = xm.shape[1], vm.shape[2]
    n = d // 2
    Pz, Rz = _polyval(xm, xr, h, N, sym)
    fv = vm.reshape(N + 1, d * m)
    fr = vr.reshape(N + 1, d * m)
    Pv, Rv = _polyval(fv, fr, h, N, sym)
    hN = h ** N
    ez = np.zeros(d)
    ev = np.zeros(d * m)
    for i in range(d):
        ez[i] = 0.25 * (abs(xm[N, i]) + xr[N, i]) * hN + 1e-18
    for i in range(d * m):
        ev[i] = 0.25 * (abs(fv[N, i]) + fr[N, i]) * hN + 1e-18
    H = h ** (N + 1) * (1 + 1e-12)
    rz, rv = np.zeros(d), np.zeros(d * m)
    Zr = np.zeros(d)
    for _ in range(4):
        for i in range(d):
            Zr[i] = (Rz[i] + ez[i]) * (1 + 4 * U)
        Wr = ((Rv + ev) * (1 + 4 * U)).reshape(d, m)
        zm, zr, wm, wr = taylor(par, Pz[:n], Zr[:n], Pz[n:], Zr[n:], Pv.reshape(d, m).copy(), Wr, N + 1)
        ok = True
        for i in range(d):
            rz[i] = (abs(zm[N + 1, i]) + zr[N + 1, i]) * H * (1 + 16 * U)
            if not rz[i] < 0.999 * ez[i]:
                ok = False
        tm, tr = wm[N + 1].copy().reshape(d * m), wr[N + 1].copy().reshape(d * m)
        for i in range(d * m):
            rv[i] = (abs(tm[i]) + tr[i]) * H * (1 + 16 * U)
            if not rv[i] < 0.999 * ev[i]:
                ok = False
        if ok:
            return True, Pz, Zr, rz, rv.reshape(d, m)
        for i in range(d):
            ez[i] = max(ez[i], 2.0 * rz[i])
        for i in range(d * m):
            ev[i] = max(ev[i], 2.0 * rv[i])
        if not (np.isfinite(ez).all() and np.isfinite(ev).all() and ez.max() < 10.0):
            break
    return False, Pz, Zr, rz, rv.reshape(d, m)


@njit(cache=True)
def _orth(A, w):
    """A の列を重み w の大きい順に直交化した行列(近似でよい。ずれは呼ぶ側が包む)。"""
    d = A.shape[0]
    s = np.zeros(d)
    for j in range(d):
        s[j] = -math.sqrt((A[:, j] ** 2).sum()) * w[j]
    order = np.argsort(s)
    Q = np.zeros((d, d))
    for a in range(d):
        v = A[:, order[a]].copy()
        nv = math.sqrt((v ** 2).sum())
        if nv > 0:
            v /= nv
        for _ in range(3):
            for b in range(a):
                v -= (Q[:, b] * v).sum() * Q[:, b]
        nv = math.sqrt((v ** 2).sum())
        if not nv > 1e-13:                  # 落ちた列は、残りの空間の単位ベクトルで埋める
            for e in range(d):
                v[:] = 0.0
                v[e] = 1.0
                for _ in range(3):
                    for b in range(a):
                        v -= (Q[:, b] * v).sum() * Q[:, b]
                nv = math.sqrt((v ** 2).sum())
                if nv > 0.5 / math.sqrt(d):
                    break
        Q[:, a] = v / nv
    return Q


@njit(cache=True)
def _solve_box(R, B, ym, yr):
    """B^{-1}·(球の行列 y) を包む。R は B^{-1} の近似で、B^{-1} = (I+F)^{-1} R、F = R B − I(F は包んで出す)。

    戻り値: (R y の中心と半径, 係数 g)。真の値の |成分| は |R y|_i + g·max_j |R y|_j 以下。
    """
    d, m = ym.shape
    fmax = 0.0
    for i in range(d):
        row = 0.0
        for j in range(d):
            s = 0.0
            a = 0.0
            for k in range(d):
                p = R[i, k] * B[k, j]
                s += p
                a += abs(p)
            if i == j:
                s -= 1.0
                a += 1.0
            row += abs(s) + fin(0.0, a, d + 1)
        fmax = max(fmax, row * (1 + (d + 8) * 4 * U))
    if not fmax < 0.1:
        return np.full((d, m), np.inf), np.full((d, m), np.inf), np.inf
    g = fmax / (1 - fmax) * (1 + 16 * U)
    om, or_ = np.zeros((d, m)), np.zeros((d, m))
    for i in range(d):
        for j in range(m):
            s = 0.0
            a = 0.0
            r = 0.0
            for k in range(d):
                p = R[i, k] * ym[k, j]
                s += p
                a += abs(p)
                r += abs(R[i, k]) * yr[k, j]
            om[i, j] = s
            or_[i, j] = fin(r, a, d)
    return om, or_, g


@njit(cache=True)
def _mm(A, B):
    """ふつうの行列の積(近似の側で使う)。"""
    n, k, m = A.shape[0], A.shape[1], B.shape[1]
    o = np.zeros((n, m))
    for i in range(n):
        for l in range(k):
            for j in range(m):
                o[i, j] += A[i, l] * B[l, j]
    return o


@njit(cache=True)
def hull(m, C, B, r):
    """x = m + C·s + B·e の成分ごとの半径。"""
    d = len(m)
    o = np.zeros(d)
    for i in range(d):
        s = abs(C[i])
        for j in range(d):
            s += abs(B[i, j]) * r[j]
        o[i] = (s + TINY) * (1 + (d + 8) * 4 * U)
    return o


@njit(cache=True)
def hull_rel(m, ml, C, B, r):
    """角を「いちばん幅の狭い基準機」からの相対にした集合の球。式は角の平行移動で変わらないので、ヤコビ行列と剰余はこちらで包める。

    点ごとに自分の基準機の角を引く: x' = x − δ_ref(x)·1。流れは φ(x) = φ(x') + δ_ref(x)·1 で、Dφ(x) = Dφ(x')。
    戻り値: (中心, 集合の半径, 中心の点だけの半径, 基準機)
    """
    d = len(m)
    n = d // 2
    best = 1e300
    ref = 0
    bm, br, pr = m.copy(), np.full(d, np.inf), np.full(d, np.inf)      # 包みが有限でなければ、無限大のまま返す
    o, c, e = np.zeros(n), np.zeros(n), np.zeros(n)
    for q in range(n):
        big = 0.0
        for i in range(n):
            a1, a2, a3 = dd.add(m[i], ml[i], -m[q], -ml[q])
            c[i] = a1
            e[i] = (abs(a2) + a3 + TINY) * (1 + 8 * U)
            o[i] = 0.0
            if i == q:
                e[i] = 0.0
                continue
            s = abs(C[i] - C[q])
            for j in range(d):
                s += abs(B[i, j] - B[q, j]) * r[j]
            o[i] = (s + e[i] + TINY) * (1 + (d + 12) * 4 * U)
            big = max(big, o[i])
        if big < best:
            best = big
            ref = q
            bm[:n] = c
            br[:n] = o
            pr[:n] = e
    h = hull(m, C, B, r)
    for i in range(n, d):
        pr[i] = abs(ml[i]) * (1 + 4 * U)
        br[i] = (h[i] + pr[i]) * (1 + 4 * U)
    return bm, br, pr, ref


@njit(cache=True)
def _maxh(xm, xr, vm, N, tol, hmax):
    """係数の減り方から選ぶ刻み(近似でよい。確かめは enclose がする)。"""
    h = hmax
    for k in (N - 1, N):
        a = (np.abs(xm[k]) + xr[k]).max()
        if a > 0:
            h = min(h, (tol / a) ** (1.0 / k))
    return h


@njit(cache=True)
def advance(par, pdd, m, ml, C, B, R, r, T, Ti, N, Np, tol, hcap, hmax):
    """1 歩。hcap は残りの時間(ちょうど合わせたいとき)。R は B の逆行列の近似、T・Ti は直交化の座標とその逆(近似でよい)。

    中心の点は dd で Np 次、集合のヤコビ行列は倍精度で N 次まで展開する。
    戻り値: (ok, h, m, ml, C, B, R, r, Zm, Zr)。Z は 1 歩の間の包みで、角は基準機からの相対(差だけを使う)。
    """
    d = len(m)
    n = d // 2
    mr, X, pr, _ = hull_rel(m, ml, C, B, r)
    E0 = np.zeros((d, 0))
    A = np.zeros((d, d + 1))
    A[:, 0] = C
    A[:, 1:] = B
    bm, br, vm, vr = taylor(par, mr[:n], X[:n], mr[n:], X[n:], A, np.zeros((d, d + 1)), N)
    cm, cr, em, er = taylor(par, mr[:n], pr[:n], mr[n:], pr[n:], E0, E0, Np)
    want = tol + 1e-6 * X.max()             # 1 歩で入る剰余の目安
    h = min(_maxh(cm, cr, vm, Np, want, hmax), hcap)
    if h < hcap < 1.2 * h:
        h = hcap * 0.6
    ok = done = False
    for _ in range(24):
        if h < hcap:
            h = math.floor(h * GRID) / GRID
        if not h > 0:
            break
        ok, Zm, Zr, _, rv = enclose(par, bm, br, vm, vr, h, N, 1)
        if ok:
            okp, _, _, rz, _ = enclose(par, cm, cr, em, er, h, Np, 1)
            ok = okp
        if not ok:
            h *= 0.6
            continue
        q = max((rz.max() / want) ** (1.0 / (Np + 1)), (rv.max() / RV) ** (1.0 / (N + 1)))
        if q <= 1.0:
            done = True
            break
        h *= max(0.4, 0.9 / q)
    if not done:                            # 回数が尽きたら失敗にする(確かめていない刻みや、格子を外れた刻みで進まない)
        return False, 0.0, m, ml, C, B, R, r, mr, X
    xd = dd.taylor(pdd, m, ml, Np)
    fm, fl, fr = dd.polyval(xd, h)
    Jm, Jr = _polyval(vm.reshape(N + 1, d * (d + 1)), vr.reshape(N + 1, d * (d + 1)), h, N, 0)
    Jm, Jr = Jm.reshape(d, d + 1), (Jr.reshape(d, d + 1) + rv) * (1 + 4 * U)
    C2 = Jm[:, 0].copy()
    Bm, Br = Jm[:, 1:].copy(), Jr[:, 1:].copy()
    y = np.zeros((d, d + 1))
    yr = np.zeros((d, d + 1))
    y[:, :d], yr[:, :d] = Bm, Br
    for i in range(d):
        yr[i, d] = (fr[i] + rz[i] + Jr[i, 0]) * (1 + 16 * U)
    # B をそのまま運べば線形の部分に過大評価が出ない。条件が悪くなったときだけ、揺れの固有モードの座標で直交化する
    B2, flat = Bm, True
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
        return False, 0.0, m, ml, C, B, R, r, mr, X
    return True, h, fm, fl, C2, B2, R2, r2, Zm, Zr


@njit(cache=True)
def _pairs_low(n, m, ml, C, B, r, sm, sr):
    """対の相差角の、釣り合いからのずれの絶対値の下限の最大。"""
    best = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            c = (m[i] - m[j]) - (sm[i] - sm[j])
            e = 4 * U * (abs(m[i]) + abs(m[j]) + abs(sm[i]) + abs(sm[j])) + sr[i] + sr[j] + abs(ml[i]) + abs(ml[j]) + abs(C[i] - C[j]) * (1 + 4 * U)
            for k in range(2 * n):
                e += abs(B[i, k] - B[j, k]) * (1 + 4 * U) * r[k]
            v = abs(c) - e * (1 + (2 * n + 12) * 4 * U)
            best = max(best, v)
    return best


@njit(cache=True)
def _pairs_high(n, Zm, Zr, sm, sr):
    """対の相差角の、釣り合いからのずれの絶対値の上限の最大(1 歩の間の全部の時刻)。"""
    best = 0.0
    for i in range(n):
        for j in range(i + 1, n):
            c = (Zm[i] - Zm[j]) - (sm[i] - sm[j])
            e = 4 * U * (abs(Zm[i]) + abs(Zm[j]) + abs(sm[i]) + abs(sm[j])) + sr[i] + sr[j] + Zr[i] + Zr[j]
            best = max(best, (abs(c) + e) * (1 + 32 * U))
    return best


@njit(cache=True)
def _lyap(n, m, ml, C, B, r, sm, sr, wm, wr, G):
    """|G·z| の上限。z = (δ_i − δ_n − 釣り合い (i<n), ω_i − ω∞)、G は (2n−1)×(2n−1) の浮動小数点の行列(誤差なしとみなす)。"""
    d = 2 * n - 1
    zc, ze = np.zeros(d), np.zeros(d)
    T = np.zeros((d, 2 * n + 1))
    l = n - 1
    for i in range(l):
        zc[i] = (m[i] - m[l]) - (sm[i] - sm[l])
        ze[i] = (4 * U * (abs(m[i]) + abs(m[l]) + abs(sm[i]) + abs(sm[l])) + sr[i] + sr[l] + abs(ml[i]) + abs(ml[l])) * (1 + 16 * U)
        T[i, 0] = C[i] - C[l]
        for k in range(2 * n):
            T[i, k + 1] = (B[i, k] - B[l, k]) * r[k]
    for i in range(n):
        zc[l + i] = m[n + i] - wm
        ze[l + i] = (2 * U * abs(zc[l + i]) + wr + abs(ml[n + i])) * (1 + 16 * U)
        T[l + i, 0] = C[n + i]
        for k in range(2 * n):
            T[l + i, k + 1] = B[n + i, k] * r[k]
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
        for k in range(2 * n + 1):
            s = 0.0
            a = 0.0
            for j in range(d):
                p = G[i, j] * T[j, k]
                s += p
                a += abs(p)
            v += abs(s) + fin(0.0, a, d + 3)
        v *= 1 + (2 * n + 12) * 4 * U
        tot += v * v
    return math.sqrt(tot) * (1 + (d + 8) * 4 * U)


@njit(cache=True)
def prove_cell(pf, pp, pfd, ppd, d0, ta, tb, sep, G, rho, T, Ti, N, Np, tol, hmax, tmax, wide):
    """除去の時刻 [ta, tb] の全部について、安定(1)か脱調(2)を示す。示せなければ 0。ta・tb は 2^-41 秒の格子の上。

    pf・pp: 事故中・除去の後の定数(倍精度の球)。pfd・ppd: 同じものの dd の球。d0: 事故の前の角 (3, n) の dd の球。
    sep = (δ*, その半径, ω∞, その半径)。T・Ti: 直交化の座標(近似。証明の正しさには効かず、幅にだけ効く)。
    G・rho: |G z| < rho なら釣り合いに戻ることが示してある(roa.py)。rho=0 なら安定の証明はしない。
    戻り値: (判定, 除去からの時刻, 歩数, 事故の始まりからの相差角の開きの上限, 最後の |G z| の上限)
    """
    n = d0.shape[1]
    d = 2 * n
    sm, sr, wm, wr = sep
    tm = 0.5 * (ta + tb)
    hw = 0.5 * (tb - ta)                    # 格子の上なので、tm・hw とも丸めは無い
    m, ml, C, B, R, r = np.zeros(d), np.zeros(d), np.zeros(d), np.eye(d), np.eye(d), np.zeros(d)
    m[:n], ml[:n], r[:n] = d0[0], d0[1], d0[2]
    t = 0.0
    k = 0
    gz = np.inf
    dev = 0.0                               # 相差角の開きの上限。事故の始まりから、全部の時刻で見る
    while t < tm:
        ok, h, m, ml, C, B, R, r, Zm, Zr = advance(pf, pfd, m, ml, C, B, R, r, T, Ti, N, Np, tol, tm - t, hmax)
        k += 1
        if not ok or k > 100000:
            return UNDECIDED, 0.0, k, 0.0, gz
        t += h
        dev = max(dev, _pairs_high(n, Zm, Zr, sm, sr))
    if hw > 0:
        # 事故中の道を除去の時刻のまわりで展開する: x(tm + τ) = x(tm) + a1 τ + …、|τ| ≤ hw
        X = hull(m, C, B, r)
        for i in range(d):
            X[i] = (X[i] + abs(ml[i])) * (1 + 4 * U)
        E0 = np.zeros((d, 0))
        am, ar, em, er = taylor(pf, m[:n], X[:n], m[n:], X[n:], E0, E0, N)
        ok, Zm, Zr, rz, _ = enclose(pf, am, ar, em, er, hw, N, 2)
        if not ok:
            return UNDECIDED, 0.0, k, 0.0, gz
        dev = max(dev, _pairs_high(n, Zm, Zr, sm, sr))
        hi, hr = np.zeros((N + 1, d)), np.zeros((N + 1, d))
        hi[2:], hr[2:] = am[2:], ar[2:]
        _, q = _polyval(hi, hr, hw, N, 2)
        Cold = np.abs(C)                    # 事故中は幅の成分を持たない(0)。念のため残りに足す
        C = am[1] * hw
        y, yr = np.zeros((d, 1)), np.zeros((d, 1))
        for i in range(d):                  # 2 次以上・剰余・C の丸めは箱なので、B の座標に直して r に足す
            yr[i, 0] = (q[i] + rz[i] + ar[1, i] * hw + 2 * U * abs(C[i]) + Cold[i] + TINY) * (1 + 32 * U)
        _, qr, g = _solve_box(R, B, y, yr)
        big = qr[:, 0].max()
        r = (r + qr[:, 0] + g * big) * (1 + 32 * U)
    t = 0.0
    while t < tmax:
        ok, h, m, ml, C, B, R, r, Zm, Zr = advance(pp, ppd, m, ml, C, B, R, r, T, Ti, N, Np, tol, 1e300, hmax)
        k += 1
        if not ok:
            return UNDECIDED, t, k, dev, gz
        t += h
        dev = max(dev, _pairs_high(n, Zm, Zr, sm, sr))
        if _pairs_low(n, m, ml, C, B, r, sm, sr) >= TWO_PI_UP:
            return SLIP, t, k, dev, gz
        X = hull(m, C, B, r)
        if X.max() > wide:
            return UNDECIDED, t, k, dev, gz
        if rho > 0:
            gz = _lyap(n, m, ml, C, B, r, sm, sr, wm, wr, G)
            if dev < 6.283185307179586 and gz < rho:
                return STABLE, t, k, dev, gz
    return UNDECIDED, t, k, dev, gz
