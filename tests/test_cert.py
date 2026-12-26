"""除去時間の安定・脱調の証明(ajg_analysis/cert)の確かめ。包みが本当に包んでいるか、別に作った検査器と合うかを見る。"""
import json
import math
import sys
import tomllib

import pytest

np = pytest.importorskip("numpy")

from ajg_analysis import classical as C  # noqa: E402
from ajg_analysis import smib  # noqa: E402
from ajg_analysis.registry import ROOT  # noqa: E402

PUB = tomllib.loads((ROOT / "registry" / "cct_published.toml").read_text())["table"]


def first_boundary(case, t_end, lo=0.05, hi=0.6, step=1e-3, limit=2 * math.pi):
    g = np.arange(lo, hi, step)
    k = np.flatnonzero(np.isfinite(C.scan(case, g, t_end=t_end, h=0.01, limit=limit)["slip"]))
    return g[k[0] - 1], g[k[0]]


@pytest.mark.parametrize("row", PUB["wang2018.wscc9"]["rows"], ids=lambda r: f"{r[0]}:{r[1][0]}-{r[1][1]}")
def test_wscc9_reproduces_published_cct(row):
    """WSCC 9 母線の公表の CCT 12 件(減衰あり)と、模擬の境が 1.5 ms 以内で合う(表は 1 ms の桁)。"""
    fb, tr, cct = row
    a, b = first_boundary(C.make_case(C.load_net("wscc9"), fb, tuple(tr), 0.5), 5.0)
    assert a - 1.5e-3 < cct < b + 1.5e-3


def test_kundur_example_13_1():
    """本の時間領域の答え 0.0865 ± 0.0005 s に、等面積法と模擬の両方が入る。"""
    c = smib.Case()
    for t in (smib.eac(c)["tcr"], smib.cct_rk4(c)):
        assert abs(t - PUB["kundur.ex13_1"]["rows"][0][2]) < 5e-4


def test_power_flow_and_reduction_match_textbook():
    """初期角と縮約行列(線 5-7 を充電ごと外す)が、Sauer・Pai の例 9.5 の値と印刷の桁で合う。"""
    net = C.load_net("wscc9")
    V = C.power_flow(net)
    E, _ = C.internal(net, V)
    Y = C._reduced(net, V, E, skip=C.branch_index(net, (5, 7)))
    book = {(0, 0): 1.1386 - 2.2966j, (0, 1): 0.1290 + 0.7064j, (0, 2): 0.1824 + 1.0637j,
            (1, 1): 0.3744 - 2.0151j, (1, 2): 0.1921 + 1.2067j, (2, 2): 0.2691 - 2.3516j}
    for (i, j), v in book.items():
        assert abs(Y[i, j] - v) < 1.5e-3


# ---- ここから先は証明の道具(numba・scipy・python-flint が要る)
flint = pytest.importorskip("flint")
pytest.importorskip("numba")
pytest.importorskip("scipy")

from ajg_analysis import classical  # noqa: E402
from ajg_analysis.cert import cells, enclose, kernel, prove, recheck, roa  # noqa: E402


@pytest.fixture(scope="module")
def p757():
    return prove.problem("wscc9", 7, (5, 7), "0.5")


def test_cossin_ball_contains_true_value():
    rng = np.random.default_rng(1)
    flint.ctx.prec = 200
    for x, r in zip(rng.uniform(-60, 60, 400), 10.0 ** rng.uniform(-16, -1, 400)):
        c, cr, s, sr = kernel.cossin(x, r)
        for k in (-1, 0, 1):
            t = flint.arb(float(x)) + k * flint.arb(float(r))     # x ± r は丸めずに作る
            assert abs(float((t.cos() - flint.arb(c)).mid())) <= cr and abs(float((t.sin() - flint.arb(s)).mid())) <= sr


@pytest.mark.parametrize("net,fb,tr", [("wscc9", 7, (5, 7)), ("ne39", 22, (21, 22))])
def test_constants_from_two_derivations(net, fb, tr):
    """縮約後の定数: 核の包みが、別に作った検査器の 300 bit の値を全部含む。釣り合いも 1e-60 で合う。"""
    flint.ctx.prec = 300
    x = enclose.enclose_case(C.load_net(net), fb, tr, "0.1")
    s = recheck.System(net, fb, tr, "0.1")
    a = [abs(e) for e in s.E0]
    has = lambda m, r, v: flint.arb(float(m), float(r)).contains(flint.arb(v.mid()))  # noqa: E731
    for which in ("fault", "post"):
        Km, Kr, Lm, Lr, im, ir, _, _, Pm, Pr = x.par(which)
        for i in range(s.n):
            assert has(im[i], ir[i], 1 / s.M[i])
            assert has(Pm[i], Pr[i], s.Pm[i] - s.Y[which][i][i].real * a[i] ** 2)
            for j in range(s.n):
                if i != j:
                    y = s.Y[which][i][j] * a[i] * a[j]
                    assert has(Km[i, j], Kr[i, j], y.real) and has(Lm[i, j], Lr[i, j], y.imag)
    z = recheck.equilibrium(s)
    th, om = enclose.equilibrium(x, roa.sep_float(x))
    assert all(float(abs(th[i] - th[-1] - z[i]).upper()) < 1e-60 for i in range(s.n - 1))
    assert float(abs(om - z[-1]).upper()) < 1e-60


def test_point_proofs_both_sides(p757):
    """境(0.17965 s)の両側 0.05 ms を証明でき、脱調の時刻が模擬と合う。"""
    a, b = prove.prove(p757, 0.1796), prove.prove(p757, 0.1797)
    assert (a["verdict"], b["verdict"]) == ("安定", "脱調")
    t = float(C.scan(p757.case, np.array([b["tc"]]), t_end=5, h=0.001, limit=2 * math.pi)["slip"][0])
    assert abs(t - b["t_after"]) < 0.25                     # 模擬は事故の前から、証明は釣り合いからの開き


def test_no_stable_verdict_without_damping():
    p = prove.problem("wscc9", 7, (5, 7), "0")
    assert prove.prove(p, 0.1, tmax=2.0)["verdict"] == "未決"     # 減衰 0 では釣り合いに戻るとは言えない
    assert prove.prove(p, 0.2)["verdict"] == "脱調"


def test_cover_has_no_wrong_or_missing_part(p757):
    """境をまたいで覆うと、手前は安定、先は脱調、境の周りは未決になる。抜けも逆の判定も無い。"""
    r = cells.cover(p757, 0.1785, 0.1808, wmin=2e-5, w0=2e-4)
    assert r["runs"][0]["from"] == r["range"][0] and r["runs"][-1]["to"] == r["range"][1]
    assert all(x["to"] == y["from"] for x, y in zip(r["runs"], r["runs"][1:]))
    for x in r["runs"]:
        if x["verdict"] == "安定":
            assert x["to"] < 0.17967
        if x["verdict"] == "脱調":
            assert x["from"] > 0.17963


def test_poly_set_contains_simulated_states(p757):
    """除去時間の幅のある集合を 40 歩運ぶと、中の除去時間 13 点を細かい刻みで模擬した角と速度が、全部その集合に入る。"""
    p, K, hw, c = p757, 6, 1e-4, p757.case
    s = np.cos(np.linspace(0, np.pi, 13))
    T = (0.15 + hw * s)[:, None]
    d, w = np.tile(c.d0, (13, 1)), np.zeros((13, 3))
    for _ in range(400):
        d, w = C.rk4(c.fault, c.M, c.D, d, w, T / 400)
    x = np.hstack([d, w])
    # 除去の瞬間の状態を s の多項式に当てはめる(当てはめの誤差は 1e-12 より小さい)
    P = np.zeros((6, K + 3))
    P[:, :K + 1] = np.polynomial.polynomial.polyfit(s, x, K).T
    B, R, r, t = np.eye(6), np.eye(6), np.full(6, 1e-10), 0.0
    pw = s[:, None] ** np.arange(K + 1)
    assert np.abs(x - pw @ P[:, :K + 1].T).max() < 1e-12
    for _ in range(40):
        ok, h, P, B, R, r, _, _ = cells._step(p.par[1], P, B, R, r, *p.frame, K, 20, 1e-14, 0.1)
        assert ok
        t += h
    for _ in range(8000):
        d, w = C.rk4(c.post, c.M, c.D, d, w, t / 8000)
    dev = np.abs(np.hstack([d, w]) - pw @ P[:, :K + 1].T)
    assert t > 1 and (dev <= np.abs(B) @ r + 1e-9).all()
    assert (np.abs(B) @ r).max() < 1e-4                      # 包みが大きすぎて何でも入る、ということも無い


def test_independent_checker_agrees():
    """式も剰余の押さえ方も別の検査器(Arb・複素の内部電圧)で、同じ点の脱調を示せる。"""
    p = prove.problem("wscc9", 7, (5, 7), "0.5")
    a = prove.prove(p, 0.3)
    r = recheck.check("wscc9", 7, (5, 7), "0.5", a["tc_ticks"], "脱調", bits=260, order=50, tmax=1.0)
    assert a["verdict"] == "脱調" and r["ok"] and abs(r["t_after"] - a["t_after"]) < 0.06
    assert not recheck.check("wscc9", 7, (5, 7), "0.5", a["tc_ticks"], "安定", bits=260, order=50, tmax=0.4)["ok"]


def _alternations(r):
    """証明した点だけで数えた、判定の入れ替わりの回数。"""
    p = sorted((t[s]["tc_ticks"], t[s]["verdict"]) for t in r["transitions"] for s in ("before", "after"))
    return sum(a[1] != b[1] for a, b in zip(p, p[1:]))


def check_table(d):
    """表の中のつじつまと、文書に書いた件数を確かめる。1 つでも合わなければ AssertionError。"""
    from ajg_analysis import cert
    assert d["code"] == cert.code_hash()                                 # 表は、いまの証明のコードで作ったもの
    assert {(r["code"]) for k in ("points", "covers", "windows") for r in d[k]} <= {d["code"]}
    keys = [(r["id"], r["damp"]) for r in d["points"]]
    assert len(set(keys)) == len(keys)
    assert (sum(k[0].startswith("wscc9:") for k in keys), sum(k[0].startswith("ne39:") for k in keys)) == (12, 66)
    for r in d["points"]:
        assert r["data_sha256"] == prove.data_hash(r["net"]), r["id"]    # 定数が変わったら証明はやり直し
        ps = [t[s] for t in r["transitions"] for s in ("before", "after")]
        for p in ps:
            assert abs(p["tc"] - p["tc_ticks"] / 2**40) < 1e-12, (r["id"], p["tc"])
            assert "recheck" not in p or p["recheck"]["ok"] is True, (r["id"], p["tc"])
        for a, b in zip(ps, ps[1:]):
            assert a["tc_ticks"] < b["tc_ticks"] or a["tc_ticks"] == b["tc_ticks"] and a["verdict"] == b["verdict"], r["id"]
        real = [t for t in r["transitions"] if t["before"]["verdict"] != t["after"]["verdict"]]      # 両側が同じ判定の組は、模擬だけが見つけた帯
        for x, y in zip(real, real[1:]):                                 # 境と境のあいだは同じ判定で、向きは交互
            assert x["after"]["verdict"] == y["before"]["verdict"], r["id"]
        assert len(real) == _alternations(r), r["id"]
        for t in r["transitions"]:                                       # to は模擬の予想。証明と違うなら、食い違いの記録が要る
            assert (t["before"]["verdict"] != t["after"]["verdict"] == t["to"]) or t.get("float_was_wrong"), (r["id"], t["float_tc"])
    n = [k for k in map(_alternations, (r for r in d["points"] if r["net"] == "ne39")) if k > 1]
    want = f"少なくとも {len(n)} 件"
    for f in ("README.md", "docs/claims.json"):                          # 文書の件数と回数は、表から数えた値と同じ
        assert want in (ROOT / f).read_text() and f"{min(n)}〜{max(n)} 回" in (ROOT / f).read_text(), (f, want, min(n), max(n))


def _table():
    f = ROOT / "registry" / "cct_certified.json"
    if not f.exists():
        pytest.skip("結果の表がまだ無い")
    return json.loads(f.read_text())


def test_broken_tables_are_caught():
    """壊した表を渡すと、必ず落ちる(判定・時刻・件数・検査器の結果・コードの版)。"""
    import copy
    d = _table()
    k = next(i for i, r in enumerate(d["points"]) if _alternations(r) == 3)
    one = next(i for i, r in enumerate(d["points"]) if r["net"] == "ne39" and _alternations(r) == 1)

    def swap(x):
        t = x["points"][k]["transitions"][1]
        t["before"]["verdict"], t["after"]["verdict"] = t["after"]["verdict"], t["before"]["verdict"]

    def extra(x):                                                        # 無い安定の窓を足す
        T = x["points"][one]["transitions"]
        for to in ("安定", "脱調"):
            a, b = copy.deepcopy(T[-1]["after"]), copy.deepcopy(T[-1]["after"])
            for q, p in enumerate((a, b), 1):
                p["tc_ticks"] += q * 2**24
                p["tc"] = p["tc_ticks"] / 2**40
            b["verdict"] = to
            T.append({"float_tc": a["tc"], "to": to, "before": a, "after": b})

    def shift(x):
        x["points"][k]["transitions"][0]["before"]["tc"] += 0.05

    def bad_recheck(x):
        x["points"][k]["transitions"][0]["after"]["recheck"] = {"ok": False}

    breaks = [swap, extra, shift, bad_recheck, lambda x: x["points"].clear(), lambda x: x["points"].pop(), lambda x: x.update(code="0" * 16)]
    check_table(d)
    for f in breaks:
        x = copy.deepcopy(d)
        f(x)
        with pytest.raises(AssertionError):
            check_table(x)


def test_certified_results_file():
    d = _table()
    check_table(d)
    for r in d["points"]:
        T = r["transitions"]
        assert not T or (T[0]["before"]["verdict"], T[0]["after"]["verdict"]) == ("安定", "脱調"), r["id"]      # 最初の境は必ず両側を証明
        for k, t in enumerate(T):
            assert t["before"]["tc"] < t["after"]["tc"]
            assert {t["before"]["verdict"], t["after"]["verdict"]} <= {"安定", "脱調"}, r["id"]                # 未決は残さない
            if t["before"]["verdict"] == t["after"]["verdict"]:          # 模擬だけが見つけた帯。粗い走査の刻み(50 µs)より細いものに限る
                near = [abs(T[j]["float_tc"] - t["float_tc"]) for j in (k - 1, k + 1) if 0 <= j < len(T)]
                assert min(near) < 5e-5, (r["id"], t["float_tc"], near)
    for r in d["covers"] + d["windows"]:                                 # 端から端まで抜けが無く、安定と脱調が端を共有しない
        assert r["data"] == prove.data_hash(r["id"].split(":")[0]), r["id"]
        assert r["runs"][0]["from"] == r["range"][0] and r["runs"][-1]["to"] == r["range"][1]
        for x, y in zip(r["runs"], r["runs"][1:]):
            assert x["to"] == y["from"] and {x["verdict"], y["verdict"]} != {"安定", "脱調"}, r["id"]
    for r in d["points"]:                                                # 点の証明と、同じ事故の区間の証明が食い違わない
        for c in d["covers"] + d["windows"]:
            if (c["id"], c["damp"]) == (r["id"], r["damp"]):
                for p in (t[s] for t in r["transitions"] for s in ("before", "after")):
                    for x in c["runs"]:
                        assert not x["from"] <= p["tc"] <= x["to"] or x["verdict"] in ("未決", p["verdict"]), (r["id"], p["tc"])


def test_compiled_cache_follows_all_kernel_files():
    """numba のコンパイル済みの置き場は、dd・kernel・cells のどれを直しても変わる(古い下請けの関数を使わない)。"""
    import numba

    from ajg_analysis import cert
    want = "nb-" + cert.code_hash("dd", "kernel", "cells")
    for f in (cells.prove_range, kernel.advance, kernel.prove_cell):
        assert want in str(f._cache.cache_path)
    assert cert.code_hash("dd") != cert.code_hash("kernel")
    assert numba.config.CACHE_DIR == "" or want not in numba.config.CACHE_DIR      # よその numba の置き場は変えない


def test_constants_follow_the_net_not_its_name():
    """同じ名前で定数だけ変えた網に、前の網の潮流の解を渡さない。"""
    from dataclasses import replace
    net = classical.load_net("wscc9")
    a = enclose.enclose_case(net, 7, (5, 7), "0.5")
    big = replace(net, load=tuple((b, p * 1.05, q) for b, p, q in net.load))
    b = enclose.enclose_case(big, 7, (5, 7), "0.5")
    f = classical.make_case(big, 7, (5, 7), 0.5)
    assert np.allclose([float(x.mid()) for x in b.d0], f.d0, atol=1e-9)
    assert abs(float(a.d0[0].mid()) - float(b.d0[0].mid())) > 1e-3


def test_upper_bounds_are_rounded_up():
    assert prove.up(1.231, 2) == 1.24 and prove.up(1.23, 2) >= 1.23


def test_checker_spread_covers_the_whole_step():
    """検査器の、1 歩の間の相差角の開きの上限は、模擬の途中の値より小さくならない。"""
    s = recheck.System("wscc9", 7, (5, 7), "0.5")
    z = recheck.equilibrium(s)
    sep = list(z[:s.n - 1]) + [recheck.arb(0)]
    E, w, dl = list(s.E0), [recheck.arb(0)] * s.n, [e.arg() for e in s.E0]
    c = classical.make_case(classical.load_net("wscc9"), 7, (5, 7), 0.5)
    d, v, th = c.d0.copy(), np.zeros(3), np.array([float(x.mid()) for x in sep])
    for _ in range(5):
        h, E, w1, d1, q = recheck.step(s, s.Y["fault"], E, w, dl, 30)
        up, seen = float(recheck.spread(dl, w, sep, h, q)), 0.0
        for _ in range(8):
            d, v = classical.rk4(c.fault, c.M, c.D, d, v, float(h) / 8)
            e = d - th
            seen = max(seen, e.max() - e.min())
        assert seen <= up
        w, dl = w1, d1


def test_verify_finds_a_wrong_verdict(monkeypatch):
    """抜き取りの確かめ直しは、合う表では 0、判定を入れ替えた表では食い違いを数える。"""
    monkeypatch.syspath_prepend(str(ROOT / "scripts"))
    import certify_all
    run = {"verdict": "脱調", "from": 0.25, "to": 0.3, "cells": 1}
    d = {"points": [{"id": "wscc9:7:5-7", "net": "wscc9", "damp": "0.5", "data_sha256": prove.data_hash("wscc9"),
                     "transitions": [{"before": {"verdict": "脱調", "tc_ticks": int(0.2 * 2 ** 40)}, "after": {"verdict": "脱調", "tc_ticks": int(0.21 * 2 ** 40)}}]}],
         "covers": [{"id": "wscc9:7:5-7", "damp": "0.5", "runs": [run]}], "windows": []}
    assert certify_all.verify(4, 1, d) == 0
    run["verdict"] = "安定"
    assert certify_all.verify(4, 1, d) == 2


def test_bisect_numbers_in_documents():
    """文書の「二分探索が長く出る件数」は、記録(registry/bisect_bias.json)と同じで、記録はいまの表から作ったもの。"""
    b, d = json.loads((ROOT / "registry" / "bisect_bias.json").read_text()), _table()
    first = {r["id"]: min(t[s]["tc"] for t in r["transitions"] for s in ("before", "after") if t[s]["verdict"] == "脱調") for r in d["points"] if r["net"] == "ne39"}
    assert {r["id"]: r["first_slip"] for r in b["rows"]} == first
    want = f"5 秒なら {b['over_many']['5']} 件、30 秒でも {b['over_many']['30']} 件"
    for f in ("README.md", "docs/claims.json"):
        assert want in (ROOT / f).read_text() and f"最大 {b['worst_ms']['5']:.1f} ms" in (ROOT / f).read_text(), f


def test_band_widths_in_documents():
    """文書の「安定に戻る帯」の幅は、事故ごとにいちばん広いもの。証明した点から計算した値と同じ。"""
    sys.path.insert(0, str(ROOT / "scripts"))
    import build_windows
    widest = []
    for r in _table()["points"]:
        e = build_windows.edges(r) if r["net"] == "ne39" and r["damp"] == "0.1" else []
        if len(e) > 1:
            widest.append(max(1e3 * (e[j + 1] - e[j]) for j in range(1, len(e) - 1, 2)))       # 境は 安→脱・脱→安・安→脱 … の順
    want = f"安定に戻る帯は、事故ごとにいちばん広いもので幅 {min(widest):.3f}〜{max(widest):.1f} ms"
    for f in ("README.md", "docs/reports/2026-12-26_kaizen.md"):
        assert want in (ROOT / f).read_text(), f
    assert f"{sum(w < 1 for w in widest)} 件はそれでも 1 ms に満たない" in (ROOT / "README.md").read_text()


def test_andes_counts_in_documents():
    """文書の「ANDES と判定が同じ点の数」は、表から数えた値と同じ。細い帯の真ん中の判定は、証明と模擬で同じ。"""
    q = [p for r in _table()["andes"] for p in r["points"]]
    parts = [[p for p in q if p["band_ms"] is None], [p for p in q if p["band_ms"] and p["band_ms"] >= .05], [p for p in q if p["band_ms"] and p["band_ms"] < .05]]
    cert = (ROOT / "docs/CERT.md").read_text()
    for k, name in (("andes", "刻み 1/240 秒、短絡 1e-6 pu(元の条件)"), ("andes_h4", "刻みだけ 1/960 秒"), ("andes_xf8", "短絡だけ 1e-8 pu")):
        same = [sum(p["proof"] == p[k] for p in g) for g in parts]
        assert f"| {name} | {same[0]} | {same[1]} | {same[2]} | {sum(p[k] in ('電圧が合わない', '途中で止まった') for p in q)} |" in cert, k
    n = sum(p["proof"] == p["andes"] for p in q)
    assert f"{len(q)} 点を比べ、{n} 点で判定が同じ" in (ROOT / "docs/claims.json").read_text()
    d = json.loads((ROOT / "registry/andes_shift.json").read_text())
    b, sim, late = d["bands"], d["shift"]["simulated"], d["shift"]["andes"]["1e-08"]
    assert len(b) == len(parts[2]) and all(x["proof"] == x["simulated"] for x in b)
    assert late[3:] == sim[:-3] and late.index("x") - sim.index("x") == 3 and d["shift"]["andes"]["1e-06"].index("x") - sim.index("x") == 12


@pytest.mark.parametrize("tc, slips", [(0.175115, False), (0.179115, True)])
def test_andes_leaves_the_zero_voltage_solution(tc, slips):
    """除去のあと、ANDES が「電圧 0 のまま」の偽の解に落ちない(母線 6 の事故。出発点を与えないと、安定の側でも滑る)。"""
    pytest.importorskip("andes")
    from ajg_analysis import andes_check
    q = andes_check.run(classical.load_net("ne39"), 6, (6, 7), tc, 0.1, t_end=4.0)
    assert q["v_err"] < 1e-5 and (q["slip"] is not None) == slips
