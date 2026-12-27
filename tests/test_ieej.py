"""電気学会の標準モデルの読み込み(ajg_analysis/ieej.py)の確かめ。

ここに電気学会の定数は無い。使うのは、作り物の例と、公開済みの例題(WSCC 9 母線・New England 39 母線)を同じ形のカードに書き直したもの。
本物での試験は、手元に配布データがあるときだけ走る(docs/IEEJ.md)。
"""
import json
import subprocess
import tomllib
from dataclasses import replace

import pytest

from ajg_analysis import cli
from ajg_analysis import ieej as I
from ajg_analysis.registry import ROOT


def deck_of(net, circuits=1, mva=200.0):
    """公開済みの例題の網を、Y 法のカードの値の決まり(片側の充電、to 側のタップ比、自己容量の基準)に直す。"""
    base, gen, load = net.base_mva, {g[0]: g for g in net.gen}, {b: (p, q) for b, p, q in net.load}
    assert not any(r and tap for f, t, r, x, b, tap in net.branch)
    ln = [(f, t, circuits, circuits * r, circuits * x, b / 2 / circuits) for f, t, r, x, b, tap in net.branch if r or b]
    tr = [(f, t, 1, x, 1 / (tap or 1.0)) for f, t, r, x, b, tap in net.branch if not (r or b)]
    nd = [(b, gen[b][2] if b in gen else None, gen[b][1] / base if b in gen else 0.0, 0.0, *(v / base for v in load.get(b, (0.0, 0.0))), 0.0)
          for b in net.buses]
    gs = [(b, 4, -9, mva, mva, 2 * net.H[b] * base / mva, net.xd1[b] * mva / base) for b in net.gens]
    return I.Deck(net.name, base, net.freq_hz, tuple(ln), tuple(tr), tuple(nd), tuple(gs))


def through_cards(deck):
    return I.parse([I.write_cards(deck).encode()], deck.name)


# ---- 読み方(numpy は要らない)
def test_sample_survives_the_round_trip():
    assert through_cards(I.sample()) == I.sample()


def test_columns_from_the_document():
    """書き手(write_cards)と同じ表に頼らず、桁を手で組んだ行を読む。桁は付録 2 の例の行から数えた。数は作り物。"""
    t = "T" + " " * 7 + "77" + " " * 9 + "5" + " " * 9 + "6 3" + " " * 6 + "0.01500" + " " * 3 + "0.25000" + " " * 3 + "0.12500" + " " * 3 + "LINE"
    x = "X" + " " * 7 + "88" + " " * 9 + "6" + " " * 9 + "7 2" + " " * 6 + "0.12500" + " " * 3 + "1.02500" + " " * 3 + "0.0"
    n = lambda no, v: f"N        {no}   {v:4s}      1.35      0.0       0.75      0.125    0.5   NODE"  # noqa: E731
    g = "G1" + " " * 7 + "5    4    2  1250.000  1125.000 6.5 5.0" + " " * 12 + "G5"
    assert [t.index("LINE"), n(5, "1.03").index("NODE"), g.index("G5")] == [68, 68, 60]      # 名称は 69 桁めと 61 桁めから
    head = "      BANK  500.000     50.000          MADE-UP"
    d = I.parse(["\n".join(["&DATA SYST", "DATA", head, t, "TEND", x, "XEND", n(5, "1.03"), n(6, ""), n(7, "0.0"), "NEND", g, "GEND"]).encode()])
    assert (d.base_mva, d.freq_hz) == (500.0, 50.0)
    assert d.lines == ((5, 6, 3, 0.015, 0.25, 0.125),) and d.trafos == ((6, 7, 2, 0.125, 1.025),)
    assert d.nodes == ((5, 1.03, 1.35, 0.0, 0.75, 0.125, 0.5), (6, None, 1.35, 0.0, 0.75, 0.125, 0.5), (7, None, 1.35, 0.0, 0.75, 0.125, 0.5))
    assert d.gens == ((5, 4, 2, 1250.0, 1125.0, 6.5, None),)


def test_two_files_japanese_names_and_crlf():
    """発電機が別のファイルにあっても、名称が漢字(EUC・Shift_JIS)でも、改行が CR+LF でも同じに読む。"""
    lines = I.write_cards(I.sample()).split("\n")
    k = next(i for i, s in enumerate(lines) if s.startswith("G1"))
    named = [s.ljust(68) + "発電所" if s.startswith(("T ", "N ")) else s for s in lines[:k]]
    for enc in ("euc_jp", "cp932"):
        a, b = "\r\n".join([*named, "GEND", "STOP"]).encode(enc), "\r\n".join(["@ 注釈", "RUN  1.0", "DEND", *lines[k:]]).encode(enc)
        assert I.parse([a, b], I.sample().name) == I.sample()


def edit(find, new, count=1):
    s = I.write_cards(I.sample())
    assert find in s
    return s.replace(find, new, count).encode()


@pytest.mark.parametrize("raw,why", [
    (lambda: edit("T        1 ", "T        17"), "欄の外"),
    (lambda: edit("0.2000000 0.0500000", " 0.2000000 0.0500000"), "小数点|桁"),
    (lambda: edit("0.2000000", "   200000"), "小数点"),
    (lambda: edit("TEND", "S  1.0\nTEND"), "知らないカード"),
    (lambda: edit("T        1", "T\t       1"), "タブ"),
    (lambda: I.write_cards(I.sample()).replace("STOP\n", "").encode() * 2, "見出しが 2 つ"),
    (lambda: edit("G3 ", "@3 "), "G3 カードが無い"),
    (lambda: edit("1.0500000 0.0000000", "1.0500000 0.1000000"), "位相"),
    (lambda: edit("N       14", "N       13"), "2 つある"),
    (lambda: edit("N       14", "N       15"), "合わない"),
    (lambda: b"T  1\n", "見出しが無い"),
], ids=["欄の外の字", "1 桁ずれ", "小数点なし", "知らないカード", "タブ", "2 つの系", "G3 なし", "移相", "重複", "無いノード", "見出しなし"])
def test_unreadable_cards_stop_with_a_reason(raw, why):
    """読み違えたまま進まない。理由には行と欄だけを書き、カードの値は書かない。"""
    with pytest.raises(I.DeckError, match=why) as e:
        I.parse([raw()])
    assert not any(v in str(e.value) for v in ("0.2", "0.05", "200000", "1.05"))


# ---- 古典機の網にする
np = pytest.importorskip("numpy")

from ajg_analysis import classical as C  # noqa: E402


def swings(case):
    return [x for s in (case.fault, case.post) for x in (s.K, s.L, s.P0)] + [case.M, case.d0]


def test_wscc9_through_cards_reproduces_published_cct():
    """公開済みの 9 母線をカードに書いて読み戻し、公表の CCT 12 件と 1.5 ms 以内で合う(test_cert.py と同じ物差し)。"""
    net, info = I.to_net(through_cards(deck_of(C.load_net("wscc9"))), slack=1)
    rows = tomllib.loads((ROOT / "registry" / "cct_published.toml").read_text())["table"]["wang2018.wscc9"]["rows"]
    pub = {(fb, frozenset(tr)): cct for fb, tr, cct in rows}
    todo = {(bus, frozenset(net.branch[k][:2])): k for bus, k in I.faults(net)}
    assert set(todo) == set(pub) and len(pub) == 12
    for (bus, tr), k in todo.items():
        g = np.arange(pub[bus, tr] - 0.004, pub[bus, tr] + 0.004, 1e-3)
        first = np.flatnonzero(np.isfinite(C.scan(I.make_case(net, bus, k, 0.5), g, t_end=5.0, h=0.01)["slip"]))[0]
        assert first > 0 and g[first - 1] - 1.5e-3 < pub[bus, tr] < g[first] + 1.5e-3
    # 0.1 秒ごとの集計も、公表の値から数えたものと同じ
    want = [sum(k * 0.1 < c <= (k + 1) * 0.1 for c in pub.values()) for k in range(6)]
    assert list(I.summary(net)["first_unstable"].values()) == [*want, 0]


@pytest.mark.parametrize("circuits", [1, 2])
def test_ne39_through_cards_gives_the_same_swing_equation(circuits):
    """39 母線(タップ比つきの変圧器あり)。もとの網と同じ動揺の式になる。2 回線に分けて書けば、開くのは 1 回線だけ。"""
    src = C.load_net("ne39")
    src = replace(src, branch=tuple((f, t, 0.0 if tap else r, x, b, tap) for f, t, r, x, b, tap in src.branch))     # X カードに抵抗の欄は無い
    net, _ = I.to_net(through_cards(deck_of(src, circuits, mva=1000.0)), slack=src.slack)
    for bus, trip in ((22, (21, 22)), (1, (1, 39)), (29, (28, 29))):
        k = next(i for i, e in enumerate(net.branch) if set(e[:2]) == set(trip))
        want = C.make_case(src, bus, trip, 0.1)
        if circuits == 2:
            j = C.branch_index(src, trip)
            f, t, r, x, b, tap = src.branch[j]
            V = C.power_flow(src)
            E, Pm = C.internal(src, V)
            half = replace(src, branch=(*src.branch[:j], (f, t, 2 * r, 2 * x, b / 2, tap), *src.branch[j + 1:]))
            want = replace(want, post=C._swing(C._reduced(half, V, E), E, Pm))
        for a, b in zip(swings(I.make_case(net, bus, k, 0.1)), swings(want)):
            assert np.abs(a - b).max() < 2e-5 * max(1.0, np.abs(b).max())


def test_power_balance_branch_by_branch():
    """アドミタンス行列を使わず、枝ごとの電流を足して、カードに書いた発電・負荷・調相・電圧の指定に戻るかを見る。"""
    d = I.sample()
    net, info = I.to_net(d, I.SAMPLE_XD1)
    V = dict(zip(net.buses, C.power_flow(net)))
    out = {n: 0j for n in V}
    for f, t, n, r, x, yc in d.lines:
        i = (V[f] - V[t]) / complex(r, x)
        out[f] += n * V[f] * (i + 1j * yc * V[f]).conjugate()
        out[t] += n * V[t] * (-i + 1j * yc * V[t]).conjugate()
    for f, t, n, x, tap in d.trafos:                    # from 側 1 : tap。リアクタンスは to 側
        i = n * (tap * V[f] - V[t]) / complex(0, x)
        out[f] += tap * V[f] * i.conjugate()
        out[t] -= V[t] * i.conjugate()
    for no, v, pg, qg, pl, ql, yc in d.nodes:
        if no != info["slack"]:
            assert abs(out[no].real - (pg - pl)) < 1e-9
        if v:
            assert abs(abs(V[no]) - v) < 1e-9
        else:
            assert abs(out[no].imag - (qg - ql + yc * abs(V[no]) ** 2)) < 1e-9
    assert info["gap_p"] == pytest.approx(abs(out[2].real - 2.0), abs=1e-9)
    # 機械の定数は、自己容量の基準から系統の基準へ直る
    assert net.xd1 == pytest.approx({1: 0.3 / 2, 2: 0.4 / 3, 3: 0.25 / 1.5}) and net.H == pytest.approx({1: 5.5, 2: 12.75, 3: 4.875})


def test_missing_constants_are_named():
    with pytest.raises(I.DeckError, match="NGT = 6 の x'd が無い"):
        I.to_net(I.sample(), {2: 0.3})


# ---- 公開してよいのは集計だけ
def test_summary_has_only_counts():
    net, _ = I.to_net(I.sample(), I.SAMPLE_XD1)
    s = I.summary(net)
    assert set(s) == {"case", "machines", "faults", "damp", "first_unstable", "returns"}
    assert all(isinstance(v, int) for v in (s["machines"], s["faults"], s["returns"], *s["first_unstable"].values()))
    assert sum(s["first_unstable"].values()) == s["faults"] == 10
    few = I.summary(net, rows=I.sweep(net)[:I.MIN_FAULTS - 1])
    assert set(few) == {"case", "machines", "faults", "damp", "note"}


def test_summary_cannot_be_inverted():
    """もとの定数を全部 1 つずつ 0.5 % まで動かしても同じ集計になる組がいくつもある(集計から定数は決まらない)。数も定数より少ない。"""
    rng, d = np.random.default_rng(7), I.sample()
    want = I.summary(I.to_net(d, I.SAMPLE_XD1)[0])
    j = lambda v: v * (1 + rng.uniform(-5e-3, 5e-3)) if isinstance(v, float) else v  # noqa: E731
    same = 0
    for _ in range(8):
        e = replace(d, **{k: tuple(tuple(map(j, r)) for r in getattr(d, k)) for k in ("lines", "trafos", "nodes", "gens")})
        same += I.summary(I.to_net(e, {k: j(v) for k, v in I.SAMPLE_XD1.items()})[0]) == want
    assert same >= 3
    constants = sum(isinstance(v, float) and v != 0 for k in ("lines", "trafos", "nodes", "gens") for r in getattr(d, k) for v in r)
    assert 4 * (len(want["first_unstable"]) + 3) < constants


def public_files():
    """git が持っているファイルと、これから足しうるファイル(無視の対象でないもの)。"""
    r = subprocess.run(["git", "-C", str(ROOT), "ls-files", "-z", "--cached", "--others", "--exclude-standard"], capture_output=True, text=True)
    if r.returncode:
        pytest.skip("git の作業の木でない")
    return [ROOT / f for f in r.stdout.split("\0") if f and (ROOT / f).is_file()]


def is_card(line):
    kind = line[:2].strip()
    if line[:2] not in ("T ", "X ", "N ", "G1"):
        return False
    try:
        v = I._card(line.rstrip("\r"), kind, "")
    except I.DeckError:
        return False
    return sum(isinstance(x, float) for x in v.values()) >= 2


def test_no_cards_in_public_files():
    """Y 法のカードの形の行が、公開のファイルに 1 行も無い(作り物の例も、置かずに命令で書き出す)。"""
    assert sum(map(is_card, I.write_cards(I.sample()).split("\n"))) == 5 + 3 + 7 + 3      # この見分け方で、本当に見つかる
    hits = [f"{f.relative_to(ROOT)}:{i}" for f in public_files()
            for i, s in enumerate(f.read_bytes().decode("latin-1").replace("\\n", "\n").split("\n"), 1) if is_card(s)]
    assert hits == []


def test_data_outside_the_ignore_list_is_refused(tmp_path):
    """置き場が git の無視の対象になっていなければ読まない。既定の置き場は無視の対象。"""
    I.write_sample(tmp_path)
    assert I.missing("sample", tmp_path) is None                    # git の外
    subprocess.run(["git", "init", "-q", str(tmp_path)], check=True)
    assert "公開されうる" in I.missing("sample", tmp_path)
    (tmp_path / ".gitignore").write_text("*\n")
    assert I.missing("sample", tmp_path) is None
    if (ROOT / ".git").exists():
        assert subprocess.run(["git", "-C", str(ROOT), "check-ignore", "-q", "local/ieej/west10p/s"]).returncode == 0


def test_command_line(tmp_path, monkeypatch, capsys):
    monkeypatch.delenv("AGJ_IEEJ_DIR", raising=False)
    monkeypatch.setenv("AJG_IEEJ_DIR", str(tmp_path))
    assert cli.main(["--json", "ieej"]) == 0
    out = capsys.readouterr().out
    assert str(tmp_path) not in out and not any(c["ready"] for c in json.loads(out)["cases"])
    assert cli.main(["ieej", "run", "west10p"]) == 1 and "手元に無い" in capsys.readouterr().err
    assert cli.main(["ieej", "sample", str(tmp_path)]) == 0 and cli.main(["ieej", "sample", str(tmp_path)]) == 1      # 上書きしない
    capsys.readouterr()
    assert cli.main(["--json", "ieej", "run", "sample", "--detail"]) == 0
    assert json.loads(capsys.readouterr().out)["faults"] == 10
    assert len(json.loads((tmp_path / "out" / "sample.json").read_text())["rows"]) == 10


# ---- 本物(手元に配布データがあるときだけ)
@pytest.mark.parametrize("name,machines", [("west10p", 10), ("west10n", 10), ("east10p", 10), ("1m", 2)])
def test_real_data_if_present(name, machines):
    if why := I.missing(name):
        pytest.skip(why)
    net, info = I.load(name)
    assert len(net.gens) == machines and 0.8 < info["vmin"] <= info["vmax"] < 1.2
    assert I.summary(net)["machines"] == machines
    # 手元の定数の並び(3 つとも 0 でない行)が、公開のファイルに写っていない
    text = [" ".join(f.read_bytes().decode("latin-1").split()) for f in public_files()]
    d = I.read(I.case_files(name), name)
    for r in [r[3:6] for r in (*d.lines, *d.gens) if all(r[3:6])]:           # 線は r・x・y、機械は MVA・MW・慣性
        assert not any(sep.join(map(str, r)) in t for t in text for sep in (", ", ",", " ")), "手元の定数が、公開のファイルにある"
