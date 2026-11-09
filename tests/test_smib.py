"""1 機無限大母線: 臨界除去時間を原理の違う 2 つの道(等面積法・RK4 の模擬)で出して突き合わせる。デモのページの埋め込みも確かめる。"""
import json
import math
import re

import pytest

from ajg_analysis import smib
from ajg_analysis.registry import ROOT

CASES = [smib.Case(), smib.Case(H=1.75), smib.Case(m=0.25), smib.Case(m=0.5), smib.Case(Pm=0.7), smib.Case(H=5.0, Pm=0.8, m=0.25)]


def test_operating_point_from_power_flow():
    """P・Q・端子電圧から出した E'・無限大母線の電圧・δ0(Kundur の例 13.1 と同じ形の値。仮の定数の自己整合)。"""
    b = smib.base()
    assert b["E"] == pytest.approx(1.1626, abs=1e-4)
    assert b["EB"] == pytest.approx(0.90081, abs=1e-5)
    assert math.degrees(b["d0"]) == pytest.approx(41.77, abs=0.01)
    assert math.degrees(smib.curves(smib.Case())["d0"]) == pytest.approx(math.degrees(b["d0"]), abs=1e-6)


@pytest.mark.parametrize("c", CASES, ids=str)
def test_cct_two_ways_agree(c):
    """等面積法(閉じた式か事故中の道)と、模擬の二分探索の臨界除去時間の差は 0.05 ms 未満。"""
    e = smib.eac(c)
    t = smib.cct_rk4(c)
    assert e["tcr"] is not None and t is not None
    assert abs(t - e["tcr"]) < 5e-5


def test_cct_scales_with_sqrt_inertia():
    """事故中の出力が 0 なら CCT ∝ √H(閉じた式の形)。模擬でも同じになる。"""
    a, b = smib.cct_rk4(smib.Case()), smib.cct_rk4(smib.Case(H=smib.SYSTEM.H / 2))
    assert b == pytest.approx(a / math.sqrt(2), abs=5e-5)


def test_split_at_cct_and_equal_areas():
    c = smib.Case()
    t = smib.cct_rk4(c)
    assert smib.first_swing(c, t - 0.002)["stable"] and not smib.first_swing(c, t + 0.002)["stable"]
    ar = smib.areas(c, smib.eac(c)["dcr"])
    assert ar["A1"] == pytest.approx(ar["A2"], abs=1e-9)    # 臨界除去角で A1 = A2


def test_fault_farther_means_longer_cct():
    ts = [smib.cct_rk4(smib.Case(m=m)) for m in (0.0, 0.25, 0.5)]
    assert ts[0] < ts[1] < ts[2]


def test_no_cct_when_fault_keeps_enough_power():
    """事故中も入力より多く送れるとき(遠い事故・軽い出力)は 0.5 s まで脱調しない。"""
    assert smib.cct_rk4(smib.Case(Pm=0.6, m=0.8)) is None


def _embedded(name: str) -> dict:
    html = (ROOT / "docs" / "demos" / name).read_text(encoding="utf-8")
    m = re.search(r"const D = (\{.*?\});\n", html)
    assert m, f"{name} に埋め込みが無い"
    return json.loads(m.group(1))


def test_swing_page_embeds_current_constants():
    """ページの定数と照合の値が smib.py と同じ(定数は 1 か所。変えたら scripts/build_demo.py で作り直す)。"""
    d = _embedded("swing.html")
    assert d["sys"] == {k: getattr(smib.SYSTEM, k) for k in d["sys"]}
    for r in d["ref"]:
        s = smib.summary(smib.Case(**r["case"]))
        assert r["cct_rk4"] == pytest.approx(s["cct_rk4"], abs=1e-9)
        assert r["cct_eac"] == pytest.approx(s["cct_eac"], abs=1e-9)


def test_demos_json_follows_desk_rules():
    """desk の決まり(electron/rules.ts)と同じ形: path は docs/demos か out の下の .html、query は空か ?・# の短い英数字、外は読まない。"""
    d = json.loads((ROOT / "docs" / "demos.json").read_text(encoding="utf-8"))
    pages = [p for s in d["series"] for p in s["pages"]]
    assert pages
    for p in pages:
        assert re.fullmatch(r"(docs/demos|out)/(?:[\w.-]+/)*[\w.-]+\.html", p["path"]) and (ROOT / p["path"]).exists()
        assert {"id", "title", "estimated", "variants"} <= p.keys()
        assert all(re.fullmatch(r"(?:[?#][\w.=&%-]{1,200})?", v["query"]) for v in p["variants"])
        assert not (p.get("script_hosts") or p.get("tile_hosts") or p.get("font_hosts"))
        html = (ROOT / p["path"]).read_text(encoding="utf-8")
        assert not re.search(r"<(script|link|img)[^>]+(src|href)=\"https?:", html)     # 外から読まない
        assert not re.search(r"\b(fetch|XMLHttpRequest|WebSocket|window\.open)\s*\(|target=\"_blank\"", html)
