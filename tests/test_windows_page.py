"""除去時間の窓のページ(docs/demos/windows.html)。ページの JS の計算が、証明した判定と合うかを見る。"""
import json
import re
import shutil
import subprocess

import pytest

from ajg_analysis.registry import ROOT

PAGE = ROOT / "docs" / "demos" / "windows.html"


def _data() -> dict:
    return json.loads(re.search(r"<script>const D=(\{.*?\});SW\.", PAGE.read_text(), re.S).group(1).replace("<\\/", "</"))


def test_page_is_self_contained():
    h = PAGE.read_text()
    assert not re.search(r"(src|href)\s*=\s*[\"']https?:|@import|fetch\(|XMLHttpRequest", h)
    assert "__DATA__" not in h and "<!--KIT-->" not in h


@pytest.mark.skipif(shutil.which("node") is None, reason="node が無い")
def test_js_simulation_agrees_with_proofs(tmp_path):
    """証明した点(境の両側)で、ページの模擬の判定が証明と合う。"""
    d = _data()["net"]
    f = tmp_path / "t.js"
    f.write_text(f"const SW=require({json.dumps(str(ROOT / 'scripts' / 'templates' / 'windows.js'))});const N={json.dumps(d)};"
                 "console.log(JSON.stringify(N.points.map(p=>{const s=SW.sim(N,p.tc,30);return [p.tc,p.verdict,s.slip]})))")
    out = json.loads(subprocess.run(["node", str(f)], capture_output=True, text=True, check=True).stdout)
    assert len(out) >= 6
    for tc, verdict, slip in out:
        assert (slip is not None) == (verdict == "脱調"), (tc, verdict, slip)


@pytest.mark.skipif(shutil.which("node") is None, reason="node が無い")
def test_prefault_voltage_is_recovered():
    """網の図の母線の電圧: 除去後の行列の作り方を、事故の前の潮流の電圧で確かめる(線を外さなければ潮流に戻る)。"""
    np = pytest.importorskip("numpy")
    import sys
    sys.path.insert(0, str(ROOT))
    from ajg_analysis import classical as C
    from scripts import build_windows as B
    net = C.load_net("ne39")
    V = C.power_flow(net)
    E, _ = C.internal(net, V)
    U = np.array(B._bus_voltage(net, V, E))
    v = (U[:, ::2] + 1j * U[:, 1::2]) @ np.exp(1j * np.angle(E))
    assert np.abs(v - V).max() < 1e-4


def test_partial_covers_are_not_counted():
    """途中までしか覆えていない事故は、件数にも図にも入れない。"""
    pytest.importorskip("numpy")
    from scripts import build_windows as B
    run = lambda v, a, b: {"verdict": v, "from": a, "to": b, "cells": 1}
    full = {"id": "ne39:1:1-2", "range": [0.0, 0.5], "runs": [run("安定", 0.0, 0.2), run("未決", 0.2, 0.2001), run("脱調", 0.2001, 0.5)]}
    part = {"id": "ne39:2:1-2", "range": [0.1, 0.5], "runs": [run("脱調", 0.1, 0.5)]}
    d = B.cover39_data({"covers": [full, part]})
    assert [r["name"] for r in d["rows"]] == ["母線1・線1-2"]
    assert "線路事故 1 件" in d["title"] and "0.5 秒まで安定" not in d["title"]
