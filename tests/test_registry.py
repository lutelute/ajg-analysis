"""台帳の食い違いと、親の正典の読み方。"""
import importlib.util

import pytest

from ajg_analysis import canon
from ajg_analysis.registry import KINDS, load, problems, repo_dir


def test_registry_is_consistent():
    r = load()
    assert problems(r, check_files=False) == []
    assert len(r.tools) >= 21 and len(r.benchmarks) >= 6
    # オーナーの 3 本の柱(電中研の道具・過渡安定度・災害)が、これから作るものとして載っている
    todo = {t.id for t in r.tools.values() if t.status == "これから"}
    assert {"analysis.cpat_bridge", "analysis.ts_detailed", "analysis.disaster_dynamic"} <= todo
    assert {t.kind for t in r.tools.values()} <= KINDS


def test_entries_exist_in_series():
    r = load()
    if not repo_dir("All-Japan-Grid").exists():
        pytest.skip("隣に All-Japan-Grid が無い")
    assert problems(r) == []


def test_repo_dir_follows_rename(tmp_path, monkeypatch):
    from ajg_analysis import registry
    (tmp_path / "agj-hazard").mkdir()
    monkeypatch.setattr(registry, "SERIES_ROOT", tmp_path)
    assert registry.repo_dir("ajg-hazard") == tmp_path / "agj-hazard"   # 改名の前は旧名を見る
    (tmp_path / "ajg-hazard").mkdir()
    assert registry.repo_dir("ajg-hazard") == tmp_path / "ajg-hazard"   # 改名の後は新名


def test_ajg_root_env(monkeypatch, tmp_path):
    monkeypatch.delenv("AJG_ROOT", raising=False)
    monkeypatch.setenv("AGJ_ROOT", str(tmp_path / "old"))
    assert canon.ajg_root() == tmp_path / "old"          # 旧名も読む
    monkeypatch.setenv("AJG_ROOT", str(tmp_path / "new"))
    assert canon.ajg_root() == tmp_path / "new"          # 新名を先に読む


@pytest.mark.skipif(importlib.util.find_spec("andes") is None, reason="andes が無い")
def test_smoke_andes_runs():
    from ajg_analysis import smoke
    v = smoke.andes_tds("ieee14", tf=1.0)
    assert v["ok"] and v["machines"] == {"GENROU": 5}


def test_no_lab_details_in_public_files():
    """公開のリポジトリなので、研究室の計算機・アドレス・個人の環境のパスを書かない(2026-11-07 オーナー)。"""
    import re
    import subprocess
    from ajg_analysis.registry import ROOT
    files = subprocess.run(["git", "-C", str(ROOT), "ls-files"], capture_output=True, text=True).stdout.split()
    files = files or [str(p.relative_to(ROOT)) for p in ROOT.rglob("*") if p.is_file() and ".git" not in p.parts]
    # 形で見る(アドレス・ssh の宛先・手元とサーバーのパス)。計算機の名前は、手元で AJG_PRIVATE_NAMES(カンマ区切り)に入れて足す
    pats = [r"\b10\.\d+\.\d+\.\d+", r"\b100\.\d+\.\d+\.\d+", r"\b192\.168\.", r"\w+@\d+\.\d+",
            r"/Users/", r"/home/", r"/root/", r"/mnt/", r"~/"]
    import os
    pats += [re.escape(n) for n in os.environ.get("AJG_PRIVATE_NAMES", "").split(",") if n.strip()]
    bad = re.compile("|".join(pats))
    hits = []
    for f in files:
        if f.startswith("tests/"):
            continue
        p = ROOT / f
        if p.suffix in (".md", ".toml", ".py", ".txt", ".yml", ".yaml", ".json", ".html", ".js") and p.exists():
            hits += [f"{f}: {m.group(0)}" for m in bad.finditer(p.read_text(encoding="utf-8"))]
    assert hits == []
