"""親(All-Japan-Grid)の正典の版を読む。中身は書き換えない。"""
from __future__ import annotations

import json
import os
import subprocess
from pathlib import Path

from .registry import SERIES_ROOT

AJG_REF = "origin/main"


def ajg_root() -> Path:
    """AJG_ROOT を先に読み、無ければ AGJ_ROOT、どちらも無ければ隣の All-Japan-Grid。"""
    v = os.environ.get("AJG_ROOT") or os.environ.get("AGJ_ROOT")
    return Path(v) if v else SERIES_ROOT / "All-Japan-Grid"


def _show(root: Path, ref: str, path: str) -> str | None:
    r = subprocess.run(["git", "-C", str(root), "show", f"{ref}:{path}"], capture_output=True, text=True)
    return r.stdout if r.returncode == 0 else None


def info(ref: str = AJG_REF) -> dict:
    """正典の版(MODEL_VERSION.json)と大きさ(built/all.json の stats)。"""
    root = ajg_root()
    out: dict = {"root": str(root), "ref": ref}
    if not (root / ".git").exists():
        out["error"] = f"{root} は git のリポジトリではない"
        return out
    head = subprocess.run(["git", "-C", str(root), "log", "-1", "--format=%h %cI", ref],
                          capture_output=True, text=True).stdout.split()
    if head:
        out["commit"], out["committed"] = head[0], head[1]
    mv = _show(root, ref, "docs/data/MODEL_VERSION.json")
    if mv:
        m = json.loads(mv)
        out["model_version"] = m.get("model_version")
        out["generated_at"] = m.get("generated_at")
        out["steps_ng"] = [k for k, v in (m.get("steps") or {}).items() if v.get("status") != "ok"]
    built = _show(root, ref, "docs/data/built/all.json")
    if built:
        b = json.loads(built)
        out["nodes"], out["edges"] = len(b.get("nodes", [])), len(b.get("edges", []))
        # stats は途中の工程で書いたまま残ることがある(11-07: stats 17,842 点・中身 17,744 点)
        s = b.get("stats", {})
        if (s.get("n_nodes"), s.get("n_edges")) != (out["nodes"], out["edges"]):
            out["stats_stale"] = {"n_nodes": s.get("n_nodes"), "n_edges": s.get("n_edges")}
    return out
