"""台帳(registry/*.toml)を読み、入口のファイルがあるかを確かめる。"""
from __future__ import annotations

import os
import subprocess
import tomllib
from dataclasses import dataclass
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = Path(os.environ.get("AJG_ANALYSIS_REGISTRY", ROOT / "registry"))
# project_Hayashi(シリーズのリポジトリが並ぶ所)
SERIES_ROOT = Path(os.environ.get("AJG_SERIES_ROOT", ROOT.parent))

KINDS = {"潮流", "過渡安定度", "小信号", "電圧安定", "短絡", "周波数", "SSO", "感度",
         "起動停止", "逆問題", "災害", "配電"}
STATUSES = {"あり", "試作", "これから"}
BENCH_STATUSES = {"未取得", "取得済み", "再現済み"}
# 手元のチェックアウトが古いことがあるので、git のリポジトリはこの版で確かめる(無ければ HEAD)
GIT_REF = {"All-Japan-Grid": "origin/main"}


@dataclass(frozen=True)
class Tool:
    id: str
    title: str
    repo: str
    path: str
    kind: str
    model: str
    status: str
    note: str = ""
    private: bool = False   # 非公開のリポジトリ(手元にあるときだけ確かめる)


@dataclass(frozen=True)
class Benchmark:
    id: str
    title: str
    source: str
    has: str
    use: str
    status: str
    note: str = ""


@dataclass
class Registry:
    tools: dict[str, Tool]
    benchmarks: dict[str, Benchmark]


def _read(name: str) -> dict:
    with open(REGISTRY / name, "rb") as f:
        return tomllib.load(f)


def load() -> Registry:
    tools = {k: Tool(id=k, **v) for k, v in _read("tools.toml").get("tools", {}).items()}
    benches = {k: Benchmark(id=k, **v) for k, v in _read("benchmarks.toml").get("benchmarks", {}).items()}
    return Registry(tools=tools, benchmarks=benches)


def repo_dir(repo: str) -> Path:
    """repo のフォルダ。ajg- への改名の途中なので、無ければ agj- の旧名も探す。"""
    p = SERIES_ROOT / repo
    if p.exists():
        return p
    for a, b in (("ajg-", "agj-"), ("agj-", "ajg-")):
        if repo.startswith(a) and (SERIES_ROOT / (b + repo[len(a):])).exists():
            return SERIES_ROOT / (b + repo[len(a):])
    return p


def _git_ref(d: Path, repo: str) -> str | None:
    if not (d / ".git").exists():
        return None
    ref = GIT_REF.get(repo, "HEAD")
    ok = subprocess.run(["git", "-C", str(d), "rev-parse", "--verify", "-q", ref],
                        capture_output=True).returncode == 0
    return ref if ok else "HEAD"


def entry_exists(t: Tool) -> tuple[bool, str]:
    """入口のファイルがあるか。(有無, どこで確かめたか)"""
    d = repo_dir(t.repo)
    if not d.exists():
        return False, f"{d} が無い"
    ref = _git_ref(d, t.repo)
    if ref:
        r = subprocess.run(["git", "-C", str(d), "cat-file", "-e", f"{ref}:{t.path}"], capture_output=True)
        if r.returncode == 0:
            return True, f"{d.name}@{ref}"
        # まだコミットしていない新しい入口は、作業の木にあれば良しとする
        return (d / t.path).exists(), f"{d.name}(作業の木)"
    return (d / t.path).exists(), d.name


def problems(r: Registry, check_files: bool = True) -> list[str]:
    out = []
    for t in r.tools.values():
        if t.kind not in KINDS:
            out.append(f"{t.id}: kind {t.kind!r} は {sorted(KINDS)} のどれでもない")
        if t.status not in STATUSES:
            out.append(f"{t.id}: status {t.status!r} は {sorted(STATUSES)} のどれでもない")
        if t.status == "これから" and t.repo != "ajg-analysis":
            out.append(f"{t.id}: これから作るものは ajg-analysis に置く")
        if check_files and not (t.private and not repo_dir(t.repo).exists()):
            ok, where = entry_exists(t)
            if not ok:
                out.append(f"{t.id}: 入口 {t.repo}/{t.path} が見つからない({where})")
    for b in r.benchmarks.values():
        if b.status not in BENCH_STATUSES:
            out.append(f"{b.id}: status {b.status!r} は {sorted(BENCH_STATUSES)} のどれでもない")
        if b.source.startswith("http") and not b.source.startswith("https://"):
            out.append(f"{b.id}: source は https で書く")
    return out
