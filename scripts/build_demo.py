#!/usr/bin/env python3
"""desk の「デモ」に出す見せるページを書く(一覧は docs/demos.json)。

    python3 scripts/build_demo.py            # 2 枚とも書き直す
    python3 scripts/build_demo.py swing      # 過渡安定度の動く図だけ
    python3 scripts/build_demo.py ledger     # 解析の道具の台帳と例題だけ

swing.html  1 機無限大母線の動揺をページの JS でその場で解く。定数と照合の値は ajg_analysis/smib.py から埋め込む
            (定数は smib.py の 1 か所。ページの JS の CCT と Python の CCT を並べて見せる)
ledger.html python3 -m ajg_analysis --json tools・benchmarks の結果を埋め込む。入口を確かめた場所はリポジトリの名前だけにする

どちらも 1 枚で完結し、外からは何も読まない(desk の枠は sandbox="allow-scripts" で fetch・新しい窓を使えない)。
雛形は scripts/templates/*.html。オーナー 2026-11-09「全ての機能でこのようなデモ欲しいよね」
"""
from __future__ import annotations

import json
import re
import subprocess
import sys
from dataclasses import asdict
from datetime import date
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ajg_analysis import smib  # noqa: E402

TEMPLATES = ROOT / "scripts" / "templates"
OUT = ROOT / "docs" / "demos"


def _embed(template: str, data: dict) -> str:
    js = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    html = (TEMPLATES / template).read_text(encoding="utf-8")
    assert html.count("__DATA__") == 1, template
    return html.replace("__DATA__", js)


def swing_data() -> dict:
    """場面で使う条件(基の場合・慣性が半分・事故点が中ほど)の照合の値を Python で出す。"""
    s = smib.SYSTEM
    cases = [smib.Case(), smib.Case(H=s.H / 2), smib.Case(m=0.5)]
    return {"built": date.today().isoformat(), "source": smib.SOURCE, "sys": asdict(s), "base": smib.base(s),
            "ref": [smib.summary(c, s) for c in cases]}


def _cli(*args: str) -> list[dict]:
    out = subprocess.run([sys.executable, "-m", "ajg_analysis", "--json", *args], cwd=ROOT, capture_output=True, text=True)
    if not out.stdout.strip():
        raise SystemExit(f"ajg_analysis {' '.join(args)} が何も返さない: {out.stderr.strip()}")
    return json.loads(out.stdout)


def _where(v: str | None) -> str:
    """入口を確かめた場所から手元のパスを落とす(公開のリポジトリなので、リポジトリの名前と版だけを残す)。"""
    v = v or ""
    if re.fullmatch(r"[\w.-]+(@[\w./-]+)?(\(作業の木\))?", v):
        return v
    return "手元に無い" if "無い" in v else "手元で確かめた"


def ledger_data() -> dict:
    tools = _cli("tools")
    for t in tools:
        t["checked_at"] = _where(t.get("checked_at"))
    return {"built": date.today().isoformat(), "tools": tools, "benchmarks": _cli("benchmarks")}


PAGES = {
    "swing": ("swing.html", swing_data),
    "ledger": ("ledger.html", ledger_data),
}


def main(argv: list[str]) -> int:
    names = argv or list(PAGES)
    if bad := [n for n in names if n not in PAGES]:
        print(f"ページは {', '.join(PAGES)} のどれか(違う: {', '.join(bad)})", file=sys.stderr)
        return 2
    OUT.mkdir(parents=True, exist_ok=True)
    for n in names:
        tpl, data = PAGES[n]
        html = _embed(tpl, data())
        (OUT / tpl).write_text(html, encoding="utf-8")
        print(f"書いた docs/demos/{tpl}({len(html.encode()) / 1024:.1f} KB)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
