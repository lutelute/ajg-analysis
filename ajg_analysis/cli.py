"""ajg-analysis: AJG シリーズの解析の道具の台帳と、道具が動くかの確かめ。

    ajg-analysis tools [--kind 種類]   解析の道具の台帳(シリーズ全体)と入口の有無
    ajg-analysis benchmarks           道具を確かめる例題の台帳
    ajg-analysis canon                親(All-Japan-Grid)の正典の版と大きさ
    ajg-analysis smoke [事例...]      ANDES が手元で動くか(kundur・ieee14)
    ajg-analysis check                台帳の食い違い

    --json を付けると JSON で出す
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import sys
import unicodedata

from . import canon, smoke
from .registry import entry_exists, load, problems, repo_dir

MARK = {"あり": "●", "試作": "◐", "これから": "○"}


def _w(s: str) -> int:
    return sum(2 if unicodedata.east_asian_width(c) in "WF" else 1 for c in s)


def _pad(s: str, n: int) -> str:
    return s + " " * max(0, n - _w(s))


def _table(rows: list[list[str]], head: list[str]) -> str:
    cols = [max(_w(str(r[i])) for r in [head, *rows]) for i in range(len(head))]
    line = lambda r: "  ".join(_pad(str(c), cols[i]) for i, c in enumerate(r)).rstrip()  # noqa: E731
    return "\n".join([line(head), line(["-" * c for c in cols]), *map(line, rows)])


def cmd_tools(a) -> int:
    r = load()
    ts = [t for t in r.tools.values() if not a.kind or t.kind == a.kind]
    rows = []
    for t in ts:
        if t.private and not repo_dir(t.repo).exists():
            ok, where = None, "手元に無い(非公開のリポジトリ)"
        else:
            ok, where = entry_exists(t)
        rows.append({**dataclasses.asdict(t), "entry_ok": ok, "checked_at": where})
    if a.json:
        print(json.dumps(rows, ensure_ascii=False, indent=1))
        return 0
    print(_table([[MARK[x["status"]] + " " + x["status"], x["kind"], x["id"], x["repo"],
                   {True: "✓", False: "✕", None: "—"}[x["entry_ok"]], x["title"]] for x in rows],
                 ["状態", "種類", "id", "リポジトリ", "入口", "中身"]))
    print("\n● あり  ◐ 試作(動くが検証の途中)  ○ これから(ajg-analysis で作る)  入口 — = 非公開のリポジトリで手元に無い")
    return 0 if all(x["entry_ok"] is not False for x in rows) else 1


def cmd_benchmarks(a) -> int:
    r = load()
    rows = [dataclasses.asdict(b) for b in r.benchmarks.values()]
    if a.json:
        print(json.dumps(rows, ensure_ascii=False, indent=1))
        return 0
    print(_table([[b["status"], b["id"], b["title"], b["use"]] for b in rows], ["状態", "id", "例題", "使い道"]))
    return 0


def cmd_canon(a) -> int:
    v = canon.info()
    if a.json:
        print(json.dumps(v, ensure_ascii=False, indent=1))
        return 0
    if "error" in v:
        print("✕", v["error"])
        return 1
    print(f"親      {v['root']}({v['ref']} {v.get('commit')} {v.get('committed')})")
    print(f"正典    model_version {v.get('model_version')}・作った時刻 {v.get('generated_at')}")
    print(f"大きさ  点 {v.get('nodes'):,}・線 {v.get('edges'):,}(built/all.json の中身を数えた)")
    if v.get("stats_stale"):
        st = v["stats_stale"]
        print(f"⚠ all.json の stats は点 {st['n_nodes']:,}・線 {st['n_edges']:,} で、中身と合っていない")
    if v.get("steps_ng"):
        print("⚠ 作り直しで ok でなかった工程:", ", ".join(v["steps_ng"]))
    return 0


def cmd_smoke(a) -> int:
    res = smoke.run(a.cases or None)
    if a.json:
        print(json.dumps(res, ensure_ascii=False, indent=1))
    else:
        for x in res:
            if not x.get("solver"):
                print("✕", x["case"], x.get("error"))
                continue
            print(f"{'✓' if x['ok'] else '✕'} {x['case']:7s} {x['solver']}  潮流 {'収束' if x['pflow'] else '不収束'}  "
                  f"{x['tf_s']} 秒の模擬に {x['seconds']} 秒  機 {x['machines']}  ω {x.get('omega_min')}〜{x.get('omega_max')}")
        print("(道具が動くかだけ。答えが正しいかは段 1 の例題で確かめる)")
    return 0 if all(x.get("ok") for x in res) else 1


def cmd_check(a) -> int:
    p = problems(load())
    if a.json:
        print(json.dumps(p, ensure_ascii=False, indent=1))
    else:
        print("\n".join(p) if p else "台帳に食い違いは無い")
    return 1 if p else 0


def main(argv: list[str] | None = None) -> int:
    ap = argparse.ArgumentParser(prog="ajg-analysis", description=__doc__,
                                 formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--json", action="store_true")
    sub = ap.add_subparsers(dest="cmd", required=True)
    t = sub.add_parser("tools")
    t.add_argument("--kind")
    sub.add_parser("benchmarks")
    sub.add_parser("canon")
    s = sub.add_parser("smoke")
    s.add_argument("cases", nargs="*", help=f"{', '.join(smoke.CASES)}(省くと全部)")
    sub.add_parser("check")
    a = ap.parse_args(argv)
    if a.cmd == "smoke" and (bad := [c for c in a.cases if c not in smoke.CASES]):
        ap.error(f"smoke の事例は {', '.join(smoke.CASES)} のどれか(違う: {', '.join(bad)})")
    return {"tools": cmd_tools, "benchmarks": cmd_benchmarks, "canon": cmd_canon,
            "smoke": cmd_smoke, "check": cmd_check}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
