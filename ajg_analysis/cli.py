"""ajg-analysis: AJG シリーズの解析の道具の台帳と、道具が動くかの確かめ。

    ajg-analysis tools [--kind 種類]   解析の道具の台帳(シリーズ全体)と入口の有無
    ajg-analysis benchmarks           道具を確かめる例題の台帳
    ajg-analysis canon                親(All-Japan-Grid)の正典の版と大きさ
    ajg-analysis smoke [事例...]      ANDES が手元で動くか(kundur・ieee14)
    ajg-analysis check                台帳の食い違い
    ajg-analysis cct                  臨界故障除去時間(CCT)の、証明済みの切り替わりの表
    ajg-analysis cct --prove 事故 秒...  除去時間の安定・脱調をその場で証明する(事故は wscc9:7:5-7 の形)
    ajg-analysis claims               主な数字と、確かめた道の一覧
    ajg-analysis ieej                 電気学会の標準モデル: 手元の置き場と、足りないもの(定数はこのリポジトリに無い)
    ajg-analysis ieej run 系          線路事故の CCT の分布(公開してよい集計だけ。--detail で 1 件ずつを置き場に書く)
    ajg-analysis ieej sample 場所     同じ形の、作り物の例を書き出す

    --json を付けると JSON で出す
"""
from __future__ import annotations

import argparse
import dataclasses
import json
import sys
import unicodedata

from . import canon, smoke
from .registry import REGISTRY, ROOT, entry_exists, load, problems, repo_dir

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


def cmd_cct(a) -> int:
    f = REGISTRY / "cct_certified.json"
    if a.prove:
        try:
            from .cert import prove as P
        except ImportError as e:
            print(f"✕ 証明の道具が要る: python3 -m pip install -e '.[cert]'({e})", file=sys.stderr)
            return 1
        try:
            net, bus, tr = a.prove.split(":")
            trip = tuple(int(x) for x in tr.split("-")) if tr not in ("", "none") else None
            p = P.problem(net, int(bus), trip, a.damp)
        except (ValueError, StopIteration, FileNotFoundError, KeyError) as e:
            print(f"✕ 事故の書き方は wscc9:7:5-7(系:母線:外す線)。系は wscc9・ne39({e})", file=sys.stderr)
            return 2
        rows = [{"id": p.id, "damp": a.damp, **P.prove(p, t)} for t in a.times]
        if a.json:
            print(json.dumps(rows, ensure_ascii=False, indent=1))
        else:
            print(_table([[r["id"], a.damp, f"{r['tc']:.6f}", r["verdict"], f"{r['t_after']:.2f}", f"{r['seconds']:.1f}"] for r in rows],
                         ["事故", "D/M", "除去時間 s", "判定", "決まった時刻 s", "計算 s"]))
        return 0 if all(r["verdict"] != "未決" for r in rows) else 1
    d = json.loads(f.read_text()) if f.exists() else {"points": [], "covers": [], "windows": []}
    if a.json:
        print(json.dumps(d, ensure_ascii=False, indent=1))
        return 0
    rows = []
    for r in d["points"]:
        for k, t in enumerate(r["transitions"]):
            rows.append([r["id"] if k == 0 else "", r["damp"] if k == 0 else "", f"{t['before']['tc']:.6f} {t['before']['verdict']}",
                         f"{t['after']['tc']:.6f} {t['after']['verdict']}", f"{(t['after']['tc'] - t['before']['tc']) * 1e6:.0f}"])
    print(_table(rows, ["事故(系:母線:外す線)", "D/M", "手前 s", "先 s", "間 µs"]))
    print(f"\n全範囲を覆った証明 {len(d['covers'])} 件・脱調の窓を区間で覆った証明 {len(d['windows'])} 件(--json で中身)。模型と示し方は docs/CERT.md")
    return 0


def cmd_claims(a) -> int:
    d = json.loads((ROOT / "docs" / "claims.json").read_text())
    if a.json:
        print(json.dumps(d, ensure_ascii=False, indent=1))
        return 0
    mark = {"確かめた": "✓", "条件つき": "△", "未確認": "？"}
    for c in d["claims"]:
        print(f"{mark[c['state']]} {c['state']}  {c['id']}\n    {c['text']}")
        for x in c["paths"]:
            print(f"    ・{x}")
    return 0


def cmd_ieej(a) -> int:
    from pathlib import Path

    from . import ieej as I
    say = (lambda v, text: print(json.dumps(v, ensure_ascii=False, indent=1) if a.json else text))
    try:
        if a.do == "sample":
            if not a.what:
                print("✕ 書き出す場所を書く: ajg-analysis ieej sample 場所", file=sys.stderr)
                return 2
            files = [str(f) for f in I.write_sample(Path(a.what))]
            say(files, "\n".join(files) + f"\n動かす: AJG_IEEJ_DIR={a.what} ajg-analysis ieej run sample")
            return 0
        root = I.data_dir()
        where = "AJG_IEEJ_DIR" if root != I.ROOT / "local" / "ieej" else "local/ieej"      # 個人の環境のパスは出さない
        if a.do == "status":
            rows = []
            for n in {**I.CASES, **I.settings(root).get("files", {})}:
                try:
                    why = I.missing(n, root)
                except I.DeckError as e:
                    why = f"読めない: {e}"
                rows.append({"case": n, "ready": why is None, "why": why})
            say({"where": where, "cases": rows}, f"置き場: {where}(定数はこのリポジトリに無い。置き方と前提は docs/IEEJ.md)\n"
                + _table([["✓" if r["ready"] else "—", r["case"], r["why"] or "動かせる"] for r in rows], ["", "系", "足りないもの"]))
            return 0
        if not a.what:
            print("✕ 系の名前を書く: ajg-analysis ieej run west10p", file=sys.stderr)
            return 2
        net, info = I.load(a.what, root)
        rows = I.sweep(net, a.damp)
        out = I.summary(net, a.damp, rows)
        if a.detail:
            f = root / "out" / f"{a.what}.json"
            f.parent.mkdir(exist_ok=True)
            if I.exposed(f):
                print("✕ 置き場が git の無視の対象になっていないので、1 件ずつの値は書かない", file=sys.stderr)
                return 1
            f.write_text(json.dumps({"case": a.what, "damp": a.damp, "power_flow": info, "rows": rows}, ensure_ascii=False, indent=1))
            print(f"1 件ずつの値を、置き場の out/{f.name} に書いた(公開しない)", file=sys.stderr)
        text = f"{a.what}: 機 {out['machines']}・線路事故 {out['faults']} 件・減衰 D/M = {a.damp} /s(古典機)\n"
        if "first_unstable" in out:
            text += _table([[k, v] for k, v in out["first_unstable"].items()], ["最初に脱調する除去時間", "件数"])
            text += f"\nそのあと安定に戻る除去時間がある事故: {out['returns']} 件(刻み {I.TC_STEP} 秒で見えたものだけ)"
        say(out, text + out.get("note", ""))
        return 0
    except ImportError as e:
        print(f"✕ numpy が要る: python3 -m pip install numpy({e})", file=sys.stderr)
    except (I.DeckError, FileExistsError, RuntimeError) as e:
        print(f"✕ {e}", file=sys.stderr)
    return 1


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
    c = sub.add_parser("cct")
    c.add_argument("times", nargs="*", type=float, help="除去時間(秒)")
    c.add_argument("--prove", metavar="事故", help="wscc9:7:5-7 のように、系:事故の母線:外す線")
    c.add_argument("--damp", default="0.5", help="一様な減衰 D/M(1/s、10 進)")
    sub.add_parser("claims")
    j = sub.add_parser("ieej")
    j.add_argument("do", nargs="?", default="status", choices=["status", "run", "sample"])
    j.add_argument("what", nargs="?", help="run なら系の名前、sample なら書き出す場所")
    j.add_argument("--damp", type=float, default=0.5, help="一様な減衰 D/M(1/s)")
    j.add_argument("--detail", action="store_true", help="1 件ずつの値を、置き場の out/ に書く(公開しない)")
    a = ap.parse_args(argv)
    if a.cmd == "cct" and bool(a.prove) != bool(a.times):
        ap.error("証明するときは --prove 事故 と除去時間(秒)の両方を書く")
    if a.cmd == "smoke" and (bad := [c for c in a.cases if c not in smoke.CASES]):
        ap.error(f"smoke の事例は {', '.join(smoke.CASES)} のどれか(違う: {', '.join(bad)})")
    return {"tools": cmd_tools, "benchmarks": cmd_benchmarks, "canon": cmd_canon,
            "smoke": cmd_smoke, "check": cmd_check, "cct": cmd_cct, "claims": cmd_claims, "ieej": cmd_ieej}[a.cmd](a)


if __name__ == "__main__":
    sys.exit(main())
