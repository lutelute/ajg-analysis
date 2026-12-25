#!/usr/bin/env python3
"""証明済みの表(registry/cct_certified.json)を作り直す。重いので、工程ごとに k/m で分けて別々に走らせられる。

    python3 scripts/certify_all.py points  wscc9 0.5 OUT [k m]     # 切り替わりの両側の点を証明(全部の線路事故)
    python3 scripts/certify_all.py points  ne39  0.1 OUT [k m]
    python3 scripts/certify_all.py covers  wscc9 0.5 OUT [k m]     # 0〜0.6 s の除去時間を全部覆う
    python3 scripts/certify_all.py windows ne39  0.1 OUT [k m]     # points で見つけた脱調の窓の中を区間のまま覆う
    python3 scripts/certify_all.py recheck wscc9 0.5 OUT [k m]     # 独立の検査器(NE39 は脱調の点だけ。安定の点は 100 s を超え、桁が足りない)
    python3 scripts/certify_all.py andes   ne39  0.1 OUT [k m]     # ANDES で、切り替わりの間の点を解く
    python3 scripts/certify_all.py collect OUT                     # 集めて registry に書く

出力は 1 件 1 ファイルで、あるものは飛ばす。目安(1 コア): points は WSCC 9 で 5 秒・NE39 で 1〜3 分、covers は 10〜60 分、
windows は 10 分〜2 時間、recheck は 10 秒〜1 時間。
"""
from __future__ import annotations

import json
import os
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ajg_analysis import classical as C  # noqa: E402

TICKS = 2 ** 40


def _say(s: str) -> None:
    print(s, flush=True)


def _key(i: str, damp: str) -> str:
    return f"{i.replace(':', '_')}_{damp}"


def _write(f: Path, d: dict) -> None:
    f.parent.mkdir(parents=True, exist_ok=True)
    t = f.with_suffix(".tmp")
    t.write_text(json.dumps(d, ensure_ascii=False, indent=1))
    os.replace(t, f)


def _faults(net: str, k: int, m: int):
    return C.lines(C.load_net(net))[k::m]


def points(net, damp, out, k, m):
    from ajg_analysis.cert import prove as P
    for fb, tr in _faults(net, k, m):
        f = out / "points" / f"{_key(f'{net}:{fb}:{tr[0]}-{tr[1]}', damp)}.json"
        if not f.exists():
            _write(f, P.certify(net, fb, tr, damp, log=_say))


def covers(net, damp, out, k, m, a=0.0, b=0.6):
    from ajg_analysis.cert import cells as Z
    from ajg_analysis.cert import prove as P
    for fb, tr in _faults(net, k, m):
        p = P.problem(net, fb, tr, damp)
        f = out / "covers" / f"{_key(p.id, damp)}.json"
        if not f.exists():
            _write(f, Z.refine(p, Z.cover(p, a, b, log=_say), wmin=1e-7, log=_say))


def _points(net, damp, out):
    for f in sorted((out / "points").glob(f"{net}_*_{damp}.json")):
        yield json.loads(f.read_text())


def _split(i: str):
    net, fb, tr = i.split(":")
    return net, int(fb), tuple(int(x) for x in tr.split("-"))


def _todo_windows(net, damp, out):
    """脱調の窓を 0.4 ms くらいの小分けにする(止まっても、済んだ小分けは残る)。境に近い小分けほどセルが細かく、時間がかかる。"""
    for r in _points(net, damp, out):
        for j, (a, b) in enumerate(zip(r["transitions"], r["transitions"][1:])):
            if a["to"] == "脱調":
                u, v = a["after"]["tc_ticks"], b["before"]["tc_ticks"]
                n = max(3, round((v - u) / TICKS / 4e-4))
                cut = [u + (v - u) * q // n for q in range(n + 1)]
                # 端の小分けは、境から遠いほうと近いほうに分ける
                near = (v - u) // n // 8
                cut = sorted({*cut, u + near, v - near})
                yield from ((r["id"], j, q, x, y) for q, (x, y) in enumerate(zip(cut, cut[1:])))


def windows(net, damp, out, k, m):
    from ajg_analysis.cert import cells as Z
    from ajg_analysis.cert import prove as P
    for i, j, q, u, v in list(_todo_windows(net, damp, out))[k::m]:
        f = out / "windows" / f"{_key(i, damp)}_{j}_{q:03d}.json"
        if not f.exists():
            n, fb, tr = _split(i)
            _write(f, {**Z.cover(P.problem(n, fb, tr, damp), u / TICKS, v / TICKS, w0=4e-5, wmin=1e-8, K=5), "window": j, "part": q})
            _say(f"{f.name} 済み")


def recheck(net, damp, out, k, m):
    from ajg_analysis.cert import recheck as R
    big = net == "ne39"
    todo = [(p["t_after"], r["id"], p) for r in _points(net, damp, out) for t in r["transitions"] for p in (t["before"], t["after"])
            if p["verdict"] == "脱調" or (p["verdict"] == "安定" and not big)]
    for ta, i, p in sorted(todo, key=lambda x: x[0])[k::m]:
        f = out / "recheck" / f"{_key(i, damp)}_{p['tc_ticks']}.json"
        if f.exists():
            continue
        n, fb, tr = _split(i)
        span = ta * (2.2 if p["verdict"] == "安定" else 1) + 0.5          # 戻る範囲が核より狭いので、安定は長めに見る
        digits = 20 + 9 * span + 12                                       # 素朴な包みは 1 秒に 10^8 倍ほど膨らむ
        try:
            q = R.check(n, fb, tr, damp, p["tc_ticks"], p["verdict"], bits=int(digits * 3.33) + 80, order=int(digits / 0.9) + 4, tmax=span + 3)
        except (ArithmeticError, ZeroDivisionError) as e:
            q = {"tc_ticks": p["tc_ticks"], "want": p["verdict"], "ok": False, "error": repr(e)}
        _write(f, {**q, "id": i, "damp": damp, "kernel_t_after": ta})
        _say(f"{i} {p['tc']:.6f} {p['verdict']} {q['ok']} {q.get('t_after')} / {ta} ({q.get('seconds')} s)")


def andes(net, damp, out, k, m):
    from ajg_analysis import andes_check as A
    n = C.load_net(net)
    for r in list(_points(net, damp, out))[k::m]:
        f = out / "andes" / f"{_key(r['id'], damp)}.json"
        if f.exists() or not r["transitions"]:
            continue
        _, fb, tr = _split(r["id"])
        t = r["transitions"]
        tc = [0.5 * (x["before"]["tc"] + x["after"]["tc"]) for x in t]
        pts = [(tc[0] - .002, t[0]["before"]["verdict"])] + [(.5 * (a + b), x["to"]) for a, b, x in zip(tc, tc[1:], t)] + [(tc[-1] + .002, t[-1]["to"])]
        rows = []
        for x, want in pts:
            q = A.run(n, fb, tr, x, float(damp), t_end=20.0)
            got = "脱調" if q["slip"] is not None else "安定" if q["t_end"] >= 20 else "途中で止まった"
            rows.append({"tc": x, "proof": want, "andes": got, "slip": q["slip"], "max_deg": q["max_deg"], "t_end": q["t_end"]})
        _write(f, {"id": r["id"], "damp": damp, "points": rows})


def _join(parts: list[dict]) -> list[dict]:
    """小分けにした窓をつなぐ。端が続いていない所はつながない。"""
    out: list[dict] = []
    for r in sorted(parts, key=lambda r: (r["id"], r["range"][0])):
        w = out[-1] if out else None
        if w and w["id"] == r["id"] and w["damp"] == r["damp"] and w["data"] == r["data"] and w["range"][1] == r["range"][0]:
            w["range"][1] = r["range"][1]
            w["cells_tried"] += r["cells_tried"]
            w["seconds"] = round(w["seconds"] + r["seconds"], 1)
            for x in r["runs"]:
                y = w["runs"][-1]
                if y["verdict"] == x["verdict"] and y["to"] == x["from"]:
                    y["to"], y["cells"] = x["to"], y["cells"] + x["cells"]
                    if "t_after_max" in x:
                        y["t_after_max"] = max(y["t_after_max"], x["t_after_max"])
                else:
                    w["runs"].append(dict(x))
        else:
            out.append({k: v for k, v in r.items() if k not in ("window", "part")} | {"range": list(r["range"]), "runs": [dict(x) for x in r["runs"]]})
    return out


def collect(out: Path) -> dict:
    """1 件ずつの結果を集める。証明の判定の無い組は入れない。"""
    def read(kind):
        return [json.loads(f.read_text()) for f in sorted((out / kind).glob("*.json"))]
    rc = {(r["id"], r["damp"], r["tc_ticks"]): r for r in read("recheck")}
    pts = []
    for r in read("points"):
        for t in r["transitions"]:
            for s in ("before", "after"):
                p = t[s]
                p.pop("seconds", None)
                q = rc.get((r["id"], r["damp"], p.get("tc_ticks")))
                if q:
                    p["recheck"] = {"ok": q["ok"] and q["want"] == p["verdict"], "t_after": q.get("t_after"), "bits": q.get("bits")}
            t.pop("float_was_wrong", None)
        r["damp"] = str(r["damp"])
        pts.append(r)
    return {"about": "証明した除去時間の切り替わり(ajg-analysis cct)。作り方は scripts/certify_all.py、意味は docs/CERT.md。時刻の正本は tc_ticks / 2^40 秒",
            "points": pts, "covers": read("covers"), "windows": _join(read("windows")), "andes": read("andes")}


def main(a: list[str]) -> int:
    if len(a) == 2 and a[0] == "collect":
        d = collect(Path(a[1]))
        _write(ROOT / "registry" / "cct_certified.json", d)
        _say(f"切り替わり {sum(len(r['transitions']) for r in d['points'])}・覆い {len(d['covers'])}・窓 {len(d['windows'])}・ANDES {len(d['andes'])}")
        return 0
    jobs = {f.__name__: f for f in (points, covers, windows, recheck, andes)}
    if len(a) not in (4, 6) or a[0] not in jobs:
        print(__doc__, file=sys.stderr)
        return 2
    k, m = (int(a[4]), int(a[5])) if len(a) == 6 else (0, 1)
    jobs[a[0]](a[1], a[2], Path(a[3]), k, m)
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
