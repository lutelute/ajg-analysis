#!/usr/bin/env python3
"""二分探索の CCT が、証明した脱調の点より長く出る件数を、模擬の長さを変えて数える(New England 39 母線、D/M = 0.1 /s)。

    python3 scripts/bisect_bias.py          # registry/bisect_bias.json を書く(約 3 分)

「長い」は、二分探索が安定と答えた下端が、証明した脱調の点以上のこと。探索の幅(1 ms)の中の差は数えない。
長く出る原因は 2 つある: 境が 1 つでないことと、模擬の打ち切り(遅れて滑る事故を安定と見なす)。長さを変えると、後のほうが分かる。
"""
import json
from pathlib import Path

from ajg_analysis import classical as C

ROOT = Path(__file__).resolve().parent.parent
LENGTHS = (5.0, 10.0, 20.0, 30.0)


def main() -> int:
    cert = json.loads((ROOT / "registry" / "cct_certified.json").read_text())
    net, rows = C.load_net("ne39"), []
    for r in cert["points"]:
        if r["net"] != "ne39":
            continue
        p = sorted((t[s]["tc"], t[s]["verdict"]) for t in r["transitions"] for s in ("before", "after"))
        slip = min(x for x, v in p if v == "脱調")
        case = C.make_case(net, r["fault_bus"], tuple(r["trip"]), float(r["damp"]))
        b = {f"{T:.0f}": C.bisect_cct(case, t_end=T) for T in LENGTHS}
        rows.append({"id": r["id"], "alternations": sum(x[1] != y[1] for x, y in zip(p, p[1:])), "first_slip": slip,
                     "cct": {k: float(v["cct"]) for k, v in b.items()}, "lo": {k: float(v["lo"]) for k, v in b.items()}})
    many = [r for r in rows if r["alternations"] > 1]
    out = {"about": "二分探索(範囲 0.01〜1.0 s・幅 1 ms・相差角 180°)の答えと、証明した脱調の点の比べ。作り方は scripts/bisect_bias.py。鍵は模擬の長さ(秒)",
           "faults": len(rows), "many": len(many),
           "over_many": {f"{T:.0f}": sum(r["lo"][f"{T:.0f}"] >= r["first_slip"] for r in many) for T in LENGTHS},
           "over_single": {f"{T:.0f}": sum(r["lo"][f"{T:.0f}"] >= r["first_slip"] for r in rows if r["alternations"] == 1) for T in LENGTHS},
           "worst_ms": {f"{T:.0f}": round(1e3 * max(r["cct"][f"{T:.0f}"] - r["first_slip"] for r in many), 2) for T in LENGTHS}, "rows": rows}
    (ROOT / "registry" / "bisect_bias.json").write_text(json.dumps(out, ensure_ascii=False, indent=1) + "\n")
    print({k: v for k, v in out.items() if k != "rows"})
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
