#!/usr/bin/env python3
"""境のまわりを 0.25 µs の刻みで模擬し、模擬の時間の刻みを 3 通りに変えて、細い帯の位置が動かないかを見る。

    python3 scripts/micro_bands.py          # registry/micro_bands.json を書く(約 2 分)

証明ではなく、倍精度の模擬(RK4、60 秒まで)の結果。10 µs 刻みの探し方で見落とす帯がまだあることの根拠。
"""
import json
from pathlib import Path

import numpy as np

from ajg_analysis import classical as C

ROOT = Path(__file__).resolve().parent.parent
PLACES = ((22, (22, 23), 0.2108772), (16, (16, 21), 0.1548476), (21, (16, 21), 0.1931406))     # 証明と模擬の切り替わりが合わなかった所
STEP, HALF, STEPS = 2.5e-7, 25e-6, (0.005, 0.0025, 0.00125)


def main() -> int:
    net, rows = C.load_net("ne39"), []
    for bus, trip, mid in PLACES:
        case, g, found = C.make_case(net, bus, trip, 0.1), mid + np.arange(-HALF, HALF, STEP), {}
        for h in STEPS:
            u = np.isfinite(C.scan(case, g, t_end=60, h=h)["slip"])
            found[str(h)] = [["脱調" if u[j + 1] else "安定", round(float(g[j + 1]), 8)] for j in np.flatnonzero(u[1:] != u[:-1])]
        rows.append({"id": f"ne39:{bus}:{trip[0]}-{trip[1]}", "from": round(float(g[0]), 8), "to": round(float(g[-1]), 8), "edges": found,
                     "same_for_all_steps": len({json.dumps(v) for v in found.values()}) == 1})
        print(rows[-1]["id"], {k: len(v) for k, v in found.items()}, rows[-1]["same_for_all_steps"], flush=True)
    out = {"about": "0.25 µs 刻みの模擬で見つけた切り替わり(先の判定と、除去時間 s)。鍵は模擬の時間の刻み(秒)。証明ではない。作り方は scripts/micro_bands.py", "rows": rows}
    (ROOT / "registry" / "micro_bands.json").write_text(json.dumps(out, ensure_ascii=False, indent=1) + "\n")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
