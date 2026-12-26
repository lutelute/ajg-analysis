"""ANDES と判定が合わない細い帯を調べる。(1) 短絡のリアクタンスで境がどれだけずれるか(母線 25・線 25-26 の、見つけた中で最初の境。1 か所だけ)
(2) 幅 50 µs 未満の帯の本当の幅(模擬、0.25 µs 刻み)。どちらも証明ではない。

    python scripts/andes_shift.py        # registry/andes_shift.json を書く(10 分ほど、1 プロセス)
"""
import json
from pathlib import Path

import numpy as np

from ajg_analysis import andes_check as A
from ajg_analysis import classical as C

ROOT = Path(__file__).resolve().parents[1]
STEP, HALF = 0.25e-6, 60                                   # 真ん中の点の ±15 µs を見る


def flips(c, grid, t_end):
    return np.isfinite(C.scan(c, grid, t_end=t_end, h=.005)["slip"])


def shift(net) -> dict:
    """0.199272〜0.199305 秒を 1 µs 刻みで解き、安定(.)と脱調(x)の並びを、模擬と ANDES で比べる。境の付近には細い帯があるので、二分探索では測れない。"""
    c = C.make_case(net, 25, (25, 26), .1)
    tc = .199260 + np.arange(12, 46) * 1e-6
    line = lambda u: "".join("x" if v else "." for v in u)                                     # noqa: E731
    return {"id": "ne39:25:25-26", "damp": "0.1", "tc_from": float(tc[0]), "step": 1e-6, "simulated": line(flips(c, tc, 30)),
            "andes": {f"{xf:g}": line([A.run(net, 25, (25, 26), t, .1, t_end=30.0, xf=xf)["slip"] is not None for t in tc]) for xf in (1e-6, 1e-8)}}


def widths(net, table) -> list:
    rows = []
    for r in table["andes"]:
        _, bus, line = r["id"].split(":")
        c = C.make_case(net, int(bus), tuple(map(int, line.split("-"))), float(r["damp"]))
        for p in r["points"]:
            if p["band_ms"] is None or p["band_ms"] >= .05:
                continue
            T = 30.0 if p["proof"] == "安定" else max(30.0, 1.5 * p["proof_t"])
            u = flips(c, p["tc"] + np.arange(-HALF, HALF + 1) * STEP, T)
            i = j = HALF
            while i > 0 and u[i - 1] == u[HALF]:
                i -= 1
            while j < 2 * HALF and u[j + 1] == u[HALF]:
                j += 1
            rows.append({"id": r["id"], "tc": p["tc"], "proof": p["proof"], "simulated": "脱調" if u[HALF] else "安定", "width_us": (j - i + 1) * STEP * 1e6,
                         "at_least": bool(i == 0 or j == 2 * HALF), "andes": p["andes"], "andes_xf8": p.get("andes_xf8")})
    return rows


if __name__ == "__main__":
    net = C.load_net("ne39")
    table = json.loads((ROOT / "registry/cct_certified.json").read_text())
    d = {"about": "scripts/andes_shift.py が書く。細い帯の本当の幅と、ANDES の境のずれ(模擬。証明ではない)", "shift": shift(net), "bands": widths(net, table)}
    (ROOT / "registry/andes_shift.json").write_text(json.dumps(d, ensure_ascii=False, indent=1) + "\n")
    print(json.dumps(d["shift"], ensure_ascii=False), len(d["bands"]))
