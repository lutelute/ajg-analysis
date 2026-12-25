#!/usr/bin/env python3
"""除去時間の窓のページを書く。docs/demos/windows.html と docs/reports/kaizen-1225/before_after.html。

    python3 scripts/build_windows.py

網・定数は ajg_analysis/data、証明は registry/cct_certified.json、公表の値は registry/cct_published.toml から埋め込む。
動揺はページの JS が classical.scan と同じ RK4 でその場で解く(tests/test_windows_page.py が証明の判定と突き合わせる)。
"""
from __future__ import annotations

import json
import sys
import tomllib
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

from ajg_analysis import classical as C  # noqa: E402

T = ROOT / "scripts" / "templates"
REPORT = ROOT / "docs" / "reports" / "kaizen-1225"
# 39 母線の模式の配置(線の交わりが少なくなるように決めた。実在の地理ではない)
POS = {1: (44, 52), 2: (34, 24), 39: (37, 76), 3: (13, 16), 25: (50, 8), 30: (53, 34), 4: (-9, 28), 18: (11, -4), 5: (-14, 46), 14: (-24, 9),
       6: (-31, 58), 8: (-4, 62), 7: (-20, 72), 11: (-47, 48), 31: (-44, 80), 9: (15, 80), 10: (-55, 34), 13: (-41, 17), 32: (-76, 40), 12: (-68, 22),
       15: (-20, -13), 16: (-10, -29), 17: (9, -21), 19: (-36, -36), 21: (-14, -50), 24: (6, -45), 27: (31, -26), 20: (-48, -52), 33: (-58, -30),
       34: (-66, -66), 22: (-14, -71), 23: (10, -70), 35: (-24, -91), 36: (18, -91), 26: (52, -14), 37: (74, 10), 28: (68, -42), 29: (84, -24), 38: (97, -44)}


def _bus_voltage(net: C.Net, V, E, skip=None, fault=None) -> list:
    """母線の電圧 = U·e^{jδ}。U の行を [re, im, …] で返す(事故の母線は 0)。"""
    ix = {b: i for i, b in enumerate(net.buses)}
    Y = C.ybus(net, skip)
    for b, p, q in net.load:
        i = ix[b]
        Y[i, i] += complex(p, -q) / net.base_mva / abs(V[i]) ** 2
    R = np.zeros((len(ix), len(net.gens)), complex)
    for g, b in enumerate(net.gens):
        y = 1 / (1j * net.xd1[b])
        Y[ix[b], ix[b]] += y
        R[ix[b], g] = y * abs(E[g])
    keep = [i for i, b in enumerate(net.buses) if b != fault]
    U = np.zeros_like(R)
    U[keep] = np.linalg.solve(Y[np.ix_(keep, keep)], R[keep])
    return [None if b == fault else [round(float(x), 5) for z in U[i] for x in (z.real, z.imag)] for i, b in enumerate(net.buses)]


def _sw(s) -> dict:
    K, L = np.array(s.K, float).copy(), np.array(s.L, float).copy()
    np.fill_diagonal(K, 0)
    np.fill_diagonal(L, 0)
    return {"P": np.asarray(s.P0, float).tolist(), "K": K.tolist(), "L": L.tolist()}


def edges(r: dict) -> list[float]:
    """証明した点だけで数えた境。判定の違う隣どうしの点の真ん中(模擬だけが見つけた細い帯は入れない)。"""
    p = sorted((t[s]["tc"], t[s]["verdict"]) for t in r["transitions"] for s in ("before", "after") if t[s]["verdict"] != "未決")
    return [0.5 * (a[0] + b[0]) for a, b in zip(p, p[1:]) if a[1] != b[1]]


def net_data(cert: dict, fault_bus: int = 22, trip=(21, 22), damp: str = "0.1") -> dict:
    net = C.load_net("ne39")
    c = C.make_case(net, fault_bus, trip, float(damp))
    V = C.power_flow(net)
    E, _ = C.internal(net, V)
    r = next(x for x in cert["points"] if x["id"] == c.id and x["damp"] == damp)
    pts = [{"tc": t[s]["tc"], "verdict": t[s]["verdict"]} for t in r["transitions"] for s in ("before", "after")]
    win = [{k: x[k] for k in ("verdict", "from", "to")} for w in cert["windows"] if w["id"] == c.id for x in w["runs"] if x["verdict"] != "未決"]
    pos = {str(b): [round(x * 3.2, 1), round(y * 2.35, 1)] for b, (x, y) in POS.items()}
    xs, ys = [p[0] for p in pos.values()], [p[1] for p in pos.values()]
    return {"buses": list(net.buses), "gens": list(net.gens), "lines": [[b[0], b[1]] for b in net.branch], "pos": pos,
            "view": [min(xs) - 24, min(ys) - 24, max(xs) - min(xs) + 48, max(ys) - min(ys) + 48],
            "fault_bus": fault_bus, "trip": list(trip), "damp": float(damp), "M": c.M.tolist(), "d0": c.d0.tolist(),
            "fault": _sw(c.fault), "post": _sw(c.post), "Uf": _bus_voltage(net, V, E, fault=fault_bus),
            "Up": _bus_voltage(net, V, E, skip=C.branch_index(net, trip)), "V0": np.abs(V).round(5).tolist(),
            "edges": edges(r), "points": pts, "windows": win, "range": [0.125, 0.145], "pick": [0.128, 0.135, 0.1411, 0.144]}


def map_data(cert: dict) -> dict:
    b = json.loads((ROOT / "registry" / "bisect_bias.json").read_text())
    bias, rows, skipped = {r["id"]: r for r in b["rows"]}, [], 0
    for r in cert["points"]:
        if r["net"] != "ne39" or len(edges(r)) < 2:
            continue
        rows.append({"name": f"母線{r['fault_bus']}・線{r['trip'][0]}-{r['trip'][1]}", "edges": edges(r), "bisect": bias[r["id"]]["cct"]["5"],
                     "proven": [[x["from"], x["to"]] for w in cert["windows"] if (w["id"], w["damp"]) == (r["id"], r["damp"]) for x in w["runs"] if x["verdict"] == "脱調"]})
        skipped += len(r["transitions"]) - len(edges(r))
    rows.sort(key=lambda x: x["edges"][0] - x["bisect"])
    assert b["many"] == len(rows), "bisect_bias.json が表と合わない。scripts/bisect_bias.py を走らせ直す"
    over = b["over_many"]
    return {"rows": rows, "title": f"境が 1 つでない {len(rows)} 件の事故のうち {over['5']} 件で、模擬 5 秒の二分探索は、証明した脱調の点より長い CCT を返す(最大 {b['worst_ms']['5']:.1f} ms)",
            "cap": f"New England 39 母線、D/M = 0.1 /s。縦の太い線が、見つけた中で最初の境(両側の点を証明)。薄い色は模擬の判定。境は 10 µs 刻みで探して証明できた分だけで、証明と合わなかった切り替わり {skipped} 個は描いていない。丸が線より右にあれば、その CCT より短い除去時間の中に脱調するものがある。模擬を 30 秒に延ばすと、長い答えは {over['30']} 件に減る"}


def _cover_rows(cert: dict, net: str, pub: dict, end: float) -> list[dict]:
    """0 秒から end 秒まで覆えた事故だけ(途中までしか覆えていない事故は、図にも件数にも入れない)。"""
    rows = []
    for c in cert["covers"]:
        if not c["id"].startswith(net + ":") or c["range"][0] > 0 or c["range"][1] < end - 1e-9:
            continue
        runs = [[{"安定": 1, "脱調": 2}[r["verdict"]], r["from"], r["to"]] for r in c["runs"] if r["verdict"] != "未決"]
        flat = [runs[0][0]] + [y[0] for x, y in zip(runs, runs[1:]) if x[0] != y[0]]              # 判定の入れ替わり
        gap = [r for r in c["runs"] if r["verdict"] == "未決"]
        # 端から続く部分: 最初の未決の手前までと、最後の未決の先から
        rows.append({"name": "母線" + c["id"].split(":", 1)[1].replace(":", "・線"), "runs": runs, "flips": len(flat) - 1, "range": c["range"],
                     "stable": gap[0]["from"] if gap else c["range"][1], "slip": gap[-1]["to"] if gap else c["range"][1],
                     "open_us": 1e6 * sum(r["to"] - r["from"] for r in gap), "pub": pub.get(c["id"]), "cells": sum(r["cells"] for r in c["runs"])})
    return sorted(rows, key=lambda r: (r["stable"], r["name"]))


def cover_data(cert: dict) -> dict:
    pub = tomllib.loads((ROOT / "registry" / "cct_published.toml").read_text())["table"]["wang2018.wscc9"]["rows"]
    rows = _cover_rows(cert, "wscc9", {f"wscc9:{b}:{t[0]}-{t[1]}": v for b, t, v in pub}, 0.6)
    assert all(r["flips"] == 1 for r in rows)
    gap = max(r["slip"] - r["stable"] for r in rows) * 1e3
    return {"rows": rows, "max": 0.6, "title": f"WSCC 9 母線の線路事故 {len(rows)} 件は、除去時間 0〜0.6 秒の中で、安定から脱調へ 1 回だけ変わる(境のまわりの未決の区間は幅 {gap:.2f} ms まで)",
            "cap": "D/M = 0.5 /s。除去時間を細かい区間に分け、区間の中の全部の除去時間について判定を示した。青い線は公表の CCT(arXiv:1811.00592 Table II)で、差は 12 件とも 1.1 ms 以内(どれもこちらが長い)"}


def cover39_data(cert: dict) -> dict | None:
    rows = _cover_rows(cert, "ne39", {}, 0.5)
    if not rows:
        return None
    one, many = [r for r in rows if r["flips"] == 1], [r for r in rows if r["flips"] > 1]
    none = len(rows) - len(one) - len(many)
    assert all(r["runs"][0][0] == 1 for r in rows)                       # 0 秒の除去は安定。脱調だけの行は無い
    gap = max((r["slip"] - r["stable"] for r in one), default=0.0) * 1e3
    t = f"New England 39 母線の線路事故 {len(rows)} 件の除去時間 0〜0.5 秒を覆うと、{len(one)} 件は安定から脱調へ 1 回だけ変わる"
    t += f"、{len(many)} 件は 2 回以上入れ替わる" if many else ""
    t += f"、{none} 件は 0.5 秒まで安定" if none else ""
    return {"rows": rows, "max": 0.5, "thin": True, "title": t, "cap": f"D/M = 0.5 /s、10 機。斜線は脱調。1 回だけ変わる事故の、境のまわりの未決の区間は幅 {gap:.2f} ms まで"}


def _page(name: str, data: dict) -> str:
    h = (T / name).read_text()
    kit = f"<style>{(T / 'kit' / 'kit.css').read_text()}{(T / 'windows.css').read_text()}</style><script>{(T / 'kit' / 'kit.js').read_text()}\n{(T / 'windows.js').read_text()}</script>"
    assert h.count("<!--KIT-->") == 1 and h.count("__DATA__") == 1, name
    js = json.dumps(data, ensure_ascii=False, separators=(",", ":")).replace("</", "<\\/")
    return h.replace("<!--KIT-->", kit).replace("__DATA__", js)


def main() -> int:
    cert = json.loads((ROOT / "registry" / "cct_certified.json").read_text())
    d = {"net": net_data(cert), "map": map_data(cert)}
    (ROOT / "docs" / "demos" / "windows.html").write_text(_page("windows.html", d))
    if (T / "before_after.html").exists():
        d["cover"], d["cover39"] = cover_data(cert), cover39_data(cert)
        d["andes"] = json.loads((T / "andes_waves.json").read_text())
        d["ba"] = json.loads((REPORT / "before_after.json").read_text())
        (REPORT / "before_after.html").write_text(_page("before_after.html", d))
    print("書いた")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
