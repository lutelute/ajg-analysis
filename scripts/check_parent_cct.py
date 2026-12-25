#!/usr/bin/env python3
"""親(All-Japan-Grid)の過渡安定度の道具を、等面積法で答えの出る 1 機無限大母線に当てて確かめる。親のコードは読むだけ。

    AJG_ROOT=親の作業ツリー python3 scripts/check_parent_cct.py

系は Kundur 例 13.1 の定数で、線を外さずに除去する(親の道具は線の開放を持たない)。古典機は、同期・過渡のリアクタンスを
等しく置いて 4 次の機械の中で作る。相差角を測る相手として、基準の母線に慣性のごく大きい機械を 1 台置く。
"""
from __future__ import annotations

import cmath
import json
import math
import os
import sys

import numpy as np
import scipy.sparse as sp

ROOT = os.environ.get("AJG_ROOT") or os.environ.get("AGJ_ROOT")
if not ROOT:
    sys.exit("AJG_ROOT に All-Japan-Grid の作業ツリーを入れてください")
sys.path.insert(0, ROOT)
from src.dynamics.analysis.transient import FaultScenario, TransientAnalysis  # noqa: E402
from src.dynamics.models.sync_generator import GeneratorParams, SyncGenerator  # noqa: E402
from src.dynamics.simulation.dae_solver import SolverConfig  # noqa: E402
from src.dynamics.simulation.dae_system import DAESystem, SystemData  # noqa: E402
from src.dynamics.simulation.initializer import initialize_generators  # noqa: E402

W, H, XD, XT, X1, X2, EB, P, Q = 2 * math.pi * 60, 3.5, 0.3, 0.15, 0.5, 0.93, 0.90081, 0.9, 0.436
VT = cmath.rect(1, math.radians(28.34))
I = (complex(P, Q) / VT).conjugate()
V0 = np.array([EB, VT - 1j * XT * I, VT])      # 0 = 無限大母線、1 = 変圧器の高圧側(事故)、2 = 発電機の端子


def equal_area() -> float:
    E = VT + 1j * XD * I
    d0, pmax = cmath.phase(E), abs(E) * EB / (XD + XT + 1 / (1 / X1 + 1 / X2))
    du = math.pi - math.asin(P / pmax)
    dc = math.acos((P * (du - d0) + pmax * math.cos(du)) / pmax)
    return math.sqrt(4 * H * (dc - d0) / (W * P))


def fresh() -> tuple[TransientAnalysis, np.ndarray]:
    Y = np.zeros((3, 3), complex)
    for a, b, x in ((2, 1, XT), (1, 0, X1), (1, 0, X2)):
        y = 1 / (1j * x)
        Y[a, a] += y
        Y[b, b] += y
        Y[a, b] -= y
        Y[b, a] -= y
    gens = [SyncGenerator(GeneratorParams(H=h, D=0, Ra=0, Xd=XD, Xq=XD, Xd_p=XD, Xq_p=XD, Td0_p=1e6, Tq0_p=1e6, S_rated_mva=100, bus_id=b, name=n, omega_s=W))
            for h, b, n in ((H, 2, "G"), (1e6, 0, "INF"))]
    ini = initialize_generators(gens, [2, 0], V0, np.array([100 * P, 0.0]), np.array([100 * Q, 0.0]))
    s = DAESystem(SystemData(generators=gens, gen_bus_idx=[2, 0], Y_bus=sp.csr_matrix(Y), nb=3, ng=2, slack_bus=0, V0_slack=complex(EB), Efd=ini["Efd0"], Pm=ini["Pm0"]))
    return TransientAnalysis(s, SolverConfig(dt=0.005, t_end=5.0)), ini["x0"]


def run(length: float, ta=None) -> bool:
    new, x0 = fresh()
    return bool((ta or new).run_scenario(x0, V0, FaultScenario("x", 1, 0.1, 0.1 + length, 5.0)).is_stable)


def main() -> None:
    cct = equal_area()
    out = {"equal_area_cct": cct}
    ta, x0 = fresh()
    v = ta.find_cct(x0, V0, fault_bus=1)
    out["find_cct_default"] = None if math.isnan(v) else v
    ta, x0 = fresh()
    out["find_cct_dt_0.101"] = ta.find_cct(x0, V0, fault_bus=1, dt=0.101)
    out["run_scenario_fresh"] = {"cct-1ms": run(cct - 1e-3), "cct+1ms": run(cct + 1e-3)}
    ta, _ = fresh()
    a = run(0.05, ta)
    run(-0.09, ta)                              # 事故より前の時刻に除去 = 除去されないまま終わる
    out["same_system_0.05s"] = {"before": a, "after_uncleared_run": run(0.05, ta)}
    print(json.dumps(out, ensure_ascii=False, indent=1))


if __name__ == "__main__":
    main()
