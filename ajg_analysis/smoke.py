"""道具が手元で動くかの確かめ(答えが正しいかは確かめない。それは段 1 の例題でやる)。"""
from __future__ import annotations

import contextlib
import io
import os
import time

CASES = {
    "kundur": "kundur/kundur_full.xlsx",   # 4 機。同梱の Toggle で線を 1 本切る
    "ieee14": "ieee14/ieee14_fault.xlsx",  # 5 機 14 母線。同梱の Fault で 3 相短絡と除去
}


def andes_tds(case: str = "kundur", tf: float = 5.0) -> dict:
    """ANDES で潮流 → 時間領域の模擬を tf 秒。かかった時間・機の数・回転速度の幅を返す。"""
    try:
        import andes
    except ImportError as e:  # pragma: no cover - 入っていない所
        return {"case": case, "ok": False, "error": f"andes が無い: {e}"}
    andes.config_logger(stream_level=40)
    t0 = time.time()
    with contextlib.redirect_stdout(io.StringIO()):
        ss = andes.run(andes.get_case(CASES[case]), no_output=True, default_config=True)
        ss.TDS.config.tf = tf
        ss.TDS.run()
    out = {"case": case, "solver": f"andes {andes.__version__}", "tf_s": tf,
           "seconds": round(time.time() - t0, 2), "pflow": bool(ss.PFlow.converged)}
    gens = [m for m in ("GENROU", "GENCLS") if getattr(ss, m).n]
    out["machines"] = {m: int(getattr(ss, m).n) for m in gens}
    t = ss.dae.ts.t
    out["t_end"] = round(float(t[-1]), 4) if len(t) else None
    if gens:
        import numpy as np
        om = np.concatenate([ss.dae.ts.x[:, getattr(ss, m).omega.a] for m in gens], axis=1)
        out["omega_min"], out["omega_max"] = round(float(om.min()), 6), round(float(om.max()), 6)
    out["ok"] = (out["pflow"] and bool(gens) and out["t_end"] is not None and abs(out["t_end"] - tf) < 1e-6)
    return out


def run(cases: list[str] | None = None) -> list[dict]:
    os.environ.setdefault("MPLBACKEND", "Agg")
    return [andes_tds(c) for c in (cases or list(CASES))]
