"""除去時間ごとの「安定」「脱調」の証明(丸めと打ち切りの誤差まで包む計算)。docs/CERT.md に定理と数え方を書く。

numba のコンパイル済みの置き場(cache=True)は、関数が書いてあるファイルの更新しか見ない。dd.py を直しても、それを呼ぶ
cells.py の古いコンパイル結果が使われ続けるので、置き場を、コンパイルする 3 つのファイルの中身の指紋で分ける(numba の版の違いは numba が見る)。
"""
from __future__ import annotations

import hashlib
import importlib
import os
from pathlib import Path

import numba

HERE = Path(__file__).resolve().parent


def code_hash(*names: str) -> str:
    """証明のコードの指紋(ソースだけ。計算機や numba の版では変わらない)。names を省くと、証明に関わる全部のファイル。"""
    h = hashlib.sha256()
    for n in names or ("__init__", "dd", "kernel", "cells", "enclose", "roa", "prove", "../classical"):
        h.update((HERE / f"{n}.py").read_bytes())
    return h.hexdigest()[:16]


def _cache_dir() -> str:
    name = "nb-" + code_hash("dd", "kernel", "cells")
    for d in (HERE / "__pycache__" / name, Path.home() / ".cache" / "ajg-analysis" / name):
        try:
            d.mkdir(parents=True, exist_ok=True)
            if os.access(d, os.W_OK):
                return str(d)
        except OSError:
            pass
    return ""


_keep = numba.config.CACHE_DIR
if not _keep:
    numba.config.CACHE_DIR = _cache_dir()
try:
    for _m in ("dd", "kernel", "cells"):          # 置き場は関数を定義したときに決まるので、ここで読み込む
        importlib.import_module(f"{__name__}.{_m}")
finally:
    numba.config.CACHE_DIR = _keep
