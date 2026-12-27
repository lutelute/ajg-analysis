"""電気学会の標準モデル(技術報告 第754号「電力系統の標準モデル」)を、手元に置いた配布データから読む。

定数はこのリポジトリに入れない。ここにあるのは、読み込みの道具・作り物の例・集計だけ。置き方と前提は docs/IEEJ.md。

    read(paths)     Y 法のカードのファイル → Deck(書いてある値のまま)
    to_net(deck)    Deck → classical.Net(古典機。並列の回線は 1 本ずつに分ける)
    summary(net)    線路事故の CCT の分布(0.1 秒の区切りごとの件数だけ)
    sample()        作り物の 3 機の例。write_cards で同じ形のファイルになる

欄の位置と意味の出典: 754 号の付録 2「Y 法入力データフォーマット」と、配布データの見出し行。
"""
from __future__ import annotations

import os
import re
import subprocess
import tomllib
from dataclasses import dataclass
from pathlib import Path

from .registry import ROOT

# 欄の位置(0 から数える。終わりは含まない)。ここに無い桁は空白のはずで、字があれば止める
COLS = {
    "head": {"base": (10, 20), "freq": (20, 30)},
    "T": {"no": (3, 10), "nf": (13, 20), "nt": (23, 30), "n": (30, 35), "r": (35, 45), "x": (45, 55), "yc": (55, 65)},
    "X": {"no": (3, 10), "nf": (13, 20), "nt": (23, 30), "n": (30, 35), "x": (35, 45), "tapr": (45, 55), "tapi": (55, 65)},
    "N": {"no": (3, 10), "v": (10, 20), "pg": (20, 30), "qg": (30, 40), "pl": (40, 50), "ql": (50, 60), "yc": (60, 68)},
    "G1": {"no": (3, 10), "lgt": (12, 15), "ngt": (17, 20), "mva": (20, 30), "mw": (30, 40), "m": (40, 45)},
    "G3": {"xd": (10, 20), "xd1": (20, 30)},
}
NAME_AT = {"T": 68, "X": 68, "N": 68, "G1": 60}           # ここから先は名称
UNREAD = {"X": (10, 13), "G1": (45, 55)}                  # 使わない欄(X の F、G1 のガバナ運転余裕と DG)
INTS = {"no", "nf", "nt", "n", "lgt", "ngt"}
ENDS = {"T": "TEND", "X": "XEND", "N": "NEND"}
NET_CARDS = {"DEND", "GCON", "GSAT"}                      # 網の部の終わりまでに出てよい、中身の無いカード

# 配布データの中の置き場(2000-09-21 改訂の ModelData で確かめたもの)。ほかの系は settings の [files] で足す
CASES = {"west10p": ["west10p/s"], "west10n": ["west10n/s"], "east10p": ["east10p/s", "east10p/d"], "1m": ["1m/s14"]}
SETTINGS = "settings.toml"

TC_MAX, TC_STEP, BIN = 0.6, 0.01, 0.1                     # 除去時間の範囲と刻み、公開する区切り(秒)
MIN_FAULTS = 10                                           # これより少ない件数では分布を出さない(1 件ずつの値に近くなる)


class DeckError(ValueError):
    """読めない・意味を決められないカード。行の番号と欄だけを書き、値は書かない。"""


@dataclass(frozen=True)
class Deck:
    """カードに書いてある値のまま(pu は系統の基準容量、機械の x'd と M は自己容量の基準)。"""
    name: str
    base_mva: float
    freq_hz: float
    lines: tuple      # (from, to, 回線数, r, x, yc)。yc は片側の分(Y/2)
    trafos: tuple     # (from, to, バンク数, x, tapr)。from 側 1 : tapr
    nodes: tuple      # (番号, 電圧の指定(無ければ None), pg, qg, pl, ql, yc)
    gens: tuple       # (ノード, LGT, NGT, MVA, MW, M = 2H, x'd(G3 カードの値。無ければ None))
    notes: tuple = ()


def _field(line: str, card: str, key: str, at: str):
    a, b = COLS[card][key]
    s = line[a:b].strip()
    if not s:
        return None
    if key in INTS:
        if not re.fullmatch(r"-?\d+", s):
            raise DeckError(f"{at}: {card} カードの {key} の欄({a + 1}〜{b} 桁)が整数でない")
        return int(s)
    if not re.fullmatch(r"[-+]?(\d+\.\d*|\.\d+|0+)", s):
        raise DeckError(f"{at}: {card} カードの {key} の欄({a + 1}〜{b} 桁)が小数点つきの数でない"
                        "(小数点を省いた書き方は、もとのプログラムでの桁の決まりを確かめていないので読まない)")
    return float(s)


def _card(line: str, card: str, at: str) -> dict:
    used = set(range(len(card)))
    for a, b in [*COLS[card].values(), *([UNREAD[card]] if card in UNREAD else [])]:
        used |= set(range(a, b))
    stray = [i + 1 for i, c in enumerate(line[:NAME_AT.get(card, 0)]) if c != " " and i not in used]
    if stray:
        raise DeckError(f"{at}: {card} カードの {stray[0]} 桁めに、欄の外の字がある(桁がずれている)")
    return {k: _field(line, card, k, at) for k in COLS[card]}


def _need(v: dict, keys: str, card: str, at: str) -> list:
    if miss := [k for k in keys.split() if v[k] is None]:
        raise DeckError(f"{at}: {card} カードの {'・'.join(miss)} が空")
    return [v[k] for k in keys.split()]


def parse(texts: list[bytes], name: str = "", labels: list[str] | None = None) -> Deck:
    """カードの中身(1 つ以上のファイル。網と発電機が別のファイルでもよい)→ Deck。

    1 バイトを 1 桁として読む(名称の漢字は使わないので、文字コードは問わない)。網の部に知らないカードがあれば止める。
    """
    head, rows, gens, notes = None, {"T": [], "X": [], "N": []}, [], []
    for f, raw in enumerate(texts):
        label = labels[f] if labels else f"{f + 1} 番めのファイル"
        want_head, section, left = False, False, set()
        for ln, line in enumerate(raw.decode("latin-1").splitlines(), 1):
            at = f"{label} の {ln} 行め"
            line = line.rstrip()
            if not line or line[0] in "&@":
                continue
            if "\t" in line:
                raise DeckError(f"{at}: タブがある(桁の位置で読むので、空白に直す)")
            word = line.split()[0]
            if want_head:
                if head:
                    raise DeckError(f"{at}: 系統の見出しが 2 つある(同じ系のファイルだけを渡す)")
                h = {k: _field(line, "head", k, at) for k in COLS["head"]}
                head = _need(h, "base freq", "見出し", at)
                want_head, section, left = False, True, set(rows)
                continue
            if word == "STOP":
                break
            if word == "DATA":
                want_head = True
            elif line[:2] in ("T ", "X ", "N ") and line[0] in left:
                rows[line[0]].append((at, _card(line, line[0], at)))
                if line[0] == "X" and line[10:13].strip():
                    notes.append(f"{at}: X カードの F の欄に字がある。付録 2 に説明が無いので使っていない")
            elif section and word in ENDS.values():
                left -= {k for k, e in ENDS.items() if e == word}
            elif line[:3] == "G1 ":
                section = False
                gens.append([at, _card(line, "G1", at), None])
                if (s := line[50:55].strip()) and s.strip("0.+-"):
                    notes.append(f"{at}: G1 カードの DG の欄に値がある。古典機の減衰は別に与えるので使っていない")
            elif line[:3] == "G3 ":
                if not gens:
                    raise DeckError(f"{at}: G1 カードより前に G3 カードがある")
                gens[-1][2] = _need(_card(line, "G3", at), "xd1", "G3", at)[0]
            elif word == "GEND":
                section = False
            elif section and word not in NET_CARDS:
                raise DeckError(f"{at}: 網の部に知らないカードがある(読み飛ばすと別の系になるので止める)")
    if head is None:
        raise DeckError("DATA カードと系統の見出しが無い(網のファイルを渡していない)")
    base, freq = head
    if base <= 0 or freq <= 0:
        raise DeckError("系統の見出しの基準容量か周波数が 0 以下")

    lines, trafos, nodes, machines, z = [], [], [], [], lambda v: v or 0.0
    for at, v in rows["T"]:
        nf, nt, x = _need(v, "nf nt x", "T", at)
        lines.append((nf, nt, v["n"] or 1, z(v["r"]), x, z(v["yc"])))
    for at, v in rows["X"]:
        nf, nt, x, tapr = _need(v, "nf nt x tapr", "X", at)
        if z(v["tapi"]) != 0:
            raise DeckError(f"{at}: 位相をずらす変圧器(TAPI が 0 でない)は扱っていない")
        if tapr <= 0:
            raise DeckError(f"{at}: X カードのタップ比が 0 以下")
        trafos.append((nf, nt, v["n"] or 1, x, tapr))
    for at, v in rows["N"]:
        no, = _need(v, "no", "N", at)
        nodes.append((no, v["v"] or None, *(z(v[k]) for k in ("pg", "qg", "pl", "ql", "yc"))))     # 指定が 0.0 なら、無記入と同じ
    for at, v, xd1 in gens:
        no, lgt, ngt, mva, m = _need(v, "no lgt ngt mva m", "G1", at)
        if mva <= 0 or m <= 0:
            raise DeckError(f"{at}: G1 カードの定格容量か慣性定数が 0 以下")
        if ngt < 0 and xd1 is None:
            raise DeckError(f"{at}: NGT が負なのに G3 カードが無い")
        machines.append((no, lgt, ngt, mva, z(v["mw"]), m, xd1 if ngt < 0 else None))

    known = [n[0] for n in nodes]
    for what, ids in (("ノード", known), ("発電機", [g[0] for g in machines])):
        if len(set(ids)) != len(ids):
            raise DeckError(f"同じ番号の{what}が 2 つある(peak と night など、別の断面のファイルを混ぜていないか)")
    ends = {b for r in (*lines, *trafos) for b in r[:2]} | {g[0] for g in machines}
    if ends != set(known):
        raise DeckError(f"枝・発電機のノードと N カードのノードが合わない({len(ends ^ set(known))} 個)")
    if any(r[2] < 1 or r[0] == r[1] for r in (*lines, *trafos)):
        raise DeckError("回線数が 1 より小さい枝か、両端が同じ枝がある")
    return Deck(name, base, freq, tuple(lines), tuple(trafos), tuple(nodes), tuple(machines), tuple(notes))


def read(paths: list[Path], name: str = "") -> Deck:
    return parse([Path(p).read_bytes() for p in paths], name, [Path(p).name for p in paths])


def to_net(deck: Deck, ngt_xd1: dict | None = None, node_xd1: dict | None = None, slack: int | None = None):
    """Deck → (classical.Net, 確かめの値)。

    ngt_xd1   NGT(発電機定数タイプ)ごとの x'd(自己容量の基準)。NGT が正の機械は、カードに x'd が無い
    node_xd1  ノードの番号ごとの x'd(あればこちらを使う)
    slack     潮流の基準のノード(省くと、定格容量が最大の機械)

    電圧の指定があるのに機械が無いノードと、調相設備は、潮流を解いてから同じ電圧での定アドミタンスに直す
    (古典機の計算では負荷も事故の前の電圧での定アドミタンスなので、近似は増えない)。
    """
    import numpy as np

    from . import classical as C

    base, ngt_xd1, node_xd1 = deck.base_mva, ngt_xd1 or {}, node_xd1 or {}
    mach = {g[0]: g for g in deck.gens}
    if not mach:
        raise DeckError("発電機のカード(G1)が無い(発電機が別のファイルなら、一緒に渡す)")
    x = {}
    for no, _, ngt, mva, _, _, xd1 in deck.gens:
        v = node_xd1.get(no, xd1 if ngt < 0 else ngt_xd1.get(ngt))
        if v is None:
            raise DeckError(f"NGT = {ngt} の x'd が無い({SETTINGS} の [xd1] に書く。docs/IEEJ.md)")
        x[no] = v * base / mva
    slack = slack if slack is not None else max(deck.gens, key=lambda g: g[3])[0]
    node = {n[0]: n[1:] for n in deck.nodes}
    pv = {n for n, v in node.items() if v[0]}
    if slack not in mach or slack not in pv:
        raise DeckError(f"潮流の基準のノード {slack} に、機械か電圧の指定が無い")
    if bad := [n for n, v in node.items() if n not in mach and v[1]]:
        raise DeckError(f"発電の出力があるのに発電機のカードが無いノードが {len(bad)} 個ある")

    # 線は 1 回線ずつに分ける(1 回線だけを開くため)。変圧器は開かないので、並列のまま 1 つにまとめる
    branch = [(f, t, r, xl, 2 * yc, 0.0) for f, t, n, r, xl, yc in deck.lines for _ in range(n)]
    branch += [(f, t, 0.0, xt / n, 0.0, 1 / tap) for f, t, n, xt, tap in deck.trafos]      # Net の変圧比は from 側、カードは to 側
    mk = lambda load, gen: C.Net(deck.name, base, deck.freq_hz, slack, tuple(load), tuple(gen), tuple(branch))  # noqa: E731
    order = sorted(node)
    vm = np.array([node[n][0] or 1.0 for n in order])
    for _ in range(100):
        load = [(n, base * (v[3] - (0.0 if n in pv else v[1])), base * (v[4] - (0.0 if n in pv else v[2]) - v[5] * vm[i] ** 2))
                for i, (n, v) in enumerate((n, node[n]) for n in order)]
        net = mk(load, [(n, base * node[n][1], node[n][0]) for n in order if n in pv])
        V = C.power_flow(net)
        step, vm = np.abs(np.abs(V) - vm).max(), np.abs(V)
        if step < 1e-13:
            break
    else:
        raise RuntimeError(f"{deck.name}: 調相設備を入れた潮流が収束しない")
    S = V * (C.ybus(net) @ V).conj()                      # 母線から網へ出る電力(pu)
    load, gen, gap_q = [], [], 0.0
    for i, n in enumerate(order):
        v, pg, qg, pl, ql, yc = node[n]
        q = ql - yc * vm[i] ** 2
        if n in mach:
            load.append((n, base * pl, base * q))
            gen.append((n, base * (S[i].real + pl), float(vm[i])))
            if n in pv and qg:
                gap_q = max(gap_q, abs(S[i].imag + q - qg))
        else:
            load.append((n, -base * S[i].real, -base * S[i].imag))
    out = C.Net(deck.name, base, deck.freq_hz, slack, tuple(load), tuple(gen), tuple(branch),
                H={n: g[5] / 2 * g[3] / base for n, g in mach.items()}, xd1=x, source="手元の配布データ(公開しない)")
    s = order.index(slack)
    return out, {"slack": slack, "gap_p": float(abs(S[s].real + node[slack][3] - node[slack][1])), "gap_q": float(gap_q),
                 "vmin": float(vm.min()), "vmax": float(vm.max())}


def faults(net) -> list[tuple[int, int]]:
    """(事故の母線, 開く枝の番号)の全部の組。並列の回線は 1 本を代表にし、開くと島が分かれる線は除く。変圧器は入れない。"""
    out, seen = [], set()
    for k, e in enumerate(net.branch):
        key = (frozenset(e[:2]), e[2:])
        if e[5] or key in seen:
            continue
        seen.add(key)
        reach, todo = {e[0]}, [e[0]]
        while todo:
            b = todo.pop()
            new = {o for m, q in enumerate(net.branch) if m != k and b in q[:2] for o in q[:2]} - reach
            reach |= new
            todo += new
        if e[1] in reach:
            out += [(e[0], k), (e[1], k)]
    return out


def make_case(net, bus: int, k: int, damp: float):
    """枝の番号で開く線を決める(classical.make_case は、並列の回線があると 1 本に決められない)。"""
    import math

    import numpy as np

    from . import classical as C
    V = C.power_flow(net)
    E, Pm = C.internal(net, V)
    M = np.array([2 * net.H[b] for b in net.gens]) / (2 * math.pi * net.freq_hz)
    return C.Case(net=net.name, fault_bus=bus, trip=net.branch[k][:2], M=M, D=damp * M, d0=np.angle(E), gens=tuple(net.gens),
                  fault=C._swing(C._reduced(net, V, E, fault=bus), E, Pm), post=C._swing(C._reduced(net, V, E, skip=k), E, Pm))


def sweep(net, damp: float = 0.5, t_end: float = 10.0) -> list[dict]:
    """線路事故ごとに、最初に脱調する除去時間(刻み TC_STEP)。1 件ずつの値なので、手元だけで使う。"""
    import numpy as np

    from . import classical as C
    tcs = np.arange(1, round(TC_MAX / TC_STEP) + 1) * TC_STEP
    out = []
    for bus, k in faults(net):
        slip = np.isfinite(C.scan(make_case(net, bus, k, damp), tcs, t_end=t_end, h=0.01)["slip"])
        hit = np.flatnonzero(slip)
        out.append({"bus": bus, "line": list(net.branch[k][:2]), "first_unstable": round(float(tcs[hit[0]]), 6) if len(hit) else None,
                    "returns": bool(len(hit) and not slip[hit[0]:].all())})
    return out


def summary(net, damp: float = 0.5, rows: list[dict] | None = None) -> dict:
    """公開してよい集計。機の数・事故の数と、最初に脱調する除去時間の 0.1 秒ごとの件数だけ。

    事故ごとの値・最小・最大・平均・電圧・潮流は入れない。件数が MIN_FAULTS より少なければ分布も出さない。
    """
    rows = sweep(net, damp) if rows is None else rows
    out = {"case": net.name, "machines": len(net.gens), "faults": len(rows), "damp": damp}
    if len(rows) < MIN_FAULTS:
        return {**out, "note": f"事故が {MIN_FAULTS} 件より少ないので、分布は出さない(1 件ずつの値に近くなる)"}
    n = round(TC_MAX / BIN)
    hist = [0] * (n + 1)
    for r in rows:
        t = r["first_unstable"]
        hist[n if t is None else min(n - 1, round(t / TC_STEP - 1) // round(BIN / TC_STEP))] += 1
    label = [f"{k * BIN:.1f} 秒より長く {(k + 1) * BIN:.1f} 秒まで" for k in range(n)] + [f"{TC_MAX} 秒でも安定"]
    return {**out, "first_unstable": dict(zip(label, hist)), "returns": sum(r["returns"] for r in rows)}


# ---- 手元の置き場
def data_dir() -> Path:
    """配布データの置き場。AJG_IEEJ_DIR(旧名 AGJ_IEEJ_DIR)、無ければ local/ieej(.gitignore に入っている)。"""
    d = os.environ.get("AJG_IEEJ_DIR") or os.environ.get("AGJ_IEEJ_DIR")
    return Path(d).expanduser() if d else ROOT / "local" / "ieej"


def settings(root: Path | None = None) -> dict:
    f = (root or data_dir()) / SETTINGS
    return tomllib.loads(f.read_text(encoding="utf-8")) if f.exists() else {}


def case_files(name: str, root: Path | None = None) -> list[Path]:
    root = root or data_dir()
    files = {**CASES, **settings(root).get("files", {})}
    if name not in files:
        raise DeckError(f"系 {name} を知らない(知っているのは {', '.join(files)}。足すなら {SETTINGS} の [files])")
    return [root / f for f in files[name]]


def exposed(path: Path) -> bool:
    """そのファイルが git の作業の木の中にあり、しかも無視の対象でない(= うっかり公開されうる)か。"""
    r = subprocess.run(["git", "-C", str(path.parent), "check-ignore", "-q", path.name], capture_output=True)
    return r.returncode == 1


def missing(name: str, root: Path | None = None) -> str | None:
    """動かすのに足りないもの(無ければ None)。試験を飛ばす理由にも使う。"""
    root = root or data_dir()
    lost = [f for f in case_files(name, root) if not f.exists()]
    if lost:
        return f"電気学会の配布データが手元に無い({' と '.join(str(f.relative_to(root)) for f in lost)}。置き方は docs/IEEJ.md)"
    if risky := [f for f in case_files(name, root) if exposed(f)]:
        return f"{risky[0].relative_to(root)} が git の無視の対象になっていない(公開されうるので読まない)"
    s = settings(root)
    have = {int(k) for k in s.get("xd1", {})}
    node = {int(k) for k in s.get("node_xd1", {}).get(name, {})}
    need = sorted({g[2] for g in read(case_files(name, root), name).gens if g[2] > 0 and g[0] not in node} - have)
    return f"NGT = {'・'.join(map(str, need))} の x'd が無い({SETTINGS} の [xd1]。docs/IEEJ.md)" if need else None


def load(name: str, root: Path | None = None):
    """置き場の系を読む → (classical.Net, 確かめの値)。"""
    root = root or data_dir()
    if why := missing(name, root):
        raise DeckError(why)
    s = settings(root)
    ints = lambda d: {int(k): float(v) for k, v in d.items()}  # noqa: E731
    return to_net(read(case_files(name, root), name), ints(s.get("xd1", {})), ints(s.get("node_xd1", {}).get(name, {})),
                  s.get("slack", {}).get(name))


# ---- 作り物の例
def _num(v: float, width: int) -> str:
    for p in range(width - 2, 0, -1):
        s = f"{v:.{p}f}"
        if len(s) <= width - (width > 5):                 # 広い欄は、左を 1 桁あけて隣とつながらないようにする
            return s.rjust(width)
    raise ValueError(f"{width} 桁に入らない")


def write_cards(deck: Deck) -> str:
    """Deck を同じ形のカードに書く(作り物の例と、試験のため)。"""
    def card(kind: str, name: str = "", **v) -> str:
        s = [" "] * 80
        s[:len(kind)] = kind if kind != "head" else "    "
        for k, x in v.items():
            if x is not None:
                a, b = COLS[kind][k]
                s[a:b] = str(x).rjust(b - a) if k in INTS else _num(x, b - a)
        return ("".join(s)[:NAME_AT.get(kind, 40)] + name).rstrip()

    out = ["DATA", card("head", deck.name, base=deck.base_mva, freq=deck.freq_hz)]
    out += [card("T", no=i + 1, nf=f, nt=t, n=n, r=r, x=x, yc=y) for i, (f, t, n, r, x, y) in enumerate(deck.lines)] + ["TEND"]
    out += [card("X", no=i + 1, nf=f, nt=t, n=n, x=x, tapr=a, tapi=0.0) for i, (f, t, n, x, a) in enumerate(deck.trafos)] + ["XEND"]
    out += [card("N", no=no, v=v, pg=pg, qg=qg, pl=pl, ql=ql, yc=yc) for no, v, pg, qg, pl, ql, yc in deck.nodes]
    out += ["NEND", "DEND", "GCON", "GSAT"]
    for no, lgt, ngt, mva, mw, m, xd1 in deck.gens:
        out.append(card("G1", f"G{no}", no=no, lgt=lgt, ngt=ngt, mva=mva, mw=mw, m=m))
        if ngt < 0:
            out.append(card("G3", xd=5 * xd1, xd1=xd1))
    return "\n".join([*out, "GEND", "STOP", ""])


SAMPLE_XD1 = {2: 0.3, 6: 0.4}


def sample() -> Deck:
    """作り物の 3 機の系。数はここで決めたもので、電気学会の定数とも実際の系統とも関係が無い。

    読み方の分かれ目を 1 つずつ入れてある: 2 回線の線、並列の変圧器、1 でないタップ比、調相設備、
    電圧の指定だけあって機械の無いノード、NGT が負(x'd をカードに書く)の機械。
    """
    ln = [(11, 12, 2, 0.01, 0.2, 0.05), (12, 13, 2, 0.01, 0.3, 0.05), (13, 14, 1, 0.01, 0.2, 0.05), (14, 11, 1, 0.02, 0.4, 0.1),
          (12, 14, 1, 0.01, 0.3, 0.05)]
    tr = [(1, 11, 2, 0.1, 1.05), (2, 12, 1, 0.05, 1.0), (3, 13, 1, 0.1, 0.98)]
    nd = [(1, 1.0, 1.8, 0.0, 0.0, 0.0, 0.0), (2, 1.02, 2.0, 0.0, 0.0, 0.0, 0.0), (3, 1.0, 1.4, 0.0, 0.1, 0.0, 0.0),
          (11, None, 0.0, 0.0, 0.5, 0.2, 0.0), (12, None, 0.0, 0.0, 1.5, 0.3, 0.2), (13, None, 0.0, 0.0, 0.5, 0.2, 0.0),
          (14, 1.0, 0.0, 0.0, 2.6, 0.4, 0.0)]
    gs = [(1, 4, 2, 2000.0, 1800.0, 5.5, None), (2, 4, 6, 3000.0, 2700.0, 8.5, None), (3, 4, -8, 1500.0, 1300.0, 6.5, 0.25)]
    return Deck("SAMPLE (FICTITIOUS)", 1000.0, 50.0, tuple(ln), tuple(tr), tuple(nd), tuple(gs))


def write_sample(root: Path) -> list[Path]:
    """作り物の例を、本物と同じ置き方で書き出す。すでにあるファイルは上書きしない。"""
    text = {"sample/s": write_cards(sample()),
            SETTINGS: "# 作り物の例の設定。数は電気学会の定数ではない\n\n[files]\nsample = [\"sample/s\"]\n\n"
                      "# NGT(発電機定数タイプ)ごとの x'd(自己容量の基準)\n[xd1]\n" + "".join(f"{k} = {v}\n" for k, v in SAMPLE_XD1.items())}
    if old := [n for n in text if (root / n).exists()]:
        raise FileExistsError(f"{old[0]} がもうある(上書きしない)")
    for n, s in text.items():
        (root / n).parent.mkdir(parents=True, exist_ok=True)
        (root / n).write_text(s, encoding="utf-8")
    return [root / n for n in text]
