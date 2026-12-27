# ajg-analysis

AJG シリーズの**解析の道具**を作るリポジトリ(公開、MIT)。親の [All-Japan-Grid](https://github.com/lutelute/All-Japan-Grid) の正典(全国の送電網)の上で、過渡安定度、Y法など電中研の道具との連携、災害の検討を進める。

2026-11-07 にオーナーの指示で立ち上げた(「解析用のツールも開発する。例えば Y法など電力中央研究所が提供するものや過渡安定性、などなど。災害検討ツールとか」「それ目指してプロジェクト立ち上げて」)。

| 開きたいもの | 場所 |
|---|---|
| 計画(段 0〜4) | [docs/PLAN.md](docs/PLAN.md) |
| 解析の道具の台帳(シリーズ全体。どこに何があり、どこまで確かめたか) | [registry/tools.toml](registry/tools.toml) |
| 道具を確かめる例題の台帳 | [registry/benchmarks.toml](registry/benchmarks.toml) |
| 電気学会の標準モデルを手元で解く(置き方と前提) | [docs/IEEJ.md](docs/IEEJ.md) |
| 作業の決まり | [CLAUDE.md](CLAUDE.md) |
| 見せるページ(AJG Desk の「デモ」。過渡安定度の動く図・除去時間の窓・道具の台帳) | [docs/demos.json](docs/demos.json)・`docs/demos/*.html`(`python3 scripts/build_demo.py`・`scripts/build_windows.py` で作り直す) |

## 使い方

```bash
python3 -m pip install -e '.[dyn,dev]'   # または python3 -m ajg_analysis ...
ajg-analysis tools        # 解析の道具の台帳と入口の有無(--kind 過渡安定度 など)
ajg-analysis benchmarks   # 例題の台帳
ajg-analysis canon        # 親の正典の版と大きさ(origin/main を読むだけ)
ajg-analysis smoke        # ANDES が手元で動くか(kundur 4 機・ieee14 5 機、合わせて 1 秒ほど)
ajg-analysis check        # 台帳の食い違い
ajg-analysis cct          # 証明済みの、除去時間の安定・脱調の境(WSCC 9 母線・New England 39 母線)
ajg-analysis claims       # 主な数字と、確かめた道
ajg-analysis ieej         # 電気学会の標準モデル: 手元の配布データを読む(定数はこのリポジトリに無い)
```

`--json` を付けると JSON で出す。

試験は `python3 -m pip install -e '.[dyn,dev,cert]'` のあとに `python3 -m pytest -rs`。`python-flint` が無いと、証明の試験 `tests/test_cert.py` (34 件)が丸ごと飛ばされる。全部で 85 件のうち 4 件は、電気学会の配布データが手元にあるときだけ走る(飛ばされたものと理由は `-rs` で出る)。`node`・ANDES・隣の All-Japan-Grid が無いときも、それを使う試験が飛ばされる。

## 除去時間の安定・脱調の証明

古典機の多機の系で、事故の除去時間ごとの安定・脱調を、丸めと打ち切りの誤差まで含めて証明する([docs/CERT.md](docs/CERT.md)、先行研究は [docs/PRIOR_ART.md](docs/PRIOR_ART.md))。

```bash
python3 -m pip install -e '.[cert]'
ajg-analysis cct --prove ne39:22:21-22 --damp 0.1 0.135 0.1411   # 0.135 s は脱調、もっと遅い 0.1411 s は安定(20 秒ほど)
```

- 除去時間を延ばすと「安定 → 脱調 → 安定 → 脱調」と入れ替わる事故がある(New England 39 母線・減衰 D/M = 0.1 /s の線路事故 66 件のうち少なくとも 18 件。入れ替わりは、証明した点だけで数えて 1 件あたり少なくとも 3〜19 回)。安定に戻る帯は、事故ごとにいちばん広いもので幅 0.019〜7.6 ms。11 件はそれでも 1 ms に満たない
- この 18 件で二分探索(幅 1 ms)をすると、模擬の長さが 5 秒なら 12 件、30 秒でも 3 件で、証明した脱調の点より長い CCT が返る(どちらも最大 8.7 ms)。原因は、境が 1 つでないことと、遅れて滑る事故を短い模擬が安定と見なすことの 2 つ(`registry/bisect_bias.json`)
- WSCC 9 母線(D/M = 0.5 /s)の線路事故 12 件は、除去時間 0〜0.6 s を区間で覆い、境のまわりの細い未決の区間を除いて、安定から脱調へ 1 回だけ変わると証明した。公表の CCT 12 件との差は 1.1 ms 以内(12 件ともこちらが長い。表は 1 ms の桁)
- New England 39 母線(D/M = 0.5 /s)の線路事故 66 件も、除去時間 0〜0.5 s を区間で覆った。境のまわりの細い未決の区間を除いて、63 件は安定から脱調へ 1 回だけ変わり、3 件は端まで安定と証明した
- 動く図: [docs/demos/windows.html](docs/demos/windows.html)。前と後: [docs/reports/kaizen-1225/before_after.html](docs/reports/kaizen-1225/before_after.html)

模型は古典機・定インピーダンス負荷だけで、励磁系・調速機・保護リレーは入っていない。

## 公開の範囲

このリポジトリは公開します。研究室の計算機・データ・個人の環境に入るもの(データの台帳 ajg-db、Mac アプリ AJG Desk)は別のリポジトリで、公開しません。台帳の `private = true` の道具は非公開のリポジトリにあり、手元にあるときだけ入口を確かめます。

## シリーズの中の置き所

- **親**: All-Japan-Grid。正典・網づくり・今ある動解析(`src/dynamics`)。ここからは読むだけ。場所は `AJG_ROOT`(旧名の `AGJ_ROOT` も読む)。既定は隣の `All-Japan-Grid`
- **データ**: ajg-db(データの台帳、非公開。ここはデータを持たない)
- **災害の場面**: ajg-hazard(非公開)。被害の場面は hazard が持ち、ここは解く道具を貸す
- **起動停止・逆問題・配電**: ajg-uc・ajg-flow-inverse・ajg-dist・ajg-load(どれも非公開)。台帳に載せるだけ
