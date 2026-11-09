# ajg-analysis

AJG シリーズの**解析の道具**を作るリポジトリ(公開、MIT)。親の [All-Japan-Grid](https://github.com/lutelute/All-Japan-Grid) の正典(全国の送電網)の上で、過渡安定度、Y法など電中研の道具との連携、災害の検討を進める。

2026-11-07 にオーナーの指示で立ち上げた(「解析用のツールも開発する。例えば Y法など電力中央研究所が提供するものや過渡安定性、などなど。災害検討ツールとか」「それ目指してプロジェクト立ち上げて」)。

| 開きたいもの | 場所 |
|---|---|
| 計画(段 0〜4) | [docs/PLAN.md](docs/PLAN.md) |
| 解析の道具の台帳(シリーズ全体。どこに何があり、どこまで確かめたか) | [registry/tools.toml](registry/tools.toml) |
| 道具を確かめる例題の台帳 | [registry/benchmarks.toml](registry/benchmarks.toml) |
| 作業の決まり | [CLAUDE.md](CLAUDE.md) |
| 見せるページ(AJG Desk の「デモ」。過渡安定度の動く図・道具の台帳) | [docs/demos.json](docs/demos.json)・`docs/demos/*.html`(`python3 scripts/build_demo.py` で作り直す) |

## 使い方

```bash
python3 -m pip install -e '.[dyn,dev]'   # または python3 -m ajg_analysis ...
ajg-analysis tools        # 解析の道具の台帳と入口の有無(--kind 過渡安定度 など)
ajg-analysis benchmarks   # 例題の台帳
ajg-analysis canon        # 親の正典の版と大きさ(origin/main を読むだけ)
ajg-analysis smoke        # ANDES が手元で動くか(kundur 4 機・ieee14 5 機、合わせて 1 秒ほど)
ajg-analysis check        # 台帳の食い違い
```

`--json` を付けると JSON で出す。

## 公開の範囲

このリポジトリは公開します。研究室の計算機・データ・個人の環境に入るもの(データの台帳 ajg-db、Mac アプリ AJG Desk)は別のリポジトリで、公開しません。台帳の `private = true` の道具は非公開のリポジトリにあり、手元にあるときだけ入口を確かめます。

## シリーズの中の置き所

- **親**: All-Japan-Grid。正典・網づくり・今ある動解析(`src/dynamics`)。ここからは読むだけ。場所は `AJG_ROOT`(旧名の `AGJ_ROOT` も読む)。既定は隣の `All-Japan-Grid`
- **データ**: ajg-db(データの台帳、非公開。ここはデータを持たない)
- **災害の場面**: agj-hazard(非公開。ajg-hazard に改名する予定)。被害の場面は hazard が持ち、ここは解く道具を貸す
- **起動停止・逆問題・配電**: ajg-uc・ajg-flow-inverse・ajg-dist・ajg-load(どれも非公開)。台帳に載せるだけ
