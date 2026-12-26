#!/usr/bin/env python3
"""一覧の札に使う絵(hero.png、1200x675)の元のページを書く。撮るのはブラウザ。

    python3 scripts/hero.py 出力.html    # ?tc=0.135&t=4.15 を付けて開き、1200x675 で撮る
"""
import re
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
h = (ROOT / "docs" / "demos" / "windows.html").read_text()
h = h.replace("SW.windowsMap('#map',D.map);", "").replace('<figure class="w-in" id="map"></figure>', "")
h = re.sub(r'<p class="w-in" style=.*?</p>', "", h)
css = (".w-top{padding:16px 24px 6px!important}.w-top h1{font-size:31px!important}.w-top p{font-size:15px!important;max-width:none!important}"
       "main{padding:4px 24px 0!important}.sw{padding:12px 22px 10px!important}.sw-net svg{max-height:290px!important}.sw{zoom:.955}.sw-bar,.sw-time{display:none!important}"
       ".sw-band{margin-top:10px}.w-in{max-width:none!important}")
Path(sys.argv[1]).write_text(h.replace("</style></head>", css + "</style></head>").replace("つまみで除去時間を変えられる。", ""))
