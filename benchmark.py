"""Run the deterministic reference suite without rendering or network I/O."""

import json
from pathlib import Path
from time import perf_counter

from engine import Session

config = json.loads(Path(__file__).with_name("settings.json").read_text())
o = config["o"]
session = Session()
start = perf_counter()
for i in range(5):
    for method in range(4):
        r = session.handle(
            {"action": "trial", "i": i, "method": method, "o": o, "imports": {}}
        )
        print(i, method, r["iter"], r["trace"][-1], r["errors"][0], round(r["ms"], 2))
print("Elapsed ms", round(1000 * (perf_counter() - start), 2))
