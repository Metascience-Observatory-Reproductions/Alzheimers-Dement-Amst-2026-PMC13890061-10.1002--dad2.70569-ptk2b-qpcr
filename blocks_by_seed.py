"""Print the 'Blocks by seed' table of the README from compare.csv (run replay.py first)."""
import csv
from pathlib import Path

rows = list(csv.DictReader(open(Path(__file__).resolve().parent / "compare.csv", encoding="utf-8")))
blocks = {}
for r in rows:
    if r["draw"] == "":
        continue                                   # derived columns are not draws
    seed = "777" if r["file"].endswith("s002.xlsx") else "123"
    name = (f"{r['group']} {r['column']}" if seed == "777" else f"{r['group']} {r['genotype']}")
    b = blocks.setdefault((seed, name), {"cells": [], "draws": []})
    b["cells"].append(r["cell"])
    b["draws"].append(int(r["draw"]))


def merged(ranges):
    out = []
    for lo, hi in sorted(ranges):
        if out and lo <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], hi)
        else:
            out.append([lo, hi])
    return ", ".join(f"{lo}-{hi}" for lo, hi in out)


print("| seed | generator | blocks | cells | draws used (0-based) | where |")
print("|---|---|---|---|---|---|")
tb = tc = 0
for seed, file_ in (("777", "s002.xlsx"), ("123", "s005.xlsx")):
    sel = [(k[1], v) for k, v in blocks.items() if k[0] == seed]
    for _, v in sel:
        assert v["draws"] == list(range(min(v["draws"]), max(v["draws"]) + 1))
    cells = sum(len(v["draws"]) for _, v in sel)
    where = "; ".join(f"{n} {v['cells'][0]}:{v['cells'][-1]} (draws {min(v['draws'])}-{max(v['draws'])})"
                      for n, v in sel)
    print(f"| {seed} | R `rnorm` | {len(sel)} | {cells} | {merged([(min(v['draws']), max(v['draws'])) for _, v in sel])}"
          f" | {file_}: {where} |")
    tb += len(sel)
    tc += cells
print(f"| **total** | | {tb} | {tc} | | |")
