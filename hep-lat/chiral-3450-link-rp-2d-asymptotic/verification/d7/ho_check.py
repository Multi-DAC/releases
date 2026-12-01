"""Reproduce Wren's letter-14 HO table (law G) from the D7 run files.
HO(el) := s(el) - (el/0.08)^2 s(0.08) per sample, with s the SIGNED statistic; report mean|.| scaled."""
import json
import os
import sys

import numpy as np

run = sys.argv[1]


def recs(el):
    rows = [json.loads(x) for x in open(os.path.join(run, f"el{el}-beta.jsonl"), encoding="utf-8")]
    return [r for r in rows if "L" in r]


R = {el: recs(el) for el in ("0.08", "0.3", "1.0")}


def signed(el, L, key):
    rs = sorted([r for r in R[el] if r["L"] == L], key=lambda r: r["i"])
    if key == "D3":
        return np.array([r["mod_rel"] - r["v5"] for r in rs])
    if key == "D4":
        return np.array([r["phi_full"] for r in rs])
    return np.array([r["corr"] for r in rs])


for key, Ls, p in (("D3", (8, 12, 16, 20), 2), ("D4", (8, 10, 12, 14), 2), ("D3b", (8, 12, 16, 20), 1)):
    for L in Ls:
        s08 = signed("0.08", L, key)
        ho = {el: signed(el, L, key) - (float(el) / 0.08) ** 2 * s08 for el in ("0.3", "1.0")}
        one = np.mean(np.abs((1.0 / 0.08) ** 2 * s08)) * L ** p
        full = np.mean(np.abs(signed("1.0", L, key))) * L ** p
        h1 = np.mean(np.abs(ho["1.0"]))
        h3 = np.mean(np.abs(ho["0.3"]))
        print(f"{key:3} L={L:2d}: L^{p}|1-loop(1)|={one:.3f} L^{p}|full(1)|={full:.3f} "
              f"L^{p}|HO(1)|={h1 * L ** p:.3f} L^2|HO(1)|={h1 * L ** 2:.3f} HO(1)/HO(0.3)={h1 / h3:.1f}")
