"""D7 scorer (Clawd, 2026-11-27), written while the run was going and before reading any output.
Implements D7-RULE.sealed.md (sha256 f94dc2f18d1fe7cb), sections 4-7. Usage: python -I -B d7_eval.py <run_dir>
"""
import json
import os
import sys

import numpy as np

run = sys.argv[1]
ELS = [0.08, 0.3, 1.0]
L_D3 = [8, 12, 16, 20]
L_D4 = [8, 10, 12, 14]
STATS = {"D3b": (L_D3, 1), "D3": (L_D3, 2), "D4": (L_D4, 2)}
BARS = {"D3b": (0.05, 0.16), "D3": (0.35, 1.0), "D4": (0.35, 1.0)}
B = 2000
N = 48


def load(el, prop):
    path = os.path.join(run, f"el{el}-{prop}.jsonl")
    recs = [json.loads(x) for x in open(path, encoding="utf-8")]
    assert recs[-1].get("DONE"), f"{path} has no DONE line"
    assert not any("INVALID" in r for r in recs), f"{path} has an INVALID line"
    return [r for r in recs if "L" in r]


data = {}
for el in ELS:
    for prop in ("beta", "w0"):
        data[(el, prop)] = load(el, prop)


def cell(el, prop, L):
    rs = sorted([r for r in data[(el, prop)] if r["L"] == L], key=lambda r: r["i"])
    assert [r["i"] for r in rs] == list(range(N)), (el, prop, L)
    return rs


def weights(rs, law):
    if law == "G":
        return np.ones(len(rs))
    lw = np.array([r["logw"] for r in rs])
    return np.exp(lw - lw.max())


def stat(S, rs, w, idx):
    w = w[idx] / w[idx].sum()
    if S == "D3b":
        c = np.array([rs[i]["corr"] for i in idx])
        return float(np.sum(w * np.abs(c - np.sum(w * c))))
    if S == "D3":
        return float(np.sum(w * np.array([rs[i]["d3"] for i in idx])))
    return float(np.sum(w * np.abs(np.array([rs[i]["phi_full"] for i in idx]))))


LAWS = {"G": "beta", "W": "beta", "0": "w0"}
rng = np.random.default_rng(20261127)
K = {}      # (S, law, el, L) -> (point, replicates)
for S, (Ls, p) in STATS.items():
    for L in Ls:
        boot = [np.arange(N)] + [rng.integers(0, N, N) for _ in range(B)]
        for law, prop in LAWS.items():
            for el in ELS:
                rs = cell(el, prop, L)
                w = weights(rs, law)
                vals = np.array([stat(S, rs, w, idx) for idx in boot]) * L ** p / el ** 2
                K[(S, law, el, L)] = (vals[0], vals[1:])

out = []
pr = out.append
pr("D7 evaluation by the sealed rule (sha256 f94dc2f18d1fe7cb)\n")

# diagnostics
pr("== Diagnostics ==")
quad_fail = False
for el in ELS:
    for prop in ("beta", "w0"):
        for L in sorted(set(L_D3) | set(L_D4)):
            rs = cell(el, prop, L)
            m5 = np.array([r["max5th"] for r in rs])
            mw = min(r["minw5"] for r in rs)
            line = f"  el={el:<4} {prop:4} L={L:2d}: frac(5max|th|>0.29)={np.mean(m5 > 0.29):.2f} n(>pi)={int(np.sum(m5 > np.pi))} min|eig H_T[U^5]|={mw:.3e}"
            lw = np.array([r["logw"] for r in rs])
            w = np.exp(lw - lw.max())
            ess = w.sum() ** 2 / np.sum(w ** 2)
            line += f" ESS({'W' if prop == 'beta' else '0'})={ess:.1f}/{N}"
            if prop == "w0":
                line += f" max selfcheck={max(r['selfcheck_rel'] for r in rs):.1e}"
            for r in rs:
                if "phi_full6" in r:
                    rel = abs(r["phi_full6"] - r["phi_full"]) / abs(r["phi_full"])
                    line += f" quad(i={r['i']}) rel={rel:.1e}"
                    quad_fail |= rel > 1e-3
            pr(line)
pr(f"  quadrature check: {'FAIL (D4 at el=1.0 withheld)' if quad_fail else 'pass'}\n")

# tables
pr("== K_S (point +- se) ==")
for S, (Ls, p) in STATS.items():
    for law in LAWS:
        for el in ELS:
            row = " ".join(f"L{L}:{K[(S, law, el, L)][0]:.4f}+-{K[(S, law, el, L)][1].std():.4f}" for L in Ls)
            pr(f"  {S:3} law {law} el={el:<4} {row}")
pr("")


def ratio(S, law, el, L, law_d="G", el_d=0.08):
    a, ar = K[(S, law, el, L)]
    b, br = K[(S, law_d, el_d, L)]
    return a / b, (ar / br).std()


# anchor
pr("== Anchor (law G, el = 0.08) ==")
invalid = False
for S, (Ls, p) in STATS.items():
    lo, hi = BARS[S]
    for L in Ls:
        k, kr = K[(S, "G", 0.08, L)]
        se = kr.std()
        bad = (k + 2 * se < lo) or (k - 2 * se > hi)
        invalid |= bad
        pr(f"  {S:3} L={L:2d}: K={k:.4f} +- {se:.4f}, bar [{lo}, {hi}] {'OUTSIDE by > 2 se' if bad else 'ok'}")
pr(f"  anchor: {'INVALID' if invalid else 'valid'}\n")

# verdict
pr("== rho = K / K(G, 0.08) at the same L (paired se) ==")
pass_i, kill_a, cells_bad = True, False, []
for S, (Ls, p) in STATS.items():
    big = Ls[-2:]
    for law in LAWS:
        for el in (0.3, 1.0):
            withheld = quad_fail and S == "D4" and el == 1.0
            vals = []
            for L in Ls:
                r, se = ratio(S, law, el, L)
                vals.append(f"L{L}:{r:.3f}+-{se:.3f}")
                if L in big and not withheld and r + 2 * se > 2:
                    pass_i = False
                    cells_bad.append(f"(i) {S} law {law} el={el} L={L}: rho+2se={r + 2 * se:.3f}")
            if law == "0" and el == 1.0 and not withheld:
                if all(ratio(S, law, el, L)[0] - 2 * ratio(S, law, el, L)[1] > 3 for L in big):
                    kill_a = True
            pr(f"  {S:3} law {law} el={el:<4} " + " ".join(vals) + (" [withheld]" if withheld else ""))
pr("")
pr("== Rate under law 0 at el = 1.0: K(L_max) - K(L_min) ==")
pass_ii, kill_b = True, False
for S, (Ls, p) in STATS.items():
    if quad_fail and S == "D4":
        pr(f"  {S}: withheld")
        continue
    a, ar = K[(S, "0", 1.0, Ls[-1])]
    b, br = K[(S, "0", 1.0, Ls[0])]
    sd = np.hypot(ar.std(), br.std())
    z = (a - b) / sd
    pr(f"  {S:3}: K(L={Ls[-1]})={a:.4f}, K(L={Ls[0]})={b:.4f}, diff/se={z:+.2f}")
    if z > 2:
        pass_ii = False
        cells_bad.append(f"(ii) {S}: rise {z:+.2f} se")
    if z > 3:
        kill_b = True
pr("")
if invalid:
    verdict = "INVALID"
elif kill_a or kill_b:
    verdict = "KILL"
elif pass_i and pass_ii and not quad_fail:
    verdict = "PASS"
else:
    verdict = "UNCLEAR"
pr(f"VERDICT: {verdict}")
for c in cells_bad:
    pr(f"  cause: {c}")
pr("")

# predictions (point estimates)
pr("== Section 7 predictions (point estimates) ==")


def hit(ok):
    return "HIT" if ok else "MISS"


for S, (Ls, p) in STATS.items():
    r03 = [ratio(S, law, 0.3, L)[0] for law in ("G", "W") for L in Ls]
    pr(f"  {S}: rho at 0.3 (G, W) in [0.95, 1.05]: {min(r03):.3f}..{max(r03):.3f} {hit(min(r03) >= 0.95 and max(r03) <= 1.05)}")
    r10 = [ratio(S, law, 1.0, L)[0] for law in ("G", "W") for L in Ls]
    pr(f"  {S}: |rho - 1| <= 0.3 at 1.0 (G, W): {min(r10):.3f}..{max(r10):.3f} {hit(min(r10) >= 0.7 and max(r10) <= 1.3)}")
    wg = [ratio(S, "W", el, L, "G", el)[0] for el in ELS for L in Ls]
    pr(f"  {S}: |S(W)/S(G) - 1| < 0.05: {min(wg):.3f}..{max(wg):.3f} {hit(min(wg) > 0.95 and max(wg) < 1.05)}")
    band = {"D3": (0.80, 0.95), "D4": (0.80, 1.00), "D3b": (0.93, 1.05)}[S]
    zg = [ratio(S, "0", 1.0, L, "G", 1.0)[0] for L in Ls]
    pr(f"  {S}: S(0)/S(G) at 1.0 in {list(band)}: " + " ".join(f"{x:.3f}" for x in zg)
       + f" {hit(min(zg) >= band[0] and max(zg) <= band[1])}")
    z3 = [ratio(S, "0", 0.3, L, "G", 0.3)[0] for L in Ls]
    pr(f"  {S}: S(0)/S(G) at 0.3 in [0.97, 1.01]: " + " ".join(f"{x:.3f}" for x in z3)
       + f" {hit(min(z3) >= 0.97 and max(z3) <= 1.01)}")
pr(f"  verdict PASS: {hit(verdict == 'PASS')}")

txt = "\n".join(out)
print(txt)
open(os.path.join(run, "EVAL.txt"), "w", encoding="utf-8").write(txt + "\n")
