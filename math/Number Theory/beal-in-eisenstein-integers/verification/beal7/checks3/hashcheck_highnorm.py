"""beal7chk item 1 (2026-12-15): independent recomputation of the four hashes h_k(A + Bw) = (A + B R_k) mod Q_k for
every element of P(147) with N > 2^110 and every omega-bearing element (B != 0), against the arrays search7 uses.

core7 is imported ONLY to obtain the arrays the search uses: build_P (vals), split_parts (pos, zero), hashes (the
search's own residue routine, applied exactly as search7.main applies it). The bitmap builder is copied from search7.

My recomputation does not reduce the big-int value at all: for every representation (base, m) recorded for the value,
it raises the base to the m-th power in (Z/Q_k)[w] with int64 numpy arithmetic (each product < 2^62, each product
reduced before adding), then forms (A mod Q + (B mod Q) R) mod Q. So it also checks the representations.
Also: emulates the kernel's 32-bit add-and-conditional-subtract on every base-run hit and compares with h_k(Z).

Mutants (--mutant): wrap64 = the search-side arrays recomputed from coordinates wrapped to signed 64 bits (a width
defect); float = from float64 coordinates (a rounding defect); noreduce = kernel emulation without `if (s >= Q) s -= Q`.
Each must report mismatches; the unmutated run must report 0.
Usage: python -I hashcheck_highnorm.py [--mutant wrap64|float|noreduce]
"""
import sys, os, time, json, argparse
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
import numpy as np
import core7 as C

ap = argparse.ArgumentParser(); ap.add_argument("--mutant", default=""); ap.add_argument("--logn", type=int, default=147)
args = ap.parse_args()
t0 = time.time()
LOGN = args.logn
Qs = [C.prev_prime((1 << 28) - 1), C.prev_prime((1 << 31) - 1), C.prev_prime((1 << 31) - 2 - 1000),
      C.prev_prime((1 << 31) - 1 - 200000)]
Rs = [1234567891 % Qs[0], 987654321, 1597334677 % Qs[2], 1103515245]   # copied from search7 hashset 0
base = json.load(open(os.path.join(os.path.dirname(os.path.dirname(os.path.abspath(__file__))), "run_N147_final.json")))
assert base["Q"] == Qs and base["R"] == Rs, (base["Q"], base["R"])
print("Q", Qs, "R", Rs, "(equal to run_N147_final.json)", flush=True)

vals, info = C.build_P(LOGN, verbose=False)
pos, zero, nneg = C.split_parts(vals)
allv = list(vals.keys())
print(f"|P| {len(vals)}, Pos {len(pos)}, Zero {len(zero)}; build {time.time()-t0:.0f}s", flush=True)
maxbits = max(max(abs(a).bit_length(), abs(b).bit_length()) for a, b in allv)
print("max coordinate bit length in P:", maxbits, flush=True)


def bitmap(h, Q, drop=None):   # copied from search7
    bm = np.zeros((Q + 31) // 32, dtype=np.uint32)
    hh = h if drop is None else h[~drop]
    np.bitwise_or.at(bm, (hh >> 5).astype(np.int64), (np.uint32(1) << (hh & 31)).astype(np.uint32))
    return bm


def search_hashes(seq, Q, R):
    if args.mutant == "wrap64":
        w = lambda x: ((x + (1 << 63)) % (1 << 64)) - (1 << 63)
        return np.fromiter(((w(a) + w(b) * R) % Q for a, b in seq), dtype=np.uint32, count=len(seq))
    if args.mutant == "float":
        return np.fromiter((int(float(a)) % Q + (int(float(b)) % Q) * R % Q for a, b in seq), dtype=np.int64,
                           count=len(seq)) % Q
    return C.hashes(seq, Q, R)


conjpos = [C.conj(v) for v in pos]
BM, Hall, Hpos, Hconj, Hzero = [], [], [], [], []
for Q, R in zip(Qs, Rs):
    h = search_hashes(allv, Q, R).astype(np.uint32)
    Hall.append(h); BM.append(bitmap(h, Q))
    Hpos.append(search_hashes(pos, Q, R).astype(np.uint32)); Hconj.append(search_hashes(conjpos, Q, R).astype(np.uint32))
    Hzero.append(search_hashes(zero, Q, R).astype(np.uint32))
print(f"search arrays {time.time()-t0:.0f}s", flush=True)

# subset S
idx_all = {v: i for i, v in enumerate(allv)}
TH = 1 << 110
def inS(v):
    return v[1] != 0 or C.enorm(v) > TH
S = [v for v in allv if inS(v)]
nhigh = sum(1 for v in S if C.enorm(v) > TH); nomega = sum(1 for v in S if v[1] != 0)
nhigh_omega = sum(1 for v in S if v[1] != 0 and C.enorm(v) > TH)
print(f"|S| = {len(S)} (N > 2^110: {nhigh}; B != 0: {nomega}; both: {nhigh_omega}); not in S: {len(allv)-len(S)}", flush=True)

# my recomputation: every rep (base, m) of every v in S, as (row of v in allv, base, m)
rows, ba, bb, ms = [], [], [], []
for v in S:
    for (b_, m) in vals[v]:
        rows.append(idx_all[v]); ba.append(b_[0]); bb.append(b_[1]); ms.append(m)
rows = np.array(rows, dtype=np.int64); ba = np.array(ba, dtype=np.int64); bb = np.array(bb, dtype=np.int64)
ms = np.array(ms, dtype=np.int64)
print(f"reps to recompute: {len(rows)}; m values {sorted(set(ms.tolist()))}", flush=True)


def modpow_w(a, b, e, Q):
    """(a + b w)^e in (Z/Q)[w], vectorised int64; every product < 2^62, reduced before adding."""
    a = a % Q; b = b % Q
    ra = np.ones_like(a); rb = np.zeros_like(a)
    while e:
        if e & 1:
            ra, rb = (ra * a % Q - rb * b % Q) % Q, (ra * b % Q + rb * a % Q - rb * b % Q) % Q
        e >>= 1
        if e:
            a, b = (a * a % Q - b * b % Q) % Q, (2 * (a * b % Q) % Q - b * b % Q) % Q
    return ra, rb


mism = {k: 0 for k in range(4)}; mism_ex = []
mine_by_row = [dict() for _ in range(4)]
for k, (Q, R) in enumerate(zip(Qs, Rs)):
    assert Q < (1 << 31)
    mine = np.empty(len(rows), dtype=np.int64)
    for m in sorted(set(ms.tolist())):
        sel = ms == m
        if m == 0:   # unit rep: the value is the base itself
            A_, B_ = ba[sel] % Q, bb[sel] % Q
        else:
            A_, B_ = modpow_w(ba[sel], bb[sel], m, Q)
        mine[sel] = (A_ + B_ * R % Q) % Q
    srch = Hall[k][rows].astype(np.int64)
    bad = np.nonzero(mine != srch)[0]
    mism[k] = int(len(bad))
    for t in bad[:3]:
        mism_ex.append((k + 1, allv[rows[t]], int(mine[t]), int(srch[t])))
    # bit set in the bitmap the kernel tests?
    bits = (BM[k][(mine >> 5)] >> (mine & 31).astype(np.uint32)) & 1
    nbits = int((bits == 0).sum())
    print(f"hash k={k+1}: Q={Q} R={R}: my recomputation vs search array (allv order): {mism[k]} mismatches of {len(rows)} reps;"
          f" bitmap bit unset for {nbits}", flush=True)
    mism[k] += nbits
    mine_by_row[k] = mine

# Hpos / Hconj / Hzero arrays (the arrays the kernel reads): compare against the allv-order hashes via the value
pos_i = np.array([idx_all[v] for v in pos], dtype=np.int64)
conj_i = np.array([idx_all[C.conj(v)] for v in pos], dtype=np.int64)
zero_i = np.array([idx_all[v] for v in zero], dtype=np.int64)
myH = []
for k in range(4):
    arr = np.full(len(allv), -1, dtype=np.int64)
    # first rep of each row wins; all reps agreed above if mismatches are 0
    arr[rows[::-1]] = mine_by_row[k][::-1]
    myH.append(arr)
    for nm, H, ii in (("Hpos", Hpos[k], pos_i), ("Hconj", Hconj[k], conj_i), ("Hzero", Hzero[k], zero_i)):
        inS_mask = arr[ii] >= 0
        bad = int((arr[ii][inS_mask] != H[inS_mask].astype(np.int64)).sum())
        print(f"  k={k+1} {nm}: {int(inS_mask.sum())} entries in S compared, {bad} mismatches", flush=True)
        mism[k] += bad

# kernel emulation on every base-run hit: s = RH[i] + CH[j] in uint32, if (s >= Q) s -= Q; must equal h_k(Z)
colmap = {"PP": (Hpos, Hpos), "PN": (Hpos, Hconj), "PZ": (Hpos, Hzero), "ZZ": (Hzero, Hzero)}
kbad = 0; nsub = [0] * 4
for h in base["hits"]:
    Rh, Ch = colmap[h["kind"]]
    Z = tuple(h["Z"]); zi = idx_all[Z]
    for k in range(4):
        s = np.uint32(Rh[k][h["i"]]) + np.uint32(Ch[k][h["j"]])
        assert s.dtype == np.uint32
        if args.mutant != "noreduce" and s >= Qs[k]:
            s = s - np.uint32(Qs[k]); nsub[k] += 1
        want = (Z[0] + Z[1] * Rs[k]) % Qs[k]    # my own big-int residue of Z
        if int(s) != want:
            kbad += 1
print(f"kernel emulation (uint32 add + conditional subtract) on {len(base['hits'])} base hits x 4 hashes: {kbad} mismatches;"
      f" conditional subtract taken {nsub}", flush=True)
nmax = max(C.enorm(tuple(h["Z"])) for h in base["hits"])
print(f"  largest N(Z) among base hits: 2^{nmax.bit_length()-1}", flush=True)
tot = sum(mism.values()) + kbad
print("examples:", mism_ex[:6])
print(f"MUTANT={args.mutant or 'none'} TOTAL MISMATCHES {tot} -> {'PASS (0)' if tot == 0 else 'FAIL'}  {time.time()-t0:.0f}s")
