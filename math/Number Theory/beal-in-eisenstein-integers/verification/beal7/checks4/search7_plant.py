"""checks4 COPY of search7.py with --plant/--seed/--kmutant/--cap added (2026-12-15, lane gpuchk).
GPU pair search: every (X, Y, Z) in P^3 with X + Y = Z, P = P(LOGN) of core7 (units and a^k, 7 <= k <= KMAX,
N(a)^k <= 2^LOGN). 2026-12-15, lane uncond7. LOGN = 147 is the Lean-proved height bound for exponents >= 7.

Enumeration domain (symmetries: swap X <-> Y, complex conjugation; P is closed under conjugation, checked exactly in
core7.split_parts). Pos = {B > 0}, Zero = {B = 0}, Neg = {B < 0} = conj(Pos). Kinds:
  PP: X = Pos[i], Y = Pos[j], i <= j          (covers Pos+Pos by swap, Neg+Neg by conj)
  PN: X = Pos[i], Y = conj(Pos[j]), i <= j    (covers Pos+Neg; (X, conj Pos[j]) and (Pos[j], conj X) are conjugate-swaps)
  PZ: X = Pos[i], Y = Zero[j]                 (covers Pos+Zero, Zero+Pos by swap, Neg+Zero and Zero+Neg by conj)
  ZZ: X = Zero[i], Y = Zero[j], i <= j
Filter (no false negatives): four additive hashes h_k(A + Bw) = (A + B R_k) mod Q_k, h_k(X + Y) = h_k(X) + h_k(Y) mod Q_k;
a pair survives only if all four sums are set in the bitmaps of h_k(P). Every survivor is checked exactly (Python ints).
Family exclusion (exact, by index): the pair (X, zX), z in {w, w^2}, is a solution X(1 + z) = -z^2 X whenever -z^2 X in P;
these (non-primitive unless X is a unit) are counted in-kernel instead of output, and the count must equal the exactly
precomputed number of such pairs in the domain: a per-kind coverage control.

Usage: python -I search7.py --logn L --out PREFIX [--nofam] [--mutant drop8|skipchunk] [--frac F] [--resume]
"""
import sys, os, time, json, ctypes, argparse
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir from sys.path
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # beal7/ (core7, rawcuda)
from plantlib import draw_plants, kernel_variant
import numpy as np
import torch
import core7 as C
from rawcuda import compile_kernel

KSRC = r'''
extern "C" __global__ void pairs(
    const unsigned int* __restrict__ RH, long long nRall,
    const unsigned int* __restrict__ CH, long long nCall,
    const int* __restrict__ RA, const int* __restrict__ RB,
    int r0, int r1, int c0, int c1, int tri, int rpt,
    const unsigned int* __restrict__ B1, const unsigned int* __restrict__ B2,
    const unsigned int* __restrict__ B3, const unsigned int* __restrict__ B4,
    unsigned int Q1, unsigned int Q2, unsigned int Q3, unsigned int Q4,
    unsigned long long* cnt, int* out, unsigned long long cap)
{
    int j = c0 + blockIdx.x * blockDim.x + threadIdx.x;
    if (j >= c1) return;
    int ibeg = r0 + blockIdx.y * rpt;
    int iend = min(ibeg + rpt, r1);
    if (tri) iend = min(iend, j + 1);
    if (ibeg >= iend) return;
    unsigned int h1 = CH[j];
    for (int i = ibeg; i < iend; ++i) {
        unsigned int s = RH[i] + h1; if (s >= Q1) s -= Q1;
        if (!((__ldg(&B1[s >> 5]) >> (s & 31)) & 1u)) continue;
        s = RH[nRall + i] + CH[nCall + j]; if (s >= Q2) s -= Q2;
        if (!((B2[s >> 5] >> (s & 31)) & 1u)) continue;
        s = RH[2 * nRall + i] + CH[2 * nCall + j]; if (s >= Q3) s -= Q3;
        if (!((B3[s >> 5] >> (s & 31)) & 1u)) continue;
        s = RH[3 * nRall + i] + CH[3 * nCall + j]; if (s >= Q4) s -= Q4;
        if (!((B4[s >> 5] >> (s & 31)) & 1u)) continue;
        if (j == RA[i] || j == RB[i]) { atomicAdd(&cnt[1], 1ULL); continue; }
        unsigned long long k = atomicAdd(&cnt[0], 1ULL);
        if (k < cap) { out[2 * k] = i; out[2 * k + 1] = j; }
    }
}
'''

CAP = 1 << 22
RPT = 64
TPB = 256


def bitmap(h, Q, drop=None):
    bm = np.zeros((Q + 31) // 32, dtype=np.uint32)
    hh = h if drop is None else h[~drop]
    np.bitwise_or.at(bm, (hh >> 5).astype(np.int64), (np.uint32(1) << (hh & 31)).astype(np.uint32))
    return bm


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--logn", type=int, default=147)
    ap.add_argument("--out", required=True)
    ap.add_argument("--nofam", action="store_true")
    ap.add_argument("--mutant", default="")
    ap.add_argument("--frac", type=float, default=1.0)
    ap.add_argument("--chunk", type=int, default=2048)
    ap.add_argument("--resume", action="store_true")
    ap.add_argument("--listall", action="store_true", help="write the full ordered solution set (small boxes)")
    ap.add_argument("--hashset", type=int, default=0, help="0: the main hash family; 1: a second, unrelated one")
    ap.add_argument("--plant", type=int, default=0, help="number of planted domain pairs (checks4)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--kmutant", default="", help="kernel mutant: droptile | rowoff | wrapadd (checks4)")
    ap.add_argument("--cap", type=int, default=CAP, help="survivor buffer size (checks4 overflow test)")
    args = ap.parse_args()
    t0 = time.time()
    print(f"search7 start {time.strftime('%Y-%m-%d %H:%M:%S')} args {vars(args)}", flush=True)

    vals, info = C.build_P(args.logn)
    print(f"|P| = {len(vals)} (distinct values incl. 6 units); K = {info['K']}; M = {info['M']}; build {time.time()-t0:.1f}s",
          flush=True)
    pos, zero, nneg = C.split_parts(vals)
    nP, nZ = len(pos), len(zero)
    print(f"Pos {nP}, Zero {nZ}, Neg {nneg} (= Pos, conj-closure checked exactly)", flush=True)
    allv = list(vals.keys())
    # hash parameters (fixed, recorded)
    if args.hashset == 0:
        Qs = [C.prev_prime((1 << 28) - 1), C.prev_prime((1 << 31) - 1), C.prev_prime((1 << 31) - 2 - 1000),
              C.prev_prime((1 << 31) - 1 - 200000)]
        Rs = [1234567891 % Qs[0], 987654321, 1597334677 % Qs[2], 1103515245]
    else:   # second, unrelated hash family (re-run check)
        Qs = [C.prev_prime((1 << 28) - 777777), C.prev_prime((1 << 31) - 3333333), C.prev_prime((1 << 31) - 7777777),
              C.prev_prime((1 << 31) - 11111111)]
        Rs = [q * 5 // 7 + 12345 for q in Qs]
    assert len(set(Qs)) == 4 and all(q < (1 << 31) for q in Qs)
    drop = None
    if args.mutant == "drop8":
        drop = np.array([any(m == 8 for _, m in vals[v]) for v in allv])
        print(f"MUTANT drop8: {int(drop.sum())} values with an 8th-power rep removed from the Z-side bitmaps", flush=True)
    elif args.mutant == "dropunits":
        drop = np.array([C.enorm(v) == 1 for v in allv])
        print(f"MUTANT dropunits: {int(drop.sum())} unit values removed from the Z-side bitmaps", flush=True)
    plants, pstats = {}, {}
    if args.plant:
        tp = time.time()
        plants, pstats = draw_plants(args.plant, args.seed, pos, zero, vals, Qs, Rs, args.chunk, TPB)
        print(f"PLANT: {len(plants)} planted pairs drawn in {time.time()-tp:.1f}s; strata {json.dumps(pstats)}", flush=True)
    plantZ = {}
    for key, rec in plants.items():
        plantZ.setdefault(tuple(rec["Z"]), []).append(key)
    plantZlist = list(plantZ.keys())
    t1 = time.time()
    BM, RH = [], {}
    conjpos = [C.conj(v) for v in pos]
    Hpos, Hconj, Hzero = [], [], []
    for Q, R in zip(Qs, Rs):
        hv = C.hashes(allv, Q, R)
        if plantZlist:   # planted sums are set in every Z-side bitmap (never dropped by --mutant)
            bm_ = bitmap(hv, Q, drop); bm_ |= bitmap(C.hashes(plantZlist, Q, R), Q)
            BM.append(bm_)
        else:
            BM.append(bitmap(hv, Q, drop))
        Hpos.append(C.hashes(pos, Q, R)); Hconj.append(C.hashes(conjpos, Q, R)); Hzero.append(C.hashes(zero, Q, R))
    del conjpos
    dens = [float(np.unpackbits(b.view(np.uint8)).sum()) / Q for b, Q in zip(BM, Qs)]
    print(f"hashes+bitmaps {time.time()-t1:.1f}s; Q {Qs}; R {Rs}; bitmap densities {[f'{d:.4g}' for d in dens]}", flush=True)

    # family partners (exact, by index)
    posidx = {v: i for i, v in enumerate(pos)}
    zeroidx = {v: i for i, v in enumerate(zero)}

    def fam_arrays(rows, colkind, tri):
        RA = np.full(len(rows), -1, dtype=np.int32); RB = np.full(len(rows), -1, dtype=np.int32)
        n = 0
        if args.nofam:
            return RA, RB, 0
        for i, X in enumerate(rows):
            if C.enorm(X) == 1:
                continue   # unit rows are never excluded: unit relations must come out of the kernel (control a)
            for slot, z in ((RA, C.W), (RB, C.W2)):
                Y = C.emul(z, X)
                Z = (X[0] + Y[0], X[1] + Y[1])
                if Z not in vals:
                    continue
                if colkind == "pos":
                    j = posidx.get(Y)
                elif colkind == "conj":
                    j = posidx.get(C.conj(Y))
                else:
                    j = zeroidx.get(Y)
                if j is None or (tri and j < i):
                    continue
                slot[i] = j; n += 1
        return RA, RB, n

    dev = torch.device("cuda")
    g = lambda a: torch.from_numpy(np.ascontiguousarray(a)).to(dev)
    Bg = [g(b.view(np.int32)) for b in BM]
    Hg = {"pos": g(np.stack(Hpos).view(np.int32)), "conj": g(np.stack(Hconj).view(np.int32)),
          "zero": g(np.stack(Hzero).view(np.int32))}
    colvals = {"pos": lambda j: pos[j], "conj": lambda j: C.conj(pos[j]), "zero": lambda j: zero[j]}
    kinds = [("PP", "pos", pos, "pos", True), ("PN", "pos", pos, "conj", True),
             ("PZ", "pos", pos, "zero", False), ("ZZ", "zero", zero, "zero", True)]
    t2 = time.time()
    fam = {}
    for name, rk, rows, ck, tri in kinds:
        RA, RB, n = fam_arrays(rows, ck, tri)
        fam[name] = (g(RA), g(RB), n)
    del posidx, zeroidx
    print(f"family partner arrays {time.time()-t2:.1f}s; expected family pairs per kind "
          f"{ {k: v[2] for k, v in fam.items()} }", flush=True)

    kern = compile_kernel(KSRC, "pairs")
    kmut, kmut_where = None, None
    if args.kmutant:
        msrc, kmut_where = kernel_variant(KSRC, args.kmutant, args.chunk)
        kmut = compile_kernel(msrc, "pairs")
        print(f"KERNEL MUTANT {args.kmutant}: applied at {kmut_where}", flush=True)
    CAPX = args.cap
    cnt = torch.zeros(2, dtype=torch.int64, device=dev)
    out = torch.zeros(2 * CAPX, dtype=torch.int32, device=dev)

    def npairs(name, r0, r1, nC, tri):
        if not tri:
            return (r1 - r0) * nC
        # sum over i in [r0, r1) of (nC - i), for i < nC
        r1 = min(r1, nC)
        if r1 <= r0:
            return 0
        return (r1 - r0) * nC - (r0 + r1 - 1) * (r1 - r0) // 2

    total = sum(npairs(n, 0, len(rows), len(Hpos[0]) if ck != "zero" else nZ, tri) for n, rk, rows, ck, tri in kinds)
    print(f"total pairs in domain {total:.6e} (ordered pairs |P|^2 = {len(vals)**2:.6e})", flush=True)

    ckpt = args.out + "_ckpt.json"
    state = {"kind": 0, "r0": 0, "pairs": 0, "gpu_s": 0.0, "fam": {}, "hits": [], "survivors": 0, "plant_hits": []}
    if args.resume and os.path.exists(ckpt):
        state = json.load(open(ckpt))
        print(f"RESUME from {ckpt}: kind {state['kind']} r0 {state['r0']} pairs {state['pairs']:.4e}", flush=True)
    stride = max(1, round(1 / args.frac)) if args.frac < 1 else 1
    hits = state["hits"]
    t3 = time.time(); last = t3; lastsave = t3
    chunk = args.chunk
    for ki in range(state["kind"], len(kinds)):
        name, rk, rows, ck, tri = kinds[ki]
        nR, nC = len(rows), (nP if ck != "zero" else nZ)
        RAg, RBg, nfam = fam[name]
        famcount = state["fam"].get(name, 0) if ki == state["kind"] else 0
        cnt[1] = famcount
        start = state["r0"] if ki == state["kind"] else 0
        for ci, r0 in enumerate(range(start, nR, chunk)):
            r1 = min(nR, r0 + chunk)
            if (r0 // chunk) % stride:
                continue
            if args.mutant == "skipchunk" and name == "PP" and r0 // chunk == 1:
                print("MUTANT skipchunk: PP row chunk 1 skipped", flush=True)
                continue
            c0 = r0 if tri else 0
            if c0 >= nC:
                continue
            gx = (nC - c0 + TPB - 1) // TPB; gy = (r1 - r0 + RPT - 1) // RPT
            kk = kern
            if kmut is not None and (kmut_where["kinds"] is None or name in kmut_where["kinds"]) and \
                    (kmut_where["r0"] is None or r0 == kmut_where["r0"]):
                kk = kmut
            kk((gx, gy), (TPB,), [Hg[rk], (ctypes.c_longlong, nR), Hg[ck], (ctypes.c_longlong, nC), RAg, RBg,
                                    (ctypes.c_int, r0), (ctypes.c_int, r1), (ctypes.c_int, c0), (ctypes.c_int, nC),
                                    (ctypes.c_int, int(tri)), (ctypes.c_int, RPT),
                                    Bg[0], Bg[1], Bg[2], Bg[3], (ctypes.c_uint, Qs[0]), (ctypes.c_uint, Qs[1]),
                                    (ctypes.c_uint, Qs[2]), (ctypes.c_uint, Qs[3]), cnt, out, (ctypes.c_ulonglong, CAPX)])
            c = cnt.cpu().tolist()
            state["pairs"] += npairs(name, r0, r1, nC, tri)
            if c[0]:
                if c[0] > CAPX:
                    raise RuntimeError(f"survivor overflow {c[0]} > {CAPX} at {name} r0={r0}")
                sv = out[:2 * c[0]].cpu().numpy().reshape(-1, 2)
                cnt[0] = 0
                state["survivors"] += int(c[0])
                for i, j in sv.tolist():
                    X = rows[i]; Y = colvals[ck](j)
                    Z = (X[0] + Y[0], X[1] + Y[1])
                    if Z in vals:
                        hits.append([name, i, j, list(X), list(Y), list(Z)])
                    elif Z in plantZ:
                        state["plant_hits"].append([name, i, j])
            now = time.time()
            if now - last > 30:
                done = state["pairs"]
                el = state["gpu_s"] + now - t3
                print(f"  {name} rows {r1}/{nR}: pairs {done:.4e} ({100*done/total:.2f}%), survivors {state['survivors']}, "
                      f"hits {len(hits)}, fam {c[1]}, {el:.0f}s, rate {done/el:.3e}/s, ETA {(total-done)/(done/el):.0f}s",
                      flush=True)
                last = now
            if now - lastsave > 60 and args.frac == 1.0:
                state.update({"kind": ki, "r0": r1, "gpu_s": state["gpu_s"] + now - t3, "fam": {**state["fam"], name: c[1]}})
                t3 = now
                json.dump(state, open(ckpt + ".tmp", "w")); os.replace(ckpt + ".tmp", ckpt)
                lastsave = now
        famcount = int(cnt[1].item())
        state["fam"][name] = famcount
        ok = famcount == nfam
        print(f"kind {name} done: family pairs found {famcount}, expected {nfam}, "
              f"{'MATCH' if ok else 'MISMATCH'}{' (partial run: expected count is for the full kind)' if stride > 1 else ''}",
              flush=True)
        if args.frac == 1.0:
            state.update({"kind": ki + 1, "r0": 0, "gpu_s": state["gpu_s"] + time.time() - t3})
            t3 = time.time()
            json.dump(state, open(ckpt + ".tmp", "w")); os.replace(ckpt + ".tmp", ckpt)
    gpu_s = state["gpu_s"] + time.time() - t3
    print(f"GPU loop {gpu_s:.1f}s; pairs {state['pairs']:.6e} of {total:.6e}; rate {state['pairs']/max(gpu_s,1e-9):.3e}/s; "
          f"survivors {state['survivors']}; exact hits {len(hits)}", flush=True)
    if stride > 1:
        print(f"PROJECTION (frac {1/stride:.4f}): full GPU loop ~ {gpu_s * total / max(state['pairs'],1):.0f}s", flush=True)

    # classify
    def rep(v):
        return [[list(b), m] for b, m in vals[v]]
    res = []
    for name, i, j, X, Y, Z in hits:
        X, Y, Z = tuple(X), tuple(Y), tuple(Z)
        g_ = C.egcd(X, Y)
        prim = C.enorm(g_) == 1
        allu = C.enorm(X) == 1 and C.enorm(Y) == 1 and C.enorm(Z) == 1
        res.append({"kind": name, "i": i, "j": j, "X": list(X), "Y": list(Y), "Z": list(Z), "repX": rep(X), "repY": rep(Y),
                    "repZ": rep(Z), "primitive": prim, "all_unit": allu})
    prim_nonunit = [r for r in res if r["primitive"] and not r["all_unit"]]
    # family members (exact, all of P): ordered (X, zX, (1+z)X)
    fam_total, fam_unit = 0, []
    for X in allv:
        for z in (C.W, C.W2):
            Y = C.emul(z, X)
            Z = (X[0] + Y[0], X[1] + Y[1])
            if Y in vals and Z in vals:
                fam_total += 1
                if C.enorm(X) == 1:
                    fam_unit.append([list(X), list(Y), list(Z)])
    # planted controls (b) and unit control (a): in the ordered solution set
    ordered = set()
    for r in res:
        X, Y, Z = tuple(r["X"]), tuple(r["Y"]), tuple(r["Z"])
        for a_, b_, c_ in ((X, Y, Z), (Y, X, Z), (C.conj(X), C.conj(Y), C.conj(Z)), (C.conj(Y), C.conj(X), C.conj(Z))):
            ordered.add((a_, b_, c_))
    famset = set()
    if (args.listall or args.logn <= 80) and not args.nofam:
        for X in allv:
            if C.enorm(X) == 1:
                continue   # mirrors fam_arrays: unit rows are never excluded, so their relations must be kernel hits
            for z in (C.W, C.W2):
                Y = C.emul(z, X)
                Z = (X[0] + Y[0], X[1] + Y[1])
                if Y in vals and Z in vals:
                    famset.add((X, Y, Z))
    fullset = ordered | famset
    unit_found = sorted({s for s in ordered if all(C.enorm(t) == 1 for t in s)})   # kernel hits only
    p1 = ((128, 0), (128, 0), (256, 0)); p2 = ((0, 128), (0, 128), (0, 256))
    allsol = fullset if (args.listall or args.logn <= 80) else ordered
    planted = {"2^7+2^7=2^8": p1 in allsol, "(2w)^7+(2w)^7=(2w^2)^8": p2 in allsol}
    unit_brute = sorted((u1, u2, (u1[0] + u2[0], u1[1] + u2[1])) for u1 in C.UNITS for u2 in C.UNITS
                        if (u1[0] + u2[0], u1[1] + u2[1]) in C.UNITS)
    unit_ok = sorted(unit_found) == unit_brute
    summary = {"logn": args.logn, "hashset": args.hashset, "mutant": args.mutant, "nofam": args.nofam, "frac": 1 / stride, "K": info["K"],
               "M": info["M"], "per_m": {str(k): v for k, v in info["per_m"].items()}, "P": len(vals), "Pos": nP,
               "Zero": nZ, "Neg": nneg, "Q": Qs, "R": Rs, "bitmap_density": dens, "total_pairs": total,
               "pairs_done": state["pairs"], "gpu_s": gpu_s, "survivors": state["survivors"], "exact_hits": len(hits),
               "family_kernel": state["fam"], "family_expected": {k: v[2] for k, v in fam.items()},
               "family_ordered_total": fam_total, "family_unit_members": fam_unit,
               "hits_primitive": sum(r["primitive"] for r in res),
               "hits_primitive_all_unit": sum(r["primitive"] and r["all_unit"] for r in res),
               "hits_primitive_nonunit": len(prim_nonunit), "PRIMITIVE_NONUNIT": prim_nonunit,
               "ordered_solutions_from_hits": len(ordered), "unit_relations_found": [list(map(list, s)) for s in unit_found],
               "unit_relations_brute36": len(unit_brute), "unit_control_ok": unit_ok, "planted": planted,
               "hits": res if len(res) <= 200000 else res[:200000], "total_s": time.time() - t0}
    if args.listall or args.logn <= 80:
        summary["ordered_solution_set"] = sorted([list(map(list, s)) for s in fullset])
        summary["Plist"] = sorted(list(v) for v in allv)
    if args.plant:
        from collections import Counter
        ph = Counter(tuple(h) for h in state["plant_hits"])
        keys = set(plants.keys())
        missing = sorted(k for k in keys if ph.get(k, 0) == 0)
        dup = sorted((k, n) for k, n in ph.items() if k in keys and n > 1)
        extra = sorted(k for k in ph if k not in keys)
        once = sum(1 for k in keys if ph.get(k, 0) == 1)
        lost_tags = Counter(t for k in missing for t in plants[k]["tags"])
        lost_kind = Counter(k[0] for k in missing)
        summary["plant"] = {"n": len(plants), "seed": args.seed, "kmutant": args.kmutant, "kmutant_where": kmut_where,
                            "found_exactly_once": once, "missing": len(missing), "duplicates": len(dup),
                            "extra_hits_on_planted_sums": len(extra), "missing_by_kind": dict(lost_kind),
                            "missing_by_tag": dict(lost_tags),
                            "missing_list": [[*k, plants[k]] for k in missing[:5000]], "dup_list": [list(d) for d in dup[:100]],
                            "extra_list": [list(e) for e in extra[:100]], "strata": pstats,
                            "planted": [[*k, v] for k, v in sorted(plants.items())]}
        print(f"PLANT RESULT: {len(plants)} planted; found exactly once {once}; missing {len(missing)} "
              f"(by kind {dict(lost_kind)}; by tag {dict(lost_tags)}); duplicates {len(dup)}; "
              f"extra hits on planted sums {len(extra)}", flush=True)
        for k in missing[:15]:
            print(f"  MISSING {k} tags {plants[k]['tags']} logNX {plants[k]['logNX']:.1f} logNY {plants[k]['logNY']:.1f}")
    json.dump(summary, open(args.out + ".json", "w"))
    print(f"unit relations found {len(unit_found)} vs 36-pair brute {len(unit_brute)}: {'OK' if unit_ok else 'FAIL'}")
    print(f"planted (b): {planted}")
    print(f"family: kernel {state['fam']} expected { {k: v[2] for k, v in fam.items()} }; ordered family total {fam_total}")
    print(f"hits: {len(res)}; primitive {summary['hits_primitive']} (all-unit {summary['hits_primitive_all_unit']}, "
          f"NON-UNIT {len(prim_nonunit)}); ordered solutions from hits {len(ordered)}")
    for r in prim_nonunit[:20]:
        print("  PRIMITIVE NON-UNIT:", r)
    print(f"DONE {time.strftime('%H:%M:%S')} total {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
