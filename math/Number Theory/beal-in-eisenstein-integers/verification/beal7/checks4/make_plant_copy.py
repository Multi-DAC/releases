"""Builds checks4/search7_plant.py from ../search7.py by exact, asserted string replacements (2026-12-15, lane gpuchk)."""
import os
HERE = os.path.dirname(os.path.abspath(__file__))
s = open(os.path.join(os.path.dirname(HERE), "search7.py"), encoding="utf-8").read()


def rep(a, b):
    global s
    assert s.count(a) == 1, (a, s.count(a))
    s = s.replace(a, b)


rep('''sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir from sys.path
''', '''sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I drops the script dir from sys.path
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))  # beal7/ (core7, rawcuda)
from plantlib import draw_plants, kernel_variant
''')
rep('''    ap.add_argument("--hashset", type=int, default=0, help="0: the main hash family; 1: a second, unrelated one")
''', '''    ap.add_argument("--hashset", type=int, default=0, help="0: the main hash family; 1: a second, unrelated one")
    ap.add_argument("--plant", type=int, default=0, help="number of planted domain pairs (checks4)")
    ap.add_argument("--seed", type=int, default=1)
    ap.add_argument("--kmutant", default="", help="kernel mutant: droptile | rowoff | wrapadd (checks4)")
    ap.add_argument("--cap", type=int, default=CAP, help="survivor buffer size (checks4 overflow test)")
''')
rep('''    t1 = time.time()
    BM, RH = [], {}''', '''    plants, pstats = {}, {}
    if args.plant:
        tp = time.time()
        plants, pstats = draw_plants(args.plant, args.seed, pos, zero, vals, Qs, Rs, args.chunk, TPB)
        print(f"PLANT: {len(plants)} planted pairs drawn in {time.time()-tp:.1f}s; strata {json.dumps(pstats)}", flush=True)
    plantZ = {}
    for key, rec in plants.items():
        plantZ.setdefault(tuple(rec["Z"]), []).append(key)
    plantZlist = list(plantZ.keys())
    t1 = time.time()
    BM, RH = [], {}''')
rep('''        BM.append(bitmap(C.hashes(allv, Q, R), Q, drop))''', '''        hv = C.hashes(allv, Q, R)
        if plantZlist:   # planted sums are set in every Z-side bitmap (never dropped by --mutant)
            bm_ = bitmap(hv, Q, drop); bm_ |= bitmap(C.hashes(plantZlist, Q, R), Q)
            BM.append(bm_)
        else:
            BM.append(bitmap(hv, Q, drop))''')
rep('''    kern = compile_kernel(KSRC, "pairs")
    cnt = torch.zeros(2, dtype=torch.int64, device=dev)
    out = torch.zeros(2 * CAP, dtype=torch.int32, device=dev)''', '''    kern = compile_kernel(KSRC, "pairs")
    kmut, kmut_where = None, None
    if args.kmutant:
        msrc, kmut_where = kernel_variant(KSRC, args.kmutant, args.chunk)
        kmut = compile_kernel(msrc, "pairs")
        print(f"KERNEL MUTANT {args.kmutant}: applied at {kmut_where}", flush=True)
    CAPX = args.cap
    cnt = torch.zeros(2, dtype=torch.int64, device=dev)
    out = torch.zeros(2 * CAPX, dtype=torch.int32, device=dev)''')
rep('''    state = {"kind": 0, "r0": 0, "pairs": 0, "gpu_s": 0.0, "fam": {}, "hits": [], "survivors": 0}''',
    '''    state = {"kind": 0, "r0": 0, "pairs": 0, "gpu_s": 0.0, "fam": {}, "hits": [], "survivors": 0, "plant_hits": []}''')
rep('''            kern((gx, gy), (TPB,), [''', '''            kk = kern
            if kmut is not None and (kmut_where["kinds"] is None or name in kmut_where["kinds"]) and \\
                    (kmut_where["r0"] is None or r0 == kmut_where["r0"]):
                kk = kmut
            kk((gx, gy), (TPB,), [''')
rep('''(ctypes.c_uint, Qs[2]), (ctypes.c_uint, Qs[3]), cnt, out, (ctypes.c_ulonglong, CAP)])''',
    '''(ctypes.c_uint, Qs[2]), (ctypes.c_uint, Qs[3]), cnt, out, (ctypes.c_ulonglong, CAPX)])''')
rep('''                if c[0] > CAP:
                    raise RuntimeError(f"survivor overflow {c[0]} > {CAP} at {name} r0={r0}")''', '''                if c[0] > CAPX:
                    raise RuntimeError(f"survivor overflow {c[0]} > {CAPX} at {name} r0={r0}")''')
rep('''                    if Z in vals:
                        hits.append([name, i, j, list(X), list(Y), list(Z)])''', '''                    if Z in vals:
                        hits.append([name, i, j, list(X), list(Y), list(Z)])
                    elif Z in plantZ:
                        state["plant_hits"].append([name, i, j])''')
rep('''    json.dump(summary, open(args.out + ".json", "w"))''', '''    if args.plant:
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
    json.dump(summary, open(args.out + ".json", "w"))''')
rep('"""GPU pair search:', '"""checks4 COPY of search7.py with --plant/--seed/--kmutant/--cap added (2026-12-15, lane gpuchk).\nGPU pair search:')
open(os.path.join(HERE, "search7_plant.py"), "w", encoding="utf-8").write(s)
print("wrote search7_plant.py")
