"""Planted-pair drawing and kernel mutants for checks4/search7_plant.py (2026-12-15, lane gpuchk).

Planted pairs are drawn from the search DOMAIN of search7.py (kinds PP, PN, PZ, ZZ; i <= j where tri), never family
pairs (Y = zX or X = zY, z in {w, w^2}) and never pairs whose sum is in P. Each record carries the strata tags under
which it was drawn plus properties computed from the pair itself (norms, wrap of each hash sum, omega-bearing).
"""
import math, random
import core7 as C

OMEGA_NOTE = "omega-bearing: value is not an associate of a rational integer (A != 0, B != 0, A != B)"


def is_omega(v):
    return v[0] != 0 and v[1] != 0 and v[0] != v[1]


def bisect_norm(seq, T):
    """first index with enorm(seq[idx]) >= T; seq is norm-sorted (Pos by norm, Zero by |A| so norm A^2 is monotone)."""
    lo, hi = 0, len(seq)
    while lo < hi:
        mid = (lo + hi) // 2
        if C.enorm(seq[mid]) < T:
            lo = mid + 1
        else:
            hi = mid
    return lo


def draw_plants(N, seed, pos, zero, vals, Qs, Rs, chunk, TPB):
    rng = random.Random(seed)
    nP, nZ = len(pos), len(zero)
    K = {"PP": (pos, lambda j: pos[j], nP, True), "PN": (pos, lambda j: C.conj(pos[j]), nP, True),
         "PZ": (pos, lambda j: zero[j], nZ, False), "ZZ": (zero, lambda j: zero[j], nZ, True)}
    plants = {}
    rej = {"family": 0, "sum_in_P": 0, "invalid_index": 0}

    def add(kind, i, j, tag, need=None):
        rows, col, nC, tri = K[kind]
        if not (0 <= i < len(rows) and 0 <= j < nC) or (tri and i > j):
            rej["invalid_index"] += 1
            return False
        key = (kind, i, j)
        if key in plants:
            if tag not in plants[key]["tags"]:
                plants[key]["tags"].append(tag)
            return True
        X = rows[i]; Y = col(j)
        if Y in (C.emul(C.W, X), C.emul(C.W2, X)) or X in (C.emul(C.W, Y), C.emul(C.W2, Y)):
            rej["family"] += 1
            return False
        Z = (X[0] + Y[0], X[1] + Y[1])
        if Z in vals:
            rej["sum_in_P"] += 1
            return False
        hx = [(X[0] + X[1] * R) % Q for Q, R in zip(Qs, Rs)]
        hy = [(Y[0] + Y[1] * R) % Q for Q, R in zip(Qs, Rs)]
        wrap = [a + b >= Q for a, b, Q in zip(hx, hy, Qs)]
        if need == "wrap4" and not all(wrap):
            return False
        nx, ny = C.enorm(X), C.enorm(Y)
        plants[key] = {"X": list(X), "Y": list(Y), "Z": list(Z), "tags": [tag], "logNX": math.log2(nx),
                       "logNY": math.log2(ny), "wrap": wrap, "omega": is_omega(X) and is_omega(Y),
                       "unit": nx == 1 or ny == 1}
        return True

    def rand_in(kind, ilo, ihi, jlo, jhi, tag, tries=60, need=None):
        rows, col, nC, tri = K[kind]
        ihi = min(ihi, len(rows)); jhi = min(jhi, nC)
        for _ in range(tries):
            if ilo >= ihi:
                return False
            i = rng.randrange(ilo, ihi)
            lo = max(jlo, i) if tri else jlo
            if lo >= jhi:
                continue
            j = rng.randrange(lo, jhi)
            if add(kind, i, j, tag, need):
                return True
        return False

    # 1-2. every row chunk of every kind: one random pair, and one pair in the LAST column tile of that chunk's launch
    for kind, (rows, col, nC, tri) in K.items():
        for r0 in range(0, len(rows), chunk):
            r1 = min(len(rows), r0 + chunk)
            c0 = r0 if tri else 0
            if c0 >= nC:
                continue
            rand_in(kind, r0, r1, c0, nC, "rowchunk")
            gx = (nC - c0 + TPB - 1) // TPB
            t = c0 + (gx - 1) * TPB
            rand_in(kind, r0, r1, t, nC, "lastcoltile")
    # 3. grid of row band x column band
    for kind, nb in (("PP", (32, 32)), ("PN", (32, 32)), ("PZ", (32, 16)), ("ZZ", (8, 8))):
        rows, col, nC, tri = K[kind]
        nR = len(rows)
        for a in range(nb[0]):
            for c in range(nb[1]):
                rand_in(kind, a * nR // nb[0], (a + 1) * nR // nb[0], c * nC // nb[1], (c + 1) * nC // nb[1], "grid")
    # 4. far off the diagonal: norm ratio > 2^60, the big side above 2^100
    for kind, cnt in (("PP", 400), ("PN", 400), ("PZ", 300), ("ZZ", 200)):
        rows, col, nC, tri = K[kind]
        cseq = pos if kind in ("PP", "PN") else zero
        ihi = bisect_norm(rows, 1 << 86)
        got = 0
        for _ in range(cnt * 20):
            if got >= cnt:
                break
            i = rng.randrange(0, ihi)
            jlo = bisect_norm(cseq, max(C.enorm(rows[i]) * (1 << 60) + 1, 1 << 100))
            if rand_in(kind, i, i + 1, jlo, nC, "far", tries=3):
                got += 1
    # PZ the other way round: X in Pos huge, Y in Zero tiny
    rows, col, nC, tri = K["PZ"]
    jhi = bisect_norm(zero, 1 << 86)
    got = 0
    for _ in range(6000):
        if got >= 300:
            break
        j = rng.randrange(0, jhi)
        ilo = bisect_norm(pos, max(C.enorm(zero[j]) * (1 << 60) + 1, 1 << 100))
        if ilo < nP and add("PZ", rng.randrange(ilo, nP), j, "far"):
            got += 1
    # 5. high norm: both norms > 2^110
    for kind, cnt in (("PP", 400), ("PN", 400), ("PZ", 400), ("ZZ", 200)):
        rows, col, nC, tri = K[kind]
        cseq = pos if kind in ("PP", "PN") else zero
        ilo = bisect_norm(rows, (1 << 110) + 1); jlo = bisect_norm(cseq, (1 << 110) + 1)
        for _ in range(cnt):
            rand_in(kind, ilo, len(rows), jlo, nC, "high")
    # 6. unit rows
    for kind in K:
        rows, col, nC, tri = K[kind]
        nu = bisect_norm(rows, 2)
        for _ in range(40):
            rand_in(kind, 0, nu, 0, nC, "unit")
    # 7. edges and the diagonal
    for kind, (rows, col, nC, tri) in K.items():
        nR = len(rows)
        for i, j in ((0, 0), (0, 1), (0, nC - 1), (nR - 1, nC - 1), (nR - 2, nC - 1), (nR - 1, 0), (nR // 2, nC - 1)):
            add(kind, i, j, "edge")
        if tri:
            for _ in range(150):
                i = rng.randrange(0, nR)
                add(kind, i, i, "diag")
    # 8. all four hash sums wrap
    got = 0
    for _ in range(40000):
        if got >= 400:
            break
        kind = rng.choice(["PP", "PN", "PN", "PP", "PZ", "ZZ"])
        rows, col, nC, tri = K[kind]
        if rand_in(kind, 0, len(rows), 0, nC, "wrap4", tries=1, need="wrap4"):
            got += 1
    # 9. random fill to N
    while len(plants) < N:
        kind = rng.choices(["PP", "PN", "PZ", "ZZ"], weights=[45, 45, 8, 2])[0]
        rows, col, nC, tri = K[kind]
        rand_in(kind, 0, len(rows), 0, nC, "random")

    # stats, computed from the records
    from collections import Counter
    tags = Counter(t for r in plants.values() for t in r["tags"])
    kinds = Counter(k[0] for k in plants)
    cover = {}
    for kind, (rows, col, nC, tri) in K.items():
        chunks = {k[1] // chunk for k in plants if k[0] == kind}
        nchunks = sum(1 for r0 in range(0, len(rows), chunk) if (r0 if tri else 0) < nC)
        bands = {k[2] * 64 // nC for k in plants if k[0] == kind}
        last = sum(1 for k in plants if k[0] == kind and
                   k[2] >= (k[1] // chunk * chunk if tri else 0) +
                   ((nC - (k[1] // chunk * chunk if tri else 0) + TPB - 1) // TPB - 1) * TPB)
        cover[kind] = {"row_chunks_hit": len(chunks), "row_chunks_total": nchunks, "col_bands64_hit": len(bands),
                       "pairs_in_last_col_tile_of_their_chunk": last}
    pr = list(plants.values())
    stats = {"n": len(plants), "seed": seed, "per_kind": dict(kinds), "per_tag": dict(tags), "rejected": rej,
             "far_ratio_gt_2^60": sum(abs(r["logNX"] - r["logNY"]) > 60 for r in pr),
             "far_ratio_gt_2^60_and_big_side_gt_2^80": sum(abs(r["logNX"] - r["logNY"]) > 60 and
                                                          max(r["logNX"], r["logNY"]) > 80 for r in pr),
             "both_norms_gt_2^110": sum(min(r["logNX"], r["logNY"]) > 110 for r in pr),
             "omega_bearing_both": sum(r["omega"] for r in pr), "omega_note": OMEGA_NOTE,
             "omega_both_and_high_gt_2^110": sum(r["omega"] and min(r["logNX"], r["logNY"]) > 110 for r in pr),
             "unit_term": sum(r["unit"] for r in pr),
             "wrap_k": [sum(r["wrap"][k] for r in pr) for k in range(4)],
             "wrap_all4": sum(all(r["wrap"]) for r in pr),
             "max_logN": max(max(r["logNX"], r["logNY"]) for r in pr), "coverage": cover}
    return plants, stats


def kernel_variant(src, name, chunk):
    """Returns (mutated kernel source, where-dict). Each mutant is one exact, asserted string replacement."""
    def rep(a, b):
        assert src.count(a) == 1, (name, a)
        return src.replace(a, b)
    if name == "droptile":
        # drop the far (last) column tile of ONE row chunk: PN chunk 1000
        s = rep("    if (j >= c1) return;\n", "    if (j >= c1) return;\n    if (blockIdx.x == gridDim.x - 1) return;\n")
        return s, {"kinds": ["PN"], "r0": 1000 * chunk, "desc": "PN row chunk 1000: blocks with blockIdx.x == gridDim.x-1 return"}
    if name == "rowoff":
        s = rep("s = RH[nRall + i] + CH[nCall + j];", "s = RH[nRall + i + (i > 4000000 ? 1 : 0)] + CH[nCall + j];")
        return s, {"kinds": None, "r0": None, "desc": "hash-2 row read at i+1 for i > 4,000,000, all kinds"}
    if name == "wrapadd":
        s = rep("if (s >= Q4) s -= Q4;", "if (s >= Q4) s = s - Q4 + 1;")
        return s, {"kinds": None, "r0": None, "desc": "hash-4 modular add off by one on wrap, all kinds"}
    raise ValueError(name)
