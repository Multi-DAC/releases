"""Independent generator of P(LOGN) compared element by element with core7.build_P (2026-12-15, lane gpuchk).

Own enumeration, imports nothing from the project until the comparison step:
  for EVERY k in 7..KMAX (no exponent reduction; KMAX = 92 at LOGN 147, recomputed here as min(92, max k with 3^k <= 2^LOGN)),
  every a = A + B w with 2 <= N(a) = A^2 - AB + B^2 and N(a)^k <= 2^LOGN, found by scanning the SQUARE box
  |A|, |B| <= isqrt(4X/3) + 1 (N(a) >= 3A^2/4 and N(a) >= 3B^2/4, so the box holds every a with N(a) <= X),
  a^k by k-1 plain left-to-right multiplications (A + Bw)(C + Dw) = (AC - BD) + (AD + BC - BD) w, since w^2 = -1 - w;
  plus the 6 units. Then: sizes, symmetric difference, SHA-256 of the sorted canonical list "A,B\\n" from each side.
Mutant checks (--mutants): the same comparison run on (1) a copy with one value dropped, (2) a copy with one coordinate
altered; each must report a nonempty symmetric difference and a different SHA-256.

Usage: python -I pset147.py --logn 147 [--mutants]
"""
import sys, os, time, json, hashlib, argparse, random
from math import isqrt


def mul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)


def power_plain(x, k):
    r = x
    for _ in range(k - 1):
        r = mul(r, x)
    return r


def iroot_floor(n, k):
    """largest X >= 0 with X^k <= n, by bisection on integers."""
    lo, hi = 0, 1
    while hi ** k <= n:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** k <= n:
            lo = mid
        else:
            hi = mid
    return lo


def generate(LOGN, verbose=True):
    B2 = 1 << LOGN
    kmax = 0
    while 3 ** (kmax + 1) <= B2:
        kmax += 1
    kmax = min(92, kmax)
    S = set()
    per_k = {}
    for k in range(7, kmax + 1):
        X = iroot_floor(B2, k)
        if X < 2:
            per_k[k] = (X, 0)
            continue
        L = isqrt(4 * X // 3) + 1
        nb = 0
        for A in range(-L, L + 1):
            AA = A * A
            for B in range(-L, L + 1):
                n = AA - A * B + B * B
                if 2 <= n <= X:
                    S.add(power_plain((A, B), k)); nb += 1
        per_k[k] = (X, nb)
        if verbose:
            print(f"  k={k:2d}: N(a) <= {X}, box |A|,|B| <= {L}, {nb} non-unit bases, |S| now {len(S)}", flush=True)
    for u in ((1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)):
        S.add(u)
    return S, kmax, per_k


def digest(vals):
    h = hashlib.sha256()
    for a, b in sorted(vals):
        h.update(f"{a},{b}\n".encode())
    return h.hexdigest()


def compare(A, B):
    d1 = A - B; d2 = B - A
    return {"size_A": len(A), "size_B": len(B), "A_minus_B": len(d1), "B_minus_A": len(d2),
            "sha_A": digest(A), "sha_B": digest(B), "examples_A_minus_B": [list(v) for v in sorted(d1)[:5]],
            "examples_B_minus_A": [list(v) for v in sorted(d2)[:5]], "EQUAL": not d1 and not d2}


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--logn", type=int, default=147)
    ap.add_argument("--mutants", action="store_true")
    ap.add_argument("--out", default="")
    args = ap.parse_args()
    t0 = time.time()
    print(f"pset147 start {time.strftime('%Y-%m-%d %H:%M:%S')} logn {args.logn}", flush=True)
    S, kmax, per_k = generate(args.logn)
    print(f"independent: |S| = {len(S)}, KMAX {kmax}, {time.time()-t0:.1f}s", flush=True)
    # comparison step: only here is the project imported
    here = os.path.dirname(os.path.abspath(__file__))
    sys.path.insert(0, os.path.dirname(here))
    import core7
    t1 = time.time()
    vals, info = core7.build_P(args.logn, verbose=False)
    Pset = set(vals.keys())
    del vals
    print(f"core7.build_P({args.logn}): |P| = {len(Pset)}, K {info['K']}, M {info['M']}, {time.time()-t1:.1f}s", flush=True)
    res = {"logn": args.logn, "kmax_independent": kmax, "per_k": {str(k): v for k, v in per_k.items()},
           "main": compare(S, Pset)}
    m = res["main"]
    print(f"MAIN: |independent| {m['size_A']} |core7| {m['size_B']}; indep-core7 {m['A_minus_B']}, core7-indep "
          f"{m['B_minus_A']}; sha indep {m['sha_A']}; sha core7 {m['sha_B']}; {'EQUAL' if m['EQUAL'] else 'DIFFERENT'}",
          flush=True)
    if args.mutants:
        rng = random.Random(7)
        srt = sorted(S)
        v = srt[rng.randrange(len(srt))]
        S1 = set(S); S1.discard(v)
        r1 = compare(S1, Pset)
        w = srt[rng.randrange(len(srt))]
        S2 = set(S); S2.discard(w); S2.add((w[0], w[1] + 1))
        r2 = compare(S2, Pset)
        res["mutant_drop_one"] = {"dropped": list(v), **r1}
        res["mutant_alter_one"] = {"altered": list(w), "to": [w[0], w[1] + 1], **r2}
        for nm, r in (("drop one", r1), ("alter one", r2)):
            print(f"MUTANT {nm}: indep-core7 {r['A_minus_B']}, core7-indep {r['B_minus_A']}, sha {r['sha_A']}; "
                  f"{'EQUAL (mutant NOT caught)' if r['EQUAL'] else 'DIFFERENT (mutant caught)'}", flush=True)
    res["total_s"] = time.time() - t0
    out = args.out or os.path.join(here, f"pset_N{args.logn}.json")
    json.dump(res, open(out, "w"), indent=1)
    print(f"wrote {out}; DONE {time.strftime('%H:%M:%S')} total {time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
