"""Completeness of beal_44p.py --k1 enumeration: every pair (x, y) of nonzero elements with N(x) + N(y) < BA
(BA = 2 * 2^(LOGN/4)) has A = x^2 + i y^2 inside the box, so it must be among the engine's raw pairs (up to signs).
Usage: python -I raw_44p.py LOGN"""
import sys, json
LOGN = int(sys.argv[1]); BA = 2 * 2 ** (LOGN / 4)
nrm = lambda x: x[0]*x[0] - x[0]*x[1] + x[1]*x[1]
canon = lambda x: min(tuple(x), (-x[0], -x[1]))
key = lambda p: tuple(sorted([canon(p[0]), canon(p[1])]))
R = int(BA ** 0.5 * 1.3) + 3
E = [(a, b) for a in range(-R, R + 1) for b in range(-R, R + 1) if (a, b) != (0, 0) and nrm((a, b)) < BA]
need = {key((x, y)) for x in E for y in E if nrm(x) + nrm(y) < BA}
e = json.load(open(f'result_44p_N{LOGN}_k1.json'))
have = {key(p) for p in e['pairs']}
print(f"LOGN {LOGN}: pairs with N(x)+N(y) < BA: {len(need)}; engine raw {len(have)}; all present: {need <= have}; missing {sorted(need - have)[:5]}")
