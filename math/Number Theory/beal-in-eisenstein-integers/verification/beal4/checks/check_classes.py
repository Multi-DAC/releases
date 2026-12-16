"""Refuter fix, 2026-12-15 (read at 11:43): the class-reduction premise was false for k >= 70 (k = 71 has no divisor
in any list). Restated: a non-unit z forces k <= 69 (N(z) >= 3, 3^70 > 2^110); every 4 <= k <= 69 has a divisor in
the list; a unit z makes W a unit, and every unit of Z[w] is a fifth power, so K = 5 applies with c (or G) a unit."""
import sys, os
sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
primes = [p for p in range(5, 68) if all(p % d for d in range(2, p))]
L55 = [3, 4] + primes
L44m = [4, 6, 9] + primes
L44p = [6, 9] + primes   # S6: 4 does not divide k (else W is a 4th power and the solution is in S5)
for name, L, ks in [("S4 {3,4}+p", L55, range(4, 70)), ("S5 {4,6,9}+p", L44m, range(4, 70)),
                    ("S6 {6,9}+p, 4 does not divide k", L44p, [k for k in range(4, 70) if k % 4])]:
    bad = [k for k in ks if not any(k % K == 0 for K in L)]
    print(name, "- k in [4, 69] without a divisor in the list:", bad)
print("3^69 < 2^110:", 3**69 < 2**110, "  3^70 > 2^110:", 3**70 > 2**110)
import beal_55 as b
U = [(1, 0), (0, 1), (-1, -1), (-1, 0), (0, -1), (1, 1)]
print("every unit is a fifth power:", sorted(set(b.epow(u, 5) for u in U)) == sorted(U))
import beal_44m as m
for K in (5, 7, 67):
    S = set(m.build_S(K, 1 << (110 // 2 + 4)))
    print(f"S5: S_{K} contains every unit (c = 1, a = 0):", all(u in S for u in U))
for K in (5, 7, 67):
    S = set(b.build_S(K, 24))
    print(f"S4: S_{K} contains every unit:", all(u in S for u in U))
