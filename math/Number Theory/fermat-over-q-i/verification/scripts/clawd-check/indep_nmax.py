"""Clawd's independent check (2026-12-15) of the gausssearch table: N_max = max N with N^p <= 2^192, and
E = #{nonzero a+bi : a^2+b^2 <= N_max}, written without the lane's code. Also the Z[omega] values at L = 186
(E counts nonzero a+b*omega with a^2-ab+b^2 <= N_max) for p = 17, 29, to match the released B' log."""
import sys


def nmax(p, L):
    n = int(2 ** (L / p)) + 2
    while n ** p > 2 ** L:
        n -= 1
    assert n ** p <= 2 ** L < (n + 1) ** p
    return n


def e_gauss(N):
    r = int(N ** 0.5) + 1
    return sum(1 for a in range(-r, r + 1) for b in range(-r, r + 1) if 0 < a * a + b * b <= N)


def e_eis(N):
    r = int((4 * N / 3) ** 0.5) + 2
    return sum(1 for a in range(-r, r + 1) for b in range(-r, r + 1) if 0 < a * a - a * b + b * b <= N)


primes = [p for p in range(13, 192) if all(p % d for d in range(2, int(p ** 0.5) + 1))]
for p in primes:
    n = nmax(p, 192)
    print(p, n, e_gauss(n) if n < 30000 else "skip")
for p in (17, 29):
    n = nmax(p, 186)
    print("eis", p, n, e_eis(n))
print("p=193:", nmax(193, 192))
