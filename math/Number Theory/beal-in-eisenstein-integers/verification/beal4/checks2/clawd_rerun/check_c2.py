"""Clawd 2026-12-15: check the S7 controls C1, C2 with my own Eisenstein arithmetic (w^2 = -1 - w), from the W and u
printed by gpu_ctl45 (not from its code). C2: x = lam^5 with N(lam) = 37, x^4 = u - W (sa = -1), W a 10th power,
u a 5th power, and gcd(x^4, W) non-trivial (so non-primitive, as a control must be)."""
from math import gcd

def mul(x, y):
    a, b = x; c, d = y
    return (a * c - b * d, a * d + b * c - b * d)

def pw(x, k):
    r = (1, 0)
    for _ in range(k):
        r = mul(r, x)
    return r

def N(x):
    a, b = x
    return a * a - a * b + b * b

W_print = (-3128970608872449, -5536844913443249)
u_print = (-5536844913443249, -2407874304570800)
w = (0, 1)
for lam in [(7, 3), (4, -3), (3, 7), (-3, 4)]:
    if N(lam) != 37:
        continue
    x = pw(lam, 5)
    W = pw(mul(w, pw(lam, 2)), 10)
    u = pw((-mul(w, pw(lam, 4))[0], -mul(w, pw(lam, 4))[1]), 5)
    if W == W_print and u == u_print:
        x4 = pw(x, 4)
        print("lam", lam, "N(lam)", N(lam))
        print("x^4 + W == u:", (x4[0] + W[0], x4[1] + W[1]) == u)
        print("N(W) = 37^20:", N(W) == 37 ** 20, " log2 N(W) = %.2f" % (N(W).bit_length() - 1 + 0.0))
        print("omega-bearing (some term has nonzero w-coordinate):", any(t[1] != 0 for t in (x4, W, u)))
        print("N(x^4), N(u) divisible by 37:", N(x4) % 37 == 0, N(u) % 37 == 0)
        break
else:
    print("NO lam reproduces the printed W, u")

# C1: 16^6 + 64^4 = 32^5 as x^4 = v^5 - W
print("C1 64^4 + 2^24 == 32^5:", 64 ** 4 + 2 ** 24 == 32 ** 5, " 16^6 == 2^24:", 16 ** 6 == 2 ** 24)
