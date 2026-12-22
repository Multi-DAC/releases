"""Standalone check of two rational bilinear forms on W_2 (two copies of the CHSH scenario), in exact integers.
Written from the definitions of the pair-sets paper (chsh-copies-pair-sets), section 1; imports nothing but the
Python standard library. Reads forms_n2.json (same folder, or the path given). In the output md is the middle pair set.

For each form (md, nb) and each control (md_above, nb_above) at its q = p/d it reports:
  S   whether D is symmetric;
  I   (i): K(1_e, 1_e) = PR_q(e1) PR_q(e2) for all 256 product events e = e1 x e2, PR_q(a, b | x, y) =
      (1 + q (-1)^(a + b + x y)) / 4, events e_r = {a_x = a, b_y = b} ;
  C   the same check against q + 1/d (it must report mismatches);
  NB  the number of unordered nb pairs (e != e', the same setting pair in both copies) and how many have
      K(1_e, 1_e') != 0 or K(1_e', 1_e) != 0 ;
  MD  the same for md pairs (a same-setting pair, (x, y) equal and (a, b) different, in at least one copy) ;
  P   K(1_S, 1_S) on each listed set S (the smallest value, and how many are <= 0).
The two controls must pass S, I and the zero pairs of their own pair set as well: what they fail is non-negativity,
and that is for exhaust_forms_n2.cpp, which evaluates every one of the 55,720,396,530 spanned sets.
Usage: python verify_forms_n2.py [forms_n2.json]
"""
import json
import os
import sys
from fractions import Fraction as Fr
from itertools import product

PATH = sys.argv[1] if len(sys.argv) > 1 else os.path.join(os.path.dirname(os.path.abspath(__file__)), "forms_n2.json")
PTS = [((k >> 3) & 1, (k >> 2) & 1, (k >> 1) & 1, k & 1) for k in range(16)]          # (a0, a1, b0, b1)
MON = [(sa, sb) for sa in (None, 0, 1) for sb in (None, 0, 1)]


def mval(m, p):
    sa, sb = m
    return (1 if sa is None else (-1) ** p[sa]) * (1 if sb is None else (-1) ** p[2 + sb])


M1 = [[mval(m, p) for m in MON] for p in PTS]                    # 16 x 9
EV1 = [(x, a, y, b) for x in (0, 1) for a in (0, 1) for y in (0, 1) for b in (0, 1)]


def in_ev(p, e):
    x, a, y, b = e
    return p[x] == a and p[2 + y] == b


def coeffs(S):
    """c[9 m1 + m2] = sum over (k1, k2) in S of m1(k1) m2(k2) ; S a set of indices 16 k1 + k2"""
    c = [0] * 81
    for t in S:
        k1, k2 = divmod(t, 16)
        for i in range(9):
            v1 = M1[k1][i]
            for j in range(9):
                c[9 * i + j] += v1 * M1[k2][j]
    return c


def prq(q, e):
    x, a, y, b = e
    return (1 + q * (-1) ** (a + b + x * y)) / 4


def main():
    data = json.load(open(PATH))
    events = list(product(EV1, EV1))
    evsets = [[16 * k1 + k2 for k1 in range(16) for k2 in range(16) if in_ev(PTS[k1], e1) and in_ev(PTS[k2], e2)]
              for (e1, e2) in events]
    evc = [coeffs(S) for S in evsets]
    good = True
    for name, F in list(data["forms"].items()) + list(data["controls"].items()):
        p, d = F["q"]
        q = Fr(p, d)
        den = int(F["den"])
        DI = [[int(x) for x in row] for row in F["DI"]]
        scale = 65536 * den
        sym = all(DI[i][j] == DI[j][i] for i in range(81) for j in range(81))
        Dc = [[sum(DI[i][j] * c[j] for j in range(81)) for i in range(81)] for c in evc]      # D c_e
        G = [[sum(a * b for a, b in zip(evc[i], Dc[j])) for j in range(256)] for i in range(256)]  # c_i^T D c_j
        bad_i = sum(1 for i, (e1, e2) in enumerate(events) if Fr(G[i][i], scale) != prq(q, e1) * prq(q, e2))
        q2 = q + Fr(1, d)
        bad_c = sum(1 for i, (e1, e2) in enumerate(events) if Fr(G[i][i], scale) != prq(q2, e1) * prq(q2, e2))
        nb_n = nb_bad = md_n = md_bad = 0
        for i in range(256):
            for j in range(i + 1, 256):
                (e1, e2), (f1, f2) = events[i], events[j]
                nz = G[i][j] != 0 or G[j][i] != 0
                if (e1[0], e1[2]) == (f1[0], f1[2]) and (e2[0], e2[2]) == (f2[0], f2[2]):
                    nb_n += 1
                    nb_bad += nz
                ss1 = (e1[0], e1[2]) == (f1[0], f1[2]) and (e1[1], e1[3]) != (f1[1], f1[3])
                ss2 = (e2[0], e2[2]) == (f2[0], f2[2]) and (e2[1], e2[3]) != (f2[1], f2[3])
                if ss1 or ss2:
                    md_n += 1
                    md_bad += nz
        vals = []
        for s in F.get("pool_sets", []):
            S = [t for t, ch in enumerate(s) if ch == "1"]
            c = coeffs(S)
            vals.append(Fr(sum(c[i] * sum(DI[i][j] * c[j] for j in range(81)) for i in range(81)), scale))
        print("%s form, q = %d/%d (CHSH 4q = %s = %.9f):" % (name, p, d, 4 * q, float(4 * q)))
        print("  S symmetric: %s" % sym)
        print("  I (i) mismatches over 256 events: %d" % bad_i)
        print("  C (i) against q + 1/d: mismatches %d (must be > 0)" % bad_c)
        print("  NB nb pairs %d, nonzero %d" % (nb_n, nb_bad))
        print("  MD md pairs %d, nonzero %d" % (md_n, md_bad))
        if vals:
            print("  P listed sets %d: smallest K(1_S, 1_S) = %s = %.6e ; <= 0: %d"
                  % (len(vals), min(vals), float(min(vals)), sum(1 for v in vals if v <= 0)))
        ok = (sym and bad_i == 0 and bad_c > 0 and nb_n == 1920 and md_n == 11136 and nb_bad == 0
              and (md_bad == 0) == name.startswith("md") and all(v > 0 for v in vals))
        good &= ok
        print("  AS REQUIRED: %s" % ok)
    print("ALL AS REQUIRED: %s" % good)


if __name__ == "__main__":
    main()
