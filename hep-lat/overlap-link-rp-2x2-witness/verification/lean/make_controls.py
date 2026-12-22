"""Writes Controls.lean: certificates that are wrong in one way each. Lean proves that the named part of the check says no to each, and that
the other parts say yes, so no part is implied by the other four. usage: make_controls.py OUT.lean"""
import sys
import numpy as np
from mpmath import mpc, mpf, matrix, eye, nint
from make_points import X, Z, inverse_root, parts

k = 5; M = X(0, 0, mpc(*Z[k]) / 2**69); H = M.H * M; Q = inverse_root(H); good = parts(M, Q)
w, B = np.linalg.eigh(np.array(H.tolist(), complex)); v = matrix(B[:, 7:8].tolist())
for _ in range(6): v = (H - mpf(w[7]) * eye(16))**-1 * v; v = v / (v.H * v)[0].real**mpf(0.5)                    # one eigenvector of X†X, to 50 digits
flip = Q - 2 * (v.H * Q * v)[0].real * (v * v.H)                                                                  # the root with that eigenvalue negative
cases = {"good": (good, "")}
q, l, u, t = [list(x) for x in good]; q[3] += 1 << (80 * 11); cases["herm"] = ((q, l, u, t), "herm")              # one entry of Q by one unit of 2^-60
cases["mid"] = (parts(M, (flip + flip.H) / 2), "mid")                                                             # another inverse root of X†X: one eigenvalue negative
cases["gram"] = (parts(M, Q * (1 + mpf(10)**-16)), "gram")                                                        # Q too large by 1e-16 of itself
q, l, u, t = [list(x) for x in good]; l[9] += 1 << (80 * 4 + 8); cases["lu"] = ((q, l, u, t), "lu")               # one entry of L by 2^-52
cases["diag"] = ((good[0], good[1], good[2], [good[3][0] + 8, good[3][1]]), "diag")                               # the determinant by 2^-57
f = lambda v: "[" + ", ".join(hex(x) for x in v) + "]"; out = "import Twist\n\nnamespace Witness\n\n"
for name, ((q, l, u, t), bad) in cases.items():
    out += f"def {name}C : Cert := ⟨{f(q)},\n  {f(l)},\n  {f(u)}, ⟨{t[0]}, {t[1]}⟩⟩\ndef {name}V := applyX (mark 0 0) (zs {k}) {name}C.Q\n"
    v = [str(p != bad).lower() for p in ("herm", "mid", "gram", "lu", "diag")]
    out += (f"theorem {name}_parts : (herm {name}C.Q, mid {name}C.Q, gram {name}V, lu {name}V {name}C.L {name}C.U, diag {name}C.L {name}C.U {name}C.t)"
            f" = ({', '.join(v)}) := by decide +kernel\n\n")
out += "/- The right certificate at the next angle, at the one before, and for the other pairs. -/\n"
for n, (i, j, a) in enumerate(((0, 0, k + 1), (0, 0, k - 1), (0, 1, k), (1, 0, k), (1, 1, k))):
    out += f"theorem other{n} : check {i} {j} (zs {a}) goodC = false := by decide +kernel\n"
open(sys.argv[1], "w", encoding="utf8", newline="\n").write(out + "\nend Witness\n")
