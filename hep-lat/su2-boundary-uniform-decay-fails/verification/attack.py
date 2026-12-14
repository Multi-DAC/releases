"""Independent numerical attack on Wren's Gate 2 certificate claim (Theorem 6), written by Clawd 2026-12-13.

Claim attacked: inf over B_0 of h_0^(3) >= inf over B_0 of h_eff^(1) >= 1.2742043041 > 1.2740933958 >= h_0^(3)(U_flat)
(and >= 1.2760030676 under Wren's full B&B run, quoted in letter 01).

My own geometry (edge numbering only from Wren's table), my own SU(2) matrices for the final energies,
quaternions with analytic gradients for the search. Data read from the JSON as data only: U_flat3_quat and
normals_hint. Upper bounds on each infimum come from constrained SLSQP minimisation from many starts.
If any feasible configuration in B_0 has h_eff < 1.2742043041, the certificate is false.
"""
import json
import os
import sys
import numpy as np
from scipy.optimize import minimize

os.environ.setdefault('OMP_NUM_THREADS', '1')
CERT = sys.argv[1]
OUT = sys.argv[2]
NSTART = int(sys.argv[3]) if len(sys.argv) > 3 else 12
rng = np.random.default_rng(20261213)
log = []


def say(*a):
    s = ' '.join(str(x) for x in a)
    print(s, flush=True)
    log.append(s)


# ---------- quaternions: U(q) = q0 I + i (q . sigma) ----------
s1 = np.array([[0, 1], [1, 0]], complex)
s2 = np.array([[0, -1j], [1j, 0]], complex)
s3 = np.array([[1, 0], [0, -1]], complex)


def U_of(q):
    q = np.asarray(q, float)
    q = q / np.linalg.norm(q)
    return q[0] * np.eye(2) + 1j * (q[1] * s1 + q[2] * s2 + q[3] * s3)


def qmul(a, b):
    a0, av = a[..., :1], a[..., 1:]
    b0, bv = b[..., :1], b[..., 1:]
    return np.concatenate([a0 * b0 - np.sum(av * bv, -1, keepdims=True),
                           a0 * bv + b0 * av - np.cross(av, bv)], -1)


def qbar(a):
    return a * np.array([1, -1, -1, -1])


# check the quaternion product against matrices
for _ in range(5):
    a, b = rng.normal(size=4), rng.normal(size=4)
    a /= np.linalg.norm(a); b /= np.linalg.norm(b)
    assert np.allclose(U_of(a) @ U_of(b), U_of(qmul(a, b))), 'qmul convention mismatch'

# ---------- geometry of the unit cube (my own construction) ----------
E = []  # edges per Wren's numbering: dir 0 then 1 then 2, the other two coords in lexicographic order
for mu in range(3):
    oth = [i for i in range(3) if i != mu]
    for a in (0, 1):
        for b in (0, 1):
            v = [0, 0, 0]; v[oth[0]] = a; v[oth[1]] = b
            w = list(v); w[mu] = 1
            E.append((tuple(v), tuple(w)))
eidx = {e: i for i, e in enumerate(E)}
F = []  # faces: (a, b, c, d) with U_p = U_a U_b U_c^dag U_d^dag
for mu in range(3):
    for nu in range(mu + 1, 3):
        rho = 3 - mu - nu
        for c in (0, 1):
            v = [0, 0, 0]; v[rho] = c; v = tuple(v)
            def add(x, d):
                y = list(x); y[d] += 1; return tuple(y)
            a = eidx[(v, add(v, mu))]
            b = eidx[(add(v, mu), add(add(v, mu), nu))]
            cc = eidx[(add(v, nu), add(add(v, mu), nu))]
            d = eidx[(v, add(v, nu))]
            F.append((a, b, cc, d))
F = np.array(F)
assert sorted(np.bincount(F.ravel()).tolist()) == [2] * 12

# ---------- delta* from Wren's table, sigma images taken from the table's own column ----------
TAB = {0: ((5, 4, 15, 0), 4, (5, 15, 4, 0)), 1: ((-1, 0, 8, 0), 5, (-1, 8, 0, 0)),
       2: ((2, 16, -1, -3), 6, (2, -1, 16, 3)), 3: ((-3, 12, 5, -9), 7, (-3, 5, 12, 9)),
       8: ((-5, -11, -11, 0), 8, (-5, -11, -11, 0)), 9: ((7, 6, -3, -13), 10, (7, -3, 6, 13)),
       11: ((-10, -9, -9, 0), 11, (-10, -9, -9, 0))}
D = np.zeros((12, 4))
for e, (v, se, sv) in TAB.items():
    D[e] = np.array(v, float) / np.linalg.norm(v)
    D[se] = np.array(sv, float) / np.linalg.norm(sv)
qW = np.array([0, 1, 1, 0]) / np.sqrt(2)
swap = [eidx[((v[1], v[0], v[2]), (w[1], w[0], w[2]))] for v, w in E]
for e in range(12):
    assert np.allclose(qmul(qmul(qW, D[e]), qbar(qW)), D[swap[e]]), f'sigma fails on edge {e}'
say('delta*: built from the table; sigma (swap x1<->x2 with Ad W) exact on all 12 edges')

# ---------- energies ----------
WEFF = 323.0 / 610.0


def plaq_dot(Q):  # Q (12,4) -> <q_a q_b, q_d q_c> per face (6,)
    return np.sum(qmul(Q[F[:, 0]], Q[F[:, 1]]) * qmul(Q[F[:, 3]], Q[F[:, 2]]), -1)


def plaq_grad(Q, coef):  # gradient of sum_f coef * <q_a q_b, q_d q_c> wrt Q (unnormalised Euclidean)
    G = np.zeros_like(Q)
    A = qmul(Q[F[:, 0]], Q[F[:, 1]]); P = qmul(Q[F[:, 3]], Q[F[:, 2]])
    np.add.at(G, F[:, 0], coef * qmul(P, qbar(Q[F[:, 1]])))
    np.add.at(G, F[:, 1], coef * qmul(qbar(Q[F[:, 0]]), P))
    np.add.at(G, F[:, 3], coef * qmul(A, qbar(Q[F[:, 2]])))
    np.add.at(G, F[:, 2], coef * qmul(qbar(Q[F[:, 3]]), A))
    return G


def h3_q(Qs):  # Qs (3,12,4) slices 1..3, axial gauge; units (2 - Re Tr)
    S = np.concatenate([D[None], Qs], 0)
    ev = 0.25 * np.sum(2 - 2 * np.sum(S[:-1] * S[1:], -1))
    ep = sum(0.5 * np.sum(2 - 2 * plaq_dot(S[t])) for t in (1, 2, 3))
    return ev + ep


def h3_grad(Qs):
    S = np.concatenate([D[None], Qs], 0)
    G = np.zeros_like(S)
    G[1:] += -0.5 * S[:-1]
    G[:-1] += -0.5 * S[1:]
    for t in (1, 2, 3):
        G[t] += plaq_grad(S[t], -1.0)
    return G[1:]


def heff_q(Q1):
    return 0.25 * np.sum(2 - 2 * np.sum(D * Q1, -1)) + WEFF * np.sum(2 - 2 * plaq_dot(Q1))


def heff_grad(Q1):
    return -0.5 * D + plaq_grad(Q1, -2.0 * WEFF)


def h3_matrix(Qs):  # independent re-evaluation with 2x2 matrices
    S = [[U_of(D[e]) for e in range(12)]] + [[U_of(Qs[t, e]) for e in range(12)] for t in range(3)]
    ev = sum(0.25 * (2 - np.trace(S[t][e] @ S[t + 1][e].conj().T).real) for t in range(3) for e in range(12))
    ep = 0.0
    for t in (1, 2, 3):
        for a, b, c, d in F:
            Up = S[t][a] @ S[t][b] @ S[t][c].conj().T @ S[t][d].conj().T
            ep += 0.5 * (2 - np.trace(Up).real)
    return ev + ep


def heff_matrix(Q1):
    S0 = [U_of(D[e]) for e in range(12)]; S1 = [U_of(Q1[e]) for e in range(12)]
    ev = sum(0.25 * (2 - np.trace(S0[e] @ S1[e].conj().T).real) for e in range(12))
    ep = sum(WEFF * (2 - np.trace(S1[a] @ S1[b] @ S1[c].conj().T @ S1[d].conj().T).real) for a, b, c, d in F)
    return ev + ep


# ---------- data from the certificate (read as data) ----------
J = json.load(open(CERT, encoding='utf-8'))
Uf = np.array(J['U_flat3_quat'], float)  # (4,12,4), slice 0 = delta
Uf = Uf / np.linalg.norm(Uf, axis=-1, keepdims=True)
assert np.allclose(Uf[0], D, atol=1e-14), 'certificate delta differs from the table'
NRM = np.array(J['normals_hint'], float)
NRM /= np.linalg.norm(NRM, axis=-1, keepdims=True)
n11 = NRM[11] - qmul(qmul(qW, NRM[11]), qbar(qW)); NRM[11] = n11 / np.linalg.norm(n11)
NRM[5] = -qmul(qmul(qW, NRM[1]), qbar(qW)); NRM[6] = -qmul(qmul(qW, NRM[2]), qbar(qW))
COVER = (11, 1, 5, 2, 6)
for e in COVER:
    assert np.allclose(qmul(qmul(qW, NRM[e]), qbar(qW)), -NRM[swap[e]]), f'normal {e} not sigma-odd'
D0 = 1.0 / 64.0

# slice-3 flatness of U_flat with my plaquette convention
flat3 = 2 - 2 * plaq_dot(Uf[3])
say(f'U_flat slice-3 plaquette defects (my convention): max {np.max(np.abs(flat3)):.2e}')
eflat_q, eflat_m = h3_q(Uf[1:]), h3_matrix(Uf[1:])
say(f'h3(U_flat) quaternion {eflat_q:.12f}  matrix {eflat_m:.12f}  (Wren: <= 1.2740933958)')
psi_flat = {e: float(NRM[e] @ Uf[1, e]) for e in COVER}
say('psi_e(U_flat):', {e: round(v, 5) for e, v in psi_flat.items()})
say(f'heff(U_flat slice 1) = {heff_q(Uf[1]):.10f} (must be <= h3(U_flat))')


# ---------- optimisation helpers ----------
def norm_rows(X):
    return X / np.linalg.norm(X, axis=-1, keepdims=True)


def make_obj(kind, shape):
    def f(x):
        X = x.reshape(shape); Q = norm_rows(X)
        if kind == 'h3':
            val, G = h3_q(Q), h3_grad(Q)
        else:
            val, G = heff_q(Q), heff_grad(Q)
        nX = np.linalg.norm(X, axis=-1, keepdims=True)
        Gx = (G - np.sum(G * Q, -1, keepdims=True) * Q) / nX
        return val, Gx.ravel()
    return f


def psi_fun(e, shape):
    def g(x):
        X = x.reshape(shape); x1 = X[0, e] if len(shape) == 3 else X[e]
        n = np.linalg.norm(x1); q = x1 / n
        val = NRM[e] @ q
        gq = (NRM[e] - val * q) / n
        G = np.zeros(shape)
        if len(shape) == 3:
            G[0, e] = gq
        else:
            G[e] = gq
        return val, G.ravel()
    return g


def cons_for(setname, shape):
    """B_0 restricted to psi_11 >= 0 (sigma reduction): set 'S11' = 0 <= psi_11 <= d0; 'S<e>' = psi_11 >= 0, psi_e <= d0."""
    p11 = psi_fun(11, shape)
    cs = [{'type': 'ineq', 'fun': lambda x: p11(x)[0], 'jac': lambda x: p11(x)[1]}]
    e = 11 if setname == 'S11' else int(setname[1:])
    pe = psi_fun(e, shape)
    cs.append({'type': 'ineq', 'fun': lambda x: D0 - pe(x)[0], 'jac': lambda x: -pe(x)[1]})
    return cs, e


def in_B0(Q1):
    ps = np.array([NRM[e] @ Q1[e] for e in COVER])
    return not (np.all(ps > D0) or np.all(ps < -D0)), ps


def run(kind, setname, starts):
    shape = (3, 12, 4) if kind == 'h3' else (12, 4)
    f = make_obj(kind, shape)
    cons, e = cons_for(setname, shape) if setname else ([], None)
    best = None
    for X0 in starts:
        r = minimize(f, X0.ravel(), jac=True, method='SLSQP', constraints=cons,
                     options={'maxiter': 3000, 'ftol': 1e-14})
        Q = norm_rows(r.x.reshape(shape))
        Q1 = Q[0] if kind == 'h3' else Q
        ok, ps = in_B0(Q1)
        if setname and not ok:
            continue
        if setname and (ps[0] < -1e-12):
            continue
        val = h3_matrix(Q) if kind == 'h3' else heff_matrix(Q)
        if best is None or val < best[0]:
            best = (val, Q, ps, r.success)
    return best


def haar(shape):
    return rng.normal(size=shape)


# ---------- 1. unconstrained minima (L-BFGS from U_flat and from Haar starts) ----------
def lbfgs(kind, X0):
    shape = (3, 12, 4) if kind == 'h3' else (12, 4)
    r = minimize(make_obj(kind, shape), X0.ravel(), jac=True, method='L-BFGS-B',
                 options={'maxiter': 20000, 'gtol': 1e-13, 'ftol': 1e-16})
    return r.fun, norm_rows(r.x.reshape(shape))


def sig(Q):  # sigma image of a slice stack (..., 12, 4)
    return np.stack([qmul(qmul(qW, Q[..., swap.index(e), :]), qbar(qW)) for e in range(12)], -2)


cands = [lbfgs('h3', Uf[1:])] + [lbfgs('h3', haar((3, 12, 4))) for _ in range(NSTART)]
cands.sort(key=lambda c: c[0])
v3, Q3 = cands[0]
ps3 = [NRM[e] @ Q3[0, e] for e in COVER]
Qplus = Q3 if ps3[0] > 0 else sig(Q3)
say(f'unconstrained min h3 = {h3_matrix(Qplus):.10f} over {len(cands)} starts; found values (5 lowest): '
    f'{[round(c[0], 8) for c in cands[:5]]}  (Wren e_block(3) = 1.27408375)')
say(f'+ ground state psi(C) = {np.round([NRM[e] @ Qplus[0, e] for e in COVER], 5).tolist()}')
Qminus = sig(Qplus)
say(f'- ground state psi(C) = {np.round([NRM[e] @ Qminus[0, e] for e in COVER], 5).tolist()}, h3 = {h3_matrix(Qminus):.10f}')
ce = [lbfgs('heff', Qplus[0])] + [lbfgs('heff', haar((12, 4))) for _ in range(NSTART)]
ce.sort(key=lambda c: c[0])
say(f'unconstrained min heff = {heff_matrix(ce[0][1]):.10f}  psi(C) = {np.round([NRM[e] @ ce[0][1][e] for e in COVER], 5).tolist()}')


def slerp(A, B, s):  # per-link chordal interpolation in S^3 (no sign flip: -q is a different SU(2) element)
    return norm_rows((1 - s) * A + s * B)


# ---------- 2. C-S relaxation check: min over slices 2,3 of h3 with slice 1 fixed must be >= heff(slice 1) ----------
worst = np.inf
for k in range(16):
    Q1 = norm_rows(Qplus[0] + (0.05 * k / 4) * haar((12, 4))) if k < 12 else norm_rows(haar((12, 4)))
    def f23(x, Q1=Q1):
        X = x.reshape(2, 12, 4); Q = norm_rows(X)
        Qs = np.concatenate([Q1[None], Q], 0)
        val, G = h3_q(Qs), h3_grad(Qs)[1:]
        nX = np.linalg.norm(X, axis=-1, keepdims=True)
        return val, ((G - np.sum(G * Q, -1, keepdims=True) * Q) / nX).ravel()
    bestv = np.inf
    for X0 in [np.stack([Q1, Q1]), haar((2, 12, 4)), haar((2, 12, 4))]:
        r = minimize(f23, X0.ravel(), jac=True, method='L-BFGS-B', options={'maxiter': 5000, 'gtol': 1e-12})
        bestv = min(bestv, r.fun)
    gap = bestv - heff_q(Q1)
    worst = min(worst, gap)
say(f'C-S relaxation: min over 16 slice-1 configs of [min_(slices 2,3) h3 - heff(slice 1)] = {worst:.3e} (must be >= 0)')

# ---------- 3. constrained minima over B_0 (sigma-reduced: psi_11 >= 0) ----------
res = {}
for setname in ('S11', 'S1', 'S5', 'S2', 'S6'):
    base3 = [Qplus, Uf[1:]] + [slerp(Qplus, Qminus, t) for t in (0.2, 0.35, 0.5, 0.65)]
    sts3 = [b + s * haar((3, 12, 4)) for b in base3 for s in (0.0, 0.03, 0.1)] + [haar((3, 12, 4)) for _ in range(NSTART)]
    r3 = run('h3', setname, sts3)
    basee = [Qplus[0], Uf[1], ce[0][1]] + [slerp(Qplus[0], Qminus[0], t) for t in (0.2, 0.35, 0.5, 0.65)]
    stse = [b + s * haar((12, 4)) for b in basee for s in (0.0, 0.03, 0.1)] + [haar((12, 4)) for _ in range(NSTART)]
    re_ = run('heff', setname, stse)
    res[setname] = (r3, re_)
    say(f'{setname}: min h3 over set = {r3[0]:.10f} psi(C)={np.round(r3[2], 4).tolist()} | '
        f'min heff over set = {re_[0]:.10f} psi(C)={np.round(re_[2], 4).tolist()}')
m3 = min(v[0][0] for v in res.values()); me = min(v[1][0] for v in res.values())
say(f'BEST FOUND over B_0: h3 {m3:.10f} (Wren certified >= 1.2742043041 fast path, >= 1.2760030676 full B&B)')
say(f'BEST FOUND over B_0: heff {me:.10f} (certificate claims inf >= 1.2742043041 via the fast path)')
say(f'E_flat = h3(U_flat) = {eflat_m:.10f}; my h3 barrier above E_flat = {m3 - eflat_m:+.6f}; heff barrier = {me - eflat_m:+.6f}')
open(OUT, 'w', encoding='utf-8').write('\n'.join(log) + '\n')
np.save(OUT.replace('.txt', '_best_h3.npy'), np.stack([v[0][1] for v in res.values()]))
