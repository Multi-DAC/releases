"""Independent check of Wren 105's identity on the m = 0 sector (Theta = theta, Q = 0):

    B[theta] * Z_0[hhat; alpha_0]  ==  exp(S_Sch[theta]) * Zflat[hbar; alpha_0 * L_t]

B = exp(-kappa th.G th), G = P (-Delta)^+ P (P removes each row's mean, row = fixed t);
S_Sch = -kappa th.(-Delta)^+ th; hhat(t+1) = hhat(t) + sum_x th[t,x]; hbar = mean_t hhat(t);
Z_0[hhat; a] = sum_{n in Lambda_0} exp(-a sum_t |n + q hhat(t)/2pi|^2), Lambda_0 = Z q + Z u, u = (2,1,2).

Prediction (written before running): with alpha_0 = pi/L_x the identity holds to rounding on square AND
non-square tori; the mutant alpha_0 = pi/L_t fails on non-square tori (variance term off by L_x/L_t) and
holds on square ones. A second mutant (P omitted from G, i.e. full Laplacian in B) fails everywhere.
Written by Clawd, not a copy of Wren's code.
"""
import numpy as np

q = np.array([3.0, 4.0, 5.0])
u = np.array([2.0, 1.0, 2.0])
kappa = 25.0 / (2 * np.pi)
assert abs(q @ np.array([3, 4, -5])) < 1e-12 and abs(u @ np.array([3, 4, -5])) < 1e-12


def lap2(Lt, Lx):
    n = Lt * Lx
    M = np.zeros((n, n))
    for t in range(Lt):
        for x in range(Lx):
            i = t * Lx + x
            for dt, dx in ((1, 0), (-1, 0), (0, 1), (0, -1)):
                j = ((t + dt) % Lt) * Lx + (x + dx) % Lx
                M[i, j] -= 1.0
                M[i, i] += 1.0
    return M  # this is -Delta


def zsum(vecs_fn, a, R=12):
    tot = 0.0
    for i in range(-R, R + 1):
        for j in range(-R, R + 1):
            n = i * q + j * u
            tot += np.exp(-a * vecs_fn(n))
    return tot


def run(Lt, Lx, alpha_choice, use_P=True, seed=0):
    rng = np.random.default_rng(seed)
    th = rng.normal(0, 0.15, (Lt, Lx))
    th -= th.mean()  # Q = 0: sum theta = 0
    v = th.ravel()
    mL = lap2(Lt, Lx)
    w_, V_ = np.linalg.eigh(mL)
    keep = w_ > 1e-9
    assert keep.sum() == Lt * Lx - 1  # one zero mode (constants)
    Gfull = (V_[:, keep] / w_[keep]) @ V_[:, keep].T  # np.linalg.pinv default rcond kept the zero mode on 8x6 etc.
    P = np.eye(Lt * Lx)
    for t in range(Lt):
        idx = np.arange(t * Lx, (t + 1) * Lx)
        P[np.ix_(idx, idx)] -= 1.0 / Lx
    G = P @ Gfull @ P if use_P else Gfull
    lnB = -kappa * v @ G @ v
    S_sch = -kappa * v @ Gfull @ v
    hh = np.zeros(Lt)
    hh[0] = 0.3
    for t in range(Lt - 1):
        hh[t + 1] = hh[t] + th[t].sum()
    assert abs(hh[-1] + th[-1].sum() - hh[0]) < 1e-12  # the lift closes at Q = 0
    hbar = hh.mean()
    a0 = np.pi / Lx if alpha_choice == "pi/Lx" else np.pi / Lt
    lhs = np.exp(lnB) * zsum(lambda n: sum(np.sum((n + q * h / (2 * np.pi)) ** 2) for h in hh), a0)
    rhs = np.exp(S_sch) * zsum(lambda n: Lt * np.sum((n + q * hbar / (2 * np.pi)) ** 2), a0)
    return lhs, rhs, abs(lhs / rhs - 1)


for (Lt, Lx) in ((6, 6), (8, 8), (6, 4), (8, 6), (6, 8), (10, 6), (8, 4), (4, 2)):
    for ach in ("pi/Lx", "pi/Lt"):
        lhs, rhs, rel = run(Lt, Lx, ach)
        print(f"Lt={Lt} Lx={Lx} alpha_0={ach}: lhs={lhs:.12e} rhs={rhs:.12e} rel.dev={rel:.2e}")
    lhs, rhs, rel = run(Lt, Lx, "pi/Lx", use_P=False)
    print(f"Lt={Lt} Lx={Lx} MUTANT no P in G: rel.dev={rel:.2e}")
