"""
64 random starts at the published fluxes (2/3, 2/3, 79966): which stationary points are reached?
"""
import numpy as np
from scipy.optimize import root
import potential as vref

vref._S_GRID = np.linspace(-10.5, 11.5, 110)
vref._DS = vref._S_GRID[1] - vref._S_GRID[0]
vref._T_UNIT = np.exp(vref._S_GRID)
vref._K_HALF = np.arange(-8, 9, dtype=np.float64) + 0.5
vref._M_INT = np.arange(-8, 9, dtype=np.float64)
vref._M_SIGN = np.where((np.arange(-8, 9) % 2) == 0, 1.0, -1.0)

L0 = np.array([1.68236e6, 8276.37, 185.307, 122.617, 1243.52, 93.2368, 196.492])
y_ref = np.r_[np.log(L0), 8.83e-8, 9.95e-6, -6.04e-4]

def run_multistart(n1, n2, g_eff, y_center, n_starts=64, seed=2026):
    def res(y):
        if np.any(y[:7] < -2.0) or np.any(y[:7] > 22.0) or (y[4] - y[5] > 6.0) or (y[5] - y[4] > 6.0) or np.any(np.abs(y[7:]) > 2.0):
            return np.full(10, 1e6)
        V4, gV, info = vref.V_ref_and_grad(y, n1, n2, g_eff)
        return gV / (info['pref'] * info['D'])

    rng = np.random.default_rng(seed)
    found = []
    n_conv = 0
    for i in range(n_starts):
        y0 = y_center + np.r_[rng.normal(0.0, 0.8, size=7), rng.normal(0.0, 0.03, size=3)]
        sol = root(res, y0, method='hybr', tol=1e-12, options={'maxfev': 200})
        if np.all(np.isfinite(sol.x)) and np.all(sol.x[:7] > -1.0) and np.all(sol.x[:7] < 21.0) and abs(sol.x[4]-sol.x[5]) < 5.5:
            V4, gV, info = vref.V_ref_and_grad(sol.x, n1, n2, g_eff)
            err = float(np.max(np.abs(gV)) / (info['pref'] * info['D']))
            if err < 1e-8:
                n_conv += 1
                H, _, _ = vref.compute_hessian(sol.x, n1, n2, g_eff)
                ev = np.linalg.eigvalsh(H)
                is_min = bool(ev[0] > 0)
                dup = any(np.max(np.abs(sol.x - yf)) < 1e-3 for (_, yf, _) in found)
                if not dup:
                    found.append((V4, sol.x.copy(), is_min))
    print(f"{n_starts} random starts at ({n1:.3f}, {n2:.3f}, {g_eff:+.0f}): {n_conv} converged, {len(found)} distinct stationary points:")
    for k, (vf, yf, is_min) in enumerate(found):
        print(f"  #{k+1}: V/M4^4 = {vf:+.6e}, is_min={is_min}, L={np.round(np.exp(yf[:7]), 2)}, dw={yf[9]:+.4e}")

run_multistart(2.0/3.0, 2.0/3.0, 79966.0, y_ref, n_starts=64, seed=2026)
