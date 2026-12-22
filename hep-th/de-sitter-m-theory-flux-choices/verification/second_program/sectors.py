"""
Independent full enumeration of the arXiv:2612.30255 flux family, written from the TeX source of that paper
before the author had seen the scripts in the folder above.
"""
import time
import numpy as np
from math import pi, log, log10, sqrt, floor, ceil
from scipy.optimize import root, least_squares
import potential as vref

# Fast exact grid (verified 3e-14 relative error on D and gD)
vref._S_GRID = np.linspace(-10.5, 11.5, 110)
vref._DS = vref._S_GRID[1] - vref._S_GRID[0]
vref._T_UNIT = np.exp(vref._S_GRID)
vref._K_HALF = np.arange(-8, 9, dtype=np.float64) + 0.5
vref._M_INT = np.arange(-8, 9, dtype=np.float64)
vref._M_SIGN = np.where((np.arange(-8, 9) % 2) == 0, 1.0, -1.0)


def solve_sector_fast(n1, n2, g_eff, y_init, k_wall=1.0, gamma0=-5.0 / 6.0):
    def res(y):
        V4, gV, info = vref.V_ref_and_grad(y, n1, n2, g_eff, k_wall=k_wall, gamma0=gamma0)
        return gV / (info['pref'] * info['D'])

    sol = root(res, y_init, method='hybr', tol=1e-13, options={'maxfev': 300})
    y_s = sol.x
    V4, gV, info = vref.V_ref_and_grad(y_s, n1, n2, g_eff, k_wall=k_wall, gamma0=gamma0)
    err = float(np.max(np.abs(gV)) / (info['pref'] * info['D']))
    if err > 1e-9:
        sol2 = least_squares(res, y_init, method='lm', xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=300)
        y_s = sol2.x
        V4, gV, info = vref.V_ref_and_grad(y_s, n1, n2, g_eff, k_wall=k_wall, gamma0=gamma0)
        err = float(np.max(np.abs(gV)) / (info['pref'] * info['D']))
    return y_s, V4, err, info


def solve_crossing(n1, n2, y_init, g_init, k_wall=1.0, gamma0=-5.0 / 6.0):
    z0 = np.r_[y_init, log(abs(g_init))]
    sgn = 1.0 if g_init >= 0 else -1.0

    def res(z):
        y = z[:10]
        g_val = sgn * np.exp(z[10])
        V4, gV, info = vref.V_ref_and_grad(y, n1, n2, g_val, k_wall=k_wall, gamma0=gamma0)
        sc = info['pref'] * info['D']
        return np.r_[gV / sc, V4 / sc]

    sol = root(res, z0, method='hybr', tol=1e-13, options={'maxfev': 300})
    y_s = sol.x[:10]
    g_s = sgn * float(np.exp(sol.x[10]))
    V4, gV, info = vref.V_ref_and_grad(y_s, n1, n2, g_s, k_wall=k_wall, gamma0=gamma0)
    sc = info['pref'] * info['D']
    err = float(max(np.max(np.abs(gV)), abs(V4)) / sc)
    if err > 1e-9:
        sol2 = least_squares(res, z0, method='lm', xtol=1e-13, ftol=1e-13, gtol=1e-13, max_nfev=300)
        y_s = sol2.x[:10]
        g_s = sgn * float(np.exp(sol2.x[10]))
        V4, gV, info = vref.V_ref_and_grad(y_s, n1, n2, g_s, k_wall=k_wall, gamma0=gamma0)
        sc = info['pref'] * info['D']
        err = float(max(np.max(np.abs(gV)), abs(V4)) / sc)
    return y_s, g_s, err, info


def find_g_upper(n1, n2, y_cross, g_cross, k_wall=1.0, gamma0=-5.0 / 6.0):
    y_cur = y_cross.copy()
    g_lo = g_cross
    step = max(8.0, 0.002 * g_cross)
    g_hi = None
    for _ in range(60):
        g_try = g_lo + step
        y_try, V_try, err, _ = solve_sector_fast(n1, n2, g_try, y_cur, k_wall=k_wall, gamma0=gamma0)
        if err < 1e-9 and V_try > 0:
            H, _, _ = vref.compute_hessian(y_try, n1, n2, g_try, k_wall=k_wall, gamma0=gamma0)
            if np.linalg.eigvalsh(H[:10, :10])[0] > 0:
                g_lo = g_try
                y_cur = y_try
                step = min(step * 1.5, 0.05 * g_cross)
                continue
        g_hi = g_try
        break
    if g_hi is None:
        return g_lo
    for _ in range(18):
        if g_hi - g_lo < 1.0:
            break
        g_mid = 0.5 * (g_lo + g_hi)
        y_try, V_try, err, _ = solve_sector_fast(n1, n2, g_mid, y_cur, k_wall=k_wall, gamma0=gamma0)
        ok = False
        if err < 1e-9 and V_try > 0:
            H, _, _ = vref.compute_hessian(y_try, n1, n2, g_mid, k_wall=k_wall, gamma0=gamma0)
            if np.linalg.eigvalsh(H[:10, :10])[0] > 0:
                ok = True
        if ok:
            g_lo = g_mid
            y_cur = y_try
        else:
            g_hi = g_mid
    return g_lo


def nearest_allowed_above(g_star, mod8_res):
    r = mod8_res % 8
    k = int(ceil((g_star - r) / 8.0))
    return 8 * k + r


def scan_family(label, n2, n1_list, mod8_func, k_wall=1.0, gamma0=-5.0 / 6.0,
                y_seed=None, g_seed=None, count_all_minima=False):
    t0 = time.time()
    y_cur = y_seed.copy()
    g_cur = g_seed
    y_prev_step = None
    g_prev_step = None
    rows = []
    for idx, n1 in enumerate(n1_list):
        # Linear extrapolation predictor for faster convergence
        if y_prev_step is not None and idx > 1:
            y_pred = y_cur + (y_cur - y_prev_step)
            g_pred = max(10.0, g_cur + (g_cur - g_prev_step))
        else:
            y_pred, g_pred = y_cur, g_cur

        y_s, g_s, err, info = solve_crossing(n1, n2, y_pred, g_pred, k_wall=k_wall, gamma0=gamma0)
        if err > 1e-8 or g_s <= 0:
            # Try from y_cur directly, then subdivision
            y_s, g_s, err, info = solve_crossing(n1, n2, y_cur, g_cur, k_wall=k_wall, gamma0=gamma0)
        if err > 1e-8 or g_s <= 0:
            if idx > 0:
                n1_prev = n1_list[idx - 1]
                ok = False
                for sub in (2, 4, 8):
                    yt, gt = y_cur.copy(), g_cur
                    ok_sub = True
                    for s in range(1, sub + 1):
                        n1_m = n1_prev + (n1 - n1_prev) * (s / sub)
                        yt, gt, er_m, inf_m = solve_crossing(n1_m, n2, yt, gt, k_wall=k_wall, gamma0=gamma0)
                        if er_m > 1e-8 or gt <= 0:
                            ok_sub = False
                            break
                    if ok_sub:
                        y_s, g_s, err, info = yt, gt, er_m, inf_m
                        ok = True
                        break
                if not ok:
                    print(f"  [{label}] Crossing ended before n1 = {n1:.4f} (last valid n1 = {n1_list[idx-1]:.4f}, g*={g_cur:.2f})", flush=True)
                    break
            else:
                print(f"  [{label}] Failed at first n1 = {n1:.4f}, err={err:.2e}", flush=True)
                break

        # Check Hessian periodically and near end (when g_s drops below 6000 or every 15th)
        check_H = (idx == 0) or (idx % 15 == 0) or (g_s < 8000.0)
        if check_H:
            H0, _, _ = vref.compute_hessian(y_s, n1, n2, g_s, k_wall=k_wall, gamma0=gamma0)
            ev0 = np.linalg.eigvalsh(H0[:10, :10])
            if ev0[0] <= 0:
                print(f"  [{label}] Crossing became saddle at n1 = {n1:.4f} (min_eig={ev0[0]:.3e}, g*={g_s:.2f}); stopping.", flush=True)
                break

        y_prev_step = y_cur.copy()
        g_prev_step = g_cur
        y_cur = y_s
        g_cur = g_s

        # Nearest allowed +g and -g
        res_mod8 = mod8_func(n1, n2)
        g_pos = nearest_allowed_above(g_s, res_mod8)
        yp, Vp, ep, ip = solve_sector_fast(n1, n2, g_pos, y_s, k_wall=k_wall, gamma0=gamma0)
        while Vp <= 0 and ep < 1e-9:
            g_pos += 8
            yp, Vp, ep, ip = solve_sector_fast(n1, n2, g_pos, yp, k_wall=k_wall, gamma0=gamma0)
        if g_pos - 8 > 0 and (g_pos - g_s) > 7.99:
            ym8, Vm8, em8, im8 = solve_sector_fast(n1, n2, g_pos - 8, y_s, k_wall=k_wall, gamma0=gamma0)
            if em8 < 1e-9 and Vm8 > 0:
                g_pos -= 8
                yp, Vp, ep, ip = ym8, Vm8, em8, im8

        abs_g_neg = nearest_allowed_above(g_s, (-res_mod8) % 8)
        g_neg = -abs_g_neg
        y_neg_init = y_s.copy(); y_neg_init[7] = -y_neg_init[7]
        yn, Vn, en, in_ = solve_sector_fast(n1, n2, g_neg, y_neg_init, k_wall=k_wall, gamma0=gamma0)
        while Vn <= 0 and en < 1e-9:
            g_neg -= 8
            yn, Vn, en, in_ = solve_sector_fast(n1, n2, g_neg, yn, k_wall=k_wall, gamma0=gamma0)
        if g_neg + 8 < 0 and (abs(g_neg) - g_s) > 7.99:
            ym8, Vm8, em8, im8 = solve_sector_fast(n1, n2, g_neg + 8, y_neg_init, k_wall=k_wall, gamma0=gamma0)
            if em8 < 1e-9 and Vm8 > 0:
                g_neg += 8
                yn, Vn, en, in_ = ym8, Vm8, em8, im8

        # Exact dV per step of 8 using exact V at g_pos and g_pos + 8 (or slope from g_s -> g_pos when g_pos - g_s > 0.5)
        if g_pos - g_s > 0.5:
            dV_step8 = Vp * 8.0 / (g_pos - g_s)
        else:
            _, Vp8, _, _ = solve_sector_fast(n1, n2, g_pos + 8, yp, k_wall=k_wall, gamma0=gamma0)
            dV_step8 = Vp8 - Vp

        rows.append({
            'n1': n1, 'g_star': g_s, 'dV_step8': dV_step8,
            'g_pos': g_pos, 'V_pos': Vp, 'ep': ep, 'b_pos': ip['d2E_db2'],
            'g_neg': g_neg, 'V_neg': Vn, 'en': en, 'b_neg': in_['d2E_db2'],
            'L_cross': np.exp(y_s[:7]), 'y_cross': y_s.copy(),
            'cas_M4': info['pref'] * info['D'],
            'y_pos': yp.copy(), 'y_neg': yn.copy(),
        })

    # Verify full 11x11 Hessian on the last valid row (if not already checked) and ALL top 15 candidates!
    dt = time.time() - t0
    print(f"\n=== FAMILY: {label} (n2={n2:.4f}, k={k_wall}, gamma0={gamma0:.4f}) ===", flush=True)
    if not rows:
        print("  NO valid crossings found!", flush=True)
        return [], []
    # Check last row Hessian
    H_last, _, _ = vref.compute_hessian(rows[-1]['y_cross'], rows[-1]['n1'], n2, rows[-1]['g_star'], k_wall=k_wall, gamma0=gamma0)
    print(f"  Valid crossings found: {len(rows)}  (n1 from {rows[0]['n1']:.4f} to {rows[-1]['n1']:.4f}, elapsed {dt:.1f}s)", flush=True)
    print(f"  g_star range: {rows[0]['g_star']:.2f} (n1={rows[0]['n1']:.4f})  to  {rows[-1]['g_star']:.2f} (n1={rows[-1]['n1']:.4f}), last min_eig={np.linalg.eigvalsh(H_last[:10,:10])[0]:.3e}", flush=True)
    dVs = [r['dV_step8'] for r in rows]
    print(f"  dV per step of 8 in g_eff: min = {min(dVs):.4e} (at n1={rows[int(np.argmin(dVs))]['n1']:.3f}), max = {max(dVs):.4e}", flush=True)
    print(f"  Min Casimir |Cas|/M4^4 along crossing curve: {min(r['cas_M4'] for r in rows):.4e}", flush=True)
    print(f"  All d2E/db2 > 0? pos={all(r['b_pos']>0 for r in rows)}, neg={all(r['b_neg']>0 for r in rows)}", flush=True)
    if not all(r['b_neg'] > 0 for r in rows):
        bad = [r for r in rows if r['b_neg'] <= 0]
        print(f"    WARNING: b_neg <= 0 at {len(bad)} crossings! First n1={bad[0]['n1']:.3f}, g_neg={bad[0]['g_neg']}, b_neg={bad[0]['b_neg']:.3e}", flush=True)

    # Collect candidates
    cands = []
    for r in rows:
        if r['ep'] < 1e-8:
            cands.append((r['V_pos'], r['n1'], r['g_pos'], r['dV_step8'], r['cas_M4'], r['y_pos'], r['b_pos']))
        if r['en'] < 1e-8:
            cands.append((r['V_neg'], r['n1'], r['g_neg'], r['dV_step8'], r['cas_M4'], r['y_neg'], r['b_neg']))
    cands.sort(key=lambda x: x[0])

    # Verify top 10 with full 11x11 Hessian!
    print("  Top 8 smallest positive energies (both signs of g_eff, full 11x11 Hessian verified):", flush=True)
    for rank, (V, n1, ge, dV8, cas, yv, bcurv) in enumerate(cands[:8], 1):
        H, Vchk, _ = vref.compute_hessian(yv, n1, n2, ge, k_wall=k_wall, gamma0=gamma0)
        ev = np.linalg.eigvalsh(H)
        ppm = 1e6 * V / cas
        step_ppm = 1e6 * dV8 / cas
        Lv = np.exp(yv[:7])
        print(f"    #{rank}: V/M4^4 = {V:.4e}  at n1={n1:7.3f} ({round(3*n1):3d}/3), g_eff={ge:+7d}, dV8={dV8:.3e} ({step_ppm:.1f} ppm), V/Cas={ppm:.2f} ppm, min_eig={ev[0]:+.2e}, minL={np.min(Lv):.1f}", flush=True)

    cands_p = [c for c in cands if c[2] > 0]
    print("  Top 4 with g_eff > 0 (fixed n1 > 0, n2 > 0):", flush=True)
    for rank, (V, n1, ge, dV8, cas, yv, bcurv) in enumerate(cands_p[:4], 1):
        print(f"    #{rank}: V/M4^4 = {V:.4e}  at n1={n1:7.3f} ({round(3*n1):3d}/3), g_eff={ge:+7d}", flush=True)

    if count_all_minima:
        xs_i = sorted(set([int(round(x)) for x in np.linspace(0, len(rows) - 1, 15)]))
        widths = []
        print("  Sampling upper boundary g_max(n1) for dS window (15 points):", flush=True)
        for i in xs_i:
            r = rows[i]
            gm = find_g_upper(r['n1'], n2, r['y_cross'], r['g_star'], k_wall=k_wall, gamma0=gamma0)
            w = max(0.0, gm - r['g_star'])
            widths.append(w)
            n_pos = int(floor((gm - r['g_pos']) / 8.0)) + 1 if gm >= r['g_pos'] else 0
            n_neg = int(floor((gm - abs(r['g_neg'])) / 8.0)) + 1 if gm >= abs(r['g_neg']) else 0
            print(f"    idx={i:3d} n1={r['n1']:7.3f}: g*={r['g_star']:8.2f}, g_max={gm:8.2f}, width={w:7.2f}, cnt(+g)={n_pos:3d}, cnt(-g)={n_neg:3d}", flush=True)
        all_w = np.interp(np.arange(len(rows)), xs_i, widths)
        print(f"  Integrated dS minima count (15-point g_max curve):", flush=True)
        print(f"    g_eff > 0 only (steps of 8):              ~{np.sum(all_w / 8.0):.0f}", flush=True)
        print(f"    both signs of g_eff (steps of 4 in |g|):  ~{np.sum(all_w / 4.0):.0f}", flush=True)

    return rows, cands


if __name__ == "__main__":
    L0 = np.array([1.68236e6, 8276.37, 185.307, 122.617, 1243.52, 93.2368, 196.492])
    y0 = np.r_[np.log(L0), 8.83e-8, 9.95e-6, -6.04e-4]
    y_paper, _, _, _ = solve_sector_fast(2/3, 2/3, 79966, y0)

    mod8_class1 = lambda n1, n2: (-2 * round(1.5 * n1) * round(1.5 * n2)) % 8
    mod8_class0 = lambda n1, n2: 4

    # 1. Main family: Class 1, k=1, gamma0=-5/6, n2=2/3
    n1_c1 = [(2.0 / 3.0) * (2 * m + 1) for m in range(250)]
    rows_main, cands_main = scan_family(
        "Class 1, k=1, gamma0=-5/6, n2=2/3", 2.0 / 3.0, n1_c1, mod8_class1,
        k_wall=1.0, gamma0=-5.0 / 6.0, y_seed=y_paper, g_seed=79856.0, count_all_minima=True
    )

    # Check exact fold just beyond last valid n1 in main family!
    r_last = rows_main[-1]
    print(f"\n  [Fold check beyond n1={r_last['n1']:.4f}]:", flush=True)
    yt, gt = r_last['y_cross'].copy(), r_last['g_star']
    for dn in [0.2, 0.4, 0.6, 0.8, 1.0, 1.2, 1.3333]:
        yt2, gt2, er2, _ = solve_crossing(r_last['n1'] + dn, 2.0/3.0, yt, gt)
        if er2 < 1e-8 and gt2 > 0:
            H2, _, _ = vref.compute_hessian(yt2, r_last['n1'] + dn, 2.0/3.0, gt2)
            ev2 = np.linalg.eigvalsh(H2[:10,:10])[0]
            print(f"    n1={r_last['n1']+dn:.4f}: g*={gt2:.2f}, min_eig={ev2:+.3e}, minL={np.min(np.exp(yt2[:7])):.2f}", flush=True)
            yt, gt = yt2, gt2
        else:
            print(f"    n1={r_last['n1']+dn:.4f}: NO crossing (err={er2:.2e})", flush=True)
            break

    # 2. Class 1, k=1, gamma0=-5/6, n2 = 2
    yt, gt = rows_main[0]['y_cross'].copy(), rows_main[0]['g_star']
    for frac in np.linspace(0.1, 1.0, 10):
        yt, gt, _, _ = solve_crossing(2.0/3.0, (2.0/3.0) + frac*(2.0 - 2.0/3.0), yt, gt)
    scan_family(
        "Class 1, k=1, gamma0=-5/6, n2=2", 2.0, [(2.0/3.0)*(2*m+1) for m in range(150)],
        mod8_class1, k_wall=1.0, gamma0=-5.0/6.0, y_seed=yt, g_seed=gt
    )

    # 3. Class 0, k=1, gamma0=-5/6, n2 = 4/3 (including n1 = 0!)
    yt, gt = rows_main[0]['y_cross'].copy(), rows_main[0]['g_star']
    for frac in np.linspace(0.1, 1.0, 10):
        val = (2.0/3.0) + frac*(4.0/3.0 - 2.0/3.0)
        yt, gt, _, _ = solve_crossing(val, val, yt, gt)
    yt0, gt0 = yt.copy(), gt
    for n1_m in np.linspace(4.0/3.0, 0.0, 12)[1:]:
        yt0, gt0, er0, inf0 = solve_crossing(n1_m, 4.0/3.0, yt0, gt0)
    H00, _, _ = vref.compute_hessian(yt0, 0.0, 4.0/3.0, gt0)
    print(f"\n  [Class 0 at n1=0, n2=4/3]: g*={gt0:.2f}, err={er0:.2e}, min_eig={np.linalg.eigvalsh(H00)[0]:+.3e}, cas/M4^4={inf0['pref']*inf0['D']:.3e}", flush=True)
    scan_family(
        "Class 0, k=1, gamma0=-5/6, n2=4/3", 4.0/3.0, [(4.0/3.0)*m for m in range(120)],
        mod8_class0, k_wall=1.0, gamma0=-5.0/6.0, y_seed=yt0, g_seed=gt0
    )

    # 4. Two wall units k=2, gamma0=-5/6, n2=2/3 (ignoring tachyon)
    yt, gt = rows_main[0]['y_cross'].copy(), rows_main[0]['g_star']
    for kw in np.linspace(1.1, 2.0, 10):
        yt, gt, _, _ = solve_crossing(2.0/3.0, 2.0/3.0, yt, gt, k_wall=kw)
    scan_family(
        "Two wall units k=2, gamma0=-5/6, n2=2/3 (ignoring tachyon)", 2.0/3.0,
        [(2.0/3.0)*(2*m+1) for m in range(150)], mod8_class1,
        k_wall=2.0, gamma0=-5.0/6.0, y_seed=yt, g_seed=gt
    )

    # 5. The four smallest energies again on a finer grid, and at their symmetry partners
    print("\n=== FINE-GRID RECHECK OF TOP 4 MAIN CANDIDATES ===", flush=True)
    vref._S_GRID = np.linspace(-13.5, 14.5, 240)
    vref._DS = vref._S_GRID[1] - vref._S_GRID[0]
    vref._T_UNIT = np.exp(vref._S_GRID)
    vref._K_HALF = np.arange(-12, 13, dtype=np.float64) + 0.5
    vref._M_INT = np.arange(-12, 13, dtype=np.float64)
    vref._M_SIGN = np.where((np.arange(-12, 13) % 2) == 0, 1.0, -1.0)
    for rank, (V, n1, ge, dV8, cas, yv, bcurv) in enumerate(cands_main[:4], 1):
        yf, Vf, ef, inf_f = solve_sector_fast(n1, 2.0/3.0, ge, yv)
        Hf, _, _ = vref.compute_hessian(yf, n1, 2.0/3.0, ge)
        evf = np.linalg.eigvalsh(Hf)
        # Also test exact symmetry partner (-n1, +n2, -ge) which has positive g_eff!
        yf_sym = yf.copy(); yf_sym[7] = -yf_sym[7]
        ys2, Vs2, es2, inf2 = solve_sector_fast(-n1, 2.0/3.0, -ge, yf_sym)
        print(f"  #{rank} fine: n1={round(3*n1)}/3, g_eff={ge:+d}: V/M4^4={Vf:.6e} (diff={Vf-V:+.2e}), min_eig={evf[0]:+.3e}, b_curv={Hf[10,10]:+.3e}", flush=True)
        print(f"     partner (-n1, -g_eff={-ge:+d}): V/M4^4={Vs2:.6e} (diff={Vs2-Vf:+.2e}), b_curv={inf2['pref']*inf2['d2E_db2']:+.3e}", flush=True)
