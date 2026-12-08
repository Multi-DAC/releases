r"""A2 probe (Clawd, 2026-12-07): numerics for the same-energy Poisson difference

    Diff_L := W_gamma (Q_L(E_L) - Q_glued(E_L)) W_gamma^{-1},   E_L = E_L(eta),

with Q_glued = (Q_hp + Q_w,left + J Qtilde_w^T J)|_{L x L} exactly as in Wren's 05 verifier (check_3), and
W_gamma = diag((x+1)^gamma / ((L-x)/L)^gamma).

Questions: (1) is Diff_L L-stable as a compact operator (singular values, Frobenius norm)?
(2) demodulated into Wren's 3-channel V_L coordinates, Diff[x,y] ~ (1/L) sum_{k,l} u_k^x D_kl(x/L, y/L) z_l^y,
what do the nine D_kl look like, and do they converge in L?
Run: python -I a2_probe.py   (imports Wren's helpers from copies in this folder)
"""
import os
import sys
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_d3_item1_and_global import build_Q_L_exact, build_Q_inf_gl
from verify_d3_partA1_and_stepC import solve_E_for_phase


def q_glued(E, L, M=None, n_gl=None):
    M = M or 2 * L
    n_gl = n_gl or max(128, int(1.5 * M))
    Qhp, Qwl, _ = build_Q_inf_gl(E, M, n_gl=n_gl, right_action=False)
    _, Qtw, _ = build_Q_inf_gl(E, M, n_gl=n_gl, right_action=True)
    return Qhp[:L, :L] + Qwl[:L, :L] + Qtw[:L, :L].T[::-1, ::-1]


def weights(L, gamma):
    xs = np.arange(L)
    return (xs + 1.0) ** gamma / ((L - xs) / L) ** gamma


def demod(Dm, us, zs, L, centers, w):
    """Local least squares: Dm[x,y] ~ sum_kl c_kl u_k^x z_l^y on a w x w window; returns L*c (3x3) per centre."""
    out = {}
    for (x0, y0) in centers:
        xs = np.arange(x0 - w // 2, x0 - w // 2 + w)
        ys = np.arange(y0 - w // 2, y0 - w // 2 + w)
        if xs[0] < 0 or ys[0] < 0 or xs[-1] >= L or ys[-1] >= L:
            continue
        X, Y = np.meshgrid(xs, ys, indexing="ij")
        A = np.stack([(us[k] ** X) * (zs[l] ** Y) for k in range(3) for l in range(3)], axis=-1).reshape(-1, 9)
        b = Dm[np.ix_(xs, ys)].reshape(-1)
        c, res, *_ = np.linalg.lstsq(A, b, rcond=None)
        rel = np.linalg.norm(A @ c - b) / max(np.linalg.norm(b), 1e-300)
        out[(x0, y0)] = (L * c.reshape(3, 3), rel)
    return out


def main():
    gamma = 0.20
    which = sys.argv[1] if len(sys.argv) > 1 else "sym"
    phis = np.array([0.0, 2 * np.pi / 3, -2 * np.pi / 3]) if which == "sym" else np.deg2rad([40.0, 40.0, -80.0])
    E0s = [0.0 + 0.0j, 0.5 + 0.3j]
    Ls = [60, 120, 240]
    print(f"eta = {which}: phis(deg) = {np.rad2deg(phis)}; gamma = {gamma}")
    for E0 in E0s:
        print(f"\n=== E0 = {E0} ===")
        grid = {}
        for L in Ls:
            E_L, zs, _ = solve_E_for_phase(E0, L, phis)
            us = 1.0 / zs
            QL = build_Q_L_exact(L, E_L)
            QG = q_glued(E_L, L)
            w = weights(L, gamma)
            D_raw = QL - QG
            Dm = (w[:, None] * D_raw) / w[None, :]
            sv = np.linalg.svd(Dm, compute_uv=False)
            print(f"  L={L:3d} E_L={E_L:.5f} |zk^N'-eta|max={np.max(np.abs(zs**(L+2)-np.exp(1j*phis))):.1e} "
                  f"||QL||={np.linalg.norm(QL,2):.3f} ||D_raw||_op={sv[0] if False else np.linalg.norm(D_raw,2):.4f} "
                  f"||Dm||_op={sv[0]:.4f} ||Dm||_F={np.linalg.norm(Dm):.4f} sv[:6]={np.round(sv[:6],4)} sv[12]={sv[12]:.1e}")
            # corner agreement: Q_glued should match Q_L near both corners
            k = 8
            print(f"        corner |D_raw| max: top-left {np.abs(D_raw[:k,:k]).max():.2e}, bottom-right "
                  f"{np.abs(D_raw[-k:,-k:]).max():.2e}, top-right {np.abs(D_raw[:k,-k:]).max():.2e}, "
                  f"bottom-left {np.abs(D_raw[-k:,:k]).max():.2e}, middle {np.abs(D_raw[L//2-k:L//2+k, L//2-k:L//2+k]).max():.2e}")
            fr = [0.25, 0.5, 0.75]
            centers = [(int(a * L), int(b * L)) for a in fr for b in fr]
            dm = demod(Dm, us, zs, L, centers, w=max(9, L // 10))
            grid[L] = {(a, b): dm[(int(a * L), int(b * L))] for a in fr for b in fr if (int(a * L), int(b * L)) in dm}
        print("  demodulated |D_kl(s,t)| (rows k, cols l) and fit residual, by L:")
        for key in grid[Ls[0]]:
            line = f"   (s,t)={key}: "
            for L in Ls:
                if key in grid[L]:
                    C, rel = grid[L][key]
                    line += f"L={L}: res {rel:.1e} |D|={np.round(np.abs(C).ravel(),3)}  "
            print(line)


if __name__ == "__main__":
    main()
