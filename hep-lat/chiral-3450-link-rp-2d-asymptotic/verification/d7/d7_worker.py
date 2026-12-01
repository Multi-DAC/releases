"""D7 worker (Clawd, 2026-11-27). Implements D7-RULE.md (sealed 19:06:57, sha256 f94dc2f18d1fe7cb), sections 1-4.

Usage: python -I -B d7_worker.py <wren_script> <el> <beta|w0> <out.jsonl>
One JSON line per (L, sample). Laws G and W come from the beta-proposal file, law 0 from the w0-proposal file.
"""
import json
import sys
import time

import numpy as np

src_path, el, prop, out_path = sys.argv[1], float(sys.argv[2]), sys.argv[3], sys.argv[4]
assert prop in ("beta", "w0")
src = open(src_path, encoding="utf-8").read()
cut = "# [1] D3b UV Bridge Check"
assert src.count(cut) == 1
g = {"__name__": "wren_prefix"}
exec(compile(src[: src.index(cut)], src_path, "exec"), g)

C_UV = 0.77571
H = (0.37, 0.83)
N = 48
L_D3 = [8, 12, 16, 20]
L_D4 = [8, 10, 12, 14]
if len(sys.argv) > 5:  # smoke test only: N and the L lists shrink; never used for the scored run
    N = int(sys.argv[5])
    L_D3, L_D4 = [8], [8]
QUAD = {(8, 1.0), (12, 1.0)}
M = 0.7


def lam_grid(L):
    kt = 2 * np.pi * np.fft.fftfreq(L)
    KT, KX = np.meshgrid(kt, kt, indexing="ij")
    return 4 * np.sin(KT / 2) ** 2 + 4 * np.sin(KX / 2) ** 2


def scales(L):
    beta = L * L / el ** 2
    lam = lam_grid(L)
    if prop == "beta":
        prec = np.full((L, L), beta)
    else:
        prec = np.where(lam > 1e-14, beta - 2 * C_UV + (25 / np.pi) / np.maximum(lam, 1e-30), np.inf)
    s = np.where(lam > 1e-14, 1.0 / np.sqrt(prec), 0.0)
    return beta, s


def min_abs_eig_HT(L, U):
    # my four lines, following eval_HT_state: H = G5 Dw (2 + Dw)^-1, hermitised
    V = L * L
    G5f = np.kron(np.eye(V), g["G5"])
    Dw = g["wilson_D"](L, U, -M)
    Hm = G5f @ Dw @ np.linalg.inv(2.0 * np.eye(2 * V) + Dw)
    Hm = 0.5 * (Hm + Hm.conj().T)
    return float(np.min(np.abs(np.linalg.eigvalsh(Hm))))


out = open(out_path, "w", encoding="utf-8")
t0 = time.time()
for L in sorted(set(L_D3) | set(L_D4)):
    rng = np.random.default_rng(27112770 + L)
    beta, s = scales(L)
    Xrows = [L // 2 - 1, L - 1]
    offX = np.ones((L, L), bool)
    offX[Xrows, :] = False
    ld_h = {q: g["flat_logdet_q"](L, H, q) for q in (3, 4, 5)}
    if L in L_D4:
        P0, P1 = g["build_poincare_op"](L)
    tL = time.time()
    for i in range(N):
        xi = rng.normal(0.0, 1.0, (L, L))
        th = np.fft.ifft2(s * np.fft.fft2(xi)).real
        assert abs(th.sum()) < 1e-10
        rec = {"L": L, "i": i, "el": el, "prop": prop}
        resid = beta * (np.cos(th) - 1.0) + beta * th ** 2 / 2
        if prop == "beta":
            rec["logw"] = float(resid.sum())  # to exact Wilson (law W)
        else:
            rec["logw"] = float(resid[offX].sum())  # to the theta-law of w_0 (law 0)
        AT, S_sch = g["make_AT_and_Ssch"](L, th)
        sumth2 = float(np.sum(th ** 2))
        if prop == "w0":
            thf = np.fft.fft2(th)
            with np.errstate(divide="ignore", invalid="ignore"):
                inv_s2 = np.where(s > 0, 1.0 / np.maximum(s, 1e-300) ** 2, 0.0)
            lp = -0.5 * float(np.sum(np.abs(thf) ** 2 * inv_s2)) / (L * L)
            tgt = -(beta / 2) * sumth2 + S_sch + C_UV * sumth2
            rel = abs(lp - tgt) / abs(tgt)
            rec["selfcheck_rel"] = rel
            if rel > 1e-9:
                out.write(json.dumps({"INVALID": "selfcheck", "L": L, "i": i, "rel": rel}) + "\n")
                out.close()
                raise SystemExit(f"INVALID selfcheck L={L} i={i} rel={rel}")
        Uh = np.stack([np.full((L, L), np.exp(1j * H[0] / L)), np.full((L, L), np.exp(1j * H[1] / L))], axis=0)
        U = np.exp(1j * AT) * Uh
        rec.update(sumth2=sumth2, S_sch=S_sch, max5th=float(5 * np.max(np.abs(th))))
        rec["minw5"] = min_abs_eig_HT(L, U ** 5)
        if L in L_D3:
            ld = {q: g["eval_HT_state"](L, U ** q, need_logdet=True)[0] for q in (3, 4, 5)}
            v5 = ld[5] - ld_h[5]
            mod_rel = 0.5 * sum(ld[q] - ld_h[q] for q in (3, 4, 5))
            rec.update(v5=v5, mod_rel=mod_rel, d3=abs(mod_rel - v5), corr=v5 - S_sch - C_UV * sumth2)
        if L in L_D4:
            pd, pk, pf = g["eval_radial_phase"](L, AT, th, Uh, P0, P1, n_gl=4)
            rec.update(phi_dyn=pd, phi_k=pk, phi_full=pf)
            if prop == "w0" and (L, el) in QUAD and i < 2:
                rec["phi_full6"] = g["eval_radial_phase"](L, AT, th, Uh, P0, P1, n_gl=6)[2]
        out.write(json.dumps(rec) + "\n")
        out.flush()
    print(f"L={L} done in {time.time() - tL:.1f}s", flush=True)
out.write(json.dumps({"DONE": True, "secs": time.time() - t0}) + "\n")
out.close()
print("DONE", flush=True)
