# Hostile referee report: TRACK1-PERTURB-L1-PROOF.md, Rev. 4 (Lemmas W1 to W6)

Rerun: out/rerun.log matches ref/verify_track1_w5_identities_rev4.log line for line (only the wall time differs: 60.04 s against 59.05 s). Every number the changelog quotes is in the log.
My own check: out/check_w4_zm.py, which reuses the author kernel code verbatim (single-threaded, about 275 s).
(Notation: a prime is written as p, so hp is the safe holonomy h-prime, C2p is the theorem constant C_2-prime, and D5p is D5-prime.)

| # | item | proof line(s) | verdict | one-line reason |
|---|---|---|---|---|
| 1 | W1(4) two-sided flat bound | 71-75, 83-91 | HOLDS | Rederived d_0 from H_T. Checked the trig product, the Poisson exponent -alpha_1^2/(4 pi), the degree-2 homogeneity giving abs(Rhat) <= C abs(nu)^-4 and so O(L^-2), and that the near-zero factor is comparable to dist. Uniform in h, including delta -> 0 |
| 2a | W5(5): H_0 independent of t | 375-377 | HOLDS | In the uniform-link gauge the Fourier basis is fixed, and q abs(h(t)-h_*) <= 5 r_L/3 keeps n_* the minimiser |
| 2b | W5(5): A(t) invertible | 377 | HOLDS (conditional) | A = W^1/2 U (I + Ktilde_perp) W^1/2 with norm(Ktilde) <= 1/2, but that rests on Part 1 being right at delta = 0 |
| 2c | W5(5): 2x2 Schur ratio identity | 395-396 | HOLDS | Exact: W3(3) at h and hp, a 2x2 Schur complement, and a telescoped product. The numerical "identity err 3.55e-15" is not diagnostic of any bound (see G1) |
| 2d | W5(5): derivative bound on F_perp | 379-393 | GAP | Term (I) and its L^-2/3 power check out. (IIa) and (IIb) rest entirely on the Part 1 W-conjugation bounds holding at every h(t), including delta = 0, and those are sketched, not proved. The numerics are one theta at L = 6, 8 |
| 2e | W5(5): contribution to C2p/L^2 | 398-402, 416-423 | HOLDS | r_L^2 * r_L = L^-2, and (e l)^2 L^(-7/3+o(1)) <= C (e l)^2/L |
| 2f | W5(5): double zero mode (pi,pi), Q_zm = {3,5} | 375, 402; script 605-606 | GAP (evidence) | The maths treats each q separately, which is fine. The script checks only q = 5 at (pi,pi); the q = 3 factor is never run |
| 3 | W4 Steps A and B | 195-231 | HOLDS | Midpoint phase rederived. The inversion is the (1,1) translation for the single (k,-k) pair, which suffices for the diagonal block. The partial fraction is exact. My run supports delta-uniformity: L^2 lam abs(f(k;(pi+3e-4,pi)) - f(k;(1.11,2.49))) = 0.320, 0.324, 0.328, 0.334, 0.340, 0.346 at L = 8 to 48, identical at delta = 3e-2 |
| 4 | W5(2) Parseval, bare-phi trace, ID4h, triangle sizes | 286-308 | HOLDS | sum abs(c)^2 = L^-2 sum abs(M_3)^2 rederived from T_3 = L^-4 sum M_3 thetahat^3. ID4h rederived by hand. The extra triangles give (e l)^3 (ln L)^2/L^2 and (e l)^3 sqrt(ln L) L^-4/3, as line 307 says |
| 5 | W5(3) r = 2 term; its W6 Region C integral | 356-362, 430-434 | GAP | The r = 1 to 4 zero-mode bounds are asserted ("bounding the rank-2 trace ... gives") and never derived. My power count is at or below the stated sizes, so this is no kill. The integral of delta^-2 against delta^2 d delta is O(1), giving (e l)^4 L^(-17/10+o(1)), which holds |
| 6 | W6 assembly | 412-437 | HOLDS (conditional on 2d, 5, 8a) | The exponents add up: L^-4/3 * L^-2/3, L^-7/3, L^-11/10, L^-2, L^-17/10, L^-3 ln L, L^-10/3. Every term carries a positive power of e l or no e l, and L_0 is monotone in e l through Lambda_L, so the bound holds uniformly as e l -> 0 |
| 7a | Jensen bound d nu_SW/d nu_TI <= 2 | 297-299 | HOLDS | r <= 1 holds pointwise, and E_TI[ln r] >= -C (e l)^2/L |
| 7b | Ball-volume factors | 324-327, 369-372 | HOLDS | r_0^5 (u_loc) and r_0^4 (Phi_k) give (ln L)^13/2 and (ln L)^11/2 |
| 7c | u_loc remainder proportional to (e l)^4 | 325-327 | HOLDS | L^2 norm_inf(A^T)^4 L^-7 is proportional to (e l)^4 |
| 7d | Scope/L_0 remark | 45 | KILL (cosmetic, not fatal) | (10 k C_Lambda q)^4 at k = 8, q = 5 is 2.56e10 C_Lambda^4, not ~1e7. Also C_2 ~ 1.2 is the D5 flat-ratio constant, not a measurement of C2p in E_fluct |
| 8a | Interface with Lemma S v3 (adopted 11-28) | 11, 30-39; excerpt 48-58 | GAP | The theorem is proved for the v2 E_fluct, which has weight g (Gaussian on X) and law nu_SW. v3 supersedes v2 and needs Phi^W, with e^{-S_W} everywhere and normalisation by integral w_0^W. No transfer is written |
| 8b | C_flat <= C | 36-39, 43 | GAP (declared) | Phi <= C_flat E_fluct only bounds Phi under the open hypothesis C_flat <= C |

## KILL

**K1 (7d, line 45): the Scope/L_0 number is wrong. The theorem is unaffected.** The formula in the remark is ln L_0 >~ (10 k C_Lambda q)^4, with k <= 8 and q = 5 at e l = 1. That gives (400 C_Lambda)^4 = 2.56e10 C_Lambda^4. With k = 4 it gives 1.6e9, and with k = 2 it gives 1e8. "~1e7" fits only the Schur margin L^-1/3 with Lambda^4: (3*4*5)^4 = 1.3e7. But the binding margin, which the remark itself names, is the bulk L^-1/10. So the stated threshold understates ln L_0 by a factor of at least 10 and up to about 2500.

The same line cites "C_2 ~ 1.2" as direct evidence. In the statement table, 1.2/L^2 is D5, the flat ratio Zbar[U_h]/w_c, which E_fluct excludes by construction. The number is about a different quantity.

## GAPs

**G1 (2c, 2d, 2f): the W5(5) numerics do not discriminate.** Script lines 624-633 compute rhs from the same slogdets that define the left side: Schur on M_h, Schur on M_h at hp, and the F_perp terms. The "identity" can fail only through W3(3) or the RK4 error in I_loc. That explains why the error is 1.8e-12 at L = 6 and not 1e-15. It would print the same value if every bound in Part 5 were false.

The bound content (abs(F_perp(0) - F_perp(1)) <= 1, norm(S_2) <= C (r_L/L + ...)) is shown on one theta at L = 6 and 8, at e l = 0.3 only, and for q = 5 only at (pi,pi). Delta_Iloc grows from L = 6 to 8 at the simple zero mode (1.27e-5 to 1.51e-5), so the claimed O(e^{-cL}) is not visible at all at these sizes.

**G2 (2d): Part 1 carries Part 5.** (IIa) and (IIb) need the Frobenius norm of Ktilde_perp, the bound Lambda_L on W^{+-1/2} E W^{-+1/2}, and the bound on Delta_00, all at every h(t) down to delta = 0. Part 1 (lines 271-283) states these "for all h including delta = 0". But Delta_00 is given only up to an unspecified (ln L)^c, and the cross-block S_4 bounds are asserted from block estimates that are not shown. Nothing in Rev. 4 adds proof here, and Region B now rests on it entirely.

**G3 (5): the zero-mode hits in W5(3) are asserted.** Lines 356-361 list the r = 1 to 4 bounds with no computation. My count, using rank 2, norm(M^zm) ~ L/delta unweighted, and 0 -> 0 hops of size (e l)^2/L^2 unweighted, gives the following. For r = 2 at k = 3, 4: (e l)^4/(delta^2 L^2). For r = 2 at k = 2 with phi A_s: <= (e l)^6/(delta^2 L^3). For r = 1 at k = 4: (e l)^4/(delta L^2). All are at or below the stated sizes. So it is a gap, not a kill. The text has to show these.

**G4 (8a): Lemma S v3 is not covered.** Rev. 4 assembles "into Lemma S v2" (line 11). v3 replaces v2 and uses Phi^W, with Wilson e^{-S_W} on X and normalisation by integral w_0^W. A repair is probably short (UNVERIFIED lead): on Omega_good, d nu_TI/d nu_SW = (Z_SW/Z_TI)/r(theta) <= 1 + O((e l)^2 (ln L)^2/L), because beta abs(X) theta^4 ~ (e l)^2 (ln L)^2/L. The denominator mismatch, abs(Z[U_h]) against Zflat, is the same C_flat issue as in G5. It is not written.

**G5 (8b): Phi <= C_flat E_fluct.** C_flat(L) <= C is carried as an open interface hypothesis that depends on the D5p analytic proof. The theorem on E_fluct does not by itself bound Phi.

**Non-diagnostic evidence noted (no verdict).** The near-zero-mode D3 values in the author log at h = (pi/3 + 1e-4, pi/3) are max L^2 lam abs(D3) = 6.83, 8.46, 9.49, growing with L. They are measured against f^(48)(k; 0) used as the infinite-volume reference. That reference has its own finite-size error, which grows relative to the signal as L -> 48. My same-L difference test (item 3) removes the reference and shows the kernel difference bounded and independent of delta. So the growth comes from the reference, not from W4.

## What would settle it

- Run the Part 5 bound, not its identity: abs(F_perp(0) - F_perp(1)) and norm(S_2(h))/(r_L/L) over many theta at e l = 1, for L up to 16, q in {3, 4, 5}, and both q = 3 and q = 5 at (pi,pi).
- Write the derivation of the W5(3) zero-mode hits and of the Part 1 Delta_00 with an explicit exponent c.
- Add the v2 -> v3 transfer lemma.

Overall verdict on "the Main Analytic Theorem is PROVED": **DOES NOT STAND YET**
