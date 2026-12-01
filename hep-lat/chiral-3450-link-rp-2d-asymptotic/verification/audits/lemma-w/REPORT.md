# Refuter report: LEMMA-W-2D.md v1 (clock 03:12 start, 03:27 write)

VERDICT: WOUNDED. No step of W1-W6 found false; the theorem stands on flat fields modulo the two named readings. Section 0 and the D5 bullet claim more than the logs and sections 2-5 carry.

New files (ref/ only): nscan.py + out-nscan.log, nscan16.py + out-nscan16.log (lw2.run at N = 32, 128 for L = 8, 12, 16), msup.py + out-msup.log (M1, M2 on a 2048^2 grid).

## Findings

1. **The tr-vs-H4 D5 differences at L = 12 and 16 are not converged in N.** LEMMA-W-2D.md:34-35 (and table l.218-219). OVERCLAIM/NUMBER.
   The file says "1.23051 against 1.23200 at L = 12. The difference is 1.4e-4 at L = 16", and l.228 says "Compare tr with H4 only at matched N, as here". At matched N, H4 minus tr (L^2 D5) is:
   - L = 12: -2.7e-4 (N = 32), +1.49e-3 (N = 64), +2.28e-3 (N = 128). The sign flips, then the difference grows by 50%.
   - L = 16: +2e-5, +1.4e-4, +1.8e-4.
   - The H4 values themselves move by 1e-2 between N = 32 and 64 (L = 16: 1.22012, 1.20881, 1.21016).
   So the quoted differences are grid artifacts at their stated digits. "None at L = 24" was run only at N = 64.
   Repair: quote the difference with its N = 32/64/128 spread, or say only "below the N-grid error of D5 at L >= 12". Only the L = 8 difference (1.47/1.16, 1.44/1.15, 1.44/1.15) is robust.

2. **The reality of Zbar is not evidence for Prop H or for the O(2,Z) average.** l.22-23 ("That is Prop H [apostrophe-s] consequence, seen on flat fields"). OVERCLAIM, likelihood ratio about 1.
   Ask what value the residual would take if the average were wrong. The unaveraged W^KK, which KK l.1466-1468 say "does not respect the lattice symmetries", gives the same residual to 4 digits: 4.742e-5, 1.314e-6, 3.671e-8, 3.086e-11 (out-lw2.log, KK rows = avg rows).
   The reality comes from the h_0-closure (W4, the axis part), which KK and avg share. It does not come from the covariance Prop H rests on (lemma 3.c).
   Repair: credit the reality to (W4) plus time reflection of the transport. Say plainly that flat fields cannot test how Prop H depends on the average.

3. **The section 5 fallback rests on an assumed bound that no reading is shown to meet.** l.42 ("Neither reading can move the result past O(e^{-0.7 L})") and l.247-251. OVERCLAIM.
   Section 5 *supposes* |W-prime| <= max|W^KK| and gets osc phi <= 4 pi max|W^KK|. The hypothesis carries the whole bound, and nothing derives it for an alternative reading of (3.37). It also excludes the integer-period case (W-prime - W^KK with period 2 pi n).
   Section 0 states the conclusion unconditionally.
   Repair: state the section 0 sentence as conditional on that hypothesis. Better, drop it: the direct proof in finding 5 removes reading 1 entirely.

4. **The "Grade: PROVED" rests on grid sups.** l.36-37, l.199-200. GAP (labelled, still a gap).
   A grid maximum refined by Nelder-Mead is a lower estimate of a sup, but W5 uses M1 and M2 as upper bounds. So |c| <= M1 e^{-d|m|} is not proved with these M values.
   The values do reproduce: on a 2048^2 grid I get M1(0.7) = 13.2022 and M2(0.4) = 5.38105 (out-msup.log), and the margins are a factor of about 70 (axis) and 770 (off-axis).
   The strip positivity at d = 0.7 and 0.4 (min Re N.N = 0.144 and 0.389) is also sampled: 57 slices of a 384^2 grid, and 33x33 slices of 384^2 (lw3.py interior()). The section 0 phrase "Positivity of the widths is proved" holds only for *some* width, by compactness, not for 0.7 and 0.4.
   Repair: get M1, M2 and min Re N.N from mpmath.iv boxes (or a Lipschitz bound on the grid), or grade the W5 constants CHECKED.

5. **(W1)(ii) and (iii) use properties of H4 in 2D that the file says it does not need; both are provable directly.** l.124-126 (the Luscher requirement L_{d omega} = const sum omega A, applied to the H4 current) and l.131-133 (terms 1+2 cancel, cited to a letter from Wren). GAP.
   Line 252 says Luscher-type properties of H4 off flat fields are "not needed here", yet (ii) uses the H4 gauge-anomaly requirement and the gauge invariance of j^diamond. Both are KK 4D results, transcribed and not shown in 2D.
   Direct repair (unverified sketch):
   - (a) For off-diagonal X-commutators, Tr P[[X,P], delta P] = -Tr(X delta P). Along the gauge-orbit s-family at an image, term 1 is then q int ds sum_x omega(x) delta_eta tr P_s(x,x).
   - (b) tr P-hat(x,x) = 1 + (index density), which is constant (= 1) on every flat field. The varied field stays flat, so term 1 = 0.
   - (c) Term 2 = sum (eta - eta_[w]) k + Atilde-prime delta_eta k. That is -sum omega q_L + sum omega delta_eta q_L = 0, since q_L = 0 on all flat fields.
   - (d) Term 3 depends only on the Wilson-line projection of eta, which is 0 for pure gauge. So L_{d omega} = 0 at U_[w] straight from the KK formula, with no appeal to the Luscher requirement.

6. **False reason for a true statement.** l.52-53: "e^{-2 pi i x_mu / L}, which is periodic on the lattice since L is even". KILL (premise only).
   e^{-2 pi i q (x+L)/L} = e^{-2 pi i q x/L} for every L. Evenness plays no role. Likewise exp(+-i pi q L(L-1)) = 1 at l.118 holds for all L.
   Repair: delete "since L is even". Say where L even *is* used (H1, the AP-AP mode grid), or that it is not used in this file.

7. **The diagonal rate "1.18" is in no log; the logs give 1.22.** l.21 ("about e^{-1.18 L}"), l.204, l.251. NUMBER.
   - From T2: ln(c_(m-2,m-2)/c_(m,m))/2 = 1.225 (m = 10), 1.220 (m = 16), 1.217 (m = 30).
   - From T8: ln(sup|Wbar_0 - W_0| ratios)/8 = 1.222 (L = 8 -> 16) and 1.220 (L = 16 -> 24).
   - Zeros of N.N on the polystrip sit near d of about 0.61, and 2 x 0.61 = 1.22.
   Repair: write 1.22, with its source.

8. **sup|W_0| at L = 16 is quoted two ways.** l.28 says 1.45e-5 (T5, W_KK sup 1.448e-5); the table at l.219 says 1.430e-5 (T4, 1.4304e-5). NUMBER.
   Both are grid maxima of the same function (W_0 = eps) on different h_1 grids. The 1.2% difference is grid under-sampling of the sup, and the T0 value of sup|eps| moves similarly with N (1.1784e-2, 1.1553e-2, 1.1732e-2 at L = 8).
   Repair: one figure, with its grid, and call it a grid max.

9. **"eps - W_0 = 0 to 5e-13" holds only at L = 8-12.** l.174. NUMBER.
   out-lw1-T34.log T4 gives max|eps - W_0| = 2.51e-12 (L = 16), 9.15e-13 (24), 9.61e-12 (32). At L = 32 that is 45% of sup|eps| = 2.157e-11, so the check barely discriminates there (eps + W_0 = 4.31e-11).
   The identity is well supported at L = 8-24, where the eps beta-sum is independent of the c-series and the sign check is diagnostic.
   Repair: quote "<= 1e-11 absolute; relative 4e-11 at L = 8, 45% at L = 32 (the Mg = 4096 beta floor)".

10. **Coverage of the "every coefficient measured" check is overstated.** l.27 and l.201-202. OVERCLAIM (minor).
    lw3.py checks only even m on the axis (range(8, 34, 2)) and m0, m1 in {8, 12, 16, 20, 24} off-axis (range(8, 26, 4)), which is 25 coefficients, not all of 8 <= m0, m1 <= 24.
    Repair: state the sampled set. Only c at multiples of L enter, so even m suffices for the L used, but say so.

11. **"Explicit" inherits the unspecified L_0 of Lemma H.** l.32 ("O(e^{-0.8 L}/c_T), explicit") and l.211. OVERCLAIM (minor).
    mean|Z|/|Zbar| <= 2 prod(1 + e^{-L|kappa|})/c_T uses T_lat >= T_cont/2, which D5-ANALYTIC Lemma H grants only "for L >= L_0". At L = 8-12 the W6 bound is vacuous (1/T is about 950; the table itself gives 0.91 at l.217).
    Repair: "explicit for L >= L_0 (Lemma H)".

12. **The H4 floor falling as N^-2 was asserted, not logged; it is true.** l.237. GAP in the record; the claim survives.
    out-lw2.log has N = 64 only. My runs:
    - H4 max|Im|/max|Zbar|: L = 8: 2.16e-4, 4.74e-5, 1.09e-5; L = 12: 5.9e-6, 1.31e-6, 3.0e-7; L = 16: 1.65e-7, 3.67e-8, 8.4e-9 (N = 32, 64, 128), a ratio of about 4.5 per doubling.
    - Transport, flat in N: 5.5e-3, 5.3e-3, 5.4e-3 (L = 8).
    Repair: cite out-nscan.log and out-nscan16.log, or add the N-scan to lw2.

## Attacked and not killed
- **W3 transcription.** Against kk-excerpt l.1334-1357 (with 4 -> 0, 1 -> 1, C_10 = -C) and l.1482 (1/(2^4 4!) sum det R -> 1/8 over O(2,Z)), W_0, W_1, curl = C and the det-weighted pullback all match. The det weight is forced: without it the average of curl C is 0, because C dh0^dh1 flips under improper R.
- **W^axis invariance.** Checked by hand for the swap and for h0 -> -h0.
- **W1(i).** Both factors are e^{-+ i q h.sum x/L}. The x-dependence does not depend on the spinor, so the cancellation holds for chi = -1 too. The curvature is also unchanged by the h-dependent gauge transformation, because tr P(x,x) = 1 on flat fields, so d tr(P theta) = 0.
- **The W2 grid sum and the l = 0 cancellation.**
- **W4.** Diagnostic at L = 8-24, as above.
- **The W5 sums (12, 50, 24, 96).** Re-derived. The bound columns of the table are recomputed: 0.913 at L = 8 and 1.43e-3 at L = 16.
- **Remaining table entries.** These match the logs.
