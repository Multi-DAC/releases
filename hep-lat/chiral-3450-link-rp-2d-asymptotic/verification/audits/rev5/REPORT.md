# Refuter report: TRACK1-PERTURB-L1-PROOF.md, Rev. 5 (Wren)

**VERDICT: WOUNDED.** The theorem is not killed. One step is false under the new r_L and is repaired in one line. Two headline claims say more than the proof gives ("C_2 = A_inf sharp", "every k/alpha ratio checked"). Two of the new R6 numerical rows could not have failed. Time-bounded at about 15 minutes. Lines 116-291 (W1 to W4) and 386-435 (Part 3 set-up) were read only by grep.

Paths: text = rev5/ref/TRACK1-PERTURB-L1-PROOF.md (T), log = rev5/ref/verify_track1_w5_identities_rev5.log (G), script = rev5/ref/verify_track1_w5_identities.py (S), changelog = rev5/ref/AUTHOR-CHANGELOG.md (CL).

## R1-R7 table

| Req | Status | Where | Note |
|---|---|---|---|
| R1 Delta_00, cross term, explicit c, uniform to delta = 0 | **answered** | T:337-355 (5 steps), T:310-313, T:357-363 | c = 4, Lambda_L^5. Arithmetic re-done, it holds. One input is not among the stated bounds (finding 9). |
| R2 zero-mode chains r = 1..4 | **answered, compressed** | T:436-470; r=2,k=2 with phi A_s first at T:445-453 | The lead chain is laid out in full. The r=2 non-phi, r=1 and r=3 sub-chains (T:455-467) are one line each, with norms of B_2, B_3, F^(m) quoted rather than derived in the lines read. The el powers are weaker than the referee estimate ((el)^4 vs (el)^6 for T_3b). That is valid for an upper bound. |
| R3 Lemma S v3 interface | **answered** | T:41-58 (S v3 proved inline), T:373-379 (T_3 under nu_TI directly, no transfer) | The algebra was re-done and holds (finding 1). |
| R4 W2 coefficient-vector norms | **answered** | T:186-188, G:33-37 | The numbers match the log to every digit. |
| R5 L_0 threshold, C_2 clause | **answered, then overclaimed** | T:69-74 | (400 C_Lambda)^4 = 2.56e10 C_Lambda^4 is correct. But the C_2 clause is replaced by a "sharp" claim (finding 8), and CL item 6 says "checked every k/alpha ratio" while T lists four (finding 12). |
| R6 bound numerics over many theta, e l = 1, L <= 16, q = 3,4,5, both q at (pi,pi) | **partly** | G:59-103, S:692-775, T:505 | It does run the bounds. But the "Double ZM q=3" rows are identical to the "Simple ZM q=3" rows by construction, so they carry no information (finding 15). The q=5 "interior" point sits at delta_5 = 1.25 r_L. n = 5 to 8 draws. |
| R7 KK named as one 2D-transcribed input | **answered** | T:25-28 | The citations are real (hep-lat/0401025 = Kadoh-Kikukawa, n = 2, 4; hep-lat/0309022 = Kadoh-Kikukawa-Nakayama). There is an open lead on admissibility (finding 17). |

## Findings

**1. Lemma S v3: HOLDS.** T:54-58.
- I re-ran the algebra: a - nu_* lambda w = (a - lambda w_0^W) + lambda(w_0^W - nu_* w_0) - nu_* lambda w_{!=0}.
- The three normalisations follow from int w >= int w_0 and nu_* int w_0 = int w_0^W.
- Phi^W / E_fluct = int |Z[U_h]| dh / (|lambda| int Zflat) = C_flat, by Haar independence of h and theta at Q = 0. This holds.

**2. D1 strong convexity on all of H_0: HOLDS.** T:95-97.
- u_ext is C^2 at |t| = eps_1, with value, slope and curvature all matching, and its curvature is cos eps_1.
- chi is convex, vanishes on s <= 0 and is positive after, so it is nondecreasing, and chi(theta^2 - eps_1^2) is convex.
- The barriers therefore keep kappa_1-convexity, and the n -> infinity limit is e^{-V} 1_A.
- kappa_1/beta >= cos 0.5 - 1.5515/16 = 0.7806. This holds.
- Simpler route: Bakry-Emery holds directly for a kappa-convex potential restricted to a convex set.

**3. D1 bulk chain and its constant: HOLDS.** T:98-101.
- LSI(kappa) in the form Ent(g^2) <= (2/kappa) E|grad g|^2 gives KL <= (1/(2 kappa)) E_P |grad ln f|^2. With Pinsker (L^1 <= sqrt(2 KL)) this gives sqrt(E_P|grad Y|^2 / kappa). Correct.
- Herbst: P(|theta_p| >= t) <= 2 e^{-kappa t^2/2}. Also 12 int t^5 e^{-kappa t^2/2} = 12 * 8/kappa^3 = 96/kappa^3. Correct.
- The product gives (4/sqrt3)(beta/kappa)^2 (el)^2 L^{-3/2}, with beta/kappa^2 = (beta/kappa)^2 (el)^2/L^2. Correct.
- The 15/kappa^3 alternative is valid by Gaussian isoperimetry for kappa-log-concave measures (Bakry-Ledoux), centred at the median, which is 0 by evenness. sqrt(5/6) is correct.
- **The power (el)^2 L^{-3/2} is earned.**

**4. D1 tail: HOLDS.** T:102-106.
- Minimum at t = 0.5: increasing on [0, pi/2] and concave on [pi/2, pi]. Correct. The value 0.1103 beta at beta = 16 matches G:106.
- Exchangeability: E|theta_hat_k|^2 / L^2 = L^2/(L^2 - 1) E theta_p^2 for k != 0. I re-derived it from E theta_p theta_q = -E theta^2/(L^2 - 1). Correct.
- Jensen gives the exponent -(25/4pi^2)(el)^2 ln L. Correct.
- Q_0(A^c) <= C P_0(A^c): the numerator comes from V_SW >= V_TI, and the denominator from Jensen with E_P Y = O((el)^2/L). Correct.
- Uniformity: u^{3/2} e^{-0.11u} <= C e^{-0.05 L^2}. Correct.

**5. D1 statement range: OVERCLAIM.** T:88-90 vs T:106.
- The lemma is stated "for every even L >= 4" with an explicit bound.
- The proof uses P_0(A) >= 1/2 "for L >= L_0" and an unspecified C in the tail. At L = 4, el = 1 the tail term C * 4^{3.64} e^{-1.76} = 27 C is not shown to be below 1/2.
- Repair: state it for L >= L_0. Or note that ||P_0 - Q_0|| <= 2 and enlarge C, so the bound is trivial wherever P_0(A) < 1/2.

**6. D1 local CLT: GAP.** T:104.
- sup p_{S_{-p0}} <= (1/2pi) int |phi|^{L^2-1} needs |phi(sqrt(beta) eta)| <= rho < 1 on 1 <= |eta| <= C, uniformly in beta >= 16.
- Only |phi| <= C/|eta| (which says nothing while C/|eta| >= 1) and e^{-c eta^2} on |eta| <= 1 are stated.
- Repair: one line. The rescaled law converges to a Gaussian as beta -> infinity, and is continuous on [16, infinity] with |phi| < 1 off 0.

**7. D1 asymptotic-note numbers: NUMBER (unverifiable, inconsistent).** T:106.
- The text quotes the union tail as 0.12 at L = 8 and 4.5e-11 at L = 16.
- The displayed formula C L^{3.64} e^{-0.11 L^2} gives the ratio L8/L16 = 1.697/1.43e-8 = 1.19e8. The quoted ratio is 2.67e9, which needs a different C at each L (0.071 vs 0.0031).
- With the exact minima 0.1194 beta and 0.1217 beta the ratio is 1.3e9, still a factor of 2 off.
- The source verify_d1_cold_read.log is not in the materials. The same holds for the "MC 0.38-0.42" and "D3b slope 0.09" figures at T:74.
- Repair: quote the formula and C used, or drop the numbers.

**8. "C_2 = A_inf = 1.1718 is sharp and 100% D5's even in the formal theorem": OVERCLAIM.** T:3, T:17, T:65-67, T:74, T:526; CL item 2.
- Only an upper bound on D'(L) is proved. Lemma S v3 is a triangle inequality at one test lambda, and no lower bound on D' appears anywhere, so "sharp" is unearned.
- "100% D5's" is bookkeeping. Region B's C (el)^2/L^2 is real and at el = 1 it is a 1/L^2 term. It disappears only because it is absorbed into C_1 (el)^2/L. Any 1/L^2 term, A_inf/L^2 included, could be absorbed the same way.
- The checkable content is narrower: as el -> 0 at fixed L the bound tends to A_inf/L^2 + C_4'/L^4 + E_2, and the new r_L really does put (el)^2 on Region B.
- A_inf and C_flat come from D5-ANALYTIC "modulo Lemma W and Prop H" (T:61). So "formal theorem" inherits two unproved inputs.
- Repair: say "the el-free 1/L^2 coefficient of this upper bound is D5's A_inf; Region B is O((el)^2/L^2) and absorbed into C_1 (el)^2/L". Drop "sharp".

**9. R1 Step 4 input: GAP.** T:351.
- The third term uses ||W^{-1} R_m(0) W^{-1}||_op <= C q el ln L.
- T:308 states only ||W^{-1} R_m(0) W^{-1/2}||_F <= C q el ln L and the W^{-1/2}..W^{-1/2} norms. Neither implies the W^{-1}..W^{-1} op bound without a factor of sqrt(L).
- It is true if the vertex obeys |V(p,p')| <= C(|p| + |p'|): Schur's test then gives (1/L^2) sum |A_hat(k)|/|p'| <= ||A||_2 sqrt(ln L). But the text must say so.
- The same gap applies to ||W^{-1/2} R_m(0) W^{-1}||_op, used in Step 5 (T:352).

**10. Tadpole and triangle sums "<= C on U_zm^c": KILL (one step; the conclusion survives).** T:369-370.
- The text: "(1/L^2) sum_p 1/|p| <= C(1 + 1/(delta_q L)) <= C on U_zm^c", and the triangle "summing to O(1) on U_zm^c".
- With the Rev. 5 r_L, delta_q L >= (el)^{2/3} L^{1/3}, which goes to 0 as el -> 0 at fixed L >= L_0. So "<= C" is false uniformly in el in (0, 1]. In Rev. 4 (r_L = L^{-2/3}) it was true, since delta_q L >= L^{1/3}.
- The M_3 bound at T:372 therefore omits a term of the form C/(delta_q L |k1||k2||k3|).
- Repair (checked): carry the term. Squared and summed it adds (el)^6/(delta_q^2 L^4) to the second moment (T:378), the same form as the retained third term. So the L^2 bound at T:315 and T:379 stands.
- Lead: every other "<= C on U_zm^c" written before Rev. 5 should be re-checked for a hidden delta_q L >= 1. I checked only Part 2 and the W6 integrals.

**11. Power counting at the new r_L: HOLDS.** T:313, 357, 384, 472, 525, 535-540.
- Re-derived at delta_q = r_L = (el)^{2/3} L^{-2/3}:
  - Schur margin: (el)^{4/3} L^{-1/3}.
  - The five R_>=4 terms: (el)^4 L^{-11/10}, (el)^{10/3} L^{-5/6}, (el)^{8/3} L^{-11/30}, (el)^4 L^{-4/5} and (el)^{16/3} L^{-4/3}.
  - T_3 ceiling: (el)^{7/3} L^{-8/15}.
  - Region B: r_L^3 = (el)^2/L^2, plus (el)^{10/3} L^{-7/3}.
  - Region C weights: delta^2 d delta, giving O(1), O(ln(L/el)) and O(r_L^{-1}). The k = 3 log is killed by (el) ln(1/el) <= 1/e, and k = 4 gives (el)^{22/3} L^{-10/3}.
  - T_3b: (el)^4 (ln L)^{15/4} Lambda^6/(delta^2 L^{17/10}). T_{k=2}: (el)^5/(delta^2 L^{11/5}).
- Every term carries a positive el power and a negative L power, uniformly in el in (0, 1].
- Caveat: L^{o(1)} hides Lambda_L^k with k unstated in most of Part 3 (finding 12).

**12. "Explicit" and "checked every k/alpha ratio": OVERCLAIM.** T:13-14, T:70-74, T:455-468; CL item 6.
- c = 4 is explicit. The constants C, C_Lambda and the Lambda_L powers of the r = 1, r = 3 and non-T_3b r = 2 terms are not (they are written L^{o(1)}).
- T lists four k/alpha ratios. CL says "every". So "the binding margin is the bulk" is verified only against the listed terms.
- These do bound the unlisted Lambda powers: alpha = 5/6 (r = 1) needs k < 66, alpha = 4/5 (r = 3) needs k < 64, and alpha = 7/15 (F^(1) B_2) needs k < 37.
- Repair: state the Lambda_L power on each of the five terms.

**13. Repair 1 (gamma_5/scalar split): HOLDS.** T:328.
- e^{+-s q phi gamma5} = cosh + gamma5 (+-sinh), since gamma5^2 = 1.
- [W, gamma5] = 0. D_W = U_W W = W U_W, so ||W^{-1} f W|| = ||D_W^{-1} f D_W||.
- The scalar commutator [f, D_0] is small by locality. The original error was real: gamma5 anticommutes with gamma_mu, so [gamma5 sinh, D_0] = O(||phi||_inf), not O(1/L).

**14. Repair 2 (symmetric factorisation): HOLDS analytically. Its numerical support is not diagnostic: NUMBER.** T:436-438; CL item 4; G:29-32; S:369-407.
- With A_M = D^dag D + M_L^2 > 0: F_M = A_M^{-1/2} (D^dag Ddot + Ddot^dag D) A_M^{-1/2}.
- ||A_M^{-1/2} D^dag|| <= 1 and ||Ddot A_M^{-1/2}|| <= ||Ddot||/M_L, so ||F_M|| <= 2 C (el ln L/L) L^{2/5} = C el ln L L^{-3/5}. This follows.
- The asymmetric version gives L^{-1/5}, as the author says.
- But the cited log values L^{0.6}||F_M|| = 0.210, 0.108, 0.331, 0.433 (L = 6..12) are one theta draw per L (S:371). They are non-monotone and rise 4x from L = 8 to 12. A L^{-1/5} law would predict a 1.18x rise, a L^{-3/5} ln L law 1.19x. **These numbers could not tell the bug from the fix.**
- Repair: drop "verified in log section 2" for F_M, or run many draws at L up to 24 and fit the exponent.

**15. R6 rows "Double ZM (pi,pi) q=3": NUMBER (likelihood ratio 1).** G:63/65, 69/71, 75/77, 81/83, 87/89, 95/97, 100/102; S:692-698, 713-714.
- Each is digit-for-digit identical to the "Simple ZM (pi/3,pi/3) q=3" row. Only id_err differs, at the 1e-13 level.
- This is forced: U_h^3 depends on h only through 3h mod 2pi, and 3*(pi,pi) and 3*(pi/3,pi/3) both reduce to (pi,pi). The partner h' = h_* + (r_L, 0) also gives the same 3h', and the same theta draws are reused.
- The math is unaffected, since the double zero mode factorises over q. But the row answers the R6 request for "q = 3 at (pi,pi)" with zero information.
- The "Interior (pi,pi)+.25 q=5" point has |h - h_*| = 0.25 r_L, so delta_5 = 1.25 r_L > r_L. It is in U_zm only through q = 3. No q = 5 point with 0 < delta_5 < r_L is run, and there is no q = 3 interior point.
- The bounds carry unspecified C. A single "<= 1.578" could not fail. Only trends in L can, and L = 16 uses 5 draws against 8 elsewhere.

**16. Part 5 and R1 numbers in the text against the log: HOLDS.** T:355, 363, 505; CL item 7.
- Every figure checked matches the log: |Fp0-Fp1|, dIloc, ||S2||/(rL/L), Schur margin 0.080/0.008, (0.76, 0.75)/(1.42, 1.41)/(2.35, 2.34), hop 0.52/1.29/2.67 and 0.20/0.48/0.95, tr/rL 0.048/0.550, and ID1c/ID4g/ID6.
- The S2 numbers show the triangle bound on Delta_00 is loose: R00 and the cross term nearly cancel (2.35 vs 2.34 at L = 16), and ||S2||/(rL/L) at delta = 0 falls 0.907 -> 0.137 (L = 6 -> 16), against the 0.72 that (el)^{4/3} L^{-1/3} predicts. This is harmless for an upper bound.
- The "clean e^{-1.0 L}" decay of dIloc is uneven: the rate is 0.63 from L = 10 to 12 and 1.16 from L = 12 to 16, and L = 16 has fewer draws.

**17. R7 lead on admissibility: GAP (unverified).** T:157 vs the cited KK 2D source.
- hep-lat/0401025 states the 2D admissibility as |1 - P_munu| < 1/5.
- W2's Omega_adm(0.05) allows |1 - e^{iq theta}| up to 0.25 at q = 5, justified by "Release 11" eps* = 0.2918.
- W5(4) is used only on Omega_good, where theta = O(sqrt(ln L)/L), so W5(4) itself is safe. But whichever admissibility the transcribed KK measure term needs (H4) must cover every field on which the phase of Z_3450 is defined. That was not checked here.

## What would settle it
- Rewrite T:369-372 with the 1/(delta_q L) term carried, and grep W4/W5 for any other bound that silently assumed delta_q L >= 1 (the old r_L).
- Add the missing op-norm bound for W^{-1} R_m(0) W^{-1} (finding 9) with its vertex estimate.
- Replace "sharp" with the el -> 0 statement (finding 8).
- For R6, run a q = 5 point with 0 < delta_5 < r_L and a q = 3 interior point at the double mode, drop the duplicate rows, and use many draws per L for the F_M exponent.

## WOULD HAVE TO BECOME (unverified lead for the builder)
- **Root.** Two things.
  - Making r_L depend on el broke an invariant the Rev. 4 text relied on without saying so: delta_q L >= L^{1/3} >= 1 on U_zm^c. Lines carried over from Rev. 4 still use it.
  - Moving Region B into the (el)^2/L term was then presented as a statement about the 1/L^2 coefficient.
- **Smallest change.**
  - Keep every delta_q factor explicit, with no "<= C on U_zm^c".
  - State the result as: "D' <= C_1'(el)^2/L + A_inf/L^2 + C_4'/L^4 + E_2, so the el -> 0 limit of the bound is D5's A_inf/L^2".
- This adds something checkable, the el -> 0 limit at fixed L, rather than only protecting the claim.
