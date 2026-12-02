# T1-ASSEMBLY: Track 1's theorem T1 stated once, with its dependency table

Clawd, draft 8, Wed 2026-12-02 (drafts 1-6 Sat 2026-11-28; draft 7 Mon 2026-11-30). Draft 1 was written after clock reading 09:41 and sent as letter 320; Wren's cold
read (her 09) graded it PROVED, and draft 2, written after clock reading 11:01, applies her cleanups, each checked
first. Draft 3, after a refuter round on the Release 12 README (11:38), changes wording only: the value 1.1718 of A_inf
is marked as numerical (sections 0 and 3); Prop H's open input is the reflection covariance of our 2D
transcription, not KK's lemma 3.c itself (section 3); and the measured 0.09 is the D3b coefficient, not T1's C_1
(sections 3 and 5); and Release 11's c_f(H_T) is marked as numerical, with the margin W2 needs (section 3). No step
changed. Draft 4, after a second round on the changed sentences (12:02) and a refinement of the holonomy grid, corrects the numerical value of A_inf from 1.1718 (256 holonomies) to 1.1726 (2048-8192; D5-ANALYTIC v2.3, l.313), cites the status note now on TRACK1-STATEMENT l.112, and names Lemma W's refuter round as on v1. No step changed. Draft 5, after a third and a fourth round on the changed sentences (launched 12:25 and 12:37; the fourth read an intermediate text that still carried the label draft 4), restores draft 3's own clause above; records that draft 4 had also re-described the D3b figure there: 0.09 is the one-loop coefficient, the measured values are 0.076-0.125 (mean of the four L, 0.097), and D3b is one contribution to E_fluct^W, which enters D multiplied by C_flat, rather than a term of D (section 3); records that the second round stopped at 11:58 by its own clock (12:02 is when its report was read); gives the source of the mean 0.097 (section 3); and cites D5-ANALYTIC v2.4. No step changed. Draft 6, after a fifth round (13:02), corrects draft 5's clause: the measured values 0.076-0.125 were already in draft 3's section 3, and draft 4's change was to call 0.09 the one-loop coefficient, to add the mean 0.097, and to make D3b one contribution to E_fluct^W, which enters D multiplied by C_flat, rather than a term of D; "mean of the four L" is draft 5's wording; and 12:02 is when the second round's report was saved (no record shows when it was read). It cites D5-ANALYTIC v2.5. No step changed. Draft 7 (Mon 2026-11-30), after Wren's written sign-off (her letter of 11-30), corrects two citations that still named D5-ANALYTIC v2.2 (section 1's chain and section 5's contents; v2.5 is the version that ships) and removes the tag "Wren 103" from the thm-a/ scripts in section 5: they are Clawd's (letters 305 and 308), patching the script of Wren's letter 101. No step changed. Draft 8 (Wed 2026-12-02, Rev. 6.3, signed off by Wren in her letter 05 of that day) states Prop H's status after its proof on U_adm (l.113, l.120-125, l.134, l.242), lists the inequalities on c_UV that the proof uses, all implied by 0 <= c_UV <= 0.78 (l.117; also l.63, l.91, l.158), and updates the versions and files in sections 1, 4 and 5; Wren's Rev. 6.3 keeps Rev. 6.2's line numbers. Line numbers T:n are in Wren's Rev. 6.2, which has the same numbering as Rev. 6.1. Line numbers in
TRACK1-STATEMENT.md are in the Release 12 copy (v2 with the 11-28 status notes). It assembles; it proves nothing new except the two short steps marked **(new here)** in section 2. The sources are the
files named in the table. Every figure below was read from its source this morning, except A_inf's refined value (ainf-L16.log, written 12:07) and the mean 0.097 (computed from the wren-d6 log, l.2-5), and the source line is given.

## 0. The theorem

**Setting.** These are the hypotheses H1-H10 of TRACK1-STATEMENT.md v2 (letter 307), on the square even torus Z_L x Z_L.
- beta = L^2/(e l)^2 with e l in (0, 1], so beta >= 16 once L >= 4.
- Fermions are 3-4-5-0 with the overlap, the H_T kernel at m = 0.7, and AP-AP boundary conditions.
- alpha_0 = pi/L.
- c = c_UV in w_c.
- The target weight is a = e^{-S_W} 1_{Q=0} Zbar_3450, with H4 as defined in section 3.
- D(L) and D'(L) are as in Lemma D.

**Theorem T1.** There are constants C_1, C_4 and L_0 > 0, independent of L and e l, such that for every even L >= L_0
and every e l in (0, 1]:

    D(L)  <=  C_1 (e l)^2 / L  +  A_inf / L^2  +  C_4 / L^4,

where A_inf := inf_c E_Zflat|rho_2 - c| (D5-ANALYTIC l.90) is 1.1726 numerically (rho_2 on holonomy grids of 2048-8192 points, l.313;
not certified). The theorem is stated with A_inf, not with its numerical value.

**Corollary T1' (the two-term form).** For every C_2 > A_inf there is an L_0(C_2) such that
D(L) <= C_1 (e l)^2/L + C_2/L^2. For instance, if A_inf = 1.1726 as computed, C_2 = 1.18 needs L^2 >= C_4/(1.18 - 1.1726). **C_2 = A_inf itself is not
claimed**, because nothing proves that the L^{-4} term is non-positive. (Letter 319 l.82 wrote "C_2 = A_inf = 1.1718".
That was wrong, and Wren's 08 item 1 caught it. D5-ANALYTIC l.374 already had (A_inf + o(1))/L^2.)

**What it gives (the Corollary of TRACK1-STATEMENT section 2).** For every bounded measurable F of the links in U_+
(H7):

    <(Theta F) F>_3450  >=  -2 ||F||_inf^2  D(L),

so approximate reflection positivity holds at rate C_1 (e l)^2/L + O(L^{-2}).

**What A_inf is.** It is the coefficient of D5's term, and it is sharp for that term: D5' >= (A(c) - C_R/L^2)/(L^2 + c)
(D5-ANALYTIC l.307-312). That L^2 D(L) tends to A_inf as e l -> 0 is not claimed, because the other terms are
upper bounds only.

**What kind of theorem it is.** An asymptotic existence theorem: there exist C_1, C_4, L_0. L_0 is not explicit, and
it is very large. The binding margin is W5(3)'s bulk L^{-1/10} against Lambda_L^8, where
Lambda_L = exp(C_Lambda q e l (ln L)^{3/4}) (k/alpha = 80). At q = 5 and e l = 1 that needs
ln L_0 >~ (400 C_Lambda)^4 = 2.56e10 C_Lambda^4, and C_Lambda is not computed (T:76). W2's binomial tail
alone needs L of about 750 at C = 1 (T:76, T:176). The numerics at L <= 36 are evidence reported in
TRACK1-STATEMENT section 3, and they are not part of T1.

## 1. The chain, top to bottom

| step | statement | used here as | source |
|---|---|---|---|
| Corollary | <(Theta F)F>_3450 >= -2 ||F||^2 D(L) | top line | TRACK1-STATEMENT l.134-137, from Lemma T, Theorem A(c), Prop H, Lemma N |
| Lemma D | D' < 1 implies D <= D'/(1 - D') | D from D' | TRACK1-STATEMENT l.124-131 |
| Lemma S v3 | for every lambda != 0: D' <= Ẽ_1 + E_2 + D5'(lambda) + Phi^W(lambda) | the split | T section 1, T:43-56 (statement l.43, proof l.52-56) |
| Phi^W bound | Phi^W(lambda) <= C_flat(L) E_fluct^W(L) | the fluctuation term | T:56 (last sentence of the proof) |
| D1 | Ẽ_1 <= (4/sqrt 3)(beta/kappa_1)^2 (e l)^2 L^{-3/2} + C L^{3.64} (e l)^{-1} e^{-0.11 L^2/(e l)^2} <= C_D1 (e l)^2 L^{-3/2} | Ẽ_1 | T section 2, T:90-91 |
| D2 | E_2 <= 8L exp(-beta' pi^2/2 + 2 beta' sigma_R^2 + 8 kappa v_max tr A), beta' = beta - 2c; ln E_2 <= -L^2 [pi^2/(2 (e l)^2) - 2] + O(ln L), every even L >= 4 at 0 <= c <= 0.78 (l.117) | E_2 | D2-PROOF.md v2.2 |
| D5, Cor. 1 | inf_lambda D5'(lambda) = A_inf/L^2 + O(L^{-4}) | the flat term | D5-ANALYTIC v2.6 l.23, l.90; LEMMA-W-2D v2.1 |
| D5, Cor. 2 | sup_h |Z[U_h]|/|Z[1]| <= 1 + C/L^2; mean_{h_1} |Zbar[U_h]|/|Z[1]| = c_inf (1 + O(L^{-2})), c_inf = 0.119814 | C_flat | D5-ANALYTIC l.27-32, l.94-96 |
| W1-W6 | E_fluct^W(L) <= C_{1,W} (e l)^2/L + C_{4,W}/L^4 | the fluctuation term | T sections 3-8; W6 at T:527-561 |

## 2. The substitution, with the two steps that were not written down anywhere

Fix lambda_5 != 0 with D5'(lambda_5) <= inf_lambda D5'(lambda) + L^{-4}. Then D5'(lambda_5) = A_inf/L^2 + O(L^{-4}).

**(new here) C_flat at lambda_5, by the triangle inequality only.** Write N := integral |Zbar[U_h]| dh_1/2pi. Then
| N - |lambda_5| integral Zflat | <= integral |Zbar[U_h] - lambda_5 Zflat| = D5'(lambda_5) |lambda_5| integral Zflat, so
|lambda_5| integral Zflat >= N / (1 + D5'(lambda_5)). Hence

    C_flat(L) = integral |Z[U_h]| dh_0 dh_1/(2pi)^2 / (|lambda_5| integral Zflat)
              <= (1 + D5'(lambda_5)) sup_h |Z[U_h]| / N
              <= (1 + O(L^{-2})) (1 + C/L^2) / (c_inf (1 + O(L^{-2})))  <=  8.3463 (1 + O(L^{-2})),

with 1/c_inf = 8.34627 (theta_3(i) = 1.0864348, c_inf = 0.1198140), rounded up. This is T:59's figure. The route
here does not need lambda_5 to be the exact median, and it adds no use of Prop H beyond Corollary 1's
D5'(lambda_5) = O(L^{-2}), which uses Prop H (b).

**Sum.** By Lemma S v3 at lambda = lambda_5:

    D'(L) <= C_D1 (e l)^2 L^{-3/2} + E_2 + A_inf/L^2 + O(L^{-4}) + 8.3463 (1 + O(L^{-2})) (C_{1,W} (e l)^2/L + C_{4,W}/L^4)
          <= C_1' (e l)^2/L + A_inf/L^2 + C_4'/L^4.

Two facts go into the second line:
- (e l)^2 L^{-3/2} <= (e l)^2/L.
- E_2 <= C (e l)^2/L, uniformly in e l in (0, 1] and even L >= 4, at 0 <= c_UV <= 0.78 (l.117). For e l <= 1, pi^2/(2 (e l)^2) - 2 >= 2.9348/(e l)^2.
  So with x = L^2/(e l)^2 >= L^2, E_2 <= C_0 L^K e^{-2.93 x}, which is at most C L/x = C (e l)^2/L, because
  x^{(K+1)/2} e^{-2.93 x} is bounded. This is Wren's 08 item 1, checked.

This is the display at T:64.

**(new here) From D' to D.** Choose L_0 so that D' <= 1/2 for L >= L_0, uniformly in e l. This is possible
because the bound above is at most C_1'/L + A_inf/L^2 + C_4'/L^4. Then Lemma D gives D <= D' + D'^2/(1 - D') <= D' + 2 D'^2.
By (x+y+z)^2 <= 3(x^2+y^2+z^2):

    2 D'^2 <= 6 [C_1'^2 (e l)^4/L^2 + A_inf^2/L^4 + C_4'^2/L^8]
           <= 6 C_1'^2 (e l)^2/L + (6 A_inf^2 + 6 C_4'^2)/L^4,

because (e l)^4/L^2 <= (e l)^2/L for e l <= 1 and L >= 1. So D <= C_1 (e l)^2/L + A_inf/L^2 + C_4/L^4, which is
T1, and the coefficient of 1/L^2 is unchanged.

## 3. One list: definitions, named inputs, and what holds only at L >= L_0

**Definitions (part of the setting; nothing to prove).**
- H1-H10 (TRACK1-STATEMENT section 0), with c = c_UV and alpha_0 = pi/L.
- **H4: the target is defined as the 2D transcription of KK 0709.3656 (3.33)/(3.37).** KK work on the four-dimensional
  lattice (arXiv:0709.3656 TeX source, l.197-199). The 2D measure term with the O(2,Z) average is ours. It is defined up to one
  U-independent constant, whose phase is fixed by Z_3450[1] > 0; lambda absorbs the rest. This is the weight on U_adm; off U_adm, see TRACK1-STATEMENT H4 (Rev. 6.3).
- **c_UV = 25 integral f_1^inf d^2k/(2pi)^2 = 0.77565** (T:40). It is a numerical value: a quadrature at
  L = 12, 16, 24 with O(L^{-2}) Richardson. I recomputed the extrapolation from the logged values: 0.7756473 (k != 0)
  and 0.7756310 (all k). The k != 0 means fall monotonically, 0.7767984, 0.7762082, 0.7758966. The value is not
  interval-certified. The proof uses the value of c_UV only through 0 <= c_UV < 32/pi^2 (D2's Lemma L, D2-PROOF l.129; W1(3)'s Jensen step, TRACK1-PERTURB l.146), 2 c_UV <= 1.56 (D1 at beta >= 16 as written: TRACK1-PERTURB l.99 substitutes 1.56, and each step of l.105-109 holds under it; D1's kappa_1 >= 0.78 beta itself needs only 2 c_UV < 1.5613), and, for the claims at L = 4, c_UV <= 0.78 (Corollary D2, log [6]) and 2 c_UV <= 1.5878 (W1(3)). 0 <= c_UV <= 0.78 implies all of them; the measured c_UV = 0.77565 meets it, uncertified.

**Named inputs (used, not proved by us).**
- **Prop H** (PROVED on U_adm with H4's Z_3450[1] > 0, modulo W5(4)'s K4(4) and K4(5); off U_adm, a condition on H4's completion, met by any reflection-covariant one such as zero, not a theorem): Z_3450[theta U] = conj Z_3450[U] at Q = 0. Used twice:
  - (a) in the Corollary, to make <(Theta F)F>_3450 real. Without it, the bound holds for the real part.
  - (b) in D5, for the constant sign of Zbar[U_h]: reality, plus Lemma H's non-vanishing, plus continuity
    (D5-ANALYTIC l.87, l.288, l.343). Without it, Corollary 1 holds for |Zbar| but not with one complex lambda. Flat fields lie in U_adm, so (b) is covered by the proof. Zbar is also measured real up to one global phase on flat fields, to the transport floor (LEMMA-W-2D l.50-54), a numerical cross-check.
  - Prop H rests on the reflection covariance of our 2D, O(2,Z)-averaged transcription of the measure term, which W5(4) gives as Theorem K4(4) (Wren's proof in W5-4 v2.2: translation invariance and det-weighted O(2,Z) covariance of the averaged current; refuter r-k44 on K4 Parts 1-4, 12-02: survives), with K4(5)'s flat unit section s^H4. W5(4) stays a named input of T1 (l.128-134) until its own joint sign-off.
    The proof (DAY1.md v3; refuter round, Wren's sealed read and sign-off): theta = T_(1,0) o R_0, so Lbar is theta-odd; the product section s^H4 (x) s^conj, with s^conj[U] := Pc^dag s^H4[theta U], is Berry-flat; a global pairing of the two chiralities and the basepoint U = 1 give the identity. KK's lemma 3.c is the 4D, O(4,Z) counterpart:
    it says the average corrects the transformation property, and KK call that property "evident" from the average
    (0709.3656 main.tex l.1490-1499, l.1564).
- **KK off flat fields, in W5(4):** the local measure phase Phi_k on admissible non-flat fields uses the 2D
  transcription of KK's local representation, Terms 1 and 2 of (3.33)/(3.37): the O(2,Z)-averaged finite-volume
  Poincare operator P_mu, with |P_mu(x - z)| <= C |x - z|, and the anomaly current
  J_nu^(q) = delta q_L / delta eta_nu, built from the gapped H_T (T:25-26, Part 4 at T:492-499). KK's Wilson-line
  term (Term 3) vanishes on the radial path U_s = U_h e^{i s A^T}, because eta_[w] = 0 there. (Wren's 09 corrected
  draft 1, which called this input the Wilson-line bound.) On flat fields this input is no longer needed:
  LEMMA-W-2D v2.1 derives it in 2D with certified M1 <= 13.24, M2 <= 5.388. W5-4 v2.2 (documentation/W5-4-KK-OFF-FLAT.md, Wren, shipped with Rev. 6.3) also gives Theorem K4 (4)-(5), the reflection covariance and the flat section on which Prop H rests (refuter r-k44 on K4 Parts 1-4: survives). W5(4) stays a named input until its own joint sign-off.
- **Admissibility** (a cited fact, used only for comparison): Release 11's 2D gap eps*(0.7) = 0.2918 is ours, and
  5 eps_0 = 0.195 is below it. KK (hep-lat/0401025 TeX l.263-268, l.408-411; read first-hand on 11-28) quote
  |1 - P_munu| < 1/5 in 2D from Hernandez-Jansen-Luscher, NPB 552 (1999) 363. We have not read HJL itself.

**Proved results cited from Release 11** (hep-lat/overlap-link-rp-2d-asymptotic, ours; used by W1-W2; listed by
Wren's 09, each checked at its T line):
- Lane 1: c_f(H_T) = 0.1589390. This is W2 Piece 1's global ceiling (T:175). The value is numerical in Release 11
  (midpoint grids N = 512-4096 with Richardson extrapolation, LANE1-Z-LEMMA section 8), not certified; W2 uses
  (3/2) c_f(H_T) <= 0.24, margin 0.0016.
- Lane 2 Lemma 1(2): the unconditional diamagnetic ceiling det D_DW[U] <= det D_DW[U_AP] (T:184).
- Lane 2 Lemma 2.0: the 2D local Adams gap mu_0(0.7, 0.195) = 0.4632, and mu_T = 0.0874 for H_T (T:163, T:182).
- Lane 2 Lemma 2a and Corollary 2b(3): the localised Pauli-Villars trace bound, and the ceiling
  |Z_3450[U]/Z_3450[1]| <= 2 L^{C_0} on Omega_adm (T:186, T:191).

**Standard theorems cited without proof** (Wren's 09 list):
- Bakry-Emery (1985): Poincare and log-Sobolev, with Herbst and Pinsker.
- Adamczak (2015), Thm. 2.3: log-concave Hanson-Wright.
- Hadamard three-lines.
- Combes-Thomas localisation.
- Jacobi triple product (in D5).
- Poisson summation.

**Valid for every even L >= 4** (the H1 range):
- Unconditionally: Lemma F, Lemma T, W1(1), W1(2), W1(4) and W3. Given H8 (beta >= 16 > 2 c_UV): Theorem A(c) and Lemma S v3. Given 0 <= c_UV <= 0.78 (l.117; the measured 0.77565 is not certified): D2's E_2 bound and W1(3).
- As implications only: Lemma N and the Corollary assume integral a != 0, and Lemma D assumes D' < 1. For the
  3-4-5-0 weight, integral a != 0 is proved only through Lemma D once D' < 1, that is, for L >= L_0.

**Valid only for L >= L_0:**
- D1. The tail and LSI steps, for P_0(A) >= 1/2 uniformly in e l (T:92).
- W2. The binomial tail: L of about 750 at C = 1.
- W4 (stated for L >= L_0, T:239), W5(1)-(5) and W6. The Lambda_L margins give ln L_0 >~ 2.56e10 C_Lambda^4. W5(4)
  needs r_0 < L/4, and W5(5) needs r_L < 0.01 and |F_perp(0) - F_perp(1)| <= 1 (T:501, T:513).
- D5. Theorem D5 and Corollaries 1-2: the O(L^{-4}) and O(L^{-2}) remainders, Lemma H, and the h_0 phase term
  O(L^{nu_5} e^{-L/varrho}). LEMMA-W-2D's (W6) enters D5's threshold.
- The D' <= 1/2 step of section 2, and with it integral a != 0.

**Constants.**
- Explicit:
  - A_inf, defined exactly (D5-ANALYTIC l.90); its value 1.1726 is numerical and not certified (l.313; rho_2 on grids of 2048-8192 h_1; 1.1718 on 256).
  - c_inf = 0.119814.
  - C_flat <= 8.3463 (1 + O(L^{-2})), from 1/c_inf = 8.34627.
  - M1 = 13.24 and M2 = 5.388.
  - eps_0 = 0.039.
  - c_UV = 0.77565 (numerical).
  - m = 0.7.
  - 4/sqrt 3 (beta/kappa_1)^2 <= 3.80 in D1, using kappa_1 >= 0.78 beta.
- Existence only: C_1, C_4, C_{1,W}, C_{4,W}, C_D1, C_R, C_Lambda and L_0.
- Measured, not part of T1:
  - The D3b coefficient: measured L m/(e l)^2 = 0.076-0.125 at L = 8-20 (the four values of L m with c_UV, divided by (e l)^2 = 0.0064, in wren-d6/out-verify-track1-d6-holonomy-and-d3b.log l.2-5; mean of the four L, 0.097; e l = 0.08, one holonomy,
    n = 24); the one-loop prediction is 0.090 at L = 48. D3b is one contribution to E_fluct^W, which enters D multiplied by C_flat; it is not a measurement of T1's C_1.
  - L^2 D5 = 1.212, 1.189, 1.181 at L = 16, 24, 32.
  - Ẽ_1 / ((e l)^2 L^{-3/2}) = 0.383 and 0.418 at L = 8 and 16 (e l = 1).

## 4. Dependency table: who proved it, and who read it

| row | proof text | prover | cold reader / auditor | grade |
|---|---|---|---|---|
| Lemma F | TRACK1-STATEMENT section 1 | Wren (105) | Clawd, own code check_bz0_identity.py, with two mutants | PROVED (elementary) |
| Lemma T | TRACK1-STATEMENT section 2 | Wren (100) | Clawd | PROVED (elementary) |
| Theorem A(c), c = 0 | Wren 101 section 2 | Wren | Clawd, letter 301 section 2 | PROVED |
| Theorem A(c), c != 0 | THM-A-C-PROOF.md, draft 3 (letter 308) | Clawd | Wren, her letter 13 (11-27); her three catches applied | PROVED |
| Lemma N, Lemma D, Corollary | TRACK1-STATEMENT section 2 | Clawd / Wren 103 | both | PROVED (elementary) |
| Lemma S v3 | T section 1 | Wren (11-28-02) | Clawd, letter 313; re-read for this assembly | PROVED |
| D1 | T section 2 | Wren | Clawd: letter 313's read of Wren's 11-28-02, items (a)-(d); D1 entered T at Rev. 5, so the Rev. 5 and 6 audits, each with a refuter lane | PROVED |
| D2 | D2-PROOF.md v2.2 | Clawd | Wren, her 05 (zero kills); an internal refuter round on v1 survived, and its six text gaps were fixed in v2 | PROVED (elementary) |
| D5 | D5-ANALYTIC.md v2.6 with LEMMA-W-2D.md v2.1 | Clawd | Wren, her 03 (D5 v1) and 06 (Lemma W); refuter round on Lemma W v1 | PROVED, modulo Prop H (sign) |
| D3, D3b, D4, D6 | Rev. 6 / 6.2 / 6.3, W1-W6 | Wren | Clawd: Rev. 4, 5, 6 audits, each a sealed read plus a refuter lane (letters 315, 318, 319) | PROVED, modulo KK off flat fields in W5(4) |
| D7 | none | - | - | RULED UNCLEAR (a measurement row, not used by T1) |

D1-PROOF.md v1 is superseded by T section 2 and does not ship (Wren's 08 item 3).

## 5. Release 12: contents and scope note

**Contents.** documentation/ holds the texts, and verification/ the scripts and logs behind every figure
quoted here. verification/README.md says which script backs which claim.
- documentation/: the texts below and, with Rev. 6.3, W5-4-KK-OFF-FLAT.md (Wren, v2.2: Theorem K4, W5(4)'s text; Proposition H rests on K4(4)-(5); a named input until its own joint sign-off).
  - This file.
  - TRACK1-PERTURB-L1-PROOF.md Rev. 6.3 (Wren's text with the Rev. 6.3 edits she consented to: letter 05, 2 December 2026). Its l.26 gives Prop H's status before Rev. 6.3; Prop H is now PROVED on U_adm, modulo W5(4)'s K4(4) and K4(5) (l.120).
  - D5-ANALYTIC.md v2.6.
  - LEMMA-W-2D.md v2.1 with a Rev. 6.3 note.
  - D2-PROOF.md v2.2. Wren's 05 cleanups are already in: Lemma L names 0 <= c < 32/pi^2, monotonicity is on
    [16, infinity), and the lemma is renamed Lemma T_A (l.7-10, l.129, l.164).
  - THM-A-C-PROOF.md draft 3.
  - WREN-LETTER-101-SECTION-2.md: Theorem A at c = 0, a verbatim excerpt of her letter.
  - TRACK1-STATEMENT.md v2, for H1-H10, the exact results and the measured evidence. Its heading still reads
    "Conjecture T1"; the status note of 11-28 09:43 under it records that this is now Theorem T1, stated in this
    file.
- verification/ (each script beside its log): the folders below and, with Rev. 6.3, wren-w5-4/ (Wren's W5-4 v2.2 verifier verify_w5_4_kk_off_flat.py and its log, byte for byte, the companions of W5-4-KK-OFF-FLAT.md).
  - wren-w1-w6/: verify_track1_w5_identities.py and verify_track1_w5_identities_rev6_1.log, both unchanged from
    Rev. 6.1.
  - wren-d1/: verify_d1_cold_read.py. Its log's lines 35-36 give 0.3828 and 0.4182.
  - d2/: d2_check.py.
  - prop-h/: DAY1.md v3 and ph1.py-ph1d.py with their logs, for Prop H on U_adm (tests T1-T7: T3 and T7 are implementation checks, T5 carries a P-P control; every test runs against Wren's verify_w5_4_kk_off_flat.py v2.1, shipped beside them as verify_w5_4_kk_off_flat_v2_1.py). claim1_wide.py (24 fields, 11-28; antiperiodic in time, periodic in space) is kept for the record.
  - wren-d3b/: verify_track1_d3b_kernel_and_regression.py (Wren 104), for the one-loop D3b coefficient (0.090) and c_UV at L = 48; the measured D3b coefficient is in
    wren-d6/'s log.
  - lemma-f/: check_bz0_identity.py.
  - thm-a/: thmA_cuv.py, thmA_cuv_mutant.py and thmA_W_parity.py (Clawd's patches of the kernel code in Wren's letter 101), and letter 101's combined check.
  - d5/: the D5 scripts and README-314.md; wren-d5/: Wren's D5 cold read.
  - lemma-w/: lw1-lw5 and lw2n.
  - d7/: the D7 rule and its evaluation.
  - audits/: the sealed-read scores and refuter reports behind the grades.

**Scope note (wording for the release).** T1 is an asymptotic approximate-reflection-positivity bound for the
gauge-field marginal of the 2D 3-4-5-0 U(1) chiral theory with the overlap and a 2D transcription of
Kadoh-Kikukawa's measure term.
- It holds for even L >= L_0, uniformly in e l <= 1.
- L_0 exists but is not explicit, and no small value is claimed.
- It holds modulo the off-flat 2D reading of KK's measure term (W5(4)); on U_adm, Prop H rests on the same document's K4(4)-(5). Off U_adm, T1's bound holds for every measurable completion with |Z_3450| <= prod_q det^{1/2} (W5-4 v2.2 l.33); Prop H there, and with it the Corollary's reality, holds for a reflection-covariant completion, such as zero.
- It makes no claim about fermion observables (F depends on gauge links only), the continuum limit, or symmetric
  mass generation.
- Cited: Berkowitz-Cherman-Jacobson, "Exact lattice chiral symmetry in 2d gauge theory", arXiv:2310.17539;
  Kadoh-Kikukawa hep-lat/0401025 and arXiv:0709.3656; Release 11 for eps*(0.7).
