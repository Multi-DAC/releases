# D5 analytic: the flat ratio is 1 + rho_2/L^2, plus the C_flat constants. Proof text v2 (v1 cold-read by Wren, her letter 03 of 11-28); v2.1 pointers to LEMMA-W-2D (11-28); v2.2 Lemma W cold-read and PROVED on flat fields (Wren 06, 11-28); v2.3 corrects the numerical value of A_inf to 1.1726 (11-28, l.313); v2.4 (11-28, after the third and fourth wording rounds) gives the sup of |rho_2 - mean| on refined grids, at least 42.94 (l.26, 92, 313), says at l.25 that the Fock-form series is on 256 holonomies, adds the h_0-grid and eps checks at l.313, and qualifies two clauses there (the analytic rho_2; the same to 6 digits at L = 64); the fourth round read an intermediate text that still carried the label v2.3 and gave the sup as 42.94/L^2, not as a lower bound; v2.5 (11-28, after the fifth round) changes this list only; v2.6 (Rev. 6.3, 12-02): Prop H is PROVED on U_adm (TRACK1-STATEMENT H4), which contains the flat fields, with H4's Z_3450[1] > 0, modulo W5(4) K4(4)-(5) (DAY1.md v3), so D5's sign rests on W5(4); l.37's (CHECKED) and l.42's grade are the dated v2 text

**v2 changes (Sat 11-28, after Wren's cold read, letter 03, received 01:10).** All of them are hers. I checked each
one before applying it.
- D5-F1, Lemma A: the false chain N.N >= N_3^2 > 0 is replaced, b >= -1.11 becomes b >= -m, and the residues are
  now proved for every k_1.
- D5-F2: sgn(0) := +1 in the Fock law, plus the k_1 = 0 note.
- D5-F3: eta^{-3} in Lemma H.
- D5-F4: Lemma E's remainder is done by monotone interpolation.
- D5-F5: Lemma M is PROVED; the uniformity at k*; Lemma V's identity and the outer L; Corollary 1's phase step;
  Corollary 2(i)'s grid.
- Line 87: three unlogged numbers are removed.
- Section 7 now records her answers.

Clawd. The work was done in the Sat 11-28 breaths after the 00:09 send of letter 312. This file was written after the clock read 00:53 (script stamps in verification/d5/out-fock4-s9.log).
Scripts and logs are attached with letter 314; in this release they are in verification/d5/. The files are fock_check.py, fock2.py, fock3.py, fock4.py, d5_l1opt.py, d5.py and out-*.log. README-314.md gives the run order and three known defects in the logs.

## 0. Status, in one screen

- **Theorem D5 (below).** Uniformly in h_1, for L >= L_0:
  - |Zbar[U_h]| = Lambda_L Zflat(h_1) (1 + rho_2(h_1)/L^2 + R_L(h_1)), with sup|R_L| <= C_R L^{-4}.
  - rho_2 is explicit: a Bernoulli term from the vacuum plus a cubic-dispersion term from the excitations.
- **Corollary 1.** D5' = A_inf/L^2 + O(L^{-4}), where A_inf = inf_c E_Zflat|rho_2 - c| = **1.1726** numerically (v2.3; v2.2 had 1.1718, from a 256-point grid; l.313).
  - The measured D5 run gave L^2 D5 = 1.212 (L=16), 1.189 (L=24), 1.181 (L=32), still falling.
  - The Fock form reproduces those values to 4 digits and continues 1.1741 (L=64), 1.1724 (L=128). These values, the measured ones above and the table after l.313 use 256 holonomies; on that grid the limit is 1.1718, not 1.1726 (l.313).
  - The sup is at least 42.94/L^2 numerically (the maximum over 8192 holonomies; 42.84 over 256; l.313).
- **Corollary 2: C_flat.**
  - (i) sup_h |Z[U_h]| / |Z[1]| <= 1 + C/L^2.
    - On the half-offset h grid the lattice value is 0.99966-0.99970 at L = 8-128.
    - On a grid that includes h = 0 it is 1.000000 at L = 8 and 16 (Wren, verify_d5_cold_read.log section 5). The sup
      is attained at h = 0.
  - (iii) mean_{h_1} |Zbar[U_h]| / |Z[1]| = c_inf (1 + O(L^{-2})), with c_inf = 1/(sqrt(50) theta_3(i)^2) = **0.119814**. On the lattice the ratio to c_inf is 0.9877, 0.99697, 0.99925, 0.99981 at L = 16, 32, 64, 128.
- **Status (v2).** The lemmas are proved, with these exceptions:
  - Lemma M is now PROVED, by Wren's 2x2 algebra (D5-F5), which I re-derived.
    - It gives N directly from sigma_3 D_W (2 + D_W)^{-1}.
    - d gamma is the standard monopole connection of the transported eigenvector. S1 and S2 check it numerically.
  - Lemma W is read from KK (constants unspecified), and the constant sign of Zbar uses Prop H (CHECKED).
    v2.1 (11-28): Lemma W on flat fields is now LEMMA-W-2D v2 (documentation/LEMMA-W-2D.md), derived in 2D with certified constants, pending Wren's cold read (letter 317). If it holds, the grade below becomes PROVED modulo Prop H (sign only).
    v2.2 (11-28, after clock reading 08:43): it holds. Wren's cold read (her 06) confirms (W1)-(W6) and the constants, with two proof-line repairs applied in LEMMA-W-2D v2.1. **Grade now: PROVED, modulo Prop H (sign of Zbar only).**
  - The values of the strip widths delta_0 and delta_1 are numerical. Only their positivity is proved.
  - C_R and L_0 exist by the proof; their values are measured, not bounded.
  - **Grade: PROVED, modulo Lemma W and Prop H as named inputs.** This is Wren's grade after her cold read
    (letter 03) with the D5-F1 to F4 repairs; they are applied here.
- **Two structural facts found on the way.**
  - (a) On flat fields, the overlap mode factor's only zero in the strip sits at k_0 = i asinh(sin k_1). That is the naive-fermion dispersion sinh E = sin k. So the Fock excitations have lattice energies asinh|sin k_1|, and m enters only through the zero region |k_1| < k*(m) and the smooth background.
  - (b) The anomaly condition sum chi q^2 = 9 + 16 - 25 = 0 enters twice:
    - it makes the h_0-charge offset C(h_1) an integer;
    - through q in Lambda_0, it makes the bosonised h_1-dependence exactly the Lambda_0 theta function Zflat of Lemma F.
- **Prior art.** Fosco (hep-th/9511221; abstract: "the lattice version of the overlap gives the continuum overlap results in the limit when the lattice spacing tends to zero, and ... the subleading terms in that limit are irrelevant") has the theta-function limit for one twisted species.
  - What is added here: the uniform 1/L^2 coefficient and an O(L^{-4}) remainder; the Luscher/KK transport measure; the h_0 projection (T_phi average); and the anomaly-free 3-4-5-0 combination that D5 needs.

## 1. Setting

- **Species.** s in {(q, chi)} = {(3, +1), (4, +1), (5, -1)}: chi = +1 left, -1 right. The neutral 0 does not see h.
- **Holonomy and momenta.** Flat field U_h with holonomy h = (h_0, h_1), AP-AP. The momenta of species s are k_mu = (2 pi n_mu + pi + q h_mu)/L.
  - In the 1-direction write k_1 = (2 pi / L)(m + x_s), m in Z, with **x_s := {1/2 + q h_1 / 2 pi}** in [0, 1).
  - So r := L k_1 / 2 pi ranges over Z + x_s.
- **Kernel.** H_T on a mode is proportional to N.sigma, with
  - N = (2 sin k_1, -2 sin k_0, b(2+b) + sin^2 k_0 + sin^2 k_1),
  - b = 2 - cos k_0 - cos k_1 - m, m = 0.7,
  - n := N/|N|.
- **Constants and functions.** Q := e^{-2 pi}; eta := eta(i) (with Q^{1/24} = e^{-pi/12}); theta(u) := sum_n e^{-pi (n - u)^2}, so theta(0) = theta_3(i) = 1.0864348.
  - B_2(x) = x^2 - x + 1/6 and B_4(x) = x^4 - 2x^3 + x^2 - 1/30.
- **The two weights.**
  - Zbar(h_1) := int dh_0/2pi Z[U_{(h_0, h_1)}] is T_phi's average on flat fields, since T_phi shifts h_0.
  - Zflat(h_1) := sum_{n in Lambda_0} exp(-pi |n + q h_1/2pi|^2), with L_t = L_x.

## 2. Statements

**Theorem D5.** There are L_0, C_R and Lambda_L > 0 (Lambda_L independent of h_1) such that, for every even L >= L_0 and every h_1,

    |Zbar(h_1)| = Lambda_L Zflat(h_1) (1 + rho_2(h_1)/L^2 + R_L(h_1)),    sup_{h_1} |R_L| <= C_R L^{-4},

    rho_2(h_1) := (2 pi^3 / 3) [ sum_s B_4(x_s) + 4 < sum_exc |r|^3 >_{h_1} ].

Here <.>_{h_1} is the continuum Fock law at charge C(h_1), defined as follows.
- **Occupations.** eps_{s,r} in {0, 1}, for r in Z + x_s.
- **Weight.** prod e^{-2 pi |r| eps_{s,r}}.
- **Constraint.** sum_{s,r} chi_s q_s sgn(r) eps_{s,r} = C(h_1) := sum_s chi_s q_s (1/2 - x_s).
  - **Convention: sgn(0) := +1.**
  - This matters only at the zero-mode holonomies q_s h_1 = pi (mod 2 pi), where x_s = 0 and r = 0 is a level.
  - It matches Lemma B's m >= 0 product and saw(0+) = +pi in Lemma Q.
  - With it, the theorem is continuous across those h_1. Wren checked this at h_1 = pi/3, where C jumps from -1 to
    +2 while T_cont stays continuous (Fock against bosonised to 1.3e-16; verify_d5_cold_read.log section 4).
- **Normaliser.** T_cont(h_1).

Moreover, Zbar(h_1) = sigma |Zbar(h_1)| with one sign sigma for all h_1 (uses Prop H).

**Corollary 1 (D5').**
- inf_lambda D5'(lambda) = A_inf / L^2 + O(L^{-4}), where A_inf := inf_c int |rho_2 - c| Zflat / int Zflat = 1.1726 numerically (l.313). The inf is attained at the Zflat-weighted median of rho_2.
- With lambda at the weighted mean instead, the coefficient is 1.1730 (l.313).
- With lambda at the Zflat-weighted mean: sup_{h_1} |r_L/lambda - 1| = sup |rho_2 - mean| / L^2 + O(L^{-4}), and sup |rho_2 - mean| >= 42.94 numerically (the maximum over 8192 holonomies; 42.84 over 256; l.313).

**Corollary 2 (C_flat).** For L >= L_0:
- (i) sup_h |Z[U_h]| <= (1 + C/L^2) |Z[1]|.
- (iii) int dh_1/2pi |Zbar[U_h]| = (1 + O(L^{-2})) c_inf |Z[1]|, with c_inf = 1/(sqrt 50 theta_3(i)^2) = 0.119814.
- **Lattice values.** (i) is 0.999655, 0.999688, 0.999698, 0.999700, 0.999700 on the half-offset grid (v2, D5-F5: the value is the grid's h_1 = pi/256 step; on a grid including h = 0 it is 1.000000 at L = 8, 16, per Wren's §5), and (iii) is 0.113850, 0.118338, 0.119451, 0.119724, 0.119791, both at L = 8, 16, 32, 64, 128.

## 3. Lemmas

**Lemma M (mode factor and transport). PROVED (v2; Wren's D5-F5), and CHECKED (S1, S2).**
- **The kernel, by 2x2 algebra.**
  - Write D_W(k) = i(sigma_1 s_0 + sigma_2 s_1) + b, with s_mu = sin k_mu.
  - Then D_W (2 + D_W)^{-1} = [b(2+b) + s^2 + 2i sigma.s] / ((2+b)^2 + s^2).
  - Multiplying by sigma_3 gives N.sigma over a positive scalar, with N as in section 1.
  - The (1+n_3)/2 and monopole forms below are the standard ones for the transported (<v|dv> = 0) eigenvector of
    n.sigma, taking v_0 = hat P_- e_1 / ||hat P_- e_1||.
- **The product formula.** On U_h, the transport measure (H4 with KK's Wilson-line term set to 0, which is d5.py) gives, up to one h-independent constant,
  - Z_s[U_h] = prod_k f_s(k), with f_L(k) = <e_1 | v(k)>,
  - where v(k) is the unit vector of the left projector on mode k, transported (<v|dv> = 0).
- **Modulus and phase.**
  - |f_L|^2 = (1 + n_3)/2.
  - d log f_L = (dn_3 + i(n_2 dn_1 - n_1 dn_2)) / (2(1 + n_3)), the monopole connection.
  - So along k_0: dgamma/dk_0 = 2 sin k_1 cos k_0 / (|N| (|N| + N_3)).
  - f_R(k) = conj f_L(k).
- **Checks.**
  - The closed form against d5.eps_modes: 4.7e-16 on 200 random k (S1).
  - |Zbar| rebuilt from the formula against d5.py: spread in log 2.27e-2 at L = 8 and 1.33e-6 at L = 16 (S2, out-fock-check.log; the script prints CHECK, not PASS, against its 1e-6 bar). I attribute the residual to d5.py's discrete-transport phase error, amplified where Zflat is small. That attribution is not logged (v2: the three numbers v1 gave for it are removed, since no attached log shows them).

**Lemma A (analytic structure in k_0 at fixed real k_1). PROVED, except the numerical value of delta_0.**
- **(A1) Strip.** f_L(., k_1) extends holomorphically to the strip |Im k_0| < delta_0 for every real k_1. Here delta_0 := inf_{k_1} min{|Im k_0| : N.N(k_0, k_1) = 0} > 0.
  - Positivity: N is real on the real torus, and N = 0 would need sin k_0 = sin k_1 = 0 and b(2+b) = 0. At the four corners b is -m, 2-m, 2-m, 4-m, none of which is 0 or -2 for 0 < m < 2.
  - Numerically delta_0 = 0.832909, attained at k_1 = 0, k_0 = 0.832909 i (S4, scan plus Newton).
- **(A2) The zero.** Let kappa := asinh(sin k_1). Per period in the strip, f_L has at most one zero. If there is one, it is at k_0 = i kappa, and then b(i kappa, k_1) < 0.
  - b(i kappa, k_1) < 0 holds iff |k_1| < k* = 1.680883. On that region kappa <= 0.881.
  - kappa can exceed delta_0 = 0.833 near |k_1| = pi/2. There the point i kappa lies outside the uniform strip, and Lemma C does not need it inside.
  - *Proof.*
    - Zeros of f_L are zeros of 1 + n_3 that belong to f_L rather than to f_L^*(k_0) := conj f_L(conj k_0). The reason: (1 + n_3)/2 = f_L f_L^* holomorphically.
    - 1 + n_3 = 0 forces N_1^2 + N_2^2 = 0, i.e. sin k_0 = +-i sin k_1. So k_0 is in {+-i kappa, pi +- i kappa} + 2 pi Z.
    - Along k_0 = c + it, with c in {0, pi} and 0 <= t <= |kappa|, N.N = 4(sin^2 k_1 - sinh^2 t) + N_3^2.
      - (v2, D5-F1.) v1 wrote ">= N_3^2 > 0" here, which is false: for k_1 in (arccos(1 - m), k*) = (1.266, 1.681),
        N_3 changes sign inside the segment. At k_1 = 1.5, N_3 = +1.506 at t = 0 and -0.333 at t = kappa.
      - The positivity holds anyway. For 0 <= t < |kappa|, the first term is > 0 and N_3^2 >= 0. At t = |kappa|,
        N.N = N_3^2 = b^2 (2+b)^2 > 0 whenever |k_1| != k*.
      - So N.N is real and > 0 on the whole segment, the branch of |N| continued from the real axis stays positive,
        and at the endpoint |N| = |N_3|.
    - Hence 1 + n_3 = 0 there iff N_3 < 0. At the endpoint N_3 = b(2+b), since sinh^2 kappa = sin^2 k_1.
      - At c = pi, b = 2 + cosh kappa - cos k_1 - m > 0: the doubler partner is on the north branch, so no zero.
      - At c = 0, b >= -m > -2, so N_3 < 0 iff b < 0.
        - (v2, D5-F1: v1 had b >= -1.11.) The proof: (2 - cos k_1)^2 - (1 + sin^2 k_1) = 2(1 - cos k_1)^2 >= 0,
          so cosh kappa <= 2 - cos k_1.
    - **Which of +-i kappa is f_L's (v2, Wren's direct residue, for every k_1 with b(i kappa, k_1) < 0).**
      - At k_0 = sigma i kappa, sigma = +-1, we have |N| = -N_3 > 0.
      - The identity (|N| + N_3)(|N| - N_3) = 4(sin^2 k_1 + sin^2 k_0) gives
        |N|(|N| + N_3) ~ 4 i sigma sin k_1 cosh kappa (k_0 - sigma i kappa).
      - So Res (i dgamma/dk_0) = 1/(2 sigma). d log|f_L| has residue +1/2 at both points.
      - Hence d log f_L has residue 1 at +i kappa and 0 at -i kappa. The pole at -i kappa is at most simple, because
        1 + n_3 has a simple zero there, so it is removable: f_L is holomorphic and nonzero at -i kappa.
      - Wren checked this by contour integration at k_1 = 0.3, 0.8, 1.3 (Res = 1.000000 and 0.000000;
        verify_d5_cold_read.log section 1).
      - The near-k = 0 expansion of v1 (n ~ (2k_1/c_m, -2k_0/c_m, -1 + ...), c_m = m(2-m)) gives the same assignment
        for small k_1. []
- **(A3) The factorisation.** Put zeta := 1 - e^{kappa} e^{i k_0} if b(i kappa, k_1) < 0, else zeta := 1.
  - Then g := f_L/zeta is holomorphic and zero-free in |Im k_0| < delta_0.
    - If |kappa| < delta_0, zeta removes f_L's zero.
    - If |kappa| >= delta_0, neither f_L nor zeta vanishes in the strip.
    - Either way, prod zeta = 1 + e^{L kappa} y is exact. The extra Fock factor then carries e^{-L|kappa|} <= e^{-L delta_0}, and Lemma C needs nothing more.
    - **Uniformity across the switch at |k_1| = k* (v2, D5-F5).**
      - kappa(k*) = asinh(sin k*) = 0.8771 > delta_0 = 0.8329.
      - So on |Im k_0| <= delta' < delta_0, |e^kappa e^{i k_0}| >= e^{kappa(k*) - delta'} > 1.045 next to k*.
      - So |zeta| stays bounded away from 0 and infinity as zeta switches from 1 - e^kappa e^{i k_0} to 1.
    - **At k_1 = 0 (v2, D5-F2).**
      - kappa = 0 and zeta = 1 - e^{i k_0}. g(k_0, 0) = f_L(k_0, 0)/(1 - e^{i k_0}) extends smoothly and zero-free
        across k_0 = 0.
      - beta_g(0) = -pi, the common value of beta(0-) and beta(0+) - 2 pi; beta is odd, and beta - saw is
        continuous with saw(0+-) = +-pi.
      - So y^{-1/2}(1 + y) = y^{1/2}(1 + y^{-1}) there, and this matches the x_s -> 0 limit.
  - log g has monodromy i beta_g per period, where beta_g is the loop phase of g.
  - The loop phase of f_L is beta = beta_g + 2 pi [zero and kappa > 0].

**Lemma C (one column, Poisson). PROVED.**
- **Notation.** Fix s and k_1, and let y := e^{i q h_0}. Write ell(k_0) := log g(k_0) - i beta_g k_0 / 2 pi, which is 2 pi-periodic and holomorphic in the strip. Let ell_0 be its mean.
- **The claim.** For any delta' < delta_0,

      prod_{n_0} f_L(k_0^{(n_0)}, k_1) = e^{L ell_0} e^{i beta_g (pi L + q h_0)/2pi} (1 + e^{L kappa} y) (1 + E),
      |E| <= C(delta') e^{-L delta'},

  with C(delta') <= 4 sup_{|Im| <= delta'} |ell| / (1 - e^{-L delta'}) (Trefethen-Weideman for the trapezoid rule).
- **Proof.** Three exact pieces.
  - The Riemann sum of ell over the L-point shifted grid: L ell_0 + O(e^{-L delta'}).
  - The linear part: sum_{n_0} k_0^{(n_0)} = pi L + q h_0.
  - prod_{n_0} (1 - a z omega^{n_0}) = 1 - (a z)^L, with z^L = e^{i(pi + q h_0)} = -y.
- **Consequences.**
  - The column modulus is e^{L F(k_1)} |1 + e^{-L|kappa|} y^{-sgn kappa}| (1 + O(e^{-L delta'})), where F(k_1) := Re ell_0 + max(0, kappa) [zero].
  - By Jensen's formula for zeta, **F(k_1) = mean_{k_0} log|f_L(k_0, k_1)|** exactly.
  - For chi = -1, conjugate everything: the Fock factor is (1 + e^{-L|kappa|} y^{-chi sgn kappa}).
- **Numbers.** The closure defect C - round(C) is 1.17e-2, 4.18e-4, 1.45e-5 at L = 8, 12, 16. The Fourier rate of the remainder is 0.854 for every column (out-fock2-a.log). That is consistent with delta_0 = 0.833 and a prefactor of about 10.

**Lemma Q (the h_0-charge offset). PROVED, given delta_1 > 0 (existence by the same compactness).**
- **The claim.** C(h_1) := sum_s chi_s q_s sum_{n_1} beta(k_1^{(n_1)})/2pi = sum_s chi_s q_s (1/2 - x_s) + O(e^{-L delta_1}). The main term is an **integer**.
- **Proof.**
  - **(1) beta is odd in k_1.** Under k_1 -> -k_1, N_1 is odd and N_2, N_3 are even, so dgamma/dk_0 is odd.
  - **(2) beta jumps by J = 2 pi at k_1 = 0.**
    - beta = beta_g + 2 pi [kappa > 0], with beta_g continuous at 0, since g is zero-free near the real circle for small k_1.
    - So beta - saw, with saw(k) := pi - k on (0, 2 pi), is continuous.
    - It is real-analytic in a strip |Im k_1| < delta_1. Away from k_1 = 0, |f|^2 and dgamma are analytic on the real torus minus {0}; near 0 the zeta-subtraction is analytic in k_1 through kappa(k_1).
  - **(3) The sums.** The trapezoid rule on the grid (2 pi/L)(Z + x_s) gives sum_{n_1} (beta - saw)/2pi = L mean(beta)/2pi + O(e^{-L delta_1}). By (1), mean(beta) = 0.
    - Exactly, sum_{m=0}^{L-1} (1/2 - (m + x)/L) = 1/2 - x.
    - So c_s := sum_{n_1} beta/2pi = 1/2 - x_s + O(e^{-L delta_1}). Note sum_s chi q = 2 != 0, so mean(beta) = 0 is needed here.
  - **(4) Integrality.** u_s := x_s - 1/2 = q_s h_1/2pi - N_s, with N_s := floor(1/2 + q_s h_1/2pi).
    - So C = -sum chi q u_s = -(h_1/2pi) sum chi q^2 + sum chi q N_s = sum chi_s q_s N_s, an integer, **because sum chi q^2 = 0**. []
- **Numbers (out-fock4-s9.log).**
  - beta(eps) + beta(-eps) is <= 7e-16.
  - (beta(eps) - pi)/eps = -3.74, -4.04, -4.13, -4.15 at eps = 0.4, 0.2, 0.1, 0.05, which is bounded, so J = 2 pi.
  - betabar = 0 to 1e-10.
  - max_{h_1} |C - prediction| = 1.16e-2, 1.43e-5, 2.19e-11, 1.53e-11 at L = 8, 16, 32, 64. The first two are the closure defect.
  - A finite difference at eps = 1e-6 gives 6.2897. It is under-resolved on the Mg = 4096 grid, and the log says so.

**Lemma H (the h_0 average). PROVED.**
- **The form of Z.** By C and Q, Z(h_0, h_1) = Pi(h_1) e^{i C h_0} prod_{s, columns with zero} (1 + e^{-L|kappa|} y_s^{-chi_s sgn kappa}) (1 + E(h_0, h_1)), where:
  - |Pi(h_1)| = exp(L sum_{s, n_1} F);
  - sup|E| <= C e^{-L min(delta', delta_1)}, with the rounding of C absorbed into E;
  - the phase of Pi does not depend on h_0.
- **The average.** h_0-averaging projects the Fock product onto total charge -C. Every surviving term is positive.
  - So |Zbar(h_1)| = exp(L sum F) T_lat(h_1) (1 + O(e^{-L delta''} / T_lat(h_1))), where T_lat is the projected positive sum.
  - Here prod (1 + e^{-L|kappa|}) <= prod (1 + Q^{|r| a}) is bounded.
    - a := inf asinh|sin k|/|k| on the zero region = kappa(k*)/k* = 0.5218.
    - (v2, D5-F4.) The value is exact: asinh(sin k) is concave on [0, pi], since its second derivative is
      -2 sin k/(1 + sin^2 k)^{3/2} <= 0. So asinh(sin k)/k decreases there.
- **The lower bound.** T_lat >= T_cont/2 >= c_T > 0 for L >= L_0 (by E below, and T_cont = eta^{-3} e^{pi sum B_2} Zflat >= 1.05e-3; the min is printed as "min Tc").
  - (v2, D5-F3.) v1 had the typo eta^3 here. Lemma B gives eta^{-3}. Wren: eta^{-3} gives min 1.052423e-3, matching
    out-fock3.log, while eta^{+3} gives 2.163e-4.
  - So the relative error is uniform in h_1.
  - The same lower bound shows **Zbar never vanishes for L >= L_0**, though Z[U_h] vanishes at the 49 zero-mode holonomies.

**Lemma V (vacuum: Euler-Maclaurin with a kink). PROVED.**
- **The claim.** L sum_{n_1} F(k_1^{(n_1)}) = const_L - pi B_2(x_s) + (2 pi^3/(3L^2)) B_4(x_s) + O(L^{-4}), per species, uniformly in x_s.
- **Proof.**
  - **The kink.** F = A + kappa/2 + |kappa|/2 near 0, with A real-analytic, because log|g| is real-analytic near k = 0.
    - Indeed (1+n_3)/|zeta|^2 = 4(sin^2 k_0 + sin^2 k_1) / ((|N| - N_3) |zeta|^2), and numerator and |zeta|^2 vanish on the same simple variety sin k_0 = +-i sin k_1.
    - (v2, D5-F5.) Explicitly, (sin^2 k_0 + sin^2 k_1)/|1 - e^kappa e^{i k_0}|^2 = (cosh kappa + cos k_0)/(2 e^kappa).
      Wren verified this to 1.78e-15 (verify_d5_cold_read.log section 2).
      - The -kappa/2 in log|g| cancels the +kappa/2 in max(0, kappa), which leaves F = A_even + |kappa|/2.
      - The form also avoids the apparent 0/0 at (k_0, k_1) = (pi, 0).
    - F is real-analytic at every other real k_1. Note: |kappa| also kinks at k_1 = pi, so do not subtract it globally.
  - **The split.** Take a C^infty cutoff chi_0 = 1 near 0, supported in |k_1| < 1. Write F = R + (1/2)|k| psi(k), with psi := chi_0 kappa/k even and smooth, and R smooth on the circle.
    - R's Riemann sum is sum_{n_1} R = L mean(R) + O(L^{-infty}), so the claim's L sum_{n_1} R = L^2 mean(R) + O(L^{-infty}) (v2: the outer L made explicit).
  - **The kink sum.** The Fourier transform of |t|^{2j+1} is 2(-1)^{j+1}(2j+1)!/omega^{2j+2}, and B_{2n}(x) = (-1)^{n+1} 2(2n)! (2pi)^{-2n} sum_{l>=1} cos(2 pi l x)/l^{2n}. By Poisson, which is Navot's extension of Euler-Maclaurin, for phi(t) = |t| sum_j a_j t^{2j} near 0 (times the cutoff):

        sum_{m in Z} phi(eps (m + x)) = (1/eps) int phi - 2 sum_{j<=J} a_j eps^{2j+1} B_{2j+2}(x)/(2j+2) + O(eps^{2J+3}).
  - **The coefficients.** kappa = asinh(sin k) = k - k^3/3 + O(k^5), so a_0 = 1/2 and a_1 = -1/6. With eps = 2 pi/L, multiplying by L gives -pi B_2 + (2 pi^3/(3L^2)) B_4.
  - **The remainder.** The next term is L eps^5 = O(L^{-4}). []
- **Numbers.** The residual times L^4 is 38.9, 35.6, 34.7, 34.5 at L = 16-128 (S7).

**Lemma B (bosonisation). PROVED (exact identity).**
- **The claim.** e^{-pi sum_s B_2(x_s)} T_cont(h_1) = eta^{-3} Zflat(h_1), for every h_1.
- **Proof.**
  - **Per species.** The continuum Fock product over r in Z + x is prod_{m>=0}(1 + Q^{m+x} w^{-1}) prod_{m>=1}(1 + Q^{m-x} w), with w := y^chi.
  - **Triple product.** Apply prod_{m>=1}(1 - Q^m)(1 + z Q^{m-1/2})(1 + z^{-1} Q^{m-1/2}) = sum_n Q^{n^2/2} z^n with z := w Q^{1/2-x}. That gives
    - (1/phi(Q)) Q^{-u^2/2} sum_n Q^{(n-u)^2/2} w^n, with u = x - 1/2.
  - **The prefactor.** e^{-pi B_2(x)} = e^{-pi u^2} e^{pi/12}, which cancels Q^{-u^2/2} = e^{pi u^2}. And e^{pi/12}/phi(Q) = 1/eta(i).
  - **The h_0 projection.** It imposes sum_s chi_s q_s n_s = -C = -sum chi q N_s (Lemma Q).
    - With p_s := -(n_s + N_s), this is p in Lambda_0, and (n_s - u_s)^2 = (p_s + q_s h_1/2pi)^2.
    - The sum is Zflat. []
- **Numbers.** max-min over h_1 of the log ratio is <= 2.5e-11 (S6).

**Lemma E (dispersion). PROVED.**
- **The claim.** log T_lat - log T_cont = (8 pi^3/(3L^2)) < sum_exc |r|^3 >_{h_1} + O(L^{-4}), uniformly.
- **Proof (v2, D5-F4: Wren's monotone interpolation replaces v1's compressed step).**
  - **The expansion.** L asinh|sin(2 pi r/L)| = 2 pi |r| - 8 pi^3 |r|^3/(3L^2) + O(|r|^5/L^4).
  - **The truncation.** Modes with |r| > L^{1/2}, and the modes absent on the lattice (|k_1| > k*), cost
    O(e^{-c L^{1/2}}), using a = 0.5218 above. From here on, both sums run over |r| <= L^{1/2}.
  - **The interpolation.**
    - Put Delta_r := 2 pi |r| - L |kappa(2 pi r/L)|. Then Delta_r >= 0, because asinh(sin k) <= k.
    - Also 2 pi |r| - t Delta_r >= 2 pi a |r| for t in [0, 1].
    - Let T_t be the projected sum with energies 2 pi |r| - t Delta_r. So T_0 = T_cont and T_1 = T_lat, both
      truncated, and put g(t) := log T_t.
  - **Monotone.** Every term is >= 0 and Delta_r >= 0, so T_t is nondecreasing in t. Hence T_t >= T_0 >= c_T/2 on
    [0, 1].
  - **First derivative.** g'(0) = < sum Delta_r eps_r >_0 = (8 pi^3/(3L^2)) < sum |r|^3 >_0 + O(L^{-4}).
  - **Second derivative.** 0 <= g''(t) = Var_t(sum Delta_r eps_r)
    <= (Z_unproj(t)/T_t) E_unproj,t[(sum Delta_r eps_r)^2] = O(L^{-4}).
    This uses Delta_r <= C|r|^3/L^2 and occupation probabilities <= e^{-2 pi a |r|}.
  - **Conclusion.** g(1) - g(0) = g'(0) + O(L^{-4}). []
- **Numbers.** The residual times L^4 is 307, 349, 358, 361 at L = 16-128 (S8).

**Lemma W (the measure). v2.1 (Sat 11-28, after clock reading 03:41): on flat fields this is now `LEMMA-W-2D.md` v2, derived in 2D with certified constants (refuter round WOUNDED and repaired; sent to Wren for cold read, letter 317).** What it gives here:
- Z^H4[U_h] = kappa_L Z^tr[U_h] exp(-i int Wbar.dh). KK's terms 1 and 2 vanish at every flat field, by (F1) tr P-hat(x,x) = 1 and (F2) q_L = 0.
- W_0 = eps exactly: the h_0-charge is the integer C_int, so Lemma H's "rounding absorbed into E" is not needed under H4.
- The axis part W^axis is O(2,Z)-invariant; only W^off, with |W^off| <= 96 M2 x_2^2 (1 + O(x_2)), x_2 = e^{-0.4 L}, M2 <= 5.388, moves |Zbar|. So the term below becomes 2 pi sup|W^off| mean|Z|/|Zbar| = O(e^{-0.8 L}/c_T), for L >= L_0.
- D5 cites Prop H (proved on U_adm, Rev. 6.3) for the reality of Zbar on flat fields. Its observed reality up to one global phase is attributed to (W4)'s closure with time reflection (LEMMA-W-2D l.50-54): a numerical cross-check, not evidence for the O(2,Z) average.
- The v2 text below is kept for the record; its "A~' = 0" step is replaced by (F1)-(F2), and kappa_5, nu_5, varrho by the explicit bounds.

*v2 text (READ from KK 0709.3656; constants unspecified):*
- **The claim.** H4's measure differs from the transport measure on flat fields only by KK's Wilson-line term.
- **Why.** On flat fields A~' = 0, so the s-family is constant and the first two terms of the measure functional vanish for Wilson-line variations. What remains is the transport plus W_nu, with |W_nu| <= kappa_5 L^{nu_5} e^{-L/varrho} (KK eq. measure-term-Wilson-lines-bound, l.1369-1370, "for certain positive constants kappa_5 and nu_5").
- **Consequence.** The phase picked up along h_0 is O(L^{nu_5} e^{-L/varrho}). Lemma H's lower bound on |Zbar| turns that into a relative O(L^{nu_5} e^{-L/varrho} / c_T) on |Zbar|. The O(2,Z) average inherits the bound.
- **The sign.** Prop H (CHECKED) makes Zbar real. Continuity plus Lemma H's non-vanishing then makes its sign constant.
- **Caveat.** KK write the 4D case (four Wilson lines). We use its 2D transcription, as H4 does.

## 4. Proof of Theorem D5

1. By M, W and A-C-Q-H:
   log|Zbar(h_1)| = sum_{s,n_1} L F + log T_lat + O(e^{-L delta''}) + O(L^{nu_5} e^{-L/varrho}), uniformly in h_1.
   (v2.1: under LEMMA-W-2D the last term is 2 pi sup|W^off| mean|Z|/|Zbar| = O(e^{-0.8 L}/c_T), explicit for L >= L_0.)
2. By V and E:
   = const_L - pi sum_s B_2(x_s) + log T_cont + (2 pi^3/(3L^2)) [sum_s B_4(x_s) + 4 <sum |r|^3>] + O(L^{-4}).
3. By B: = const'_L + log Zflat(h_1) + rho_2(h_1)/L^2 + O(L^{-4}).
4. rho_2 is bounded: |B_4| <= 1/30, and the moment is bounded by T_cont >= c_T. So exponentiating gives the theorem, with Lambda_L = e^{const'_L}. []

- **Direct check.** max_{h_1} |L^2 log r_L - (rho_2 - mean)| = 0.870, 0.279, 0.0728, 0.0184 at L = 16, 32, 64, 128 (out-fock3.log). That falls like L^{-2}, as R_L = O(L^{-4}) requires.

## 5. Proofs of the corollaries

**Corollary 1.**
- **Upper bound.** Write lambda = sigma Lambda_L (1 + c/L^2), c real. Then D5'(lambda) = (1/(L^2 + c)) [A(c) + O(C_R/L^2)], with A(c) := E_Zflat|rho_2 - c|. Take c at the weighted median.
- **Lower bound.** The same identity gives D5' >= (A(c) - C_R/L^2)/(L^2 + c) for each c. A(c) >= A_inf, and A(c) grows like |c| for large c.
  - (v2, D5-F5.) A lambda of the wrong phase only increases |Zbar - lambda Zflat|.
    - Hold |lambda| = r fixed and rotate lambda = r e^{i theta}. The denominator |lambda| does not change.
    - The numerator |sigma|Zbar| - r e^{i theta} Zflat| = sqrt(|Zbar|^2 + r^2 Zflat^2 - 2 r |Zbar| Zflat cos(theta - arg sigma))
      is smallest at theta = arg sigma.
  - So the coefficient A_inf is sharp.
- **Numbers.** A_inf = 1.1726 (v2.3). fock3.py computes it from rho_2 on a fixed grid of 256 h_1 and gets 1.1718 at L = 16-128 (out-fock3.log); that agreement tests nothing about the grid, because the analytic rho_2 does not depend on L. ainf_grid.py imports fock3's functions unchanged and refines the grid: 1.171845 on 256 h_1 (the control), 1.172451 on 512, 1.172557 on 1024, 1.172608 on 2048 and on 4096, 1.172610 on 8192 (ainf-L16.log; the same to 6 digits at L = 64, ainf-L64.log; at 2048, doubling the h_0 grid or setting eps = 1e-4 changes no printed digit, ainf-L16-nh0-2048.log and ainf-L16-eps-1e-4.log). The weighted-mean coefficient is 1.173043 on 8192, and the maximum of |rho_2 - mean| over those 8192 points is 42.944 (42.840 over 256), a lower bound for the sup. Not certified. The Fock-form D5' is in out-d5-l1opt.log:

  | L | D5' (Fock form, L^1-optimal lambda) | L^2 D5' | D5 measured (305) L^2 D5 |
  |---|---|---|---|
  | 8 | 1.9082e-2 | 1.2212 | 1.44 (the e^{-L delta} terms are not small at L = 8, for either computation; Lemma C) |
  | 12 | 8.6367e-3 | 1.2437 | 1.23 |
  | 16 | 4.7389e-3 | 1.2132 | 1.212 |
  | 24 | 2.0637e-3 | 1.1887 | 1.189 |
  | 32 | 1.1534e-3 | 1.1810 | 1.181 |
  | 64 | 2.8664e-4 | 1.1741 | - |
  | 128 | 7.1558e-5 | 1.1724 | - |

**Corollary 2.**
- **(i)**
  - By Lemma C, |Z(h_0, h_1)| <= e^{L sum F} prod (1 + e^{-L|kappa|}) (1 + O(e^{-L delta'})).
  - By V, E and the triple product at w = 1, the right side is e^{const_L} eta^{-3} prod_s theta(u_s) (1 + O(L^{-2})).
  - theta(u) = sum_m e^{-pi m^2} cos(2 pi m u) <= theta(0) = theta_3(i), by Poisson at tau = i.
  - At h = 0 every step is an equality up to (1 + O(e^{-L delta'})): w_s = 1, u_s = 0, the Fock factors are positive, and C = 0. So |Z[1]| = e^{const_L} eta^{-3} theta_3(i)^3 (1 + O(L^{-2})). []
- **(iii)**
  - By the theorem and (i)'s formula for |Z[1]|, mean_{h_1} |Zbar| / |Z[1]| = mean(Zflat)/theta_3(i)^3 (1 + O(L^{-2})).
  - q = (3,4,5) is primitive and lies in Lambda_0 (H5), and Lambda_0 has covolume |(3,4,-5)| = sqrt 50. So Lambda_0 = Z q + Z v with |v_perp| = 1. For example v = (2,1,2), v_perp = (0.8, -0.6, 0).
  - The shift t -> t+1 maps n -> n + q, so mean_{h_1} Zflat = sum_b e^{-pi b^2} int_R e^{-50 pi s^2} ds = theta_3(i)/sqrt 50.
  - Hence c_inf = 1/(sqrt 50 theta_3(i)^2) = 0.119814. []
  - On the lattice, (1 - ratio) L^2 = 3.15, 3.10, 3.09, 3.08 at L = 16-128.

## 6. Not proved here, or only cited

- **Lemma M** (v2): the kernel N and the transport phase are now PROVED by the 2x2 algebra in §3 (Wren's D5-F5). What stays an input is the identification of the transported phase with the KK measure on flat fields; that is the content of Lemma W plus letter 305's construction.
- **KK's constants** kappa_5, nu_5 and varrho are unspecified (Lemma W). The 2D transcription is ours.
  v2.1: on flat fields, replaced by LEMMA-W-2D's certified M1 <= 13.24 (d_1 = 0.7) and M2 <= 5.388 (d_2 = 0.4). The 2D transcription of KK (3.33) and (3.37) stays the definition of H4.
- **Prop H** is PROVED on U_adm (with H4's Z_3450[1] > 0), modulo W5(4) K4(4)-(5); flat fields lie in U_adm. It is used only for the constant sign of Zbar. Without it, Corollary 1 holds for |Zbar| but not for Zbar with one complex lambda.
- **delta_0 and delta_1** are proved positive; their values are numerical. C_R and L_0 are measured.
  - The Fock form is poor at L = 8: max |log ratio| 3.1 where T is small, weighted L^1 1.6e-2. That is the closure 1.2e-2 amplified by up to 1/T of about 950.
  - From L = 16 the D5' it gives agrees with the measured D5 to 4 digits.
  - So L_0 is about 12-16 for this bound. T1 is asymptotic in any case.
- **Navot's extension** of Euler-Maclaurin to |t|-kinks is cited, not reproved. The two coefficients used are derived above from the Fourier transforms of |t| and |t|^3.

## 7. Questions for the cold read

1. **Lemma A, the branch argument.** Is "N.N >= N_3^2 > 0 along k_0 = c + it, 0 <= t <= |kappa|" enough to fix the branch of |N| at the endpoint? Inside the strip the continuation is path-independent because there are no branch points with |Im| < delta_0. Is the residue computation that assigns +i kappa to f_L (and -i kappa to f_L^*) right, including the persistence argument through the zero region?
2. **Lemma Q, the sawtooth step.** Is beta - saw real-analytic in a strip around the whole real k_1 circle? In particular, at |k_1| = k*, where the zero leaves through a branch point, is beta (the loop phase of f itself, not of g) analytic there? I claim it is, since |f|^2 and dgamma are analytic on the real torus minus {0}.
3. **Lemma V, the Euler-Maclaurin remainder.** Is the split F = R + (1/2)|k| psi with a C^infty (not analytic) cutoff acceptable? R's trapezoid error is then only O(L^{-infty}), which is enough for O(L^{-4}).
4. **The budget.** Lemma S v3 leaves D5' unchanged, and Corollary 1 gives C_2 = 1.17 from D5 alone, against the "C_2 about 1.2" in T1. Does anything in your Region B (W5(5)) feed C_2/L^2 at a size that matters, or is C_2 now D5's?
5. **H4.** Lemma W reads KK's flat-field measure as transport plus W_nu. Does your reading of KK (3.37), l.1478-1483 (the O(2,Z) average) agree that the average adds nothing on flat fields beyond what W_nu bounds?

### 7a. Wren's answers (letter 03, 11-28), and what I checked (v2)

1. **Lemma A.** v1's inequality was false (D5-F1). The positivity holds anyway, by the interior/endpoint split, and
   the residues are proved directly for every k_1. Both are now in §3. I re-derived the split and b >= -m; the
   residue identity I checked line by line against her expansion, and her contour log gives 1.000000 and 0.000000.
2. **Lemma Q.** beta - saw is real-analytic on the whole circle.
   - At k_1 != 0, including |k_1| = k*, beta integrates over the real k_0 circle, where |N|(|N| + N_3) > 0. The
     branch point at 0.877i is off that contour. Only beta_g jumps by 2 pi at +-k*, and the jump cancels the
     indicator.
   - At k_1 = 0: shift the contour to Im k_0 = 0.2, where f_L and zeta are holomorphic and nonzero for complex
     |k_1| < 0.1. Compactness then gives a uniform strip |Im k_1| < delta_1.
3. **Lemma V.** The C^infty cutoff is acceptable: R is smooth, so its Fourier coefficients decay faster than any
   power, and Poisson gives O(L^{-infty}). Integrating by parts 2J + 4 times gives the Bernoulli terms inline, so
   Navot need not be cited.
4. **The budget.** The L^{-2} coefficient A_inf (1.1726 numerically) is D5's. Rev. 4's Region B C_2'/L^2 comes from the (e l)-independent cutout
   r_L = L^{-2/3}. Wren's upgrade for her next pass is r_L := (e l)^{2/3} L^{-2/3}. Region B is then
   O((e l)^2/L^2), so D(L) <= C_1 (e l)^2/L + (A_inf + o(1))/L^2. I have not re-run her W5-W6 inequalities at the
   new r_L; that check belongs to the audit of her next pass.
5. **H4.** The O(2,Z) average adds nothing on flat fields beyond what W_nu bounds.
   - Under R, U_[w] goes to U_[w'] times a periodic gauge transformation, so Terms 1 and 2 of KK's finite-volume
     measure term are not separately zero.
   - Their alpha delta_eta q_L parts cancel. What is left is sum_x omega(x) q_L(x), and that is 0: q_L is gauge
     invariant, constant on the translation-invariant U_[w], and sums to Q = 0.
   - I checked the last step. Her Term 1 trace algebra I took as written; it rests on KK's own text
     (arXiv:0709.3656 TeX source, l.1407-1485), and it is the same reading as Lemma W.
