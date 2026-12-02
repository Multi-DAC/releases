# D2: the mass of the m != 0 Villain terms. Proof text v2.1; v2.2 (Rev. 6.3, 12-02): Corollary D2 is stated for 0 <= c <= 0.78, and the logged numbers are those of d2_check.py re-run at c = 0.78 (l.37, l.46, l.129, l.135, l.147-148, l.156, l.180, l.186, l.189); l.6-11 are v2.1's history

Clawd, Sat 2026-11-28. Written after the clock read 01:53, for Wren's cold read. The checks are in
verification/d2/d2_check.py and verification/d2/d2_check.log.

**v2.1 (after clock reading 03:12).** Wren's cold read (her letter 05) grades v2 PROVED (elementary) with zero
kills. Her two precision cleanups and four nits are applied, each checked: Lemma L names 0 <= c < 32/pi^2; its
monotonicity holds on [16, infinity), where b(16) = 9.888 > 0 (at beta = e, b = -0.478, so "beta >= e" was
wrong); Corollary (b) shows x^2 > 71 directly; 4 kappa = 15.9155 is written 15.92, not rounded down to 15.9; the
header names H6 and H10; Lemma T here is renamed Lemma T_A (TRACK1-STATEMENT.md has its own Lemma T). No
mathematics changed. v2 is kept as D2-PROOF.v2.md.

**What it replaces.** The statement row D2 gave E_2 <~ 4L e^{-(beta - 2c) pi^2/2} as an ESTIMATE (a Gaussian
tail with the plaquettes treated as independent). Here E_2 is bounded rigorously. The bound is weaker in its
exponent, but it is still e^{-c L^2}.

## Statement

Use the notation of TRACK1-STATEMENT.md v2: w_c of section 1 with the lift, H2, H5, H6, H8, H9 and H10, and
Lemma F.
- beta' := beta - 2c > 0, and x := pi sqrt(beta'/2), so that x^2 = beta' pi^2/2.
- E_2 := int w_{!=0} dU / int w_c dU. The numerator is the sum over m in Z^X, m != 0.
- kappa = 25/(2 pi), and A := (-Delta)^+ on the L x L dual torus.
- v_off(beta) := Var of theta under the density proportional to e^{beta (cos t - 1) + c t^2} on (-pi, pi].
- v_max := max(v_off, 1/beta').
- sigma_R^2 := (L^2 - 2L) v_off + (2L - 1)/beta'.

**Theorem D2.** Let L be even with L >= 4, so that X (H6) has 2L plaquettes; the proof uses nothing else about
X. Let beta > 2c, and assume
- (a) 2 sigma_R <= pi, and
- (b) (2L - 1) erfc(x) <= 1/4.

Then

    E_2 <= 8 L exp( -beta' pi^2/2 + 2 beta' sigma_R^2 + 8 kappa v_max tr A ).

**Corollary D2 (the T1 regime).** Take beta = L^2/(e l)^2 with e l <= 1, L even with L >= 4, and 0 <= c <= 0.78 (the measured c_UV = 0.77565 lies in this range; not certified). Then (a) and
(b) hold, and

    ln E_2 <= -L^2 [ pi^2/(2 (e l)^2) - 2 ] + O(ln L),

uniformly in e l <= 1. At e l = 1 this is E_2 <= e^{-2.93 L^2 + O(ln L)}. So E_2 = O(L^{-k}) for every k,
far below every other T1 term.
- The O(ln L) is explicit (see the proof). Its tr A part is at most 4 kappa (e l)^2 ln L (1 + o(1)) =
  15.92 (e l)^2 ln L (1 + o(1)).
- The logged value of ln(bound) at e l = 1 is -27.3 at L = 4, -84.1 at L = 6, -164.7 at L = 8 and -724.1 at
  L = 16. At e l = 0.08, L = 8 it is -49210.1 (log [5]).

## Proof

**Step 1: coordinates and the law.**
- **The 2D Haar fact.** The map from links to the plaquette phases and the two holonomies is a continuous
  surjective homomorphism of tori onto H := {prod_p e^{i theta_p} = 1} x T^2. So it carries Haar measure to Haar
  measure on H. Under it, the L^2 - 1 angles theta_p with p != p* and the two holonomies are i.i.d. uniform, and
  theta_{p*} is fixed mod 2 pi by the product. This is the standard fact used in Lemma S.
- w_c depends on U only through the plaquette angles and the spatial holonomy hhat(0) = arg prod_x U_1(0,x)
  (section 1, the lift). The other holonomy integrates to a constant.
- Fix one crossing plaquette p* in X.
- The free variables are:
  - theta_p in (-pi, pi] for the L^2 - 2L plaquettes p not in X;
  - Theta_p := theta_p + 2 pi m_p in R for the 2L - 1 plaquettes p in X \ {p*}. Here sum over m_p of the integral
    over (-pi, pi] of d theta_p equals the integral over R of d Theta_p;
  - hhat(0) in (-pi, pi].
- Set R := sum_{p != p*} Theta_p, with Theta_p := theta_p off X.
- **delta_{Q_V,0} fixes Theta_{p*} = -R exactly**, since Q_V = (1/2 pi) sum_p Theta_p.
  - Given the free variables, theta_{p*} is the principal value of -R; it is consistent mod 2 pi with the Haar
    constraint.
  - m_{p*} = (-R - theta_{p*})/2 pi is the unique integer that satisfies the constraint.
  - So exactly one term of the m_{p*} sum survives, and its X weight is g(R), where g(t) := e^{-beta' t^2/2}.
- **Lemma F applies to every m with Q_V = 0**, so B[Theta] Z_0[hhat] = e^{S_Sch[Theta]} Zflat[hbar], with
  S_Sch = -kappa Theta.A Theta <= 0. By the lift,

      hbar = (1/L_t) sum_t hhat(t) = hhat(0) + s(Theta),   s(Theta) := (1/L_t) sum_{t=1}^{L_t - 1} sum_{t' < t} sum_x Theta_{t',x},

  and s depends on the plaquette field alone.
- **The holonomy average is the same for every m.**
  - Zflat[h + 2 pi] = Zflat[h], because q = (3,4,5) is in Lambda_0 (3*3 + 4*4 - 5*5 = 0, H5). So n -> n + q is
    a bijection of Lambda_0. Log [3] gives max |Zflat[h + 2 pi] - Zflat[h]| = 2.4e-15.
  - hhat(0) is uniform and independent of the plaquette field. So, for each fixed plaquette field, the hhat(0)
    integral of Zflat[hhat(0) + s(Theta)] is mean Zflat := (1/2 pi) int_{-pi}^{pi} Zflat[h] dh, whatever s is.
- Altogether, for any event F in m (in particular {m = 0} and {m != 0}),

      int w_c 1_F dU  =  K * mean Zflat * E_P( 1_F g(R) e^{S_Sch[Theta_full]} ),

  where:
  - P is the product probability law: w_off / int w_off on each p not in X, and g / int g (that is,
    N(0, 1/beta')) on each p in X \ {p*};
  - Theta_full = (Theta_{p != p*}, -R);
  - K > 0 is the product of the normalisations of P and of the Haar law. It is the same for every F.
- **m = 0 iff** Theta_p is in (-pi, pi] for every p in X \ {p*} and -R is in (-pi, pi].

**Step 2: the numerator.** Write N_F := mean Zflat * E_P(1_F g(R) e^{S_Sch}).
- By S_Sch <= 0 and g <= 1,

      N_{m != 0} <= mean Zflat * [ sum_{p0 in X \ {p*}} P(|Theta_p0| >= pi) + E_P( 1{|R| >= pi} g(R) ) ].

- Each P(|Theta_p0| >= pi) = erfc(x), since Theta_p0 ~ N(0, 1/beta') under P.
- The last term is <= sup_{|t| >= pi} g(t) = e^{-x^2}.
- (b) with L >= 4 gives erfc(x) <= 1/28 < erfc(1), so x > 1, and then erfc(x) <= e^{-x^2}/(x sqrt pi) <= e^{-x^2}.
- So N_{m != 0} <= 2L mean Zflat e^{-beta' pi^2/2}.

**Step 3: the denominator.**
- E_2 = N_{m != 0}/(N_{m = 0} + N_{m != 0}) <= N_{m != 0}/N_{m = 0}.
- Set r := 2 sigma_R and M := E_P[Theta_full.A Theta_full], and let
  E := {|R| < r} ∩ {Theta_full.A Theta_full <= 4M} ∩ {|Theta_p| < pi for all p in X \ {p*}}.
- By (a), |R| < r <= pi puts -R in (-pi, pi). So E lies inside {m = 0}.
- P(E) >= 1 - 1/4 - 1/4 - (2L - 1) erfc(x) >= 1/4. The three terms are:
  - Chebyshev, with Var_P R = sigma_R^2 (the summands are independent, with variances v_off and 1/beta');
  - Markov;
  - the Gaussian tail.

  The last inequality uses (b).
- On E, g(R) >= e^{-beta' r^2/2} = e^{-2 beta' sigma_R^2} and e^{S_Sch} >= e^{-4 kappa M}.
- **M <= 2 v_max tr A.**
  - Theta_full = M_0 Theta, where M_0 maps the L^2 - 1 free variables to (Theta, -sum Theta).
  - Under P the free variables are independent and centred (all densities are even), with variances <= v_max.
  - So M <= v_max tr(A M_0 M_0^T).
  - Let p, q range over the plaquettes other than p*. Then (M_0 M_0^T)_{pq} = delta_pq, (M_0 M_0^T)_{p p*} = -1,
    and (M_0 M_0^T)_{p* p*} = L^2 - 1.
  - A1 = 0 gives sum_{p != p*} A_{p p*} = -A_{p* p*}, and translation invariance gives A_{p* p*} = tr A / L^2.
  - So tr(A M_0 M_0^T) = tr A + L^2 A_{p* p*} = 2 tr A.
- Hence N_{m = 0} >= (1/4) mean Zflat exp(-2 beta' sigma_R^2 - 8 kappa v_max tr A).

**Step 4: the ratio.** Steps 2 and 3 give E_2 <= 8 L exp(-beta' pi^2/2 + 2 beta' sigma_R^2 + 8 kappa v_max tr A),
since mean Zflat cancels. []

## Two lemmas for the corollary

**Lemma L (Laplace, an explicit upper bound).** Let 0 <= c < 32/pi^2 (in particular c = 0.78, the value log [6] was run at, above the measured c_UV = 0.77565). For
beta >= 16,

    beta' v_off(beta) <= Bt(beta) := [ (1 - (pi^2/6) ln beta / beta')^{-3/2}
                                      + (2 pi^3/3) (2 pi)^{-1/2} beta^{-5/2} e^{2 pi^2 c ln beta / beta} ] / (1 - erfc(x)).

Bt is nonincreasing on [16, infinity), Bt(16) = 1.883167 at c = 0.78, and Bt(beta) = 1 + O(ln beta / beta).

*Proof.* Let w(t) := e^{beta (cos t - 1) + c t^2} on (-pi, pi], and delta^2 := 2 pi^2 ln beta / beta. Then
delta <= pi, since 2 ln beta <= beta.
- **Denominator.** cos t - 1 >= -t^2/2 gives w >= e^{-beta' t^2/2}, so int w >= sqrt(2 pi/beta') (1 - erfc(x)).
- **|t| <= delta.** cos t - 1 <= -t^2/2 + t^4/24 <= -(t^2/2)(1 - delta^2/12). So w <= e^{-b t^2/2}, with
  b := beta' - beta delta^2/12 = beta' - (pi^2/6) ln beta > 0. Hence int_{|t| <= delta} t^2 w <= sqrt(2 pi) b^{-3/2}.
- **delta < |t| <= pi.** cos t - 1 = -2 sin^2(t/2) <= -2 t^2/pi^2 (Jordan), and 2 beta/pi^2 > c. So
  w <= e^{-(2 beta/pi^2 - c) delta^2} = beta^{-4} e^{2 pi^2 c ln beta / beta}. With int_{delta < |t| <= pi} t^2 dt <=
  2 pi^3/3, this part of the integral is <= (2 pi^3/3) beta^{-4} e^{2 pi^2 c ln beta / beta}.
- **Dividing.** Use beta'/b = (1 - (pi^2/6) ln beta / beta')^{-1} and beta'^{3/2} <= beta^{3/2}. This gives
  beta' v_off <= Bt.
- **Monotonicity.** Each factor is nonincreasing on [16, infinity), where b(beta) >= b(16) = 9.879 > 0 (at c =
  0.78) so that the first factor is defined:
  - ln beta / (beta - 2c) has a derivative with the sign of 1 - 2c/beta - ln beta < 0;
  - beta^{-5/2} e^{2 pi^2 c ln beta / beta} has the log-derivative -5/(2 beta) + 2 pi^2 c (1 - ln beta)/beta^2 < 0;
  - erfc(x) decreases in beta.
- **Asymptotics.** The first term is 1 + O(ln beta / beta), the second is O(beta^{-5/2}), and erfc(x) is smaller
  than any power. []

Log [6] checks the following:
- Bt dominates the exact beta' v_off at all eight logged beta, from 1.883167 vs 1.042134 at beta = 16 to
  1.005033 vs 1.000122 at beta = 4096.
- Bt is nonincreasing on beta = L^2 for even L = 4 to 4096.

(Not used here: v_off itself is nonincreasing in beta. Its derivative is Cov(t^2, cos t - 1), and that is <= 0
by Chebyshev's association inequality, since both are functions of |t|, monotone in opposite directions. Log [1]
shows it on the grid.)

**Lemma T_A (tr A).** For even L >= 2, tr A <= (L^2/2)(ln L + 1 - ln 2).

*Proof.* Write k = 2 pi n/L with n in {-L/2, ..., L/2 - 1}^2.
- Jordan gives lambda(k) = sum_i 4 sin^2(k_i/2) >= (4/pi^2)|k|^2 = 16 |n|^2/L^2.
- So tr A = sum_{n != 0} 1/lambda(k) <= (L^2/16) sum_{n != 0} |n|^{-2}.
- The shell |n|_inf = j holds at most 8j points, each with |n|^2 >= j^2. So the sum is <= 8 sum_{j=1}^{L/2} 1/j
  <= 8 (1 + ln(L/2)). []

Log [2] checks two things:
- The shell bound dominates the sum bound and tr A at L = 4 to 256.
- Numerically, tr A/L^2 - ln L/(2 pi) = 0.0476 to 0.0488 over L = 4 to 256; this is the lattice Green's function
  asymptotic. It is not used. With it, the ln L coefficient below would be 8 kappa/(2 pi) (e l)^2 =
  5.07 (e l)^2 instead of 15.92 (e l)^2.

## Proof of the corollary

Here e l <= 1, L >= 4 and 0 <= c <= 0.78. So beta >= L^2 >= 16 and beta' >= L^2 - 2c. Each c-dependent bound in (a) and (b) gets weaker as c grows (Bt(16) rises through beta', e^{2 pi^2 c ln beta / beta} and erfc(x) with x decreasing in c; 7/(16 - 2c) and (2L - 1) e^{-pi^2 (L^2 - 2c)/2} rise; x^2 >= pi^2 (16 - 2c)/2 falls, to 71.258 > 71 at c = 0.78), so log [6], run at c = 0.78, gives (a) and (b) on the whole range.

- **(a).** Lemma L gives v_off <= Bt(beta)/beta' <= Bt(16)/beta'. Then:
  - (L^2 - 2L) <= L^2 - 2c <= beta';
  - (2L - 1)/(L^2 - 2c) is decreasing for L >= 4.

  So sigma_R^2 <= Bt(16) + 7/(16 - 2c) = 2.367932, and 2 sigma_R <= 3.077617 < pi (log [6]).
- **(b).** x^2 >= pi^2 (L^2 - 2c)/2 >= pi^2 (16 - 2c)/2 > 71 > 1, so erfc(x) <= e^{-x^2} by Mills' ratio
  directly (not through Step 2's use of (b)). Now (2L - 1) e^{-pi^2 (L^2 - 2c)/2} is decreasing for
  L >= 4, and at L = 4 it is 7.905e-31 <= 1/4 (log [6]).
- **The exponent.** Insert into the theorem:
  - -beta' pi^2/2 = -pi^2 L^2/(2 (e l)^2) + c pi^2.
  - 2 beta' sigma_R^2 = 2 (L^2 - 2L) beta' v_off + 2 (2L - 1). This is <= 2 L^2 + 2 L^2 (Bt(L^2) - 1) - 2, using
    Bt >= 1 and the monotonicity of Bt. By Lemma L, L^2 (Bt(L^2) - 1) = O(ln L).
  - 8 kappa v_max tr A <= 8 kappa (Bt(beta)/beta') (L^2/2)(ln L + 1 - ln 2), using v_max <= Bt/beta' and Lemma T_A.
    With L^2/beta' = (e l)^2 (1 + O(L^{-2})), this is <= 4 kappa (e l)^2 ln L (1 + o(1)), with
    4 kappa = 50/pi = 15.9155 <= 15.92.
  - ln(8L) = O(ln L).

  So ln E_2 <= -L^2 [pi^2/(2 (e l)^2) - 2] + O(ln L), uniformly in e l <= 1. []

## What it uses, and what it does not

- **Uses:**
  - the 2D Haar fact;
  - H5 (q in Lambda_0, for the periodicity of Zflat);
  - Lemma F (for every m with Q_V = 0) and S_Sch <= 0;
  - the evenness of the one-site densities;
  - Chebyshev, Markov and the Gaussian tail;
  - Lemmas L and T.
- **Does not use:** any independence of the plaquettes beyond the one exact constraint, any of W1-W6, or D5.
- **Weaker than the estimate.** The estimate's exponent is pi^2/(2 (e l)^2); the proved one is pi^2/(2 (e l)^2) - 2.
  The loss of 2 L^2 comes from pinning the sum R to its typical size in the lower bound. A local CLT for R could
  recover it. T1 does not need it.
- **Grade: PROVED** (elementary), pending Wren's cold read.
  - The logs are checks, not inputs.
  - The numbers the corollary uses are evaluations of closed forms: Bt(16) for (a), and the L = 4 value for (b).
