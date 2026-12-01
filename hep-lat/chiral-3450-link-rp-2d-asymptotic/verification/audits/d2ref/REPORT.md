# Hostile referee report on D2-PROOF.md (Theorem D2 and Corollary D2)

Refuter, 2026-11-28, 01:39-01:50. Own checks in this folder: ref_check.py/.log, digits.py/.log,
lemmaF_m.py/.log and lemmaF_m_mutant.py/.log.

VERDICT: SURVIVES. Theorem D2 and the Corollary's exponent hold. Three supporting sentences in the text are wrong
or unsupported (G2, G3, G5 below). None of them is load-bearing.

| item | verdict | reason |
|---|---|---|
| 1. Step 1, coordinates | HOLDS (one wording gap, G1) | With p* in X, theta_{p*} = pv(-R) and m_{p*} = (-R - theta_{p*})/2pi is the unique surviving term, with weight g(R). The free variables are i.i.d. under Haar (the link-to-(plaquette, holonomy) map is a surjective torus homomorphism with connected kernel). "m = 0 iff ..." is correct. |
| 2. Step 2, pair bound | HOLDS but REDUNDANT (G2) | The algebra is right: the square completes to (t + R'/2)^2 + R'^2/4, the prefactor is (1/G) sqrt(pi/beta') = 1/sqrt 2, and f = s^2 + (pi - s)^2 with s = abs(R')/2 has its minimum pi^2/2 at abs(R') = pi; the abs(R') > 2pi branch is right too. But the trivial bound g <= 1 is stronger, and log [4] is not diagnostic. |
| 3. Step 3, denominator | HOLDS | E lies inside {m = 0} up to null sets. P(E) >= 1/4 by Chebyshev + Markov + (b). On E, g >= e^{-2 beta' sigma_R^2} and e^S >= e^{-4 kappa M}. M <= v_max tr(M_0^T A M_0) (its diagonal is >= 0), and tr(A M_0 M_0^T) = 2 tr A holds exactly at L = 3, 4, 6 ([A]). MC at L = 8, e l = 1: P(E) = 0.955, M = 0.7824 <= 0.7839 = 2 v_max tr A ([E]). |
| 4. E_2 <= N_{!=0}/N_0, Zflat | HOLDS (loose by C_Z, G4) | int w_c = N_0 + N_{!=0} >= N_0. sup Zflat is valid in the numerator. The mean in the denominator is exact. Nothing about hbar at m != 0 is mishandled; mean Zflat would in fact factor out of every m-term. |
| 5. Corollary, numbers | HOLDS (two record gaps, G3 and G5) | The exponent algebra is right, and every quoted number matches the log. I recomputed L = 8, e l = 1 by hand: -308.18 + 126.80 + 12.47 + 6.03 = -162.88. The value 0.04877 is correct rounding of 0.0487652. But (b) is never evaluated in the log, and the 1/(2pi) coefficient of tr A (so the "5.07") is not proved in the text. |
| 6. Other | GAP, cosmetic (G6) | "L >= 3" admits odd L, where H1/H6 leave X undefined. The proof uses only that X has 2L plaquettes. The sign of c, and the boundaries abs(Theta) = pi, are handled correctly. |

## Gaps in detail

**G1 (Step 1, wording).** The text says "the common factor is ... (2pi)^{-(L^2-1)} and the holonomy integral". That
cannot be right, because Zflat[hbar] depends on hhat(0) = arg prod_x U_1(0,x), the spatial holonomy, so that
integral cannot be factored out. The law has to be P (x) Unif(hhat(0)), with hhat(0) kept inside the expectation.
Steps 2 and 3 treat it that way implicitly (sup, then mean), so nothing breaks. Fix: say so.

**G2 (Step 2: the pair bound is decorative; its mechanism sentence is false; log [4] cannot fail).** Under P,
Theta_p0 ~ N(0, 1/beta'). So

    E[1{abs T >= pi} g(T + R')] <= P(abs T >= pi) = erfc(x) <= e^{-x^2}/(x sqrt pi),   x = pi sqrt(beta'/2),

and e^{-x^2} = e^{-beta' pi^2/2}. This is below the pair bound e^{-beta' pi^2/2}/sqrt 2 whenever beta' >= 0.05
(digits.log), and (b) forces beta' >= 0.39. The factor g(R) contributes nothing to the proved rate. The sentence
"a jump at p0 has to be paid for either at p0 or by the rest of the field through g(R)" is therefore a premise the
proof does not need, and it misattributes the rate. Log [4]'s "MUTANT" (the single-site tail, without g(R))
satisfies the same bound in all 12 cases, so the check had no failing control and a likelihood ratio of 1. It also
averages over a Gaussian R' instead of testing the claimed sup over R'. My [B] tests the sup and finds that it
holds (at beta' = 62.4 the worst R' is 3.145, about pi, as predicted). Fix: replace the pair bound by the one-line
tail bound, and drop log [4].

**G3 (Corollary: false statement about the record).** The text says "(a) and (b) hold at every logged L (8 to
64 ...)", but d2_check.py never evaluates (b). (b) is true: it is <= 7e-135 at every logged point ([C]) and
<= 5e-32 down to L = 4 ([D]). Fix: log it.

**G4 (C_Z is superfluous).** For every m with Q_V = 0, hbar = hhat(0) + s(Theta), with hhat(0) uniform and
independent. Zflat is 2pi-periodic because q = (3,4,5) is in Lambda_0, so the holonomy average gives mean Zflat
for every m-term, not only for m = 0. That makes C_Z = 1, not 6.5085. The bound is loose, not wrong. Lemma F's
"identification is for m = 0 only" is no obstacle here.

**G5 (Corollary: the tr A coefficient is unproved).** "tr A = L^2((1/2pi) ln L + O(1))", and so the coefficient
"5.07", is supported only by log [2] and by a stated rigorous bound whose coefficient is pi/8, 2.47 times larger.
The conclusion needs only tr A = O(L^2 ln L), which that rigorous bound supplies. Laplace's method for
beta' v_off - 1 = O(1/beta) is cited, not written. Fix: cite the lattice Green's function asymptotic, or state the
corollary with the proved coefficient (L^{12.5 (e l)^2 (1+o(1))}).

**G6 (scope).** "L >= 3" conflicts with H1 (L even) and with H6 (X = rows L/2 - 1 and L - 1). Restate it as
"L even, L >= 4", or as "any X with 2L plaquettes".

## Inputs I attacked that did not break

- **Lemma F at m != 0.** It is used for every m with Q_V = 0, but its recorded checks are m = 0 only
  (check_bz0_identity.py draws theta ~ N(0, 0.15)). My own code at L = 4, with m in {-2..2} on X and
  max abs(Theta) up to 46, gives a worst log-difference of 3.6e-12 (lemmaF_m.log). The mutant with P omitted from
  G fails by 1.2e3 (lemmaF_m_mutant.log), so the check could have failed.
- **The N_0 lower bound is valid but loose by e^{137}** at L = 8, e l = 1 (MC 2.8e-2 against the bound 8.1e-62).
  This is the "-2" in the exponent, as the text says.

## Overall: "Theorem D2 is PROVED"

SURVIVES. It is PROVED as mathematics, modulo the imported 2D Haar fact, which is standard, and Lemma F, which is
proved and which I checked here at m != 0. Before Wren signs it, G1-G3 and G6 need text edits. G5 needs a citation
or a weaker constant.

**Most likely way it is still wrong (the attack I would run with more time):** the D2 quantity may not be the one
Lemma S v3 actually needs. If the assembly's E_2 is ever taken in a normalisation other than
int w_{!=0}/int w_c (for example with a complex nu_* lambda, or against int w_0^W), this bound does not transfer
automatically. I checked only that v3 as written uses exactly int w_{!=0}/int w_c.
