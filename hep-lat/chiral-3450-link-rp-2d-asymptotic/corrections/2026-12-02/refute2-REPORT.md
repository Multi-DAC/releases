# Refuter pass 2 on PI-T-LEMMA.md (Lemmas J, A, B, C and the W4(1) consequences)

Time-boxed to 15 minutes (02:06 to 02:21). Scripts in refute2/: check_B.py, check_offcone.py, check_phi0.py.

VERDICT: PARTIALLY REFUTED. Nothing is killed. The proof as written does not deliver two of its own stated bounds:
J's m_R bound, and the off-cone derivative bound on m_R that B uses. The consequences list also leaves out one
changed term. All of these look repairable, and the conclusions (|f_1| <= C(1 + |ln lambda|), Pi_T(0) = 1/pi, and
W4(1)'s final bound E|e^{X} - 1| <= C (e l)^2 / L) survived every attack I ran.

## Findings

### F1. Lemma J, "Multiply out" and "Collect" (PI-T-LEMMA.md l.66-77). WOUND
- **The flaw.** The vertex is expanded only to V^(0) + V^(1) + V^(>=2), and the propagator to S_{-1} + 1/2 + S_{>=1}.
  "Products containing remainders" are then placed in m_R. But two of those remainder products have degree 0, not
  degree >= 1:
  - S_{-1}(p) S_{-1}(p+k) V^(>=2) V^(0): its size is (|p|+|k|)^2/(|p||p+k|) = W.
  - S_{-1}(p) S_{>=1}(p+k) V^(0) V^(0): its size is |p+k|/|p|.
- **Why the bound fails.** Neither product obeys |m_R| <= C(|p|+|k|) W. Take the second at the scale |p|, |k| ~ eps:
  the needed inequality is |p+k|^2 <= C(|p|+|k|)^3, i.e. eps^2 <= C eps^3, which fails as eps -> 0. V^(2) is not 0:
  the gamma-part of dD/dp_mu has p^2 terms from the cubic terms of d_mu, and S_{>=1} has a degree-1 rational part
  (N_3 Q_2 - N_1 Q_4)/Q_2^2.
- **Consequence.** The J statement is not proved for the m_R that the proof defines. The m_R derivative bound
  |d^alpha m_R| <= C|p|^{1-|alpha|} on the cone also fails for these pieces: it is only |p|^{-|alpha|}.
- **Harmless downstream.** A (ii) uses (|p|^{-2} + |p|^{-1}). B's far part uses |k|/|p|^2. A (iii) only needs
  |m| <= C W. All three survive the weaker bound.
- **Repair.** Expand one order further: V^(2) and the degree-1 part S_1 of the propagator go into the homogeneous
  pieces. m_0 then picks up those degree-0 products, and the remainders are genuinely degree >= 1. The parity argument
  for m_{-1} = 0 is unaffected. I checked it with the remainder bound O((|p|+|k|)W): the scaling argument still
  forces m_{-1} = 0.

### F2. Lemma B, the phi_1 piece and the intermediate phi_inf part (l.149-157). WOUND
- **The gap.** "The m_R part obeys the same bound" (|d_k m_R(q-k, k)| <= C/|q| near q = 0), and "|d_k m| <= C/|k|" on
  the intermediate annulus. Both are attributed to J. But J states derivative bounds only on the cone |p| >= 2|s|.
  That cone excludes the neighbourhood of p = -k and the whole region |p| < 2|k|. So both estimates rest on a bound J
  never states. For m_0, homogeneity does cover them. For m_R it does not.
- **Why it matters.** Without the cancellations, d_k of the bubble near q = 0 is about 1/(|q| |k|^2). That integrates
  to 1/|k|, which would destroy the lemma. Only m_{-2} = m_{-1} = 0 (identities, so their derivatives also vanish)
  brings it down to 1/|q|. The step therefore has to be argued, not cited.
- **Repair.** Add to J a derivative bound for the near-singular region, for example
  |d_k^alpha m_R(q-k, k)| <= C |k|^{1-|alpha|} W, valid for |q| <= |k|/4 and for |k|/8 <= |p|, |p+k| <= 2|k|. It
  follows factor by factor from the same expansions once F1 is fixed.

### F3. Lemma B's range versus its use in N3' (l.136, l.171). WOUND (minor)
- **The gap.** B is stated for 0 < |k| <= r_0/2. N3' needs |grad f_1| bounded on every cell C_k, including
  |k| > r_0/2. Analyticity of the vertices does not by itself make Pi_T C^1 there, because the singular point p = -k
  moves with k. That C^1 property is never proved.
- **Repair.** The same partition argument works with |k| ~ 1, or simply state it.
- Separately, the claim "|k'| >= |k|/2 on C_k" HOLDS: min over the cell of |n + t| is sqrt(sum (|n_i| - 1/2)_+^2),
  which is >= |n|/2.

### F4. Lemma C, "That part is absolutely convergent, so it is the same in every regularisation" (l.126-128). WOUND (wording); value HOLDS
- **The wording is false.** The traceless part is not absolutely convergent. M^(-2)(u, 0) ~ 1/|u|^2 near u = 0. Its
  traceless part (2u_mu u_nu - delta u^2)/u^4 vanishes only in the angular mean, so the radial cut and S5 are doing
  the work. Regularisation-independence also needs at least hypercubic symmetry of the cutoff.
- **The constant is borrowed.** B is taken from "the gauge-invariant continuum result" and is not computed in the
  lemma's own sign convention.
- **The value is correct.** I computed B independently, in m's convention (bubble = -Re tr[S V_- S V_+],
  V(0,0) = iZ gamma_mu, Pi = -int M, Z cancels):
  - Feynman parameters give Pi_00 - Pi_11 = -4 int dx x(1-x)/(4 pi x(1-x)) = -1/pi, so B = -1/(2 pi).
  - refute2/check_B.py (direct polar quadrature, k = x):

        R=1e+02: Pi_00 - Pi_11 = -0.318310  ->  B = -0.159155   (-1/(2pi) = -0.159155)
        R=1e+04: Pi_00 - Pi_11 = -0.318310  ->  B = -0.159155   (-1/(2pi) = -0.159155)

- **The other steps HOLD:** the Ward step A = -B, Vitali with the bound C(1 + 1/|p| + 1/|p + t khat|) (I checked
  W <= 4|p|/|p+k| + 4 + |p+k|/|p|), and tr -> 2A.
- **The numerical evidence is diagnostic.** Pi_T(2^-12) = 0.318309884 would differ if B differed.
- **Repair.** Replace the sentence with the two-line Feynman-parameter computation above.

### F5. Consequences, "What changes in the proof" (l.176-182) against Rev. 6.2 l.252. WOUND (omission, harmless)
- **The omitted term.** Rev. 6.2's second sum, sum_k (C/(beta^2 lambda(k))) |25 f_1(k) - c_UV|, was O((e l)^4 ln L/L^2)
  when f_1 was bounded. With |f_1| <= C(1 + ln(1/|k|)) it becomes:
  - (C/beta^2) sum_n (L^2/(4 pi^2 |n|^2)) ln(L/|n|) ~ (L^2/beta^2) ln^2 L / (4 pi),
  - that is, O((e l)^4 ln^2 L / L^2).
- **Harmless.** This is still <= C (e l)^2 / L, so the chain is not affected. But the list of changes is incomplete.

### F6. Consequences: Hanson-Wright (l.181) and W4(3) (l.182) against Rev. 6.2 l.133-135 and l.254. HOLDS
- **Hanson-Wright.** W1(3)'s form is min(kappa^2 t^2/||A||_F^2, kappa t/||A||_op), with kappa >= 0.9 L^2/(e l)^2.
  With ||A||_F = O(L) and ||A||_op = O(ln L) it gives min(L^2 t^2/(e l)^4, L^2 t/((e l)^2 ln L)), exactly as stated.
  The sub-exponential rate L^2/((e l)^2 ln L) is far above 2 for L >= L_0, so E|X~| e^{|X~|} <= C (e l)^2/L holds.
- **Anharmonic remainder.** (C ln L/beta) * (C beta (e l)^3/L^2) * (C e l) = C (e l)^4 ln L/L^2, as stated.
- **N2.** sum_k ln^2(L/|n|) = O(L^2), so N2 HOLDS.
- **First sum.** (1/beta) O(L) = O((e l)^2/L), as stated.

### F7. Lemma A and the J parity step. HOLDS
- **Parity.** S4 is m(-p,-k) = m(p,k). The script checks it in midpoint form, which is the same statement. It is
  exactly 0 by IEEE odd/even symmetry of sin and cos, and the mutants fail, so the check is diagnostic.
- **Lemma A.** S4 gives Pi_T(-k) = Pi_T(k) by p -> -p on the torus. A (i)-(iii) are correct given J's bounds, and the
  weaker F1 bound suffices for them.
- **m_{-1} = 0.** Rational and homogeneous of degree -1 means odd, while S4 makes it even. So it is 0. This survives the
  remainder issue: 2 m_{-1}(tp, tk) = O(t W) forces m_{-1} = 0.

### F8. Side observation: existing data contradict Rev. 6.2's own wording, not the lemma
out-R-of-k.txt and out-R-of-k-ray21.txt show R = 2 pi f_1 tending to direction-dependent limits:
- about 0.1057 on the x ray;
- about 0.1324 on the (2,1) ray;
- about 0.148 on the diagonal.

So f_1 has no limit at k = 0. Rev. 6.2's "extends smoothly across k = 0" (l.240, l.248) is false. The lemma's
replacement, "bounded up to a logarithm", is consistent with the data. In fact the data suggest f_1 is bounded and
homogeneous of degree 0 at 0, with log coefficient about 0.

## Overall
No KILL. Four WOUNDs (F1-F4) are in the proof; the fifth (F5) is an omission in the consequences list. All are
repairable, and none reaches the final W4(1) conclusion. What still needs to change:
- J's expansion order (F1);
- an off-cone derivative bound for m_R (F2);
- C^1 regularity of Pi_T for |k| > r_0/2 (F3);
- B computed in the lemma's own convention rather than borrowed (F4);
- the ln^2 L term added to the consequences (F5).

## What would settle it
- Rewrite J with V^(2) and S_1 included in the homogeneous part. State an explicit off-cone derivative bound for m_R
  in the regions B uses.
- Numerical spot-check for that bound: evaluate d_k m(q - k, k) by finite differences at |q| = 1e-3 |k| for several
  |k|, and confirm that |q| d_k m stays bounded.

WOULD HAVE TO BECOME (lead, unverified):
- **Root.** J's bookkeeping assigns degree-0 products to m_R, and B leans on derivative bounds that J proves only on
  the cone |p| >= 2|s|.
- **Smallest change.** Expand vertices to order 2 and the propagator to its degree-1 rational part S_1. Add the clause
  "|d_k^alpha m_R(q-k, k)| <= C |k|^{1-alpha} W off the cone".
- **Checkable, not protective.** This adds a checkable statement (the finite-difference test above) rather than only
  protecting the claim.

## Addendum to F2 (02:14): numerical check of the bound B needs
refute2/check_offcone.py takes the central finite difference of d/dk_0 m(q-k, k) at fixed q (khat = (0.8, 0.6),
qhat at angle 1.1 rad) and prints |q| * |d_k m|:

    |k|=1e-01: |q|/|k|=1e-1: 0.2845   1e-2: 0.3233   1e-3: 0.3269
    |k|=1e-02: |q|/|k|=1e-1: 0.2589   1e-2: 0.3272   1e-3: 0.3338
    |k|=1e-03: |q|/|k|=1e-1: 0.2587   1e-2: 0.3272   1e-3: 0.3337

- |q| * |d_k m| is bounded, so d_k m ~ C/|q| with C about 0.33, uniformly in |k| and |q|/|k|. Meanwhile m itself
  grows like 0.6 |k|/|q|, which matches the W bound.
- The check is diagnostic: if the degree -2 or -1 parts survived, |q| d_k m would grow like 1/|k|^2 or 1/|k| as |k|
  shrinks, and it does not.
- So the bound that B needs is true along this direction; what is missing is its proof. F2 stays a WOUND, not a KILL.
- Not checked in the time box: more directions, the intermediate annulus, and the k_1 derivative.

## Addendum (02:15): the phi_0 piece near p = 0, including the tadpole
refute2/check_phi0.py prints |p| * |grad_k m(p, k)| at fixed p with |p| = r |k|, both k components:

    khat=(0.8,0.6) |k|=1e-1: r=1e-1 0.3355  r=1e-2 0.2731  r=1e-3 0.2624
    khat=(0.8,0.6) |k|=1e-2: r=1e-1 0.3451  r=1e-2 0.2812  r=1e-3 0.2703
    khat=(0.8,0.6) |k|=1e-3: r=1e-1 0.3452  r=1e-2 0.2812  r=1e-3 0.2704
    khat=(1,0)     |k|=1e-1: r=1e-1 0.6044  r=1e-2 0.4870  r=1e-3 0.4748
    khat=(1,0)     |k|=1e-2: r=1e-1 0.6051  r=1e-2 0.4883  r=1e-3 0.4761
    khat=(1,0)     |k|=1e-3: r=1e-1 0.6051  r=1e-2 0.4884  r=1e-3 0.4751

- The product is bounded, so |grad_k m| <= C/|p| near p = 0. The tadpole's degree -1 term S_{-1}(p) V_2^(0) has
  cancelled in the trace, as J's parity argument says it must.
- The "same argument" claim for phi_0 HOLDS numerically. Its m_R part has the same proof gap as F2.

## Overall verdict (final, 02:15): PARTIALLY REFUTED
- **No KILL.** No step was false where it mattered; no conclusion failed. F1 (J's m_R bound as literally proved) is a
  false intermediate statement, but nothing downstream needs it.
- **Four WOUNDs in the proof:**
  - F1: J's expansion order;
  - F2: B uses an off-cone m_R derivative bound that J never states. The bound is numerically true.
  - F3: C^1 regularity of Pi_T for |k| > r_0/2 is not proved;
  - F4: Lemma C's "absolutely convergent" sentence is false. B = -1/(2 pi) is verified independently.
- **One WOUND in the consequences.** F5: the ln^2 L term in the second l.252 sum is omitted. It is harmless.
- **HOLDS:** the W4(1) chain (Hanson-Wright, anharmonic, N2, N3' at O(L)), Lemma A, parity, and m_{-1} = 0.
- **Most likely remaining way it is still wrong, beyond the time box:** the off-cone m_R derivative bound was checked
  on two directions only. The intermediate annulus |k|/8 <= |p| <= 2|k| was not checked numerically.
