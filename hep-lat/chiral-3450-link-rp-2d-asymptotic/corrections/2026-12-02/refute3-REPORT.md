# Refuter pass 3 on PI-T-LEMMA.md v2: the [F1]-[F5] repairs only

Time-boxed to 15 minutes (02:30 to 02:45). New scripts in refute3/: check_J.py (output out-check_J.txt) and
check_C_wording.py (output out-check_C_wording.txt). No existing file was edited.

VERDICT: PARTIALLY REFUTED. Nothing is killed. One WOUND: the [F4] replacement wording in Lemma C states a false
integrability premise and puts the conditional convergence at the wrong end. Every other repaired step HOLDS. This
includes two regions that no one had checked numerically before: J4, and J2 on the bubble alone.

## Findings

### R1. S6, the tadpole (PI-T-LEMMA.md l.60-72). HOLDS
- **Evenness (l.61-63).** The argument is right for the block as pit_kernel.py builds it.
  - The code's c cbar block at P is d2Dov = G5 d2Sgn (pit_kernel.py l.115-125). It contains H2_cc and two Daleckii-Krein
    channels: ch1 with the intermediate state at P+k, and ch2 with it at P-k (l.119-120).
  - With a real polarisation (a = e_mu, as in pit_tadpole_check.py l.12-18), A is literally the same field under
    (c, k) <-> (cbar, -k). So D[A] is the same operator, and the c cbar coefficient of its (P,P) block is the same. In
    the code this swap exchanges ch1 and ch2 and fixes H2_cc. The argument is pointwise in P, as claimed.
  - out-tadpole-check.txt l.6 gives 1.8e-15. This is diagnostic: a block without the symmetry would give O(1).
- **Degree -1 part (l.66-68).** HOLDS. Its only source is tr[S_{-1}(p) V_2(0,0)], which is odd in p, and t is even in p
  (S4 + S6). The check is diagnostic: |p| t -> 0 linearly (out-tadpole-check.txt l.8-11), where a surviving degree -1
  part would give a nonzero constant.
- **Smoothness (l.69-71).** HOLDS.
  - k enters only through V_2, which is real-analytic. Its denominators are E(P) + E(P +- k) >= 2 E_min, 1/E(P), and
    R(P +- k) with 2 + b >= 1.3.
  - D^{-1}(p) = O(1/|p|) is integrable and does not depend on k. So T is C^infinity, and an even C^2 function has
    |grad T| <= C|k|.
- **Caveat, acknowledged at l.64-65.** The T-par mutants in pit_tadpole_check.py are blind for t (l.6: both 1.8e-15).
  The T-par line therefore proves nothing about t by itself. The direct t(p,k) - t(p,-k) test does carry the weight.

### R2. Lemma J (l.74-145). HOLDS
- **Remainder degree accounting (l.113-117).** Complete. With pieces of degree -1, 0, 1, >=3 at each propagator (the
  scalar part is exactly 1/2, so there is no degree-2 piece) and 0, 1, 2, >=3 at each vertex:
  - the cheapest remainder products are S_{>=3} S_{-1} V^(0) V^(0) (degree 2) and S_{-1} S_{-1} V^(>=3) V^(0) (degree 1);
  - every product of degree <= 0 is homogeneous rational.
- **Parity of the pieces.** A homogeneous piece of degree j has parity (-1)^j: S_{-1} is odd, S_1 = odd degree-5 over
  Q_2^2 is odd, and V^(v) has parity (-1)^v. So the b_{-1} oddness at l.120 is right.
- **The scaling argument at l.121-122.** Correct, because W is scale-invariant.
- **J2 (l.130-133).** In q = p + k, D^{-1}(q) is k-free. For a = -1 the product is <= C|k|^{d+1}/|q|. For a >= 0,
  |q| <= |k|/4 gives |q|^a |k|^{d-a} <= |k|^{d+1}/|q|. Each d_k lands on either:
  - a polynomial V^(v)(q-k, k), bounded by C|k|^{v-1};
  - a homogeneous piece at |q-k| ~ |k|;
  - a remainder, bounded by (|p|+|k|)^2 or |q-k|^2.
  So the factor is C/|k|. Hence |d_k b_0(q-k,k)| <= C/|q|, and d >= 1 gives C|k|/|q|. Both follow.
- **Cosmetic.** l.131 "a vertex at scale <= 2|k|" should read 9|k|/4 (|p| + |k| <= 5|k|/4 + |k|). The constant only.
- **Numerical check (refute3/check_J.py, bubble b only, both k components, 6 k-directions):**
  - J2: max over 4 q-directions of |q| |grad_k b(q-k,k)| is 1.13-1.16. It is flat in |k| = 1e-1 to 1e-3 and in
    |q|/|k| = 1e-1 to 1e-3. Surviving degree -2 or -1 parts would make it grow like |k|^-2 or |k|^-1.
  - J4, the intermediate region (never checked before): |k| |grad_k b(p,k)| <= 12.03, 12.10, 12.10 at |k| = 1e-1, 1e-2,
    1e-3, and |b| <= 7.75. It is flat, so |d_k b| <= C/|k| there, as J4 states.

### R3. Lemma B(i) (l.214-239). HOLDS
- **Near/far split of the fixed integrand (l.229-233).**
  - On supp phi_inf, |p| >= |k|/8 and |p+k| >= |k|/8. If |p| <= |k|/8 then |p+k| >= 7|k|/8, so phi_1 = 0 and
    phi_inf = 0.
  - phi_inf = 1 for |p| > 5|k|/4.
  - The near part is J4 times area O(k^2), which is O(|k|).
- **Oddness (l.235).** Differentiate S4, b(-p,-k) = b(p,k), in k and set k = 0: d_k b(-p,0) = -d_k b(p,0). The
  torus distance is p -> -p symmetric, and C/|p| is integrable, so the term vanishes. Correct.
- **Cutoff-derivative terms (l.226-227, 229).**
  - |d_k psi(|q|/|k|)| and |d_k psi(|p+k|/|k|)| are <= C/|k| on the annuli.
  - On |k|/8 <= |p| <= |k|/4, |p+k| >= 3|k|/4, so W <= (5/4)^2/((1/8)(3/4)) < 27, and b is bounded.
  - Area O(k^2), so the total is O(|k|).
  - Differentiating the phi_1 piece in q and the phi_inf piece in p is legitimate, because each is a separate function
    of k.
- **The rest (l.237-238).** It integrates to C|k|(1 + ln(1/|k|)), as stated.

### R4. Lemma B(ii) (l.241-252). HOLDS
- The support discs have radius 2 rho = r_0/4, and the centres are >= r_0/2 apart in torus distance. So their
  interiors are disjoint and psi_0 + psi_1 <= 1.
- psi = 1 on [0, 1/8], so the rest is supported where |p|, |p+k| >= rho.
- In q, |q - k| >= r_0/4, so every factor except D^{-1}(q) is analytic in k. This gives |d_k b| <= C/|q| uniformly on
  the compact set.
- d_k of psi_1(|p+k|/(8 rho)) is bounded.
- Continuity follows by dominated convergence.

### R5. Lemma C, the [F4] replacement wording (l.189-194). WOUND (premise false; conclusion and value HOLD)
- **The false sentence, l.192.** "The difference M^(-2)(u, khat) - M^(-2)(u, 0) is ... integrable near u = 0". It is
  not.
  - Near u = 0, M^(-2)(u, khat) ~ 1/|u|, because only S_{-1}(u) is singular. M^(-2)(u, 0) ~ 1/|u|^2, the very term
    l.189 calls non-integrable. So the difference is ~ -M^(-2)(u, 0) ~ 1/|u|^2 there.
  - refute3/check_C_wording.py, the 00 component:

        eps=1e-02: int_{eps<|u|<0.5} |D| =  31.75
        eps=1e-04:                          68.60
        eps=1e-06:                         105.46
        eps=1e-08:                         142.31

    The integral grows by 36.85 per two decades, i.e. like ln(1/eps). It does not converge.
- **The conditional convergence is at the wrong end (l.189-190).** After p = t u the cutoff is chi(t|u|), which equals
  1 near u = 0. Radiality is therefore irrelevant there.
  - Near u = 0 the actual integrand M^(-2)(u, khat) is absolutely integrable (~1/|u|). The non-integrability at u = 0
    is created by the file's own subtraction of M^(-2)(u, 0).
  - The conditional (angular-mean) convergence that matters as t -> 0 is at |u| ~ 1/t -> infinity. That is where the
    radial chi is used.
- **Provenance.** The file inherited "near u = 0" from refute2/REPORT.md l.52 (F4), which also says "near u = 0". This
  is the reviewer's framing passed back into the file without being checked.
- **Why it is only a WOUND.** The conclusion survives a correct split. Subtract M^(-2)(u, 0) only on |u| >= 2:
  - ∫ chi(t|u|) M^(-2)(u, khat) = ∫_{|u|<2} M^(-2)(u, khat) + ∫_{|u|>=2} chi(t|u|)[M^(-2)(u, khat) - M^(-2)(u, 0)];
  - the second term converges by dominated convergence, since the bracket is O(|u|^-3);
  - the dropped piece ∫_{|u|>=2} chi(t|u|) M^(-2)(u, 0) is exactly 0 for radial chi.
  The limit exists and does not depend on chi's profile.
- **B = -1/(2 pi) (l.195-201): HOLDS.** I redid it:
  - tr[pslash gamma_nu qslash gamma_mu] = 2(p_mu q_nu + p_nu q_mu - delta p.q);
  - Pi_00 - Pi_11 = ∫ 4(p_0 q_0 - p_1 q_1)/(p^2 q^2);
  - with Feynman parameters, l_0^2 - l_1^2 drops out under the radial cut. The shift is harmless for a log-divergent
    integrand, since the surface term is O(1/R).
  - The result is -4 ∫ dx x(1-x) kappa^2/(4 pi x(1-x) kappa^2) = -1/pi, so B = -1/(2 pi).
  - This is externally anchored: the independent full-kernel value Pi_T(2^-12) = 0.318309884 = 1/pi would move if B
    were different.

### R6. [F5], the second l.252 sum (PI-T-LEMMA.md l.271-273). HOLDS
- beta = L^2/(e l)^2 (Rev. 6.2 l.23). kappa_TI >= 0.9 beta, so |1/(beta + x) - 1/beta| <= C/(beta^2 lambda), with the
  -2c_UV part absorbed via lambda <= 8.
- The sum is (C/beta^2) sum_{0<|n|<L} (L^2/(4 pi^2 |n|^2)) (1 + ln(L/|n|)). It is ~ (C/beta^2) (L^2/(4 pi^2)) pi ln^2 L,
  which is O((e l)^4 ln^2 L / L^2).
- It is <= C (e l)^2/L for every L >= 1, since (e l)^2 <= 1 and ln^2 L / L <= 4/e^2. So the mean bound at l.269 is
  unchanged.

## Overall
- **No KILL.** One WOUND (R5: Lemma C's l.189-192 wording). HOLDS: R1 (S6, all three claims), R2 (J0-J4 and the
  remainder accounting), R3 (B(i)), R4 (B(ii)), R6 (F5).
- **The B computation and Pi_T(0) = 1/pi are unaffected.**
- **Not reached in the time box:**
  - J1's |alpha| = 2 bound, checked numerically on the cone (used by Lemma A (ii) and B(i)'s far part);
  - J3 for the bubble alone. refute2's check_phi0.py covers m = t + b, not b.
  - The most likely remaining way the HOLDS are wrong: the J checks use real e_mu and six directions, and the
    constants (about 12 in J4) are near-singular-region suprema over a coarse p-grid. A finer grid near
    |p+k| = |k|/8 could raise the constant, but not the |k| scaling.

## What would settle R5
Replace l.189-193 with the split above (subtract M^(-2)(u, 0) only on |u| >= 2). Then re-run check_C_wording.py with
eps fixed and 0.5 replaced by an outer radius R -> infinity: int_{2<|u|<R} |D| must converge.

VERDICT: PARTIALLY REFUTED

WOULD HAVE TO BECOME (lead, unverified):
- **Root.** l.189-192 subtracts the k = 0 continuum integrand everywhere. That manufactures a non-integrable 1/|u|^2
  at u = 0, and the text then attributes the radial-cutoff mechanism to u = 0, where chi(t|u|) = 1.
- **Smallest change.** Write ∫ chi(t|u|) M^(-2)(u, khat) as:
  - ∫_{|u|<2} M^(-2)(u, khat), absolutely integrable, with singularities ~1/|u| and ~1/|u + khat|;
  - plus ∫_{|u|>=2} chi(t|u|)[M^(-2)(u, khat) - M^(-2)(u, 0)], with bracket O(|u|^-3), by dominated convergence;
  - plus ∫_{|u|>=2} chi(t|u|) M^(-2)(u, 0) = 0, by the zero angular mean and radial chi.
  State that the conditional convergence is at |u| -> infinity.
- **Checkable, not protective.** Each of the three integrals carries a convergence statement that can be checked
  numerically.
