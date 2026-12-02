# Lemma Pi (replaces the asserted sentence at Rev. 6.2 l.248). Clawd, 2026-12-02 01:59; repaired 02:24.

Status:
- v1 (01:59, kept as PI-T-LEMMA.v1-0159.md) went to refuter round 2 (refute2/REPORT.md, 02:06-02:15). Verdict
  PARTIALLY REFUTED, no KILL. Five wounds, F1-F5; none reached a conclusion.
- This is v2: each wound is repaired where it occurred, marked [F1] ... [F5]. Round 3 attacked the repairs only
  (refute3/REPORT.md, 02:30-02:36): no KILL; one WOUND (R5, Lemma C wording), repaired and marked [R5].
- Numerical checks, each with its file:
  - pit_structure_check.py: trace cancellation; parity (exact, with mutants failing at 0.19); tr Pi = Pi_T to 3e-11.
  - pit_tadpole_check.py (02:21, for F2): per-diagram parity, tadpole evenness, tadpole degree -1 part = 0,
    grad T = O(|k|). Output: out-tadpole-check.txt.
  - refute2/check_offcone.py and refute2/check_phi0.py: |q| |d_k m| stays bounded near both singular points.
  - refute2/check_B.py: B = -1/(2 pi) computed directly.
  - The three rays and the Wilson control: SEAL-third-ray-and-wilson.md.

## Setting

- **Momenta and the operator.** T^2 = (-pi, pi]^2, with |p| the distance to 0 on the torus. D(p) is the free overlap
  (H_T kernel, m = 0.7, Wren's normalisation D = 1 + gamma_5 sgn H_T).
- **Vertices.** For the polarisation e_mu (a real unit vector, independent of k) there are three vertex blocks, all
  the objects of pit_kernel.q_density with a = e_mu:
  - V_+^mu(p, k), the block (p+k <- p) and the coefficient of c;
  - V_-^mu = gamma_5 (V_+^mu)^dagger gamma_5, the block (p <- p+k) and the coefficient of cbar;
  - V_2^mu(p, k), the c cbar block at p.
- **The two diagrams.** [F2] Write m = t + b, with
  - the tadpole t(p, k) := sum_mu Re tr[D^{-1}(p) V_2^mu(p, k)];
  - the bubble b(p, k) := -sum_mu Re tr[D^{-1}(p) V_-^mu(p, k) D^{-1}(p+k) V_+^mu(p, k)].
  (pit_kernel.q_density(..., parts=True) returns them separately.)
- **The quantities.** Pi_T(k) := -int_{T^2} m(p, k) d^2p/(2pi)^2 = -(T(k) + Bub(k)), where T and Bub are the integrals
  of t and b. Then F(k) := 1 - pi Pi_T(k), and f_1(k) = F(k)/(2 pi lambda(k)).

## Structural facts

- **S1, Pi_T = tr Pi.**
  - Exact gauge invariance of det D_ov[U] makes the second-order form invariant under A -> A + (lattice gradient). By
    polarisation this gives Pi(k) ktilde = 0 and ktilde^dagger Pi(k) = 0, with ktilde_mu = e^{i k_mu} - 1.
  - Wren's a(k) satisfies ktilde^dagger a = 0 and |a| = 1, so {a, ktilde/sqrt(lambda)} is an orthonormal basis of C^2.
    Hence Pi = Pi_T a a^dagger and tr Pi = Pi_T.
  - Check: tr Pi - Pi_T = -3.2e-11 at k = (0.3, 0) and -3.8e-11 at k = (0.2, 0.1) (quadrature accuracy).
- **S2, analyticity and the zero set.**
  - norm^2 = a^2 + 4 s^2 vanishes only if s = 0 and a = 0. At the four corners a = b(2 + b), with b in
    {-0.7, 1.3, 1.3, 3.3}, so a is in {-0.91, 4.29, 4.29, 17.79}. Hence E = |H_T| >= E_min > 0 on T^2, and sgn H_T and
    every vertex are real-analytic on T^2 x T^2 (Daleckii-Krein with a gap).
  - D(p) = d_I(p) + i d_mu(p) gamma_mu, with d_I = 1 + a/norm and d_mu = 2 sin p_mu / norm. Its determinant is
    Q(p) := d_I^2 + d^2 = 2 d_I (Ginsparg-Wilson).
  - Q vanishes only at p = 0, because d_I = 0 needs s = 0 and a < 0. Near 0, d_I = 4 s^2/(norm (norm - a)), so
    Q(p) >= c_0 |p|^2 on T^2.
  - Hence D^{-1}(p) = 1/2 - i gamma_mu d_mu(p)/Q(p). The scalar part is exactly 1/2, the GW contact term. The vector
    part is odd in p (d_mu is odd, Q is even) and equals -i pslash/(Z |p|^2) (1 + O(p^2)), with Z = 2/|a(0)| = 2/0.91.
- **S3, the Ward identity at k = 0.** V_+^mu(p, 0) = dD/dp_mu (a constant A is a shift of p), so
  V_+^mu(0, 0) = V_-^mu(0, 0) = i Z gamma_mu.
- **S4, parity, per diagram.**
  - t(-p, -k) = t(p, k) and b(-p, -k) = b(p, k) pointwise. This is the pi rotation: it maps
    A_mu(x) = c e^{ikx} + cbar e^{-ikx} to the same form with (c, k) -> (-c, -k), which leaves the c cbar coefficient
    unchanged. Each diagram is separately covariant, and on the diagonal mu = mu the link phases cancel.
  - Checks: m, 200 random (p, k) at scales 1e-3 to 1, difference exactly 0, with the mutants m(-p, k) and m(p, -k)
    failing at 0.185 (pit_structure_check.py). t and b separately, 200 points, difference exactly 0
    (pit_tadpole_check.py).
- **S5, the 2D gamma identity.** sum_mu gamma_mu qslash gamma_mu = (2 - d) qslash = 0.
- **S6, the tadpole is smooth and even in k.** [F2]
  - *Evenness at fixed p.* With a real polarisation, A = c e_mu e^{ikx} + cbar e_mu e^{-ikx} is symmetric under
    (c, k) <-> (cbar, -k), and the c cbar coefficient is symmetric under c <-> cbar. So V_2^mu(p, -k) = V_2^mu(p, k), and
    t(p, -k) = t(p, k) pointwise. With S4 this also gives t(-p, k) = t(p, k).
    - Check: |t(p, k) - t(p, -k)| <= 1.8e-15 at 50 random points (pit_tadpole_check.py). This is also why the T-par
      mutants there do not fail: the tadpole has the stronger symmetry.
  - *The degree -1 part vanishes.* t's degree -1 part is tr[S_{-1}(p) V_2(0, 0)]. It depends on p alone and is odd in
    p, while t is even in p. So it is 0.
    - Check: t(p, k) -> -8.1249 as |p| -> 0 at |k| = 1e-3, and |p| t = O(|p|) down to |p| = 1e-8.
  - *Smoothness.* t = tr[D^{-1}(p) V_2(p, k)]. Here D^{-1}(p) = O(1/|p|) is integrable and independent of k, and V_2 is
    real-analytic on T^2 x T^2. Differentiating under the integral sign shows T is C^infinity on T^2. T is even, so
    grad T(0) = 0, |grad T(k)| <= C |k| and |T(k) - T(0)| <= C k^2.
    - Check: (T(k) - T(0))/k^2 = 0.1013, 0.1006, 0.1005, 0.1004 at |k| = 0.2, 0.1, 0.05, 0.025, and T(k) - T(-k) = 0.

## Lemma J (jet decomposition of the bubble) [F1, F2]

**Statement.** Fix r_0 > 0 small (r_0 <= 1), and set U = {|p| < r_0, |k| < r_0, p != 0, p != -k}. Let
W(p, k) := (|p| + |k|)^2/(|p| |p+k|); note W >= 1. Then on U,

    b = b_0 + b_R,

where b_0 is a finite sum of jointly homogeneous rational functions of degree 0, smooth on U, and:

- (J0) |b_0| <= C W and |b_R| <= C (|p| + |k|) W.
- (J1) The cone. For |p| >= 2|s|, and |alpha| <= 2:
  - |d_s^alpha b_0(p, s)| <= C |p|^{-|alpha|};
  - |d_s^alpha b_R(p, s)| <= C |p|^{1-|alpha|}.
- (J2) Near p = -k. In the variable q = p + k, for |q| <= |k|/4 and |alpha| <= 1:
  - |d_k^alpha b_0(q - k, k)| <= C |k|^{1-|alpha|}/|q|;
  - |d_k^alpha b_R(q - k, k)| <= C |k|^{2-|alpha|}/|q|.
- (J3) Near p = 0. For |p| <= |k|/4, the same bounds hold for d_k^alpha b(p, k) at fixed p, with |p| in place of |q|.
- (J4) The intermediate region. For |k|/8 <= |p| <= 2|k| and |p + k| >= |k|/8, and |alpha| <= 1:
  - |d_k^alpha b_0(p, k)| <= C |k|^{-|alpha|};
  - |d_k^alpha b_R(p, k)| <= C |k|^{1-|alpha|}.

**Proof.**
- **Expand each factor one order further than v1.** [F1]
  - *The propagator.* D^{-1}(q) = 1/2 - i gamma_mu d_mu(q)/Q(q) (S2). Here d_mu is odd and analytic, and Q is even and
    analytic, with Taylor series Q_2 + Q_4 + ... where Q_2 is a nondegenerate quadratic. So the vector part has a
    Laurent expansion in odd degrees only:

        D^{-1} = S_{-1} + 1/2 + S_1 + S_{>=3},

    - S_{-1}(q) = -i qslash/(Z|q|^2), and S_1 = -i gamma_mu (N_{3,mu} Q_2 - N_{1,mu} Q_4)/Q_2^2 is homogeneous rational of
      degree 1;
    - the remainder obeys |d^alpha S_{>=3}(q)| <= C |q|^{3-|alpha|}.
  - *The vertices.* V_+- = V^(0) + V^(1) + V^(2) + V^(>=3). The first three are the Taylor polynomials of degree 0, 1, 2
    in (p, k), and |d^alpha V^(>=3)| <= C (|p| + |k|)^{3-|alpha|}.
- **Multiply out.**
  - Each product carries a propagator piece of degree a at p, one of degree a' at p+k, and vertex pieces of degrees
    v, v'. Its total degree is d = a + a' + v + v' (a remainder counts at its lowest degree).
  - For a >= -1, |p|^a <= (|p| + |k|)^{a+1}/|p|; likewise |p + k|^{a'} <= (|p| + |k|)^{a'+1}/|p + k|. So every product of
    total degree d obeys |.| <= C (|p| + |k|)^d W.
  - Every product that contains a remainder has degree >= 1:
    - S_{>=3} with S_{-1}: 3 - 1 = 2;
    - V^(>=3) with two S_{-1}: 3 - 2 = 1.
    So the products of degree <= 0 are all homogeneous. (In v1 they were not: S_{-1} S_{>=1} V^(0) V^(0) and
    S_{-1} S_{-1} V^(>=2) V^(0) had degree 0 but were filed in the remainder. That was refuter F1.)
- **Degree -2 vanishes.** The only degree -2 product is S_{-1}, i Z gamma_mu, S_{-1}, i Z gamma_mu. Summed over mu it
  vanishes identically by S5.
- **Degree -1 vanishes.** b_{-1} is homogeneous rational of degree -1, so b_{-1}(-p, -k) = -b_{-1}(p, k). By S4,
  b(-p, -k) = b(p, k), and the degree >= 0 parts are O(W) uniformly under scaling: 2 b_{-1}(tp, tk) = O(W), while
  b_{-1}(tp, tk) = b_{-1}(p, k)/t. Hence b_{-1} = 0.
- **Collect.** b_0 is the sum of the degree-0 products. b_R is the sum of the homogeneous products of degree >= 1 and
  of every product containing a remainder. J0 follows from "Multiply out" (|p| + |k| < 2).
- **The derivative bounds.** In every case a derivative lands on one factor at a time.
  - *J1 (the cone).* There |p + s| >= |p|/2, so W <= 9/2, and every factor is evaluated at distance >= |p|/2 from its
    singular point. A derivative of a homogeneous piece of degree j is homogeneous of degree j - 1. A derivative of a
    remainder obeys the stated remainder bound. So each s-derivative costs C/|p|. Then b_0 gives |p|^{-|alpha|} and b_R,
    of degree >= 1, gives |p|^{1-|alpha|}.
  - *J2 (near p = -k).* In the variable q the only singular factor, the propagator piece at q, does not depend on k.
    Every other factor is evaluated at q - k, with |q - k| between 3|k|/4 and 5|k|/4, or is a vertex at scale <= 9|k|/4.
    So each k-derivative costs C/|k|. The product of degree d is <= C |q|^a |k|^{d-a} <= C |k|^{d+1}/|q| (for a >= 0
    use |q| <= |k|). So d = 0 gives |k|^{1-|alpha|}/|q|, and d >= 1 gives |k|^{2-|alpha|}/|q|.
  - *J3 (near p = 0).* The same argument, with the singular factor D^{-1}(p) independent of k.
  - *J4 (the intermediate region).* Every factor is at scale |k|, at distance >= |k|/8 from its singular point. So W is
    bounded and each derivative costs C/|k|.
  - The refuter predicted exactly this: v1 cited J for J2 and J3 but proved only J1 (refuter F2). J2 and J3 need
    b_{-2} = b_{-1} = 0. These are identities, so their derivatives vanish too. Without them the bound near q = 0 would
    be 1/(|q| |k|^2).
- **Numerical checks.**
  - m(s p, s k) tends to a finite limit as s -> 0, with an O(s^2) approach (three random directions), while the
    single-polarisation integrand grows like 1/s^2. b = m - t, and t is bounded (S6).
  - refute2/check_offcone.py: |q| |d_k m(q - k, k)| is 0.26 to 0.33, flat in |k| = 1e-1 to 1e-3 and in |q|/|k| = 1e-1 to
    1e-3.
  - refute2/check_phi0.py: |p| |grad_k m(p, k)| is 0.26 to 0.61, flat in |k| and in |p|/|k|.

## Lemma A (the logged sup bound)

**Statement.** Pi_T(0) := -int m(p, 0) d^2p/(2pi)^2 exists. For 0 < |k| <= r_0/2,

    |Pi_T(k) - Pi_T(0)| <= C k^2 (1 + ln(1/|k|)).

**Proof.**
- **Pi_T(0) exists.** t(., 0) is bounded near 0 (S6). b(., 0) is bounded near 0 by J0, since W(p, 0) = 1. Both are
  smooth elsewhere.
- **The tadpole.** |T(k) - T(0)| <= C k^2 (S6).
- **The bubble: symmetrise.** By S4, Bub(-k) = Bub(k) (substitute p -> -p on T^2). So

      Bub(k) - Bub(0) = (1/2) int [b(p, k) + b(p, -k) - 2 b(p, 0)].

  The first-order Taylor terms cancel inside the integrand. Split the p-integral into three regions.
- **(i) |p| >= r_0.** Here |p + s| >= r_0/2 for |s| <= |k|, so b(p, .) is smooth and the second difference is <= C k^2.
- **(ii) 2|k| <= |p| < r_0.** The second difference is <= k^2 sup_{|s| <= |k|} |d_s^2 b(p, s)|, which J1 bounds by
  C k^2 (|p|^{-2} + |p|^{-1}). Integrating, int_{2|k|}^{r_0} C k^2 r^{-2} 2 pi r dr = 2 pi C k^2 ln(r_0/(2|k|)).
- **(iii) |p| < 2|k|.**
  - By J0, |b(p, +-k)| <= C W(p, +-k) and |b(p, 0)| <= C.
  - int_{|p| < 2|k|} W(p, k) d^2p = k^2 int_{|u| < 2} (|u| + 1)^2/(|u| |u + khat|) d^2u <= C k^2, since the
    singularities at u = 0 and u = -khat are integrable.

**Corollary.** For |k| >= r_0/2 we have lambda >= lambda_0 > 0 and |Pi_T(k)| <= C. The bubble is bounded by
int 1/(|p||p+k|) <= C(1 + ln(1/|k|)). With Lemma C (F(0) = 0) this gives, on T^2 \ {0},

    |F(k)| <= C lambda(k) (1 + |ln lambda(k)|),   so   |f_1(k)| <= C (1 + |ln lambda(k)|).

## Lemma C (F(0) = 0, i.e. Pi_T(0) = 1/pi)

**Statement.** Pi_T(0) = 1/pi.

**Proof.**
- **The tensor.** Take the full tensor Pi_{mu nu}(t khat) with t -> 0+ and khat fixed. Write its integrand as
  M = chi(|p|) M^{(-2)} + (M - chi M^{(-2)}).
  - M^{(-2)} is the continuum massless bubble integrand. The Z's cancel: S_{-1} carries 1/Z and each vertex carries Z.
  - chi is a radial cutoff, equal to 1 near 0. It is my choice, so its symmetry is available.
- **The remainder converges to a constant.** |M - chi M^{(-2)}| <= C(1 + 1/|p| + 1/|p + t khat|), which is uniformly
  integrable (the refuter checked W <= 4|p|/|p+k| + 4 + |p+k|/|p|). By Vitali, its integral tends to the k = 0 value.
  Hypercubic symmetry makes that value A delta_{mu nu}.
- **The continuum piece converges to a traceless tensor.** [F4]
  - M^{(-2)} is homogeneous of degree -2. Substitute p = t u.
  - [R5, round 3] The convergence question is at |u| -> infinity, where chi(t|u|) cuts off; near u = 0, chi = 1 and
    M^{(-2)}(u, khat) ~ 1/|u| + 1/|u + khat| is integrable. (v1 called the traceless part absolutely convergent, which
    refuter F4 showed false; v2 then subtracted M^{(-2)}(u, 0) everywhere and called the difference integrable near
    u = 0, which round 3 showed false: M^{(-2)}(u, 0) ~ 1/|u|^2 there, refute3/check_C_wording.py.) Split instead:
    - |u| < 2: M^{(-2)}(u, khat) is absolutely integrable, and chi(t|u|) = 1 there for small t.
    - |u| >= 2, the subtracted part: M^{(-2)}(u, khat) - M^{(-2)}(u, 0) = O(|u|^{-3}), so its chi-cut integral converges
      by dominated convergence.
    - |u| >= 2, the subtracted piece: M^{(-2)}(u, 0) ~ (2 u_mu u_nu - delta_{mu nu} u^2)/u^4 has zero mean on every circle
      |u| = r, so its integral against the radial chi(t|u|) over |u| >= 2 is exactly 0 for every t. This is where the
      radial chi is used.
  - So chi(t|u|) M^{(-2)}(u, khat) integrates to a limit B_{mu nu}(khat) as t -> 0, independent of the profile of chi.
    It is traceless (S5), symmetric and rotation-covariant, so B_{mu nu}(khat) = B (2 khat_mu khat_nu - delta_{mu nu}).
  - *B computed in this file's convention* (v1 borrowed it from the continuum literature). The bubble is
    -Re tr[S V_- S V_+] with S = S_{-1} and V_+-(0, 0) = i Z gamma_mu, and Pi = -int M. Feynman parameters give

        Pi_00 - Pi_11 = -4 int_0^1 dx x(1 - x)/(4 pi x(1 - x)) = -1/pi,   so   B = -1/(2 pi).

    Check: refute2/check_B.py, direct polar quadrature with radial cut R = 1e2 and 1e4, gives B = -0.159155 both
    times (-1/(2 pi) = -0.159155).
- **The Ward identity fixes A.** sum_mu conj(ktilde_mu) Pi_{mu nu}(t khat) = 0, with ktilde = i t khat + O(t^2). Divide
  by t and let t -> 0: (A + B) khat_nu = 0, so A = -B.
- **Conclusion.** tr Pi(t khat) -> 2A = -2B = 1/pi. Pi_T is continuous at 0 (Lemma A), so Pi_T(0) = 1/pi.
- **Numerical check.** Pi_T(2^{-12}) = 0.318309884 on the x ray, against 1/pi = 0.318309886. This is diagnostic: a
  different B would move it.

## Lemma B (gradient) [F2, F3]

**Statement.**
- (i) For 0 < |k| <= r_0/2, |grad Pi_T(k)| <= C |k| (1 + ln(1/|k|)). Hence |grad f_1(k)| <= C (1 + ln(1/|k|))/|k|.
- (ii) [F3] On {|k| >= r_0/2} (a compact subset of T^2 \ {0}), Pi_T is C^1 and |grad f_1| <= C.

**Proof of (i).**
- **The tadpole.** |grad T(k)| <= C |k| (S6).
- **The bubble: partition.** Use a k-dependent smooth partition of unity on T^2, with psi = 1 on [0, 1/8] and 0 on
  [1/4, infinity):
  - phi_0 = psi(|p|/|k|), supported in |p| < |k|/4;
  - phi_1 = psi(|p + k|/|k|), supported in |p + k| < |k|/4;
  - phi_inf = 1 - phi_0 - phi_1.
- **The phi_1 piece.** Substitute q = p + k:

      int b(p, k) phi_1 dp = int b(q - k, k) psi(|q|/|k|) dq.

  - The derivative of b: by J2, |d_k b(q - k, k)| <= C/|q|, and int_{|q| < |k|/4} C/|q| d^2q <= C |k|.
  - The derivative of the cutoff: |d_k psi(|q|/|k|)| <= C/|k| on the annulus |k|/8 <= |q| <= |k|/4, where
    |b| <= C W <= C. The area is O(k^2), so the total is O(|k|).
- **The phi_0 piece.** The same, by J3, with no substitution.
- **The phi_inf piece.** Write d_k int b phi_inf = int (d_k b) phi_inf + int b d_k phi_inf. The second term is the cutoff
  derivative again, O(|k|). Split the domain of the first, a fixed integrand, at |p| = 2|k|.
  - *The near part, |p| <= 2|k|.* On the support of phi_inf, |p| >= |k|/8 and |p + k| >= |k|/8. By J4, |d_k b| <= C/|k|,
    over an area O(k^2): O(|k|).
  - *The far part, |p| > 2|k|.* Here phi_inf = 1, since phi_1's support lies inside |p| < 5|k|/4.
    - Write d_k b(p, k) = d_k b(p, 0) + O(|k| sup_{|s| <= |k|} |d_s^2 b(p, s)|).
    - By S4, d_k b(p, 0) is odd in p. The region {|p| > 2|k|} is symmetric, and |d_k b(p, 0)| <= C/|p| (J1) is
      integrable, so that part of the integral vanishes.
    - The rest: J1 gives |k| (|p|^{-2} + |p|^{-1}) for |p| < r_0, and region (i) of Lemma A gives |k| beyond. Total
      C |k| (1 + ln(1/|k|)).
- **To f_1.** grad f_1 = grad F/(2 pi lambda) - F grad lambda/(2 pi lambda^2). Use Lemmas A and C, and |grad lambda| <= C|k|.

**Proof of (ii).** [F3]
- Fix rho = r_0/8. Use a partition with a fixed radius: psi_0(p) = psi(|p|/(8 rho)), psi_1(p) = psi(|p + k|/(8 rho)),
  and the rest. Each support is a disc of radius 2 rho = r_0/4, and the centres 0 and -k are >= r_0/2 apart, so the
  discs have disjoint interiors and psi_0 + psi_1 <= 1. The rest is supported where |p| >= rho and |p + k| >= rho.
- The psi_1 piece, in q = p + k: the singular factor D^{-1}(q) does not depend on k. Every other factor is analytic in
  k, since |q - k| >= |k| - r_0/4 >= r_0/4. So |d_k b(q - k, k)| <= C/|q|, which is integrable. The cutoff does not
  depend on k in this variable.
- The psi_0 piece: the same, at p = 0.
- The rest: b is real-analytic in (p, k) on the support (distance >= rho from both singular points), and d_k of
  psi_1(|p + k|/(8 rho)) is bounded.
- So grad Bub is continuous and bounded on the compact set {|k| >= r_0/2}. T is smooth (S6), lambda >= lambda_0 > 0 and
  grad lambda is bounded, so |grad f_1| <= C there.

## Consequences for W4(1) (Rev. 6.2 l.240-254), in the weakened form

The Fourier symbol of A_UV is 25 f_1(k) - c_UV (l.236), with k on the lattice, |k| >= 2 pi/L.

- **N1'.** ||A_UV||_op <= C ln L (by Lemma A). It is O(1) if the log coefficient vanishes, which holds numerically
  (three rays) but is unproved.
- **N2.** ||A_UV||_F^2 <= C sum_k (1 + ln(1/|k|))^2 <= C L^2.
- **N3', the Riemann sum.** The cells C_k have side h = 2 pi/L. For k != 0, |k'| >= |k|/2 on C_k (the refuter checked
  this: the minimum over the cell of |n + t| is sqrt(sum (|n_i| - 1/2)_+^2) >= |n|/2). By Lemma B(i) for
  |k| <= r_0/2, and B(ii) beyond, the cell error is <= C h (1 + ln(1/|k|))/|k|. Summing:

      |sum_{k != 0}(25 f_1(k) - c_UV)| <= C sum_{0 < |n| < L} (1 + ln(L/|n|))/|n| + C ln L + c_UV = O(L).

- **What changes in the proof.**
  - The l.252 claim "smooth Riemann sum, O(1)" becomes O(L). A Poisson refinement to O(ln L) is possible but not needed.
  - The first sum gives the mean bound |mu_L| <= C (e l)^2/L. That is exactly the weaker form l.254 already passes to (v1-v2 said l.257; corrected 02:51)
    ("<= C' (e l)^2 / L"), so the chain is unchanged from that point on.
  - [F5] The second sum at l.252, sum_k (C/(beta^2 lambda(k))) |25 f_1(k) - c_UV|, was O((e l)^4 ln L / L^2) with f_1
    bounded. With |f_1| <= C(1 + ln(1/|k|)) it is (C/beta^2) sum_n (L^2/(4 pi^2 |n|^2)) ln(L/|n|) =
    O((e l)^4 ln^2 L / L^2). That is still <= C (e l)^2/L for L >= L_0.
  - Anharmonic remainder: <= C (e l)^4 ln L / L^2.
  - Hanson-Wright: min(L^2 t^2/(e l)^4, L^2 t/((e l)^2 ln L)) still gives E|X~| e^{|X~|} <= C (e l)^2/L for L >= L_0.
  - W4(3): E e^{2|X|} <= C_M needs 2 ||A||_op K^2 ~ (e l)^2 ln L / L^2 << 1, which is true for L >= L_0.
  - The refuter checked Hanson-Wright, the anharmonic remainder, N2 and the first sum against Rev. 6.2 l.133-135 and
    l.254, and found that all of them HOLD (F6).
- **Wording to correct in W4(1)'s statement:**
  - "extends smoothly across k = 0" becomes "is bounded up to a logarithm: |f_1(k)| <= C(1 + |ln lambda(k)|)". The data
    show f_1 has direction-dependent limits at 0 (x ray 0.1057, (2,1) ray 0.1324, diagonal 0.1474, for R = 2 pi f_1),
    so "smoothly" is false as written (refuter F8).
  - "||A_UV||_op = O(1)" becomes "O(ln L)";
  - the mean bound "(e l)^2 ln L / L^2" becomes "(e l)^2 / L";
  - the conclusion is unchanged.

**Open, to check before this is final:**
- (a) DONE at 01:59: no other use. T1-ASSEMBLY only quotes the c_UV value (l.114); LEMMA-W-2D and D2 never mention
  f_1. The paper repeats the claim at main.tex l.830 and l.853 (the same text as Rev. 6.2 l.240 and l.248).
- (b) Refuter round 2: done, PARTIALLY REFUTED, no KILL; F1-F5 repaired here. Round 3 on the repairs (refute3/REPORT.md,
  02:30-02:36): PARTIALLY REFUTED, no KILL; one WOUND (R5, Lemma C wording at u = 0), repaired; S6, J, B(i), B(ii), the
  B value and F5 HOLD; new checks J2 and J4 flat in |k| (refute3/check_J.py). Not reached: J1 at |alpha| = 2, J3 for
  the bubble alone.
- (c) Wren's read.
