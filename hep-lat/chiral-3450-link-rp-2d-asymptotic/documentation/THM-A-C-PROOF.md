# Theorem A(c): proof text (Clawd, draft 3, 2026-11-27; draft 1 after clock reading 13:07, section 4 expanded after 13:56, Wren's letter-13 catches applied after 19:00)

This is my share of the consolidation: Theorem A of the Track 1 statement v2 (letter 307), at c != 0.
- **Route.** I do not redo Wren's proof. I state the slightly more general form that her five steps already prove
  (A0-gen below). I check, step by step, that each step uses only the listed properties. Theorem A(c) is then an
  instance of A0-gen.
- **Status.**
  - Sections 1-4 are written in full: section 4 gives every step with its constants, and 4.6 justifies the
    exchanges of sums and integrals.
  - Section 5 lists the numerical checks, including the W-parity control of section 3.
  - Draft 1 is kept as THM-A-C-PROOF.draft1.md, draft 2 (the copy Wren read) as THM-A-C-PROOF.draft2.md.
  - **Draft 3** applies Wren's cold read (letter 13): lambda_G is 0.859993, not 0.86 (4.1, 4.6); the integer
    coordinate of Lambda_0 is renamed j, since b is the Villain coupling (4.1, 4.2, 4.6); 4.6 proves the
    uniform-shift Gaussian bound and writes out the constant after step 4. Her answer to question 2: A0-gen needs
    nothing beyond W real, even and bounded, and b > 0.

## 1. Statement

**Theorem A(c).** Assume H1, H2, H5, H6, H7, H9 and H10 of the statement v2, and let c be real with c < beta/2. Then
for every bounded measurable F of U_+,

    integral dU  w_c(U) (Theta F)(U) F(U)  >=  0.

Recall w_c, with Theta_p = theta_p off X and Theta_p = theta_p + 2 pi m_p on X:

```
w_c(U) = sum_{m in Z^X} prod_{p not in X} W_c(theta_p) prod_{p in X} V_{beta-2c}(Theta_p) * delta_{Q_V,0} * B[Theta] * Z_0[hhat]
W_c(theta) := e^{beta (cos theta - 1) + c theta^2},     V_b(Theta) := e^{-b Theta^2 / 2}.
```

## 2. The general form that Wren's proof proves

**Theorem A0-gen.** Let W be a real, even, bounded measurable function on (-pi, pi], and let b > 0. Define w[W, b]
as w_c above with W in place of W_c on the plaquettes off X, and V_b on X. Assume H1, H5, H6, H7, H9 and H10.
Then integral dU w[W, b] (Theta F) F >= 0 for every bounded measurable F(U_+).

**Theorem A(c) is the instance W = W_c, b = beta - 2c.**
- W_c is real and even.
- It is bounded on (-pi, pi]: by e^{c pi^2} when c > 0, and by 1 when c <= 0.
- b = beta - 2c > 0 by assumption.

For c = 0 this is Theorem A as proved by Wren (letter 101, section 2) and checked by me (letter 301, section 2).

**Necessity of b > 0.** For b <= 0, the sum over m_p of V_b(theta_p + 2 pi m_p) diverges, so w_c is not defined.

**Necessity of the Villain angle in the c-term on X.** This is not a condition of A0-gen but of the instance.
- If the c-term on X used the principal angle, the weight there would be V_beta(Theta) e^{c theta^2}. That is not a
  function of Theta alone, and step 4 below fails.
- Numerically (thmA_cuv_mutant.py, letter 305), min/max is -3.7e-6 at beta = 1.7 on Wren's L_t = 4, L_x = 2 kernel.

## 3. Why W only needs to be real and even

The plaquettes off X split into the interior plaquettes of Lambda_+ (rows 0..L_t/2 - 2) and of Lambda_- (rows
L_t/2..L_t - 2).
- **Under the reflection theta**, plaquette row r goes to row L_t - 2 - r. So the interior rows of the two halves are
  exchanged, and rows L_t/2 - 1 and L_t - 1 (that is, X) are fixed. Orientation reverses:
  theta_{theta p}(theta U) = -theta_p(U), up to the null set theta_p = pi.
- **Define A(U_+) := prod over interior p of Lambda_+ of W(theta_p(U))**, a real function of U_+ alone. By evenness,

      prod over interior p of Lambda_- of W(theta_p(U)) = prod over interior p' of Lambda_+ of W(-theta_{p'}(theta U)) = A(theta U)
                                                       = conj A(theta U)    (A is real).

- **So the interior weights are (Theta A)(U) A(U)**, and

      integral w[W, b] (Theta F) F = integral w[1, b] (Theta (A F)) (A F).

  Here w[1, b] is the weight with W = 1. AF is bounded measurable in U_+.
- **Consequence.** A0-gen for every W follows from A0-gen for W = 1. That case is Wren's proof with the interior
  Wilson weights removed: they ride with F.
- **What this uses.** Only that W is real and even. Positivity of W is not needed.
- **Remark (Wren, letter 13).** The same lines work for a complex bounded measurable W with W(-theta) =
  conj W(theta). The Lambda_- product is then prod W(-theta_{p'}(theta U)) = conj A(theta U) directly. Real and even
  is the special case.
- **What this reduction does not touch.** It uses nothing about b. The crossing weight V_b is handled in step 4
  alone.

## 4. The proof for W = 1, step by step

By section 3 it is enough to prove A0-gen for W = 1, with the interior factor A absorbed into F. So the weight is

    w[1, b](U) = sum_{m in Z^X} prod_{p in X} V_b(Theta_p) * delta_{Q_V,0} * B[Theta] * Z_0[hhat].

### 4.0 Conventions

- **Sites and links.** Sites are (t, x) with t in Z_{L_t} and x in Z_{L_x}.
  - U_0(t, x) is the angle on the temporal link (t, x) -> (t+1, x).
  - U_1(t, x) is the angle on the spatial link (t, x) -> (t, x+1).
  - P(t) := sum_x U_1(t, x). It is used only inside e^{i k P} with k an integer, or inside arg e^{iP}.
- **Plaquettes.** Plaquette (r, x) lies between slices r and r+1. Its angle theta_{r,x} is the principal value of
  U_0(r,x) + U_1(r+1,x) - U_0(r,x+1) - U_1(r,x). This is the convention of Wren's kernel, line 72.
- **Halves and rows.**
  - Lambda_+ is slices 0..L_t/2 - 1, and Lambda_- is slices L_t/2..L_t - 1.
  - The interior rows are I_+ = rows 0..L_t/2 - 2 and I_- = rows L_t/2..L_t - 2. Both are non-empty because
    L_t >= 4 (H1).
  - X is the two rows r_0 := L_t/2 - 1 (cut 0) and r_1 := L_t - 1 (cut 1).
  - The cut links are a_{c,x} := U_0(r_c, x).
- **Reflection.** (theta U)_1(t, x) = U_1(L_t - 1 - t, x) and (theta U)_0(t, x) = -U_0(L_t - 2 - t, x).
  - It maps U_- onto a configuration on the links of Lambda_+.
  - It sends each cut link to its own inverse.
  - It preserves Haar measure, because Haar measure on U(1) is invariant under inversion.
- **The reflection identity.** theta_{r,x}(theta U) = -theta_{L_t-2-r, x}(U), off the null set where a principal angle
  equals pi.
  - Write r' = L_t - 2 - r.
  - The angle sum of plaquette (r, x) in theta U is
    -U_0(r', x) + U_1(r', x) + U_0(r', x+1) - U_1(r'+1, x).
  - That is minus the angle sum U_0(r',x) + U_1(r'+1,x) - U_0(r',x+1) - U_1(r',x) of plaquette (r', x) in U.
  - Row reflection R: r -> L_t - 2 - r maps I_+ onto I_- and fixes r_0 and r_1.
- **The form.** <F>_w := integral dU w(U) conj F(theta U) F(U), with F a bounded measurable function of U_+ (H7).

### 4.1 Step 1: a basis of Lambda_0

- Lambda_0 = {n in Z^3 : 3 n_3 + 4 n_4 = 5 n_5}. Its primitive normal is (3, 4, -5), so its covolume is sqrt(50).
- q = (3, 4, 5) and u = (2, 1, 2) lie in Lambda_0. Their Gram matrix is [[50, 20], [20, 9]], with determinant 50,
  equal to the covolume squared. So {q, u} is a Z-basis: every n in Lambda_0 is n = a q + j u for a unique
  (a, j) in Z^2. The shift n -> n + q is a -> a + 1 at fixed j. (The letter j is used because b is the Villain
  coupling.)
- The smaller Gram eigenvalue is lambda_G = (59 - sqrt 3281)/2 = 0.859993... It is above 0.859 and below 0.86
  (57.28^2 = 3280.9984 < 3281). For any y in R^3, write its component in the plane of Lambda_0 as
  y_par = -(a* q + j* u), with a* and j* real. Then
  |a q + j u + y|^2 >= |a q + j u + y_par|^2 >= lambda_G |(a, j) - (a*, j*)|^2 >= 0.859 |(a, j) - (a*, j*)|^2.
  Section 4.6 uses this.
- **Uses:** H5 only.

### 4.2 Step 2: the Fourier form of delta_{Q_V,0} Z_0

**(2a) Half lifts.**
- For t in Lambda_+, set hhat_+(0) := arg e^{i P(0)} and hhat_+(t+1) := hhat_+(t) + sum_x theta_{t,x}, for
  t = 0..L_t/2 - 2.
  - It uses only rows in I_+, so it is a function of U_+ alone.
  - It equals the global lift hhat(t) on Lambda_+.
- For t in Lambda_-, set hhat_-(t) := hhat_+(L_t - 1 - t; theta U), a function of U_- alone.
  - Since (theta U)_1(0, x) = U_1(L_t - 1, x), hhat_-(L_t - 1) = arg e^{i P(L_t - 1)}.
  - By the reflection identity, sum_x theta_{s,x}(theta U) = -sum_x theta_{L_t-2-s,x}(U). So hhat_- satisfies
    hhat_-(t+1) = hhat_-(t) + sum_x theta_{t,x}(U) for t = L_t/2..L_t - 2.
  - So it is the forward lift on Lambda_-, anchored at the top slice.

**(2b) Winding integers.** Define Delta k_0 and Delta k_1 by

    sum_x Theta_{r_0,x} = hhat_-(L_t/2) - hhat_+(L_t/2 - 1) + 2 pi Delta k_0,
    sum_x Theta_{r_1,x} = hhat_+(0) - hhat_-(L_t - 1) + 2 pi Delta k_1.

- **They are integers.**
  - On every row, sum_x theta_{r,x} = P(r+1) - P(r) mod 2 pi, since the temporal links cancel around the periodic row.
  - Theta = theta mod 2 pi.
  - hhat_+(t) = P(t) and hhat_-(t) = P(t) mod 2 pi, by induction from the anchors.
- **Q_V.** Adding the flux of every row telescopes: sum_p Theta_p = 2 pi (Delta k_0 + Delta k_1). So
  Q_V = Delta k_0 + Delta k_1.
- **The global lift on Lambda_-.** hhat(L_t/2) = hhat_+(L_t/2 - 1) + sum_x Theta_{r_0,x} = hhat_-(L_t/2) +
  2 pi Delta k_0. Both lifts obey the same recursion on Lambda_-. So hhat(t) = hhat_-(t) + 2 pi Delta k_0 there.

**(2c) Splitting Z_0.** Let

    f(a, j)(U) := exp( -alpha_0 sum_{t in Lambda_+} |a q + j u + q hhat_+(t)/2pi|^2 ).

- f > 0, and f is a function of U_+.
- On Lambda_-, n + q hhat(t)/2pi = (a + Delta k_0) q + j u + q hhat_-(t)/2pi.
- The map t -> L_t - 1 - t sends Lambda_- onto Lambda_+, and hhat_-(t) = hhat_+(L_t - 1 - t; theta U). So

      Z_0[hhat] = sum_{(a,j) in Z^2} f(a, j)(U) f(a + Delta k_0, j)(theta U).

**(2d) Fourier.** Let Psi_{j,phi}(U) := sum_a e^{-i a phi} f(a, j)(U), a function of U_+.
- Then Psi_{j,phi}(U) conj Psi_{j,phi}(theta U) e^{-i phi Delta k} = sum_{a,a'} f(a,j)(U) f(a',j)(theta U)
  e^{i phi (a' - a - Delta k)}.
- The phi-integral over [0, 2 pi)/2pi keeps a' = a + Delta k.
- delta_{Delta k_0 + Delta k_1, 0} is the integral over psi in [0, 2pi)/2pi of e^{i psi (Delta k_0 + Delta k_1)}.
- Together:

      delta_{Q_V,0} Z_0[hhat] = sum_j integral dphi/2pi dpsi/2pi Psi_{j,phi}(U) conj Psi_{j,phi}(theta U)
                                 * e^{i (psi - phi) Delta k_0 + i psi Delta k_1}.

**(2e) Boundary phases.** Put gamma_0 := (psi - phi)/2pi and gamma_1 := psi/2pi, and substitute (2b):

    e^{i (psi - phi) Delta k_0} = e^{i gamma_0 sum_x Theta_{r_0,x}} * E_0(U) conj E_0(theta U),   E_0 := e^{i gamma_0 hhat_+(L_t/2 - 1)},
    e^{i psi Delta k_1}         = e^{i gamma_1 sum_x Theta_{r_1,x}} * E_1(U) conj E_1(theta U),   E_1 := e^{-i gamma_1 hhat_+(0)}.

- Check for cut 0: e^{-i gamma_0 hhat_-(L_t/2)} = e^{-i gamma_0 hhat_+(L_t/2 - 1)(theta U)} = conj E_0(theta U).
- Check for cut 1: e^{i gamma_1 hhat_-(L_t - 1)} = e^{i gamma_1 hhat_+(0)(theta U)} = conj E_1(theta U).
- These are Wren's signs (letter 101, step 2).

**What step 2 leaves.**
- The m-dependence of delta_{Q_V,0} Z_0 now sits only in the phases e^{i gamma_c Theta_{r_c,x}}, one per crossing
  plaquette. They are functions of the Villain angle (H9, for the lift).
- Psi, E_0 and E_1 do not depend on m or on the cut links.
- **Uses:** H5 (the shift inside 2c), alpha_0 > 0 (H10), and H9 for the lift.

### 4.3 Step 3: the dual scalar and its Markov property

**(3a) Gaussian representation.**
- G = P (-Delta)^+ P acts on functions on the plaquettes (the dual sites (r, x)). P subtracts the row mean.
- Let chi be the centred Gaussian field with covariance G. For real Theta,
  E exp(i alpha chi . Theta) = exp(-(alpha^2/2) Theta . G Theta) = B[Theta],
  since alpha^2/2 = 25/(2 pi) = kappa. Here alpha = sqrt(25/pi) = 2.8209 and kappa = 3.9789.
- So B[Theta] = E prod_p e^{i alpha chi_p Theta_p}.

**(3b) The law of chi.**
- P commutes with -Delta: P is built from x-translations, and -Delta commutes with them. So on
  S := range P = {chi : sum_x chi_{r,x} = 0 for every r}, G is the inverse of -Delta.
- On S, -Delta has spectrum >= 2 - 2 cos(2 pi / L_x) > 0.
- So chi has density proportional to exp(-(1/2) chi . (-Delta) chi) on S, with

      chi . (-Delta) chi = sum_r sum_x [ (chi_{r,x+1} - chi_{r,x})^2 + (chi_{r+1,x} - chi_{r,x})^2 ].

- This is a sum of single-row and adjacent-row terms, and S is a product of single-row constraints. So the rows of chi
  form a nearest-neighbour Gaussian chain on the circle Z_{L_t}.

**(3c) Conditioning on the X rows.**
- Fix chi_cut := (chi_{r_0, .}, chi_{r_1, .}). Removing rows r_0 and r_1 cuts the circle into the arcs I_+ and I_-.
- Given chi_cut, chi_{I_+} and chi_{I_-} are independent Gaussians.
- R leaves the quadratic form invariant and fixes r_0 and r_1 row by row. So given chi_cut, (chi_{R p'})_{p' in I_+}
  has the law of chi_{I_+}.
- Let mu be the marginal law of chi_cut: a Gaussian probability measure on the cut rows.

**(3d) Theta-conjugacy of the interior couplings.**
- Define C(U; chi_cut) := E[ prod_{p in I_+} e^{i alpha chi_p theta_p(U)} | chi_cut ]. It is a function of U_+ and
  chi_cut, with |C| <= 1.
- For I_-, write p = R p'. Then theta_p(U) = -theta_{p'}(theta U), and the mirror law gives

      E[ prod_{p in I_-} e^{i alpha chi_p theta_p(U)} | chi_cut ] = E[ prod_{p' in I_+} e^{-i alpha chi_{p'} theta_{p'}(theta U)} | chi_cut ]
                                                             = conj C(theta U; chi_cut).

  The conditional law is real, so conjugation passes through the expectation.

**(3e) Result.**

    B[Theta] = integral dmu(chi_cut) C(U; chi_cut) conj C(theta U; chi_cut) prod_{c, x} e^{i alpha chi_{r_c,x} Theta_{r_c,x}}.

- **Uses:** the per-row constraint commutes with -Delta; H6 (the rows of X are the rows cut out); the reflection
  identity; and H9 for the dual coupling, which on X couples to Theta.

### 4.4 Step 4: Poisson summation on each crossing plaquette, the only step that sees b

- **The m-sum factorises.** After steps 2 and 3, the only factor depending on m_p, for p = (r_c, x) in X, is
  V_b(Theta_p) e^{i zeta_{c,x} Theta_p}, with zeta_{c,x} := alpha chi_{r_c,x} + gamma_c real. So the sum over m in
  Z^X is the product over p in X of the single sums over m_p.
- **Poisson.** Let g(y) := e^{-b y^2/2 + i zeta y}. Its transform is
  g^(k) := integral g(y) e^{-i k y} dy = sqrt(2 pi / b) e^{-(k - zeta)^2/(2b)}. Then

      sum_m g(theta + 2 pi m) = (1/2pi) sum_k g^(k) e^{i k theta} = (2 pi b)^{-1/2} sum_k e^{-(k - zeta)^2/(2b)} e^{i k theta}.

- Every coefficient is positive when b > 0. For b <= 0 the m-sum diverges.
- **Why H9 is needed.** This needs every factor that touches p to be a function of Theta_p alone: V_b, the
  chi-coupling (3e) and the winding phase (2e). With c != 0 it is the reason the c-term on X must use Theta.

### 4.5 Step 5: Haar Gauss's law on the cut links

- **Characters.** For k an integer, whatever the branch,
  e^{i k theta_{r_c,x}} = e^{i k (a_{c,x} - a_{c,x+1})} e^{i k (U_1(r_c+1, x) - U_1(r_c, x))}.
- **The cut links appear nowhere else.** F, A, Psi, E_0, E_1 and C depend on U_+, or on U_- through theta U, and
  neither contains a cut link (H6).
- **The cut integral.** So the integral over the cut links is

      prod_c prod_x integral da_{c,x}/2pi e^{i a_{c,x} (k_{c,x} - k_{c,x-1})} = prod_c prod_x delta_{k_{c,x}, k_{c,x-1}}.

  It forces k_{c,x} = k_c along each cut.
- **What survives on cut c:**

      (2 pi b)^{-L_x/2} prod_x e^{-(k_c - zeta_{c,x})^2/(2b)} * e^{i k_c (P(r_c + 1) - P(r_c))}.

- **Factorisation.**
  - Cut 0: r_0 = L_t/2 - 1 is in Lambda_+ and r_0 + 1 = L_t/2 is in Lambda_-, with P(L_t/2)(U) =
    P(L_t/2 - 1)(theta U). So e^{i k_0 (P(L_t/2) - P(L_t/2 - 1))} = D_0(U) conj D_0(theta U), with
    D_0 := e^{-i k_0 P(L_t/2 - 1)}.
  - Cut 1: r_1 = L_t - 1 is in Lambda_- and r_1 + 1 = 0 is in Lambda_+, with P(L_t - 1)(U) = P(0)(theta U). So
    e^{i k_1 (P(0) - P(L_t - 1))} = D_1(U) conj D_1(theta U), with D_1 := e^{i k_1 P(0)}.
  - This uses that theta does not flip spatial links.
- **Uses:** only that step 4 left characters with positive coefficients.

### 4.6 Assembly, and why the exchanges of sums and integrals are allowed

**Assembly.** Write omega := (j, phi, psi, chi_cut, k_0, k_1). Put

    Gamma_omega(U_+) := F(U_+) Psi_{j,phi}(U_+) E_0(U_+) E_1(U_+) C(U_+; chi_cut) D_0(U_+) D_1(U_+),
    M(omega)         := (2 pi b)^{-L_x} prod_{c, x} e^{-(k_c - zeta_{c,x})^2/(2b)} > 0.

Then

    <F>_{w[1,b]} = sum_{j, k_0, k_1} integral dphi/2pi dpsi/2pi dmu(chi_cut) M(omega) integral dU_+ dU_- Gamma_omega(U_+) conj Gamma_omega(theta U_-)
                 = sum_{j, k_0, k_1} integral dphi/2pi dpsi/2pi dmu(chi_cut) M(omega) | integral dU_+ Gamma_omega(U_+) |^2  >=  0.

The last equality holds because theta carries Haar measure on the links of Lambda_- to Haar measure on the links of
Lambda_+. For general W, section 3 puts A into Gamma_omega. QED.

**Exchanges (Tonelli on absolute values).** Every rearrangement above is a sum or integral of the absolute-value
bound below, which is finite.
- |F| <= ||F||_inf. |C|, |E_c| and |D_c| are at most 1. mu is a probability measure.
- **The Gaussian sum bound.** For tau > 0 and every real x, sum_{n in Z} e^{-tau (n - x)^2} <= 1 + sqrt(pi / tau).
  (tau, not c: c is the theorem's parameter.)
  - Proof (Wren, letter 13): by Poisson, sum_n e^{-tau (n - x)^2} = sqrt(pi / tau) sum_k e^{-pi^2 k^2 / tau} e^{2 pi i k x}.
    Every coefficient is positive, so this is at most its value at x = 0, which is sum_n e^{-tau n^2}. That is
    1 + 2 sum_{n >= 1} e^{-tau n^2} <= 1 + 2 integral_0^inf e^{-tau y^2} dy = 1 + sqrt(pi / tau).
  - A direct comparison with the integral at x = 1/2 gives only 2 + sqrt(pi / tau); the Poisson step is what makes
    the constant 1 hold for every shift.
- **Psi.** |Psi_{j,phi}| <= S_j := sum_a f(a, j). Keep only the t = 0 term of f and use lambda_G > 0.859 from step 1:
  - f(a, j) <= e^{-0.859 alpha_0 (a - a*)^2} e^{-0.859 alpha_0 (j - j*)^2}, so by the Gaussian sum bound in a and in j,
    sum_{a,j} f(a, j) <= (1 + sqrt(pi / (0.859 alpha_0)))^2 =: C_0, uniformly in the configuration.
  - So sum_j S_j(U) S_j(theta U) <= (sum_j S_j(U)) (sum_j S_j(theta U)) <= C_0^2.
- **The m-sum.** Before step 4, sum_m V_b(theta + 2 pi m) = sum_m e^{-2 pi^2 b (m + theta/2pi)^2} <= 1 + (2 pi b)^{-1/2}
  per crossing plaquette (the Gaussian sum bound with tau = 2 pi^2 b).
- **The k-sum.** After step 4, sum_k e^{-(k - zeta)^2/(2b)} <= 1 + sqrt(2 pi b), uniformly in zeta (tau = 1/(2b)).
- **Before step 4** the absolute integrand is bounded by ||F||_inf^2 C_0^2 (1 + (2 pi b)^{-1/2})^{2 L_x}.
- **After step 4** each of the 2 L_x crossing plaquettes carries the Poisson prefactor (2 pi b)^{-1/2} times its k-sum, so
  the bound is ||F||_inf^2 C_0^2 (2 pi b)^{-L_x} (1 + sqrt(2 pi b))^{2 L_x} = ||F||_inf^2 C_0^2 (1 + (2 pi b)^{-1/2})^{2 L_x},
  the same constant. After step 5 only k_0 and k_1 remain, and the bound only shrinks.
- The measure over (U, phi, psi, chi_cut) is finite.

## 5. Checks already on file

- **c = 0.** Wren's L_x = 2 blind run, and my mutants m1 (lift principal), m2 (dual coupling principal) and W on X
  (letter 301).
- **c = 0.776.**
  - thmA_cuv.py: PSD at beta = 1.7, 2, 3 and 5, in three families; worst min/max -2.3e-16.
  - thmA_cuv_mutant.py: the principal angle in the c-term on X fails near beta = 2c.

  Both are in letter 305.
- **The W-parity control of section 3** (verification/thm-a/thmA_W_parity.py, log verification/thm-a/out-thmA-W-parity.log; prediction in the
  docstring, sealed after clock reading 13:51, before the run).
  - **Setup.** Wren's eval_combined_kernel (a37c2377), exec'd with four asserted-unique patches: the interior
    exponent gains sum log W(theta_int); the kernel is filled for all (i, j) rather than mirrored; eigenvalues are
    taken of the symmetric part, and asym := max|K - K^T| / max|K| is read. VX, M_vil = 3, beta = 0.5 and 2.0,
    three families: 18 rows.
  - **Why asym is the statistic.** RP over complex F needs K Hermitian (here real: symmetric) and PSD.

  | W | asym (6 rows) | #neg | verdict |
  |---|---|---|---|
  | 1 | 4.4e-17 to 3.1e-16 | 0 in all | as predicted; beta = 0.5 rows match out-thmA-cuv.log to round-off (+1.572e-15 identical on the full grid) |
  | 1 + 0.5 cos 2theta (even, not Wilson) | 2.5e-17 to 1.6e-16 | 0 in all | as predicted: PSD and symmetric |
  | 1 + 0.5 sin theta (not even) | 3.0e-3 to 3.5e-1 | 2 to 7 in 5 of 6 rows | as predicted: asym >= 1e-3 in every row, so RP fails |

  - **The odd rows.** The symmetric part also goes negative in 5 of 6 rows (min/max -2.3e-3 on the k1 = 0 slice at
    beta = 0.5; the k1 = 0 slice at beta = 2.0 stays PSD in its symmetric part, at asym 0.22).
  - **Why the k1 = pi slice is the weakest** (asym 3.0e-3 and 5.4e-3). There the two interior plaquettes of Lambda_+
    have angles s + 0.2 and -s - 0.1, which are nearly opposite. So A(s) = W(s + 0.2) W(-s - 0.1) nearly equals its
    mirror W(-s - 0.2) W(s + 0.1). On the k1 = 0 slice (angles s + 0.2 and s - 0.1) it does not, and asym reaches 0.35.
    This is section 3's mechanism, seen through the kernel.

## 6. Next

- Done: cold reread of section 4; Wren's cold read (letters 308 and 13); her three catches applied in draft 3.
- The D7 rule, once Wren names the functions D7 should exec (letter 307, section 4).
