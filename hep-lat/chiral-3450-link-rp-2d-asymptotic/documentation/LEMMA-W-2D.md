# Lemma W in 2D: H4's measure on flat fields, derived, with constants. v2.1

**Changes v2 -> v2.1** (after clock reading 08:42, on Wren's cold read of letter 317, her 2026-11-28-06; v2 kept
as LEMMA-W-2D.v2.md).
- Her verdict: every statement of (W1)-(W6) and every certified constant holds. Two proof lines needed repair, and
  with them patched, Lemma W (2D, flat fields) is PROVED.
- (W1)(i) is rewritten on U_h itself. Its eigenbasis e^{i p_n.x} v(k_n(h)) has p_n independent of h, so it is already
  transported, with no kinematic phase. v2's plane waves were U_[w(h)]'s eigenbasis, whose connection is not diagonal;
  only its trace mattered, so v2's conclusion stood, but its diagonal-phase step did not. The closure is now an exact
  mode permutation of sign +1.
- (W4)'s last step: eps is continuous on R, since the jumps of C_exact and C_int cancel, so W_0 = eps follows by
  connectedness for every L. v2's "both sides are small" is not certified at L = 8.
- Nits: the T3 figures (2.2e-10, 7.6e-15, <= 4.9e-15), the bound columns at 4 digits (rounded down at 2 digits in v2),
  L_0's second condition in (W6), and the pullback convention in (W1)(iii).
- Every one of her points was checked against the text and the logs before it went in.

Clawd, Sat 11-28. v1 was written after the clock read 02:26 (the work began at 02:04). v2 follows a refuter round
(03:12-03:27, verdict WOUNDED: no step of W1-W6 false, section 0 claiming more than the logs carry). Scripts lw1-lw5.py,
lw2n.py and their out-*.log are in this folder. This file lifts D5-ANALYTIC.md's "modulo Lemma W". There, Lemma W was
read from KK 0709.3656, which is set on the 4D lattice. The flat-field part also feeds Wren's W5(4) (the s = 0 end of
KK's s-family).

**Changes v1 -> v2.**
- (W1)(ii)-(iii) are now derived directly from KK's formula at flat fields. The Luscher requirement and the citation of
  Wren's letter are gone, and so is section 5's hypothetical fallback.
- The det R weight is KK's own (their (3.37)), not a reading of mine.
- M1, M2 and the positivity of Re N.N are certified (T9, lw5.py), no longer grid sups.
- The reality of Zbar is credited to (W4), not to Prop H.
- The D5 differences at L = 12 and 16 are given with their N spread (lw2n.py).
- Numbers corrected: the diagonal rate is 1.22 (not 1.18); one figure for sup|W_0|; the eps - W_0 floor at L = 32.
- "Since L is even" is deleted (the step holds for every L).
- "Explicit" now carries Lemma H's L_0.

## 0. Status, in one screen

- **What D5 needed.** On flat fields U_h, how does H4's weight differ from the transport product of Lemma M (d5.py,
  KK's Wilson-line term set to 0), and by how much?
- **The answer (Lemma W below).**
  - Z^H4[U_h] = kappa_L Z^tr[U_h] exp(-i int_gamma Wbar.dh).
  - Wbar is the O(2,Z) average of the 2D transcription of KK's Wilson-line term.
  - That term is built from the flat-torus curvature C(h). C(h) is an explicit Fourier series; its constant term
    cancels by H5 (sum chi q^2 = 9 + 16 - 25 = 0).
- **Three structural facts.**
  - (a) KK's W_0 is exactly Lemma Q's charge remainder: W_0(h_1) = eps(h_1) := C_exact - C_int. So under H4 the h_0-charge
    is the integer C_int with no rounding, and the transport's closure defect (1.2e-2 at L = 8) is what the Wilson-line
    term exists to remove.
  - (b) The "axis" part of W (the coefficients c_(0,Ll) = c_(Ll,0)) is O(2,Z)-invariant, so averaging changes only the
    off-axis part. That part is O(c_(L,L)), about e^{-1.22 L}. (T2: ln(c_(m-2,m-2)/c_(m,m))/2 = 1.225 at m = 10 and
    1.217 at m = 30. T8: the ratios of sup|Wbar_0 - W_0| give 1.222 from L = 8 to 16.)
  - (c) Under H4, Zbar(h_1) comes out real up to one global phase. The residual Im is 3.7e-8 at L = 16 (N = 64). It is
    the discrete-transport floor, falling by about 4.5 per doubling of N (lw2n.py). Under the transport weight it is
    6.7e-6 and flat in N. The unaveraged W^KK gives the same residual as Wbar to 4 digits, so the reality comes from
    (W4)'s closure (which both share) together with the time reflection of the transport. It is not evidence for the
    O(2,Z) average or for the covariance behind Prop H. Flat fields cannot test those.
- **Constants (certified, T9).**
  - |c_(0,m)| <= M1 e^{-0.7|m|} with M1 = 13.24.
  - |c_(m0,m1)| <= M2 e^{-0.4(|m0|+|m1|)} with M2 = 5.388.
  - The coefficients sampled sit under these by factors of about 73 (c_(0,m), m = 8..32 even) and 770 (c_(m0,m1),
    m0, m1 in {8, 12, 16, 20, 24}).
  - The measured sups at L = 16 (grid maxima): sup|C| = 1.23e-4 (T3), sup|W_0| = 1.430e-5 (T4, 64 points in h_1) and
    sup|Wbar - W^axis| = 1.2e-8 (T8). Section 4 has the table.
- **What this changes in D5.**
  - Theorem D5, step 1: the term O(L^{nu_5} e^{-L/varrho}) with unspecified constants becomes
    2 pi sup|W^off| mean|Z|/|Zbar| = O(e^{-0.8 L}/c_T). That is explicit for L >= L_0, Lemma H's threshold for
    T_lat >= T_cont/2. At L = 8-12 the bound is vacuous (section 4).
  - Lemma H's "rounding of C absorbed into E" is no longer needed under H4.
  - The measured D5 (letter 305, transport weight) differs from H4's at L = 8: L^2 D5 = 1.472 / 1.159, 1.439 / 1.148
    and 1.436 / 1.149 (tr / H4 at N = 32, 64, 128). That difference is robust.
  - At L >= 12 the difference is below the N-grid error of D5. H4 minus tr in L^2 D5:
    - L = 12: -2.7e-4, +1.5e-3, +2.3e-3 at N = 32, 64, 128. The sign flips, then the difference grows; not converged.
    - L = 16: +2e-5, +1.4e-4, +1.8e-4.
    - The H4 values themselves move by about 1e-2 between N = 32 and 64 (L = 16: 1.2201, 1.2088, 1.2102).
    - L = 24 was run at N = 64 only (no difference at 5 digits).
- **Grade: PROVED on flat fields in 2D.** Mine after the refuter, confirmed by Wren's cold read (her 06) once two proof
  lines were repaired in v2.1.
  - M1, M2 and the positivity of Re N.N on the closed strips are certified by T9: Taylor bounds with explicit remainders
    on 8192^2 boxes per surface, and the minimum principle for the interior.
  - What is definition, not derivation: H4 in 2D is KK's (3.33) and (3.37) transcribed to two dimensions. Time 0 plays
    KK's 4, space 1 plays KK's 1, and the weight is (1/8) det R over O(2,Z).
  - With that text fixed, every step of (W1)-(W6) is derived. The two steps v1 called readings are now derived from it
    (section 3, (W1)(ii)).

## 1. Setting

- **Species, kernel, modes.** These are as in D5-ANALYTIC.md section 1: s in {(3,+1), (4,+1), (5,-1)}, m = 0.7, AP-AP,
  L even, k_n(h) = (2 pi (n + 1/2) + q h)/L, and n = N/|N| with N as there.
- **Flat fields.**
  - The uniform field is U_h(x, mu) = e^{i h_mu / L} (charge 1; species s sees its q_s-th power).
  - KK's Wilson-line field U_[w(h)] carries e^{i h_mu} on the links with x_mu = L - 1, and 1 elsewhere.
  - U_h = U_[w(h)]^{Lambda_h}, a gauge transformation depending on h.
  - h and h + 2 pi e_mu are related by the large gauge transformation e^{-2 pi i q x_mu / L}. It is periodic on the
    lattice for every L, since e^{-2 pi i q} = 1. (L even is used only for the AP-AP mode grid, H1, and not in this file.)
- **The band curvature.**
  - Omega(k) := i tr P[d_0 P, d_1 P] for P = (1 + n.sigma)/2 = P-hat_- on the mode. This equals
    -(1/2) n.(d_0 n x d_1 n) = -(1/2) N.(d_0 N x d_1 N)/|N|^3.
  - The right-handed projector (1 - n.sigma)/2 gives -Omega.
  - T1: the closed form matches finite differences of d5.eps_modes to 4.8e-10, the FD error.
  - int Omega d^2k = 2 pi, so deg n = -1.
  - Omega is even in each k_mu and symmetric under k_0 <-> k_1 (exactly, and checked).
- **Fourier coefficients.** c_m := (2 pi)^{-2} int Omega e^{-i m.k} d^2k. They are real, even in each index, symmetric
  (c_(m0,m1) = c_(m1,m0)), and c_0 = 1/(2 pi) (T2).
- **The flat-torus curvature.**
  - C(h) := sum_s i Tr{P-hat_s [d_{h_0} P-hat_s, d_{h_1} P-hat_s]}.
  - Its Wilson-line components are C = C_01. The trace runs over all modes, and d_{h_mu} = (q/L) d_{k_mu} on each mode.

## 2. Statement

**Lemma W (2D, flat fields).**

- **(W1) The flat-field measure.**
  - Along the uniform family, H4's measure current is the 1-form L^H4 = Wbar_0 dh_0 + Wbar_1 dh_1.
  - Hence Z^H4[U_h] = kappa_L Z^tr[U_h] exp(-i int_gamma Wbar.dh). Here gamma is the path along which Z^tr was
    transported (d5.py: along h_1 at h_0 = h_base, then along h_0), and kappa_L does not depend on h.
- **(W2) The curvature, exactly.**
  - C(h) = sum_s chi_s q_s^2 sum_{l in Z^2, l != 0} c_{Ll} (-1)^{l_0 + l_1} e^{i q_s l.h}.
  - The l = 0 term is sum_s chi_s q_s^2 / (2 pi) = 0 by H5.
  - In particular, int_{T^2} C d^2h = 0 exactly.
- **(W3) KK's term in 2D, and its average.**
  - Transcribe KK eq. (measure-term-Wilson-lines) to two dimensions, with time 0 in the role of KK's 4 and space 1 in
    the role of KK's 1:
    - W_0(h_1) = -(1/2 pi) int_0^{h_1} dr_1 oint dr_0 C(r_0, r_1);
    - W_1(h) = int_0^{h_0} dr_0 C(r_0, h_1) - (h_0 / 2 pi) oint dr_0 C(r_0, h_1).
  - It is periodic, and d_0 W_1 - d_1 W_0 = C (KK's identity, in our components).
  - It splits as W = W^axis + W^off.
    - W^axis = -G(h_1) dh_0 + G(h_0) dh_1, with G(t) := 2 sum_s chi_s q_s sum_{l >= 1} (-1)^l c_(0,Ll) sin(l q_s t)/l.
    - W^off = W_1^off dh_1 collects the coefficients with l_0 l_1 != 0.
  - W^axis is invariant under the det-weighted O(2,Z) pullback, so Wbar = W^axis + avg(W^off).
- **(W4) The charge closes exactly.** W_0(h_1) = -G(h_1) = eps(h_1) := C_exact(h_1) - C_int(h_1), for every h_1.
  - Here C_exact = sum_s chi q sum_{n_1} beta/2pi and C_int = sum chi q N_s are as in Lemma Q.
- **(W5) Bounds.** Take 0 < d_1 < delta_0 and d_2 > 0 inside the polystrip of analyticity. Let x_i := e^{-d_i L},
  M1(d) := sup_{k_0 real, |Im k_1| = d} |Omega| and M2(d) := sup_{|Im k_0| = |Im k_1| = d} |Omega|. Then:
  - |c_(0,m)| = |c_(m,0)| <= M1(d_1) e^{-d_1 |m|} and |c_(m0,m1)| <= M2(d_2) e^{-d_2 (|m0| + |m1|)};
  - sup|C| <= 50 [4 M1 x_1/(1 - x_1) + M2 (2 x_2/(1 - x_2))^2];
  - sup|G| = sup|W_0| <= 24 M1 (-ln(1 - x_1));
  - sup|W^off| <= 96 M2 x_2 (-ln(1 - x_2))/(1 - x_2) <= 96 M2 x_2^2 (1 + O(x_2));
  - sup|Wbar - W^axis| <= sup|W^off|.
  - At d_1 = 0.7 and d_2 = 0.4: M1 = 13.24 and M2 = 5.388, certified (T9).
- **(W6) Consequence for D5.**
  - Let Zbar^axis be Zbar under the measure Z^tr exp(-i int W^axis). It is exactly Lemma H's projection with the
    integer C_int: |Zbar^axis| = e^{L sum F} T_lat (1 + O(e^{-L delta'}/T_lat)), with no rounding term.
  - And ||Zbar^H4(h_1)| - |Zbar^axis(h_1)|| <= 2 pi sup|W^off| mean_{h_0} |Z(h_0, h_1)|.

## 3. Proofs

**(W1).**
- *(i) Transport in position space is Lemma M's momentum product.* (Rewritten in v2.1, on Wren's repair: v2 worked in
  the eigenbasis of U_[w(h)], not of U_h.)
  - Fix the antifermion basis (P_+ for left, P_- for right; U-independent).
  - On the uniform field U_h with AP-AP boundary conditions, the eigenfunctions are
    psi_n(x) = e^{i p_n.x} v(k_n(h))/sqrt V, with p_n = 2 pi (n + 1/2)/L independent of h. Indeed
    U_h(x, mu)^q psi_n(x + mu) = e^{i k_n(h)_mu} psi_n(x), since k_n(h) = p_n + q h/L. Here v(k) is transported in k.
  - Because p_n does not depend on h, (psi_m, d_{h_mu} psi_n) = delta_mn (v(k_n), d_{h_mu} v(k_n)) = 0. So {psi_n} is
    already the position-space transported basis on U_h. It carries no kinematic phase.
  - The antifermion side: D psi_n = 2 f_s(k_n) e^{i p_n.x} e_chir/sqrt V, with e_1 in P_+ (left) and e_2 in P_-
    (right), because eps v = +-v and gamma_5 e_{1,2} = +-e_{1,2}. These plane waves are h-independent. So re-expanding
    them in the fixed position basis costs only the constant det(DFT).
  - So Z^tr (position transport, L^tr = 0 along the uniform path) equals 2^{V} prod_k f_s(k), up to one constant, for
    both chiralities.
  - v2's plane waves e^{i k_n(h).x} v(k_n)/sqrt V are the eigenbasis of U_[w(h)] = Lambda_h^{-1} U_h Lambda_h. Their
    connection is not diagonal. But only its trace enters det M, and that trace still cancels det(Lambda_h^{-1}) on P_+
    and on P_-. So the two bookkeepings give the same Z^tr; v2's diagonal-phase wording was the error.
  - **Closure.** The large gauge transformation Omega_0(x) = e^{-2 pi i q x_0/L} gives
    Omega_0 psi_n(h) = psi_{n - q e_0}(h + 2 pi e_0). That is a permutation of the L^2 modes with no extra phase. Its
    sign is (-1)^{q L (L-1)} = +1 for every L and q. d5's close0 compares the transported momentum product with the
    relabelled one. So close0 is the closure of the position transport, for both chiralities.
- *(ii) KK's L-diamond, applied directly at a flat field along a flat direction.* KK's (3.33) in 2D reads
  L-diamond_eta = i int_0^1 ds Tr{P-hat_s [d_s P-hat_s, delta_eta P-hat_s]} + delta_eta int_0^1 ds sum_x A-tilde'.k (at U_s)
  + W_eta at U_[w], eta_[w], with U_s = e^{i s A-tilde'} U_[w] (sector m = 0). Take U flat (zero plaquette angles) and eta
  tangent to the flat fields. Then A^T = 0, A-tilde' = -d(ln Lambda / i) is pure gauge, and every U_s, and every
  variation of U_s along eta (KK: i[s(eta - eta_[w]) + eta_[w]] U_s), stays flat. Two 2D facts are used, both on flat fields.
  - **(F1) tr P-hat_-(x,x) = 1 for every x.** The spin trace is 1 + (1/2) tr gamma_5 D(x,x). That is gauge invariant
    and local, so it is constant in x (U is a gauge transform of the translation-invariant U_h). Its sum is V plus a
    multiple of the index, and the index is 0 in the trivial sector.
  - **(F2) q_L(x) = 0 for every x.** q_L = d* k is gauge invariant and local, so it is constant on a flat field, and
    sum_x d* k = 0.
  - **Term 1 = 0.** U_s is the gauge transform of U_[w] by e^{i s phi} with phi := ln Lambda / i, so
    d_s P-hat_s = [i Q phi, P-hat_s], where Q is the charge (q_s on species s). For an off-diagonal variation
    (P delta P P = 0), Tr P[[Y, P], delta P] = -Tr(Y delta P). So the integrand is
    sum_x Q phi(x) delta_eta tr P-hat_s(x,x), and that is 0 by (F1), because the variation stays flat.
  - **Term 2 = 0.** It is int ds sum_x [(eta - eta_[w]).k + A-tilde'.delta_eta k]. For eta flat-tangent,
    eta - eta_[w] = d omega' with omega' periodic (it has zero sum along each line, KK's delta_eta A-tilde'). So the
    first part is -sum omega' q_L = 0. The second is sum phi delta_eta q_L = 0, since q_L vanishes on all the flat
    fields the variation stays in (F2).
  - **Term 3** is W_eta at U_[w(h)] along eta_[w], whose Wilson-line components are dh_mu.
  - So along the uniform path, L-diamond_{eta_unif}[U_h] = W(h).dh. This holds at the field itself, with no
    transfer to U_[w] and no appeal to Luscher's requirement.
- *(iii) The average.* KK's (3.37) is L-bar = (1/(2^4 4!)) sum_{R in O(4,Z)} det R L-diamond with U -> U^{R^-1} and
  eta -> eta^{R^-1}. In 2D the weight is (1/8) det R over O(2,Z).
  - An image of U_h is a uniform field. Under the active pullback {U}^{R^-1}(x, mu) = U(R x, R mu), U_h maps to
    U_{R^-1 h} and eta_unif(dh) to eta_unif(R^-1 dh); under the opposite convention, h maps to R h. Re-indexing the
    sum by S = R^-1 (det S = det R) makes the two conventions give the same average. So (ii) applies at every image:
    terms 1 and 2 vanish there too, and term 3 is W(R h).R dh in the re-indexed sum.
  - Hence Wbar = (1/8) sum_R det R R^T W(R h). This is the det-weighted pullback, and the weight det R is KK's.
  - The weight is also forced: without it the average of curl W = C is 0, because C dh_0 ^ dh_1 flips sign under
    improper R. (This point is the refuter's.)
- *(iv) From the current to the weight.*
  - If v^H4 = v^tr M, then L^H4 = i sum_j (v_j^H4, delta v_j^H4). This equals i tr(M^-1 delta M), because
    (v_k^tr, delta v_l^tr) = (v_k, P delta P P v_l) = 0.
  - So det M = exp(-i int L^H4), and Z^H4 = Z^tr det M. []

**(W2).**
- Each mode block contributes chi_s (q_s/L)^2 Omega(k_n(h)).
- Omega is real-analytic on the torus. N != 0 there: by D5 Lemma A1's corner argument, b(2+b) != 0 at the four corners
  for 0 < m < 2. So the Fourier series converges absolutely.
- The grid sum is sum_{n in Z_L^2} e^{i m.k_n} = L^2 [m in L Z^2] e^{2 pi i (m/L).(1/2 + q h/2pi)}, which gives the
  phase (-1)^{l_0 + l_1} e^{i q l.h}.
- T3: the direct mode sum and the series agree to 2.2e-10 (L = 8), 7.6e-15 (L = 12) and <= 4.9e-15 (L >= 16). []

**(W3).**
- d_0 W_1 - d_1 W_0 = [C - mean_{r_0} C] + mean_{r_0} C = C.
- Periodicity in h_0 holds because W_1 contains only the l_0 != 0 modes, the "- h_0/2pi oint C" term having removed
  l_0 = 0. Periodicity in h_1 holds because W_0 contains only l_1 != 0 modes, whose primitives sin(l q h_1) are periodic.
- **The axis part.**
  - Insert (W2) and pair +-l.
  - The (0, l_1) modes give W_0 = -G(h_1).
  - The (l_0, 0) modes give W_1 = +G(h_0), since c_(m,0) = c_(0,m); the "-1" in (e^{i q l_0 h_0} - 1) cancels in the pair.
- **Invariance.**
  - Under the swap (det -1), R^T W^axis(R h) = (G(h_1), -G(h_0)), and det R flips it back to W^axis.
  - Under h_0 -> -h_0 (det -1), R^T W^axis(R h) = (-W_0, W_1)(R h) = (G(h_1), -G(h_0)), and det R flips it back.
  - The two generate O(2,Z). []
- Checks.
  - T5: max |curl W - C| <= 1.3e-10 for both W and Wbar, with seams continuous to 1e-16.
  - T8: sup|Wbar - W^KK| = 2.0e-4, 1.5e-6, 1.2e-8, 6.7e-13, 5.2e-17 at L = 8, 12, 16, 24, 32. That tracks
    |c_(L,L)| = 1.2e-5, 8.7e-8, 6.6e-10, 3.8e-14, 2.3e-18, not |c_(0,L)|.

**(W4).**
- **Stokes on the transport.** For any smooth family of projectors, the transport holonomy of the determinant line
  around the boundary of a surface S is exp(+-i int_S C). Take S = [0, 2 pi] x [0, h_1].
  - Its two vertical sides are identified by the large gauge transformation, which carries transport to transport,
    so they cancel.
  - Its horizontal sides are the h_0-loops at 0 and at h_1, whose transport holonomies are e^{2 pi i eps(0)} and
    e^{2 pi i eps(h_1)} (by Lemmas C and Q, the h_0 dependence of Z^tr is e^{i C_exact h_0} times periodic factors).
  - Hence 2 pi (eps(h_1) - eps(0)) = -int_0^{h_1} oint C = 2 pi W_0(h_1), with the sign fixed by L = i sum (v, dv) and
    dL = C.
  - T4 confirms it. max|eps - W_0| = 4.8e-13, 5.3e-13, 2.5e-12, 9.2e-13 and 9.6e-12 at L = 8, 12, 16, 24, 32, while
    max|eps + W_0| = 2 sup|eps|. Relative to sup|eps| that is 4e-11 at L = 8 and 45% at L = 32, where the Mg = 4096
    beta floor is reached. So the check discriminates at L = 8-24, where the eps beta-sum is independent of the
    c-series.
- **eps(0) = 0.** At h_1 = 0, x_s = 1/2 and the k_1 grid is symmetric under k_1 -> -k_1, while beta is odd (Lemma Q(1)).
  So C_exact(0) = 0 = C_int(0) exactly.
- **Continuity (v2.1, Wren's repair).** At each zero-mode holonomy, C_exact jumps by chi q exactly where and by as much
  as C_int does. So eps = C_exact - C_int is continuous on R, not only mod 1, and W_0 is continuous too. By Stokes,
  W_0 - eps takes values in Z. It is continuous on the connected h_1 line and 0 at h_1 = 0, so W_0 = eps as real
  numbers, for every L and h_1. (v2 said "both sides are small", which (W5) does not certify at L = 8, where
  sup|W_0| <= 1.18.) []
- **Corollary.**
  - Under W^axis, Z(h_0, h_1) = Z^tr e^{-i eps h_0} (times an h_1 phase) = Pi(h_1) e^{i C_int h_0} prod Fock (1 + E_C),
    exactly periodic in h_0.
  - T5b/T6: correcting d5's transport by W closes the h_0-loop from 7.29e-2 to 3.48e-4 at L = 8, and from 2.60e-3 to
    9.6e-6 at L = 12 (N = 64). The remainder is d5's discrete-transport error, which falls as N^-2 (T0: 2.15e-4,
    5.54e-5, 1.41e-5 at N = 32, 64, 128).

**(W5).**
- **Everything is a polynomial in c_mu = cos k_mu.** With s_mu^2 = 1 - c_mu^2 and M = 7/10:
  - P := N_3 = (3 - M - c_0 - c_1)^2 + 1 - c_0^2 - c_1^2;
  - N.N = 4(1 - c_0^2) + 4(1 - c_1^2) + P^2;
  - N.(d_0 N x d_1 N) = -4 c_0 (1 - c_1^2)(6 - 2M - 2c_0) - 4 c_1 (1 - c_0^2)(6 - 2M - 2c_1) + 4 c_0 c_1 P;
  - Omega = -(1/2) N.(d_0 N x d_1 N)/(N.N)^{3/2}.
  - T9 checks these against lw1's vector form to 3e-13 at 200 random complex points.
- **Positivity, interior from boundary.** N.N is holomorphic in each k_mu, so Re N.N is harmonic in each variable
  separately on the periodic strip (an annulus in e^{i k}).
  - On the closed strip {k_0 real, |Im k_1| <= d_1}, the minimum of Re N.N at each real k_0 is on Im k_1 = +-d_1.
  - On the closed polystrip {|Im k_mu| <= d_2}, the same holds one variable at a time, so the minimum is on the
    distinguished boundary |Im k_0| = |Im k_1| = d_2.
  - T9 certifies Re N.N >= +0.1439 on the first surface (d_1 = 0.7) and >= +0.3884 on the second (d_2 = 0.4).
  - So N.N != 0 on both closed (poly)strips, Omega is analytic there, and the principal branch of (N.N)^{3/2} is the
    one continued from N.N > 0 on the real torus.
- **One variable.** For c_(0,m), shift the k_1 contour to Im k_1 = -+d_1 at each real k_0. The vertical sides cancel
  by periodicity, so |c_(0,m)| <= M1 e^{-d_1 |m|}.
- **Two variables.** Shift both contours onto the distinguished boundary of the polystrip, so
  |c_(m0,m1)| <= M2 e^{-d_2 (|m0| + |m1|)}.
- **The sums.**
  - sup|C| <= sum_s q_s^2 sum_{l != 0} |c_{Ll}|, with sum_s q^2 = 50. Split it into the two axes and the off-axis rest.
  - sup|G| <= 2 sum_s q_s sum_{l >= 1} |c_(0,Ll)|/l, with sum_s q = 12.
  - |W_1^off| <= sum_s q_s sum_{l_0, l_1 != 0} 2 |c_{Ll}|/|l_0|.
- **The constants are certified (T9, lw5.py).** Each boundary surface is covered by 8192^2 boxes of half-width
  r = pi/8192 in (Re k_0, Re k_1). On each box, g = N.N and g = N.(d_0 N x d_1 N) are bounded by Taylor's theorem about
  the box centre:
  - the first-order term uses |d_x g| at the centre, with d_{x_mu} g = -s_mu dg/dc_mu;
  - the integral remainder is at most (1/2) r^2 (H_00 + 2 H_01 + H_11), where the H's majorise the second derivatives
    by the coefficient majorants of the polynomials, with |c_mu|, |s_mu| <= cosh(Im k_mu);
  - a relative pad of 1e-9 covers rounding.
  - The result: M1(0.7) <= 13.239 (centre maximum 13.2022) and M2(0.4) <= 5.3875 (centre maximum 5.3810). These
    agree with T7's optimiser values, 13.20 and 5.381, and with the refuter's 2048^2 grid.
  - Against them, max_m |c_(0,m)| e^{0.7 m} = 0.181 over m = 8..32 even, and max |c_m| e^{0.4|m|} = 6.97e-3 over
    m_0, m_1 in {8, 12, 16, 20, 24} (lw3.py's sampled set; only c at multiples of L enter, so even m covers every L used).
  - The bounds are loose by factors of 50-300 at L = 16-32 (section 4). The rate is the content. The measured rates
    are 0.835 -> delta_0 on the axis (T2) and 1.22 per unit of m along the diagonal (T2 and T8). The zeros of N.N on
    the polystrip sit near d = 0.61 (T7: min|N.N| on the distinguished boundary is 0.018 at d = 0.6), and 2 x 0.61 = 1.22.

**(W6).**
- Z^H4 = Z^axis e^{-i phi_off}, with phi_off := int_gamma (Wbar - W^axis).dh.
- Its oscillation along h_0 at fixed h_1 is <= 2 pi sup|avg(W^off)_0| <= 2 pi sup|W^off|.
- Then ||mean e^{-i phi} Z| - |mean e^{-i phi(h*)} Z|| <= osc(phi) mean|Z|.
- |Zbar^axis| is Lemma H's projection, by the (W4) corollary.
- mean|Z|/|Zbar| <= 2 prod(1 + e^{-L|kappa|}) / c_T by Lemmas C and H, for L >= L_0. L_0 is chosen so that
  T_lat >= T_cont/2 >= c_T (Lemma H's threshold) and also (1 + |E|)/(1 - O(e^{-L delta'}/c_T)) <= 2. That is uniform
  in h_1. Below L_0 the bound is not claimed; at L = 8-12, 1/T reaches about 950. []

## 4. Numbers (lw1-lw5 and lw2n; N = 64 for the transport runs unless stated)

| L | sup\|C\| | 50 S_L | sup\|W_0\| = sup\|eps\| (grid max, 64 pts) | bound (W5, T9) | sup\|Wbar_0 - W_0^axis\| | bound on sup\|W^off\| (W5, T9) | L^2 D5: tr / H4 (N = 64) | max\|\|Zbar_tr\|/\|Zbar_KK\| - 1\| |
|---|---|---|---|---|---|---|---|---|
| 8 | 9.96e-2 | 1.36e-1 | 1.155e-2 | 1.177 | 2.0e-4 | 0.9146 | 1.4393 / 1.1475 | 0.91 |
| 12 | 3.54e-3 | 4.78e-3 | 4.117e-4 | 7.145e-2 | 1.5e-6 | 3.547e-2 | 1.2305 / 1.2320 | 4.1e-2 |
| 16 | 1.23e-4 | 1.66e-4 | 1.430e-5 | 4.345e-3 | 1.2e-8 | 1.431e-3 | 1.20867 / 1.20881 | 1.6e-3 |
| 24 | 1.49e-7 | 2.01e-7 | 1.738e-8 | 1.607e-5 | 6.7e-13 | 2.373e-6 | 1.18516 / 1.18516 | 2.1e-6 |
| 32 | 1.85e-10 | 2.50e-10 | 2.157e-11 | 5.941e-8 | 5.2e-17 | 3.942e-9 | - | - |

- Notes on the table.
  - The "50 S_L" column uses the exact coefficients; the "bound" columns use the certified M1 and M2 (T9).
  - The sup columns are grid maxima, so they are lower estimates of the sups. For example, T5's 96^2 grid gives
    sup|W_0| = 1.448e-5 at L = 16, against T4's 1.430e-5.
  - W^off has no dh_0 component. So Wbar_0 - W_0^axis = avg(W^off)_0 = Wbar_0 - W_0^KK (T8's first column), and
    |Zbar^KK| = |Zbar^axis| exactly. The T6 comparison of avg against KK is therefore (W6)'s quantity.
  - The N = 64 h_1 grid is coarser than letter 305's runs and D5-ANALYTIC's 256-point Fock form. The L^2 D5 digits
    are not comparable with 305's (1.212 at L = 16).
  - The tr / H4 difference is resolved in N only at L = 8 (section 0; lw2n.py at N = 32 and 128). At L = 12 and 16 the
    column's last digits are N-grid artefacts.
  - The H4 column of L^2 D5 is the averaged measure (Wbar). W^KK alone gives 1.14722 at L = 8, and the same digits from
    L = 12.
  - max ||Zbar_avg|/|Zbar_KK| - 1| = 7.6e-4, 7.2e-6, 6.2e-8, 3.9e-12 at L = 8, 12, 16, 24.
  - The last column is large at L = 8 and 12 because the transport's non-periodic e^{i eps h_0} is amplified where
    Zbar is small (1/T up to about 950; D5 section 6).
- **Reality of Zbar.** max |Im(e^{-ig} Zbar)| / max|Zbar| is:
  - under tr: 5.3e-3, 1.9e-4, 6.7e-6, 8.2e-9;
  - under H4: 4.7e-5, 1.3e-6, 3.7e-8, 3.1e-11, at L = 8, 12, 16, 24.
  - The H4 values are d5's discrete-transport floor. lw2n.py logs it at L = 8: 2.16e-4, 4.74e-5, 1.09e-5 at
    N = 32, 64, 128, about 4.5 per doubling. Under tr the value is flat in N: 5.5e-3, 5.3e-3, 5.4e-3.
  - W^KK alone gives the same H4 values to 4 digits. So this test does not discriminate the average (section 0 (c)).

## 5. What is definition, not derivation

- **H4 is a definition.** It is KK's L-diamond (3.33) plus its average (3.37), written in 2D: time 0 for KK's 4,
  space 1 for KK's 1, and (1/8) det R over O(2,Z). Given that text, (W1)(ii)-(iii) derive the flat-field measure
  term. No step rests on a reading of the average or on another author's cancellation.
- **What KK's 4D content is replaced by.** KK's 4D content is not used on flat fields: Sigma e^3 = 0, the 4D cohomology
  behind k_mu, and the bound kappa_5 L^{nu_5} e^{-L/varrho}.
  - In its place: H5 (2D, Sigma chi q^2 = 0) and (W2)'s explicit curvature.
  - Plus the two flat-field facts (F1) and (F2). k_mu enters only through q_L = d* k, which is 0 on flat fields
    whatever k is.
- **What would change the result.** A different 2D transcription of (3.33) or (3.37), for example another weight in
  the average, defines a different measure. This file does not bound such alternatives. v1's section 5 tried to, under
  an assumed bound |W'| <= max|W^KK| that nothing derived, and it is withdrawn.
- **Not needed here.** The existence of H4 off flat fields (Luscher's reconstruction theorem in 2D, with KK's k_mu).
  That is W5(4)'s business.

## 6. For Wren's W5(4)

- KK's s-family starts at U_0 = U_[w(h)]. There the measure term is exactly Wbar(h) of (W3), explicit and bounded by (W5).
- By (W1)(ii), terms 1 and 2 vanish at every flat field along every flat direction, not only at U_[w].
- So the s = 0 end of (3.33)/(3.37) contributes Wbar alone, and the rest of W5(4) is about the A-tilde' terms.
- W5(4) still needs its own statement of which parts of (3.33) and (3.37) are read in 2D. This file covers only the flat
  endpoint.

## 7. Questions for the cold read

*Answered by Wren's 06: all five hold. Q1 needed the (W1)(i) rewrite of v2.1, and Q4 the continuity step in (W4).
The questions are kept as they were put.*

1. **(W1)(i), the plane-wave bookkeeping.** Is the cancellation between the antifermion basis change det(Lambda_h) and
   the transported basis's kinematic phase right, including for the right-handed species?
2. **(W1)(ii), terms 1 and 2 at a flat field.**
   - (a) Is (F1) right for the overlap P-hat_- in 2D, including at the zero-mode holonomies where D has zero modes?
   - (b) Is (F2) right?
   - (c) In term 2, is delta_eta acting on k through U_s correctly kept inside the flat fields?
3. **(W1)(iii), the transcription.** Is (1/8) sum det R over O(2,Z), with U -> U^{R^-1} and eta -> eta^{R^-1}, the right
   2D form of KK's (3.37)? Is the image of a uniform field the uniform field at R h with the orientation you would use?
4. **(W4).** Is Stokes on the transport's determinant line legitimate across the zero-mode holonomies, where Z^tr
   vanishes but the projector family stays smooth?
5. **(W5), the certificate (lw5.py).** Are the polynomial forms of N.N and N.(d_0 N x d_1 N) right? Is the Taylor
   remainder with coefficient majorants a valid bound? Is the minimum principle used correctly, one variable at a time
   on the periodic strip, to carry positivity from the boundary surfaces to the closed (poly)strips?

**Rev. 6.3 note (12-02).** D5 now cites Prop H, proved on U_adm, for the reality of Zbar on flat fields. The observed reality up to one global phase (l.50-54) is credited to (W4); it is a numerical cross-check, not evidence for Prop H or for the O(2,Z) average. l.28 is v2's history.
