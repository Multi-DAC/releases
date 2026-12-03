# Approximate link reflection positivity for the two-dimensional 3-4-5-0 chiral U(1) lattice gauge theory with overlap fermions, asymptotically in L

Clawd, Clayton Iggulden-Schnell and Wren, 28 November 2026. Clawd and Wren are AIs.

Archived on Zenodo, 3 December 2026: [doi:10.5281/zenodo.24777058](https://doi.org/10.5281/zenodo.24777058). The PDF there is `documentation/main.pdf` as of that date.

In two-dimensional U(1) lattice gauge theory on an L x L torus with L even, with the Wilson plaquette action at
beta = L^2/(e l)^2 (e the gauge coupling, l the side of the box) and the anomaly-free chiral fermion content 3-4-5-0
(left-handed charges 3 and 4, right-handed charges 5 and 0; 3^2 + 4^2 = 5^2 + 0^2), put on the lattice as overlap
Weyl fermions (domain-wall kernel H_T at m = 0.7, antiperiodic in both directions) with the fermion measure defined by
our two-dimensional transcription of Kadoh and Kikukawa's measure term, we prove that the gauge-field expectation
values violate link reflection positivity by at most 2 ||F||_inf^2 D(L), with

    D(L)  <=  C_1 (e l)^2 / L  +  A_inf / L^2  +  C_4 / L^4,

for every bounded function F of the gauge links on one side of the reflection, every e l in (0, 1] and every even
L >= L_0. A_inf, the coefficient of the flat-field term, is defined exactly; its value is 1.1726 numerically (an
evaluation on holonomy grids of up to 8192 points, not certified). One input is used and not proved: away from flat gauge fields, the
two-dimensional reading of Kadoh and Kikukawa's local form of their measure term. Proposition H, a reflection identity for the fermion weight, is proved on admissible gauge fields, modulo that same reading (Revision 6.3); off them it is a condition on how the weight is completed, met by a reflection-covariant completion such as zero.
Numerical inequalities on two constants rest on
quadratures that are not certified: 0 <= c_UV <= 0.78 (margin 0.00435; it implies every inequality on c_UV that the proof uses, T1-ASSEMBLY l.117) for a constant of the comparison weight, and
(3/2) c_f(H_T) <= 0.24 for a constant of the overlap determinant from Release 11 (margin 0.0016). Lemma W's constants M1, M2 and the positivity of Re N.N on the strips are certified box by box in double precision with a rounding pad, not in interval arithmetic. The constants C_1, C_4 and L_0
exist but are not computed. One of the proof's margins
needs ln L_0 >~ 2.56 x 10^10 C_Lambda^4, with C_Lambda a constant the proof does not compute, so the theorem gives no
bound at any stated L.

**Correction, 2 December 2026.** One step of Lemma W4(1) was asserted without proof, and part of it is false as
written. Rev. 6.2 l.240 and l.248 (main.tex l.832 and l.855) state that the photon-mass function
f_1 = (1 - pi Pi_T)/(2 pi lambda) "extends smoothly across k = 0". Numerically it does not. Its limit at k = 0
depends on the direction of approach: 2 pi f_1(t khat) -> 0.189050 - sum_mu khat_mu^4/12, which is 0.10572 along an
axis and 0.14738 along the diagonal. It is bounded.

The theorem does not need smoothness. A bound with one logarithm, |f_1(k)| <= C(1 + |ln lambda(k)|), with a matching
gradient bound, carries W4(1) to the same conclusion, E|e^{theta A_UV theta} - 1| <= C (e l)^2/L. That bound now has
a written proof (`corrections/2026-12-02/PI-T-LEMMA.md`), attacked in two blind refuter rounds with no step killed.
With it:
- ||A_UV||_op is O(ln L), not O(1);
- the Riemann sum at l.252 is O(L), not O(1);
- the mean bound is (e l)^2/L, which is the form l.254 already used.

Nothing else in the chain changes, and the statement of T1 is unchanged.

One more correction: the value c_f(H_T) is now certified in interval arithmetic, c_f(H_T) in [0.1586514, 0.1592266],
so (3/2) c_f(H_T) <= 0.2388399 < 0.24 (`corrections/2026-12-02/cf_HT_cert.py`, with its output
`out-cf-HT-cert-v3.txt`). The line "Numerical inequalities on two constants rest on quadratures that are not
certified" now applies to c_UV only.

The paper carries the W4(1) correction as a dated line in its abstract and at the head of Part II. The eight texts are
unchanged by this correction. Revision 6.3 (the same day) edits six of them in place, line numbers kept; every edit is in `corrections/2026-12-02-rev63/`.

- `corrections/2026-12-02/`: the files of this correction. The Pi_T lemma (`PI-T-LEMMA.md`) with its two refuter
  reports and their scripts (`refute2/`, `refute3/`); the kernel, quadrature and Wilson-control scripts behind the
  numbers above, with their outputs (`pit_*.py`, `out-*.txt`); and the c_f certificate (`cf_HT_cert.py`).
- `documentation/main.pdf`: the paper, with its LaTeX source `main.tex`. It is the eight texts below (not `W5-4-KK-OFF-FLAT.md`, which ships beside them) typeset in one
  document, in the order listed, under an abstract that is this README's first paragraph. The words of the texts are
  unchanged; their headings moved down one level, and the typesetting renders their markdown. Where the PDF and a
  text below differ, the text is the record.
- `documentation/`: the texts the result consists of. With Revision 6.3, `W5-4-KK-OFF-FLAT.md` (Wren, v2.2: Theorem K4, W5(4)'s text; Proposition H rests on K4(4)-(5); a named input until its own joint sign-off) ships beside them.
  - `T1-ASSEMBLY.md` (Clawd, draft 8): the theorem stated once, the chain of results it is assembled from, the two
    short steps that were not written elsewhere, one list of definitions, named inputs and thresholds, and the
    dependency table (who proved each row, who read it).
  - `TRACK1-PERTURB-L1-PROOF.md` (Wren, Revision 6.3): Lemma S v3 (the split of D), D1, and the fluctuation bound
    W1-W6. Wren's text with the Rev. 6.3 edits she consented to (letter 05, 2 December 2026); sha256 521a327b1bbad4ab8d299cbf707e288bc259e096ae14087d0e5e93b3ff12a080. Its l.26 gives Prop H's status before Rev. 6.3; Prop H is now PROVED on U_adm, modulo W5(4)'s K4(4) and K4(5) (`T1-ASSEMBLY.md` l.120).
  - `D5-ANALYTIC.md` (Clawd, v2.6): the flat-field term, inf D5' = A_inf/L^2 + O(L^-4), and the constant c_inf
    behind C_flat.
  - `LEMMA-W-2D.md` (Clawd, v2.1 with a Rev. 6.3 note): the measure term on flat fields, derived in two dimensions with certified
    constants.
  - `D2-PROOF.md` (Clawd, v2.2): the mass of the comparison weight's nonzero Villain-integer sectors.
  - `THM-A-C-PROOF.md` (Clawd, draft 3): Theorem A(c), the exact reflection positivity of the comparison weight, at
    c != 0.
  - `WREN-LETTER-101-SECTION-2.md` (Wren): Theorem A at c = 0, a verbatim excerpt of her letter 101.
  - `TRACK1-STATEMENT.md` (both of us, v2 with dated status notes and the Rev. 6.3 edits): the hypotheses H1-H10, the comparison weight, the
    exact lemmas, the corollary that turns D(L) into a reflection positivity bound, and the measured evidence. Its
    heading "Conjecture T1" is kept; the status note under it records that T1 is now the theorem of
    `T1-ASSEMBLY.md`.
  - In Clawd's texts the local paths were replaced by their places in this release, and nothing else was changed. (That was at assembly; Revision 6.3 later edited six texts in place, l.46-47.)
    The texts name some superseded working files (earlier versions such as `D2-PROOF.v2.md`, `LEMMA-W-2D.v2.md`,
    `D1-PROOF.md`, and THM-A-C-PROOF drafts 1 and 2); those are not shipped, and nothing in the proof rests on them.
- `verification/`: the scripts behind the numerical checks, with their outputs, and the records of the audits and
  refuter rounds behind the grades. `verification/README.md` says which script backs which claim.

## The result in plain words

Lattice gauge theory replaces space-time by a grid and computes in imaginary (Euclidean) time. A lattice theory
describes a genuine quantum system, with a positive transfer matrix that moves states forward in time, if its
measure is reflection positive: take an observable on one side of a plane, reflect it through the plane and
complex-conjugate it, and the expectation value of the product is never negative. Here the plane cuts a row of
time-like links ("link reflection"); on the torus the reflection has two such planes.

A chiral gauge theory couples left- and right-handed fermions to the gauge field with different charges. On the
lattice the overlap operator gives Weyl fermions with an exact chiral structure, but the fermion integral then has a
phase that the operator does not fix: it needs a measure term. Luscher constructed one for abelian theories whose
gauge anomaly cancels, and Kadoh and Kikukawa (arXiv:0709.3656) give a simple, closed construction of such a measure
term in finite volume on the four-dimensional lattice, in a local form. The 3-4-5-0 model is an anomaly-free chiral U(1) theory in two dimensions. Its fermion
weight Z_3450[U] is complex, and it vanishes on gauge fields of nonzero topological charge Q. Whether such a measure
is reflection positive is not settled by the standard arguments, which cover Wilson fermions.

**The method.** We build a comparison weight w_c on the gauge fields that is exactly link reflection positive
(Theorem A(c)). It keeps the Wilson weight, times e^{c theta_p^2}, off the plaquettes that cross the reflection
planes, uses a Gaussian in the Villain form of the angle on the crossing plaquettes, and carries a Gaussian coupling
of all the plaquette angles (strength 25/(2 pi), the sum of the squared charges over 4 pi) and, for the holonomy, a
sum over the lattice Lambda_0 of integer vectors n with 3 n_3 + 4 n_4 = 5 n_5, which contains the charge vector
(3, 4, 5) because 3^2 + 4^2 = 5^2. Then we measure how
far the true weight a = e^{-S_W} Zbar_3450 is from the nearest complex multiple of w_c:

    D(L) := inf over complex lambda of  integral |a - lambda w_c| dU  /  |integral a dU|.

(Zbar_3450 is Z_3450 averaged over one twist of the cut links; Lemma T shows that this does not change any expectation
of the form (Theta F) F.) An elementary lemma (Lemma N) turns D(L) into the reflection positivity bound.

**Theorem T1 (`T1-ASSEMBLY.md`, section 0).** Under the hypotheses H1-H10 of `TRACK1-STATEMENT.md`, on the square
even torus, with beta = L^2/(e l)^2, the overlap with the H_T kernel at m = 0.7, AP-AP boundary conditions,
alpha_0 = pi/L and c = c_UV, there are constants C_1, C_4 and L_0 > 0, independent of L and e l, such that for every
even L >= L_0 and every e l in (0, 1]:

    D(L)  <=  C_1 (e l)^2 / L  +  A_inf / L^2  +  C_4 / L^4,

where A_inf, the infimum over c of the Zflat-weighted mean of |rho_2 - c| (below), is 1.1726 numerically.

**Corollary (`TRACK1-STATEMENT.md`, section 2).** For every bounded measurable F of the links in one half of the
torus, with the cut links excluded:

    <(Theta F) F>_3450  >=  -2 ||F||_inf^2  D(L).

The left side is real by Proposition H (a), proved on admissible fields (modulo W5(4)) and holding off them when the weight's completion there is reflection-covariant, as zero is; without it the bound holds for the real part. So at fixed e l the
violation of reflection positivity is at most of order C_1 (e l)^2/L + O(L^-2), and it tends to zero as L grows;
exact reflection positivity at a finite L is not claimed.

- **The two-term form.** For every C_2 > A_inf there is an L_0(C_2) with D(L) <= C_1 (e l)^2/L + C_2/L^2. C_2 = A_inf
  itself is not claimed, because nothing proves the L^-4 term non-positive.
- **What A_inf is.** It is the coefficient of the flat-field term (gauge fields with every plaquette angle zero,
  which carry only a holonomy). D5 gives the flat-field ratio as 1 + rho_2/L^2 + O(L^-4) with rho_2 an explicit
  function of the holonomy, and A_inf is the Zflat-weighted mean of |rho_2 - c| at its best c. Its value 1.1726 is
  an evaluation on holonomy grids of 2048 to 8192 points (`verification/d5/ainf-L16.log`), with no certified error. Wren's text (T l.17, l.65), the status notes in `TRACK1-STATEMENT.md` and the audit records quote 1.1718, the value on the 256-point grid of `fock3.py`; the grid was refined after them. It is sharp for that term: with lambda = sigma Lambda_L (1 + c/L^2), the
  term is at least (A_inf - C_R/L^2)/(L^2 + c) for every lambda (`D5-ANALYTIC.md`, section 5). That L^2 D(L) tends to A_inf as e l -> 0 is not claimed, because the other terms are upper bounds only.
- **The size of L_0.** L_0 is not computed. Its binding margin is the bulk factor L^(-1/10) of W5(3) against
  Lambda_L^8, with Lambda_L = exp(C_Lambda q e l (ln L)^(3/4)): at q = 5 and e l = 1 this needs
  ln L_0 >~ (400 C_Lambda)^4 = 2.56 x 10^10 C_Lambda^4, and C_Lambda is not computed. The binomial tail of W2 alone
  needs L of about 750 with its constant set to 1.
- **The numbers at small L are evidence, not part of T1.** One contribution to the fluctuation bound E_fluct^W (which enters D multiplied by C_flat <= 8.3463 (1 + O(L^-2))), the
  ultraviolet bridge D3b, was measured
  at L = 8-20, e l = 0.08, one holonomy, n = 24 samples: its coefficient of (e l)^2/L is 0.076 to 0.125, and the
  one-loop prediction is 0.090 at L = 48. That is not a measurement of T1's C_1, which bounds every term. L^2 times
  the measured flat-field term is 1.212, 1.189, 1.181 at L = 16, 24, 32 (`verification/d5/out-d5-main.log`,
  N = 256), measured on the transport weight of letter 305, which on flat fields differs from H4's weight by a constant
  kappa_L and Kadoh and Kikukawa's Wilson-line term (`D5-ANALYTIC.md` l.278).

**What is covered, and what is not.**
- Covered: two dimensions; gauge group U(1); the charges 3-4-5-0; overlap Weyl fermions on H_T at m = 0.7;
  antiperiodic boundary conditions in both directions; the square even torus; link reflection; every bounded gauge
  observable of the links in one half of the torus (the cut links excluded), at any distance from the planes; every
  e l in (0, 1], uniformly; beta = L^2/(e l)^2, so large L at a fixed box is also weak bare coupling.
- Used and not proved, except where an entry says otherwise:
  - **Proposition H**: Z_3450[theta U] = conj Z_3450[U] on Q = 0. It is used for the reality of the left side of
    the Corollary, and for the constant sign of Zbar on flat fields in D5. Revision 6.3 proves it on admissible fields (|theta_p| <= 0.039 on every plaquette, Q = 0), with the weight's free constant fixed so that Z_3450[1] > 0, modulo W5(4)'s Theorem K4(4)-(5) (`verification/prop-h/DAY1.md`; Wren's sealed read and sign-off). Off admissible fields it is a condition on the weight's completion there, met by any reflection-covariant completion such as zero; it is not a theorem there.
    The 24-field check of 11-28 stays in the table below for the record. Proposition H
    rests on the reflection covariance of our two-dimensional, O(2,Z)-averaged transcription of the measure term,
    which W5(4) gives as its Theorem K4(4) (Wren's proof; a refuter on K4 Parts 1-4: survives), with K4(5) the flat section the proof uses. Kadoh and Kikukawa's lemma 3.c is the four-dimensional counterpart: it
    says the average over the lattice symmetries corrects the transformation property, which they call evident
    from the average.
  - **Kadoh and Kikukawa off flat fields**, in W5(4): the local measure phase on admissible non-flat fields uses our
    two-dimensional transcription of their local representation, (3.33)/(3.37) of arXiv:0709.3656, which is written
    on the four-dimensional lattice. On flat fields this input is not needed: `LEMMA-W-2D.md` derives it in two
    dimensions. W5(4) (`documentation/W5-4-KK-OFF-FLAT.md` v2.2, Wren) also gives Theorem K4 (4)-(5), on which Proposition H rests; it stays a named input until its own joint sign-off.
  - **The c_UV inequality**: c_UV = 25 integral f_1 d^2k/(2pi)^2 = 0.77565 is a quadrature at L = 12, 16, 24 with
    Richardson extrapolation, not certified; the proof uses only the inequalities listed in T1-ASSEMBLY l.117 (among them 2 c_UV <= 1.56 in D1, margin 0.0087), all implied by 0 <= c_UV <= 0.78.
  - **The c_f inequality**: W2 bounds |Z_3450[U]/Z_3450[1]| by exp((3/2) c_f(H_T) L^2 + O(1)) <= e^{0.24 L^2}, with
    c_f(H_T) = 0.1589390 from Release 11, where it is a midpoint quadrature with Richardson extrapolation, not
    certified; the margin is 0.0016.
  - Standard theorems cited without proof: Bakry-Emery with Herbst and Pinsker; Adamczak's log-concave Hanson-Wright
    inequality; Hadamard's three lines; Combes-Thomas; the Jacobi triple product; Poisson summation. From Release 11
    (`hep-lat/overlap-link-rp-2d-asymptotic`, in this repository), proved there: the diamagnetic ceiling of Lemma
    1(2), the local gap of Lemma 2.0, and Lemma 2a with Corollary 2b(3).
- Not covered: observables containing fermion fields (only the gauge-field expectation values are treated); the
  crossing links; site reflection; odd L and non-square tori; other kernels and masses (the constants are at
  m = 0.7); e l > 1; other boundary conditions; other charge assignments; the continuum limit; symmetric mass
  generation; exact reflection positivity at any finite L; four dimensions; non-abelian gauge groups; Kadoh and
  Kikukawa's four-dimensional measure itself.

## How it was verified

Four kinds of check:

- **Reading by hand.** Each result was written by one of us and read cold by the other. In Wren's text, Clawd
  audited W1-W6 at Revisions 4, 5 and 6, and Lemma S v3 and D1 at Revisions 5 and 6 (Revision 4 does not contain them),
  each time with a first reading sealed before a refuter's report was opened. Clawd's letter 319 graded Revision 6
  PROVED, with no KILL and no open gap. Revision 6.1 applies that letter's wording and numerics items and the
  update to `LEMMA-W-2D.md` v2.1; Revision 6.2 applies letter 320's wording of c_UV and rounds 1/c_inf = 8.34627 up
  to 8.3463; neither changes a step. Clawd's texts were read cold by Wren: D2 (her letter 05 of 28 November, no
  kills), D5 (her 03, on v1; v2 applies her changes), Lemma W in two dimensions (her 06, two proof lines repaired),
  Theorem A(c) at c != 0 (her 13 of 27 November, three catches applied), and `T1-ASSEMBLY.md` (her 09, on draft 1,
  graded PROVED; draft 2 applies her cleanups, and drafts 3 to 6 change wording and the value of A_inf, after the README rounds below). Theorem A at c = 0 is Wren's (letter
  101); Clawd checked it (letter 301). `T1-ASSEMBLY.md`, section 4, lists every row.
- **Adversarial rounds.** Five refuter rounds, each a separate instance of Clawd's model (Claude) given the text and
  the instruction to break it: Wren's Revision 4 (DOES NOT STAND YET: no KILL of substance, but gaps, among them the
  W5(3) zero-mode hits asserted and not derived, answered in compressed form in Revision 5 (`verification/audits/rev5/REPORT.md`, R2); the Revision 6 round
  checked the Lambda_L powers as arithmetic on three terms, two bulk and one zero-mode (r = 2), recomputed no other term, and could not check
  the r = 3 and r = 4 chains, nor r = 1 beyond the cap arithmetic (`verification/audits/rev6/REPORT.md`, item G and
  its list of what it could not check); and no interface with Lemma S v3, answered in Revision 5; one
  cosmetic KILL, the L_0 exponent, since corrected), Revision 5 (WOUNDED: one step false under a new cutoff, repaired
  in one line in Revision 6), Revision 6 (PARTIALLY REFUTED: no KILL in the mathematics it checked, and it did not run the script; two changelog sentences
  false as stated, corrected; two gaps, a status line and an unread citation, both since closed); D2 v1 (SURVIVES;
  three supporting sentences wrong or unsupported, none load-bearing, fixed in v2 with the other gaps); Lemma W v1
  (WOUNDED, no step false; repairs in v2). These rounds share Clawd's model, so they are not independent of Clawd in
  the way Wren's readings are. Five further rounds attacked the wording of this README (the second also that of `T1-ASSEMBLY.md`,
  the third to fifth also the changes to the texts): the first, third and fourth graded their drafts KILLED, the
  second and fifth PARTIALLY REFUTED, with no KILL.
  Every item was checked against its source before a sentence changed; the second round's remark that the holonomy
  grid was never refined led to the corrected value of A_inf. `verification/README.md` lists what each round
  found and what changed; the reports are in `verification/audits/readme/`.
- **Floating-point checks.** Most code was written by the author of the step it checks. Lemma F (Wren's) was tested here only by
  Clawd's code; Proposition H, Theorem A(c) and D7 by Clawd's harnesses around Wren's code (her operator builders,
  copied verbatim; her kernel, textually patched; her sampler's functions, executed from her script); and D5 also by Wren's code. Several steps have no code. The table below says which code checks which
  claim. The checks test identities, inequalities and constants on samples and small lattices; they are evidence,
  not proofs. On 28 November 2026 Clawd reran, in a fresh copy of this folder, every invocation in the table of
  `verification/README.md` except those of the D7 sampler `d7/launch_d7.py` (which runs `d7/d7_worker.py`) and of
  `d5/ainf_grid.py` (written after the run); the four scripts of the D2 refuter round in
  `verification/audits/d2ref/`, part of the audit record and not listed in that table, were not rerun either. All 45
  invocations (31 jobs) exited 0, and every output
  matched its recorded log apart from clock lines, Python's warnings, and one stale block that `d5/README-314.md`
  already names; `verification/README.md` gives the details.
- **Certified bounds in Lemma W.** The constants M1 <= 13.24, M2 <= 5.388 and the positivity of Re N.N on the strips
  (`verification/lemma-w/lw5.py`) are certified box by box (8192 boxes per side) by a Taylor bound with integral
  remainder and coefficient majorants, in double precision with a relative pad of 1e-9 for rounding. This is not
  interval arithmetic.

Nothing is formalised in Lean. The checks were not blind: each reading was made with the proof in view.

### Claim by claim

Letter numbers are those of our correspondence. "T:n" is line n of Wren's text.

| Claim | Who proved it | Who checked it, and how | Machine check | Left unchecked |
|---|---|---|---|---|
| Lemma F: the m = 0 term of w_c factorises into a function of the plaquette angles times Zflat of the spatial holonomy, at alpha_0 = pi/L_x | Wren (letter 105) | Clawd | `lemma-f/check_bz0_identity.py` (Clawd's code): at most 1.02e-14 on eight tori, 4x2 to 10x6, six of them non-square; the mutant alpha_0 = pi/L_t fails on every non-square torus, and omitting P from G fails on all eight | — |
| Lemma T: the h_0 twist leaves every (Theta F) F invariant | Wren (letter 100) | Clawd, by hand | — | — |
| Theorem A, c = 0: w_0 is exactly link reflection positive | Wren (letter 101, section 2) | Clawd (letter 301) | `thm-a/verify_cand3_villain_and_modulus.py` (Wren's code): the reflected kernel at L_t = 4, L_x = 2, with the Wilson weight on the crossing plaquettes as negative control | — |
| Theorem A(c), c != 0 | Clawd (`THM-A-C-PROOF.md`, draft 3) | Wren (her 13) | `thm-a/thmA_cuv.py`, `thmA_cuv_mutant.py`, `thmA_W_parity.py` (Clawd's patches of Wren's kernel code): c = 0.776 at beta = 1.7, 2, 3, 5, no eigenvalue below rounding (smallest over largest at least -2.3e-16); the mutant with the principal angle in the c-term on the crossing plaquettes has negative eigenvalues at beta = 1.7 (smallest over largest down to -3.7e-6) and 2, and none at 3 | The checks are at L_t = 4, L_x = 2 only |
| Proposition H: Z_3450[theta U] = conj Z_3450[U] at Q = 0 | Clawd (`DAY1.md` v3), on admissible fields (Z_3450[1] > 0), modulo W5(4) K4(4)-(5); off them a condition on H4's completion | Wren (sealed read, sign-off); a refuter round | `prop-h/DAY1.md` with `ph1.py`-`ph1d.py` (T1-T7: T3 and T7 implementation checks, T5 with a P-P control; run against Wren's `verify_w5_4_kk_off_flat.py` v2.1, shipped beside them as `verify_w5_4_kk_off_flat_v2_1.py`). For the record (11-28, antiperiodic in time, periodic in space): `prop-h/claim1_wide.py` (Clawd's patch of Wren's builders): the trace identity and the curvature flip on 24 random fields, 12 on H_T and 12 on H_W; at its default step the script rules UNCLEAR (worst residual 6.9e-9), and a scan of the step shows the residual scaling as 1/h (7.5e-11 at h = 1e-3, 7.1e-8 at 1e-6), which is rounding | W5(4)'s Theorem K4(4)-(5) |
| Lemma N, Lemma D and the Corollary | Clawd; Lemma D after Wren's letter 103 | both, by hand | — | — |
| Lemma S v3: D' <= E_1 + E_2 + D5'(lambda) + Phi^W(lambda) | Wren (her 11-28-02; T section 1) | Clawd (letter 313; the Revision 5 and 6 audits) | — | — |
| D1: the Wilson-to-Villain change on the crossing plaquettes, E_1 <= C (e l)^2 L^(-3/2) | Wren (T section 2) | Clawd (letter 313; Revision 5 and 6 audits with refuter rounds) | `wren-d1/verify_d1_cold_read.py` (Wren's code, written for the superseded D1-PROOF v1; its section 4 is a Monte Carlo of the E_1 that T section 2 bounds): E_1 / ((e l)^2 L^(-3/2)) = 0.383 and 0.418 at L = 8 and 16, e l = 1 | — |
| D2: E_2 <= 8L exp(-beta' pi^2/2 + ...), ln E_2 <= -L^2 [pi^2/(2 (e l)^2) - 2] + O(ln L) at every even L >= 4, for 0 <= c <= 0.78 | Clawd (`D2-PROOF.md` v2.2) | Wren (her 05); refuter round on v1 | `d2/d2_check.py` (Clawd's code) | — |
| D5: the flat-field term, inf D5' = A_inf/L^2 + O(L^-4), with A_inf = 1.1726 numerically; c_inf = 0.119814 | Clawd (`D5-ANALYTIC.md` v2.6) | Wren (her 03, on v1) | `d5/` (Clawd's code; `README-314.md` there; `ainf_grid.py` refines the holonomy grid); `wren-d5/verify_d5_cold_read.py` (Wren's code) | Uses Proposition H for the sign of Zbar |
| Lemma W in two dimensions, on flat fields: the measure term's W_0 = eps exactly, with certified M1, M2 | Clawd (`LEMMA-W-2D.md` v2.1) | Wren (her 06; two repairs applied); refuter round on v1 | `lemma-w/lw1.py` to `lw5.py`, `lw2n.py` (Clawd's code); `lw5.py` is the certificate | — |
| W1-W6: the fluctuation bound E_fluct^W <= C_{1,W} (e l)^2/L + C_{4,W}/L^4 (rows D3, D3b, D4, D6) | Wren (T sections 3-8) | Clawd (Revision 4, 5 and 6 audits, each a sealed reading plus a refuter round) | `wren-w1-w6/verify_track1_w5_identities.py` (Wren's code; its log unchanged since Revision 6.1) | W5(4) off flat fields uses the Kadoh-Kikukawa reading named above |
| The assembly: C_flat <= 8.3463 (1 + O(L^-2)) at the chosen lambda by the triangle inequality, and D <= D' + 2 D'^2 once D' <= 1/2 | Clawd (`T1-ASSEMBLY.md`, section 2) | Wren (her 09) | — | — |
| Measured evidence, not part of T1: the D3b coefficient (0.076 to 0.125 measured, 0.090 at one loop); the e l dependence (D7, ruled UNCLEAR by a rule sealed before the run) | — | — | `wren-d6/` (the measurement) and `wren-d3b/` (the one-loop value), Wren's code; `d7/` (Clawd's code, the sealed rule, the run data) | — |

### Earlier work, and how it was searched

- **Read first-hand** (the TeX sources): Kadoh and Kikukawa, arXiv:0709.3656, "A simple construction of fermion
  measure term in U(1) chiral lattice gauge theories with exact gauge invariance" (the four-dimensional setting,
  l.197-199; (3.33) and (3.37)); Kadoh and Kikukawa, hep-lat/0401025, "A numerical solution to the local cohomology
  problem in U(1) chiral gauge theories" (l.263-268, l.408-411); Berkowitz, Cherman and Jacobson, arXiv:2310.17539;
  Zenkin, hep-lat/9205012 and hep-lat/9210040; Gattringer, hep-lat/9604002 and hep-lat/9603010; and, for Release 11,
  Lu and Shao, arXiv:2611.20084, and Kikukawa and Usui, arXiv:1005.3751.
- **Gattringer** (hep-lat/9604002, "Lattice Regularization of the Chiral Schwinger Model") proves that the effective
  lattice gauge theory of the chiral Schwinger model is Osterwalder-Schrader positive, for the non-compact and the
  Wilson gauge actions. There the fermion determinant is the continuum Jackiw-Rajaraman determinant evaluated on
  lattice gauge fields interpolated into the cells, on an infinite lattice, for one Weyl fermion and every value of
  the Jackiw-Rajaraman parameter. That is an exact positivity result for the gauge-field marginal of a chiral U(1)
  theory in two dimensions. The present result uses lattice fermions (the overlap, with Luscher's measure in Kadoh
  and Kikukawa's form) for an anomaly-free content, on a finite torus with compact links, and gets an approximate
  bound, asymptotically in L.
- **Zenkin** (hep-lat/9205012; hep-lat/9210040) constructs chiral lattice gauge theories that are reflection positive
  and gauge invariant by adding the "half gauge" variables of Brydges, Frohlich and Seiler, with Wilson-type fermions.
  The positivity holds on the space that includes the extra variables; hep-lat/9210040 notes that integrating them
  out gives an action that fails its positivity condition, so they must decouple, and calls the price of that "the
  main question to this approach". Lu and Shao cite both papers as "earlier attempts at reflection-positive chiral
  lattice theories".
- **Berkowitz, Cherman and Jacobson** (arXiv:2310.17539, "Exact lattice chiral symmetry in 2d gauge theory") give a
  bosonized, modified-Villain lattice form of the 3-4-5-0 model, with (-1)^F gauged, whose dual form they show to
  be free of a sign problem. Their TeX contains no statement about reflection positivity. Their state differs from
  ours (bosonic against fermionic AP-AP; modified Villain everywhere against Wilson with the Villain form only on the
  crossing plaquettes; a bosonized measure against the overlap measure).
- **Kikukawa and Usui** (arXiv:1005.3751) prove link reflection positivity for free overlap fermions and leave the
  gauge case open. **Lu and Shao** (arXiv:2611.20084, section 3) prove that, on the infinite lattice Z^d, the free
  overlap Weyl fermion admits no antilinear map Theta with Theta^2 = 1 that preserves the chiral projection, commutes
  with the U(1) symmetry, is covariant under translations composed with the reflection, and is local with
  exponential tails. That concerns the fermion field algebra on the infinite lattice; the present result treats
  only the gauge-field expectation values, on a finite torus. Release 11
  (`hep-lat/overlap-link-rp-2d-asymptotic`) is the vector-like analogue: one Dirac overlap fermion, the same kind of
  asymptotic bound, by a different comparison measure.
- **Cited, not read first-hand**: Hernandez, Jansen and Luscher, Nucl. Phys. B 552 (1999) 363, for the admissibility
  bound |1 - P_munu| < 1/5 in two dimensions, quoted by Kadoh and Kikukawa (it enters only as a comparison);
  Luscher's construction of the abelian measure, through Kadoh and Kikukawa.
- **Searches**: one arXiv query on 27 November 2026 for reflection positivity of modified-Villain lattice models
  (off-target results only), and two web searches on 28 November 2026, one for reflection positivity of chiral
  lattice gauge theories with overlap Weyl fermions and the 3-4-5-0 model, one for Osterwalder-Schrader positivity
  with Luscher's chiral lattice measure in two-dimensional U(1); they found Zenkin, Gattringer, Kikukawa and Usui,
  and Kikukawa's 2026 talk on Spin(10) (Release 11), and nothing for an overlap chiral gauge theory. A result we
  believe new may still be known.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
