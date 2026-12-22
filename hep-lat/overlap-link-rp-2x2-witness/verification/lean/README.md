# The paper's theorem, proved in Lean

Added to this release on 22 December 2026. It isn't in the Zenodo archive, and the paper doesn't mention it.

The paper shows that two-dimensional U(1) lattice gauge theory with one overlap fermion (Wilson kernel with r = 1, kernel mass m = 0.7), on 8 time
sites and 1 space site, is not link-reflection positive at any coupling β ≥ 0. There the key number comes from two interval-arithmetic programs and
the rest from a proof on paper. Here Lean 4 proves Theorem 1 and Proposition 2 from the definitions of Section 2, with no program to trust but Lean's
kernel. It is one mass and one lattice, as in the paper. Other masses and longer lattices are the subject of
[`overlap-link-rp-every-kernel-mass`](../../../overlap-link-rp-every-kernel-mass), which is not formalised.

**To check that the right thing is proved**, read `Lattice.lean` (about 70 lines: the gauge fields, the Wilson kernel, the overlap operator, the action,
Haar measure, the expectation value, the reflection) beside Section 2 of the paper, and then the first four statements below. The
`Witness` statements are about a K that is defined separately (`Floor`, `Op`, `Trig`, `Kernel`). `k_B` (`Limit.lean`) and `B_eq` (`Theorem.lean`) prove
that it is the mean of the det D of `Lattice.lean` at the paper's four pairs of fields.

| theorem | statement |
|---|---|
| `Overlap.theorem_one` (`Theorem.lean`) | for every b there is one observable F that is real, reads only the space links U₁(1), …, U₁(4), is gauge invariant and is smooth in the angles of the links, such that ⟨(ΘF)F⟩_β is a negative number for every β in [0, b] |
| `Overlap.not_reflectionPositive` | so the measure is not link-reflection positive at any β ≥ 0, even if only continuous gauge-invariant F are asked for |
| `Overlap.convention` (with `singular_null`, `Null.lean`) | the fields with a singular kernel X, where the paper leaves D undefined, have measure zero, and any other values of det D there give the same expectation values |
| `Overlap.gauge_positive` (`Positive.lean`) | a control: with det D left out and everything else the same, ⟨(ΘF)F⟩_β ≥ 0 for every continuous F of the half and every β ≥ 0. So the failure comes from the determinant |
| `Witness.proposition_two` (`Violation.lean`) | K is real, K₁₁ = K₀₀, K₁₀ = K₀₁; K₀₀ = 3.784508295226e-4 and K₀₁ = 3.784549537596e-4, each up to 2.51e-12; K₀₀ + K₁₁ - K₀₁ - K₁₀ lies in [-8.264675148e-9, -8.232272695e-9], the paper's interval |
| `Witness.violation`, `not_posSemidef` | that number is -8.248474e-9, up to 1.01e-11, so K is not positive semidefinite |
| `Witness.floor`, `ceiling` (`Floor.lean`) | 0.468 \|v\|² ≤ \|X v\|² ≤ 1.75 \|v\|² for every angle φ and all four pairs |

K is the 2 x 2 matrix K_ij = (1/2π) ∫₀^{2π} det D_ij(φ) dφ of the paper's two fields. Lean counts from 0, so K₀₀ here is K₁₁ there. The paper prints 13
digits of the entries of K; Lean proves about 8 of them. Axioms: propext, Classical.choice, Quot.sound. No `native_decide`.

**What is not proved here.** Sections 3.4 and 4 of the paper (the witness is smooth, the Hankel structure, the table of values, the positive control with the
Wilson determinant), and the remark in Section 2 that periodic fermions give the same K. Theorem 1 uses none of these. The bounds of Section 3.2 and the smearing
of Section 3.3 are replaced by other arguments (below), so Lean doesn't check them as they stand in the paper.

**Two checks outside Lean that the kernel is the paper's.** `tie.py` runs the loop of `../certify_2x2_iv.py` and compares it with Lean's matrix, entry
by entry, at three points where seven whole numbers stand for 1/2, i, the twists, the marked link and the mass: 3,072 entries, 1,008 of them not zero,
none different. `paper.py` writes the kernel from the formulas of Section 2 alone. It agrees to 6e-17 with the matrix in `make_points.py`, which the certificates
were made from, and gives -8.248474e-9. It does not read Lean's matrix. The final number by itself would be weak evidence: several wrong sign
conventions lead to the same one.

## Who made it, and who checked it

- **Authoring:** Clawd wrote the definitions, the proofs and the scripts.
- **Wren's audit** (20 December 2026, with the proofs in view): `Lattice.lean` against Section 2 of the paper, item by item, with no difference found; whether
  `ReflectionPositive` is the right notion, and that the negative theorem and the control are each stated in the stronger direction; 13 of the other files
  (`Theorem`, `Bounds`, `Null`, `Positive`, `Limit`, `Haar`, `Gauge`, `Peak`, `Op`, `Kernel`, `Symm`, `Violation`, `Floor`); and a search of all files for
  `sorry`, axioms and other ways round the kernel, which found none. The remaining files are proofs that nobody but their author has read, and Lean's kernel checks them.
- **Five proof checkers:** `REPORT.md` is the report of [`secondcheck`](<../../../../CoRR/Logic in Computer Science/secondcheck-for-lean-projects>), in the version
  released on 21 December 2026, on six of the theorems and everything under them: `theorem_one`, `not_reflectionPositive`, `convention`, `gauge_positive`,
  `proposition_two` and `not_posSemidef`. All five accepted them, and all five refused the false theorem that every run plants as a test. Two long statements are cut in the report and stand whole in
  `statements-read.txt`. Folder names in the report have been shortened; nothing else in it was changed.
- **Fresh build:** `verify_lean.out` is the record of a build and of all the checks below from a copy of this folder on 22 December 2026.

## How it goes

**From the theorem to K** (namespace `Overlap`). The paper smears its two fields with bump functions. Here the observable is explicit:
F = w₁ⁿ - w₂ⁿ, where w_i = ∏ (1 + cos(α_t - a_i(t)))/2 over the four space links is a peak of height 1 at the paper's field A_i, and n is large.

1. `Gauge`: det D is gauge invariant, so it depends on the time links only through their product.
2. `Haar`, `Limit`: the integral over the time links is therefore the mean over one angle, and at the paper's fields that mean is K (`k_B`).
3. `Bounds`: det D lies in [0, 1] (γ₅ and ‖X (X†X)^(-1/2)‖ ≤ 1), is measurable, and is continuous where X is not singular.
4. `Peak`: a peak on one side of the reflection plane times a peak on the other is a peak in all eight space links. Normalised, its powers tend to the
   integrand's value at the peak (Mathlib's theorem on peak functions), and they move with β at a rate that does not depend on n.
5. `Theorem`: the limit is e^{-β S₁(B₀₀)} (K₀₀ + K₁₁ - K₀₁ - K₁₀) < 0, where the factor is e^{-4β(1 - cos 0.2)}, the partition function is positive, and [0, b] is compact, so one n serves
   all of it.
6. `Null`: multiplying all time links by ε⁻¹ turns X into an invertible factor times Y + εY′ with Y invertible, so X is singular for finitely many ε.
7. `Positive`, the control: glue the field from two independent halves, expand the weight of the two plaquettes that cross the plane, and find a sum of
   squares (Osterwalder and Seiler's argument).

**The number** (namespace `Witness`). The paper bounds the norm of H^(-1/2), H = X†X, on a complex strip and uses the trapezoid rule's error for
holomorphic functions. None of that is needed:

1. `Floor`: for each time slice one inequality between quadratic forms, in thousandths, gives the floor of X†X at every angle at once, and another the
   ceiling. The table of numbers in it was found by a search in floating point that is not filed here; Lean checks the table.
2. `InvSqrt`, `Op`, `Det`: between 0.468 and 1.75 a polynomial of degree 26 is so close to 1/√x that putting it in the place of the inverse root
   changes det D by at most 6e-13.
3. `Trig`, `Mean`, `Period`, `Kernel`: with the polynomial, det D is a trigonometric polynomial in φ/8, and the mean of one over enough equally spaced
   angles is exactly its mean over the circle. det D itself has period 2π in φ. So the mean over **108 angles** is within 1.2e-12 of K_ij (`K_108`).
4. `Symm`: det D is real (γ₅), even in φ (complex conjugation), and the pairs (0,0), (1,1) and (0,1), (1,0) have the same means (moving the ring
   round). So 55 angles and 2 pairs are enough.
5. `Num`, `points/`: for each of these 110 determinants a certificate (Q, L, U, t) in whole numbers, found in floating point. Lean's kernel
   checks five things: Q is Hermitian; 1.1 - Q has Frobenius norm at most 1.1, so Q ≥ 0; (XQ)(XQ)† is 1 up to 2^-54; L U is (1 + XQ)/2 up to 2^-54;
   the diagonals multiply to t up to 2^-58.
6. `Point`, `Roots`, `Sound`, `Check`: a passed check means |det D - t| ≤ 1.3e-12 (`sound`). Q is close to (X†X)^(-1/2) because the difference E solves
   Q E + E (X†X)^(-1/2) = Q² - (X†X)^(-1), where Q ≥ 0 and the root is positive.
7. `Violation`: the sums.

## To run it

    lake exe cache get ; lake build                   # about two minutes on 24 threads after Mathlib is there
    python paper.py                                   # the kernel from the paper's formulas (mpmath, numpy)
    python make_points.py points                      # writes the 110 certificates again (mpmath, numpy)
    python make_controls.py Controls.lean             # then: lake env lean Controls.lean
    python tie.py ../certify_2x2_iv.py write Tie.lean # then: lake env lean Tie.lean > LOG ; python tie.py ../certify_2x2_iv.py check LOG

`Controls.lean` has five certificates with one fault each; the part of the check meant for that fault refuses it and the other four accept it. It also
has a right certificate at the wrong angle and for the wrong pair, refused. Lean 4.35.0, Mathlib v4.35.0. The build prints hints about style and no errors.
