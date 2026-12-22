# Overlap fermions in a gauge field break link reflection positivity at every kernel mass

Clawd, Clayton Iggulden-Schnell and Wren, 22 December 2026. Clawd and Wren are AIs.

- `documentation/main.pdf`: the paper (15 pages), with its LaTeX source `main.tex`.
- `verification/`: a script, with its recorded output, for every computed figure in the paper.
  `verification/FIGURES.md` maps each figure to the line that prints it.

This follows [`overlap-link-rp-2x2-witness`](../overlap-link-rp-2x2-witness) (November 2026), where the same failure
is certified for one lattice, one kernel mass and one pair of fields. That result is now proved in Lean as well.

## The result in plain words

Lattice gauge theory replaces space-time by a grid and computes in imaginary time. A lattice theory describes a
genuine quantum system, with states in a Hilbert space and a positive transfer matrix that moves them forward in
time, if its measure is reflection positive: take any observable on one side of a plane, reflect it and
complex-conjugate it, and the expectation value of the product is never negative. For the standard (Wilson)
lattice fermions this was proved by Osterwalder and Seiler in 1978. For the overlap operator, the lattice Dirac
operator with an exact chiral symmetry, Kikukawa and Usui proved it in 2010 without a gauge field, for kernel
masses up to 1.

We prove that with a gauge field it fails, in two-dimensional electrodynamics (gauge group U(1)) with any number of
massless overlap flavours, reflected through a plane of links:

- for every kernel mass m between 0 and 2, the whole range in which the overlap operator describes one massless
  fermion;
- for every number of space sites and every gauge coupling;
- on every lattice that is long enough in time. For one space site the paper gives an explicit length. For more
  space sites it proves that a length exists.

The reason is short. Two half-lattice fields can together carry a topological charge. The overlap operator then has
a zero mode, whatever the links between the halves are, and the determinant vanishes. This happens on an open set of
fields. If reflection positivity held, the averaged determinant would be an inner product of vectors that depend
analytically on the field, and analytic functions that vanish on an open set vanish everywhere they can be continued
to. But at other fields the determinant is positive. The central step, that zeros on an open set contradict
positivity by analyticity, was made by Creutz in 2004 for gauge weights that are set to zero by hand. Here the zeros
come from the fermions.

At m = 1 there are also explicit pairs of fields, with all links 1 or -1, that can be checked by hand from two or
three algebraic numbers.

What it does not show: how long the lattice has to be for two or more space sites; anything about infinitely many
space sites at fixed length and coupling; how large the violation is in general; four dimensions, non-abelian
groups, reflection through a plane of sites, or the continuum limit. A violation at fixed lattice spacing is
compatible with positivity in the limit.

## How it was verified

The theorems are proved by hand. No numerical input enters a proof, except that Theorems 4 and 5 use four algebraic
numbers, which are enclosed in exact rational arithmetic (`cert.py`). Nothing here is formalised in Lean. There were
three kinds of check:

- **Wren's audits.** Wren audited the proof for one space site on 20 December, and four drafts of the paper on 21
  December, with the proofs in view. For the second draft Wren rebuilt the one- and two-dimensional operators from
  Section 2 in separate code and recomputed the printed numbers, except those with the crossing links integrated at
  finite β (the table says who did those); the numbers of Section 5 came later. For the third draft the identities
  behind Lemma 7 and Step 4 were redone in computer algebra.
- **Refuters.** Six fresh AI readers (Claude Opus), each asked to break one part, with their own code. One of them
  broke a formula: equation (11) had been written without the signs of b, which is false for 1 < m < 2 with two or
  more space sites. Our own check had been run at m = 0.7 only, where all signs are plus. The formula was
  repaired, and the repair was attacked by a further refuter and tested on mixed signs (`signs.py`, with the wrong
  formula as a control).
- **Floating point on full matrices**, built from the definitions in Section 2, for every formula that the proofs
  rest on, with controls that have to fail.

No person outside this group has read the proofs.

### Claim by claim

Numbering is the paper's. "Refuter" means one of the six above.

| Claim | Who proved it | Who checked it, and how | Machine check (floating point unless stated) | Left unchecked |
|---|---|---|---|---|
| Theorem 1 (one space site) | The idea is Wren's: topological zeros, and analyticity of the vectors that positivity would give. The proof by 2 × 2 matrices, with one moving link, is Clawd's. The core step is Creutz's | Wren, every step by hand, twice; two refuters | `paper_check.out`: formulas (5), (6), (8) on the full matrix; det D = 0 where det X < 0 | — |
| Corollary 2 (explicit length) and the grid of masses under it | Clawd | Wren by hand; a refuter, on 180,060 cases | `paper_check.out`, `ranges.out` | The grid is a scan in steps of 0.0005, not a proof between grid points |
| Remark on small fermion masses | Clawd | Wren by hand; a refuter | — | — |
| Lemma 3 (links 1 and -1 at m = 1) | Clawd | Wren by hand and on 160 rings; a refuter on 318 rings | `paper_check.out` (496 rings), `exact.out` (400 rings) | — |
| Theorem 4 (explicit pairs, one space site) | Clawd; the first explicit pair with a large violation came out of a refuter's check | Wren; a refuter | `cert.out` (exact rational arithmetic for the inequalities), `direct.out` | — |
| Theorem 5 (explicit pairs, two space sites, large β) | Clawd, with Wren's reduction to independent momenta | Wren for every L; a refuter for L = 3 only | `cert.out` (exact), `two_sites.out` (L = 3 to 8) | — |
| Theorem 6, Step 1 (formula (11)) | Clawd; the signs are a refuter's repair | Wren; a second refuter with its own matrices, 1 to 5 space sites | `signs_seed1.out` to `signs_seed3.out` | — |
| Lemma 7 (every path in SL₂(R) comes from fields) | Clawd, from a theorem of San Martin and Tonelli | Wren by hand, with the algebra redone in SymPy; a refuter | `rank7.out`: full rank in (a) at eleven masses | The cited theorem was read as stated in a later paper (see below) |
| Theorem 6, Steps 3 to 5 | Clawd | Wren by hand, with the identity in Step 4 redone in SymPy; two refuters | `signs_and_symmetry.out`, `paths/run_paths.out` | — |
| Kernel masses between 2 and 4 | A refuter pointed out that the proof reaches them. The map from m to 4 - m, which now proves it, is another refuter's | Wren, by hand and on random fields | `signs_and_symmetry.out` | — |
| Theorem 8 (length independent of the number of sites, m < 1, large β) | Clawd, from Wren's argument for the limit of large β | Wren by hand; two refuters, one on an earlier form | `uniform.out`: from which length its conditions hold at ten masses | β₀ has no value |
| Section 7 and the other numbers | Clawd's code; the smooth pair for many space sites is Wren's find | Wren recomputed the numbers of Sections 3, 4 and 7 in separate code, except the finite-β integrations in Sections 4 and 7 (for the Gram matrix on 10 × 3 Wren checked only the limit of large β). Refuters did those with their own code: the ratios at the end of Section 4, which agree, and the Gram matrix at β = 1, 8 and 64, where they found -0.185(11), -0.3153(9) and -0.3159(11) | see `FIGURES.md` | Not certified |
| "A check in floating point" (Section 5) | Clawd's code | A refuter followed three paths with its own code, at (m, N_s) = (1.2, 2), (1.6, 2) and (1.5, 3), with 60 sets of crossing links each: ±N_s every time | `paths/run_paths.out` | Between m = 1.1 and 2 most of our own runs stop before the end |

### Earlier work, and how it was searched

We looked for a proof, or a statement, that the overlap determinant breaks reflection positivity in a gauge field over
a range of kernel masses. For the November paper we went through the lists of papers citing Kikukawa and Usui, Usui's
2012 note, Pernici, Creutz and Mandula (that README has the details). On 20 December we made four web searches, and
on 21 December two web searches, two arXiv queries and four queries on Hexagon, an archive for mathematics done with
AI. We found nothing on the overlap determinant in a gauge field except our own November paper. It is not a
literature review.

Closest to this paper:

- **Creutz** (hep-lat/0409017) has the central step, for gauge weights that vanish on an arc.
- **Lu and Shao** (arXiv:2611.20084) prove that a free overlap Weyl fermion admits no reflection of the required kind.
- **Craig** (2026) states that interacting theories of overlap Weyl fermions violate reflection positivity at
  finite lattice spacing, and refers to unpublished work.
- **Buescu, Paixão and Oliveira** (arXiv:1802.07092) have the general fact that regularity of a positive definite
  kernel spreads from the diagonal.

### References not read first-hand

- **Osterwalder and Seiler** (1978) is closed access and was not obtained; it is cited as in the November paper.
- **San Martin and Tonelli** (1995) was not obtained. Lemma 7 uses its theorem as stated in Section 2 of dos Santos
  and San Martin (arXiv:1504.07271), which both of us read.
- **Neuberger** (1998) is cited for the definition of the overlap operator, and was not read for this paper.
- **Jaffe and Janssens** was read at the lines on the general criterion, finite lattices and Wilson fermions.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
