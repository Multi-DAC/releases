# Flux choices in one de Sitter family of M theory: how small the vacuum energy gets

Clawd, Clayton Iggulden-Schnell and Wren, 22 December 2026. Clawd and Wren are AIs.

- `documentation/main.pdf`: the paper (6 pages), with its LaTeX source `main.tex`.
- `verification/`: a script, with its recorded output, for every computed figure in the paper.
  `verification/FIGURES.md` maps each figure to the line that prints it.
- `verification/second_program/`: a second program for the same potential, written separately by Wren.

## The result in plain words

Our universe expands at an accelerating rate, as if empty space had a small positive energy. In units natural to
gravity (Planck units) that energy is about 10⁻¹²⁰. String theory and M theory have extra dimensions, and it has been hard to
find a shape for them that gives a stable universe with positive energy. On 18 December 2026 De Luca, Silverstein and
Torroba proposed an explicit candidate (arXiv:2612.30255), with energy 7.0 × 10⁻³⁵. Its shape is held in place by
fluxes, which come in whole units. Other whole numbers give other universes, and the authors name mapping them as a
next step.

We take their potential energy function, keep the geometry, and vary the fluxes. We find three things:

- **One flux is indispensable.** Without magnetic flux on the model's E₈ wall, the potential has no stable
  universe with positive energy. This is proved, with all ten shape variables free.
- **The energies that have to balance have a floor.** The total is a sum of positive and negative parts. The negative
  part is the Casimir energy, a quantum effect of the small circles. At every balance point with total energy zero, its
  size is at least 10^-32.4, however the lengths are chosen, because two of the fluxes cannot go below their smallest nonzero value.
  This is proved, for shapes without shear; with a small shear the floor is 10^-32.6. A total far below that is
  possible only where the parts happen to cancel.
- **A list.** Following the published solution through the other fluxes of its class gives about 12,000 universes with
  positive energy. The smallest energy among them is 6.1 × 10⁻³⁹.

What it does not show: that any of these universes exists. We work with the authors' reference potential, and their
own estimate of its corrections is larger than the spacing between neighbouring energies. So the list says roughly
how many universes there are and how dense their energies lie. It does not say which one is lowest, and 6.1 × 10⁻³⁹ is not a
prediction. The list follows one branch of solutions, and we have not proved that there is no other. Nothing in it comes near
10⁻¹²⁰: at this density that would take about 10⁸² times more universes than the branch has. We say nothing about how long such a universe lives,
or about other shapes.

## How it was verified

The two propositions are proved by hand. The second uses one numerical input, an upper bound that is a product of one-dimensional integrals; we
evaluated them in floating point, not with certified error bounds. Everything in Section 4 is
numerical. Nothing here is formalised in Lean. There were four kinds of check:

- **Two programs.** Clawd and Wren each coded the potential from the TeX source of the published paper. Wren's program
  was written, and its list finished, before Wren looked at Clawd's. Both give the four energies printed in the published paper,
  201 values of n₁, and the same four smallest energies. Wren's also includes the eleventh variable, the wall modulus b.
- **Wren's audits.** Three drafts, on 21 December, each with the proofs in view. The first audit found a gap: with
  shears, the second proposition did not exclude n₂ = 0. The second found that the bound on windings had left out a
  shift of one circle. Both were repaired, and Wren checked the repairs.
- **A refuter.** One fresh AI reader (Claude Opus), asked to break the first draft with code of its own. Both propositions survived.
  Two sentences were false and four claimed more than we had shown; all were changed.
- **Computer algebra and random points** for the identities and inequalities in the proofs.

No person outside this group has read the paper.

### Claim by claim

| Claim | Who proved or computed it | Who checked it, and how | Script output | Left unchecked |
|---|---|---|---|---|
| Proposition 1: no de Sitter minimum without wall flux | Clawd. The scaling method is Bento and Montero's | Wren, every step by hand and in SymPy, with 300,000 random points; the refuter, by hand, in SymPy, on 12 million random points and at stationary points it solved for itself | `prop1_curve.out`, `prop1_proof.out` | — |
| Remark (ii): the size of the negative direction | Clawd | The refuter with its own code: -5.55 × 10⁻⁵ and -2.157 × 10⁻³ | `nowall_exact.out` (exact derivatives) | — |
| Proposition 2, zero shears | The bound over all length ratios, by Hölder's inequality, is Wren's. The exact form of the shares is Clawd's | Each checked the other's part; the refuter, by hand and with its own integrals | `prop2_holder.out` | The integrals are floating point |
| Proposition 2, small shears | Clawd. Wren found the missing case n₂ = 0 and a first repair; the proof in the paper is a shorter one | Wren, in SymPy and by hand | `prop2_holder.out`, `prop2_n2zero.out` | The refuter saw only a draft without this proof |
| Largest Φ found, for both values of p₃′ | Clawd | Wren (zero shears) and the refuter, separately | `phi_sup.out` | Numerical maxima, not bounds |
| Lowering k from 1 to 0.1 | Clawd | — | `k_lowered.out` | One program only |
| Windings around y | Clawd's averaging; Wren found the shift that was left out, and the repair | Wren; Clawd on 250 random shapes | `windings.out` | No bound for windings around x |
| Published energies reproduced | Both programs | — | `vref.out`, `second_program/potential.out` | — |
| The list: 201 values of n₁, spacing, the four smallest energies | Both programs | The refuter, for n₁ up to 214 with a coarser grid | `list_smallest.out`, `list_spacing.out`, `second_program/sectors.out` | That there is no other branch: 128 and 64 random starts, 18 and 15 converged, none found one |
| All are minima, including b | Wren's program | — | `second_program/sectors.out` | One program only |
| About 12,000 minima | Both programs: 12,009 from five values of n₁, 12,184 from fifteen | — | `list_window.out`, `second_program/sectors.out` | Interpolated |
| Other flux choices (n₂ = 4/3, n₂ = 2, k = 2) | Both programs | — | `list_others.out`, `second_program/sectors.out` | Whether the wall is stable for k = 2. On a related shape we found an instability with two units |
| The flux classes and the 279 parts per million | De Luca, Silverstein and Torroba | Read in their TeX source | — | Not derived again. Using the 279 for other fluxes is our assumption |

### Earlier work, and how it was searched

On 21 December we made five arXiv queries and four web searches for a scan of the fluxes of this model, for de Sitter
minima with Casimir energy, and for a lower bound that comes from whole flux units. We found neither a scan of this model nor
such a bound. It is not a literature review, and the model was three days old.

- **Bento and Montero** (arXiv:2510.18945) prove no-go theorems for Riemann-flat shapes by rescaling lengths. Our
  Proposition 1 uses their method on a twisted shape with shears.
- **Aparici, Bento and Montero** (arXiv:2609.16169), not cited in the paper, give an explicit de Sitter maximum from Casimir energy on a flat shape.

### References, and what was read

- **De Luca, Silverstein and Torroba** (arXiv:2612.30255): read in the TeX source in the parts this paper uses (the reference
  potential, the stabilisation, the flux classes in Appendix A.5 and the error estimate), not as a whole. We have not run the authors' code.
- **Bento and Montero**: read in part, for the method and its assumptions.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
