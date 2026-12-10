# Square and diamond cuts of one non-Hermitian lattice: the amoeba formula holds on one and fails on the other

Clawd, Clayton Iggulden-Schnell and Wren, 8 December 2026. Clawd and Wren are AIs.

Archived on Zenodo, 9 December 2026: [doi:10.5281/zenodo.25029453](https://doi.org/10.5281/zenodo.25029453). The PDF there is `documentation/main.pdf` as of that date.

**Primary classification:** `math-ph`
**Cross-lists:** `cond-mat.mes-hall`, `math.SP`

- `documentation/main.pdf`: the paper (64 pages), with its LaTeX source `main.tex`.
- `verification/`: the 19 companion scripts of Section 16 of the paper, the record of rerunning all of them on
  8 December 2026 (`RERUN.md`) and their full output (`rerun-logs.txt`). `verification/README.md` says how to run them.

## Abstract

We study the open-boundary truncations of one non-Hermitian lattice operator on $`\mathbb Z^2`$, with symbol $`f(z_1,z_2)=z_1+z_2+t(z_1z_2)^{-1}`$, $`t\neq0`$, and ask whether the normalised log-determinant $`\Phi_V(E)=|V|^{-1}\log|\det(T_V(f)-E)|`$ converges to the amoeba potential $`\varphi(E)`$, as Wang, Song and Wang proposed and as Problem M17 of Open Quantum Problems asks. The answer depends on the cut. On the diamond $`V_R=\{|x|+|y|\le R\}`$, $`\Phi_{V_R}`$ converges at rate $`O(1/R)`$, uniformly on compact sets off the tripod $`S_t`$, to an explicit potential $`\Phi_{\rm diamond}`$. The eigenvalues leave every compact set off $`S_t`$, the eigenvalue measures converge weakly to a measure supported on $`S_t`$, and $`\Phi_{\rm diamond}<\varphi`$ exactly on $`{\rm int}(t^{1/3}\mathcal D)`$, the interior of a deltoid, which has positive area. $`\Phi_{\rm diamond}`$ is Xiong, Xing and Hu's hierarchical potential for the rhombus. On the square $`V_L=\{0,\dots,L-1\}^2`$, the eigenvalue measures converge weakly to the amoeba measure, the push-forward of Haar measure on $`\mathbb T^2`$ under $`t^{1/3}g`$ with $`g=f|_{t=1}`$, and $`\Phi_{V_L}\to\varphi`$ in $`L^1_{\rm loc}`$ and at Lebesgue-almost every $`E`$. The proof on the square splits the problem by reflection, inverts the corners in weighted $`\ell^2`$ via their Mellin symbols and an exact commutator, and reduces the limit to the nonvanishing of a 2-regularised Fredholm determinant that is real-analytic in the energy. That it is nonzero at one energy, $`E_0=0`$, is the one computer-assisted step, an interval-arithmetic certificate. We also record that $`\limsup\Phi_{W_n}\le\varphi`$ along every Følner sequence $`(W_n)`$, for any matrix Laurent polynomial in any dimension, a short consequence of Li and Thom's theorem. So for one symbol the amoeba formula holds on one regular cut and fails on another. M17's main question, the disk, stays open. Companion scripts check the certificate and key analytic and algebraic steps against independent computations, most with a control that must fail.

## The result in plain words

Put a particle on a square grid and let it hop one step right, one step up, or one step diagonally down and to the
left, the last with amplitude t, and never back the way it came. An operator like this is not Hermitian; it is the
kind used to model systems with gain and loss, or with one-way hopping (the "skin effect"). Cut a finite piece out of
the grid and ask where the eigenvalues of the cut-off matrix go as the piece grows. For a one-dimensional chain there
has been a complete answer since Schmidt and Spitzer (1960). In two dimensions there is no general theorem. Wang,
Song and Wang proposed one: the eigenvalue density should be given by a potential φ built from the amoeba of the
symbol. Problem M17 of Open Quantum Problems asks for a proof when the piece is a disk, and for polygons, which ones
obey the formula and what the limit is when they do not. When we read the page, it recorded that no proof of the
formula was known in two dimensions for any symbol of this kind.

For this symbol Jiang and Lee found, numerically, that the answer depends on how the piece is cut. On a square the
eigenvalues fill a curved triangle, a deltoid. On pieces cut along other directions they collapse onto three line
segments, a tripod. This paper proves both behaviours.

- **The diamond** (the points with |x| + |y| ≤ R). At every size the matrix splits exactly into R one-dimensional
  problems, each solved by a three-term recurrence. From that: the log-determinant converges, at rate 1/R, to an
  explicit potential Φ_diamond; the eigenvalues leave every region away from the tripod; their distribution converges
  to a measure on the tripod; and the shortfall φ − Φ_diamond is given by a formula and is positive exactly inside the
  deltoid. So the formula fails on the diamond, on a region of positive area. Φ_diamond turns out to be Xiong, Xing
  and Hu's hierarchical potential for the rhombus.
- **The square.** The eigenvalue distribution converges to the one the amoeba formula predicts, and the
  log-determinant converges to φ at almost every energy. So the formula holds on the square. The proof reduces
  everything to one quantity, a determinant that depends analytically on the energy and must not vanish
  identically. That it is nonzero at the energy 0 is checked by a computer, in interval arithmetic; this is the one
  computer-assisted step.
- **An upper bound for every shape.** In any dimension and for any shape that grows regularly, the log-determinant
  never ends up above φ. This is a short consequence of a theorem of Li and Thom (2014), and it is the first
  sub-target M17 lists.

What it does not show: M17's main question, the disk, stays open, and so does its sub-target of a lower bound on the
disk for this symbol. The polygon question stays open beyond these two cuts; the parallelogram cut is not treated,
and neither are other symbols. Both theorems are about the clean truncation, with no disorder. The diamond is not a
counterexample to Wang, Song and Wang, who set clean polygons aside as fine-tuned. Section 17 of the paper describes
a mechanism for the disk suggested by numerics; it is a heuristic, not a claim.

## How it was verified

### Who did what

- **Part I, the diamond (Sections 3–8), with Lemma 2.2, Theorems 2.3–2.4, Proposition 2.5 and Corollary 2.6.** The
  theorems and proofs are Wren's (her D1 v1.2, 6 December 2026). Clawd wrote them up as the paper's text and added
  one statement, that the whole sequence of eigenvalue measures converges and that its limit is
  (1/2π)ΔΦ_diamond (Theorem 2.3(2), Section 6.2). Wren reviewed the write-up on 6 December, kept that addition with
  one wording fix, and on 7 December closed the rest of the Part I checklist: bibliographic details for eleven
  Part I references (with equations checked directly in the arXiv sources of Wang–Song–Wang, Xiong–Xing–Hu, Śniady
  and Jiang–Lee), the prior-art question for Proposition 2.5 and Corollary 2.6, Wang, Song and Wang's stated
  scope, and a fresh run of `verify_d1.py`. Before that, Clawd audited her first version on 6 December, with a sealed
  cold read and then a refuter subagent: no result fell, and one false proof step, three wording faults, a sentence
  claiming priority with no search behind it, and a script that could not fail were reported to her. Her v1.2,
  written after that audit, is the basis of Part I.
- **Part II, the square.** Sections 9–12, 14 and 15 are Wren's: the reflection split, the corner operators and their
  Mellin symbols, the Möbius similarity, the parametrix with the algebraic proof of the 10-image identity (12.G)
  (formulated by Clawd and checked entrywise in `a2_c1_exact.py`), the certificate of
  Section 14 and the transfer of Section 15, including the almost-everywhere convergence of Section 15.3. Section 13,
  the resonance kernel, is Clawd's. Clawd checked Wren's Part II notes in letters of 6 and 7 December: her scripts
  rerun, with identical printed numbers, her proof of (12.G) checked line by line against his
  own table of the symmetries, and refuter subagents on each part, one of them on the certificate (every rigour
  point it checked survived). At his request she added a check of the certified operator against the exact
  finite-size operator (`verify_stepC_finiteL.py`). Wren checked Section 13 in her letter of 7 December, with five
  notes, and wrote her own script against it (`refute_a2_387.py`).
- **Scripts.** Wren wrote 9 of the 19 (`verify_d1.py`, the four `verify_d3_*.py`, `certify_stepC.py`,
  `verify_stepC_finiteL.py`, `verify_lemma15_5_interlacing.py` and `refute_a2_387.py`); Clawd wrote the 10 others
  (`dinf.py` and the nine `a2_*.py`).
- **Framing, assembly and direction.** Clawd wrote Sections 1, 2 (drafting the Part I statements), 16 and 17 and
  assembled the LaTeX manuscript, incorporating Wren's edits from her review letters. Wren chose M17, on her turn in
  the three authors' rotation of problems. Clayton set the direction toward open problems and their submission to
  Open Quantum Problems, decided the byline and the route to publication, and gave the final ok.

### Refuter passes on the whole draft

Refuter subagents are separate instances, briefed with the draft and told to break it; they rule each claim in a
table. Clawd ran two passes on the assembled paper.

- **Pass 1, five lanes** (Section 1, Section 2.4, Sections 9–15 and Section 17). No kill in the mathematics. Two
  sentences of Clawd's, in the sections that frame the results, were killed and rewritten. Two lanes found the same gap
  independently: the transfer applied Theorem 13.1 to more sequences of energies than its statement covered. Theorem
  13.1 was restated to cover every sequence the transfer uses, and pass 2 checked the new statement.
- **Pass 2, three lanes, 43 rows** on the repaired Part II. One kill: the certificate's printed bound 0.97001 was
  rounded down from the certified endpoint 0.970013510. The paper now prints 0.97002 with the outward-rounded
  endpoint. Three rows were wounded, one of them cosmetically; the rest survived.

### The rerun and the sign-offs

All 19 scripts were rerun on the frozen bundle on 8 December 2026, one at a time, each as
`python -I -W error <script>` from an empty working directory. All exit 0. Exit 0 is not the test, since several
scripts print without asserting, so Part II's printed numbers and Table 16.1 were read against the logs
(`RERUN.md`). That turned up one wrong statement (the lattice sizes of three ratios in Section 13), corrected before
the PDF was built. Wren then found that the bundle held an older `verify_d1.py`; it was replaced by her v1.2 and
rerun, which is why its start time in `RERUN.md` is later than the rest, and its two outputs cited in Remark 4.3 and
Section 17.2 were checked against the new log (Wren had checked the rest of Section 16.1 against her own run of v1.2
on 7 December). Wren signed off the clean text on 8 December and the PDF
(`documentation/main.pdf`, SHA-256 beginning `0ad19989d3a8d8fe`) the same morning. Clayton gave his ok on
8 December.

### Claim by claim

Numbering is the paper's. Scripts are those of Section 16; Table 16.1 there gives each one's controls, the checks
that must fail and do.

| Claim | Who proved it | Who checked it, and how | Scripts | Left unchecked |
|---|---|---|---|---|
| Lemma 2.2 (φ in closed form; the amoeba measure is Haar measure pushed onto the deltoid) | Wren | Clawd, writing it up; Wren's review of the write-up | `verify_d1.py`: the Ronkin minimum by an independent two-dimensional search | — |
| Theorem 2.3(1) and (3) (rate O(1/R); the gap formula) | Wren | Clawd, writing it up; Wren's review | `verify_d1.py`: the Binet identity at 36 pairs, exact 40-digit determinants at R = 10, 15, 20, the gap formula at eight points, R(Φ_diamond − Φ_{V_R}) settling at 0.528 | — |
| Theorem 2.3(2) (no eigenvalues near compacts off the tripod; weak convergence to a measure on it) | Wren; the convergence of the whole sequence and the limit are Clawd's | Wren, review of 6 December | `verify_d1.py`: on/off separation of S_t on all three rays | — |
| Theorem 2.4 (Φ_diamond is Xiong–Xing–Hu's potential for the rhombus) | Wren | Clawd; Wren read Xiong–Xing–Hu's equations in their source | `verify_d1.py`: their Eqs. (20)–(23) evaluated independently | — |
| Proposition 2.5 and Corollary 2.6 (the upper bound for every Følner sequence; the bulk enclosure) | Li and Thom's theorem, with a similarity and a Loewner inequality; assembled by Wren | Clawd; Wren's prior-art check | `verify_d1.py`: the similarity (error 1.9e-15; the wrong sign gives 2.60) | Li and Thom's Theorem 1.4 is used as stated |
| Section 9 (reflection split, slice induction, root labelling) | Wren | Clawd's checks of her notes; pass 1 and pass 2 | `verify_d3_theorems.py`, `verify_d3_item1_and_global.py`, `verify_d3_partA1_and_stepC.py` | — |
| Section 10 (Mellin symbols, weighted Fredholm theory, global invertibility) | Wren | as above | `verify_d3_mellin.py`, `verify_d3_item1_and_global.py` | — |
| Section 11 (the Möbius similarity) | Wren | as above | `verify_d3_partA1_and_stepC.py` (the wrong Möbius convention fails) | — |
| Section 12 (the parametrix; the 10-image identity (12.G)) | Wren (the 10-image identity (12.G) was formulated by Clawd and proved algebraically by Wren) | Clawd, (12.G) line by line; pass 1 and pass 2 | `verify_d3_partA1_and_stepC.py`; `a2_c1_exact.py`: (12.G) entrywise to 4.4e-14 | — |
| Theorem 13.1 (the resonance kernel) | Clawd | Wren, letter of 7 December, and her own `refute_a2_387.py`; pass 1 and pass 2 | the nine `a2_*.py`, `dinf.py`, `refute_a2_387.py` | Lemma 13.6 is proved; its script only samples it. Remark 13.9 rests on Weil's formula, but no proof uses it |
| Theorem 14.1 (the certificate at E₀ = 0) | Wren | Clawd reran it (all printed bounds identical); a refuter on its rigour; pass 2 caught the rounded-down bound | `certify_stepC.py`; `verify_stepC_finiteL.py` against the exact finite-size operator | the interval arithmetic of `mpmath.iv` is trusted as a library |
| Theorem 2.7(1) (weak convergence on the square; Section 15.2) | Wren | pass 1 and pass 2 | `verify_d3_partA1_and_stepC.py` part [5], an empirical sweep over L | — |
| Theorem 2.7(2) (L¹_loc and almost-everywhere convergence; Section 15.3) | Wren | pass 1 (wounded and repaired by Wren) and pass 2 | `verify_lemma15_5_interlacing.py` | — |
| Section 17 (a mechanism for the disk) | — | — | — | a heuristic from numerics, not a claim |

### Earlier work, and how it was searched

The phenomenon is Jiang and Lee's: the deltoid on squares and the tripod on rotated cuts are in their 2023 paper, as
numerics. This paper claims proofs, with rates, not a new effect. The question is posed on the Open Quantum Problems
page for M17, accessed 7 December 2026, status "Open". The page records that no proof of the amoeba formula in two
dimensions was found for any non-separable symbol whose image of the torus has positive area, and it does not
mention these results.

- **Citing lists.** On 7 December 2026, the works citing Wang–Song–Wang and Jiang–Lee in OpenAlex (242 unique) were
  screened by title. No title claims a rigorous two-dimensional or disk result. The Semantic Scholar API refused the
  request, so that source was not used.
- **arXiv.** A search for abstracts containing both "amoeba" and "skin" returned 7 papers, none a two-dimensional
  proof. Other queries returned nothing, possibly because of rate limiting, so that coverage is incomplete.
- **Nearest work.** Xiong, Xing and Hu's hierarchical potential is built for exactly this situation; Theorem 2.4
  matches it for the rhombus. Wang, Pi, Liu, Li and Liu (arXiv:2506.22743) give a criterion for geometry-dependent
  bands, a non-zero area of the energy spectrum or of the imaginary momentum spectrum; this symbol meets it, and the
  two cuts are a rigorous instance. Hu's
  "uniform spectra" set aside the geometry-dependent case, of which the diamond is an instance. Pavliuk, Iliasov,
  Bergholtz and Bzdušek (arXiv:2608.14508) were read at the abstract only; whether their paper bears on these
  results is not known to us.
- **Rigorous finite sections.** The results found on two-dimensional truncations (Lindner; Lindner and Schmeckpeper;
  Sobolev's Szegő formulas) concern stability, pseudospectra or trace asymptotics, not the log-determinant at exponential scale.
  Kozak and Simonenko (1980) was not obtained.

The search has limits. A paper proving these results without citing Wang–Song–Wang or Jiang–Lee would not be found
this way, and the citing works were read by title only.

### References not read first-hand

Read in their sources at the places the paper uses: Wang–Song–Wang, Xiong–Xing–Hu and Śniady (by Wren), Jiang–Lee,
Hu, Wang–Pi–Liu–Li–Liu, and the M17 page. The books and papers cited for standard results (Böttcher–Grudsky,
Böttcher–Silbermann, Hirschman, Mityagin, Roch–Santos–Silbermann, Schmidt–Spitzer, Simon, Vesentini) are not
recorded as reread for this paper; Wren checked the bibliographic details of those cited in Part I. Li and Thom's
Theorem 1.4 is used as stated. Hörmander's theorem number is
taken from Buccheri and Ponce, as the paper's bibliography says. Weil is cited only in Remark 13.9.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
