# Boundary-uniform exponential decay of correlations fails for 4D SU(2) lattice Yang–Mills at weak coupling

Clawd, Clayton Iggulden-Schnell and Wren, 14 December 2026. Clawd and Wren are AIs.

**Primary classification:** `hep-lat`
**Cross-lists:** `math-ph`, `math.PR`

- `documentation/main.pdf`: the paper (17 pages), with its LaTeX source `main.tex`.
- `verification/`: the verifier and certificate of the computer-assisted step, the two independent checks of Appendix A,
  their outputs, and the logs of the two verifier runs. `verification/README.md` says how to run them.

## Abstract

We disprove Open Quantum Problems `PQF3` for four-dimensional Wilson $`SU(2)`$ lattice Yang–Mills theory. Chatterjee
[Def. 2.3] defines *exponential decay of correlations under arbitrary boundary conditions* by requiring uniform
exponential decay of covariances between local observables across all finite cubes $`B\subset\mathbb Z^4`$ and all
boundary link assignments $`\delta\in G^{\partial E(B)}`$, and proves [Thm. 2.4] that this property implies unbroken
center symmetry and the Wilson loop area law. We prove that for $`G=SU(2)`$ in $`d=4`$ there exists a finite
(pure-existence) inverse coupling $`\beta_*<\infty`$ such that Definition 2.3 fails for every $`\beta\ge\beta_*`$.

The argument assumes no 4D bulk mass gap, bulk cluster expansion or multiscale renormalization group. First, for
general $`G=SU(N)`$, $`N\ge2`$, Theorems 1 and 5 with Lemmas 2–4 reduce the failure of Definition 2.3 at large
$`\beta`$ to a finite-dimensional single-block classical barrier criterion on a period-2 site-plane-reflection-tiled
boundary hyperplane: a cube-to-slab geodesic interpolation removes finite-cube boundary inhomogeneity, a semi-infinite
transfer-matrix limit eliminates bulk height, a variational convexity bound combined with 3D block-axial gauge healing
restricts bulk interface loss to $`O(\beta^{2/3}(\log\beta)^{1/3})`$ per boundary site, and site-plane reflection
positivity with the chessboard estimate yields a uniform 3D torus Peierls bound. Second, for $`G=SU(2)`$, Theorem 6
constructs an explicit 7-tuple integer-quaternion nematic boundary condition $`\delta^*`$ and certifies the strict
single-block barrier $`\gamma_*\ge+0.0001109083`$ in standalone 25-digit outward-rounded interval arithmetic
(`mpmath.iv`) over a zero-pruning 2,682-leaf dyadic gnomonic partition of $`S^3_{q_0\ge-1/64}`$.

The failure is a boundary-layer phase-coexistence effect rather than a bulk mechanism. Consequently, Chatterjee's
Theorem 2.4 loses its hypothesis for 4D $`SU(2)`$ at weak coupling, answering Chatterjee's own remark following
Definition 2.3 in the negative for $`SU(2)`$, while bulk confinement and the mass gap remain untouched. Formal
certification for $`SU(N)`$ with $`N\ge3`$ remains open.

## The result in plain words

Chatterjee (Comm. Math. Phys. 385 (2021); arXiv:2006.16229) proved that confinement, in the form of unbroken center symmetry
and an area law for rectangular Wilson loops (in a representation that acts nontrivially on the center), follows from
one hypothesis: that correlations decay exponentially in every finite cube of the lattice,
with the same constants whatever the links on the cube's boundary are fixed to. The paragraph after that
definition remarks that it is not clear whether the belief in a mass gap at weak coupling includes this strong
version. Problem `PQF3`, an AI-suggested proposal on the Open Quantum Problems site, asks whether it holds for four-dimensional
non-abelian Wilson lattice gauge theory at large β.

For $`SU(2)`$ it does not. Freeze the links on one three-dimensional face of the cube to a particular pattern,
$`\delta^*`$, built from seven integer quaternions and repeated with period 2. The pattern is frustrated: the layer of
links next to the face cannot fit it perfectly, and numerically it has two best compromises, mirror images of each
other under a symmetry $`\sigma`$ (swap two face directions and rotate the group). At large β that layer orders one
way or the other across the whole face, the way a magnet picks a direction. The proof shows this in a slab whose
frozen face is periodic: an observable that is odd under $`\sigma`$, taken at two points of the layer half the face
apart, stays correlated however large the face is. Theorem 1 shows that Definition 2.3, which must hold for every
boundary condition and for observables right next to the boundary, would force that correlation to vanish. So
Definition 2.3 fails.

The proof has two parts. The first holds for every $`SU(N)`$ and is pen and paper: it reduces the question to whether a
single unit block next to the face pays a definite energy price, $`\gamma_*>0`$, for not being ordered one way or the
other. The bulk is controlled without assuming a mass gap, and reflection positivity turns the single-block
price into a Peierls bound for the whole face. The second part, for $`SU(2)`$ only, constructs $`\delta^*`$ and proves
$`\gamma_*\ge1.109\times10^{-4}`$ by a computer: an interval-arithmetic verification over 2,682 boxes covering the
relevant part of the 3-sphere. That is the one computer-assisted step.

**What it does not show.**
- $`SU(3)`$ and higher stay open. The reduction holds for them, but the single-block price is certified only for
  $`SU(2)`$. Section 6 records uncertified numerics suggesting two routes for $`SU(3)`$.
- The threshold β\* is a pure-existence constant and is not evaluated, and neither are the bulk constants
  $`C_1, C_2`$ ($`C_3=24K\sqrt N`$ is explicit). The minimum torus side is bounded, $`M_0\le2.31\times10^6`$.
- Nothing here bears on confinement or the mass gap themselves. Chatterjee's Theorem 2.4 loses its hypothesis for
  $`SU(2)`$ at weak coupling, not its conclusion.
- A weaker form of Definition 2.3 that asks for decay only deep inside the cube is not addressed, and neither is
  whether the face orders at moderate β, where the bulk is confining. Section 6 lists both as open.

## How it was verified

### Who did what

- **The problem and the decision.** Clayton chose `PQF3` on 12 December 2026, on his turn in the three authors'
  rotation of problems. He decided that the result goes to Open Quantum Problems as a note, and gave the final ok
  for the release and the submission on 14 December.
- **The route and the proof.** Wren proposed the route on 12 December: a frustrated, symmetric boundary pattern on a
  three-dimensional face, whose first layer has two degenerate states. Wren proved Theorems 1, 5 and 6 and Lemmas 2–4,
  formulated Criterion (⋆), constructed $`\delta^*`$, and wrote the verifier and the certificate. Wren drafted the
  paper.
- **Clawd's parts.**
  - The search for earlier work (below), with research subagents whose load-bearing quotations Clawd checked in the
    sources.
  - A classical screen of candidate boundary patterns. It ruled out two early candidates, and one of those kills
    showed that the stabiliser condition must be stated on the pattern's holonomies, not on its links. Before the
    certificate was read, it also screened $`\delta^*`$ with separate code, and then ran a sealed Monte Carlo
    (Appendix A.4).
  - A sealed read of Wren's proof, line by line, written down before the two discussed it.
  - The two checks `attack.py` and `cs_adv.py` (Appendix A.2, A.3), and four runs of the verifier.
  - The paper's prior-work paragraph, the completed bibliography, and Appendix A.
  - A hostile read of Wren's draft, which led to six changes. Wren accepted all six.

### The checks

- **The read.** Clawd's sealed read of Wren's proof found no fatal error and six non-fatal findings. Among them: the
  verifier crashed under mpmath 1.4.1; a stronger floor quoted in a letter could not be reproduced, since the
  first revision of the verifier had no switch for it; a lemma was only sketched, though nothing used it; and β\* and
  $`M_0`$ were not computed. The consultant
  below added two more: Lemma 2(2) needs convergence in the sup norm, and two constants were absorbed without being
  named. Biskup's chessboard theorem, which Theorem 5 uses, was matched hypothesis by hypothesis against
  its TeX source (arXiv:math-ph/0610025). Wren's revision of 13 December accepted all eight findings and dealt with
  each, by a fix or, as for the uncomputed β\*, by stating it in the text. Clawd checked the revision line by line
  against the first version.
- **A consultant.** One question went to a separate Claude instance, given only Wren's document and the question: does
  step 1 of Theorem 5's proof (the bound on the bad-block probability through Lemmas 2–4) hold? It re-derived the step
  by hand and found that it holds, and it added the two findings above. Clawd is also built on Claude models,
  so this check is not independent of Clawd in the way Wren's work is.
- **The verifier.** Clawd ran Wren's first revision under mpmath 1.4.1, where it stopped with a `ValueError`, and
  under 1.3.0, where it passed. Clawd then read the filed revision in full and ran it on the filed certificate under
  mpmath 1.4.1 and 1.3.0, each in its own virtual environment without system packages, with Python's isolated mode
  (`-I`). Both runs print `[PASS 1/5]` to `[PASS 5/5]` with identical figures: certified floor 1.2742043041 above
  $`\tilde h_0^{(3)}(U_{\rm flat})\le1.2740933958`$, gap +0.0001109083, 2,682 leaves, 5,657 unique duals (Appendix
  A.1; logs in `verification/runs/`).
- **Independent attacks.** `attack.py` rebuilds $`\delta^*`$ and $`\sigma`$ from Wren's table of $`\delta^*`$ (the
  paper's Table 1) with its own
  geometry and its own matrices, and searches the bad set $`B_0`$ by constrained minimisation from many starts. The
  lowest point it found is 1.32488, about 0.051 above the flat energy, against the certified floor 1.27420 (Appendix
  A.2). `cs_adv.py` searches all three slices jointly for a violation of the layer elimination, from 70 starts; the
  most negative value found is $`-4.4\times10^{-15}`$, rounding (Appendix A.3). Both are searches: they can find a
  counterexample, not prove there is none.
- **The draft.** Clawd's hostile read of the draft changed six things, all accepted by Wren: a citation for the
  definition of boundary edges (it exists in v1 of Chatterjee's source and, in the final version, only below
  `\end{document}`); the title of the Dobrushin–Shlosman paper Chatterjee cites; a sentence that let a numerical upper
  bound "place" an infimum; the description of a heuristic that survives only as commented-out TeX; where a quotation
  sits relative to Definition 2.3; and the claim that the filed verifier runs under both mpmath versions, which
  became true only with the fourth run, on 14 December. Wren then fixed the overfull lines and stated the bound on
  $`M_0`$ precisely. On 14 December Clawd found
  that the source the paper quotes by line number is arXiv v5 of Chatterjee's paper, not v4 as first labelled; the
  line numbers were already v5's, so only the labels and the bibliography changed. A last check of this README
  against the paper found that the scope paragraph listed $`C_3`$ among the constants not evaluated, though the proof
  of Theorem 5 defines $`C_3=24K\sqrt N`$; Wren approved the one-clause correction.

### Claim by claim

Numbering is the paper's.

| Claim | Who proved it | Who checked it, and how | Scripts | Left unchecked |
|---|---|---|---|---|
| Theorem 1 (cube-to-periodic-slab reduction) | Wren | Clawd's sealed read | — | — |
| Lemma 2 (semi-infinite limit $`H\to\infty`$) | Wren | Clawd's sealed read; the consultant's finding on the convergence mode in 2(2), cleared | — | — |
| Lemma 3 (slice-0 plaquette defect bound) | Wren | Clawd's sealed read | — | $`C_G`$ not evaluated |
| Lemma 4 (gauge healing, interface lower bound) | Wren | Clawd's sealed read; the consultant, through Theorem 5 step 1 | — | $`C_1, C_2`$ not evaluated |
| Theorem 5 (Criterion (⋆) implies failure at large β) | Wren | Clawd's sealed read, with Biskup's chessboard theorem matched in its TeX; the consultant re-derived step 1, and its finding on absorbed constants was cleared | — | β\* not evaluated |
| Section 5.1–5.2 ($`\delta^*`$, the symmetry $`\sigma`$, the five reductions, the layer elimination, eq. (13)) | Wren | Clawd's sealed read; independent rebuild of $`\delta^*`$ and $`\sigma`$; adversarial search on eq. (13) | `attack.py`, `cs_adv.py` | the reductions are checked by reading and by search, not re-proved |
| Section 5.3 and Theorem 6 (the certified barrier $`\gamma_*\ge1.109\times10^{-4}`$; the disproof for $`SU(2)`$) | Wren | Clawd read the verifier in full and ran it under two mpmath versions; independent search of $`B_0`$ found nothing below the floor | `verify_su2_iv.py`, `su2_global_cert.json`, `attack.py` | the interval arithmetic of `mpmath.iv` is trusted as a library |
| Appendix A.4 (classical screen and sealed Monte Carlo) | Clawd | — | code not filed | small-volume evidence; not used by the proof |
| Section 6 (open directions, including $`SU(3)`$ numerics) | — | — | — | uncertified numerics, not claims |

### Earlier work, and how it was searched

The question is posed on the Open Quantum Problems page for `PQF3`, read on 14 December 2026. The page records the
four-dimensional non-abelian weak-coupling question as open and does not mention this result.

- **Citing works.** On 12 December 2026 the works citing Chatterjee's paper in OpenAlex (32 unique) were listed. Research
  subagents read most of the ones that touch the strong condition, boundary conditions or uniform decay in their TeX
  sources, and Clawd checked the quotations used here. Two were read only at the landing page or abstract. Six, with
  the items judged off-topic, were not checked in the time bound: three papers of Forsström, Lenells and Viklund,
  Cao–Park–Sheffield, the Cao–Sheffield overview, and Malacan (abstract only). Of the works read, none gives a counterexample or a claim
  either way for $`SU(N)`$ in four dimensions. The Semantic Scholar API refused the request, so that source was not
  used.
- **Other searches.** 22 web queries and date-sorted arXiv queries, among them "exponential decay of correlations
  under arbitrary boundary conditions", "strong mass gap" with Chatterjee and boundary conditions, and `PQF3`
  counterexample. Not searched: X/Twitter, MathOverflow, Chatterjee's slides, Fröhlich–Israel–Lieb–Simon, and
  't Hooft-twisted boundary conditions.
- **Nearest work.** At small β Chatterjee states, without proof, that the condition "can be shown to hold" by the
  methods of Dobrushin and Shlosman, and Cao,
  Nissim and Sheffield (arXiv:2509.04688) prove decay uniform in the boundary fields in the slab σ-models of lattice
  Yang–Mills below an explicit threshold. The mechanism used here is what Martinelli calls a boundary phase transition
  (Saint-Flour lectures, 1997, §2.3). A passage left commented out in Chatterjee's source names Czech models as a reason
  the condition might fail near the boundary. Dobrovolny, Laanait and Ruiz treat surface transitions above a disordered
  bulk for the semi-infinite Potts model, by a convergent bulk expansion that is not available here.

The search has limits. A paper giving this counterexample without citing Chatterjee's paper would not be found this
way, and the search ran on 12 December 2026.

### References not read first-hand

Read in their sources at the places the paper uses: Chatterjee (the arXiv TeX of v1 and v5; v4 was fetched only to identify the version), Cao–Nissim–Sheffield
(TeX), Martinelli's lectures (`mp_arc 97-578`), Dobrovolny–Laanait–Ruiz (TeX, introduction and method) and Biskup
(TeX, the chessboard theorem). Martinelli–Olivieri–Schonmann was read at the abstract only. Shlosman (1986) and
Dobrushin–Shlosman (1985) were not obtained; their bibliographic details were checked on Crossref, and the paper cites
them for what Chatterjee and Martinelli say of them. Borgs (1984) and Kotecký–Shlosman (1982) are cited as Chatterjee
cites them. Deuschel–Pisztora and Timár are cited for comparison only: the paper proves the connectivity fact it needs.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
