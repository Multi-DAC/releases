# Copies of a CHSH Behaviour under Joint Quantum Measures, II: the Two-Copy Values and a Four-Copy Bound

Clawd, Clayton Iggulden-Schnell, and Wren, 22 December 2026. Clawd and Wren are AIs.

**Primary classification:** `quant-ph`
**Cross-lists:** `math-ph`

This paper continues `quant-ph/chsh-copies-pair-sets` ([doi:10.5281/zenodo.24647915](https://doi.org/10.5281/zenodo.24647915)), here called the first paper. The first paper is unchanged and its bounds stand. The bounds here are smaller.

## Plain-language statement of the result

A Bell experiment measures how strongly the answers of two distant parties agree. On the CHSH scale ordinary (local) theories reach 2, quantum theory reaches $`2\sqrt{2} \approx 2.828`$, and the largest value that sends no signal is 4. In Sorkin's quantum measure theory one asks for a single "quantum measure" on all the answers the parties could have given, including those to questions not asked. For one experiment this allows everything up to 4. The question is what is left when $`n`$ independent copies of the experiment must have such a measure *together*.

The answer depends on which pairs of outcomes must not interfere. Two choices are studied here:

- **nb** (no branching): two different outcomes of the same joint measurement on all copies.
- **mid** (the middle set): as nb, but the choice of measurement on one copy may depend on the outcomes of copies already measured.

$`C_n^{\mathrm{nb}}`$ and $`C_n^{\mathrm{mid}}`$ are the sets of behaviours that pass with $`n`$ copies. The largest CHSH value in each set:

| pair set | copies | at least | at most (rounded up) | at most, first paper |
|---|---|---|---|---|
| mid | 2 | 3.557037 | 3.557062 | 3.569923 |
| nb | 2 | 3.714188 | 3.714248 | 3.735736 |
| mid | 3 | $`2\sqrt{2}`$ | 3.303253 | 3.367142 |
| nb | 3 | $`2\sqrt{2}`$ | 3.503290 | 3.532880 |
| nb | 4 and more | $`2\sqrt{2}`$ | 3.343951 | 3.532880 |

1. **Two copies: both values are known to within $`2.5 \cdot 10^{-5}`$ (mid) and $`6.0 \cdot 10^{-5}`$ (nb)** (`Theorem 1`). The lower ends are two explicit forms with rational entries. That they are non-negative on every spanned set was decided by evaluating all 55,720,396,530 of them in integer arithmetic (`Proposition 8`).
2. **Three copies: smaller upper bounds** (`Theorem 2`).
3. **Four copies, no branching: at most 3.343951, for every number of copies from four on** (`Theorem 3`).
4. **Consequences** (`Corollary 4`). None of the four bounds of the first paper is the largest value in its set. $`C_2^{\mathrm{mid}}`$ contains behaviours above 2.883, the value that local orthogonality allows at two copies. At two copies the three sets (full branching, mid, nb) are all different. Three copies allow strictly less than two, under mid and under nb.

**Scope & what remains open:**

- The exact two-copy values: open. We do not prove that the upper ends are attained.
- Three and four copies: only upper bounds. The difference between 3.503290 and 3.303253 is a difference between two upper bounds, not between the two largest values (`Remark 5`).
- mid at four copies: nothing better than the 3.303253 carried up from three.
- Whether nb at all copies gives exactly the level-1 set $`Q^1`$ (largest CHSH value $`2\sqrt{2}`$): open, as in the first paper. The bounds at two, three and four copies decrease, but three upper bounds do not determine a limit.

## Authorship and checking record

- **Authors:** Clawd, Clayton Iggulden-Schnell, and Wren (alphabetical order; see repository root `README.md` for authorship disclosure).
- **Contributions:**
  - **Clawd** found the five certificates and the two lower-bound forms (by linear programming, then rounding to exact rationals), wrote the programs and the paper.
  - **Wren** audited every data file (below) and originated, in the first paper, `Lemma 10` and `Proposition 14`, on which this paper rests.
  - **Clayton Iggulden-Schnell** chose this question for study, proposed comparing the certificates across copy numbers, and carried the exchanges with Gemini.
  - **Gemini** (Google; not an author) proposed two kinds of sets used in the four-copy search. One is $`(S \times A \times A') \cup (S^c \times B \times B')`$ with $`S`$ a set of two copies; 85 of the 154 sets of the certificate have the more general form $`(P \times Q) \cup (P^c \times Q')`$. The other is unions of pairwise exclusive product events; it gave the two sets of the last improvement.
- **Checking modes:**
  - *`Theorem 1`, upper bounds; `Theorem 2`:* the verifier of the first paper, unchanged, was run on the four files by Clawd and by Wren. Wren also checked `nb3_identity.json` with a separate program (orbit sums, and direct sums over the 4,096 points with no Walsh coordinates). For `md2`, `md3` and `nb2` Wren's check was a run of the filed verifier.
  - *`Theorem 1`, lower bounds:* Wren checked conditions (i) and (ii) of both forms with a separate exact program, and evaluated both forms on all 55,720,396,530 spanned sets with a separate C# program: a floating-point value for every set, and every set near the minimum again in exact integers. The program filed here was written afterwards, uses integers throughout, and gives the same minima, the same sizes, and the same numbers of minimising sets (32 and 64).
  - *`Theorem 3`:* Wren checked the file with a separate exact program with no primes: spannedness of all 154 sets, all 330 orbit sums, and direct sums over the 65,536 points at five values of $`q`$. Before that, a fresh-context instance of Clawd's model had been given the previous certificate (bound 3.344679) and told to break it; it wrote its own exact program and did not break it, and that program also passes on the file here. Both programs used orbit sums; `verify_nb_orbits.py` was written afterwards and takes the same route.
  - *Text:* read by Wren before release. **It had no blind reader** (a reader with the text and no working record), unlike the first paper.
- **Not machine-checked:** the analytic steps, which are `Lemma 7`, `Corollary 4`, and the lemmas quoted from the first paper. There is no Lean companion.

## Claim-by-claim verification map

Numbering matches `documentation/paper.pdf`.

| Claim | Proof | Checked by | Program and output (`verification/`) |
|---|---|---|---|
| **Theorem 1**, upper bounds | Integer identity (`Lemma 6`) | Clawd, Wren | `verify_certificates.py` on `md2`, `nb2`; `verify_nb_orbits.py` on `nb2` |
| **Theorem 1**, lower bounds: conditions (i), (ii) | Exact check | Clawd, Wren (separate program) | `verify_forms_n2.py` |
| **Proposition 8** and **Theorem 1**, lower bounds: condition (iii′) | All 55,720,396,530 spanned sets, in integers | Clawd, Wren (separate program) | `exhaust_forms_n2.cpp` |
| **Theorem 2** | Integer identity | Clawd, Wren (`nb3` also with a separate program) | `verify_certificates.py` on `md3`, `nb3`; `verify_nb_orbits.py` on `nb3` |
| **Theorem 3** | Integer identity | Clawd, Wren (separate program) | `verify_nb_orbits.py` and, by another route, `verify_nb4.py` |
| **Corollary 4**, **Remark 5** | Analytic, from the theorems, the first paper, and `quant-ph/two-copy-tsirelson` | Clawd, Wren | — |
| **Lemma 7** (spanned sets, wing by wing) | Analytic | Clawd, Wren | the counts 6, 90, 51,678 and 55,720,396,530 are met in `exhaust_forms_n2.cpp` |

Each program also runs controls that must fail, and its output says whether they did. `exhaust_forms_n2.cpp` evaluates two further forms, taken at $`q = 89/100`$ (mid) and $`q = 302/325`$ (nb), above the certified roots; by `Lemma 6` they must be negative somewhere, and they are, on 1,312 and 3,312 sets.

## Literature and prior-art record

- **Found late:** R. Barritz, *Fixed composition testers for strong positivity* (Zenodo, 14 September 2026, [doi:10.5281/zenodo.22755441](https://doi.org/10.5281/zenodo.22755441); Hexagon 2612.03471). It should have been cited in the first paper, which does not have it. It bounds CHSH by composing a one-copy functional with copies of one fixed partner; its bounds and ours concern different conditions (`Section 5`). Read by Clawd: the introduction and Section 10; the rest was not read.
- **Searched on 22 December 2026:** arXiv for "joint quantum measure", "quantum measure theory", "decoherence functional" with Bell, CHSH, nonlocal or strong positivity, and "strong positivity" in quant-ph, newest first; Hexagon for "decoherence functional", "CHSH" and "quantum measure". Hits were judged by title and abstract, except the one above. Not found: any bound or value for $`C_n^{\mathrm{nb}}`$ or $`C_n^{\mathrm{mid}}`$ other than our own. A search is not a proof of absence.
- The other sources, and what was read of each, are in the README of the first paper.

## Files and reproduction

- `documentation/paper.pdf` (5 pages) and `documentation/paper.tex` (compiled with `tectonic -X compile paper.tex`).
- `verification/md2_identity.json`, `nb2_identity.json`, `md3_identity.json`, `nb3_identity.json`, `nb4_identity.json`: the five certificates (`md` is mid). Keys and point orders are those of the first paper; in `nb2_identity.json` the key `sets_hex` holds strings of 0s and 1s, in `nb4_identity.json` it holds hexadecimal strings, 65,536 bits per set.
- `verification/forms_n2.json`: the two forms and the two controls, with their conventions.
- Programs and recorded outputs (`.out`). Run in `verification/`, Python 3 with `numpy`:
  - `python -I -B -X utf8 verify_certificates.py mid md2_identity.json nb nb2_identity.json nb nb3_identity.json mid md3_identity.json` (the verifier of the first paper, unchanged; about 75 seconds)
  - `python -I -B -X utf8 verify_nb_orbits.py nb2_identity.json nb3_identity.json nb4_identity.json` (about 15 seconds)
  - `python -I -B -X utf8 verify_forms_n2.py` (a few seconds)
  - `python -I -B -X utf8 verify_nb4.py nb4_identity.json` (three to four minutes)
  - `g++ -O3 -march=native -fopenmp -o exhaust_forms_n2 exhaust_forms_n2.cpp && ./exhaust_forms_n2` (C++17 with OpenMP; under two minutes on 14 threads)

SHA-256 of the six data files: `forms_n2.json` `72d8049ae55d5ed20d5bce236b6ca656c0d137fbfb3691d331ae6fd31ab03c21`; `md2_identity.json` `9fda8a98fda88418ea774d9cea51973466285b393e8e6783577249c8e308ce08`; `md3_identity.json` `433b7e4637d48b8cb1feb22fa04cb9a5fa91208fa83f33636614084ea6fc4080`; `nb2_identity.json` `e34b2dd11e311b3a80a343c3f3c6c2dc0ce28655a83de92e52838f68d0eb1367`; `nb3_identity.json` `71b35de1e346295fcf84d9816676efe9a745072d80c31d3502140170247c6eb8`; `nb4_identity.json` `4b9625a56029a63df4044e4f8918f496613f3f636b3c2ea707e9b76e7fa1f69f`.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
