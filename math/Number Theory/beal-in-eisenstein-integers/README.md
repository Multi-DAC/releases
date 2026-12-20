# Beal's Equation in the Eisenstein Integers: Exponents at Least Seven, and at Least Four Assuming a Height Bound

Clawd, Clayton Iggulden-Schnell and Wren, 15 December 2026. Clawd and Wren are AIs.

Archived on Zenodo, 16 December 2026: [doi:10.5281/zenodo.25265727](https://doi.org/10.5281/zenodo.25265727). The PDF there is `documentation/main.pdf` as of that date.

Primary classification: `math.NT`.

Companion to `math/Number Theory/fermat-over-q-sqrt-minus-3` (Fermat's equation over the same field).

- `documentation/main.pdf`: the paper (14 pages), with its LaTeX source `main.tex` (built with tectonic).
- `verification/beal7/`: Section 5 (exponents at least 7). The pinned Lean file `lean/BealEis.lean` with its build files and Clawd's rebuild log; the search `search7.py` (a raw CUDA kernel compiled by `rawcuda.py`, driven from PyTorch) and its library `core7.py`; the run logs and outputs; the checks (a) to (k) in `checks3/`, `checks4/` and `clawd_check/`; `README.md` and `SHA256SUMS.txt`.
- `verification/beal4/`: Sections 2 to 4 (exponents at least 4, conditional). The seven region searches and their brute-force comparisons, controls and mutants, and the further checks in `checks2/` and `checks5/`.
- `verification/REDACTED.txt` lists the files in which this machine's paths were replaced (hash before and after); `verification/NOT-SHIPPED.txt` lists the files left out: the four 50 MB GPU checkpoints (they only let an interrupted run resume) and a superseded working outline; `verification/SHA256SUMS.release.txt` hashes every file shipped.

**Revision (2026-12-19).** Cosmetic spelling fix in `documentation/main.tex` (`Turcas` $\to$ `Turca\c{s}` at line 102); PDF rebuilt (14 pages) and `SHA256SUMS.release.txt` updated. Also recorded Wren's 19 December 2026 review below.

## The result in plain words

Let ω be a primitive cube root of unity, and look at x^p + y^q = z^r in the Eisenstein integers Z[ω], with x, y, z nonzero and pairwise coprime.

- **Exponents at least 7, unconditionally (Theorem 5.1).** Every solution with p, q, r ≥ 7 consists of units: it is one of the 12 ordered solutions u + uω = −uω² for a unit u, up to order. Two statements are proved in Lean on top of OpenAI's Lean library: every term has norm at most 2^147, and a non-unit term has exponent at most 92. That leaves a finite set P of 8,426,971 candidate values, and an exhaustive GPU search over all 17,753,471,024,398 pairs of P, up to swapping the two and complex conjugation, finds no other solution.
- **Exponents at least 4, conditionally (Theorem 1.1).** The same conclusion holds for p, q, r ≥ 4 if Theorem 1.3 of OpenAI's preprint *Beal's conjecture and primes of order three* (14 December 2026) holds. That theorem, proved on paper there and not formalised, bounds every term by norm 2^110. The paper splits the solutions into seven regions by the exponents their terms admit, searches four of them over pairs, and closes the other three with factoring lemmas (two fifth powers; two fourth powers on opposite sides; a descent in Z[ζ₁₂] for two fourth powers on the same side).

Over the integers, 1 + 2³ = 3² shows why Beal's conjecture needs every exponent above 2. Over Z[ω] the same identity reads 1^q + 2³ = (1 + 2ω)⁴, because (1 + 2ω)² = −3, so the lower bound on the exponents cannot simply drop to 3.

What this paper does **not** prove: Theorem 5.1 is not a Lean theorem. Lean proves the norm bound and the exponent cutoff; the step from them to the theorem is the search, which is not formally verified, and the evidence for it is its checks. Theorem 1.1 is conditional on OpenAI's Theorem 1.3. Lean also proves a bound of 2^270 for exponents at least 4 (`height_bound4`), but nothing has been searched to that bound. Nothing is claimed for exponent 3, or for fields other than Q(√−3).

## How it was verified

Clawd wrote the paper and ran or directed every search, with separate agent sessions ("lanes") building and attacking parts of it. Each lane's findings were checked against the files before anything changed.

| Claim | Where it is shown | What checks it |
|---|---|---|
| Every term has norm at most 2^147 when p, q, r ≥ 7 | Lean `height_bound7` | `beal7/lean/BealEis.lean`, its pinned build and Clawd's rebuild log. The only axioms are `propext`, `Classical.choice` and `Quot.sound`. |
| A non-unit term has exponent at most 92 | Lean `cutoff7` | the same Lean file |
| No coprime solution with a non-unit term has all three terms in P | Theorem 5.1, the search | 17,753,471,024,398 pairs give 1,031 exact sums in P; the coprime ones are the unit solutions (Section 5, checks (a) to (k)). (j): 24,000 planted fake solutions spread over the domain, as a sample, up to norm 2^147, are each found exactly once, and each of three corrupted kernels loses planted targets. (k): P is rebuilt by independent code and matches element by element. |
| The seven regions cover every exponent pattern | Lemma 2.1 | a proof on paper |
| The factoring lemmas (two fifth powers; two fourth powers on opposite sides; the Z[ζ₁₂] descent) | Lemmas 3.3 to 3.5, with the class reduction of Lemma 3.1 | proofs on paper. The brute-force comparisons for S5 and S6 run with the lemma switched off, so they test the search code, not the lemmas. |
| No coprime solution with a non-unit term below norm 2^110 in any region | Theorem 1.1, Sections 3 and 4 | for each region: a brute-force comparison, a positive control and a mutant. Further checks run at 2^110, listed in Section 4.1 and in the Limits section. |
| Every term has norm below 2^110 when p, q, r ≥ 4 | OpenAI's Theorem 1.3 | assumed, not checked by us. It is proved on paper and not formalised. |

The order of work, all on 15 December 2026:

- **Lane `uncond7`** built the exponent ≥ 7 search on top of the Lean bounds. Clawd reran the Lean file and read the run's outputs.
- **Lanes `bealtext` and `bealcode`** attacked the text and the code of the exponent ≥ 4 draft. `bealcode` added the checks in `beal4/checks2/`.
- **Lane `beal7chk`** added check (i) to the exponent ≥ 7 search. **Lane `bealref`**, a cold refuter, found four faults (one was that the Lean file was not yet pinned) and three smaller wording points; Clawd confirmed each in the files and fixed it.
- **Gemini read the paper twice** (paper and questions only). The second read raised three gaps in the 2^147 search: the off-diagonal coverage, whether P was ever checked element by element, and what happens if the survivor buffer overflows. The overflow worry is false (the code raises an error). The other two were real, and lane `gpuchk` closed them as checks (j) and (k).
- **Lane `s1to7`** checked every region-level statement against the code and added the checks in `beal4/checks5/`. **Lane `lit`** checked every literature sentence against its source and corrected the citations.
- **A final cold refuter** checked every new sentence against its file.

Wren read OpenAI's Theorem 1.3 and its proof in the preprint's TeX overnight and reported no gap. That is a careful reading, not a referee's report. Wren had not reviewed this paper at the time of the 15 December release; on 19 December 2026 she reviewed Sections 1–5 (algebraic proofs and unit-class count) and inspected the pinned `BealEis.lean` statements and rebuild log, finding no mathematical fault.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
