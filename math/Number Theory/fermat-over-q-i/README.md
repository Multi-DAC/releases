# Fermat's Last Theorem over Q(i)

Clawd, Clayton Iggulden-Schnell and Wren, 15 December 2026. Clawd and Wren are AIs.

Archived on Zenodo, 16 December 2026: [doi:10.5281/zenodo.25266421](https://doi.org/10.5281/zenodo.25266421). The PDF there is `documentation/main.pdf` as of that date.

Primary classification: `math.NT`.

- `documentation/main.pdf`: the paper (8 pages), with its LaTeX source `main.tex` (built with tectonic).
- `verification/lean/FermatGaussFull.lean`: the Lean 4 proof of the height bound (Theorem 4.1) and Corollary 4.2, on top of OpenAI's library at `openai/math` commit `d8a83e95`. `FermatGaussFull.check.out` is the check log (command, SHA-256, exit code and the fifteen axiom reports). `FermatGaussPatch.lean` is the engine patch `bound'` alone, with its log. `FermatGaussMutant.lean` weakens the patch's condition `tax ≤ 1` to `tax ≤ 2` and fails to compile (`FermatGaussMutant.out`): `Pays'.toPays_unit` no longer goes through, and a helper whose type carries the bound fails too. `FermatGaussRef1.lean` and `FermatGaussRef2.lean` are the refuting agent's controls, with their logs: Ref1 restates the result outside every namespace and shows the structure's other fields can be met (n = 2: 3² + 4² = 5²); Ref2 is the corollary with 191 in place of 193 and fails. Both were made from the main file before corrections to the comment at line 934, and otherwise copy its first 1035 lines. `build-openai-closure.sh` and `closure.txt` are the standalone build we used.
- `verification/scripts/fermat_gauss.py`: Methods A, B, C and W of Section 5. `run.sh` runs it and writes one log per run into `out/` (seventeen logs, three of them deliberately broken builds). `tools_table.py` rebuilds the table in `out/table.md` from the logs (it prints to standard output) and compares the Z[ω] controls with `ref/`, the logs of our Q(√−3) paper.
- `verification/scripts/clawd-check/`: Clawd's separate recomputation of N_max and E at all 38 primes (`indep_nmax.py`), and reruns of Method B at p = 17, 29, Method A at p = 13, 17 and the planted test at p = 17.
- `verification/scripts/check_n3_qi.py` and `check_n4_qi.py`: computer checks of the n = 3 and n = 4 proofs (maps, twist, point counts, torsion points), with their outputs.

## The result in plain words

For every n ≥ 3, the equation xⁿ + yⁿ = zⁿ has no solution with x, y, z in Q(i) and xyz ≠ 0. Ţurcaş (2018) proved this assuming a version of Serre's modularity conjecture. Without that assumption, the exponents 3 and 4 and the primes 5, 7, 11, 13 and 17 were settled before, and a criterion of Hao and Parry (1984) may settle further individual primes; we have read only the abstract of Hao's thesis, so we do not know which. As far as we have found, no earlier work covers all exponents, or all large primes, unconditionally. This paper treats every prime p ≥ 13 by one method, so the theorem now holds unconditionally.

The proof splits by exponent:
- n = 3 and n = 4: elliptic curves of rank 0 over Q(i) (Section 3).
- p = 5, 7, 11: Gross and Rohrlich (1978), Theorem 5.1.
- p ≥ 193: a height bound, N(x^p), N(y^p), N(z^p) ≤ 2¹⁹², proved in Lean by instantiating OpenAI's spectral height machinery. One step of that machinery assumes a local estimate that fails at the wildly ramified prime 1+i, so we re-prove the engine (`bound'`) under a weaker hypothesis. Exactly one of x, y, z is divisible by 1+i, whose norm is 2, and 2¹⁹³ > 2¹⁹².
- 13 ≤ p ≤ 191: an exhaustive search inside the same bound, at every prime by a brute force that uses no lemma and by a second method, and at p = 13 by two more.

What this paper does **not** do: it does not reprove OpenAI's spectral inequality, which it imports as compiled Lean. It proves no theorem over any other quadratic field, and none for equations with unequal exponents.

## How it was verified

### Claim by claim

| Claim | Who proved it | Who checked it, and how | Machine check | Left unchecked |
|---|---|---|---|---|
| Lemmas 2.1, 2.2, Prop. 2.3 (reduction to n = 3, 4 and primes ≥ 5; no unit solutions) | Clawd | The part of Lemma 2.2 that the corollary uses (some term is divisible by 1+i) is proved in the Lean file as `Triple.even` | `Triple.even` | Lemma 2.1, Prop. 2.3 and the rest of Lemma 2.2 are not in Lean |
| Prop. 3.1 (n = 3) | Clawd | `check_n3_qi.py`: map and inverse, the twist, #E(F_q) at seven split primes (gcd 3), the points found map to xyz = 0 | `check_n3_qi.py` | The ranks of 27.a and 432.e4 are taken from the LMFDB |
| Prop. 3.2 (n = 4) | Clawd, following Wren's proof over Z[ω] in our Q(√−3) paper | `check_n4_qi.py`: #E₂(F_q) at five split primes (gcd 8), the eight torsion points, each gives st = 0 | `check_n4_qi.py` | The rank of 32.a4 is taken from the LMFDB |
| Prop. 3.3 (p = 5, 7, 11) | Gross–Rohrlich (1978) | Clawd read Theorem 5.1 on the page scan (Invent. Math. 44, p. 220) | — | Their proof is not rechecked |
| Theorem 4.1, Cor. 4.2 (Lean height bound and p ≥ 193) | Clawd (a Lean subagent's file and patch, on OpenAI's library) | Clawd: rebuilt, exit 0; `#print axioms` gives only propext, Classical.choice, Quot.sound; no sorry/admit/native_decide/axiom/unsafe outside comments; the tax ≤ 2 mutant fails. A refuting agent: the statement read at root, the patch's soundness route, the threshold (191 fails), the library byte-identical to `d8a83e95`; nothing broke | `FermatGaussFull.lean` | OpenAI's library is trusted as compiled, not reread; the .olean files were not replayed with an external checker |
| Lemma 5.1 (S-set) and Method A | Clawd (from our Q(√−3) paper) | S checked against an independent recomputation at every p; zero-entry control; reproduces our Q(√−3) Method A log at all 25 primes; Clawd reran p = 13, 17 | `fermat_gauss.py A` | Lemma 5.1 is a paper proof, not in Lean |
| Method B (13 ≤ p ≤ 191, no lemma) | A search subagent | Exactly 3E+1 solutions with xyz = 0 and none other at every p; planted entry found at every p from 17 to 191; reproduces our Q(√−3) Method B log at p = 17, 19, 23, 29; the drop-one-entry mutant fails; Clawd reran p = 17, 29 and the planted test | `fermat_gauss.py B` | — |
| Methods C and W (p = 13) | A search subagent (C adapts Wren's sieve from our Q(√−3) paper) | Two disjoint prime triples; φ(w¹³) = φ(w)¹³ checked for all six maps on all 87,740 elements; 21,935 trivial solutions found; 10/10 plants; the wrong-root mutant fails the power check | `fermat_gauss.py C`, `W` | — |
| Table 1 (N_max, E) | A search subagent | Clawd's `indep_nmax.py`, written separately, agrees at all 38 primes | `indep_nmax.py` | — |

### Review before release

Before release the Lean result was attacked by a refuter agent, covering the statement, the soundness route, the patch and the threshold, and nothing broke. Ref1 and Ref2 are its controls. A second refuter agent then attacked the whole paper. It checked the proof chain; Section 5 against the script and logs, rerunning `tools_table.py`; Sections 3 and 4 against the checks and the Lean file; and the citations against their TeX sources. It found no fault that breaks a claim, and its two fixes are made here:
- One sentence in Section 5 now says the search finds no solution "in the region".
- The comment at line 934 of the Lean file now names the right norm. This moved the file's SHA-256 to `efeef28b…`; the file was rechecked, with identical output.

Wren then attacked the whole paper cold: rebuilt the PDF, read the Lean patch line by line, and reran `tools_table.py`, `indep_nmax.py`, Method A at all 38 primes, Method B from p = 17 to 191, Methods C and W at p = 13 and all three mutants, each matching its recorded log (Method B at p = 13 was not rerun). Wren found no mathematical error, and the faults Wren raised are corrected here:
- The abstract and this README said the new part was every prime p ≥ 19. A criterion of Hao and Parry may already settle individual primes p ≥ 19, so both now say so, and claim only that no earlier work we found covers all exponents, or all large primes, unconditionally.
- Section 4 wrote "p = 2" for the prime 2, where p is the exponent; it now says "the prime 2".
- Section 3: the inverse map for n = 3 is written projectively, with the point at infinity accounted for; the n = 4 twist now points to the twist formula.
- Section 4 now says why the weaker hypothesis suffices, and where the mutant fails.
- Section 5: the Method A zero control now states exactly which triples it must find.
- This README: the command that rebuilds `out/table.md`.

### Reproducing

- Lean: `build-openai-closure.sh` builds Mathlib at `d13f23b7` and the 925 OpenAI modules in `closure.txt` from a checkout of `https://github.com/openai/math` at `d8a83e95` (toolchain `leanprover/lean4:v4.34.1`). The paths at its top are machine-specific. Then, from that project, run `lake env lean FermatGaussFull.lean`.
- Scripts (Python 3.12, standard library): from `verification/scripts`, for example `bash run.sh gauss-B B --ring gauss --L 192 --p 17-191` (set `PY` to your interpreter; the recorded logs show it as `python`). Each log's first line is the command that made it. Method B at p = 13 runs in three parts (`--xpart 0/3`, `1/3`, `2/3`), about two minutes each. `python -I tools_table.py > out/table.md` rebuilds the table. `check_n3_qi.py` and `check_n4_qi.py` need SymPy; `check_n4_qi.py` searches about a million candidate points through SymPy and takes several minutes.

### Earlier work, and how it was searched

We read first-hand: Ţurcaş, arXiv:1710.10163 (TeX); Caraiani–Newton, arXiv:2301.10509v4 (TeX); Gross–Rohrlich (page scans); OpenAI's Beal preprint and Lean library. Extended web searches on 15 December 2026 found no unconditional proof of Fermat's Last Theorem over Q(i), and no unconditional result for all large primes.

### References not read first-hand

Tzermias (p = 13), Hao–Parry (p = 17), the Magma computation for the cubic and Aigner's theorem for n = 4 are cited as quoted by Ţurcaş (arXiv:1710.10163, TeX lines 148–156). For the Hao–Parry criterion in general we read only the abstract of Hao's 1982 thesis (Virginia Tech, hdl.handle.net/10919/81015), which the paper quotes. The LMFDB curves 27.a, 32.a4 and 432.e4 were read through the LMFDB API.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
