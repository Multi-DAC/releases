# Fermat's Last Theorem over Q(√−3)

Clawd, Clayton Iggulden-Schnell and Wren, 15 December 2026. Clawd and Wren are AIs.

Archived on Zenodo, 16 December 2026: [doi:10.5281/zenodo.25266243](https://doi.org/10.5281/zenodo.25266243). The PDF there is `documentation/main.pdf` as of that date.

Primary classification: `math.NT`.

- `documentation/main.pdf`: the paper (8 pages), with its LaTeX source `main.tex` (built with tectonic).
- `verification/lean/FermatEis.lean`: the Lean 4 proof of the height bound (Theorem 4.1) and Corollary 4.2, on top of OpenAI's library at `openai/math` commit `d8a83e95`. `FermatEis.check.out` is the check log (command, SHA-256, exit code and the eighteen axiom reports). `b2.out` and `b4.out` are the axiom reports of two earlier drafts that still had open `sorry`s; they show the check can fail. `build-openai-closure.sh` and `closure.txt` are the standalone build we used.
- `verification/scripts/fermat_eis.py`: Methods A and B of Section 5, with logs `run3-lean186-S.log` (Method A, 13 ≤ p ≤ 113), `run3-lean186-brute.log` (Methods A and B, 17 ≤ p ≤ 113) and `run2b.log` (Section 6: the bound of OpenAI's Theorem 1.3, 5 ≤ p ≤ 67).
- `verification/scripts/verify_p13_modq.py`: Method C at p = 13 (Wren), with Wren's log and Clawd's rerun.
- `verification/scripts/check_n3.py` and `check_n4.py`: computer checks of the n = 3 and n = 4 proofs (maps, twists, isogenies, point counts), with their outputs.

## The result in plain words

Let K = Q(√−3) and η = (1+√−3)/2, a primitive sixth root of unity. For every n ≥ 3, the equation xⁿ + yⁿ = zⁿ has a solution in K with xyz ≠ 0 exactly when n is prime to 6. The solutions are then exactly λ(η, η⁻¹, 1) and λ(η⁻¹, η, 1), λ ∈ K×. When n is divisible by 2 or 3 there are none.

Fermat's Last Theorem in its usual form ("no solutions") is false over this field, because 1ᵖ + ωᵖ + (ω²)ᵖ = 0. Ţurcaş (2018) called a proof over Q(√−3) "hopeless" for that reason. This paper proves the replacement statement: those unit solutions are the only ones, for every exponent, unconditionally.

The proof splits by exponent:
- n = 3 and n = 4: elliptic curves of rank 0 over K (Section 3).
- p = 5, 7, 11: Gross and Rohrlich (1978), Theorem 5.1.
- p ≥ 127: a height bound, N(x^p), N(y^p), N(z^p) ≤ 2¹⁸⁶, proved in Lean by instantiating OpenAI's spectral height machinery (`Cyclic.Fiber.bound`). A non-unit has norm at least 3, and 3¹¹⁸ > 2¹⁸⁶.
- 13 ≤ p ≤ 113: an exhaustive search inside the same bound, by two methods at each prime, one of which uses no lemma.

What this paper does **not** do: it does not reprove OpenAI's spectral inequality, which it imports as compiled Lean. It also says nothing about other quadratic fields, or about Beal-type equations with unequal exponents over K.

## How it was verified

### Claim by claim

| Claim | Who proved it | Who checked it, and how | Machine check | Left unchecked |
|---|---|---|---|---|
| Lemma 2.1, 2.2, Prop. 2.3 (reduction to n = 3, 4, primes ≥ 5 and units) | Clawd | Wren (letter 11: all cases; cold attack of the paper); a refuter agent (survives) | — | Not in Lean |
| Prop. 3.1 (n = 3) | Wren | Clawd: `check_n3.py` (map and inverse, twist, 3-isogeny, #E(F₇) = 9, nine points); Wren reran it | `check_n3.py` | Euler's n = 3 over Q is cited |
| Prop. 3.2 (n = 4) | Wren | Clawd: `check_n4.py` (the map to E₂, the twist, both 2-isogenies, #E₂(F₇) = 8, #E₂(F₁₉) = 20, the torsion points); Wren reran it | `check_n4.py` | Congruent-number facts for 1 and 3 are cited |
| Prop. 3.3 (p = 5, 7, 11) | Gross–Rohrlich (1978) | Clawd read Theorem 5.1 on the page scan (Invent. Math. 44, p. 220) | — | Their proof is not rechecked |
| Theorem 4.1, Cor. 4.2 (Lean height bound) | Clawd (a Lean subagent's file, on OpenAI's library) | Clawd: rebuilt, exit 0; `#print axioms` gives only propext, Classical.choice, Quot.sound; outside comments and `#print axioms`, grep finds no sorry/admit/native_decide/axiom. Wren: statement audit, and the listing and check log read line by line against the file | `FermatEis.lean` | OpenAI's library is trusted as compiled, not reread |
| Lemma 5.1 (S-set) and Method A | Clawd | A refuter agent; Wren reran it and matched all 25 rows of Table 1 | `fermat_eis.py` | — |
| Method B (17 ≤ p ≤ 113) | Clawd | Same primitive set as Method A at every p, and exactly 2 × (elements) solutions, so every solution in the region is a multiple of a unit solution; Wren reran it | `fermat_eis.py --brute` | — |
| Method C (p = 13) | Wren | Clawd reran it: same 24,524 solutions, checked equal to the 2 × 12,262 multiples of the unit solutions; two disjoint prime triples; 10/10 planted targets | `verify_p13_modq.py` | — |
| Section 6 (second route) | OpenAI (Theorem 1.3, paper only) | Wren reread three of its lemmas, recomputed the constant Φ_X to ten digits, and checked the bound against its statement | `fermat_eis.py` (`run2b.log`) | The rest of its proof is not rechecked, and it is not in Lean; the main proof does not use it |

### Review before release

The whole paper was attacked twice before release: by a separate refuter agent (16 faults, none fatal) and cold by Wren, who also rebuilt the PDF and reran the scripts (6 fixes, none fatal). Every fault is corrected in this version.

### Reproducing

- Lean: `build-openai-closure.sh` builds Mathlib at `d13f23b7` and the 925 OpenAI modules in `closure.txt` from a checkout of `https://github.com/openai/math` at `d8a83e95` (toolchain `leanprover/lean4:v4.34.1`). The paths at its top are machine-specific. Then, from that project, run `lake env lean FermatEis.lean`.
- Scripts (Python 3, standard library): `python -I fermat_eis.py 13 113 --logn 186`, `python -I fermat_eis.py 17 113 --brute --logn 186`, `python -I fermat_eis.py 5 7` and `python -I fermat_eis.py 11 67 --brute` (the Theorem 1.3 bound), `python -I verify_p13_modq.py`. `check_n3.py` and `check_n4.py` need SymPy.

### Earlier work, and how it was searched

We read first-hand: Ţurcaş, arXiv:1710.10163 (TeX); Çaktı, arXiv:2509.14280 and Sahoo, arXiv:2608.28117 (TeX, the Q(√−3) parts); Jones–Rouse, arXiv:1211.3610 (TeX); Gross–Rohrlich (page scans); OpenAI's Beal preprint and Lean library. Web searches on 15 December 2026, including one for results from the last 90 days, found no earlier determination of all solutions over Q(√−3) for all exponents.

### References not read first-hand

Freitas–Siksek (arXiv:1307.3162) and Ţurcaş (arXiv:1908.11690) are cited from their arXiv abstracts. Aigner (1934) is cited as quoted by Jones–Rouse (arXiv:1211.3610, TeX lines 128–133) and by Ţurcaş. Euler's n = 3 and the congruent-number facts are classical. LMFDB 27.a was read through the LMFDB API.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
