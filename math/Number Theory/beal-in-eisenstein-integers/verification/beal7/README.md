# beal7: x^p + y^q = z^r over Z[w], all exponents >= 7, closed by an exhaustive GPU search (2026-12-15, lane uncond7)

## What is claimed

**Claim.** Let w = e^{2 pi i/3}. If x, y, z in Z[w] are nonzero and pairwise coprime, p, q, r >= 7 and
x^p + y^q = z^r, then x^p, y^q, z^r are units. The triple (x^p, y^q, z^r) is one of the 12 ordered unit relations
u1 + u2 = u3 (for example 1 + w = -w^2), and so x, y and z are units.

The claim depends on two things only:
1. The Lean theorems in `clawd-scratch/openai-math-1215/build-beal/BealEis.lean`. The lane that proved them reports them
   compiled with axioms [propext, Classical.choice, Quot.sound]; this lane did not recompile them.
   - `BTripleM.height_bound7 (S : BTripleM 7) : (S.x ^ S.p).norm ≤ 2 ^ 147 ∧ (S.y ^ S.q).norm ≤ 2 ^ 147 ∧ (S.z ^ S.r).norm ≤ 2 ^ 147`
   - `BTripleM.cutoff7 (S : BTripleM 7) : (¬ IsUnit S.x → S.p < 93) ∧ (¬ IsUnit S.y → S.q < 93) ∧ (¬ IsUnit S.z → S.r < 93)`
   - `BTripleM m` (l.589): p, q, r ≥ m; x, y, z ≠ 0; `IsCoprime x y`, `IsCoprime y z`, `IsCoprime x z`; `x ^ p + y ^ q = z ^ r`.
2. The correctness of this search code and of the hardware it ran on. The controls below are the evidence for that.

**Reduction.** Each term of such a solution is either a unit or a^k with a a non-unit, 7 <= k <= 92 and
N(a)^k <= 2^147. Every unit is u^7, because u^6 = 1. So (X, Y, Z) = (x^p, y^q, z^r) lies in P^3, where

  P = {6 units} ∪ {a^k : a non-unit, 7 <= k <= 92, N(a)^k <= 2^147},

with X + Y = Z and gcd(X, Y) = 1. The search finds every (X, Y, Z) in P^3 with X + Y = Z. The only ones with
gcd(X, Y) = 1 are the 12 ordered unit relations.

## Results (final code, `run_N147_final.*`; also `run_N147.*` and `run_N147_h1.*`, see below)

| quantity | value |
|---|---|
| \|P\| (distinct values) | 8,426,971 = 6 units + 7,607,742 seventh powers + 819,252 values with m >= 8 - 29 overlaps |
| Pos / Zero / Neg (sign of the w-coefficient) | 4,210,887 / 5,197 / 4,210,887 |
| pairs in the enumeration domain | 17,753,471,024,398 (= \|P\|^2 / 3.99999753) |
| GPU loop | 251.7 s, 7.05e10 pairs/s (RTX 5080); the earlier runs took 250.5 s and 250.9 s; all 17,753,471,024,398 pairs done |
| bitmap survivors / exact hits | 33,829 / 1,031 |
| primitive hits | 4 (all-unit); orbit-expanded these are the 12 ordered unit relations |
| PRIMITIVE HITS WITH A NON-UNIT TERM | **0** |
| family pairs (X, zX), counted in-kernel | PP 1,274,720; PN 2,552,782; PZ 3,328; ZZ 0: each equals the exact expected count |
| ordered solutions in P^3 | 3,240 (orbits of the 1,031 hits) + 15,316,658 (family) - 12 (unit relations, in both) = 15,319,886 |

The 1,031 hits are all re-verified by independent code (`verify7_N147.txt`). Apart from the 4 unit relations, every hit
is non-primitive. `analyze_N147.txt` groups them by the reduced triple (X/g, Y/g, Z/g), g = gcd(X, Y):
- 917 of the 1,031 reduce to relations among elements of norm <= 4, for example 2^7 + 2^7 = 2^8 → 1 + 1 = 2.
- The other 114 reduce to larger coprime relations, which the common factor g turns into powers. Examples:
  - 1 + 8 = 9, as (-12-24w)^12 + (-72-72w)^9 = (-72-144w)^8;
  - 1 + (-27-54w) = -26-54w.

**The family** (exact, never output pair by pair): for z in {w, w^2}, 1 + z = -z^2 is a unit, so X + zX = -z^2 X is a
solution whenever X, zX and -z^2 X all lie in P (for m coprime to 6, every u·a^m lies in P_m). That gives 15,316,658
ordered solutions. A family solution is primitive only when X is a unit. Family pairs with a non-unit X are skipped by
an exact index test in the kernel and counted. Unit rows are never skipped, so the unit relations have to come out of
the kernel as ordinary hits.

## Method

- `core7.py` builds P exactly. Exponent reduction: a^k with m | k is (a^(k/m))^m, with the same norm and a non-unit
  base. The minimal divisibility cover of [7, 92] is M = {7..13, 15, 17, 19, 23, 25, 29, 31, 37, 41, 43, 47, 53, 59, 61,
  67, 71, 73, 79, 83, 89} (27 members). The check that every k in [7, 92] is covered is in `exponents_check.txt`.
  KMAX = 92 because 3^92 <= 2^147 < 3^93 and N(a) >= 3 for every non-unit. Values are Python ints (coordinates up to
  ~2^74) and are deduplicated exactly with a dict.
- `search7.py` + `rawcuda.py`: a fused CUDA kernel (CUDA C compiled with the NVRTC bundled in torch and launched
  through the driver API). For each pair it computes four additive hashes h_k(A + Bw) = (A + B R_k) mod Q_k
  (Q_1 < 2^28, so its bitmap stays in L2; Q_2..Q_4 < 2^31). Since h_k(X + Y) = h_k(X) + h_k(Y) mod Q_k, a pair
  survives only if all four sums are set in the bitmaps of h_k(P). The filter has no false negatives. Every survivor
  is checked exactly on the CPU (X + Y in the exact dict of P).
- **Symmetries** (each preserves "X + Y = Z with X, Y, Z in P"):
  - Swap: X + Y = Y + X.
  - Conjugation: P is closed under conj, checked exactly (conj(a^k) = conj(a)^k with the same norm; units are closed),
    and conj maps the solution (X, Y, Z) to (X̄, Ȳ, Z̄).

  Split P into Pos (B > 0), Zero (B = 0) and Neg (B < 0) = conj(Pos). The domain is:
  - PP: Pos[i] + Pos[j], i <= j
  - PN: Pos[i] + conj(Pos[j]), i <= j
  - PZ: Pos × Zero
  - ZZ: Zero[i] + Zero[j], i <= j

  Every ordered pair in P^2 has an image in this domain under {id, swap, conj, swap∘conj}:
  - Neg+Neg → PP by conj.
  - Neg+Pos → Pos+Neg by swap.
  - (Pos[i], conj Pos[j]) and (Pos[j], conj Pos[i]) are images of each other under swap∘conj, so i <= j suffices.
  - Neg+Zero and Zero+Neg reach PZ through conj and swap.

  The domain has |P|^2/4 pairs.

## Controls (each one can fail; the failure it would show is stated)

| control | result | what failure would look like |
|---|---|---|
| (a) unit relations | the kernel found all 12 ordered u1 + u2 = u3, equal to the 36-pair brute force (`run_N147_final.log`, `verify7_N147.txt`) | fewer than 12, or a different list; the `dropunits` mutant shows **0 vs 12: FAIL** |
| (b) planted non-coprime | 2^7 + 2^7 = 2^8 and (2w)^7 + (2w)^7 = (2w^2)^8 reported before the coprimality filter, at 2^40, 2^70, 2^80 and 2^147 | False; the `drop8` mutant shows both False at 2^70 and at 1% of 2^147 |
| (c) mutants | `drop8` (the 8th powers removed from the Z-side bitmaps): (b) lost, brute-force comparison DIFFERENT; `dropunits`: (a) FAIL, DIFFERENT; `skipchunk` (one PP row chunk skipped): family count 648 vs 663 MISMATCH, DIFFERENT (`controls_c.txt`, `controls_c_N147.txt`) | a mutant that still passed would mean the control is blind |
| (d) CPU brute force | `brute7.py` shares no code with the search. It uses no exponent reduction (all k from 7 to kmax), regular-representation multiplication, all ordered pairs and exact set lookup. At 2^40, 2^70 and 2^80 it gives the IDENTICAL P (412, 5,622, 14,013) and the IDENTICAL ordered solution set (903, 9,538, 23,197) to search7, with family exclusion on and off (`controls_d.txt`, `controls_d_N80.txt`) | any element or solution only on one side |
| (e) \|P\| two ways | `count7.py`: divisor-sum lattice formula L(X) = 6 Σ χ(d) floor(X/d) gives 7,607,742 seventh powers; an exact independent set of the m >= 8 values (819,252) minus 29 overlaps with the 7th powers gives \|P\| = 8,426,971 = core7's dict. The per-m base counts (27 rows) also equal core7's enumeration (diffed) | any difference |
| coverage | in-kernel family counts equal the exact expected counts for every kind (4,830,830 pairs spread over all rows) | a skipped tile or row lowers the count (`skipchunk`) |
| hash independence | a second full run with an unrelated hash family (`--hashset 1`, `run_N147_h1.*`) gives the identical 1,031-hit set (by kind, i, j) and the same family counts; survivors 34,181 vs 33,829 (`compare_hashsets_N147.txt`) | a different hit set would mean a hash-dependent loss |
| second exact check | `verify7.py` (no shared code) recomputes every representation, the bounds, X + Y = Z and the gcd, using its own Fraction-rounding Euclid, and agrees on all 1,031 hits; it rejects three tampered hits (`verify7_tamper.txt`) | a hit misclassified or wrongly accepted |

## Files

`rawcuda.py` (NVRTC/driver launcher), `core7.py` (exact P), `search7.py` (GPU search), `brute7.py` (independent
brute force), `compare7.py`, `count7.py`, `verify7.py`, `analyze7.py`, `tamper7.py`; `SHA256SUMS.txt`.
Results: `run_N147_final.json` (all hits with representations and classification, family counts, unit relations,
planted flags), `run_N147_final.log` (detach_run log with START/DONE). Earlier runs: `run_N147.*` (14:19, code
before the `--hashset` option was added; same Q and R as printed in its log; identical results) and `run_N147_h1.*`
(second hash family). Controls: `ctl_N*`, `mut_N*`, `brute_N*`, `controls_*.txt`, `count7_N147.txt`,
`exponents_check.txt`, `time_N147_f001.*` (1% timing run: projected 270 s, measured 250.5 s).

Reproduce: `python -I search7.py --logn 147 --out NAME` (about 6 min: 17 s to build P, 18 s for the hashes, 24 s for the
family arrays, 250 s on the GPU), then `python -I verify7.py NAME.json`.
