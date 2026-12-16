# Checks at full scale (lane bealcode, 2026-12-15 14:26-15:41), answering Gemini Q1, Q5 items 4-7, Q6

Everything here runs from `beal4/checks2/` with `python -I`. No file in
`beal4/` was modified. The check scripts import beal4's modules and call their functions. Mutants are made by
rewriting one line of a function's source in memory (`inspect.getsource` → `str.replace` → `exec` into the module's
namespace); the line replaced is quoted under each mutant. Full outputs: `prim_runs.log`, `gpu_ctl45_*.log`,
`gpu_ctl_r2_*.log`, `s56_*_out.txt`. S5/S6 (item 4) are covered in `CHECKS2_S56.md`, written by a fork of this lane;
its summary is folded in under §4.

## 1. Shared primitives at N close to 2^110, against independent big-integer code (Gemini Q6.1, Q6.4)

**What it tests.** `prim_highnorm.py` checks the primitives of `gpu_pairs`, `beal_eis`, `beal_one_small`, `beal_55`,
`beal_44m` and `beal_44p` against code written in the same file, not copied from them. The independent code:
multiplication by the 2×2 matrix of a + bω, powering by repeated multiplication, integer e-th roots by bisection,
N(gcd(a,b)) taken as the gcd of the 2×2 minors of the columns a, aω, b, bω (the index of the ideal (a,b) in Z²), and
residues computed in Python ints. The parts:

- [0] Every (q, r) in every prime list the scripts use (23 lists, 208 pairs, including beal_55's list for each K):
  q is prime, q ≡ 1 (mod 3), r² + r + 1 ≡ 0. Every residue table (196 tables) equals {x^e mod q : x ∈ F_q}, and 0 is
  in every table.
- [1] `gpu_pairs.residues` (both prime lists, power 1 and power 5) and `beal_one_small`'s residues: 1,200 elements
  with N in (X − X/2^20, X], X = 2^110 − 1, plus the rational extremes (±⌊√X⌋, 0) and (0, ±⌊√X⌋). The largest
  |coordinate| is 2^55.21.
- [2] `exact_root` in every script that has one, for the exponents that script actually passes it (grep
  `exact_root(`): gpu_pairs {4,5,6}, beal_one_small {4,5,6}, beal_44m its class list, beal_55 and beal_44p 2..69
  (their `perfect_exponents`). For each e, x is drawn with N(x) in [X_e/2, X_e], where X_e is the largest N(x) with
  N(x)^e < 2^110. Also included: every element of the largest attained norm ≤ X_e (the edge, item 6), the rational
  and branch-cut cases ±m, mi, m(1+ω), and the units. Every true power x^e must be recovered (y with y^e = v,
  checked by independent powering). Near misses v + 1, v + ω, v − 1, v + 1 + ω must be rejected; this counts only
  near misses whose norm is not a perfect e-th power, since those are provably not e-th powers.
- [2b] `gpu_pairs.max_norm(e, 110)` equals ⌊(2^110−1)^{1/e}⌋ for e = 4..69 (the build_P bound loop has the same
  text in beal_eis and beal_one_small). `beal_44m.int_root_exact` is exact at t^e and rejects t^e + 1 at the edge.
- [3] `egcd` in all six scripts: 600 pairs at N close to 2^110. One third are random pairs, one third have a planted
  common factor c with N(c) up to 2^60, one third are unit multiples. N(egcd) must equal the minors gcd, g must
  divide both terms, and the primitivity verdict (N(g) = 1) must agree.

**Command.** `prim_highnorm.py --n 60 --logn 110` (and `--logn 56` for comparison).

**Output (`prim_runs.log`):**
```
[0] prime lists: 23 lists, 208 (q, r) pairs: q prime, q = 1 mod 3, r^2 + r + 1 = 0 mod q
[0] residue tables: 196 tables equal {x^e mod q} (0 included)
[1] residues: 77648 residue values at N in (X - X/2^20, X], X = 2^110-1, max |coord| = 2^55.21, agree with Python-int (a + b r)^p mod q
[2] exact_root: 18012 true e-th powers (e = 2..69, N(x) in [X_e/2, X_e], ... incl. 648 edge elements of the largest attained norm, rational/branch-cut and unit cases) checked for recovery; 67745 near misses checked for rejection
[2b] gpu_pairs.max_norm(e, 110) = floor((2^110-1)^(1/e)) for e = 4..69; beal_44m.int_root_exact exact at the edge
[3] egcd: 3600 calls (6 modules x 600 pairs ...) at N close to 2^110: N(egcd) = gcd of minors, g divides both, primitivity verdict agrees
  failures [5] beal_44p.exact_root missed true power: e=2
FAILURES: 5
```
At `--logn 56` the same check gives `FAILURES: 0`.

**Finding: `beal_44p.exact_root` misses true squares near N = 2^110.** It checks the norm with
`r = round(n ** (1.0 / e))` and a ±1 window. For e = 2 and n near 2^110 the float square root can be off by more
than 1 (see §6). This is the same defect the refuter found and fixed in `beal_55.perfect_exponents` (its comment at
l.188). In beal_44p the e = 2 call that carries the search (l.232, `exact_root(alA, 2)`) has N(alA) = N(x)² < 2^55,
where the guess is safe; [2] at `--logn 56` passes. The call near 2^110 is `perfect_exponents(W)` (l.244, l.286).
That function only labels the exponents of primitive non-unit hits in the report, the full run found none, and
exponent 2 is not a Beal exponent anyway. So the defect does not affect the result. It should still be fixed the way
beal_55 was (`math.isqrt` for m = 2) before the paper says "every accepted root is checked".

**Mutants (each must make the 2^110 check fail; the 2^56 run shows whether the old range could see it):**

| mutant | line changed | at 2^110 | at 2^56 |
|---|---|---|---|
| `root_f32` | `n ** (1.0 / e)` → `float(np.float32(n)) ** (1.0 / e)` in gpu_pairs/beal_44p `exact_root`, same in `beal_44m.int_root_exact` | FAIL 193: gpu_pairs e=4 [1], beal_44m e=4 [1], beal_44p e=2 [95], e=3 [95], e=4 [1] | FAIL 79 (beal_44p e=2 only) |
| `gcd_wrap64` | `num = emul(x, (c - d, -d))` → each coordinate wrapped to signed 64 bits (int64 overflow), five modules (beal_eis's egcd has different text and is not mutated) | FAIL 3000: all five raise `RuntimeError('Euclid')` on all 600 pairs | **PASS (0 failures)** |
| `res_int32` | coordinates cast to int32 before `% q` in `gpu_pairs.residues` | FAIL: residue arrays wrong at all 28 (q, power) combinations in both lists | **PASS (0 failures)** |
| `res_r2` | the checker's copy of the second prime's r replaced by r + 1 | FAIL 23: [0] flags every corrupted (q, r) | FAIL 23 |

The `gcd_wrap64` and `res_int32` rows show what Gemini said: an int64 overflow in the gcd numerator, or int32
coordinates, would pass every check at N ≤ 2^56 and fails this one. The `root_f32` mutant is weak at e = 4 (one miss
each in about 120 draws). Near the top of a float32 binade its error, ≤ 2^{27.5}·2^{−27} ≈ 1.4, still falls inside
the ±1 window after rounding. A first run that drew N(x) only within 2^−20 of X_e did not detect it at e = 4 at all,
which is why [2] now draws N(x) from all of [X_e/2, X_e]. `res_r2` tests the checker's prime-list check, not the
search code. The search-code version of "corrupt a non-first prime" is §2.

**What a failure would have looked like:** a nonzero `FAILURES` line naming the module, e and the element (as in the
mutant rows).

## 2. Controls with β ≠ 0 and controls divisible by a split prime in use (Gemini Q6.3)

**What it tests.** `gpu_ctl45.py` (S7) and `gpu_ctl_r2.py` (S3) run `gpu_pairs.main()` unchanged at LOGN = 110,
with all of B (15,215,058 fifth-power bases for mode 45; the full P≥6 slice for r2), the script's own primes, tables,
combos and GPU loop. The only change is that `build_P` is wrapped to return the rows of the full sorted A list
within ±1500 (mode 45) or ±2000 (r2) of each control's W. Hits are recorded by wrapping `egcd`, which `main()` calls
exactly once per exact root found.

Planted controls. Each is a genuine, non-primitive solution in the script's sets, verified by an `assert` in the
script:

| id | region, combo | equation | N(W) | ω-bearing | divisible by a split prime in use |
|---|---|---|---|---|---|
| C0 | S7, sa = +1 | 2^21 + (−16)^5 = 32^4 (the script's own) | 2^42 | no | no |
| C1 | S7, sa = −1 | 16^6 + 64^4 = 32^5 (x^4 = v^5 − W) | 2^48 | no | no |
| C2 | S7, sa = −1 | (λ^5)^4 + (ωλ^2)^10 = (−ωλ^4)^5, N(λ) = 37, λ in the ideal (37, ω − r) the script uses | 37^20 = 2^104.2 | yes | yes, q = 37 (2nd prime) |
| C3 | S7, sa = +1 | ((1−ω)^9)^4 = ((1−ω)^5)^7 + ((−ω)^17 (1−ω)^7)^5 | 3^35 = 2^55.5 | yes | no (ramified 1−ω) |
| Cr2 | S3, (1,1), e = 5 | (λ^5)^6 + (ωλ^3)^10 = (−ωλ^6)^5, λ = 3 + ω, N(λ) = 7 | 7^30 = 2^84.2 | yes | no (7 is not in r2's list) |

C2 and Cr2 are the unit solution 1 + ω = −ω² multiplied by λ^20 or λ^30. C3 is 1 + (−ω) = 1 − ω multiplied by
(−ω)^84 (1−ω)^35.

**Commands and output:**
```
gpu_ctl45.py              (|A| slice = 6390 of 435081, |B| = 15215058, 40 s)
  C0 sa=+1 N(W)=2^42..  found True
  C1 sa=-1 N(W)=2^48..  found True
  C2 sa=-1 N(W)=2^104.. W=(-3128970608872449, -5536844913443249) u=(-5536844913443249, -2407874304570800): found True
  C3 sa=+1 N(W)=2^55..  found True
gpu_ctl45.py --mut zero37 (0 removed from the e = 4 table at q = 37: `if mutant and e == 4 and k == 0: t = ~t` → `if e == 4 and q == 37: t[0] = False`)
  C0 True, C1 True, C2 False, C3 True
gpu_ctl45.py --mut r61    (residues at the third prime q = 61 computed with r + 1: `(im % q) * r` → `(im % q) * (r + (q == 61))`)
  C0 True, C1 True, C2 False, C3 True
gpu_ctl_r2.py             Cr2 (N = 2^84) found True; rational 16^6 + 2^24 = 32^5 found True
gpu_ctl_r2.py --mut r181  (residues at the second prime q = 181 computed with r + 1)
  Cr2 found False; rational found True
```
**What this shows.** Both of Gemini's blind spots are real, and the new controls close them. The rational controls
C0, C1 and the r2 rational control survive a corrupted r at a non-first prime (61, 181) and a table with 0 removed at
a non-first prime (37). The ω-bearing controls C2 and Cr2 are lost under those corruptions. C3 survived `r61`: a
corrupted residue lands in the quartic-residue table with probability about 16/61, and C3's did. So one ω-bearing
control catches a given corruption only with probability about 3/4, which is why there are several. **What a failure
would have looked like:** `found False` for a control in the base run.

## 3. S7 arrangements (Gemini Q1, Q5.3)

`gpu_pairs.py` mode 45 searches x^4 = s·W + u with W ∈ P≥6, u = ±v^5 running over all fifth powers (v over all
elements with N(v)^5 < 2^110; (−v)^5 = −v^5), and combos (s, +1) for s = ±1 (`combos = [(1, 1), (-1, 1)]`, l.141).
In Gemini's notation (u ∈ P5, v ∈ P≥6, t ∈ P4):

- combo (1, 1): t = W + u. This covers t = u + v (`v^5 + W = x^4`) and also t = v − u (`x^4 + v^5 = W`, as
  x^4 = W + (−v)^5), because P5 is negation-closed.
- combo (−1, 1): t = u − W. This covers t = u − v (`x^4 + W = v^5`).

So the code runs {u + v, u − v}. That is the pair Gemini says is correct, and not the failing pair {u + v, v − u}.
Gemini's point stands against the paper's wording, which never says which two arrangements are run, but not against
the code. Controls: C0 and C3 exercise combo (1, 1); C1 and C2 exercise combo (−1, 1).
**Mutant `drop_m1`** (`combos = [(1, 1), (-1, 1)]` → `combos = [(1, 1)]`): C0 True, C1 **False**, C2 **False**,
C3 True. So the sa = −1 controls are lost without the (−1, 1) combo.

## 4. S5/S6 lemma path (Gemini Q5.1, Q6.2)

Full write-up, commands and outputs: `CHECKS2_S56.md`. Gemini is right that the existing comparisons bypass the
lemma generators. S5's `--allS` replaces every S_K by all elements (beal_44m l.149-153). S6's `--k1` runs only
K = 1, δ = 1, with j, m and a0 collapsed to 0 (beal_44p l.259, l.263-265). The fork's new checks, as it reports
them (I have not rerun them):

- **S5, C1.** `build_S` equals the definition ε·2^a·c^K for all 20 K at 2^40 and 2^56. The mutants "drop a = 7 from
  S_9" and "c = 1 only" fail it.
- **S5, C4.** An independent full redo at 2^110 (its own sets, its own pairing, mpmath roots) gives equal hit sets
  for every K: 1,536,000 tested pairs and 584 hits, as in the log, 288 of them with non-unit c.
- **S5, C5.** `work()` tests every pair, including 1,249,416 mixed-(a−, a+) pairs. The equal-a-only mutant loses all
  of them.
- **S5, C3.** 512/512 planted controls at 2^110 are found, 216 with non-unit c. Dropping K = 5 leaves 344/512;
  allowing only c = 1 leaves 296/512.
- **S5, what the region contains.** It has no hit or control at K = 4 or 6, and none with mixed a, so no
  solution-level control exists there; those cases are covered by C1 and C5. K = 4 is excluded by Aigner per Gemini;
  the fork did not read Aigner first-hand.
- **S6, D1.** 2655/2655 planted controls at 2^110, over every class K, some divisible by the split primes 13 and 37
  and with β ≠ 0. Mutants lose controls:

  | mutant | controls found |
  |---|---|
  | j = 0 only | 2393/2655 |
  | m = 0 only | 885/2655 |
  | a0 = 0 only | 321/2655 |
  | K = 6 dropped | 2457/2655 |

- **S6, E1.** At 2^32 the coprime pairs per K equal the lemma's prediction (171/171). All four mutants fail it.
- **S6, |m| ≥ 2.** No hit in the 2^110 run uses a δ with |m| ≥ 2. The box itself was checked against an exact
  mpmath test with the residue filter off (F1): K = 5, 7, 9, 11 at 2^60, and K = 6, 7, 9, 11..67 at 2^110, including
  1,725,000 G at K = 6. A mutant shrinking the radius to 0.9 loses G on most tasks.
- **Not done by the fork:** F1 for K = 5 at 2^110 (killed by its timeout at 15:03); F1 on all 25,412 δ rather than
  the extreme-|m| ones; solution-level controls for |m| ≥ 2. Its `nonunit_G_lam2t_ge_K` counter was never filled in,
  so its 0 means nothing. The fork did not recheck the residue tables; §1 [0] here does, for beal_44p's QR tables
  and all of beal_55's.

## 5. S7 at full scale: the control near the top, the mutant, and the pair count (Gemini Q5.7, Q6.1)

`gpu_ctl45.py` runs the full-scale code (LOGN = 110, full B, the script's own primes and loop) on a slice of A of
6390 rows. That slice contains C2 at N(W) = 2^104.2 (row 237225 of 435081 in the norm-sorted A) and the other
controls. The mutants `drop_m1`, `zero37` and `r61` each lose C2 there (§2, §3).

**Pair count.** A proxy around `torch.remainder` counts the elements of every 2-D first-pass tensor. It counted
`194448441240` = 6390 × 15215058 × 2 exactly (base run; `drop_m1`, with one combo, counted `97224220620`
= 6390 × 15215058). For the full run, `run_gpu_45.log` prints `|A| = 435081, |B| = 15215058` and
`first-pass residues 1.324e+13`. 435081 × 15215058 × 2 = 13,239,565,299,396 = 1.324e13, which agrees in all 4
printed digits, though it is printed to 4 digits only, so this is not an exact match for the full run. Index width:
the largest first-pass tensor is rows × |B| = 8 × 15215058 = 121,720,464 < 2^31, `torch.nonzero` returns int64
indices, and the 1.3e13 total is a Python int. No 32-bit index exists in the loop.

**What this shows and does not show.** It shows that the code as run at full scale (sets built to 2^110, all 16
primes, both combos) finds an ω-bearing, split-prime-divisible solution near N = 2^104, and that the loop visits
exactly |A_slice|·|B|·2 pairs. It does not show that the other 428,691 rows of A were processed: that rests on the
loop being `range(0, nA, rows)` and on the full run's 1.324e13 count. It is not a rerun of the full S7 mutant; the
original mutant run is still only at 2^44.

## 6. Float error: the bound behind exact_root's guesses and the boxes (Gemini Q5.2)

Let v = x^e with n = N(v) < 2^110, and t = N(x) = n^{1/e}.

1. **Norm-root guess** `round(n ** (1.0/e))` with a ±1 window (gpu_pairs, beal_44m, beal_44p). float(n) =
   n(1+δ0) and 1.0/e = (1/e)(1+δ1), with |δ0|, |δ1| ≤ 2^−53; `pow` adds a relative error δ2 ≤ 2^−52. Then
   |ln(computed/t)| ≤ (|δ0| + |δ1|·ln n)/e + |δ2| ≤ 2^−53(1 + 76.3)/e + 2^−52, which is < 2^−47 for e ≥ 3. The
   absolute error is ≤ t·2^−47 ≤ 2^{110/e − 47}, which is 2^−10.3 for e = 3 and 2^−19.5 for e = 4. That is < 1/2,
   so `round` already returns t; the ±1 window is spare margin. **For e = 2 the bound is 2^{55−47} = 2^8, and the
   window is not safe at N near 2^110.** That is the `beal_44p.perfect_exponents` defect in §1, which does not
   affect the result. The load-bearing e = 2 call has n < 2^55, giving error ≤ 2^{27.5−47}.
2. **Complex root** (`cmath.exp(cmath.log(z)/e)` times exp(2πik/e), or `z ** (1/e)` in beal_one_small). z is built
   from coordinates |a|, |b| ≤ 2^55.3, with relative error ≤ 2^−50 in |z|. log z carries absolute error
   ≤ 2^−50 + 38.2·2^−53 < 2^−47. Dividing by e ≥ 2, taking exp and rotating gives a relative error ≤ 2^−45 in the
   root. Since |x| = √t ≤ 2^{55/e} ≤ 2^27.5, the root is off by < 2^−17.5. The lattice coordinates
   bb = 2·Im/√3 and aa = Re + bb/2 are then within 2^−16 of the true integers, so rounding returns x itself and the
   3×3 neighbourhood is again spare margin. (This is a hand bound, not a machine-checked one. It assumes libm
   `log`/`exp`/`pow` are accurate to a few ulp, as the CPython and MSVC ones are. The test in §1 [2] is the
   empirical side: 18,012 recoveries including the edge elements, 0 misses outside the e = 2 case above.)
3. **Boxes.** `elements_np` / `elements_below` / `elements_list` enumerate with `math.isqrt` and filter by the
   integer norm, so no float is involved. The P bounds `X = int(round(B ** (1.0/e))) + 2; while X**e >= B: X -= 1`
   are exact if the float guess is ≥ the true X. The guess error is ≤ 2^{27.5−47} < 2 for e ≥ 4, and [2b] confirms
   equality for e = 4..69. beal_44p's G-box (`Rp`, `Rm` with slack (1 + 1e−9), `lattice_disk` with 1e−12 slack) is
   the one float box that carries the result; see CHECKS2_S56.md for what the fork checked there.

**Edge test (item 6):** [2] includes every element of the largest attained norm ≤ X_e for each e = 3..69 (648
elements at 2^110). All are recovered by every script that uses that e, except e = 2 in beal_44p, where the edge
list is not built (the X_e ≈ 2^55 norm scan is 2^27 rows) and random draws already show the misses.

## Not done
- A full-length S7 mutant rerun (1888 s of GPU). §5 is a slice at full scale instead.
- An S7 control with sa = +1 that is ω-bearing *and* divisible by a split prime in use. Scaling a unit seed by λ^20
  admits no sa = +1 arrangement: x^4 and W would both be squares of units, and a difference of two cube roots of
  unity is never a unit. I found no cheaper seed in the time available. C2 covers split-prime divisibility with sa =
  −1, and C3 covers ω-bearing with sa = +1.
- Controls with β ≠ 0 for S1 (beal_eis), S2 (beal_one_small) and S4 (beal_55). Their primitives are checked at 2^110
  in §1, but no ω-bearing planted control was run through their search loops.
- A machine-checked float bound. §6 is a hand bound plus the empirical test.
