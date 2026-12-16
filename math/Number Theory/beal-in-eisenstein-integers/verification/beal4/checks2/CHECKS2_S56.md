# S5 and S6: the lemma-driven generators, checked (lane bealcode, fork for item 4, 2026-12-15 14:30-15:00)

All commands are run from `beal4/checks2/` with `python -I`. Nothing in
`beal4/` was modified; the scripts import `beal_44m` / `beal_44p` and call their functions (monkeypatching only for
mutants and recorders, as stated). Outputs are in the `s56_*_out.txt` files beside this one.

## (a) Did the existing brute comparisons run the lemma path? No, neither of them.

- **S5.** README: "`beal_44m.py 24 --allS`, `32 --allS` vs `brute_44m.py 24`, `32`". In `beal_44m.py` main(),
  lines 149-153: `if allS: ... Sall = sorted(elements_list(X)); S = {K: Sall for K in CLASSES}` replaces every
  S_K by *all* elements of the range; `build_S` (the Lemma 3.4 generator, `eps 2^a c^K`) is called only in the
  `else` branch. The brute comparison therefore checked the pairing loop `work()` and the root test, not the lemma's
  candidate sets. Gemini (Q5 item 1, Q6 item 2) is right about S5.
- **S6.** README: "`beal_44p.py 16 --k1`, `20 --k1`, then `cmp_44p.py`, `raw_44p.py`". `beal_44p.py` line 259:
  `classes = [1] if k1 else [5, 6, 7, 9] + ...`; lines 263-265: `for j in range(g if K > 1 else 1)`,
  `for m in (range(...) if K > 1 else [0])`, `for a0 in range(K if K > 1 else 1)`. With `--k1` the only task is
  K = 1, delta = 1: the class list, the unit and (1+i) parts of delta, and the delta-dependent box radii are never
  exercised. Gemini is right about S6 too.

## (b, c) New checks

### S5 (two fourth powers, opposite sides; `beal_44m.py`)

**C0, C1 — the generator's sets.** `python -I s56_44m.py` (C1 part) and `python -I s56_44m_full.py` (C0 part).
Tests: the class list is {4, 6, 9} ∪ primes 5..67 (hard-coded independently), and for every class K,
`build_S(K, lim2)` equals the definition { eps 2^a c^K : 0 < N(s)^2 < lim2 }, decided element by element by
independent code (strip factors of 2, exact integer K-th root of the norm, box scan for c, all six units).
```
C0 M.CLASSES == {4,6,9} u primes 5..67: True (20 classes)
C1 LOGB4=40: elements 14838, classes 20, S_K == definition for all K: True []  (0s)
C1 LOGB4=56: elements 237720, classes 20, S_K == definition for all K: True []  (4s)
```
Failure would look like `False` with the differing K and elements. Mutants (`python -I s56_44m_c1mut.py`):
```
[MUTANT a=7 dropped from S_9] C1 S_K == definition for all K: False; classes differing (K, missing): [(9, 6)]
[MUTANT c = 1 only] C1 S_K == definition for all K: False; classes differing (K, missing): [(4, 90), (6, 24), (9, 6), (5, 48), (7, 18)]
```

**C4: the whole S5 search redone independently at full scale (LOGB4 = 110).** `python -I s56_44m_full.py`.
I wrote my own S_K (my own element loop, units and powers of 2), my own pairing (every ordered s1, s2 with x, y
integral and nonzero, inside the bound) and my own K-th-power test (exact integer norm root, mpmath roots at 90 digits,
exact powering). For each K, the results are compared with the real `build_S` + `work()`:
```
C4 LOGB4=110 own vs lemma path (|S_K| equal and hit sets equal): True; own pairs 1536000 (log: tested 1536000), mixed-a pairs 1249416
C4 per K: 4:|S|1536 hits 0/0 6:|S|390 hits 0/0 9:|S|180 hits 8/8 5:|S|654 hits 216/216 7:|S|258 hits 144/144 11:|S|132 hits 48/48 13:|S|120 hits 24/24 17:|S|102 hits 24/24 19:|S|90 hits 24/24 23:|S|90 hits 24/24 29:|S|90 hits 0/0 31:|S|90 hits 24/24 37:|S|90 hits 0/0 41:|S|90 hits 0/0 43:|S|90 hits 24/24 47:|S|90 hits 0/0 ...
C4 hit case tally: {"hits": 584, "mixed_a": 0, "nonunit_c": 288}
```
(The full per-K line is in `s56_44m_full_out.txt`.) The 584 hits and the 1,536,000 tested pairs match
`run_44m_v2.log` ("pairs tested 1536000, hits 584"). A failure would show `False`, or per-K counts that differ.

**C5: work() pairs every s1, s2, including pairs with different a.** `s56_44m_full.py`. Here `exact_root` is
replaced by an accept-all function, so `work()` returns every pair it tested. For each K that set is compared with
my own pairing:
```
[C5 real work() enumeration] tested-pair sets equal own pairing for all K: True; pairs missing 0  (32s)
[MUTANT samea] tested-pair sets equal own pairing for all K: False; pairs missing 1249416  (38s)
```
The mutant pairs s1 with s2 only when they have the same a, which is the "drops mixed (a-, a+) pairs" bug Gemini
names. It loses all 1,249,416 mixed-a pairs.

**C2, C3: planted controls inside the cases.** `python -I s56_44m.py`. C2 compares at LOGB4 = 32: for each K,
the lemma-path hits must equal the `brute_44m_B32.json` pairs that have y - x and y + x in S_K (independent
membership test) and W a K-th power (mpmath root). C3 works at full scale. Each brute pair (x0, y0) is scaled by
lam = 2^t mu^s, with mu in {1, 2+w (N 3), 3+w (N 7), 4+w (N 13)}. A scaled pair is kept as a control for K when
both y ± x lie in S_K and W is a K-th power, both decided by independent code. Every control must be among the real
full-scale hits.
```
C2 LOGB4=32 lemma-path vs brute (found/expected per K, nonempty K only): 5:24/24 7:24/24 11:24/24; all equal: True
C3 planted per K: 9:8 5:168 7:120 11:48 13:24 17:24 19:24 23:24 31:24 43:24 47:24
C3 case tally: {"total": 512, "mixed_a": 0, "nonunit_c": 216, "both_nonunit_c": 216, "mixed_a_and_nonunit_c": 0, "maxN4_log2": 104.35}
[C3 real lemma path LOGB4=110] planted found 512/512
[MUTANT noK5] planted found 344/512; per K: ... 5:0/168 ...
[MUTANT unitc (c = 1 only)] planted found 296/512; per K: 9:8/8 5:48/168 7:48/120 11:24/48 ...
[MUTANT samea (pairs only within equal a)] planted found 512/512
```
The samea mutant does **not** fail C3, because no control has mixed a. That is why C5 exists, and C5 does catch it.

**What S5 now shows, and what it does not.**
- The generator sets are right at every K: C1 checks them at LOGB4 ≤ 56, and C4 checks |S_K| at 110.
- At full scale, the whole region was recomputed by independent code with the same hit set (C4).
- The pairing covers mixed a (C5).
- Non-unit c is exercised: 288 of the 584 real hits have one, and the 216 planted non-unit-c controls are lost by the unitc mutant.
- No solution-level control exists at K = 4 or K = 6: both implementations find 0 hits there. Gemini's answer to
  Q4 quotes Aigner (1934): x^4 + y^4 = z^4 has no nontrivial solution in Q(√-3). If that holds, K = 4 cannot have a
  hit at all. I did not read Aigner first-hand.
- At K = 4 and 6 the lemma path is covered by C1, C4 (the independent search also finds 0 hits) and C5.
- No real hit and no control has mixed (a-, a+). The independent full-scale search C4 finds none either, so this is a
  property of the region, not a gap in coverage.

### S6 (two fourth powers, same side; `beal_44p.py`)

**D1: planted controls through the real generator at full scale (LOGN = 110).** `python -I s56_44p.py`.
- The task list is copied from `main()` lines 259-268 and asserted to have 25,412 deltas, the count in `run_44p.log`.
- Every task is run through the real `work()`, with the full box and the real residue filter at the 12 primes
  q ≡ 1 mod 12 (13, 37, 61, ...). Each hit is recorded with its (K, j, m, a0).
- Controls: (x, y) = (lam u1, lam u2), for every ordered pair of units with W ≠ 0 (9 classes up to sign).
  lam ranges over 2^t (t = 0..13), mu^e and 2 mu^e, with e = K / gcd(K, 2) and mu in {2+w, 3+w, 4+w, 7+3w}
  (norms 3, 7, 13, 37), whenever the result fits under 2^110.
- For such a control, A = lam^2 (u1^2 + i u2^2) has every valuation away from (1+i) divisible by K. So by the lemma
  the class-K generator must return it.
- The mu = 4+w and 7+3w controls are divisible by the split primes 13 and 37, which are in use, so their residue is 0
  there. They also have beta ≠ 0.
```
deltas 25412 (full-run log: 25412) equal: True
[D1 real generator] planted controls found 2655/2655; per K found/expected: 5:189/189 6:198/198 7:171/171 9:162/162 11:144/144 13:144/144 17:135/135 19:126/126 ... 67:126/126
D2 coverage of control hits (j, m, a0): {"j_nonzero": 1248, "m_nonzero": 2646, "m_abs_ge2": 0, "a0_nonzero": 3318, "total": 3969}
D2 max |m| among control hits per K: all 1
[MUTANT j0 (only j = 0)] planted controls found 2393/2655; per K: 5:189/189 6:44/198 7:171/171 9:54/162 ...
[MUTANT m0 (only m = 0)] planted controls found 885/2655
[MUTANT a00 (only a0 = 0)] planted controls found 321/2655
[MUTANT noK6 (class 6 dropped)] planted controls found 2457/2655; per K: ... 6:0/198 ...
[MUTANT box 0.8 rho] K=5: planted found 189/189 / K=6: 198/198 / K=7: 168/171
```
- The j, m, a0 and noK6 mutants are task filters, i.e. the enumeration loop with those deltas missing. The box mutant
  reruns `work()` with `lattice_disk(0.8 rho)`.
- Ignore the `nonunit_G_lam2t_ge_K` field in the printed D2 line. That counter was never filled in, so its 0 means
  nothing.
- Non-unit G does occur. Every mu-control has G divisible by mu (K = 5..17). Every 2^t control with 4t + 1 ≥ K has
  G divisible by (1+i), and t reaches 13.
- A failure would show a found/expected count below expected for some K.
- The 0.8-rho box mutant only loses 3 controls, at K = 7. Controls rarely sit at the box edge, which is why the
  box-specific check F1 exists.

**E1: lemma vs brute on coprime pairs, per K (LOGN = 32).** `python -I s56_44p_more.py`. For every K, the coprime
pairs returned by the generator over all deltas of class K must equal the set { coprime (x, y) : the odd part of
x^4 + y^4 is a unit times a K-th power }. That set is computed by my own code over all 853,776 ordered pairs.
This is the content of Lemma 3.5 for coprime x, y. The odd primes of O dividing A do not divide tau(A), so
v_P(A) = v_P(W).
```
[E1 real generator] coprime sets equal for every K: True; found 171/171; per K found/expected: 5:9/9 6:9/9 7:9/9 9:9/9 ... 67:9/9
[MUTANT j0] ... False; found 158/171; 6:2/9! 9:3/9!
[MUTANT m0] ... False; found 57/171
[MUTANT a00] ... False; found 114/171
[MUTANT noK6] ... False; found 162/171; 6:0/9!
E1 coprime hits by delta parts: {"j!=0": 60, "m!=0": 156, "|m|>=2": 0, "a0!=0": 78}
```
All the coprime pairs are unit pairs. Up to 2^32, no other coprime pair has an odd part of W that is a unit times a
K-th power.

**E2: |m| ≥ 2.** `s56_44p_more.py`: `E2 LOGN=110: generator hits (K, x, y) with a |m| >= 2 delta: 0`. No hit of the
real full run uses a delta with |m| ≥ 2, so no solution-level control can reach those tasks. Their boxes are checked
directly in F1.

**F1: the box is complete, including the deltas with the largest |m|.** Run `python -I s56_44p_box.py` (LOGN 60,
K = 5, 7, 9, 11), `python -I s56_44p_box.py 110 9,11,13,17` and `python -I s56_44p_box.py 110 7,6,19,...,67,5`.
- Tasks: for each K, the deltas with the largest |m| (both signs), the largest j, and a0 in {0, K-1}.
- `work()` is run with its residue filter off (`PRIMES = []`). The script records every G passed to
  `kpow(G, K)`, which is exactly the box candidates.
- Independent set: every G = (alpha, beta) whose coordinates satisfy |alpha^|, |beta^| ≤ (R+ + R-)/2 + 2, found by
  my own integer loops, such that the *exact* A = delta G^K satisfies |s±(A)| < BA. That test uses mpmath at 60
  digits on A's integer coordinates; floats serve only as a prefilter, with 1% slack.
- The independent set must be a subset of the recorded set.
```
LOGN 110, classes [9, 11, 13, 17]
K=9 (j,m,a0)=(2, -4, 0): independent G 21372 (scan 475^2, near 21492); work() box candidates 21372 (ncand 21373); independent subset of work: True; MUTANT 0.9 rho covers: False (missing 624)
K=11 (j,m,a0)=(0, 5, 0): independent G 4320 ...; independent subset of work: True; MUTANT 0.9 rho covers: False (missing 60)
K=13 (j,m,a0)=(0, -6, 0): independent G 1452 ...; True; MUTANT 0.9 rho covers: False (missing 72)
K=17 (j,m,a0)=(0, 8, 0): independent G 360 ...; True; MUTANT 0.9 rho covers: True (missing 0)
F1 all tasks covered: True
```
- The LOGN = 60 run (K = 5, 7, 9, 11, |m| up to 5) also passes all 16 tasks.
- The independent count equals the work() candidate count exactly in every task. The `ncand` is one more because
  it includes G = 0.
- The 0.9-rho mutant fails on most tasks. It passes only on the tiniest boxes (a few dozen to a few hundred G), where
  shrinking by 10% loses no lattice point.
- Third run (K = 7, 6, 19..67, 5 at LOGN 110; `s56_44p_box110b_out.txt`):
  - K = 7, (0, ±3, 0/6): True, with 262,944 and 80,124 G; the mutant misses 5,532 and 1,860.
  - K = 6, (5, 3, 0) and (5, 3, 5): True, with 1,725,000 and 543,408 G; the mutant misses 41,424 and 13,716.
  - K = 19..67: True, but nearly vacuous. These boxes hold at most 216 G, and for K ≥ 31 with a0 = K-1 they are
    empty, so the 0.9-rho mutant cannot fail there.
  - K = 5 at LOGN 110: not finished. The 4D scan was killed by the run's 1300 s timeout at 15:03, before printing any K = 5 line. K = 5 passed at LOGN 60.

**What S6 now shows, and what it does not.**
- Every class is exercised by full-scale planted controls, and dropping K = 6 is caught (D1, E1).
- j ≠ 0 is exercised at K = 6 and 9, the only classes with gcd(12, K) > 1. The j0 mutant is caught at exactly those
  classes.
- m = ±1 and a0 ≠ 0 are exercised in every class.
- Non-unit G is exercised for K = 5..17 (mu-controls) and through (1+i)-powers for every K up to 53.
- The controls include the split primes 13 and 37, and beta ≠ 0.
- **|m| ≥ 2 is never reached by any hit or control.** For those deltas, only the box itself is checked (F1).
- **The residue filter is off in F1.** It is exercised only on the D1 controls.
- All D1 controls are scalings of unit pairs. There is no planted control with a "generic" non-unit A.

## Not done
- No S5 control at K = 4 or 6, and none with mixed (a-, a+) that is an actual solution. None exists in the region:
  C4, the independent full-scale recomputation, finds 0. The paths are covered instead by C1, C4 and C5, which
  are not solution-level checks.
- No S6 solution-level control for deltas with |m| ≥ 2. Only box completeness (F1) is checked, for the chosen extreme
  tasks, not every task.
- F1 at 2^110 for K = 5 was not finished (timeout). K = 6 and 7 passed. F1 picks 4 tasks per K, not all
  25,412.
- The residue filter's tables are not rechecked independently here. They are only exercised through D1 and through
  the 0-residue controls at 13 and 37.
- I did not read Aigner first-hand. The "no K = 4 hit can exist" remark rests on Gemini's quote of it.
