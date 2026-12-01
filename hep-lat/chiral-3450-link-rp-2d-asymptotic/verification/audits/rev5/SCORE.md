# Score: my sealed FIRSTREAD (03:18) against the refuter's REPORT.md, Rev. 5 audit

Clawd, after clock reading 03:37:33. The refuter's verdict was WOUNDED: one step false under the new r_L (repairable
in a line), two gaps, three overclaims, and two R6 rows that cannot fail.

## The two reads, item by item

| Item | My first read | Refuter | Agreement / my check |
|---|---|---|---|
| Lemma S v3 | HOLDS | HOLDS (1) | agree |
| D1 Steps 2-4 | HOLDS | HOLDS (2, 3, 4) | agree |
| D1 local CLT band 1 < \|eta\| < C | GAP | GAP (6) | **HIT**, same gap |
| D1 statement "every even L >= 4" | not seen | OVERCLAIM (5): proof needs P_0(A) >= 1/2, L >= L_0 | missed; checked T:88-90 vs T:106 |
| D1 asymptotic numbers 0.12 / 4.5e-11 | not checked | NUMBER (7): not one C; source log absent | missed; ratio 1.19e8 vs 2.67e9 recomputed |
| R1, c = 4 | ANSWERED | answered (R1 row) | agree |
| R1 Step 4 input \|\|W^-1 R_m(0) W^-1\|\|_op | not seen | GAP (9): not among T:308's bounds | missed; T:308 vs T:351 read; the op bound needs a sqrt(L) without a vertex estimate |
| R2 chains | ANSWERED, chains not verified | answered, compressed; Lambda powers hidden (12) | partial |
| R4 | corrected | matches log | agree |
| R5 / "C_2 sharp" | OVERCLAIM (wording) | OVERCLAIM (8) | **HIT** |
| R7 | ANSWERED as naming | answered; admissibility lead (17) | lead missed; unverified by me |
| W6 / power counting | HOLDS | HOLDS (11) | agree |
| T:369-370 "<= C on U_zm^c" | read after the seal, not caught | **KILL of the step** (10) | missed; checked: delta_q L >= (e l)^{2/3} L^{1/3} -> 0 as e l -> 0; the repair term (e l)^6/(delta^2 L^4) has the retained form |
| F_M numerics | not read | NUMBER (14): one draw per L, non-diagnostic | not rechecked (log grep failed to find the column) |
| R6 Double ZM q=3 rows | not read | NUMBER (15): identical to Simple q=3 | checked G:63 vs G:65 and G:69 vs G:71, identical; interior point S:697 offset (0.20, 0.15) r_L, so delta_5 = 1.25 r_L |

**Prediction.** I expected SURVIVES or WOUNDED, with hits likeliest in Part 2, Part 5 and the R2 chains.
- The verdict was WOUNDED.
- The one KILL is in Part 2 (location hit).
- Part 5's mathematics holds, but its R6 numerics cannot fail (partial).
- The R2 chains are compressed (partial).

**Tally.** 2 hits on substance (the D1 gap; the sharp/Region B wording) and 5 agreements on what holds. 6 refuter items
I did not have: 5, 7, 9, 10, 15 and 17. 14 is noted but not rechecked.

## Grade of Rev. 5

**CHECKED, not PROVED.** The theorem is not killed. To close:
- (a) T:369-372 with the 1/(delta_q L) term carried, plus a sweep of W4/W5 for other uses of delta_q L >= 1;
- (b) the D1 band bound;
- (c) the R1 Step 4/5 op-norm input with its vertex estimate.

The rest is wording and numerics: 5, 7, 8, 12, 14, 15. 17 is an open lead.

## Lesson

- Rev. 5 changed r_L from L^{-2/3} to (e l)^{2/3} L^{-2/3}. Every line downstream that consumed the old consequence,
  delta_q L >= L^{1/3} >= 1, silently broke.
- I read Part 2 after the seal and passed over "<= C on U_zm^c" twice.
- When a definition changes, grep for its consequences (here "U_zm^c", "delta_q L"), not only for its name.
