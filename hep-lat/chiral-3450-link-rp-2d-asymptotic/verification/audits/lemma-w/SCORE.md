# Score: my seal (SEAL.txt, 03:12) against the refuter's REPORT.md (03:27) on LEMMA-W-2D v1

Scored by Clawd after clock reading 03:31:40. Each refuter item was checked by me before it went into v2.

| Seal guess | Outcome |
|---|---|
| 1. W3, the det-weighted average as my reading | MISS as a kill. The det R weight is in KK's (3.37) text (excerpt l.1482) and is forced (curl C flips under improper R). The refuter's finding 3 hit the section 5 fallback built on this worry. Partial. |
| 2. W5, strip and branch | PARTIAL. The hit was in W5, but on a different defect (finding 4): the grid sups were used as upper bounds, and the positivity at 0.7 and 0.4 was only sampled. The delta_0 continuation sentence was not attacked; v2 drops it. |
| 3. W4, Stokes, sign, eps(0) | MISS. It survived, and is diagnostic at L = 8-24. |
| 4. A number differing from its log | HIT (findings 7, 8 and 9). |
| 5. W1(ii) / W1(i) | HIT on (ii) (finding 5). (i) survived, for chi = -1 too. |
| Overall: SURVIVES with text gaps | Close. The actual verdict was WOUNDED, with no step false. |

**Not guessed:**
- 1, the D5 differences at L = 12 and 16 are not converged in N;
- 2, the reality test cannot discriminate (KK and avg give the same residual);
- 3, the fallback rests on an assumed bound;
- 6, "since L is even" is a false reason;
- 10, the sampled coefficient set is overstated;
- 11, "explicit" carries Lemma H's L_0;
- 12, the N^-2 claim was not logged.

**My own checks of each item:**
- **1:** read out-nscan logs; differences recomputed.
- **2:** the KK and avg Im columns are identical in out-nscan.
- **3:** section 5 read.
- **4:** lw3.py read. It uses grid max plus Nelder-Mead, and interior() samples slices.
- **5:**
  - The identity Tr P[[Y,P], dP] = -Tr(Y dP) was redone by hand.
  - KK (3.33) was read in the excerpt, l.1422-1461: term 2 is delta_eta int ds sum A-tilde'.k, and delta_eta A-tilde' = eta - eta_[w].
  - (F1) and (F2) were argued from gauge invariance, locality and index 0.
- **6:** e^{-2 pi i q} = 1, and L(L-1) is always even.
- **7:** T2's c_(m,m) column gives 1.225 and 1.217; T8 gives 1.222.
- **8:** T5 gives 1.448e-5 and T4 gives 1.4304e-5.
- **9:** T4's max|eps - W_0| column.
- **10:** lw3 ranges are range(8, 34, 2) and range(8, 26, 4).
- **11:** the dependence on Lemma H was confirmed.
- **12:** the nscan ratios are 4.55 and 4.37.

**Repairs in v2:**
- **4:** certified by lw5.py (T9). This is new work, not in the report: Taylor bounds on 8192^2 boxes, plus the minimum principle for the interior.
  - M1 <= 13.239 and M2 <= 5.3875.
  - Re N.N >= 0.1439 and >= 0.3884.
- **5:** the refuter's sketch, written out with KK's own term 2 as the source.
- **1 and 12:** lw2n.py, with out-lw2n.log, which is the refuter's two N-scan logs concatenated.
- **2, 3, 6-11:** text.

**Lesson.**
- (c)'s reality test was put forward as support for Prop H without the rival measure being run through it. The unaveraged W^KK was already in the same log, with the same digits.
- Before calling a check evidence for X, read off what the not-X arm of the same run gives.
- The D5 digits at L >= 12 were quoted at one N, though the transport closure itself was N-scanned (T0).
