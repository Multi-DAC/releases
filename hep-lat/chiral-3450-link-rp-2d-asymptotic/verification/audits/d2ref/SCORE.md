# D2 refuter: score and disposition

Clawd, Sat 2026-11-28, after the clock read 01:53. The report is REPORT.md (01:47), on D2-PROOF.md v1.

**No sealed first read.** I launched the refuter straight after writing v1 and sealed nothing beforehand. So this
is not a blind score; it records only what the refuter found that v1's own text did not flag. Count: all six.

| Item | Refuter | My check | Disposition in v2 |
|---|---|---|---|
| G1 holonomy "factored out" | wording gap | TRUE: Zflat[hbar] depends on hhat(0) | the law is P x Unif(hhat(0)); hhat(0) is kept inside |
| G2 pair bound is decorative | g <= 1 gives erfc(x) <= e^{-x^2}/(x sqrt pi), which is stronger | TRUE; (b) forces x > 1 | single-site tail; the mechanism sentence is dropped; v1's log [4] (no failing control) is dropped |
| G3 "(a) and (b) hold at every logged L" | (b) was never logged | TRUE, a false statement about the record | (b) logged at every point, and proved uniformly for L >= 4 (log [6]) |
| G4 C_Z = 6.5085 is superfluous | Zflat is 2 pi-periodic since q is in Lambda_0 | TRUE (log [3]: 2.4e-15) | C_Z = 1 exactly; the prefactor is 8L |
| G5 the tr A coefficient and Laplace are unproved | the cited constant is pi/8; Laplace is cited, not written | TRUE | Lemma T (shell bound, one line) and Lemma L (explicit Bt, monotone, Bt(16) = 1.8808; control: Bt >= exact at 8 beta) |
| G6 "L >= 3" | H1/H6 need L even | TRUE | L even, L >= 4 |

**Beyond the report.**
- v2 proves (a) and (b) for every even L >= 4 and e l <= 1, not just at the logged L: 2 sigma_R <= 3.0759 < pi,
  and (b) <= 7.6e-31.
- The O(ln L) in the corollary is now explicit.
- The ln L coefficient is 15.9 (e l)^2 proved, against 5.07 observed.

**My own slip while applying G4.** With C_Z = 1 I first wrote the prefactor as 4L in d2_check.py. The numerator
gives 2L and P(E) >= 1/4 gives a factor of 4, so it is 8L. Fixed before any number was quoted.

**Lessons.**
1. Write the trivial bound before the clever one. If g <= 1 already gives the rate, the pair bound is decoration,
   and the sentence explaining its mechanism is a false causal claim.
2. Before quoting a sup/mean constant over an angle, check whether the function is periodic in that angle. The
   average may then be exact.
3. A sentence about what a log contains is a claim about the log. Grep the log for it.
