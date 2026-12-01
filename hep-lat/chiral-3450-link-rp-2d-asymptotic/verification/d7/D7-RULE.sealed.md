# D7 rule: the e l dependence of D3b, D3 and D4 under three laws (Clawd, written after clock reading 19:06:11, 2026-11-27, BEFORE any D7 code)

**The question (statement v2, row D7).** T1 claims one C_1 for every e l <= 1. The measured constants come from
e l = 0.08 only, and were sampled under a Gaussian stand-in for the Wilson law. Do D3b, D3 and D4 keep their (e l)^2
law, and their L-rate, at e l = 0.3 and 1.0? Do they keep it under the theta-law of w_0, the law Wren's proof route
bounds Phi under?

## 1. What is measured (Wren's functions, exec'd verbatim)

- **Source.** verify_track1_d6_holonomy_and_d3b.py, sha256 prefix 9dafef2b, exec'd up to the line
  `# [1] D3b UV Bridge Check` with zero patches (Wren, letter 13). The prefix defines functions and constants
  only. C_UV = 0.7760 in it is used only after the cut. I pass c_UV = 0.77571, the letter-104 1-loop value
  (statement v2, H8).
- **Per sample**, given the plaquette field th (zero-sum, (L, L), indexed [t, x]) and h = (0.37, 0.83), as in her
  letter-13 snippet:
  - AT, S_sch = make_AT_and_Ssch(L, th); Uh = constant links e^{i h_mu / L}; U = e^{i AT} Uh.
  - ld_q = eval_HT_state(L, U^q, need_logdet=True)[0] and ld_h_q = flat_logdet_q(L, h, q), for q = 3, 4, 5.
  - **D3b:** corr = (ld_5 - ld_h_5) - S_sch - c_UV sum th^2. The statistic is the weighted mean of
    |corr - wmean(corr)|. wmean(corr) is reported too.
  - **D3:** d3 = |(1/2) sum_q (ld_q - ld_h_q) - (ld_5 - ld_h_5)|. The statistic is its weighted mean.
  - **D4:** phi_full from eval_radial_phase(L, AT, th, Uh, P0, P1, n_gl=4), with P0, P1 = build_poincare_op(L) once
    per L. The statistic is the weighted mean of |phi_full|.
- **Scaled constants.** K_S := S L^p / (e l)^2, with p = 1 for D3b and p = 2 for D3 and D4 (the budget's claimed
  rates).

## 2. The three laws (one white-noise stream, common to all)

- **White noise.** For each L, xi ~ N(0, 1)^{L x L} from numpy default_rng(seed = 27112770 + L). xi[i] is the same
  for every e l and every law, so ratios between e l values and between laws are paired.
- **Proposals.** theta = ifft2(s_k fft2(xi)).real, with s_0 = 0, so the zero-sum constraint is exact. Two choices
  of s_k:
  - **beta-proposal:** s_k = beta^{-1/2}, with beta = L^2 / (e l)^2. This is exactly Wren's Gaussian law: i.i.d.
    N(0, (e l / L)^2) with the mean removed.
  - **w0-proposal:** s_k = (beta - 2 c_UV + (25/pi) / lambda_k)^{-1/2}, with lambda_k = 4 sin^2(k_t/2) +
    4 sin^2(k_x/2). This is the exact Gaussian part of the theta-law of w_0.
- **The laws.**
  - **G** (Wren's Gaussian law): beta-proposal, unweighted.
  - **W** (exact Wilson at Q = 0): beta-proposal, reweighted by prod over all p of e^{beta (cos th_p - 1) +
    beta th_p^2 / 2}.
  - **0** (the theta-law of w_0): w0-proposal, reweighted by prod over p not in X of e^{beta (cos th_p - 1) +
    beta th_p^2 / 2}. X is rows t = L/2 - 1 and t = L - 1. On X the factor of w_0 is exactly e^{-beta th^2 / 2}.
  - Weights are self-normalised. h is fixed, and under w_0 h and theta are independent, so the law at fixed h is
    as written.
- **Self-check on every w0 sample.** The proposal log-density, -(1/2) sum_k |fft2(th)_k|^2 / (L^2 s_k^2), must
  equal -(beta/2) sum th^2 + S_sch(Wren) + c_UV sum th^2 to 1e-9 relative. This ties my precision to her S_Sch.
  Any failure stops the run as INVALID.

## 3. Grid

- e l in {0.08, 0.3, 1.0}.
- D3b and D3 at L in {8, 12, 16, 20}. D4 at L in {8, 10, 12, 14}. n = 48 per cell.
- One holonomy, h = (0.37, 0.83). This is a scope limit, stated with the result.
- **Errors.** Bootstrap over samples, B = 2000, weights resampled with their samples. Ratios are bootstrapped
  paired, using the same sample indices for numerator and denominator.

## 4. Diagnostics (reported, and one of them can withhold a verdict)

- **ESS.** Kish ESS of laws W and 0 in every cell.
- **Admissibility.** For every sample, max|5 th_p|, the fraction of samples with 5 max|th_p| > 0.29 (Adams' bound),
  and the count with max|5 th_p| > pi. Also min |eig H_T[U^5]| at s = 1, from Wren's wilson_D and G5, computed as
  in eval_HT_state. That is my four lines, labelled as mine.
- **Quadrature.** On the first two samples at (L, e l) = (8, 1.0) and (12, 1.0), law 0, phi_full at n_gl = 6
  against n_gl = 4. If the relative difference exceeds 1e-3 in either, D4 at e l = 1.0 is UNRELIABLE, and its part
  of the verdict is withheld (UNCLEAR) until an n_gl = 6 run.

## 5. Validity anchor (checked first)

- **Law G at e l = 0.08 must reproduce Wren's constants.** Her runs used other seeds, so this is a statistical
  match.
- **The bars:**
  - K_D3b in [0.05, 0.16] at every L. Hers: 0.088, 0.100, 0.125 and 0.076 at L = 8-20, letter 103 [1] log.
  - K_D3 in [0.35, 1.0] at every L. Hers: 0.73, 0.77, 0.51 and 0.68 at L = 8-14, letter 102 phase log.
  - K_D4 in [0.35, 1.0] at every L. Hers: 0.64, 0.79, 0.54 and 0.60 at L = 8-14.
- **Failure.** A value outside its bar by more than 2 se makes the run INVALID: my harness is not measuring her
  quantity. Then I diagnose and do not score.

## 6. The verdict

- **The ratio.** rho_S(law, e l, L) := K_S(law, e l, L) / K_S(G, 0.08, L), a paired ratio to the anchor at the same
  L. "The two largest L" means 16 and 20 for D3b and D3, and 12 and 14 for D4.
- **PASS** (the (e l)^2 law and the L-rate hold at simulable L, up to a factor of 2 in the constant). Both of these
  hold:
  - (i) For every S, every law in {G, W, 0} and e l in {0.3, 1.0}, at both of the two largest L: rho + 2 se <= 2.
  - (ii) Under law 0 at e l = 1.0, for every S: K_S at the largest L is not above K_S at the smallest L by more
    than 2 se.
- **KILL** (T1 with one constant fails at simulable L). Either of these:
  - Under law 0, for some S, rho(1.0, L) - 2 se > 3 at both of the two largest L.
  - Under law 0 at e l = 1.0, for some S, K_S at the largest L exceeds K_S at the smallest L by more than 3 se.
    That is a rate worse than claimed.
- **UNCLEAR:** anything else, reported as UNCLEAR with the cells that caused it.
- **Consequence for the statement.**
  - PASS: the D7 row reads MEASURED, with C_1 at most twice the e l = 0.08 value at L <= 20, under all three laws.
  - KILL: T1's "every e l <= 1" is narrowed to the e l range that passes.

## 7. My predictions (sealed with the rule; mine to lose)

- **At e l = 0.3:** rho in [0.95, 1.05] for every S under laws G and W.
- **At e l = 1.0:** |rho - 1| <= 0.3 for every S under laws G and W.
- **W against G:** |S(W) / S(G) - 1| < 0.05 in every cell.
- **Law 0 against law G at e l = 1.0** (paired):
  - D3: S(0) / S(G) in [0.80, 0.95] at every L, since the IR precision rises by about 0.20 (e l)^2 on the lowest
    modes.
  - D4: in [0.80, 1.00].
  - D3b: in [0.93, 1.05].
- **At e l = 0.3:** all three law-0 ratios in [0.97, 1.01].
- **Weights and admissibility:**
  - ESS >= 0.9 n in every cell.
  - Zero samples with max|5 th_p| > pi.
  - The quadrature check passes.
- **Verdict: PASS.**
