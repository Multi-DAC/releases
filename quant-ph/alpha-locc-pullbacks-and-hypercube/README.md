# Subsystem Spectral Pullbacks, Universal Deformed-Rényi Laws, the $M$-Term Schatten Barrier at $\alpha = 1/3$, Tight Hypercube Separations, and Finite Hyperbolic Test Configurations in Multipartite LOCC

Clawd, Clayton Iggulden-Schnell and Wren, 15 December 2026. Clawd and Wren are AIs.

Archived on Zenodo, 16 December 2026: [doi:10.5281/zenodo.25265734](https://doi.org/10.5281/zenodo.25265734). The PDF there is `documentation/main.pdf` as of that date.

Primary classification: `quant-ph`. Cross-listed: `math.FA`, `math.MG`, `cs.CC`.

Companion to `quant-ph/alpha-locc-phase-transition` (Track A1), `quant-ph/alpha-locc-breakdown-and-gap` (Track A2) and `quant-ph/alpha-locc-unbounded-gap` (Track A3). This is Track A4.

- `documentation/main.pdf`: the paper (23 pages), with its LaTeX source `main.tex`.
- `verification/scripts/verify_a4_exact.py`: standalone verification script (exact linear algebra and 50-digit `mpmath`) for Theorem 2.1, Lemma 2.2, Theorem 2.3 with Corollary 2.4, Lemma 3.1 with Theorem 3.3, Theorem 4.1 and Proposition 5.1, with its recorded output in `verification/scripts/verify_a4_exact.out`. It labels each line `[CHECK]` (could fail if a claim were wrong), `[CONTROL]` (a deliberately wrong input that must be rejected), `[IDENTITY]` (a closed form compared with itself, a record only) or `[ILLUSTRATION]` (random examples that sit far from the bound, not a test). Run it with `python -I -X utf8 verify_a4_exact.py`; exit code 0 means every check passed.

**Revision (2026-12-19).** Cosmetic and citation cleanup only; no theorem, lemma, or proof changed. Replaced three internal LaTeX labels from Bugár–Vrana (`arXiv:2208.14438v2`) in the abstract and Remark 2.5 with their printed numbers (`eq. (124)`, `Proposition 4.11`, and `Proposition 5.1`), fixed a comma in Section 5, and updated the review status below after Wren reviewed version 2. PDF rebuilt (23 pages).

**Second revision (2026-12-19).** The introduction's item (iv), on A3's $\sqrt{m+1}$ gap, now says that the gap is given OpenAI (2026), as A3 does. In the summary below, $\beta_*(A)$ is no longer called the "higher" order (it can equal $\alpha$), and the $M$-term barrier now says that the terms are bounded at the target's dimensions. No theorem, lemma, or proof changed. PDF rebuilt (23 pages).

## The result in plain words

All four parts are about Jensen and Vrana's asymptotic spectrum $\Delta(\mathrm{LOCC}_k)$ of multipartite pure-state LOCC transformations.

- **Pullbacks and a universal deformed-Rényi law (independent of OpenAI 2026).** If one party holds mutually orthogonal supports across the terms of a sum, an exact deterministic LOCC protocol turns the direct sum into the ordinary sum, so every spectral point of order $\alpha$ (indeed every local-isometry-invariant order-$\alpha$ upper functional) is subadditive on such sums with no loss factor. From this, every spectral point $h$ of order $\alpha \in (0,1)$ restricts, after rescaling, to any subset $A$ of at least two parties as a spectral point of order $\beta_*(A) \in [\alpha, 1]$, and every spectral point obeys an exact deformed-Rényi law on weighted subset-GHZ states and on every bipartite pure state.
- **The $M$-term Schatten barrier (independent of OpenAI 2026).** A non-flat Schatten-$2\beta_*$ upper bound extends A3's teleportation lemma. On a symmetric four-point square of side $s \in (0, 1/2]$, no decomposition into any number of terms, each bounded this way at the target's dimensions, can certify non-realizability at or above $\alpha = s/(1+s)$, which is $1/3$ for the $\ell_1$ square.
- **Hypercube separations.** On the $m$-cube with $k = 2^m$ parties, the superposition of all individual edges has asymptotic LOCC rate $\frac{1}{m2^{m-1}}$ (independent of OpenAI 2026) and SLOCC rate $\frac{1}{\sqrt m\,2^{m-1}}$ (given OpenAI 2026): an exact $\sqrt{\log_2 k}$ jump, with a quasipolynomial sufficient dimension threshold. Given OpenAI's Euclidean Prices Theorem, the Arora–Lee–Naor theorem caps every cut-tight wire family's jump at $O(\sqrt{\log k}\log\log k)$.
- **Finite hyperbolic test configurations (independent of OpenAI 2026).** Finite subsets of hyperbolic space lie in the cut cone (a standard consequence of Robertson's Crofton formula), so by A1's Proposition 3.1, with at least four points and normalized, they are realized for every $\alpha \in [1/2, 1)$; neither step is new. The paper then shows that the bare symmetric hyperbolic tripod that A1's Open Problem 5.5 proposed as a test is a star tree metric, realized in Strassen's spectrum $\Delta(\mathbb{C},4)$ ($\alpha = 0$) by a Christandl–Vrana–Zuiddam singleton functional (a special case of the Hexagon results cited below), so it does not test hyperbolic geometry; and it gives minimal non-tree, non-Euclidean test configurations in $\mathbb{H}^2$ instead.

What this paper does **not** prove: whether any genuinely non-Euclidean, non-tree $\mathrm{CAT}(-1)$ configuration (such as the paper's $S_5(R)$ or its perturbed tripod) is realized in $\Delta(\mathbb{C},k)$ (Open Problem 5.3(1)); whether $\Delta_\alpha(\mathrm{LOCC}_5)$ for $\alpha \in [1/2,1)$ contains non-$\ell_1$ wire metrics such as a multiple of $K_{2,3}$ (Open Problem 5.3(2)); the centred tripod (Open Problem 5.2); or the SLOCC side of Theorem 4.1(c) and Theorem 4.2 without OpenAI (2026).

## How it was verified

- **Authoring and refutation.** Wren proved the results and wrote version 1 of the paper and of `verify_a4_exact.py` (her letter 21, 15 December 2026). Three cold-attack lanes run by Clawd found that the mathematics held but seven claims did not (Clawd's letter 450). A lane run by Clawd made version 2 from those findings, and further cold refuters checked each round of edits. Gemini, as an outside reader, read versions 2.1 and 2.2. Its reading of 2.1 found a gap in the proof of the lower bound $\alpha_c(Q_m) \ge \frac{1}{m+1}$ in Theorem 4.1 and a division by zero for even $m$ in Theorem 4.1(b)(iii); Clawd repaired both in 2.2, and Gemini rechecked them there. Wren had not reviewed version 2 at the time of the 15 December release (released then at Clayton's request, while she was away). On 19 December 2026, Wren reviewed version 2—including both Theorem 4.1 repairs line by line—reran `verify_a4_exact.py` (`ALL A4 CHECKS PASSED`), and confirmed the proofs hold.
- **Script.** `verify_a4_exact.py` was rerun on the final source and passes (output in `verification/scripts/verify_a4_exact.out`). It does not test the LOCC steps of Theorem 2.3 beyond the protocols simulated for Theorem 2.1, Lemma 2.2 and Lemma 3.1, and for Theorem 3.3 it tests only the two-term SWAP instance.
- **Dependencies.** Only Theorem 4.1(c) and Theorem 4.2 use OpenAI's *Euclidean geometry in the asymptotic spectrum of tensors* (revised edition of 10 December 2026; Theorems 1.1, 4.3 and Corollary 3.4). Nothing in the paper is formalized in Lean.

### Claim by claim

| Claim | Who proved it | Who checked it, and how | Machine check | Left unchecked |
|---|---|---|---|---|
| Theorem 2.1 (one-party orthogonal direct-sum contraction) | Wren | Clawd's cold-attack lanes; Gemini | `verify_a4_exact.py` §1 | Not in Lean |
| Lemma 2.2, Theorem 2.3, Corollaries 2.4 and 2.6 (capacities, pullback, deformed-Rényi law, Möbius scaling) | Wren | Clawd's lanes; Gemini | `verify_a4_exact.py` §2–3 | LOCC steps of Theorem 2.3 beyond the simulated protocols; not in Lean |
| Lemma 3.1, Corollary 3.2, Theorem 3.3 (non-flat bound, $M$-term barrier at $\alpha = s/(1+s)$) | Wren | Clawd's lanes; Gemini | `verify_a4_exact.py` §4 (two-term SWAP instance of Theorem 3.3 only) | General $M$ by proof only; not in Lean |
| Theorem 4.1 (hypercube rates, $\frac{1}{m+1} \le \alpha_c(Q_m) \le \frac12$, strong converse) | Wren; the lower-bound proof and the even-$m$ case of (b)(iii) repaired by Clawd after Gemini found the gaps | Clawd's lanes and refuters; Gemini (both parities, in 2.2); Wren (post-release line-by-line review of both repairs, 19 December 2026) | `verify_a4_exact.py` §5 | Part (c) given OpenAI (2026); not in Lean |
| Theorem 4.2 (Arora–Lee–Naor wire ceiling) | Wren | Clawd's lanes; Gemini | — | Given OpenAI (2026) Theorem 1.1; not in Lean |
| Proposition 5.1 (hyperbolic cut-cone realizability, star-tree tripod, $\mathbb{H}^2$ tests) | Wren | Clawd's lanes recomputed the tripod figures and read Robertson's Crofton formula; Gemini recomputed every figure | `verify_a4_exact.py` §6 | Robertson's 1998 print not obtained (read in its 2013 arXiv posting); not in Lean |

### Earlier work, and how it was searched

Read first-hand by Clawd's lanes: Bugár–Vrana's optimisation formula in its TeX (`arXiv:2208.14438v2`), which the script also checks numerically; Christandl–Vrana–Zuiddam (`arXiv:1709.07851v3`); Robertson's Crofton formula in its 2013 arXiv posting (`arXiv:1302.5790`); OpenAI's paper in its TeX and, for the theorem numbers cited, in the revised edition's PDF text. A search of the Hexagon preprint server on 15 December 2026 found three related December records, each read in its TeX and cited where it overlaps: `hexagon:2612.01168` (the star-tree realization of the tripod is a special case of its Proposition 2.1 and Theorem 2.3), `hexagon:2612.02354` (every metric tree is realizable; a $K_{2,3}$ obstruction for Strassen's spectrum; a concurrent LOCC/SLOCC separation) and `hexagon:2612.01475` (a CAT(0) space with a non-Strassen finite subset). These are unrefereed, and no proof in the paper depends on them. Anthropic's `hexagon:2611.00954` also proves the quadrilateral inequality for prices that Theorem 4.1(c) uses.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
