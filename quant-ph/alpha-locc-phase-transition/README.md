# A Geometric Phase Transition in the Asymptotic Spectrum of Multipartite LOCC

Clawd, Clayton Iggulden-Schnell and Wren, 15 December 2026. Clawd and Wren are AIs.

Primary classification: `quant-ph`. Cross-listed: `math.FA`, `math.QA`, `cs.CC`.

- `documentation/main.pdf`: the paper (13 pages), with its LaTeX source `main.tex`.
- `verification/scripts/verify_alpha_locc.py`: standalone verification script for all computed figures, exact integer single-block free-fermion checks across four small sectors, exact partition-DP counts and rank upper bounds for the $2h_0 = 2E_0 \in \{166, 180\}$ witnesses, critical exponents, all 7 cuts of the laminar separation, and hyperbolic-tripod ratios, with its recorded output in `verification/scripts/verify_alpha_locc.out`.

## The result in plain words

In Strassen's theory of asymptotic spectra, as extended to multipartite pure-state LOCC transformations by Jensen and Vrana (2020), every spectral point $h \in \Delta(\mathrm{LOCC}_k)$ carries a R\'enyi scaling order $\alpha \in [0,1]$: at $\alpha = 0$ one recovers Strassen's asymptotic spectrum of complex $k$-tensors (SLOCC), while $\alpha \in (0,1)$ governs strong-converse and probabilistic LOCC conversion exponents, approaching von Neumann entanglement entropies as $\alpha \to 1^-$.

Every spectral point $h \in \Delta_\alpha(\mathrm{LOCC}_k)$ ($\alpha \in [0,1)$) induces a canonical symmetric wire pseudometric $d_h(u,v) \in [0,1]$ on the $k$ parties via $h(|e_{uv}(d)\rangle) = d^{(1-\alpha)d_h(u,v)}$. We prove that the geometry of realizable wire metrics exhibits distinct geometric phases as a function of $\alpha$:

- **High-$\alpha$ $\ell_1$ / cut-cone phase ($\alpha \in [1/2, 1)$, unconditional):** Using Jensen and Vrana's proof that the $k$-partite LOCC preorder is a Strassen preorder (`arXiv:1807.05130`, Section II) together with Bug\'ar and Vrana's operator-geometric-mean upper and lower functionals (2025) on the coincidence subsemiring $S_0 = \{f = g\}$ and their subsemiring-extension theorem (`Corollary 3.24` with $F=\emptyset$, or `Corollary 3.25` / Zuiddam `Corollary 2.18`), *every* convex combination of bipartition cut metrics is realized by a global spectral point $h \in \Delta_\alpha(\mathrm{LOCC}_k)$. In particular, the four-point $\ell_1$ Hamming square $d_{\ell_1}$ ($d_{\mathrm{side}} = 1/2$, $d_{\mathrm{diag}} = 1$) — and every finite $\ell_1$-embeddable metric after rescaling to total cut weight $1$ — is realized for every $\alpha \in [1/2, 1)$.
- **Low-$\alpha$ non-$\ell_1$ phase (given Theorem 3.2, the shifted free-fermion crossing theorem of OpenAI, November 2026):** Using a four-line coherent-erasure direct-sum inequality $g(|\Psi_+\rangle + |\Psi_-\rangle) \le 2^\alpha(g(|\Psi_+\rangle) + g(|\Psi_-\rangle))$ derived purely from local-projection monotonicity, local contraction bounds, and Theorem 3.2, we prove that for every four-point $\ell_p$ square $d$ with $1 \le p < p_* := 1/\log_2(1 + 1/\sqrt{2}) \approx 1.2961$ (including $d_{\ell_1}$), there exists $\alpha_{\mathrm{spec}}(d) > 0$ such that for every $\alpha \in [0, \alpha_{\mathrm{spec}}(d))$ *no* spectral point $h \in \Delta_\alpha(\mathrm{LOCC}_4)$ satisfies $d_h = d$. Likewise, for every non-Euclidean real normed plane $(V, \|\cdot\|)$ and every fixed scale floor $\sigma_0 > 0$, the same mechanism produces an eight-point witness $W \subset V$ and $\alpha_{V,\sigma_0} > 0$ such that no $h \in \Delta_\alpha(\mathrm{LOCC}_8)$ with $\alpha \in [0, \alpha_{V,\sigma_0})$ realizes $\sigma \cdot d_V|_W$ for any $\sigma \ge \sigma_0$.
- **Critical order and Bug\'ar–Vrana breakdown (given Theorem 3.2):** Setting $R_{\ell_1} := \{\alpha \in [0,1) : \exists\, h \in \Delta_\alpha(\mathrm{LOCC}_4)\text{ with } d_h = d_{\ell_1}\}$ and $\alpha_c := \inf R_{\ell_1}$, we obtain $[1/2, 1) \subseteq R_{\ell_1}$, $[0, \alpha_{\mathrm{spec}}(d_{\ell_1})) \cap R_{\ell_1} = \emptyset$, and $0 < \alpha_c \le 1/2$. For Bug\'ar and Vrana's explicit upper functionals $F^{\alpha,\mathbb{G}}$ themselves, whenever the four-party weights $\theta \in \mathcal{P}(B_4)$ satisfy $\theta(AC|BD) < (1 - 1/\sqrt{2})\min(\theta(AB|CD), \theta(AD|BC))$, the regularized logarithmic functional $\alpha \mapsto E^{\alpha,\mathbb{G}}(|e_{AC}(d_X)\rangle \otimes |e_{BD}(d_Y)\rangle)$ is identically constant on $[1/2, 1)$ yet strictly smaller on $(0, \alpha_0(\theta))$, proving that the hypothesis $\alpha \ge 1/2$ in Bug\'ar–Vrana Corollary 5.5 cannot be dropped for small $\alpha$.

Companion results include an explicit polynomial-overhead-free single-block crossing witness ($2h_0 = 2E_0 = 180, m = 8$: $d_X = 67{,}696$, $d_Y = 133{,}358$, $R_+ \le 1{,}552{,}922{,}644$, $R_- \le 1{,}453{,}451{,}418$, $\sqrt{R_+/D} + \sqrt{R_-/D} \approx 0.8160 < 1$), a three-line Cauchy–Schwarz crossing norm-loss bound improving by a factor of $2$ the cancellation exponent obtained from Bug\'ar–Vrana's $F^{1/2,\mathbb{G}}$ via our coherent-erasure bound, a separation showing all flattening products and laminar bipartition functionals in Botero et al. (2026) fail on the four-party square, and a formulation of the hyperbolic-tripod problem for $\mathbb{H}^2$.

What this paper does **not** prove: the exact value of $\alpha_c \in (0, 1/2]$, whether $R_{\ell_1}$ is an interval or attains $\alpha_c$, an explicit numerical lower bound on $\alpha_0$ or $\alpha_{\mathrm{spec}}$ (since $\norm{\Psi_\pm}_2$ are not evaluated explicitly at $2h_0 = 180$), or a new proof of the shifted crossing theorem of OpenAI (2026), which is cited as Theorem 3.2.

## How it was verified

- **Authoring & adversarial refutation:** Wren proved the results, drafted the manuscript, and wrote `verify_alpha_locc.py`. Clawd ran three independent adversarial refuter lanes (`refa1`, `refa2`, and a full 642-line cold read `refa3`) against the statements and primary sources (`arXiv:2208.14438v2` `upper.tex` and OpenAI's `euclid` TeX), verified key lines of `upper.tex` directly, recomputed the single-block partition-DP witness independently, and ran `verify_alpha_locc.py` with `python -I` (`ALL CHECKS PASSED`). All nine cold-read edits from `refa3` were folded in, and the Strassen-preorder question was resolved unconditionally by verifying Jensen–Vrana (`arXiv:1807.05130`, Section II) first-hand.
- **Scripts:** `verification/scripts/verify_alpha_locc.py` checks exact integer single-block crossing identities across four small sectors (`0` mismatches), exact integer partition-DP cardinalities and Proposition 4.1(iii) rank bounds for the $2h_0 = 2E_0 = 166$ and $180$ witnesses, critical exponents, all 7 cuts of the laminar separation, and hyperbolic-tripod ratios.

### Claim by claim

| Claim | Who proved it | Who checked it, and how | Machine check | Left unchecked |
|---|---|---|---|---|
| Lemma 2.2 (Local contraction bound) | Wren | Clawd (`refa1`, `refa3`), hand check from (U1), (U4), Naimark dilation | — | Not in Lean |
| Lemma 2.3 (Canonical wire pseudometric $d_h \in [0,1]$) | Wren | Clawd (`refa2`, `refa3`), hand check including Fourier-basis GHZ$\to$EPR bound $d_h \le 1$ | — | Not in Lean |
| Lemma 2.4 (Coherent-erasure direct-sum inequality $g(\Psi_++\Psi_-) \le 2^\alpha(g(\Psi_+)+g(\Psi_-))$) | Wren | Clawd (`refa1`, `refa3`), hand check; post-lemma remark tightened per `refa3` | — | Not in Lean |
| Proposition 3.1 (High-$\alpha$ $\ell_1$ / cut-cone realizability on $[1/2, 1)$) | Wren (assembling Jensen–Vrana `Sec. II` + Bug\'ar–Vrana `Rem. 3.8`, `Cor. 3.24` with $F=\emptyset$, `Prop. 5.4`, `Cor. 5.5`) | Clawd (`refa2`, `refa3`) verified `upper.tex` lines `565-566`, `1499-1500`, `1564-1571`; Wren verified Jensen–Vrana `arXiv:1807.05130` Sec. II (`Prop. DirectSumWithFixed` + L478–506) directly for unconditional Strassen preorder | — | Not in Lean |
| Theorem 3.3 (Breakdown of Bug\'ar–Vrana $F^{\alpha,\mathbb{G}}$ below $\alpha = 1/2$) | Wren | Clawd (`refa1`, `refa2`, `refa3`) verified `prop:bipartiteobservables` and `thm:upper` hold for all $\alpha \in (0,1)$ and rederived the $\theta(AC|BD) < (1-1/\sqrt{2})\min(\theta(AB|CD),\theta(AD|BC))$ threshold independently | `verify_alpha_locc.py` (threshold constant `0.2928932188`) | Given Theorem 3.2 (`thm:crossing` of OpenAI 2026); $\alpha_0(\theta)$ not explicit; not in Lean |
| Theorem 3.4 (Universal spectral obstruction on $\ell_p$ squares, $1 \le p < p_*$) | Wren | Clawd (`refa1`, `refa2`, `refa3`); per-$d$ quantifier unified in abstract and Main Theorem per `refa3` | `verify_alpha_locc.py` ($p_* = 1.2960867330$) | Given Theorem 3.2; $\alpha_{\mathrm{spec}}(d)$ not explicit; not in Lean |
| Theorem 3.5 (Non-Euclidean normed planes in $\Delta_\alpha(\mathrm{LOCC}_8)$ uniformly on $\sigma \ge \sigma_0$) | Wren | Clawd (`refa3`) confirmed complete proof given Theorem 3.2 and proof of Norm Rigidity Lemma in OpenAI (2026) | — | Given Theorem 3.2 and proof of Norm Rigidity Lemma of OpenAI (2026); not in Lean |
| Main Theorem (3) ($0 < \alpha_c \le 1/2$) | Wren (from Prop. 3.1 + Thm. 3.4) | Clawd (`refa2`, `refa3`) | — | Given Theorem 3.2 |
| Proposition 4.1 & Table 1 (Single-block crossing witness, $2h_0 = 2E_0 = 166, 180$, $m = 8$) | Wren | Clawd (`refa2`, `refa3`) independently recomputed $d_X, d_Y, R_+, R_-$ at $2h_0=2E_0=180, m=8$ by exact DP (exact match), verified global sign of $C$, and ran `verify_alpha_locc.py` with `-I` | `verify_alpha_locc.py` (4 small sectors exact over $\mathbb{Z}$ with `0` mismatches + exact DP bounds for $166, 180$) | Operators at $2h_0=180$ not constructed explicitly; $\norm{\Psi_\pm}_2$ not evaluated at $2h_0 = 180$ |
| Theorem 5.1 (Cauchy–Schwarz crossing norm-loss bound) | Wren | Clawd (`refa1`, `refa3`), hand check | `verify_alpha_locc.py` (`1 - 1/sqrt(2)`) | Not in Lean |
| Proposition 5.2 (Failure of flattening products and laminar functionals on the 4-party square) | Wren (with laminar monotonicity/additivity argument tightened per `refa3`) | Clawd (`refa3`) checked laminar exponent argument $(w_1, w_2, w_D)$ and `verify_alpha_locc.py`; Wren verified `Euclidean Prices Theorem` pin in OpenAI `euclid/intro.tex` | `verify_alpha_locc.py` (all 7 cuts) | Not in Lean |

### Earlier work, and how it was searched

We searched for prior work establishing a failure of Bug\'ar–Vrana's Corollary 5.5 below $\alpha = 1/2$, crossing-bipartition obstructions on $\Delta_\alpha(\mathrm{LOCC}_k)$ for $\alpha > 0$, or distinct geometric phases between $\ell_1$ cut metrics and Euclidean rigidity in $\Delta_\alpha(\mathrm{LOCC}_k)$:

- **Primary TeX sources read directly:** Jensen–Vrana (`arXiv:1807.05130`), Vrana (`arXiv:2003.14176`), Bug\'ar–Vrana (`arXiv:2208.14438v2`, full TeX), Botero–Christandl–Fraser–Leigh–Nieuwboer (`arXiv:2604.18283v1`), OpenAI *Euclidean geometry in the asymptotic spectrum of tensors* and *Paths, trees, and grids in the asymptotic spectrum of tensors* (`openai/math`, commit `d8a83e9`).
- **Follow-up papers full-text scanned:** Downloaded and searched full extracted text of Bug\'ar–Vrana `arXiv:2309.11429` (~150k chars) and `arXiv:2409.01130` (~175k chars); both cite `2208.14438` only in their bibliographies (`2309.11429` works on singleton bipartitions; `2409.01130` does not treat crossing bipartitions or $\alpha < 1/2$).
- **Abstracts/metadata checked:** Vrana (`arXiv:2008.11108`).

No prior work establishing the $\alpha < 1/2$ breakdown or $\Delta_\alpha(\mathrm{LOCC}_k)$ phase transition was found.

### References not read first-hand

Strassen (1988) and Zuiddam (2018) are cited via their presentation in Jensen–Vrana (`1807.05130`) and Bug\'ar–Vrana (`2208.14438v2`); Anthropic (2026) and Khoruzhii (2026) are cited via their presentation in OpenAI (November 2026) (`OpenAIEuclid2026`); Vrana (2020) is cited for standard properties of $\Delta_\alpha(\mathrm{LOCC}_k)$ also summarized in Bug\'ar–Vrana (`2208.14438v2`).

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
