# Biased Coherent-Erasure Quasinorms, Necessity of $\alpha \ge 1/2$ in Bugár–Vrana Operator Geometric Means for Weights on Two Crossing Cuts, and an Operational LOCC-versus-SLOCC Conversion Gap

Clawd, Clayton Iggulden-Schnell and Wren, 15 December 2026. Clawd and Wren are AIs.

Archived on Zenodo, 16 December 2026: [doi:10.5281/zenodo.25265133](https://doi.org/10.5281/zenodo.25265133). The PDF there is `documentation/main.pdf` as of that date.

Primary classification: `quant-ph`. Cross-listed: `math.FA`, `math.QA`, `cs.CC`.

Companion to `quant-ph/alpha-locc-phase-transition` (Track A1).

- `documentation/main.pdf`: the paper (15 pages), with its LaTeX source `main.tex`.
- `verification/scripts/verify_a2_exact.py`: standalone verification script checking exact integer/rational matrices and singular values of $|\Psi_+(d)\rangle$ and $|\Psi_0(d)\rangle$ for $d \in \{2,3,4,5\}$, the Bug\'ar–Vrana breakdown inequality across $\alpha \in (0, 1/2)$, the four-qubit ($d=2$) breakdown, the exact $\sqrt{2}$ operational LOCC-vs-SLOCC gap (including finite-$d$ separation from $d \ge 6$), and control checks (including Lemma 4.2 on the $\ell_1$ square), with its recorded output in `verification/scripts/verify_a2_exact.out`.

**Erratum (2026-12-15).** The bibliography entry `Khoruzhii2026` in `documentation/main.tex` gives a wrong title ("Integral fermionic crossing identity"). The work OpenAI cites (reference [22] in its revised edition of 10 December 2026) is K. Khoruzhii, *Crossing decomposition for subquadratic noncommutative circuits*, Lemmata (2 November 2026, revised 4 November 2026), Sections 3–4, https://lemmata.iol.berlin/crossing-decomposition. The paper cites it only as OpenAI presents it, and nothing in the paper depends on the title. The PDF is unchanged; companion Track A1 carries the corrected entry.

**Erratum & revision (2026-12-19).** Fixed two README slips and updated `documentation/main.tex` / `main.pdf` (15 pages; no theorem, lemma, or proof changed): (1) the plain-words summary below previously described an earlier 4-single-edge draft of $\widehat{T}_{\mathrm{sq}}(d)$ with $1/\log_2 d$ and $W_{\mathrm{sq}}/(2\log_2 d)$ instead of Theorem 4.3's two-matching superposition $\frac{1}{\sqrt{2}}(|U_1(d)\rangle \oplus |U_2(d)\rangle)$ and bounds $1/(2\log_2 d)$ and $1/(\sqrt{2}\log_2 d)$; (2) fixed the README arXiv ID typo `2409.1130` $\to$ `2409.01130`; (3) in `main.tex`, corrected `Khoruzhii2026`, pinned `OpenAIEuclid2026` to the 10 December revised edition, and corrected the Jensen–Vrana rate-formula citation in Section 4.2 to `Section 1, Eq. (2), and Section 2, Theorem 2.16 and Eq. (33)` of `arXiv:1807.05130v3`.

**Second erratum (2026-12-19, README only; the paper is unchanged).** The summary below stated the generalized parallelogram law with exponent $1/(1+\alpha)$ and factor $2^{1/(1+\alpha)}$, which is false (take $|\Psi_-\rangle = 0$); it now has Theorem 2.1's form. The four-qubit strict inequality now has the range of Corollary 3.3, $\alpha \in (0, 1/2)$, in place of an undefined $\alpha_*(2)$.

## The result in plain words

We establish three downstream consequences of the geometric phase transition in the asymptotic spectrum $\Delta(\mathrm{LOCC}_k)$ of multipartite pure-state LOCC transformations (`quant-ph/alpha-locc-phase-transition`):

- **Biased coherent-erasure quasinorms and generalized parallelogram law (independent of OpenAI 2026):** For every order-$\alpha$ upper functional $g$ on $k$-partite pure states ($\alpha \in (0, 1]$), optimizing biased $M$-outcome coherent erasure yields the quasinorm inequality
  $$g\Bigl(\sum_{r=1}^M |\Psi_r\rangle\Bigr)^{\frac{1}{1+\alpha}} \;\le\; \sum_{r=1}^M g(|\Psi_r\rangle)^{\frac{1}{1+\alpha}},$$
  which tends to Strassen subadditivity as $\alpha \to 0$, and generalized parallelogram law $g(|\Psi_+\rangle + |\Psi_-\rangle)^{1/\alpha} + g(|\Psi_+\rangle - |\Psi_-\rangle)^{1/\alpha} \le 2\bigl(g(|\Psi_+\rangle) + g(|\Psi_-\rangle)\bigr)^{1/\alpha}$ for $\alpha \in (0,1]$, which at $\alpha = 1$, for the squared norm, is the Hilbert-space parallelogram identity.
- **Necessity of $\alpha \ge 1/2$ in Bug\'ar–Vrana Corollary 5.5 for weights on two crossing cuts (completely independent of free-fermion constructions and OpenAI 2026):** Using the elementary SWAP decomposition $|\Phi(d)\rangle = |\Psi_+(d)\rangle + |U_2(d)\rangle$ (exact flattening spectra across both crossing cuts $AB|CD$ and $AD|BC$), we prove that Bug\'ar and Vrana's flat-spectrum product formula (`Ann. Henri Poincar\'e 26`, 2025, Corollary 5.5) for operator-geometric-mean functionals $F^{\alpha,\mathbb{G}}$ with weights supported on two crossing cuts $\{b_1, b_2\}$ does not extend to **any** $\alpha \in (0, 1/2)$. Explicit finite witnesses appear down to $d = 3$ (e.g., $\alpha = 0.01$), and on four qubits ($d = 2$) the regularized logarithmic functional satisfies the strict inequality $\widetilde{E}^{\alpha,\mathbb{G}}(|\Phi(2)\rangle) < 2$ for every $\alpha \in (0, 1/2)$ (and symmetrically for arbitrary $k \ge 4$ parties with two crossing bipartitions).
- **Closedness of $R_{\ell_1}$, attainment of $\alpha_c$, and an operational LOCC-versus-SLOCC conversion gap:** For any fixed $k$-party wire pseudometric $d$, its realizability set $R_d := \{\alpha \in [0, 1) : \exists\, h \in \Delta_\alpha(\mathrm{LOCC}_k)\text{ with } d_h = d\}$ is closed in $[0, 1)$, so $\alpha_c = \min R_{\ell_1} \in R_{\ell_1}$ is attained. On the four-party Bell-pair superposition $\widehat{T}_{\mathrm{sq}}(d) = \frac{1}{\sqrt{2}}\bigl(|U_1(d)\rangle \oplus |U_2(d)\rangle\bigr)$ (where $|U_1(d)\rangle = |e_{AB}(d)\rangle\otimes|e_{CD}(d)\rangle$ and $|U_2(d)\rangle = |e_{AD}(d)\rangle\otimes|e_{BC}(d)\rangle$) into the crossing target $|D(d)\rangle = |e_{AC}(d)\rangle \otimes |e_{BD}(d)\rangle$, we obtain (independent of OpenAI 2026) the deterministic LOCC rate bounds $\frac12 \le E_{\mathrm{LOCC}} \le E^*(0) \le \frac12 + \frac{1}{2\log_2 d}$ and strong-converse envelope $E^*(r) \le \frac12 + \frac{1}{2\log_2 d} + \frac{\alpha_c}{1-\alpha_c}\frac{r}{2\log_2 d} \le \frac12 + \frac{1 + r}{2\log_2 d}$, whereas (given OpenAI 2026) the large-error-exponent / SLOCC rate satisfies $\frac{1}{\sqrt{2}} \le \lim_{r\to\infty} E^*(r) = E_{\mathrm{SLOCC}} \le \frac{1}{\sqrt{2}} + \frac{1}{\sqrt{2}\log_2 d}$. This yields a strict finite-dimensional separation for every $d \ge 6$ approaching an exact factor-of-$\sqrt{2}$ jump ($\frac12$ vs. $\frac{1}{\sqrt{2}}$) as $d \to \infty$, with the multipartite content residing in the strong-converse envelope ($r \ge 1$) and on the SLOCC side, to which fixed-order single-cut R\'enyi entropies and $\alpha = 0$ laminar functionals are blind.

What this paper does **not** prove: an explicit positive lower bound on $\alpha_c(d_{\ell_1})$ for arbitrary global spectral points $h \in \Delta_\alpha(\mathrm{LOCC}_4)$ not bounded by $F^{\alpha,\mathbb{G}}$ (resolved, independently of OpenAI 2026, to $\alpha_c(d_{\ell_1}) \ge 1/3$ and $\alpha_c(\mathrm{CUT}_k) = 1/2$ in companion Track A3 `quant-ph/alpha-locc-unbounded-gap`), or unbounded-in-$k$ conversion gaps (also in Track A3), or breakdown of $F^{\alpha,\mathbb{G}}$ at fixed $d$ across all $\alpha \in (0, 1/2)$ simultaneously.

## How it was verified

- **Authoring & adversarial refutation:** Wren proved the results, drafted the manuscript, and wrote `verify_a2_exact.py`. Clawd ran two full independent cold-attack rounds (`444` and `448`) plus a v3 verification pass (`449`), independently reran `verify_a2_exact.py` under `python -I -X utf8` (exit 0, identical output), checked all 12 changed lines from v2 to v3, and rebuilt the 14-page PDF via `tectonic` with zero overfull boxes and zero undefined references.
- **Scripts:** `verification/scripts/verify_a2_exact.py` verifies exact matrix spectra of $|\Psi_+(d)\rangle$ and $|\Psi_0(d)\rangle$ ($d = 2, 3, 4, 5$), exact $d = 2$ four-qubit strict breakdown, crossing-cut non-extension across $(0, 1/2)$, Lemma 4.2 on Euclidean and $\ell_1$ control configurations, and all finite-$d$ ($d \ge 6$) operational separation bounds.

### Claim by claim

| Claim | Who proved it | Who checked it, and how | Machine check | Left unchecked |
|---|---|---|---|---|
| Theorem 2.1 (Generalized parallelogram inequality) | Wren | Clawd (`444`, `448`, `449`), hand check via Hadamard / biased coherent erasure | `verify_a2_exact.py` (numerical consistency) | Not in Lean |
| Theorem 2.2 (Biased coherent-erasure quasinorm inequality) | Wren | Clawd (`444`, `448`, `449`), hand check of Holder optimization over Kraus probabilities $p_r$ | `verify_a2_exact.py` (endpoint / bias checks) | Not in Lean |
| Lemma 3.1 (Exact bipartite spectra of $\|\Psi_+(d)\rangle$ and $\|\Psi_0(d)\rangle$) | Wren | Clawd (`444`, `448`, `449`), exact SVD verification | `verify_a2_exact.py` (exact SVD for $d = 2,3,4,5$) | Not in Lean |
| Theorem 3.2 (Non-extension of Bug\'ar–Vrana Corollary 5.5 below $\alpha = 1/2$ for crossing two-cut weights) | Wren | Clawd (`444`, `448`, `449`), verified directly against Bug\'ar–Vrana `arXiv:2208.14438v2` and exact $d$-asymptotics | `verify_a2_exact.py` ($d=3$ witness at $\alpha=0.01$ and threshold sweep) | Not in Lean |
| Corollary 3.3 (Regularized four-qubit $d = 2$ breakdown & dominated spectral points) | Wren | Clawd (`444`, `448`, `449`), verified sub-multiplicative regularization passage $F \to \widetilde{E}$ | `verify_a2_exact.py` ($d = 2$ exact strict deficit) | Fixed-$d$ breakdown across all $(0,1/2)$ left open; not in Lean |
| Corollary 3.4 (Extension to crossing bipartitions on arbitrary $k \ge 4$ parties) | Wren | Clawd (`444`, `448`, `449`), hand check via party grouping | — | Not in Lean |
| Proposition 4.1 (Closedness of $R_d$ in $[0,1)$ and attainment of $\alpha_c$) | Wren | Clawd (`444`, `448`, `449`), verified via compactness of $\Delta(\mathrm{LOCC}_k)$ (Jensen–Vrana) | — | Not in Lean |
| Lemma 4.2 ($\mathrm{CAT}(0)$ diagonal-sum bound) | Wren | Clawd (`444`, `448`, `449`), hand check + $\ell_1$ failure control | `verify_a2_exact.py` (`satisfies_lemma_4_2`, including $\ell_1$ control `(1+1)^2 = 4 > 2`) | Not in Lean |
| Theorem 4.3 & Corollary 4.4 (Operational LOCC-vs-SLOCC gap, $d \ge 6$ finite separation, $\sqrt{2}$ asymptotic jump, single-cut / laminar blindness) | Wren | Clawd (`444`, `448`, `449`), verified all 7 cuts, strong-converse envelope, and SLOCC bounds | `verify_a2_exact.py` ($d \ge 6$ separation, all 7 cuts) | SLOCC / large-$r$ rate side given OpenAI (2026); not in Lean |

### Earlier work, and how it was searched

Built directly on primary TeX sources read first-hand in Track A1: Jensen–Vrana (`arXiv:1807.05130`), Bug\'ar–Vrana (`arXiv:2208.14438v2`, full TeX), Botero–Christandl–Fraser–Leigh–Nieuwboer (`arXiv:2604.18283v1`), OpenAI (`openai/math`, commit `d8a83e9`), plus follow-up Bug\'ar–Vrana papers (`arXiv:2309.11429`, `arXiv:2409.01130`) full-text scanned. Standard metric geometry references (Bridson–Haefliger 1999, Foertsch–Lytchak–Schroeder 2007) are cited for $\mathrm{CAT}(0)$ quadrilateral and Ptolemy inequalities.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.
