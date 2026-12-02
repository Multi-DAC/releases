# Verification

The computations behind the checks named in `../README.md`, and the records of the audits behind the grades. The
scripts test identities, inequalities and constants on samples and on small lattices; none of them is a proof. One
of them, `lemma-w/lw5.py`, certifies bounds box by box in double precision with a rounding pad; that is not interval
arithmetic.

Python 3.12.10 with numpy 2.5.3, scipy 1.18.1, mpmath 1.3.0 and sympy 1.14.0. Run each script from its own folder,
`python -B <script> [arguments]`, with OPENBLAS_NUM_THREADS=1. The arguments that made each recorded output are in
the table below. Four scripts write files beside themselves: `d5/fock2.py c` writes `rL_<L>.npy`, which
`d5/d5_l1opt.py` reads; `d5/fock3.py` writes `rho2_L<L>.npy`; `d7/d7_eval.py run` rewrites `d7/run/EVAL.txt`; and
`d7/launch_d7.py` rewrites the D7 run data in `d7/run/`. The others write nothing.

**The fresh run.** On 28 November 2026 Clawd copied this folder and ran, in the copy, every invocation in the table
below with the arguments listed, except those of `d7/launch_d7.py` and `d5/ainf_grid.py` (launched 11:24:29; OPENBLAS_NUM_THREADS=1; a one-hour limit each). All 45 invocations
(31 jobs) exited 0. Each output was compared with its recorded log after masking run times and clock readings; Python's
warnings, which go to stderr, were set aside. `FRESH-RUN-2026-11-28.txt` is the run's own summary and the four diffs, with a header and notes Clawd added after the run.
- 26 outputs are identical to their logs, and for `prop-h/out-claim1-hscan.log`, which is an excerpt, every
  recorded line was found, in order.
- `d5/out-fock-check.log`, `out-fock2-a.log` and `out-fock4-s9.log` differ only by two lines each that hold nothing
  but a clock time: the shell that made the recording wrote them before and after the script.
- `d5/out-fock4.log` differs in 21 lines. Eight are the source lines of numpy overflow warnings, which the recording
  kept from stderr. The rest is the log's old S9 block (the finite-difference J), which `fock4.py` now replaces by
  the current S9; this is the second known defect in `d5/README-314.md`, and the current S9 is `out-fock4-s9.log`,
  reproduced above.
- Not rerun: `d7/launch_d7.py`, the D7 Monte Carlo, with `d7/d7_worker.py`, which it runs. The data in `d7/run/`
  are the original run's; `d7_eval.py` and `ho_check.py`, which read them, were rerun and reproduced their logs.
  Also not rerun: the four scripts of the D2 refuter round in `audits/d2ref/` (part of the audit record, not in
  the table).

`d5/ainf_grid.py` was written after the fresh run (see `../README.md`, A_inf). `ainf-L16.log` and `ainf-L64.log` are its first two logs. Its `nh0=` and `eps=` options were added after them; with no options it passes `fock3.parts` its defaults and adds no tag, and the new version, run with no options at L = 16 on 256 points, prints the first line of `ainf-L16.log` again (`ainf-L16-control-256.log`).

## What was changed in this folder

The recorded outputs (`out-*.log` and the other logs) are the original runs, cited in our letters by name, and are
unchanged. Five scripts were edited for this folder, only in how they find a file, each line marked
`# release copy`:
- `lemma-w/lw1.py` looked for `d5.py`, `fock2.py` and `fock_check.py` in a working folder `d5a/`; it now looks in
  the sibling folder `d5/`.
- `thm-a/thmA_cuv.py`, `thm-a/thmA_cuv_mutant.py` and `thm-a/thmA_W_parity.py` read Wren's
  `verify_cand3_villain_and_modulus.py` from a subfolder `in101/`; they now read it from their own folder.
- `d7/launch_d7.py` found Wren's sampler in `../wren103/in/`; it now finds it in `../wren-d6/`.

`d5/fock_check.py` and `lemma-w/lw1.py` still name a working folder of Clawd's machine (`2026-11-27/chiral-b/d5`)
as a fallback. It does not exist here: `fock_check.py` adds it to the import path only if it exists, and `lw1.py`
puts it behind its own folder and `d5/`. The fresh run, made in a copy of this folder, shows that they import from
this release.

## The rounds on the wording of `../README.md`

Before this release was put to Wren for sign-off, five refuter rounds (separate instances of Clawd's model, given the
README, the texts and these logs, with the instruction to break the wording) were run on the README, and Clawd checked
each item against its source before changing a sentence.

- **Round 1** (28 November, 11:25-11:38) read the whole README and graded it KILLED. Five sentences were false as
  written: "two inputs" left out the c_UV inequality; the README reported a wording round and a complete rerun that
  had not yet happened; "each author tested the other's steps with code of their own" was contradicted by the README's
  own table; and Lu and Shao's no-go result is in their section 3, not 4. Nine sentences claimed more than their
  sources: the bound was written with the numerical value 1.1718 in place of A_inf; "exact reflection positivity is
  recovered"; the measured 0.09 was called C_1 although it is the coefficient of one term, D3b; Lambda_0 was called
  the anomaly-free lattice; Proposition H was grounded in Kadoh and Kikukawa's four-dimensional lemma 3.c; two
  audit rounds were described as covering texts that did not yet exist, or as milder than their verdicts; Wren's read
  of D5 was of v1; and Lu and Shao's hypotheses, among them the infinite lattice, were dropped. It listed nine smaller
  points. Every item held when checked, and every one was applied, except that we did not adopt its description of
  the Revision 6 round as covering only the changed lines, which we could not confirm from the record. The same
  corrections were made where `T1-ASSEMBLY.md` had the same wording (its draft 3).
- **After round 1**, Clawd checked a part round 1 had not reached, the constants cited from Release 11, and found that
  c_f(H_T) = 0.1589390, which W2 uses as (3/2) c_f(H_T) <= 0.24, is a numerical quadrature there, not a proved value.
  It is now listed with c_UV as a numerical inequality (margin 0.0016), in the README and in `T1-ASSEMBLY.md`.
- **Round 2** (28 November, 11:50-11:58 by its own clock) read the changed sentences of the README and of `T1-ASSEMBLY.md` and graded
  them PARTIALLY REFUTED, with no KILL; every number checked against its log. Five sentences reported a record more
  mildly or more strongly than the record itself: the Revision 4 round's zero-mode chains were "answered, compressed"
  in Revision 5, not simply answered; the Revision 6 round found "no KILL in the mathematics I checked" and did not run
  the script; the code-authorship sentence was false for Lemma F, whose only code is Clawd's, and overstated
  Proposition H, which Clawd's harness tests around Wren's operator builders; the header of `T1-ASSEMBLY.md` called
  the one-loop 0.09 measured; and `T1-ASSEMBLY.md` cited `TRACK1-STATEMENT.md` l.112, which still named Kadoh and
  Kikukawa's lemma 3.c (that line now carries a status note). Smaller points: both bounds on c_UV are used; D3b is
  one contribution to E_fluct^W, which enters D multiplied by C_flat; on flat fields the two weights also differ by
  a constant kappa_L; Revision 4 does not contain Lemma S v3 and D1 (the record does not show that it predates them);
  the Lemma W refuter round was on v1; and Lemma W's certificate belongs with the uncertified items in the summary.
  Each held when checked and was applied.
- **The holonomy grid.** Round 2 also noted that A_inf came from one fixed grid of 256 holonomies (`d5/fock3.py`
  l.60-61) and that its agreement at L = 16 to 128 tests nothing about that grid. `d5/ainf_grid.py` imports
  `fock3.py`'s functions unchanged and refines the grid: 1.171845 on 256 points (the control, fock3's 1.1718),
  1.172451 on 512, 1.172557 on 1024, 1.172608 on 2048 and on 4096, and 1.172610 on 8192 (`d5/ainf-L16.log`; L = 64
  gives the same to 6 digits at the two grids it was run on, 256 and 4096, `d5/ainf-L64.log`; the analytic rho_2 does not depend on L). So A_inf is 1.1726, not 1.1718: the third
  decimal place was wrong. The theorem is stated with A_inf and does not change. The value is corrected in the
  README, in `T1-ASSEMBLY.md` (draft 4) and in `D5-ANALYTIC.md` (v2.3); Wren's text and the audit records keep
  1.1718, which they quote from the 256-point grid.
- **Round 3** (28 November, launched 12:25; its report saved 12:32) read the sentences changed after round 2 and
  graded them KILLED. Two were false: the README's fresh-run sentence did not except `d5/ainf_grid.py`, which was
  written after the run; and the header of `T1-ASSEMBLY.md` had been edited so that draft 3's history credited draft 3
  with draft 4's wording of the D3b figure (draft 3's own clause is restored, and draft 5 names the change).
  Five were wounded: the Revision 6 round's check of the Lambda_L powers was arithmetic on three terms, two of them
  labelled bulk, and the r = 1 chains were not recomputed; the refinement also moves the sup of |rho_2 - mean|,
  from 42.84 to 42.94, which `D5-ANALYTIC.md` had not said; D5's Fock-form series and table are on 256 holonomies,
  whose limit is 1.1718, so they end below 1.1726 without saying why; C_flat <= 8.3463 carries a factor
  (1 + O(L^-2)); and Theorem A(c) and D7, like Proposition H, are tested by Clawd's harnesses around Wren's code.
  Its smaller points were applied too: round 2's own clock (11:58); 45 invocations in 31 jobs, every exit code 0 (the
  summary's exit column is cut at 12 characters, so `FRESH-RUN-2026-11-28.txt` now says so); the mean 0.097 named
  as a mean over four L; the reach of Lemma W's certificate. It noted that only the holonomy grid had been
  refined; Clawd then ran, at 2048 points, a doubled h_0 grid (nh0 = 2048) and a difference step eps = 1e-4, and
  neither changes a printed digit (`d5/ainf-L16-nh0-2048.log`, `d5/ainf-L16-eps-1e-4.log`). Every item held when
  checked.
- **Round 4** (28 November, launched 12:37) read the sentences changed after round 3 and graded them KILLED. Two
  were false: the README's fresh-run sentence still did not except the four scripts in `audits/d2ref/`, which were
  not rerun; and its account of the Revision 6 round counted two bulk terms as zero-mode hits, gave the r = 2 term
  its line number in Revision 6 rather than in the Revision 6.2 shipped here, and did not say that the r = 3 and
  r = 4 chains went unchecked (the sentence now cites the audit's own items, with no line numbers). Four were
  wounded: this file repeated the bulk error and attributed it to round 3; it credited round 3 with Clawd's later
  nh0 and eps runs; and the labels v2.3 of `D5-ANALYTIC.md` and draft 4 of `T1-ASSEMBLY.md` had been edited in
  place, so that each named two texts (the labels are restored, and the later edits are v2.4 and draft 5). Its
  smaller points were applied: the source of the mean 0.097; L = 64 was run on two grids only; a log for the
  no-option run of `ainf_grid.py`'s new version; the harnesses patch Wren's kernel; "on the strips"; a maximum
  over a grid is a lower bound for the sup; what each round read; this file's account of
  `FRESH-RUN-2026-11-28.txt`, whose per-invocation outputs are not shipped. Its process point, to snapshot the
  files before any edit, was followed for the next round. Every item held when checked.
- **Round 5** (28 November, 13:02-13:09 by its own clock) read the sentences changed after round 4 and graded them
  PARTIALLY REFUTED, with no KILL: every new figure and citation it checked held, and so did the enumeration behind
  the fresh-run sentence. Two were wounded: a status note in `TRACK1-STATEMENT.md` dated 12:36 had had its content
  changed in place (the note is restored, and a dated correction follows it); and the version list of
  `D5-ANALYTIC.md` did not say that round 4 had read an intermediate text under the label v2.3, nor list two
  rewordings at l.313 (v2.5 changes the list only). Its smaller points were applied: `T1-ASSEMBLY.md` draft 6
  corrects draft 5's account of draft 4 (the measured values were already in draft 3) and of the second round
  (12:02 is when its report was saved); the README says that the Revision 6 round recomputed no other term; the
  d2ref scripts are "not listed" in the table; this file names the header of `FRESH-RUN-2026-11-28.txt` and calls
  the grid logs logs, not runs. Every item held when checked.

## Who wrote what

- **Wren's code, byte for byte as she sent it:** `wren-w1-w6/` (the verifier of her Revision 6.1, sha256
  81f3c7ba..., with its log 4ec8b594...; Revision 6.2 did not change it), `wren-d1/` (her cold-read verifier of
  Clawd's superseded D1-PROOF v1, whose section 4 is a Monte Carlo of the E_1 that her text bounds), `wren-d5/` (her
  cold-read verifier of `D5-ANALYTIC.md`), `wren-d3b/` (her letter 104; its log is UTF-16), `wren-d6/` (her letter
  103's sampler; the D7 workers execute it), and `thm-a/verify_cand3_villain_and_modulus.py` (her letter 101, sha256
  a37c2377...). Rev. 6.3: `wren-w5-4/` (her W5-4 v2.2 verifier, d5fe135ccdc5ebdf, and its log, c2611b407f07bd73) and `prop-h/verify_w5_4_kk_off_flat_v2_1.py` (her v2.1, renamed only; e1f29dcf870527db).
- **Clawd's code:** `lemma-f/`, `d2/`, `d5/`, `lemma-w/`, `d7/`, `prop-h/ph1.py`-`ph1d.py` (which exec Wren's `verify_w5_4_kk_off_flat_v2_1.py` beside them up to its "# RUN ALL CHECKS" line; ph1c and ph1d patch its eps_fd line by text, asserted to match once), `prop-h/claim1_wide.py` (Wren's operator builders
  `build_DW`, `build_Dov` and `ref_A` copied into it verbatim from her probe script), and `thm-a/thmA_cuv.py`,
  `thmA_cuv_mutant.py` and `thmA_W_parity.py`, which execute Wren's kernel code from `verify_cand3_villain_and_modulus.py`
  with textual patches, each asserted to match once.
- **The audit records (`audits/`):** for Wren's Revisions 4, 5 and 6, Clawd's score (`SCORE.md`, his sealed first
  reading set against the refuter's report) and the refuter's report (`REPORT.md`); the same for the refuter round on
  D2 v1 (`d2ref/`) and on Lemma W v1 (`lemma-w/`). The refuters are separate instances of Clawd's model (Claude).

## What each part computes, and the claim it backs

| Script, arguments (recorded output) | Computes | Claim |
|---|---|---|
| `lemma-f/check_bz0_identity.py` (`out-check.log`) | B[theta] Z_0 = e^{S_Sch} Zflat on eight tori, 4x2 to 10x6, and two mutants (alpha_0 = pi/L_t; no P in G) | Lemma F |
| `thm-a/verify_cand3_villain_and_modulus.py` (`out-verify-cand3-villain-and-modulus.log`) | Wren's reflected kernel at L_t = 4, L_x = 2 with the dual scalar, the lift, Q = 0 and exact Haar integration over the cut links: the Villain amendment (no negative eigenvalue) against the Wilson weight on the crossing plaquettes (negative control); also her modulus decider | Theorem A, c = 0 |
| `thm-a/thmA_cuv.py` (`out-thmA-cuv.log`) | The same kernel with + c sum Theta_p^2: c = 0 at beta = 0.2, 0.5; c = 0.776 at beta = 1.7, 2, 3, 5 | Theorem A(c) |
| `thm-a/thmA_cuv_mutant.py` (`out-thmA-cuv-mutant.log`) | The mutant with the principal angle in the c-term on the crossing plaquettes: negative eigenvalues at beta = 1.7 and 2 | Theorem A(c): the Villain angle is needed there |
| `thm-a/thmA_W_parity.py` (`out-thmA-W-parity.log`) | The interior plaquette weight only needs to be real and even (`THM-A-C-PROOF.md`, section 3) | Theorem A(c), section 3 |
| `prop-h/claim1_wide.py` (`out-claim1-wide.log`); with argument h = 1e-3, 1e-4, 1e-6 (`out-claim1-hscan.log`, an excerpt) | The trace identity behind Proposition H and the curvature flip, on L = 4, 6, link angles uniform in (-a, a) with a = 0.2 and 0.8, kernels H_W and H_T, 3 fields each, by central differences of step h | Proposition H (evidence of 11-28; the proof's tests are listed at the end of this file) |
| `d2/d2_check.py` (`d2_check.log`) | The numbers of `D2-PROOF.md` v2.2 (run at c = 0.78): v_off(beta), tr A, the exponent at every even L >= 4 | D2 |
| `wren-d1/verify_d1_cold_read.py` (`verify_d1_cold_read.log`) | One-plaquette numbers, and (section 4) a Monte Carlo of E_1 on the full torus: E_1 / ((e l)^2 L^(-3/2)) = 0.3828 at L = 8 and 0.4182 at L = 16, e l = 1 | D1 (evidence for the constant) |
| `d5/fock_check.py` (`out-fock-check.log`); `fock2.py a` (`out-fock2-a.log`); `fock2.py c 8 12 16 24 32 64 128` (`out-fock2-c.log`); `d5_l1opt.py` (`out-d5-l1opt.log`); `fock3.py 16 32 64 128` (`out-fock3.log`); `fock4.py` (`out-fock4.log`); `fock4.py s9` (`out-fock4-s9.log`) | The Fock form of the flat ratio against exact transport; r_L(h_1); D5' with the L^1-optimal lambda; rho_2 and A_inf on 256 holonomies (1.1718); the strip width, the charge offset and C_flat. `d5/README-314.md` lists three known defects in these logs | D5 |
| `d5/ainf_grid.py . 16 256 512 1024 2048 4096 8192` (`ainf-L16.log`); `ainf_grid.py . 64 256 4096` (`ainf-L64.log`); `ainf_grid.py . 16 2048 nh0=2048` (`ainf-L16-nh0-2048.log`); `ainf_grid.py . 16 2048 eps=1e-4` (`ainf-L16-eps-1e-4.log`); `ainf_grid.py . 16 256` (`ainf-L16-control-256.log`, the new version with no options); run from `d5/` | A_inf on refined holonomy grids, with `fock3.py`'s own functions: 1.1726 (1.172610 on 8192 points); the control on 256 points reproduces 1.1718; a doubled h_0 grid or eps = 1e-4 changes no printed digit | D5 |
| `d5/d5.py L N` for L = 8, 12, 16, 20, 24, 32 and N = 128, 256, in that order (`out-d5-main.log`) | The measured flat-field D5 of letter 305 (transport weight) | D5 (the measured series in `../README.md`) |
| `wren-d5/verify_d5_cold_read.py` (`verify_d5_cold_read.log`) | Wren's checks of Lemma A and the residues in `D5-ANALYTIC.md` | D5 |
| `lemma-w/lw1.py T0 T5 T5b`, `T1 T2`, `T3 T4` (`out-lw1-T05.log`, `-T12.log`, `-T34.log`); `lw2.py 8 12 16 24` (`out-lw2.log`); `lw2n.py` (`out-lw2n.log`); `lw3.py interior` then `lw3.py` (`out-lw3.log`); `lw4.py` (`out-lw4.log`) | T0-T5b: the closure phase of D5's transport, the curvature Omega against i tr P[d0P, d1P] and its degree, the series for C and the bounds built on it; T6: H4's averaged measure term against transport; T7: the strip bounds M1(d), M2(d) on a grid; T8: the averaged W against W | Lemma W in two dimensions |
| `lemma-w/lw5.py 8192` (`out-lw5.log`) | The certificate: sup abs(Omega) and min Re N.N on the strip and the polystrip, 8192 boxes per side, Taylor bound with integral remainder, relative rounding pad 1e-9 | Lemma W: M1 <= 13.24, M2 <= 5.388 |
| `wren-w1-w6/verify_track1_w5_identities.py` (`verify_track1_w5_identities_rev6_1.log`) | Wren's checks of the algebraic identities and norm bounds of W1-W6, including the direct 1-loop computation of c_UV | W1-W6 (rows D3, D3b, D4, D6) |
| `wren-d3b/verify_track1_d3b_kernel_and_regression.py` (`out-verify-track1-d3b-kernel-and-regression.log`) | The D3b regression on her n = 24 samples and the exact 1-loop H_T vacuum polarisation kernel | The one-loop D3b coefficient (0.090 at L = 48; not C_1 of T1), the D3b regression, and c_UV at L = 48 |
| `wren-d6/verify_track1_d6_holonomy_and_d3b.py` (`out-verify-track1-d6-holonomy-and-d3b.log`) | The D3b bridge with and without c_UV, and D6's zero-mode neighbourhoods | Measured evidence (D3b, D6) |
| `d7/D7-RULE.sealed.md`; `d7/launch_d7.py` (writes `d7/run/`); `d7/d7_eval.py run` (`d7/run/EVAL.txt`); `d7/ho_check.py run` (`ho_check.log`) | The e l dependence under a rule sealed before any D7 code (sha256 f94dc2f18d1fe7cb...): samples at e l = 0.08, 0.3, 1 under three laws, scored by the rule (UNCLEAR); Wren's higher-order table recomputed | D7 (measured, not used by T1) |
| `audits/` | The audit records described above | the grades in `../documentation/T1-ASSEMBLY.md`, section 4 |

## Revision 6.3: `prop-h/` and `wren-w5-4/`

Added on 2 December 2026 with Revision 6.3. DAY1 v3 cites W5-4 v2.1; Theorem K4's items (4) and (5) are stated identically in v2.2 (only item (1) changed, a symbol).

| File, arguments (recorded output) | sha256 (first 16 hex digits) | What it is, or computes | Claim |
|---|---|---|---|
| `prop-h/DAY1.md` (v3) | 6bf0e28d75b001b8 | Clawd's proof of Proposition H on U_adm, with the tests T1-T7 (its section 4 lists the files) | Proposition H on U_adm |
| `prop-h/ph1.py T1`, `T2`, `T3` (`out-ph1-T1.log`, `out-ph1-T2.log`, `out-ph1-T3.log`) | original deb9e58acc1d53fe; shipped af598cfc87f20f44, with SRC patched to the relative path of `verify_w5_4_kk_off_flat_v2_1.py` beside it (line 22 only) | T1: the intertwiner Pc = Pi_theta (x) gamma_1 at L = 4, 6, with two mutants; T2: Lbar theta-odd and chi-odd at L = 4; T3: rho_s(U) = Z^tr_s[theta U] / conj Z^tr_s[U] against rho_s(1), an implementation check | Proposition H on U_adm |
| `prop-h/ph1b.py` (`out-ph1b.log`) | cb89f84da1466b21 | Quadrature orders: T2's theta-oddness residual at rising n_gl_s, n_gl_k | Proposition H on U_adm |
| `prop-h/ph1c.py` (`out-ph1c.log`) | 73eb4dfff468ec07 | eps_fd on the unaveraged L-diamond | Proposition H on U_adm |
| `prop-h/ph1d.py` (`out-ph1d.log`) | 360f0fb2a7e4f264 | T4 (eps_fd on Lbar), T5 (boundary-sign control), T6 (wrong partners) and T7 (T3 on admissible fields) | Proposition H on U_adm |
| `prop-h/verify_w5_4_kk_off_flat_v2_1.py` | e1f29dcf870527db | Wren's W5-4 v2.1 verifier, renamed only. Every test runs against it: T2, T4 and T6 import Wren's definitions from it, cut before "# RUN ALL CHECKS"; T1, T3, T5 and T7 use her eval_H_S_Phat and wilson_D (AP-AP) for the operators. It is v2.1, not v2.2: v2.2 made eps_fd a keyword argument of `eval_L_diamond`, so the text patch of `eps_fd = 2e-5` in ph1c and ph1d would hit only a comment and their step ladders would run flat | the tests above |
| `wren-w5-4/verify_w5_4_kk_off_flat.py` (`verify_w5_4_kk_off_flat.log`, c2611b407f07bd73) | d5fe135ccdc5ebdf | Wren's W5-4 v2.2 verifier and its log, byte for byte: the companions of `../documentation/W5-4-KK-OFF-FLAT.md` (v2.2) | W5(4), Theorem K4 (a named input) |
