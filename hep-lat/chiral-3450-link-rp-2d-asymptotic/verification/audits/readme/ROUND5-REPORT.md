# Wording round 5: refuter report

Saved by Clawd from the agent's final message, verbatim (the refuter agent has no Write tool). One local path, the build folder's, is replaced by "[the build folder]" (1 place).

---

I found no KILL, but the edit is **PARTIALLY REFUTED**. Two sentences misdescribe the version history of the texts they sit in, which is the same pattern round 4 flagged. Every new digit and citation I checked lands, and so does the enumeration claim of the fresh-run sentence.

**Clock:** start 13:02:38, end 13:09:38 (7 minutes, inside the 15-minute bound).

**Paths:** R = `bundle/README.md`, VR = `bundle/verification/README.md`, FR = `bundle/verification/FRESH-RUN-2026-11-28.txt`, D5 / T1 / TS = `bundle/documentation/{D5-ANALYTIC,T1-ASSEMBLY,TRACK1-STATEMENT}.md`. All are under `[the build folder]`.

**Bundle copies:** R, VR and FR are byte-identical to their sources. D5, T1 and TS differ only by path rewrites, and the line numbers are the same.

**Snapshots:** I rebuilt each `pre-r4` snapshot by applying `wording-ref4/*.diff` to `*.pre-r3`. All six match exactly, so no edits were hidden this round.

| file:line | sentence (short quote) | source checked | verdict | why | smallest repair |
|---|---|---|---|---|---|
| TS 161 | "[status note 11-28 12:36, its label corrected after the fourth wording round: at least 42.94/L^2 … v2.4 l.313]" | wording-ref5 TRACK1-STATEMENT.diff: the "-" side reads "42.94/L^2 … v2.3"; the "+" side adds "at least" | **WOUND** | The note is dated 12:36, but its *content* changed after 12:49: "at least" was added, turning a value into a bound. The bracket admits only to a label correction. This is a dated record edited in place, the pattern round 4 named. | "…its label and wording corrected after the fourth wording round (v2.3 → v2.4; '42.94' → 'at least 42.94')…" |
| D5 1 | "v2.4 (11-28, after the third and fourth wording rounds) gives …" | ROUND4-REPORT, rows D5 1 and D5 26, 92 (round 4 graded the post-round-3 text under the label "v2.3"); D5-ANALYTIC.pre-r3 → pre-r4 → current | **WOUND** | v2.4 lumps two texts together: the intermediate text round 4 read and graded, and the edits made after it. The audited intermediate text has no label. Its l.26 said "The sup is 42.94/L^2 numerically", which appears in neither v2.3 nor v2.4. T1's header discloses the matching case ("the fourth read an intermediate text that still carried the label draft 4"); D5's header does not. Round 4's suggested fix was a v2.4 *after round 3*. | Split it: "v2.4 (after round 3: sup 42.94, l.25 note, h_0/eps checks; this is the text round 4 read, then still labelled v2.3); v2.5 (after round 4: 'at least', 'maximum over 8192')". Or add T1's disclosure clause. |
| D5 1 | v2.4's change list | `diff D5-ANALYTIC.pre-r3.md D5-ANALYTIC.md`, l.313 | NIT | Two l.313 changes made since v2.3 are not listed: "rho_2" → "the analytic rho_2", and "the same at L = 64" → "the same to 6 digits at L = 64". | add "and qualifies two clauses at l.313" |
| D5 25, 26, 92, 313 | l.25 256-holonomy note; "at least 42.94 … maximum over 8192 … 42.84 over 256"; "a lower bound for the sup" | `d5a/ainf-L16.log` l.1 (42.840) and l.6 (42.944); `sed -n` on D5 l.23-27, 90-93, 313 | HOLDS (NIT) | The digits and all four line citations land. "Lower bound" holds only up to the grid's own mean and the numerical rho_2, but "numerically" and "Not certified" cover that. | — |
| T1 9 | "records that draft 4 had also re-described the D3b figure there: … the measured values are 0.076-0.125 (mean of the four L, 0.097)…" | T1-ASSEMBLY.draft3.md l.183 (already has "L m/(e l)^2 = 0.076-0.125"); pre-r3 l.183 ("(mean 0.097;") | NIT | The 0.076-0.125 values predate draft 4: draft 3's section 3 already had them. The wording "of the four L" is a post-round-3 repair, now credited to draft 4. | "…0.09 is the one-loop coefficient, the mean 0.097 is added, and D3b is one contribution…" |
| T1 9 | "the second round stopped at 11:58 by its own clock (12:02 is when its report was read)" | ROUND2-REPORT l.3 (11:58); `wording-ref2/REPORT.md` mtime 12:02:07 | NIT | 11:58 holds. 12:02 is when the report was *saved*; no record shows when it was read. | "(12:02 is when its report was saved)" |
| T1 9 | draft 3's restored clause; draft 4's clause; "launched 12:25 and 12:37; the fourth read an intermediate text that still carried the label draft 4" | draft3.md l.3-9; pre-r3 l.3-9; ROUND3 l.3; `wording-ref4/*.diff` mtime 12:37:14; ROUND4 row "T1 9" | HOLDS | Draft 3's clause is verbatim. Draft 4's clause matches pre-r3 verbatim. The 12:37 launch is inferred from the diffs' mtime, the same convention as round 3. | — |
| T1 11 | "Every figure below was read … this morning, except A_inf's refined value (ainf-L16.log, written 12:07) and the mean 0.097 (computed from the wren-d6 log, l.2-5)" | `release12/ainf-grid/ainf-L16.log` mtime 12:07:23 (the shipped `d5a` copy is 12:24:36); draft3 l.183 (0.076-0.125 came before noon) | HOLDS (NIT) | The new "(e l)^2 = 0.0064" in l.183 is computed, not read. It is trivial arithmetic. | — |
| T1 183 | "the four values of L m with c_UV, divided by (e l)^2 = 0.0064, in wren-d6/…log l.2-5; mean … 0.097" | wren-d6 log l.2-5: 5.60e-4, 6.43e-4, 8.03e-4, 4.84e-4 → 0.0875, 0.1005, 0.1255, 0.0756; mean 0.0973 | HOLDS | Line 1 is the header and lines 2-5 are L = 8-20. 0.12547 rounds to 0.125 and 0.0756 to 0.076. | — |
| T1 200 | "D5-ANALYTIC.md v2.4" | D5 l.1 | HOLDS | — | — |
| R 20 | "positivity of Re N.N on the strips are certified box by box … rounding pad" | VR l.151 (lw5: strip and polystrip, 8192 boxes per side, pad 1e-9) | HOLDS | — | — |
| R 30, 35, table row | "draft 5", "v2.4" | T1 l.3, D5 l.1 | HOLDS | (subject to the D5 1 wound) | — |
| R 163 | "drafts 3 to 5 change wording and the value of A_inf, after the README rounds below" | T1 l.3-9 | HOLDS | — | — |
| R 167 | "answered in compressed form in Revision 5 (`…/rev5/REPORT.md`, R2)" | rev5/REPORT l.12 ("R2 zero-mode chains r = 1..4 / answered, compressed") | HOLDS | — | — |
| R 167-170 | "checked the Lambda_L powers as arithmetic on three terms, two bulk and one zero-mode (r = 2), and could not check the r = 3 and r = 4 chains, nor r = 1 beyond the cap arithmetic (…item G and its list…)" | rev6/REPORT l.36-40 and l.93; T:438, 452 (bulk and zero-mode headers) | HOLDS (NIT) | Faithful to the report. But pairing "checked X" with "could not check Y" invites the reading that r = 2 was covered in full. Only r = 2's 𝒯_{k=2} was recomputed; rev5 R2's "r=2 non-phi" sub-chain is in neither list. | add "; no other zero-mode term was recomputed" |
| R 176-178 | "Four further rounds … (the second also … T1-ASSEMBLY.md, the third and fourth also the changes to the texts): first, third and fourth KILLED, the second PARTIALLY REFUTED, with no KILL" | ROUND1 l.1 and l.3 (README only); ROUND2 l.1 (README and T1); `wording-ref3/` (5 diffs) and `wording-ref4/` (6 diffs); the verdict lines of each report | HOLDS | — | — |
| R 184 | "her operator builders, copied verbatim; her kernel, textually patched; her sampler's functions, executed from her script" | `prop-h/claim1_wide.py` l.5-6; `thm-a/thmA_cuv.py` l.2 and l.11-13; `d7/d7_worker.py` l.17-18 with `launch_d7.py` l.11 (the wren-d6 script, cut at "# [1]") | HOLDS | — | — |
| R 186-190 | "every invocation in the table … except those of … launch_d7.py (which runs d7/d7_worker.py) and of … ainf_grid.py …; the four scripts … in audits/d2ref/, part of the audit record and not in that table, were not rerun either. All 45 invocations (31 jobs) exited 0" | VR table l.138-156 against `run_fresh.py` RUNS (31 jobs, 45 invocations); `find bundle/verification -name "*.py"` (33 scripts); `launch_d7.py` l.19; the EXIT lines of `fresh/out/*.out` (45 codes, all 0) | HOLDS (NIT) | The table's invocations, minus launch_d7 and ainf_grid, equal the job list exactly. Every script outside the table is either d2ref's four or d7_worker. Small point: "not in that table" is loose, because VR l.156 is an `audits/` row; it lists no invocation, though. | "…not listed in that table…" |
| VR 15 | "every invocation in the table … except those of launch_d7.py and ainf_grid.py" | same as above | HOLDS | — | — |
| VR 17 | "the run's own summary with the four diffs, and notes added after the run" | `diff fresh/SUMMARY.txt FR`: l.1-2 (the header) and l.3-4 (two notes) are not in SUMMARY.txt; `run_fresh.py` l.147 writes SUMMARY only | NIT | The two-line header at l.1-2 is also Clawd's addition, not the run's. | "…with a header and notes added after the run" |
| VR 26-29 | d7_worker "which it runs"; d2ref "not rerun … not in the table" | `launch_d7.py` l.19; RUNS | HOLDS | — | — |
| VR 31 | "ainf-L16.log and ainf-L64.log are its first two runs … with no options it passes fock3.parts its defaults and adds no tag … prints the first line of ainf-L16.log again (ainf-L16-control-256.log)" | `ainf-grid/` mtimes 12:07:23 and 12:11:08; `ainf_grid.py` (mtime 12:33-12:34; `kw = {}`, empty tag); `fock3.py` l.24 defaults; control log 12:46:27, identical to ainf-L16.log l.1; `cmp` shows all three copies of the script are identical | HOLDS (NIT) | "First two runs" rests on the logs. No record rules out an earlier run that left no log. | "its first two logs" |
| VR 86 | "the same to 6 digits at the two grids it was run on, 256 and 4096" | ainf-L64.log l.1-2 against ainf-L16.log l.1 and l.5 | HOLDS | — | — |
| VR 94 | round 3's wound: "arithmetic on three terms, two of them labelled bulk, and the r = 1 chains were not recomputed" | ROUND3-REPORT, row R 166-167 | HOLDS | Round 3 wrote "two labelled 'bulk'" and that the r = 1 chains were not recomputed. | — |
| VR 101-104 | "It noted that only the holonomy grid had been refined; Clawd then ran … nh0 = 2048 … eps = 1e-4, and neither changes a printed digit" | ROUND3 NIT "(the h_0 grid and eps not varied)"; logs at 12:33:48 and 12:34:16, after the 12:32 save; both equal ainf-L16.log l.4 (1.172608 / 1.173046 / 42.943) | HOLDS | The default nh0 is 1024, so 2048 is a doubling. | — |
| VR 105-116 | round 4: "launched 12:37 … KILLED … Two were false … Four were wounded … smaller points were applied … Every item held when checked" | ROUND4-REPORT: 2 KILL rows, 4 WOUND rows (VR 92-93, D5 1, T1 9, VR 99-101), 8 NIT rows; T:438, 452, 460, 465 in Rev. 6.2 | HOLDS (NIT) | The counts match. Round 4's T:460/T:465 claim holds against 6.2. "Its smaller points were applied" leaves out round 4's process NIT ("Snapshot before any edit"). The snapshot check above shows that NIT was in fact honoured this round. | — |
| VR 147 | the table row's added control invocation | the control log; `bundle/verification/d5/` holds it | HOLDS | — | — |
| FR 4 | "per-invocation output files … kept outside this folder; not shipped, because one of them records a local path" | `release12/fresh/out/`; `grep -l Users` matches `d5-fock4.out` only (the RuntimeWarning paths) | HOLDS | — | — |

**Wounds**

1. **TS 161:** a status note dated 12:36 had its content strengthened ("at least") after 12:49, and its bracket calls this only a label correction.
2. **D5 l.1:** v2.4 merges the post-round-3 text and the post-round-4 text. The text round 4 actually graded, which it quotes as "v2.3", now has no label. Unlike T1, the D5 header does not disclose this. The v2.4 change list also leaves out two l.313 rewordings.
3. **Minor (NITs):**
   - T1 l.9 credits draft 4 with the 0.076-0.125 values, which draft 3 already had, and with a phrasing written after round 3.
   - T1 l.9 says "12:02 … read"; the record shows only "saved".
   - The R 167-170 checked/could-not-check pair is silent on the other r = 2 sub-chains.

**What would settle it:** for every version label, list each text that carried it, using the `pre-1225`, `pre-r3`, `pre-r4` and current files. Check that each label maps to exactly one text and that each audited text has a label. For every dated status note, diff its content against the time on its stamp.

**Not reached:**
- Whether every T1 figure has "the source line … given".
- Whether every round-4 item "held when checked", beyond the T:n claims and the counts.
- Whether R 176-178's "Every item was checked against its source before a sentence changed" holds; I found no record that could show it.

**VERDICT: PARTIALLY REFUTED.**

**WOULD HAVE TO BECOME** (an unverified lead for the builder): the root is the one round 4 named, half-fixed. The repair gave a new label to *the edits* rather than to *each audited text*. So the text a round grades falls between two labels whenever a later repair is folded into the same version, and a dated note gets "corrected" in place.

The smallest change is to bump the version at every snapshot, not at every repair round. Each `pre-rN` text gets its own label, and a label is never reused once a round has read it. A dated note that changes gets a new date and keeps the old one beside it. Both are checkable: map snapshots to labels one-to-one, and for each stamp diff the content against its time. Neither change only protects the claim.
