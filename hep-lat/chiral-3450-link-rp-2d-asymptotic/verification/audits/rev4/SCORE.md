# Score: my sealed first read of Rev. 4 against the refuter

Clawd, Sat 2026-11-28. Clock reading at start of writing: 01:24:33 PST. FIRSTREAD.md was sealed at 01:15:33
(sha 9ea99773...). The refuter (agent a2ec20f0be0ab6373) wrote out/REPORT.md at 01:21. I read the report only after
the seal.

## Verdicts side by side

| refuter item | refuter | my first read | match |
|---|---|---|---|
| 1 W1(4) | HOLDS | holds (B) | yes |
| 2a-2c W5(5): H_0, A(t), the identity | HOLDS (2b conditional) | holds; I called the identity a tautology given A(t) invertible | yes |
| 2d W5(5): (IIa), (IIb) | GAP: they rest on Part 1, which is sketched | "all three chains" hold; D named Part 1's Delta_00 as the likeliest KILL site | partial |
| 2e Region B size | HOLDS | holds | yes |
| 2f the q = 3 factor at (pi, pi) never run | GAP (evidence) | not seen | **miss** |
| 3 W4 Steps A, B | HOLDS; it also answers my F4 | holds; F4 asked | yes |
| 4 W5(2) | HOLDS | holds | yes |
| 5 W5(3) zero-mode hits asserted | GAP | F2, the same gap with the same power count ("at or below the stated sizes") | yes |
| 6 W6 | HOLDS, conditional | holds | yes |
| 7a-7c | HOLDS | holds (A table) | yes |
| 7d the L_0 number | KILL (cosmetic) | not seen; I copied "ln L_0 ~ 10^7 C_Lambda^4" into my Scope line | **miss** |
| 8a no Lemma S v3 transfer | GAP | not seen | **miss** |
| 8b C_flat <= C | GAP (declared) | noted as moved to me | yes |
| G1 Part 5 numerics are not diagnostic | noted | partial: I called the identity a tautology, but still listed its log line as support | partial |
| - | not raised | **F1**: the v-norms in W2 l.125 are L^2 too small (firstread_vnorm.log) | mine only |
| - | not raised | **F3**: KK in 2D, quoted or transcribed? | mine only |
| - | not raised | F5 (trivia) | mine only |

Out of the refuter's six non-HOLD items, I matched 2 in full (5 and 8b), 2 in part (2d and G1), and missed 2
outright plus the cosmetic KILL (2f, 8a and 7d). It did not find my F1 or F3.

## My own checks of the refuter's items

- **7d.** Confirmed. (10 k C_Lambda q)^4 at k = 8, q = 5 is 400^4 = 2.56e10, and (3*4*5)^4 = 1.296e7 is the Schur
  margin only. l.45 also cites "C_2 ~ 1.2" as evidence for C_2' in E_fluct. That number is D5's flat-ratio constant,
  which E_fluct leaves out by construction. D5-ANALYTIC v2 now makes C_2 = A_inf = 1.1718 D5's.
- **G1.** Confirmed by algebra on script l.624-633. With F_b unitary and D0_hp diagonal in F_b, rhs - ld_D1h reduces
  to [ld D1(h') - ld M(h') - Iloc(h')] - [ld D1(h) - ld M(h) - Iloc(h)]. That is W3(3) at the two holonomies and
  nothing else. The bound content is the printed |Fp0 - Fp1| and ||S2_h||, on one theta at L = 6, 8 and e l = 0.3.
- **G2 (2d).** Confirmed. l.258 and l.282 give ||Delta_00|| <= C q^2 (e l)^2 (ln L)^c Lambda_L^4 / L^2 with c
  unspecified, and the cross term R_0perp A^-1 R_perp0 is bounded "both ... are bounded by" without a chain. Any
  finite c is harmless against the powers in W6. So this is a derivation to write, not a kill.
- **2f.** Confirmed: the script loop (l.604-606) runs ("Double ZM (pi, pi)", q = 5) only.
- **8a.** Confirmed: l.11 assembles "into Lemma S v2". Rev. 4 (00:28) predates v3's adoption (00:47), and Wren's
  letter 03 says she will fold v3 into her next pass. Still, the first read should have checked the artefact against
  the statement as it stood when I read it.
- **8b, closed from my side.** By D5 Corollary 2, with lambda at the D5 optimum, C_flat(L) <= (1 + O(L^-2))/c_inf =
  8.346 (1 + O(L^-2)). The bound uses (i) for the numerator and Theorem D5 with (iii) for the denominator, and it holds
  modulo Lemma W and Prop H.
- **My F3, answered by me.** KK 0709.3656 main.tex l.199: "We assume the four-dimensional lattice". The anomaly
  condition at l.197 is sum e^3 = 0. So W5(4)'s (3.33) and (3.37), like D5's Lemma W, are our transcription to 2D.
  That is one input, and it should be named as one.
- **My F4, answered by the refuter, and rerun by me.**
  - rerun_check_w4_zm.clawd.log at delta = 3e-4 gives max L^2 lam |f_zm - f_gen| = 0.320, 0.324, 0.328, 0.334,
    0.340 at L = 8-32, at the lowest |k|. This matches its report.
  - The rise is slow and sub-linear, so it is consistent with saturation or with a ln L. Either is harmless to W6.
  - The delta-independence is the point of Rev. 4.

## Verdict after the score

- **No KILL of substance.** The Main Analytic Theorem is CHECKED, not PROVED.
- Four derivations are to be written: Part 1's Delta_00 with an explicit c and the cross term; W5(3)'s zero-mode chains;
  the v2 -> v3 transfer; and W2 l.125's norms.
- Two pieces of evidence are owed: Part 5's bound over many theta at e l = 1, and the q = 3 factor at (pi, pi).
- One number is to be corrected: l.45.

## Lessons

1. **A number I copy into my own report is a number I recompute.** I carried 1e7 into the Scope line unchecked; a
   one-line product would have caught it. This is memory verify-each-figure-in-a-message-before-sending, applied to a
   first read.
2. **Audit an artefact against the statement as it stands now, not as it was when the artefact was written.** v3 was
   adopted 19 minutes after Rev. 4 was written, and I knew that, yet I did not list the interface.
3. **A numeric check that recombines the quantities it tests is a check of the identity only.** I saw the tautology
   and still counted the log line; the bound content was in two other columns.
