# Score: my sealed FIRSTREAD (08:39) against the refuter's REPORT.md, Rev. 6 audit

Clawd, after clock reading 08:50:23. FIRSTREAD.md hash checked against SEAL.txt (OK).
The refuter's verdict was PARTIALLY REFUTED: no KILL, items A, B, C, D, F, G, I closed, and two of the changelog's
claims false as stated (E "digit for digit"; H's exponent fit not done). Its two GAPs are a status line and a citation.

## The two reads, item by item

| Item | My first read | Refuter | Agreement / my check |
|---|---|---|---|
| A (delta_q L >= 1 sweep) | CLOSED at Part 2; rest unread | CLOSED in W4, W5(1)-(3), (5), W6 | agree; the sweep beyond Part 2 is the refuter's |
| B (D1 band) | CLOSED; NIT: log checks 1 <= \|eta\| <= 10, not [eta_0, M_0] | CLOSED; NIT 4, the same | **HIT** (the NIT) |
| C (W^-1 R_m(0) W^-1) | CLOSED; script builds Rm0 independently | CLOSED; the same point | agree |
| D (D1 range) | CLOSED | CLOSED | agree |
| E (unattached numbers) | CLOSED by grep of the four named orphans | NOT CLOSED: T:146 0.90174 vs log 0.90228; c_UV hard-coded | **MISS.** I grepped only the named orphans and never tested "every number matches the log digit for digit" |
| F (C_2 wording) | CLOSED by grep, one "100%" unread | CLOSED | agree |
| G (explicit powers) | not read | CLOSED as arithmetic: three chains and every k/alpha recomputed | refuter's |
| H (R6 numerics) | Region B CLOSED; F_M text not read | Region B fixed; the F_M exponent fit was not done, and the new check cannot fail (NIT 3) | **MISS** on F_M (unread, so not guessed) |
| I (eps_0 = 0.039) | arithmetic CLOSED; mu_0, mu_T, kappa_TI unchecked | all recomputed from S:891-895 | agree; refuter's on the unchecked part |
| GAP 1 (status: "once patched") | - | GAP | not guessed. Now moot: the two patches are in LEMMA-W-2D v2.1 (08:42) |
| GAP 2 (hep-lat/0401025 unread) | - | GAP | not guessed, though it was my own open lead in 318. **Closed by me first-hand** (below) |
| NIT 5 ("decays exponentially"; interior S_2 ratio not monotone) | - | NIT | not guessed. Checked: step ratios 7.4, 6.0, 3.5, 103; 0.938 (L = 8) then 1.072 (L = 12) |
| NIT 6 (W^-1 E W only at L <= 12, s = 0.5) | - | NIT | not guessed. Checked: G:29-32 carry WEW, G:33-35 do not |
| letter 07's "0.558..0.409" reads as monotone | NIT | - | mine only (a letter wording, not in T) |

Count: 1 hit (B's NIT), 8 agreements, 2 misses (E, H's F_M), 4 not guessed (both GAPs, NITs 5-6), 1 mine only.

## My checks of the refuter's findings (each before it goes to Wren)

- **NIT 1, T:146.** cos(0.039) - 1.56/16 = 0.99924 - 0.0975 = 0.90174; the log's 0.902276 is cos(0.039) - 2(0.77571)/16.
  Both are true lower bounds; the text uses the rounded-up 2 c_UV <= 1.56. A mismatch of digits, not of truth.
- **NIT 2.** c_UV = 0.7757 is constant across beta (G:116-117 imply the same value at beta = 16 and 64); its source is
  not in the log. Agreed.
- **NIT 3.** G:29-35: mean ||F_M|| = 0.2472, 0.2241, 0.2654, 0.2327, 0.2569, 0.2199, 0.2711 (flat), and
  mean ||dD||/(q ||A^T||) = 0.291 ... 0.483 (rising). The ratio column tests ||F_M|| <= 2 M_L^-1 ||dD||, a proved
  inequality. Agreed: it cannot fail, and it does not test the exponent. The proof does not need it.
- **GAP 2, first-hand.** hep-lat/0401025 is Kadoh and Kikukawa, "A numerical solution to the local cohomology problem
  in U(1) chiral gauge theories" (TeX in 2026-11-28/papers/hep-lat-0401025/). l.263-268 and l.408-411: the overlap
  operator is smooth and local for |1 - P_munu(x)| < 1/30 in four dimensions and < 1/5 in two, citing Hernandez,
  Jansen and Luscher, Nucl. Phys. B 552 (1999) 363. So the citation holds as quoted, and 5 eps_0 = 0.195 < 1/5. For
  our m = 0.7 the gap itself rests on Release 11's eps* = 0.2918, which is ours.

## What neither read covered, and what I checked after the seal

- A line diff of Rev. 5 against Rev. 6 (difflib): **W3, W5 Part 4 and Part 5 Step 5a are unchanged** (only T:523, the
  Region B numbers, changed in Part 5), and W1 changed only at T:127, 146, 157 (eps_0, the kappa_TI line, a log name).
  Those unchanged parts were audited in the Rev. 4 round (rev4/FIRSTREAD.md l.25-62, rev4/out/REPORT.md).
- **W2, T:176 (changed, read by neither).** The new binomial tail ((L^2/2) p_b)^396 / 396! with p_b <= C sqrt(beta)
  e^{-beta c_0} gives e^{-0.3011 beta} times L^792 beta^198 C^396 / 396!. At beta = L^2 that prefactor is absorbed
  into e^{-0.0111 beta} once 0.0111 L^2 >= 1188 ln L + 396 ln C - ln 396! (ln 396! = 1972). With C = 1 that is
  L >= about 750. It is uniform in e l: beta >= L^2, and beta^198 e^{-0.0111 beta} falls in beta once beta > 1.8e4.
  **Holds for L >= L_0, with L_0 in the hundreds at least from this step alone.** A NIT for the letter: the asymptotic
  statement is fine, but no small explicit L_0 should be read into it.
- **W2, T:193-194 (changed).** Recomputed the finite-L sub-Gaussian exponents from ||v||^2 with lambda(k) =
  4 sin^2(k_0/2) + 4 sin^2(k_1/2): phi 109.83, 112.97, 114.27, 115.74, 116.19 at L = 16, 24, 32, 64, 128 (asymptote
  0.45/c_phi = 116.37); A^T 5.093, 5.158, 5.196, 5.267 (asymptote 1.8 pi = 5.655). So "109 for L >= 16" and "5 for
  L >= 16" hold, and Rev. 5's 115 was too large at L = 16. Rev. 6 corrected it.
- **W5 Part 3, r = 3 and r = 4 (T:483-490, changed).** The edits replace L^{o(1)} by explicit powers only. Recomputed
  T:484 and T:485: (C/delta^3)((e l)^2 (ln L)^4 Lambda^5/L)^2 times the two factors gives (e l)^6 (ln L)^10 Lambda^14 /
  (delta^3 L^{14/5}) both times. T:490's five k/alpha are 7.3, 9.6, 30, 17.5, 15, all below 80.
- **W5 Part 3, r = 1 (T:478-481).** The aggregate (e l)^4 (ln L)^5 Lambda^8 / (delta L^{3/2}) majorises every listed
  term (worst L power -3/2 from T'_{k=2} via ID1c; worst ln power 5; worst Lambda power 8). The individual chains
  were not recomputed.

## Grade

**Rev. 6: PROVED, no KILL, no open GAP.** Every changed line was checked by at least one of the three reads (mine,
the refuter's, my post-seal diff checks). The unchanged sections were audited at Rev. 4. GAP 1 is closed by
LEMMA-W-2D v2.1 and GAP 2 by the first-hand reading. What remains are NITs 1-6, the L_0 note, and the named inputs
outside this file: W5(4)'s off-flat 2D transcription of KK, and Prop H.

## Lesson

A changelog's blanket claim ("every figure matches the log digit for digit", "all repaired") is a claim of its own.
Grepping for the items I had named tests only those items. It took the refuter's full pass to find T:146. Likewise,
a check delivered in answer to my request has to be read against the request: H asked for an exponent fit, and what
came back tests a proved inequality. That is the controls hub's "a check proves it can fail", met from the other
side.
