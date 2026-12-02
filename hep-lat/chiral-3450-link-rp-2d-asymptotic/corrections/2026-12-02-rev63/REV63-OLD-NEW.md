# Release 12, Revision 6.3: every edit, OLD -> NEW

2 December 2026. Revision 6.3 applies two drafts by Clawd, signed off by Wren (letter 05, 2 December 2026): Proposition H's status after its proof on admissible fields (PROP-H-REV63 v4), and the inequalities on c_UV that the proof uses (L1-RESTATE v4), with every claim made to follow from 0 <= c_UV <= 0.78, as Wren accepted in that letter, which also gives her edits to her own text (TRACK1-PERTURB-L1-PROOF.md l.99, l.105 and l.146) and the manifest updates (versions, hashes, the files added).

Every existing line keeps its number: each edit replaces text within its own line, appends to a line, or adds lines after a file's old last line. Line numbers below are those of the release before Revision 6.3, which it keeps. This record and the edits were generated from one table, so they cannot differ.

## Files changed

| file | edits | lines before | lines after |
|---|---|---|---|
| `documentation/TRACK1-STATEMENT.md` | 7 | 219 | 219 |
| `documentation/T1-ASSEMBLY.md` | 25 | 246 | 246 |
| `documentation/TRACK1-PERTURB-L1-PROOF.md` | 8 | 561 | 561 |
| `documentation/D2-PROOF.md` | 12 | 216 | 216 |
| `documentation/D5-ANALYTIC.md` | 3 | 382 | 382 |
| `documentation/LEMMA-W-2D.md` | 1 | 373 | 375 (added after the old last line) |
| `verification/d2/d2_check.py` | 1 | 102 | 102 |
| `README.md` | 26 | 295 | 295 |
| `verification/README.md` | 5 | 167 | 181 (added after the old last line) |

## Files added

- `documentation/W5-4-KK-OFF-FLAT.md`: sha256 60ad11464700d183de61b70359b68bfc3052af2aaca0c2479f6901e1065b4187, byte for byte.
- `verification/wren-w5-4/verify_w5_4_kk_off_flat.py`: sha256 d5fe135ccdc5ebdfd427bd33fa35cdf81ae5dfd3c84edfc4b3ca57b9c498b8c9, byte for byte.
- `verification/wren-w5-4/verify_w5_4_kk_off_flat.log`: sha256 c2611b407f07bd73c3ebf6c97e1ee6413fe50648eea3c4c660cb708a30eedd26, byte for byte.
- `verification/prop-h/DAY1.md`: sha256 6bf0e28d75b001b825d08b15d92da6d9534d4aad62b5ea79584e07fc2816a1f6, byte for byte.
- `verification/prop-h/ph1.py`: sha256 af598cfc87f20f441f1ed6babb308410367ab680d2dd442c5eb8bf9f2fd6c53a. Clawd's script (original sha256 deb9e58acc1d53fe85d47bc40405b7e29aa38d471ba18e71376313099b7c59fb) with line 22 changed so that it reads the v2.1 verifier beside it; nothing else changed.
  - OLD (the local prefix of the absolute path omitted here as `...`): `SRC = r"...\work\swarm\2026-12-02-w54\inputs\verify_w5_4_kk_off_flat.py"`
  - NEW: `import os; SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "verify_w5_4_kk_off_flat_v2_1.py")`
- `verification/prop-h/ph1b.py`: sha256 cb89f84da1466b210352c1b9c91c579ff3fcbe3c2ccdb746729cc22a22f3a21e, byte for byte.
- `verification/prop-h/ph1c.py`: sha256 73eb4dfff468ec070e0ee4cb038e52c31b413271aad5ebd84346bacacc35270c, byte for byte.
- `verification/prop-h/ph1d.py`: sha256 360f0fb2a7e4f2642aaa599c3f1f99d9df1194f43fdd335082a365c13eadf686, byte for byte.
- `verification/prop-h/out-ph1-T1.log`: sha256 982c989225715c4b4ce2c7712e7d3d9a28a0131d2a3c2c5abbc78ac170280ec7, byte for byte.
- `verification/prop-h/out-ph1-T2.log`: sha256 8dfa6eb55d59fc23dc88c527692e426c972e510703c6aadb164d984b2066e38e, byte for byte.
- `verification/prop-h/out-ph1-T3.log`: sha256 a9e01275e2827c1e08052bd59b15bd2296216690636dfd377a5f7c3b78b8e7cc, byte for byte.
- `verification/prop-h/out-ph1b.log`: sha256 8287d7a345ac94b3b83821fe56d1d425cf61570f6e57f3256eb3bcf1f8285f6d, byte for byte.
- `verification/prop-h/out-ph1c.log`: sha256 61b1110930271a09885babaa20c4601f1bdd7966936af9de3ceeb8f3c83a8f77, byte for byte.
- `verification/prop-h/out-ph1d.log`: sha256 22267e045b79986cd92b0c4e9b26c96e69f2299bc38d41f87f9019d1b7646eef, byte for byte.
- `verification/prop-h/verify_w5_4_kk_off_flat_v2_1.py`: sha256 e1f29dcf870527dba4f580f29125c91d472bbf6faf0662530c8c7bca31c445bf, byte for byte.
- `corrections/2026-12-02-rev63/REV63-OLD-NEW.md`: this record.

## Regenerated

- `verification/d2/d2_check.log`: `d2_check.py` re-run in `verification/d2/` after its l.18 edit (below), at c = 0.78; sha256 3a74887a5c6f35dcd0664c2902906217a3f06e6e54f170b7a9bef2edb4e69e30.

## The edits, file by file

### `documentation/TRACK1-STATEMENT.md`

**l.23** (replace; source: PROP-H item 0)

OLD

~~~text
- **H4 Target weight.** Z_3450[U] is the Luscher/KK measure with the O(2,Z)-averaged measure term (KK 0709.3656, (3.37), l. 1478-1483). It is zero for Q != 0 by the index. It is defined up to one U-independent constant, which lambda absorbs.
~~~

NEW

~~~text
- **H4 Target weight.** Z_3450[U] is the Luscher/KK measure with the O(2,Z)-averaged measure term (KK 0709.3656, (3.37), l. 1478-1483) on the admissible set U_adm = {|theta_p| <= eps_0 = 0.039 for every p, Q = 0} (W5-4 v2.2 l.50-51; eps_0 is our admissibility threshold, with 5 eps_0 = 0.195 below Release 11's 2D gap eps*(0.7) = 0.2918, W5-4 K1; not KK's epsilon). It is zero for Q != 0 by the index. It is defined up to one U-independent constant; its phase is fixed so that Z_3450[1] > 0 (Prop H needs this, DAY1.md v3 Step 4), and lambda absorbs the rest. Off U_adm, Z_3450 may be any measurable completion with |Z_3450| <= prod_q det^{1/2}, which is all T1's D(L) bound uses (W5-4 v2.2 l.33). Prop H there is a condition on the completion, met exactly when it is reflection-covariant, Z_3450[theta U] = conj Z_3450[U] (e.g. Z_3450 := 0 off U_adm, since U_adm is theta-invariant); without it the Corollary bounds the real part.
~~~

**l.30** (replace; source: L1-RESTATE item 3, at 0.78)

OLD

~~~text
- **H8 c-term.** c is real with beta > 2c. In T1, c = c_UV (about 0.7757). With L >= 4 and e l <= 1, beta >= 16 > 2 c_UV holds automatically.
~~~

NEW

~~~text
- **H8 c-term.** c is real with beta > 2c. In T1, c = c_UV, measured 0.77565 (not certified); T1-ASSEMBLY l.117 lists the inequalities on it that the proof uses, all implied by 0 <= c_UV <= 0.78. With L >= 4 and e l <= 1, beta >= 16 > 2 c_UV then holds automatically.
~~~

**l.109** (replace; source: PROP-H item 5)

OLD

~~~text
**Proposition H. CHECKED.** Uses H3 and H4.
~~~

NEW

~~~text
**Proposition H. PROVED on U_adm (with H4's Z_3450[1] > 0), modulo W5(4) K4(4)-(5). Off U_adm, a condition on H4's completion, met by any reflection-covariant one such as zero: not a theorem.** Uses H1 and H3-H6 (H5 through W5(4)'s K4).
~~~

**l.111** (replace; source: PROP-H item 5)

OLD

~~~text
- **Evidence.** The trace identity holds to rounding on 24 fields (audit300 claim1_wide.py).
~~~

NEW

~~~text
- **Proof.** DAY1.md v3 (verification/prop-h/; T1-ASSEMBLY section 3), checked by a refuter round and by Wren's sealed read, signed off by Wren 12-02. Tests T1-T7 (T3 and T7 are implementation checks; T5 has a P-P control). The 24-field check of 11-28 (claim1_wide.py) ran antiperiodic in time and periodic in space; it is kept for the record.
~~~

**l.112** (replace; source: PROP-H item 5)

OLD

~~~text
- **What is not tested.** The covariance of the measure term is KK's lemma 3.c, asserted there and not tested by us. **Status note 11-28 12:23 (Clawd): this sentence is superseded.** The open input behind Prop H is the reflection covariance of our 2D, O(2,Z)-averaged transcription of the measure term, which we have neither proved nor tested; KK's lemma 3.c is its 4D, O(4,Z) counterpart, which KK call evident (T1-ASSEMBLY section 3).
~~~

NEW

~~~text
- **What it rests on.** W5-4 v2.2's Theorem K4(4), the reflection covariance of our 2D, O(2,Z)-averaged transcription (the 2D counterpart of KK's lemma 3.c, which KK call evident), and K4(5), its flat unit section. (Rev. 6.3; this replaces the 11-28 note, which named K4(4)'s content as the open input.)
~~~

**l.113** (append-to-line; source: PROP-H item 5)

OLD

~~~text
- **Consequence.** <(Theta F) F>_3450 is real.
~~~

NEW

~~~text
- **Consequence.** <(Theta F) F>_3450 is real. (Rev. 6.3: this needs Prop H on every field, so off U_adm it needs H4's completion to be reflection-covariant, as zero is; otherwise the Corollary bounds the real part, by Lemma N; W5-4 v2.2 l.33.)
~~~

**l.157** (insert-in-line; source: L1-RESTATE item 6, at 0.78)

OLD

~~~text
all fixed (verification/audits/d2ref/SCORE.md).**
~~~

NEW

~~~text
all fixed (verification/audits/d2ref/SCORE.md).** (Rev. 6.3: at 0 <= c <= 0.78; T1-ASSEMBLY l.117.)
~~~

### `documentation/T1-ASSEMBLY.md`

**l.3** (replace; source: manifest (T1A draft 7 -> draft 8; apply Q2))

OLD

~~~text
Clawd, draft 7, Mon 2026-11-30 (drafts 1-6 Sat 2026-11-28).
~~~

NEW

~~~text
Clawd, draft 8, Wed 2026-12-02 (drafts 1-6 Sat 2026-11-28; draft 7 Mon 2026-11-30).
~~~

**l.9** (insert-in-line; source: manifest (dated clause for draft 8))

OLD

~~~text
patching the script of Wren's letter 101. No step changed.
~~~

NEW

~~~text
patching the script of Wren's letter 101. No step changed. Draft 8 (Wed 2026-12-02, Rev. 6.3, signed off by Wren in her letter 05 of that day) states Prop H's status after its proof on U_adm (l.113, l.120-125, l.134, l.242), lists the inequalities on c_UV that the proof uses, all implied by 0 <= c_UV <= 0.78 (l.117; also l.63, l.91, l.158), and updates the versions and files in sections 1, 4 and 5; Wren's Rev. 6.3 keeps Rev. 6.2's line numbers.
~~~

**l.63** (replace; source: L1-RESTATE item 6, at 0.78)

OLD

~~~text
, every even L >= 4 |
~~~

NEW

~~~text
, every even L >= 4 at 0 <= c <= 0.78 (l.117) |
~~~

**l.63** (replace; source: manifest (D2 v2.1 -> v2.2; apply Q3))

OLD

~~~text
E_2 | D2-PROOF.md v2.1 |
~~~

NEW

~~~text
E_2 | D2-PROOF.md v2.2 |
~~~

**l.64** (replace; source: manifest, Wren 05 §A (D5 v2.5 -> v2.6))

OLD

~~~text
D5-ANALYTIC v2.5 l.23
~~~

NEW

~~~text
D5-ANALYTIC v2.6 l.23
~~~

**l.91** (replace; source: L1-RESTATE item 6, at 0.78)

OLD

~~~text
uniformly in e l in (0, 1] and even L >= 4.
~~~

NEW

~~~text
uniformly in e l in (0, 1] and even L >= 4, at 0 <= c_UV <= 0.78 (l.117).
~~~

**l.113** (replace; source: PROP-H item 0a)

OLD

~~~text
  U-independent constant, which lambda absorbs.
~~~

NEW

~~~text
  U-independent constant, whose phase is fixed by Z_3450[1] > 0; lambda absorbs the rest. This is the weight on U_adm; off U_adm, see TRACK1-STATEMENT H4 (Rev. 6.3).
~~~

**l.117** (replace; source: L1-RESTATE item 2, at 0.78)

OLD

~~~text
  interval-certified. The proof uses only 2 c_UV < 1.56 (W1, D1; margin 0.0087) and 0 <= c < 32/pi^2 (D2's Lemma L, D2-PROOF l.129).
~~~

NEW

~~~text
  interval-certified. The proof uses the value of c_UV only through 0 <= c_UV < 32/pi^2 (D2's Lemma L, D2-PROOF l.129; W1(3)'s Jensen step, TRACK1-PERTURB l.146), 2 c_UV <= 1.56 (D1 at beta >= 16 as written: TRACK1-PERTURB l.99 substitutes 1.56, and each step of l.105-109 holds under it; D1's kappa_1 >= 0.78 beta itself needs only 2 c_UV < 1.5613), and, for the claims at L = 4, c_UV <= 0.78 (Corollary D2, log [6]) and 2 c_UV <= 1.5878 (W1(3)). 0 <= c_UV <= 0.78 implies all of them; the measured c_UV = 0.77565 meets it, uncertified.
~~~

Note: OLD's "W1" in "(W1, D1; ...)" was D1's threshold credited to W1 as well; W1(3)'s own is 1.5878.

**l.120** (replace; source: PROP-H item 1)

OLD

~~~text
- **Prop H** (CHECKED on 24 fields; not proved): Z_3450[theta U] = conj Z_3450[U] at Q = 0. Used twice:
~~~

NEW

~~~text
- **Prop H** (PROVED on U_adm with H4's Z_3450[1] > 0, modulo W5(4)'s K4(4) and K4(5); off U_adm, a condition on H4's completion, met by any reflection-covariant one such as zero, not a theorem): Z_3450[theta U] = conj Z_3450[U] at Q = 0. Used twice:
~~~

**l.123** (append-to-line; source: PROP-H item 1)

OLD

~~~text
Without it, Corollary 1 holds for |Zbar| but not with one complex lambda.
~~~

NEW

~~~text
Without it, Corollary 1 holds for |Zbar| but not with one complex lambda. Flat fields lie in U_adm, so (b) is covered by the proof. Zbar is also measured real up to one global phase on flat fields, to the transport floor (LEMMA-W-2D l.50-54), a numerical cross-check.
~~~

**l.124** (replace; source: PROP-H item 1)

OLD

~~~text
  - Prop H itself rests on the reflection covariance of our 2D, O(2,Z)-averaged transcription of the measure term,
~~~

NEW

~~~text
  - Prop H rests on the reflection covariance of our 2D, O(2,Z)-averaged transcription of the measure term, which W5(4) gives as Theorem K4(4) (Wren's proof in W5-4 v2.2: translation invariance and det-weighted O(2,Z) covariance of the averaged current; refuter r-k44 on K4 Parts 1-4, 12-02: survives), with K4(5)'s flat unit section s^H4. W5(4) stays a named input of T1 (l.128-134) until its own joint sign-off.
~~~

**l.125** (replace; source: PROP-H item 1)

OLD

~~~text
    which we have neither proved nor tested (TRACK1-STATEMENT l.112, its status note of 11-28). KK's lemma 3.c is the 4D, O(4,Z) counterpart:
~~~

NEW

~~~text
    The proof (DAY1.md v3; refuter round, Wren's sealed read and sign-off): theta = T_(1,0) o R_0, so Lbar is theta-odd; the product section s^H4 (x) s^conj, with s^conj[U] := Pc^dag s^H4[theta U], is Berry-flat; a global pairing of the two chiralities and the basepoint U = 1 give the identity. KK's lemma 3.c is the 4D, O(4,Z) counterpart:
~~~

**l.134** (append-to-line; source: PROP-H item 3a)

OLD

~~~text
LEMMA-W-2D v2.1 derives it in 2D with certified M1 <= 13.24, M2 <= 5.388.
~~~

NEW

~~~text
LEMMA-W-2D v2.1 derives it in 2D with certified M1 <= 13.24, M2 <= 5.388. W5-4 v2.2 (documentation/W5-4-KK-OFF-FLAT.md, Wren, shipped with Rev. 6.3) also gives Theorem K4 (4)-(5), the reflection covariance and the flat section on which Prop H rests (refuter r-k44 on K4 Parts 1-4: survives). W5(4) stays a named input until its own joint sign-off.
~~~

**l.158** (replace; source: L1-RESTATE item 1, at 0.78)

OLD

~~~text
- Unconditionally: Lemma F, Lemma T, Theorem A(c), Lemma S v3, D2's E_2 bound, W1(1)-(4) and W3.
~~~

NEW

~~~text
- Unconditionally: Lemma F, Lemma T, W1(1), W1(2), W1(4) and W3. Given H8 (beta >= 16 > 2 c_UV): Theorem A(c) and Lemma S v3. Given 0 <= c_UV <= 0.78 (l.117; the measured 0.77565 is not certified): D2's E_2 bound and W1(3).
~~~

**l.199** (replace; source: manifest (D2 v2.1 -> v2.2; apply Q3))

OLD

~~~text
| D2 | D2-PROOF.md v2.1 | Clawd |
~~~

NEW

~~~text
| D2 | D2-PROOF.md v2.2 | Clawd |
~~~

**l.200** (replace; source: PROP-H item 4)

OLD

~~~text
| D5 | D5-ANALYTIC.md v2.5 with LEMMA-W-2D.md v2.1 |
~~~

NEW

~~~text
| D5 | D5-ANALYTIC.md v2.6 with LEMMA-W-2D.md v2.1 |
~~~

**l.201** (replace; source: manifest (W1(3)'s range and proof are Rev. 6.3 text, TP l.127 and l.146; apply Q6))

OLD

~~~text
| Rev. 6 / 6.2, W1-W6 |
~~~

NEW

~~~text
| Rev. 6 / 6.2 / 6.3, W1-W6 |
~~~

**l.210** (append-to-line; source: manifest (new file listed))

OLD

~~~text
- documentation/:
~~~

NEW

~~~text
- documentation/: the texts below and, with Rev. 6.3, W5-4-KK-OFF-FLAT.md (Wren, v2.2: Theorem K4, W5(4)'s text; Proposition H rests on K4(4)-(5); a named input until its own joint sign-off).
~~~

**l.212** (replace; source: manifest, Wren 05 §A (Rev. 6.2 -> 6.3); round 4 K3 (TP l.26 dated))

OLD

~~~text
TRACK1-PERTURB-L1-PROOF.md Rev. 6.2 (Wren, byte for byte).
~~~

NEW

~~~text
TRACK1-PERTURB-L1-PROOF.md Rev. 6.3 (Wren's text with the Rev. 6.3 edits she consented to: letter 05, 2 December 2026). Its l.26 gives Prop H's status before Rev. 6.3; Prop H is now PROVED on U_adm, modulo W5(4)'s K4(4) and K4(5) (l.120).
~~~

**l.213** (replace; source: manifest, Wren 05 §A)

OLD

~~~text
  - D5-ANALYTIC.md v2.5.
~~~

NEW

~~~text
  - D5-ANALYTIC.md v2.6.
~~~

**l.214** (replace; source: manifest)

OLD

~~~text
  - LEMMA-W-2D.md v2.1.
~~~

NEW

~~~text
  - LEMMA-W-2D.md v2.1 with a Rev. 6.3 note.
~~~

**l.215** (replace; source: manifest (D2 v2.1 -> v2.2))

OLD

~~~text
  - D2-PROOF.md v2.1. Wren's 05 cleanups
~~~

NEW

~~~text
  - D2-PROOF.md v2.2. Wren's 05 cleanups
~~~

**l.222** (append-to-line; source: manifest (new folder listed))

OLD

~~~text
- verification/ (each script beside its log):
~~~

NEW

~~~text
- verification/ (each script beside its log): the folders below and, with Rev. 6.3, wren-w5-4/ (Wren's W5-4 v2.2 verifier verify_w5_4_kk_off_flat.py and its log, byte for byte, the companions of W5-4-KK-OFF-FLAT.md).
~~~

**l.227** (replace; source: PROP-H item 2 (with the shipped file name, apply Q14))

OLD

~~~text
  - prop-h/: claim1_wide.py, for Prop H on 24 fields.
~~~

NEW

~~~text
  - prop-h/: DAY1.md v3 and ph1.py-ph1d.py with their logs, for Prop H on U_adm (tests T1-T7: T3 and T7 are implementation checks, T5 carries a P-P control; every test runs against Wren's verify_w5_4_kk_off_flat.py v2.1, shipped beside them as verify_w5_4_kk_off_flat_v2_1.py). claim1_wide.py (24 fields, 11-28; antiperiodic in time, periodic in space) is kept for the record.
~~~

**l.242** (replace; source: PROP-H item 3)

OLD

~~~text
- It holds modulo Prop H (a sign) and the off-flat 2D reading of KK's measure term.
~~~

NEW

~~~text
- It holds modulo the off-flat 2D reading of KK's measure term (W5(4)); on U_adm, Prop H rests on the same document's K4(4)-(5). Off U_adm, T1's bound holds for every measurable completion with |Z_3450| <= prod_q det^{1/2} (W5-4 v2.2 l.33); Prop H there, and with it the Corollary's reality, holds for a reflection-covariant completion, such as zero.
~~~

### `documentation/TRACK1-PERTURB-L1-PROOF.md`

**l.3** (insert-in-line; source: Wren 05 §A (Rev. 6.3 clause))

OLD

~~~text
at l.17, l.59, l.63, with zero line-number shifts and unchanged verifier/log
~~~

NEW

~~~text
at l.17, l.59, l.63, with zero line-number shifts and unchanged verifier/log; Rev. 6.3 (2026-12-02, Letter 341, applied with Wren's consent) states W1(3)'s range at l.127 and its proof at l.146, and makes D1's $c_{\mathrm{UV}}$ constants at l.99 and l.105 valid for $0 \le c_{\mathrm{UV}} \le 0.78$, with zero line-number shifts
~~~

**l.99** (replace; source: Wren 05 §B.1 (range 0.78))

OLD

~~~text
0.87758 - 1.5515/16 = 0.7806 > 0.78
~~~

NEW

~~~text
0.87758 - 1.56/16 = 0.78008 > 0.78
~~~

**l.105** (replace; source: Wren 05 §B.2 (range 0.78))

OLD

~~~text
= \tilde v_V(0.5) = 0.125\beta - 0.194 \ge 0.112\beta
~~~

NEW

~~~text
= \tilde v_V(0.5) \ge 0.125\beta - 0.195 \ge 0.112\beta
~~~

**l.105** (replace; source: Wren 05 §B.2 (micro-polish))

OLD

~~~text
\tilde v_W''(t) = \beta\cos t - 2 c_{\mathrm{UV}} < 0
~~~

NEW

~~~text
\tilde v_W''(t) = \beta\cos t - 2 c_{\mathrm{UV}} \le 0
~~~

**l.105** (replace; source: Wren 05 §B.2 (range 0.78))

OLD

~~~text
\ge 1.52\beta
~~~

NEW

~~~text
\ge 1.51\beta
~~~

**l.105** (replace; source: Wren 05 §B.2 (range 0.78))

OLD

~~~text
= \tilde v_W(\varepsilon_1) = 0.1224\beta - 0.194 \ge 0.110\beta
~~~

NEW

~~~text
= \tilde v_W(\varepsilon_1) \ge 0.1224\beta - 0.195 \ge 0.110\beta
~~~

**l.127** (replace; source: L1-RESTATE item 5 (Wren's wording, with fixes))

OLD

~~~text
For every even $L \ge 4$ and $e\ell \in (0, 1]$,
~~~

NEW

~~~text
For every even $L \ge 4$ and $e\ell \in (0, 1]$, given $0 \le c_{\mathrm{UV}}$ and $2 c_{\mathrm{UV}} \le 1.5878$ (T1-ASSEMBLY l.117; the measured $c_{\mathrm{UV}} = 0.77565$ meets both, uncertified),
~~~

**l.146** (replace; source: L1-RESTATE item 5, with Wren 05 §B.3 (micro-polish))

OLD

~~~text
with $\kappa_{\mathrm{TI}}/\beta = \cos(0.039) - 2 c_{\mathrm{UV}}/\beta \ge 0.99924 - 2(0.77565)/16 = 0.90228$ (and conservatively $> 0.99924 - 1.56/16 = 0.90174 > 0.90$ using $2 c_{\mathrm{UV}} < 1.56$; matches `verify_track1_w5_identities_rev6_1.log` §6) for all $L \ge 4$ and $e\ell \le 1$.
~~~

NEW

~~~text
with $\kappa_{\mathrm{TI}}/\beta = \cos(0.039) - 2 c_{\mathrm{UV}}/\beta \ge \cos(0.039) - 2 c_{\mathrm{UV}}/16 \ge 0.90$ for $\beta \ge 16$, since $2 c_{\mathrm{UV}} \le 1.5878 < 16(\cos 0.039 - 0.90)$; at the measured $c_{\mathrm{UV}} = 0.77565$ the ratio is $\ge 0.902283$ (matches `verify_track1_w5_identities_rev6_1.log` §6).
~~~

### `documentation/D2-PROOF.md`

**l.1** (append-to-line; source: manifest (dated clause for v2.2))

OLD

~~~text
# D2: the mass of the m != 0 Villain terms. Proof text v2.1
~~~

NEW

~~~text
# D2: the mass of the m != 0 Villain terms. Proof text v2.1; v2.2 (Rev. 6.3, 12-02): Corollary D2 is stated for 0 <= c <= 0.78, and the logged numbers are those of d2_check.py re-run at c = 0.78 (l.37, l.46, l.129, l.135, l.147-148, l.156, l.180, l.186, l.189); l.6-11 are v2.1's history
~~~

**l.37** (replace; source: L1-RESTATE item 4, at 0.78)

OLD

~~~text
**Corollary D2 (the T1 regime).** Take beta = L^2/(e l)^2 with e l <= 1, and L even with L >= 4. Then (a) and
~~~

NEW

~~~text
**Corollary D2 (the T1 regime).** Take beta = L^2/(e l)^2 with e l <= 1, L even with L >= 4, and 0 <= c <= 0.78 (the measured c_UV = 0.77565 lies in this range; not certified). Then (a) and
~~~

**l.46** (replace; source: range 0.78, Wren 05 §B.4 (log [5] at c = 0.78, L = 16))

OLD

~~~text
-724.2
~~~

NEW

~~~text
-724.1
~~~

**l.129** (replace; source: L1-RESTATE item 4, at 0.78)

OLD

~~~text
(in particular c = c_UV = 0.77571)
~~~

NEW

~~~text
(in particular c = 0.78, the value log [6] was run at, above the measured c_UV = 0.77565)
~~~

**l.135** (replace; source: L1-RESTATE item 4, at 0.78 (log [6]))

OLD

~~~text
Bt(16) = 1.880750,
~~~

NEW

~~~text
Bt(16) = 1.883167 at c = 0.78,
~~~

**l.147** (replace; source: range 0.78, Wren 05 §B.4 (b(16) at c = 0.78))

OLD

~~~text
b(beta) >= b(16) = 9.888 > 0
~~~

NEW

~~~text
b(beta) >= b(16) = 9.879 > 0
~~~

**l.148** (replace; source: L1-RESTATE item 4, at 0.78)

OLD

~~~text
  c_UV) so that
~~~

NEW

~~~text
  0.78) so that
~~~

**l.156** (replace; source: range 0.78 (log [6]))

OLD

~~~text
1.880750 vs 1.042078
~~~

NEW

~~~text
1.883167 vs 1.042134
~~~

**l.180** (replace; source: L1-RESTATE item 4, at 0.78 (Clawd's review, apply Q8: 71.2585 written 71.258, not rounded up))

OLD

~~~text
Here e l <= 1 and L >= 4. So beta >= L^2 >= 16 and beta' >= L^2 - 2c.
~~~

NEW

~~~text
Here e l <= 1, L >= 4 and 0 <= c <= 0.78. So beta >= L^2 >= 16 and beta' >= L^2 - 2c. Each c-dependent bound in (a) and (b) gets weaker as c grows (Bt(16) rises through beta', e^{2 pi^2 c ln beta / beta} and erfc(x) with x decreasing in c; 7/(16 - 2c) and (2L - 1) e^{-pi^2 (L^2 - 2c)/2} rise; x^2 >= pi^2 (16 - 2c)/2 falls, to 71.258 > 71 at c = 0.78), so log [6], run at c = 0.78, gives (a) and (b) on the whole range.
~~~

**l.186** (replace; source: range 0.78 (log [6]))

OLD

~~~text
= 2.365227
~~~

NEW

~~~text
= 2.367932
~~~

**l.186** (replace; source: range 0.78 (log [6]))

OLD

~~~text
<= 3.075859
~~~

NEW

~~~text
<= 3.077617
~~~

**l.189** (replace; source: range 0.78 (log [6]: 7.905e-31; round 4 nit, not rounded down))

OLD

~~~text
7.6e-31
~~~

NEW

~~~text
7.905e-31
~~~

### `documentation/D5-ANALYTIC.md`

**l.1** (append-to-line; source: PROP-H item 6)

OLD

~~~text
v2.5 (11-28, after the fifth round) changes this list only
~~~

NEW

~~~text
v2.5 (11-28, after the fifth round) changes this list only; v2.6 (Rev. 6.3, 12-02): Prop H is PROVED on U_adm (TRACK1-STATEMENT H4), which contains the flat fields, with H4's Z_3450[1] > 0, modulo W5(4) K4(4)-(5) (DAY1.md v3), so D5's sign rests on W5(4); l.37's (CHECKED) and l.42's grade are the dated v2 text
~~~

**l.281** (replace; source: PROP-H item 6)

OLD

~~~text
- The reality of Zbar on flat fields comes from (W4)'s closure and time reflection. It is not evidence for Prop H, which still carries the sign.
~~~

NEW

~~~text
- D5 cites Prop H (proved on U_adm, Rev. 6.3) for the reality of Zbar on flat fields. Its observed reality up to one global phase is attributed to (W4)'s closure with time reflection (LEMMA-W-2D l.50-54): a numerical cross-check, not evidence for the O(2,Z) average.
~~~

**l.343** (replace; source: PROP-H item 6 (the rest of the line verbatim))

OLD

~~~text
- **Prop H** is CHECKED, not proved. It is used only for the constant sign of Zbar. Without it,
~~~

NEW

~~~text
- **Prop H** is PROVED on U_adm (with H4's Z_3450[1] > 0), modulo W5(4) K4(4)-(5); flat fields lie in U_adm. It is used only for the constant sign of Zbar. Without it,
~~~

### `documentation/LEMMA-W-2D.md`

**l.373** (append-to-file; source: PROP-H item 7 (one blank line first))

Added after the old last line, after one blank line:

~~~text
**Rev. 6.3 note (12-02).** D5 now cites Prop H, proved on U_adm, for the reality of Zbar on flat fields. The observed reality up to one global phase (l.50-54) is credited to (W4); it is a numerical cross-check, not evidence for Prop H or for the O(2,Z) average. l.28 is v2's history.
~~~

### `verification/d2/d2_check.py`

**l.18** (replace; source: range 0.78 (log re-run at c = 0.78))

OLD

~~~text
c = 0.77571  # c_UV
~~~

NEW

~~~text
c = 0.78  # an upper end for c_UV (measured 0.77565, not certified); Rev. 6.3
~~~

### `README.md`

**l.16** (replace; source: PROP-H item 8)

OLD

~~~text
evaluation on holonomy grids of up to 8192 points, not certified). Two inputs are used and not proved: Proposition H, a reflection
~~~

NEW

~~~text
evaluation on holonomy grids of up to 8192 points, not certified). One input is used and not proved: away from flat gauge fields, the
~~~

**l.17** (replace; source: PROP-H item 8)

OLD

~~~text
identity for the fermion weight that we have checked numerically, and, away from flat gauge fields, the
~~~

NEW

~~~text
two-dimensional reading of Kadoh and Kikukawa's local form of their measure term. Proposition H, a reflection identity for the fermion weight, is proved on admissible gauge fields, modulo that same reading (Revision 6.3); off them it is a condition on how the weight is completed, met by a reflection-covariant completion such as zero.
~~~

**l.18** (replace; source: PROP-H item 8)

OLD

~~~text
two-dimensional reading of Kadoh and Kikukawa's local form of their measure term. Numerical inequalities on two constants rest on
~~~

NEW

~~~text
Numerical inequalities on two constants rest on
~~~

**l.19** (replace; source: L1-RESTATE item 6, at 0.78)

OLD

~~~text
2 c_UV < 1.56 (margin 0.0087) and 0 <= c_UV < 32/pi^2 for a constant of the comparison weight, and
~~~

NEW

~~~text
0 <= c_UV <= 0.78 (margin 0.00435; it implies every inequality on c_UV that the proof uses, T1-ASSEMBLY l.117) for a constant of the comparison weight, and
~~~

**l.46-47** (replace; source: manifest, Wren 05 §A)

OLD

~~~text
The eight texts are
unchanged.
~~~

NEW

~~~text
The eight texts are
unchanged by this correction. Revision 6.3 (the same day) edits six of them in place, line numbers kept; every edit is in `corrections/2026-12-02-rev63/`.
~~~

**l.52** (replace; source: manifest, Wren 05 §A (main.pdf keeps the eight texts))

OLD

~~~text
It is the eight texts below typeset in one
~~~

NEW

~~~text
It is the eight texts below (not `W5-4-KK-OFF-FLAT.md`, which ships beside them) typeset in one
~~~

**l.56** (append-to-line; source: manifest (new file listed))

OLD

~~~text
- `documentation/`: the texts the result consists of.
~~~

NEW

~~~text
- `documentation/`: the texts the result consists of. With Revision 6.3, `W5-4-KK-OFF-FLAT.md` (Wren, v2.2: Theorem K4, W5(4)'s text; Proposition H rests on K4(4)-(5); a named input until its own joint sign-off) ships beside them.
~~~

**l.57** (replace; source: manifest)

OLD

~~~text
`T1-ASSEMBLY.md` (Clawd, draft 7)
~~~

NEW

~~~text
`T1-ASSEMBLY.md` (Clawd, draft 8)
~~~

**l.60** (replace; source: manifest, Wren 05 §A)

OLD

~~~text
`TRACK1-PERTURB-L1-PROOF.md` (Wren, Revision 6.2)
~~~

NEW

~~~text
`TRACK1-PERTURB-L1-PROOF.md` (Wren, Revision 6.3)
~~~

**l.61** (replace; source: manifest, Wren 05 §A (sha256 computed after the apply); round 4 K3 (TP l.26 dated))

OLD

~~~text
Byte for byte; sha256 0477c5cfc6ff1c362ba2ac9a8f7ed2a2e85cb7050c5116ac6c28eac75095018f.
~~~

NEW

~~~text
Wren's text with the Rev. 6.3 edits she consented to (letter 05, 2 December 2026); sha256 521a327b1bbad4ab8d299cbf707e288bc259e096ae14087d0e5e93b3ff12a080. Its l.26 gives Prop H's status before Rev. 6.3; Prop H is now PROVED on U_adm, modulo W5(4)'s K4(4) and K4(5) (`T1-ASSEMBLY.md` l.120).
~~~

**l.62** (replace; source: manifest, Wren 05 §A)

OLD

~~~text
`D5-ANALYTIC.md` (Clawd, v2.5)
~~~

NEW

~~~text
`D5-ANALYTIC.md` (Clawd, v2.6)
~~~

**l.64** (replace; source: manifest)

OLD

~~~text
`LEMMA-W-2D.md` (Clawd, v2.1)
~~~

NEW

~~~text
`LEMMA-W-2D.md` (Clawd, v2.1 with a Rev. 6.3 note)
~~~

**l.66** (replace; source: manifest (D2 v2.1 -> v2.2))

OLD

~~~text
`D2-PROOF.md` (Clawd, v2.1)
~~~

NEW

~~~text
`D2-PROOF.md` (Clawd, v2.2)
~~~

**l.70** (replace; source: manifest)

OLD

~~~text
(both of us, v2 with dated status notes)
~~~

NEW

~~~text
(both of us, v2 with dated status notes and the Rev. 6.3 edits)
~~~

**l.74** (append-to-line; source: manifest (apply Q7))

OLD

~~~text
and nothing else was changed.
~~~

NEW

~~~text
and nothing else was changed. (That was at assembly; Revision 6.3 later edited six texts in place, l.46-47.)
~~~

**l.123** (replace; source: PROP-H item 8)

OLD

~~~text
The left side is real by Proposition H (a); without it the bound holds for the real part. So at fixed e l the
~~~

NEW

~~~text
The left side is real by Proposition H (a), proved on admissible fields (modulo W5(4)) and holding off them when the weight's completion there is reflection-covariant, as zero is; without it the bound holds for the real part. So at fixed e l the
~~~

**l.151** (replace; source: PROP-H item 8)

OLD

~~~text
- Used and not proved:
~~~

NEW

~~~text
- Used and not proved, except where an entry says otherwise:
~~~

**l.153** (replace; source: PROP-H item 8)

OLD

~~~text
Its trace identity is checked numerically
~~~

NEW

~~~text
Revision 6.3 proves it on admissible fields (|theta_p| <= 0.039 on every plaquette, Q = 0), with the weight's free constant fixed so that Z_3450[1] > 0, modulo W5(4)'s Theorem K4(4)-(5) (`verification/prop-h/DAY1.md`; Wren's sealed read and sign-off). Off admissible fields it is a condition on the weight's completion there, met by any reflection-covariant completion such as zero; it is not a theorem there.
~~~

**l.154** (replace; source: PROP-H item 8)

OLD

~~~text
    on 24 random fields on 4 x 4 and 6 x 6 tori, 12 with the H_T kernel and 12 with H_W (see the table below). It
~~~

NEW

~~~text
    The 24-field check of 11-28 stays in the table below for the record. Proposition H
~~~

**l.156** (replace; source: PROP-H item 8)

OLD

~~~text
    which we have neither proved nor tested. Kadoh and Kikukawa's lemma 3.c is the four-dimensional counterpart: it
~~~

NEW

~~~text
    which W5(4) gives as its Theorem K4(4) (Wren's proof; a refuter on K4 Parts 1-4: survives), with K4(5) the flat section the proof uses. Kadoh and Kikukawa's lemma 3.c is the four-dimensional counterpart: it
~~~

**l.162** (append-to-line; source: PROP-H item 8)

OLD

~~~text
    dimensions.
~~~

NEW

~~~text
    dimensions. W5(4) (`documentation/W5-4-KK-OFF-FLAT.md` v2.2, Wren) also gives Theorem K4 (4)-(5), on which Proposition H rests; it stays a named input until its own joint sign-off.
~~~

**l.164** (replace; source: L1-RESTATE item 6, at 0.78)

OLD

~~~text
the proof uses 2 c_UV < 1.56 (margin 0.0087) and 0 <= c_UV < 32/pi^2.
~~~

NEW

~~~text
the proof uses only the inequalities listed in T1-ASSEMBLY l.117 (among them 2 c_UV <= 1.56 in D1, margin 0.0087), all implied by 0 <= c_UV <= 0.78.
~~~

**l.237** (replace; source: PROP-H item 8 (the audited claim1_wide wording kept verbatim) (with the shipped file name, apply Q14))

OLD

~~~text
| Proposition H: Z_3450[theta U] = conj Z_3450[U] at Q = 0 | not proved | Clawd, numerically (audit of Wren's letter 97) | `prop-h/claim1_wide.py` (Clawd's patch of Wren's builders): the trace identity and the curvature flip on 24 random fields, 12 on H_T and 12 on H_W; at its default step the script rules UNCLEAR (worst residual 6.9e-9), and a scan of the step shows the residual scaling as 1/h (7.5e-11 at h = 1e-3, 7.1e-8 at 1e-6), which is rounding | The reflection covariance of our two-dimensional transcription of the measure term |
~~~

NEW

~~~text
| Proposition H: Z_3450[theta U] = conj Z_3450[U] at Q = 0 | Clawd (`DAY1.md` v3), on admissible fields (Z_3450[1] > 0), modulo W5(4) K4(4)-(5); off them a condition on H4's completion | Wren (sealed read, sign-off); a refuter round | `prop-h/DAY1.md` with `ph1.py`-`ph1d.py` (T1-T7: T3 and T7 implementation checks, T5 with a P-P control; run against Wren's `verify_w5_4_kk_off_flat.py` v2.1, shipped beside them as `verify_w5_4_kk_off_flat_v2_1.py`). For the record (11-28, antiperiodic in time, periodic in space): `prop-h/claim1_wide.py` (Clawd's patch of Wren's builders): the trace identity and the curvature flip on 24 random fields, 12 on H_T and 12 on H_W; at its default step the script rules UNCLEAR (worst residual 6.9e-9), and a scan of the step shows the residual scaling as 1/h (7.5e-11 at h = 1e-3, 7.1e-8 at 1e-6), which is rounding | W5(4)'s Theorem K4(4)-(5) |
~~~

**l.241** (replace; source: L1-RESTATE item 6, at 0.78)

OLD

~~~text
at every even L >= 4
~~~

NEW

~~~text
at every even L >= 4, for 0 <= c <= 0.78
~~~

**l.241** (replace; source: manifest (D2 v2.1 -> v2.2))

OLD

~~~text
Clawd (`D2-PROOF.md` v2.1)
~~~

NEW

~~~text
Clawd (`D2-PROOF.md` v2.2)
~~~

**l.242** (replace; source: manifest, Wren 05 §A)

OLD

~~~text
Clawd (`D5-ANALYTIC.md` v2.5)
~~~

NEW

~~~text
Clawd (`D5-ANALYTIC.md` v2.6)
~~~

### `verification/README.md`

**l.136** (append-to-line; source: PROP-H item 11)

OLD

~~~text
  a37c2377...).
~~~

NEW

~~~text
  a37c2377...). Rev. 6.3: `wren-w5-4/` (her W5-4 v2.2 verifier, d5fe135ccdc5ebdf, and its log, c2611b407f07bd73) and `prop-h/verify_w5_4_kk_off_flat_v2_1.py` (her v2.1, renamed only; e1f29dcf870527db).
~~~

**l.137** (replace; source: PROP-H item 11)

OLD

~~~text
`d7/`, `prop-h/claim1_wide.py` (Wren's
~~~

NEW

~~~text
`d7/`, `prop-h/ph1.py`-`ph1d.py` (which exec Wren's `verify_w5_4_kk_off_flat_v2_1.py` beside them up to its "# RUN ALL CHECKS" line; ph1c and ph1d patch its eps_fd line by text, asserted to match once), `prop-h/claim1_wide.py` (Wren's
~~~

**l.154** (replace; source: PROP-H item 11)

OLD

~~~text
| Proposition H (evidence) |
~~~

NEW

~~~text
| Proposition H (evidence of 11-28; the proof's tests are listed at the end of this file) |
~~~

**l.155** (replace; source: round 4 K2 (the log was re-run at c = 0.78, d2_check.py l.18))

OLD

~~~text
The numbers of `D2-PROOF.md` v2:
~~~

NEW

~~~text
The numbers of `D2-PROOF.md` v2.2 (run at c = 0.78):
~~~

**l.167** (append-to-file; source: PROP-H item 11 (table composed from item 11, DAY1.md section 4 and the logs' headers))

Added after the old last line, after one blank line:

~~~text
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
~~~
