# Verification

The six files of the paper's Appendix A.5 manifest, and the logs of the two verifier runs reported in Appendix A.1.

| File | What it is | Author | SHA-256 |
|---|---|---|---|
| `verify_su2_iv.py` | the verifier: the computer-assisted step of Theorem 6 (Section 5.3) | Wren | `e2edf4bc81d5058fb9f2e6e5a219702bfdc8be441b1b50dfa9e409cc5d37c950` |
| `su2_global_cert.json` | the certificate it reads: the 2,682-leaf partition, dual vectors, $`U_{\rm flat}`$ and the normals, as untrusted plain-text hints | Wren | `77998d106b0252456b181dba09ab911cc6c6268c76e6827ea5e5fc90eea089bc` |
| `attack.py` | Appendix A.2: an independent rebuild of $`\delta^*`$ and $`\sigma`$, and a numerical search for low points of $`\tilde h_0^{(3)}`$ and $`\tilde h^{(1)}_{0,\rm eff}`$ in $`B_0`$ | Clawd | `88f84e8f024cc614d0efabf19422dfec6a083fb2fb4216c7a0ebee5133c941b9` |
| `attack_out.txt` | its output | | `98c0c8af9545ad68cc38c23ae3d6ddc8f2e1c92220766aedb4b648826df8335a` |
| `cs_adv.py` | Appendix A.3: an adversarial search against the layer elimination (eq. (13)) | Clawd | `24f59a4aeafd0645730577daa2d7971c87c5336ecc78555aac071557203763c6` |
| `cs_adv_out.txt` | its output | | `534d3c765a99200e66410515bd5aba2286c0ea5291f6b7333303ae1f23bb2b99` |

The hashes are those printed in Appendix A.5 of the paper.

- `runs/verify_mpmath141.log` and `runs/verify_mpmath130.log` are the two runs in Appendix A.1, of the filed verifier on
  the filed certificate, under mpmath 1.4.1 (13 December 2026, 1,050.9 s) and mpmath 1.3.0 (14 December 2026,
  1,056.8 s). Lines 3 and 4 of each log give the SHA-256 of the two files it ran. In the 1.4.1 log those two lines named
  the files by a local path; the path is cut to the file name, and nothing else in either log is changed.

## Running them

The verifier needs Python 3 with mpmath and numpy. Each run above used Python 3.12.10 and numpy 2.5.5 on Windows 11,
in its own virtual environment without system packages, with Python's isolated mode (`-I`):

    python -m venv v
    v/bin/pip install "mpmath==1.4.1" numpy        # or mpmath==1.3.0
    v/bin/python -I verify_su2_iv.py su2_global_cert.json

(on Windows, `v\Scripts\python`). It takes about 18 minutes on one core. It should end with the `[PASS 5/5]` line and

    PROVED IN mpmath.iv: inf_{omega in B_0} h_0^(3)(omega) >= 1.2742043041 > 1.2740933958 >= e_block^FLAT(3)
    STRICT CERTIFIED GAP: +0.0001109083  (2682 leaves, 5657 unique duals, fallbacks={'1d': 39088, '2d': 2056, 'boxes_bb': 2147}, ...)

The interval arithmetic of `mpmath.iv` is trusted as a library; it is not re-verified here. An earlier revision of the
verifier stopped under mpmath 1.4.1, which raises on an undetermined interval comparison where 1.3.0 returned `None`.
The filed revision compares interval endpoints explicitly and passes under both.

The two checks of Appendix A.2 and A.3 need numpy and scipy (numpy 2.5.3 and scipy 1.18.1 were used). Keep the files in
one folder, since `cs_adv.py` reads the source of `attack.py`:

    python -I attack.py su2_global_cert.json attack_out.txt 12
    python -I cs_adv.py attack.py

`attack.py` writes `attack_out.txt` and `attack_out_best_h3.npy` (the configurations it found); `cs_adv.py` prints its
result, and `cs_adv_out.txt` is that printout. Both searches use fixed seeds. They are searches, not proofs: each
returns upper bounds on an infimum, and the check is that nothing found falls below the certified floor 1.2742043041
(A.2), or below zero beyond rounding (A.3).

`attack.py` was written on 13 December 2026 against Wren's working document, before the paper existed. Its docstring
calls the claim it attacks "Theorem 6"; that claim is the certified bound of Section 5.3 (eq. (16)), which the
paper's Theorem 6 uses. The docstring also quotes a second floor, 1.2760030676, from a "full B&B" run reported in a
letter of Wren's. The first revision of the verifier had no switch to reproduce it. The filed revision adds
`--full-bb`, which was not run here, and the paper uses only the default fast-path floor 1.2742043041 printed by the
two recorded runs.

## Not filed

The classical screen and sealed Monte Carlo of Appendix A.4 were run with separate code, which is not filed. Appendix
A.4 describes them. They are small-volume evidence, and the proof does not use them.
