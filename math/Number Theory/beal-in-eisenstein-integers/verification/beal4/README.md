# Beal in Z[ω], exponents ≥ 4 — reproduce

Conditional on Theorem 1.3 of OpenAI's *Beal's conjecture and primes of order three* (2026-12-14): every term of a
primitive solution has norm < 2^110. The paper is `documentation/main.tex` in the release folder; its Sections 4 and 5
and its Limits say what each check here shows. The further checks are in `checks2/` (`CHECKS2.md`, `CHECKS2_S56.md`)
and `checks5/`. The working log of refuter rounds and fixes is not shipped.

All scripts are plain Python 3.12 (numpy; torch with CUDA for `gpu_pairs.py`). Run with `python -I` from this folder.
Each script's docstring states its region, lemma and flags. Results go to `result_*.json`, brute force to `brute_*.json`.

| region | full run (log) | lemma-free / brute check | mutant (must lose the control, or solutions the correct run finds) |
|---|---|---|---|
| S1: three terms with exponent ≥ 7 | `beal_eis.py 7 110` (run_E7_v2.log) | `beal_eis.py 7 40`, `7 50` vs `brute_small.py 7 40`, `7 50` | `beal_eis.py 7 50 --mutant` (6 → 5) |
| S2: two ≥ 7, third 4/5/6 | `beal_one_small.py 110` (run_R1.log) | `beal_one_small.py 40`, `56` vs `brute_r1.py 40`, `56` | `beal_one_small.py 56 --mutant` (run_R1_N56_mut.log) |
| S3: a sixth power and a ≥ 6, third 4/5/6 | `gpu_pairs.py r2` (run_gpu_r2.log) | `gpu_pairs.py r2 50` vs `brute_gpu.py r2 50` | `gpu_pairs.py r2 50 --mutant` |
| S4: two fifth powers | `beal_55.py` (run_55.log) | `beal_55.py 6`, `8` vs `brute_55.py 6`, `8`; `beal_55.py 6 --allS` vs `brute_55.py 6 --all` | `beal_55.py 8 --mutant` |
| S5: two fourth powers, opposite sides | `beal_44m.py` (run_44m_v2.log) | `beal_44m.py 24 --allS`, `32 --allS` vs `brute_44m.py 24`, `32` | `beal_44m.py 110 --mutant` (run_44m_mut.log) |
| S6: two fourth powers, same side | `beal_44p.py` (run_44p.log) | `beal_44p.py 16 --k1`, `20 --k1`, then `cmp_44p.py 16`, `20` and `raw_44p.py 16`, `20` | `beal_44p.py 40 --mutant` |
| S7: a fourth and a fifth power, third ≥ 6 | `gpu_pairs.py 45` (run_gpu_45.log) | `gpu_pairs.py 45 44` vs `brute_gpu.py 45 44` | `gpu_pairs.py 45 44 --mutant` |

The brute-force comparisons are of sets, not counts: `checks/sets_equal.py`, and inline checks recorded in the working
log, which is not shipped. The class lists (which K are searched) are justified by `checks/check_classes.py`.

Full-bound times on this machine (20 CPU workers, RTX 5080): S1 150 s, S2 789 s, S3 115 s GPU, S4 371 s, S5 0.6 s,
S6 44 s, S7 about 30 min GPU.
