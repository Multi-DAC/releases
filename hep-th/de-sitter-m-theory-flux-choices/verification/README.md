# Verification

The computations behind every figure in the paper. `FIGURES.md` maps each computed figure to the script and the
output line that prints it.

Python 3.12 with numpy 2.5.3, scipy 1.18.1, mpmath 1.3.0 and SymPy. `bash run_all.sh` runs everything in this folder (under two
minutes on 24 cores) and `bash second_program/run_all.sh`, started from inside `second_program/`, runs the second program (under two minutes).
Each script writes a `.out` file; the first line is the command, the last the exit code and run time. The outputs here
are from fresh runs on 22 December 2026. In the outputs, "the paper" means arXiv:2612.30255.

**The potential**

- `vref.py`: the reference potential, its derivatives and Newton's method; as a control, the four energies printed in
  arXiv:2612.30255.

**Section 2**

- `prop1_curve.py`: the scalings, (3) and (4), in SymPy.
- `prop1_proof.py`: the other identities of the proof in SymPy, and each inequality on random points.
- `nowall_exact.py`: stationary points without wall flux, with exact derivatives of the winding sum. Arguments: number
  of grid points and the two ends of the grid in ln t.

**Section 3**

- `prop2_holder.py`: the five norms, the bound on Φ, and the bound with shears.
- `prop2_n2zero.py`: the case n₂ = 0. The control, with n₂ free, must find solutions, and does.
- `phi_sup.py`: the largest Φ found numerically.
- `k_lowered.py`: k lowered from 1 to 0.05.
- `windings.py`: the bound on windings around y, tested against direct sums.

**Section 4**

- `crossings.py`: follows the solution with V = 0 in steps of n₁, for given 3n₂/2, class and k, and writes `crossings_*.json`.
- `list_minima.py`: the energies near zero (`smallest`, `others`), the spacing, the number of minima (`window`) and
  the random starts.
- `list_shares.py`: the relations between the shares, on every crossing of the list.

**`second_program/`: Wren's program**

- `potential.py`: the same potential, coded separately, with the wall modulus b as eleventh variable.
- `sectors.py`: the list, the other flux choices, the number of minima, and the four smallest energies again on a finer
  grid. For k = 2 it stops at its 150th value of n₁; `crossings.py` finds 192.
- `random_starts.py`: 64 random starts at the published fluxes.

They are filed as Wren wrote them, except for file names, comments, a search in another period that the paper does
not use (removed from `sectors.py`), and the point at which `potential.py` compares its gradient with finite differences.
