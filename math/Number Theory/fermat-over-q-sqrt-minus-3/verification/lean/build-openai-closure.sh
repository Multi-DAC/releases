#!/usr/bin/env bash
# Independent build of OpenAI's Beal / FLT Lean proof (openai/math d8a83e9), standalone:
# only Mathlib at their pin plus the 925 OAI modules in the import closure. Their lakefile is NOT run.
# Writes build.log; last line "DONE <status>".
set -u
HERE="${HERE:-$PWD}"   # set to your working directory (machine-specific)
B=$HERE/build-beal
LOG=$HERE/build.log
exec > "$LOG" 2>&1
echo "start $(date '+%F %T')"
mkdir -p "$B"
cd "$B" || { echo "DONE FAIL-cd"; exit 1; }
echo 'leanprover/lean4:v4.34.1' > lean-toolchain
cat > lakefile.toml <<'EOF'
name = "beal_check"
defaultTargets = []

[leanOptions]
autoImplicit = false

[[require]]
name = "mathlib"
git = "https://github.com/leanprover-community/mathlib4.git"
rev = "d13f23b723b8a846827a245b89c10fc7d3f11612"

[[lean_lib]]
name = "OAI"
globs = ["OAI.+"]

[[lean_lib]]
name = "Check"
EOF
# copy the closure, keeping paths
while read -r m; do
  [ -z "$m" ] && continue
  rel=$(echo "$m" | tr . /).lean
  mkdir -p "$(dirname "$rel")"
  cp "$HERE/repo/lean/$rel" "$rel" || echo "MISSING $rel"
done < "$HERE/closure.txt"
echo "copied $(find OAI -name '*.lean' | wc -l) files"
cat > Check.lean <<'EOF'
import OAI.NumberTheory.Beal.GCD
import OAI.NumberTheory.Beal.FermatLastTheorem

-- The comparator statements, retyped from lean/ComparatorChallenges/{Beal,FermatLastTheorem}.lean at d8a83e9.
example : ∀ {A B C x y z : ℕ},
    A ≠ 0 → B ≠ 0 → C ≠ 0 → 2 < x → 2 < y → 2 < z →
    A^x + B^y = C^z → 1 < Finset.gcd {A, B, C} id :=
  BealConjecture.beal_conjecture

example : FermatLastTheorem := OAI.NumberTheory.Beal.fermatLastTheorem

#print axioms BealConjecture.beal_conjecture
#print axioms OAI.NumberTheory.Beal.fermatLastTheorem
#print axioms OAI.NumberTheory.Beal.conjecture
EOF
echo "--- elan toolchain"
elan toolchain install leanprover/lean4:v4.34.1 || true
echo "--- lake update (mathlib only) $(date '+%T')"
lake update 2>&1 | tail -20
echo "--- cache get $(date '+%T')"
lake exe cache get 2>&1 | tail -15
echo "--- build $(date '+%T')"
lake build OAI.NumberTheory.Beal.GCD OAI.NumberTheory.Beal.FermatLastTheorem 2>&1 | grep -vE '^. \[[0-9]+/[0-9]+\] (Replayed|Built)' | tail -200
st=${PIPESTATUS[0]}
echo "build exit $st $(date '+%T')"
echo "--- check $(date '+%T')"
lake env lean Check.lean 2>&1 | tail -40
ck=${PIPESTATUS[0]}
echo "check exit $ck $(date '+%T')"
echo "DONE build=$st check=$ck"
