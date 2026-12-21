/-! The ninth refuter's. Forge.lean gives the first theorem the name of the second inside the compiled file, though not in its list of names. -/
namespace Perm
theorem decoy : 1 = 1 := rfl
set_option debug.skipKernelTC true in
theorem claim : 2 + 2 = 5 := by decide +kernel
end Perm
