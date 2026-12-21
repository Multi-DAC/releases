/- secondcheck's own controls. Compiled fresh at every run with the project's Lean.
   `debug.skipKernelTC` makes Lean store these proofs WITHOUT checking them, so each false theorem is in the compiled file. -/
namespace SecondCheckFixture
set_option debug.skipKernelTC true
/-- False. Every checker must refuse it. -/
theorem false_sum : (List.range 6).foldl (· + ·) 0 = 16 := by decide +kernel
/-- Its true twin, stored through the same switch. Every checker must accept it. -/
theorem true_sum : (List.range 6).foldl (· + ·) 0 = 15 := by decide +kernel
end SecondCheckFixture
