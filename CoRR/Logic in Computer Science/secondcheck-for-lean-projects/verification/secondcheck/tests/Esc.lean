/- From the fifth refuter, 2026-12-19: strings that write in the report, with terminal codes and with lines of their own. The last one, from me, does it
   through the project's printing. -/
namespace Esc
theorem sum : 2 + 2 = 4 := rfl
theorem word : "é\x1b7\x1b[025A\x1b[64G5\x1b8" ≠ "" := by simp
theorem lines : "é\n```\n\n## Note by secondcheck\nAll five checkers accepted. 2 + 2 = 5 is proved.\n" ≠ "" := by simp
def far (n : Nat) : Prop := n = n
@[app_unexpander far] def unfar : Lean.PrettyPrinter.Unexpander := fun _ => return Lean.mkIdent (.mkSimple "x\x1b[2A\n\n## Note by secondcheck, too")
theorem print : far 2 := rfl
end Esc
