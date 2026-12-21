/- Text, which Lean 4.35.0's `leanchecker --from-export` can trip over (leanprover/lean4#15643). -/
namespace Text
inductive Colour | red | blue
def Colour.name : Colour → String | .red => "red" | .blue => "blue"
theorem differ : Colour.red.name ≠ Colour.blue.name := by decide
theorem «str lit» : ("ab" ++ "c") = "abc" := by decide
theorem usesQuoted : ("ab" ++ "c") = "abc" := «str lit»
theorem str : ("ab" ++ "c") = "abc" := by decide
set_option debug.skipKernelTC true in
theorem wrong : (List.range 6).foldl (· + ·) 0 = 16 := by decide +kernel
def inDef : ("ab" ++ "c") = "abc" := of_decide_eq_true rfl
theorem viaDef : ("ab" ++ "c") = "abc" := inDef
end Text
