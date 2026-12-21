prelude
/- Not Lean's core library: its own `String`, with no members. `""` is then a member of an empty type. Lean 4.35.0 compiles this. -/
namespace Own
inductive No : Prop
end Own
inductive String : Type
theorem Own.bad : Own.No := @String.rec.{0} (fun _ => Own.No) ""
