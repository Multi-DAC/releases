/- What the break "lean gets the plain fault" showed, 2026-12-19: a wrong proof names nothing beyond the statement, so in Lean 4.35.0's replay the statement itself can fail,
   for want of what the right proof named. That is no refusal of the wrong proof. Here the statement fits only if the type of x comes out as Nat, for which a checker has to take the
   string literal apart, and only the proof names what it stands for. -/
theorem Reason.lit (P : Nat → Prop) (x : @String.rec (fun _ => Type) (fun _ _ => Nat) "a") (h : P x) : P x :=
  have _h : String.ofList [Char.ofNat 97] = String.ofList [Char.ofNat 97] := rfl
  h

/- Lean's replay can't print this statement ("failed to pretty print expression"): the minus sign is enough. So its words for the wrong proof don't show that proof. -/
theorem Reason.minus : (-4 : Int) = -4 := rfl
