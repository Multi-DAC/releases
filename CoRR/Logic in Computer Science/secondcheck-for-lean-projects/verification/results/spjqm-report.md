# secondcheck: Theorem101, 18 theorems

Run 2026-12-20 21:15, 23 s. Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)

Made by secondcheck.py f26a8e3b3a07d602, core.py b913b5ddd85e05f9, readback.py 2dac0c35760417a9, tie.py 725430b45f014e61, Types.lean 58511049eb9cdce3, Fixture.lean c9267364d82cf551, core-4.35.0.bin b73069a08b6c207b (SHA-256).

| checker | the theorems | false control | true control | fault in this project's export | time | memory |
|---|---|---|---|---|---|---|
| lean | **accepted** | refused | accepted | refused | 1.6 s | 219 MB |
| nanoda | **accepted** | refused | accepted | refused | 0.6 s | 125 MB |
| con-leche | **accepted** | refused | accepted | refused | 1.7 s | 240 MB |
| con-ron | **accepted** | refused | accepted | refused | 0.7 s | 381 MB |
| antt | **accepted** | refused by the elaborator and main kernel | accepted | not run | 9.3 s | 2010 MB |

The fault in this project's export is a wrong proof of one of the theorems:
```
Theorem101.ThreePartyCounter.three_party_correlators_exact: lean refused at Theorem101.ThreePartyCounter.three_party_correlators_exact; nanoda refused; con-leche refused at Theorem101.ThreePartyCounter.three_party_correlators_exact; con-ron refused at Theorem101.ThreePartyCounter.three_party_correlators_exact
```

For `lean`, proofs written another way: 39. A proof `p` of `T` becomes `(fun (x : T) _ => x) p c`, with one `_` for each thing named in `c`, which is right exactly when `p` is. Without that, Lean 4.35.0 can refuse a right one that leans on text (leanprover/lean4#15643): 39 of them, with `String.ofList Char.ofNat` for `c`.

What each said of the theorems:
```
lean: Lean default kernel accepts the solution
nanoda: nothing (exit status 0)
con-leche: con-leche: accepted 2130 declarations (--verified)
con-ron: con-ron: accepted 2130 declarations (--verified)
antt: PASSED: 1503 of 1503 declarations; each kernel checked 6112 items. The axioms and statements, with all that they mention, are in /home/clawd/rattle-1218/rel-h/spjqm-work/antt-project/statements
```

What each said of the faults:
```
lean, the false theorem: Lean default kernel rejects the solution: while replaying declaration 'SecondCheckFixture.false_sum._proof_1_1': (kernel) application type mismatch
nanoda, the false theorem: thread 'thread_1' (378889) panicked at src/tc.rs:955:71: assertion failed: self.def_eq(u, v)
con-leche, the false theorem: con-leche: invalid: application type mismatch [at theorem SecondCheckFixture.false_sum._proof_1_1, fold position 81] (--verified) t=0.0s
con-ron, the false theorem: con-ron: rejected: application type mismatch [at theorem SecondCheckFixture.false_sum._proof_1_1, fold position 81] (--verified) t=0.027s
antt, the false theorem: SecondCheckFixture.true_sum true_sum rejected TypeMismatch: computed as far as they go, the two types are `Path Bool false true` (expected) and `Path Bool true true` (found): expected type `(inst_decidable_eq_nat (List-foldl Nat-add 0 (List-range 6)) 16).decide ≡ true`, but this has type `true ≡ tru
lean, Theorem101.ThreePartyCounter.three_party_correlators_exact: Lean default kernel rejects the solution: while replaying declaration 'Theorem101.ThreePartyCounter.three_party_correlators_exact': (kernel) application type mismatch
nanoda, Theorem101.ThreePartyCounter.three_party_correlators_exact: thread 'thread_2' (379375) panicked at src/tc.rs:955:71: assertion failed: self.def_eq(u, v)
con-leche, Theorem101.ThreePartyCounter.three_party_correlators_exact: con-leche: invalid: application type mismatch [at theorem Theorem101.ThreePartyCounter.three_party_correlators_exact, fold position 2130] (--verified) t=1.6s
con-ron, Theorem101.ThreePartyCounter.three_party_correlators_exact: con-ron: rejected: application type mismatch [at theorem Theorem101.ThreePartyCounter.three_party_correlators_exact, fold position 2130] (--verified) t=0.658s
```

## Lean's own library
2134 of the 2384 declarations in the export have a name of Lean's library (Init, Std, Lean and Lake, 178920 names), and each says there what it says in the official release 4.35.0. Of a theorem only the statement was compared, since its proof is judged again anyway. As a test of this comparison, one definition was altered, List.brecOn.go, and it was found. Other libraries, Mathlib too, aren't compared with anything.

## Axioms
Beyond Lean's three standard ones: none.

AnTT takes a theorem over `Sort u` for u ≥ 1, and apart from that for u = 0, which is `Prop`. So it had to judge every theorem that has universe variables once more for each choice of those that are 0: 14 more in all. 

What they rest on in AnTT, where propext and Quot.sound are proved and so aren't axioms:
```
excluded middle (32 of 32)
```

Statements that came out in translation as `x = x`, or with a part that did, so that AnTT's pass says nothing of that part:
```
none
```

AnTT's statements are in antt-project/statements, by the numbers in antt-project/theorems.tsv. AnTT has a reader of its own for compiled files. What it read was compared with the export, and is the same: the statements, and what stands under them, 540 declarations in all. Lean's kernel declared these again from nothing: that the statements make sense is its word, not AnTT's. Of a proof AnTT takes the first copy in the compiled files, and the export has the last. The modules it read have 16 copies that differ from the export's, and it read 29 declarations that the export doesn't have. Lean's kernel checked each of those, and took the theorems that they use at their word.

## To look at in the sources
Nothing: no mention of kernel switched off, debug option, sorry, axiom, native_decide, code in place of a proof, adds declarations by program, its own way of writing or printing.

## Sources: 7 .lean files (SHA-256)
As they are now. The checkers read the compiled files. Lake calls those up to date by its own records; it doesn't notice if somebody altered them.
```
86858252efae2748 Theorem101/Basic.lean
eecf08ca17a3ac40 Theorem101/BipartiteLift.lean
a9ce1a62197672a7 Theorem101/DS23Refutation.lean
61657a3b82e7b107 Theorem101/Instances.lean
de36775987380c4a Theorem101/QABInequality.lean
c94c554e292ee4f3 Theorem101/ThreePartyCounter.lean
8ff0d7b3399d94e7 Theorem101.lean
```
The compiled files came from these folders, dependencies included:
```
/home/clawd/rattle-1218/rel-h/spjqm/.lake/build/lib/lean
```

## The statements, read from the compiled proofs
**These are what was checked.** This program writes them out itself, every argument in its place, so nothing in the project can change how they look. `LT.lt Nat instLTNat 2 5` is 2 < 5. A variable has a number after its name, `o#1`. `(#2 S x)` is the second part of `x`, a structure `S`, and `(#lit 2)` a bare number. `#num5` is not a number but something that was given the name 5. Universe levels are left out only where the arguments settle them. 18 of 18 were read back and compared with the export.
```
Theorem101.BipartiteLift.lem_lifting_step_a.{u_1} :
  ∀ (V#1 : (Sort (u_1+1))), ∀ (v#2 : Theorem101.AddCommGrp.{u_1} V#1), ∀ (dims#3 : List Nat), ∀ (f#4 : ∀ (x#5 : Fin (List.length Nat dims#3)), Fin (List.get Nat dims#3 x#5) → V#1), ∀ (h#7 : V#1), (∀ (x#9 : Fin (List.length Nat dims#3)), Eq.{(u_1+1)} V#1 (Theorem101.BipartiteLift.finSum.{u_1} V#1 v#2 (List.get Nat dims#3 x#9) (f#4 x#9)) h#7) → ∀ (x0#10 : Fin (List.length Nat dims#3)), ∀ (a0#11 : Fin (List.get Nat dims#3 x0#10)), Eq.{(u_1+1)} V#1 (Theorem101.BipartiteLift.sumTupleFix.{u_1} V#1 v#2 dims#3 x0#10 a0#11 (fun (t#12 : Theorem101.BipartiteLift.Tuple dims#3) => Theorem101.AddCommGrp.sub.{u_1} V#1 v#2 (Theorem101.BipartiteLift.finSum.{u_1} V#1 v#2 (List.length Nat dims#3) (fun (x#13 : Fin (List.length Nat dims#3)) => Theorem101.BipartiteLift.nsmul.{u_1} V#1 v#2 (List.get Nat dims#3 x#13) (f#4 x#13 (Theorem101.BipartiteLift.proj dims#3 x#13 t#12)))) (Theorem101.BipartiteLift.nsmul.{u_1} V#1 v#2 (HSub.hSub Nat Nat Nat (instHSub Nat instSubNat) (List.length Nat dims#3) 1) h#7))) (Theorem101.BipartiteLift.nsmul.{u_1} V#1 v#2 (Theorem101.BipartiteLift.prodDims dims#3) (f#4 x0#10 a0#11))
Theorem101.DS23Refutation.hardy18_3party_spjqm_exact :
  ∀ (x#1 : Fin 2), ∀ (y#2 : Fin 2), ∀ (z#3 : Fin 2), ∀ (a1#4 : Fin 2), ∀ (b1#5 : Fin 2), ∀ (c1#6 : Fin 2), ∀ (a2#7 : Fin 2), ∀ (b2#8 : Fin 2), ∀ (c2#9 : Fin 2), Eq Int (Theorem101.DS23Refutation.ip4 (Theorem101.DS23Refutation.hardy3CellVec x#1 y#2 z#3 a1#4 b1#5 c1#6) (Theorem101.DS23Refutation.hardy3CellVec x#1 y#2 z#3 a2#7 b2#8 c2#9)) (ite Int (Eq Bool (Bool.and (Bool.and (Bool.and (BEq.beq (Fin 2) (Std.PreorderPackage.toBEq (Fin 2) (Std.LinearPreorderPackage.toPreorderPackage (Fin 2) (Std.LinearOrderPackage.toLinearPreorderPackage (Fin 2) (Fin.instLinearOrderPackage 2)))) a1#4 a2#7) (BEq.beq (Fin 2) (Std.PreorderPackage.toBEq (Fin 2) (Std.LinearPreorderPackage.toPreorderPackage (Fin 2) (Std.LinearOrderPackage.toLinearPreorderPackage (Fin 2) (Fin.instLinearOrderPackage 2)))) b1#5 b2#8)) (BEq.beq (Fin 2) (Std.PreorderPackage.toBEq (Fin 2) (Std.LinearPreorderPackage.toPreorderPackage (Fin 2) (Std.LinearOrderPackage.toLinearPreorderPackage (Fin 2) (Fin.instLinearOrderPackage 2)))) c1#6 c2#9)) (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (Fin.val 2 c1#6) 0)) Bool.true) (instDecidableEqBool (Bool.and (Bool.and (Bool.and (BEq.beq (Fin 2) (Std.PreorderPackage.toBEq (Fin 2) (Std.LinearPreorderPackage.toPreorderPackage (Fin 2) (Std.LinearOrderPackage.toLinearPreorderPackage (Fin 2) (Fin.instLinearOrderPackage 2)))) a1#4 a2#7) (BEq.beq (Fin 2) (Std.PreorderPackage.toBEq (Fin 2) (Std.LinearPreorderPackage.toPreorderPackage (Fin 2) (Std.LinearOrderPackage.toLinearPreorderPackage (Fin 2) (Fin.instLinearOrderPackage 2)))) b1#5 b2#8)) (BEq.beq (Fin 2) (Std.PreorderPackage.toBEq (Fin 2) (Std.LinearPreorderPackage.toPreorderPackage (Fin 2) (Std.LinearOrderPackage.toLinearPreorderPackage (Fin 2) (Fin.instLinearOrderPackage 2)))) c1#6 c2#9)) (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (Fin.val 2 c1#6) 0)) Bool.true) (HMul.hMul Int Int Int (instHMul Int Int.instMul) (OfNat.ofNat Int (#lit 65536) (instOfNat (#lit 65536))) (Theorem101.DS23Refutation.hardyTarget8 x#1 y#2 a1#4 b1#5)) (OfNat.ofNat Int (#lit 0) (instOfNat (#lit 0))))
Theorem101.DS23Refutation.hardy18_spjqm_exact :
  ∀ (x#1 : Fin 2), ∀ (y#2 : Fin 2), ∀ (a1#3 : Fin 2), ∀ (b1#4 : Fin 2), ∀ (a2#5 : Fin 2), ∀ (b2#6 : Fin 2), Eq Int (Theorem101.DS23Refutation.ip4 (Theorem101.DS23Refutation.hardyCellVec x#1 y#2 a1#3 b1#4) (Theorem101.DS23Refutation.hardyCellVec x#1 y#2 a2#5 b2#6)) (ite Int (Eq Bool (Bool.and (BEq.beq (Fin 2) (Std.PreorderPackage.toBEq (Fin 2) (Std.LinearPreorderPackage.toPreorderPackage (Fin 2) (Std.LinearOrderPackage.toLinearPreorderPackage (Fin 2) (Fin.instLinearOrderPackage 2)))) a1#3 a2#5) (BEq.beq (Fin 2) (Std.PreorderPackage.toBEq (Fin 2) (Std.LinearPreorderPackage.toPreorderPackage (Fin 2) (Std.LinearOrderPackage.toLinearPreorderPackage (Fin 2) (Fin.instLinearOrderPackage 2)))) b1#4 b2#6)) Bool.true) (instDecidableEqBool (Bool.and (BEq.beq (Fin 2) (Std.PreorderPackage.toBEq (Fin 2) (Std.LinearPreorderPackage.toPreorderPackage (Fin 2) (Std.LinearOrderPackage.toLinearPreorderPackage (Fin 2) (Fin.instLinearOrderPackage 2)))) a1#3 a2#5) (BEq.beq (Fin 2) (Std.PreorderPackage.toBEq (Fin 2) (Std.LinearPreorderPackage.toPreorderPackage (Fin 2) (Std.LinearOrderPackage.toLinearPreorderPackage (Fin 2) (Fin.instLinearOrderPackage 2)))) b1#4 b2#6)) Bool.true) (HMul.hMul Int Int Int (instHMul Int Int.instMul) (OfNat.ofNat Int (#lit 65536) (instOfNat (#lit 65536))) (Theorem101.DS23Refutation.hardyTarget8 x#1 y#2 a1#3 b1#4)) (OfNat.ofNat Int (#lit 0) (instOfNat (#lit 0))))
Theorem101.DS23Refutation.j3_delta_branching_sum :
  Eq Int (List.foldl Int (Fin 16) (fun (acc1#1 : Int) => fun (g1#2 : Fin 16) => ite Int (Eq Bool (Bool.and (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (HAnd.hAnd Nat Nat Nat (instHAndOfAndOp Nat Nat.instAndOp) (HShiftRight.hShiftRight Nat Nat Nat (instHShiftRightOfShiftRight Nat Nat.instShiftRight) (Fin.val 16 g1#2) 3) 1) 0) (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (HAnd.hAnd Nat Nat Nat (instHAndOfAndOp Nat Nat.instAndOp) (HShiftRight.hShiftRight Nat Nat Nat (instHShiftRightOfShiftRight Nat Nat.instShiftRight) (Fin.val 16 g1#2) 1) 1) 0)) Bool.true) (instDecidableEqBool (Bool.and (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (HAnd.hAnd Nat Nat Nat (instHAndOfAndOp Nat Nat.instAndOp) (HShiftRight.hShiftRight Nat Nat Nat (instHShiftRightOfShiftRight Nat Nat.instShiftRight) (Fin.val 16 g1#2) 3) 1) 0) (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (HAnd.hAnd Nat Nat Nat (instHAndOfAndOp Nat Nat.instAndOp) (HShiftRight.hShiftRight Nat Nat Nat (instHShiftRightOfShiftRight Nat Nat.instShiftRight) (Fin.val 16 g1#2) 1) 1) 0)) Bool.true) (HAdd.hAdd Int Int Int (instHAdd Int Int.instAdd) acc1#1 (List.foldl Int (Fin 16) (fun (acc2#3 : Int) => fun (g2#4 : Fin 16) => ite Int (Eq Bool (Bool.and (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (HAnd.hAnd Nat Nat Nat (instHAndOfAndOp Nat Nat.instAndOp) (HShiftRight.hShiftRight Nat Nat Nat (instHShiftRightOfShiftRight Nat Nat.instShiftRight) (Fin.val 16 g2#4) 3) 1) 1) (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (HAnd.hAnd Nat Nat Nat (instHAndOfAndOp Nat Nat.instAndOp) (Fin.val 16 g2#4) 1) 0)) Bool.true) (instDecidableEqBool (Bool.and (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (HAnd.hAnd Nat Nat Nat (instHAndOfAndOp Nat Nat.instAndOp) (HShiftRight.hShiftRight Nat Nat Nat (instHShiftRightOfShiftRight Nat Nat.instShiftRight) (Fin.val 16 g2#4) 3) 1) 1) (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (HAnd.hAnd Nat Nat Nat (instHAndOfAndOp Nat Nat.instAndOp) (Fin.val 16 g2#4) 1) 0)) Bool.true) (HAdd.hAdd Int Int Int (instHAdd Int Int.instAdd) acc2#3 (Theorem101.DS23Refutation.deltaEntry g1#2 g2#4)) acc2#3) (OfNat.ofNat Int (#lit 0) (instOfNat (#lit 0))) (List.finRange 16))) acc1#1) (OfNat.ofNat Int (#lit 0) (instOfNat (#lit 0))) (List.finRange 16)) (Neg.neg Int Int.instNegInt (OfNat.ofNat Int (#lit 16) (instOfNat (#lit 16))))
Theorem101.DS23Refutation.j3_delta_context_zero :
  ∀ (x#1 : Fin 2), ∀ (y#2 : Fin 2), ∀ (a1#3 : Fin 2), ∀ (b1#4 : Fin 2), ∀ (a2#5 : Fin 2), ∀ (b2#6 : Fin 2), Eq Int (List.foldl Int (Fin 16) (fun (acc1#7 : Int) => fun (g1#8 : Fin 16) => ite Int (Eq Bool (Theorem101.DS23Refutation.inCell g1#8 x#1 y#2 a1#3 b1#4) Bool.true) (instDecidableEqBool (Theorem101.DS23Refutation.inCell g1#8 x#1 y#2 a1#3 b1#4) Bool.true) (HAdd.hAdd Int Int Int (instHAdd Int Int.instAdd) acc1#7 (List.foldl Int (Fin 16) (fun (acc2#9 : Int) => fun (g2#10 : Fin 16) => ite Int (Eq Bool (Theorem101.DS23Refutation.inCell g2#10 x#1 y#2 a2#5 b2#6) Bool.true) (instDecidableEqBool (Theorem101.DS23Refutation.inCell g2#10 x#1 y#2 a2#5 b2#6) Bool.true) (HAdd.hAdd Int Int Int (instHAdd Int Int.instAdd) acc2#9 (Theorem101.DS23Refutation.deltaEntry g1#8 g2#10)) acc2#9) (OfNat.ofNat Int (#lit 0) (instOfNat (#lit 0))) (List.finRange 16))) acc1#7) (OfNat.ofNat Int (#lit 0) (instOfNat (#lit 0))) (List.finRange 16)) (OfNat.ofNat Int (#lit 0) (instOfNat (#lit 0)))
Theorem101.DS23Refutation.thm_ds23_no_model.{u_1} :
  ∀ (H#1 : (Sort (u_1+1))), ∀ (v#2 : Theorem101.AddCommGrp.{u_1} H#1), ∀ (A0#3 : Theorem101.DS23Refutation.EventOp.{u_1} H#1 v#2), ∀ (Ap0#4 : Theorem101.DS23Refutation.EventOp.{u_1} H#1 v#2), ∀ (Ap1#5 : Theorem101.DS23Refutation.EventOp.{u_1} H#1 v#2), ∀ (B0#6 : Theorem101.DS23Refutation.EventOp.{u_1} H#1 v#2), ∀ (Bp0#7 : Theorem101.DS23Refutation.EventOp.{u_1} H#1 v#2), ∀ (Bp1#8 : Theorem101.DS23Refutation.EventOp.{u_1} H#1 v#2), ∀ (v#9 : H#1), (∀ (v#11 : H#1), Eq.{(u_1+1)} H#1 (Theorem101.AddCommGrp.add.{u_1} H#1 v#2 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Ap0#4 v#11) (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Ap1#5 v#11)) v#11) → (∀ (v#13 : H#1), Eq.{(u_1+1)} H#1 (Theorem101.AddCommGrp.add.{u_1} H#1 v#2 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Bp0#7 v#13) (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Bp1#8 v#13)) v#13) → (∀ (v#15 : H#1), Eq.{(u_1+1)} H#1 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 A0#3 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 B0#6 v#15)) (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 B0#6 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 A0#3 v#15))) → (∀ (v#17 : H#1), Eq.{(u_1+1)} H#1 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Ap1#5 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 B0#6 v#17)) (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 B0#6 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Ap1#5 v#17))) → Eq.{(u_1+1)} H#1 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Ap0#4 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Bp0#7 v#9)) (Theorem101.AddCommGrp.zero.{u_1} H#1 v#2) → Eq.{(u_1+1)} H#1 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Ap1#5 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Bp1#8 v#9)) (Theorem101.AddCommGrp.zero.{u_1} H#1 v#2) → Eq.{(u_1+1)} H#1 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 A0#3 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Bp1#8 v#9)) (Theorem101.AddCommGrp.zero.{u_1} H#1 v#2) → Eq.{(u_1+1)} H#1 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 Ap1#5 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 B0#6 v#9)) (Theorem101.AddCommGrp.zero.{u_1} H#1 v#2) → Eq.{(u_1+1)} H#1 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 A0#3 (Theorem101.DS23Refutation.EventOp.fn.{u_1} H#1 v#2 B0#6 v#9)) (Theorem101.AddCommGrp.zero.{u_1} H#1 v#2)
Theorem101.Instances.typeclasses_nonvacuous :
  And (Nonempty (Theorem101.OrderedCommRing Int)) (Nonempty (Theorem101.RealInnerProd Int Int Theorem101.Instances.instOrderedCommRingInt Theorem101.Instances.instAddCommGrpInt))
Theorem101.QABInequality.cor_hardy_face_zero.{u_1} :
  ∀ (R#1 : (Sort (u_1+1))), ∀ (v#2 : Theorem101.OrderedCommRing.{u_1} R#1), ∀ (p00#3 : R#1), Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) p00#3 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 p00#3 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2)) (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2)))) → Eq.{(u_1+1)} R#1 p00#3 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2)
Theorem101.QABInequality.cor_peps_violates_pyth.{u_1} :
  ∀ (R#1 : (Sort (u_1+1))), ∀ (v#2 : Theorem101.OrderedCommRing.{u_1} R#1), ∀ (v#3 : R#1), ∀ (s#4 : R#1), Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#2 s#4) v#3 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.one.{u_1} R#1 v#2) v#3) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.two.{u_1} R#1 v#2) v#3) (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.two.{u_1} R#1 v#2) (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 s#4 s#4) s#4)))) → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.one.{u_1} R#1 v#2) (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.eight.{u_1} R#1 v#2) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.eight.{u_1} R#1 v#2) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.two.{u_1} R#1 v#2) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#2)))) v#3)
Theorem101.QABInequality.prop_face_max_bound.{u_1} :
  ∀ (R#1 : (Sort (u_1+1))), ∀ (v#2 : Theorem101.OrderedCommRing.{u_1} R#1), ∀ (p#3 : R#1), ∀ (w1#4 : R#1), ∀ (w2#5 : R#1), ∀ (w4#6 : R#1), ∀ (w5#7 : R#1), Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) p#3 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) w1#4 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) w2#5 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) w4#6 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) w5#7 → Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w1#4) w4#6) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w2#5) w5#7)) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#2) → Theorem101.OrderedCommRing.lt.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w1#4) w4#6) → Theorem101.OrderedCommRing.lt.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w2#5) w5#7) → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#2 p#3) (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w1#4) w4#6) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w2#5) w5#7))) (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w1#4) w4#6) (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w2#5) w5#7)) → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.eight.{u_1} R#1 v#2) p#3) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#2)
Theorem101.QABInequality.prop_face_max_unique.{u_1} :
  ∀ (R#1 : (Sort (u_1+1))), ∀ (v#2 : Theorem101.OrderedCommRing.{u_1} R#1), ∀ (p#3 : R#1), ∀ (w1#4 : R#1), ∀ (w2#5 : R#1), ∀ (w4#6 : R#1), ∀ (w5#7 : R#1), Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) p#3 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) w1#4 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) w2#5 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) w4#6 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) w5#7 → Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w1#4) w4#6) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w2#5) w5#7)) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#2) → Theorem101.OrderedCommRing.lt.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w1#4) w4#6) → Theorem101.OrderedCommRing.lt.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w2#5) w5#7) → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#2 p#3) (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w1#4) w4#6) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w2#5) w5#7))) (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w1#4) w4#6) (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p#3 w2#5) w5#7)) → Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.eight.{u_1} R#1 v#2) p#3) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#2) → And (Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.four.{u_1} R#1 v#2) w4#6) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#2)) (And (Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.four.{u_1} R#1 v#2) w5#7) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#2)) (And (Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.eight.{u_1} R#1 v#2) w1#4) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#2)) (Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.mul.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.eight.{u_1} R#1 v#2) w2#5) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#2))))
Theorem101.QABInequality.prop_qab_pythagoras_bound.{u_1, u_2} :
  ∀ (R#1 : (Sort (u_1+1))), ∀ (V#2 : (Sort (u_2+1))), ∀ (v#3 : Theorem101.OrderedCommRing.{u_1} R#1), ∀ (v#4 : Theorem101.AddCommGrp.{u_2} V#2), ∀ (v#5 : Theorem101.RealInnerProd.{u_1, u_2} R#1 V#2 v#3 v#4), ∀ (v00_ab#6 : V#2), ∀ (v11_ab#7 : V#2), ∀ (v01_apb#8 : V#2), ∀ (v10_abp#9 : V#2), ∀ (r1#10 : V#2), ∀ (r2#11 : V#2), ∀ (r3#12 : V#2), ∀ (r4#13 : V#2), Eq.{(u_2+1)} V#2 (Theorem101.AddCommGrp.add.{u_2} V#2 v#4 (Theorem101.AddCommGrp.add.{u_2} V#2 v#4 (Theorem101.AddCommGrp.sub.{u_2} V#2 v#4 r1#10 r2#11) r3#12) r4#13) (Theorem101.AddCommGrp.add.{u_2} V#2 v#4 (Theorem101.AddCommGrp.add.{u_2} V#2 v#4 v01_apb#8 v10_abp#9) (Theorem101.AddCommGrp.sub.{u_2} V#2 v#4 v00_ab#6 v11_ab#7)) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.inner.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 v01_apb#8 v00_ab#6) (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.inner.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 v10_abp#9 v00_ab#6) (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.inner.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 v11_ab#7 v00_ab#6) (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.inner.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 r1#10 r2#11) (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.inner.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 r1#10 r3#12) (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.inner.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 r1#10 r4#13) (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#3) → ∀ (s2#21 : R#1), ∀ (s3#22 : R#1), ∀ (s4#23 : R#1), Theorem101.OrderedCommRing.le.{u_1} R#1 v#3 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#3) s2#21 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#3 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#3) s3#22 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#3 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#3) s4#23 → Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#3 s2#21) (Theorem101.RealInnerProd.normSq.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 r2#11) → Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#3 s3#22) (Theorem101.RealInnerProd.normSq.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 r3#12) → Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#3 s4#23) (Theorem101.RealInnerProd.normSq.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 r4#13) → Theorem101.OrderedCommRing.le.{u_1} R#1 v#3 (Theorem101.RealInnerProd.normSq.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 v00_ab#6) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#3 (Theorem101.RealInnerProd.normSq.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 r1#10) (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#3 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#3 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#3 s2#21 s3#22) s4#23)))
Theorem101.QABInequality.prop_qab_sqrt_bound.{u_1} :
  ∀ (R#1 : (Sort (u_1+1))), ∀ (v#2 : Theorem101.OrderedCommRing.{u_1} R#1), ∀ (p00#3 : R#1), ∀ (p1#4 : R#1), ∀ (p2#5 : R#1), ∀ (s0#6 : R#1), ∀ (s2#7 : R#1), ∀ (s3#8 : R#1), ∀ (s4#9 : R#1), ∀ (t#10 : R#1), Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) s0#6 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) s2#7 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) s3#8 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) s4#9 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) t#10 → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.zero.{u_1} R#1 v#2) p1#4 → Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#2 s0#6) p00#3 → Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#2 s2#7) p2#5 → Eq.{(u_1+1)} R#1 (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#2 t#10) (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p1#4 p2#5) → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 p00#3 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 p1#4 (Theorem101.OrderedCommRing.sq.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 s2#7 s3#8) s4#9))) → Theorem101.OrderedCommRing.le.{u_1} R#1 v#2 s0#6 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 t#10 (Theorem101.OrderedCommRing.add.{u_1} R#1 v#2 s3#8 s4#9))
Theorem101.QABInequality.prop_qab_vector_identity.{u_1} :
  ∀ (V#1 : (Sort (u_1+1))), ∀ (v#2 : Theorem101.AddCommGrp.{u_1} V#1), ∀ (vXi#3 : V#1), ∀ (vA0#4 : V#1), ∀ (vAp0#5 : V#1), ∀ (vB0#6 : V#1), ∀ (vBp0#7 : V#1), ∀ (v00_ab#8 : V#1), ∀ (v11_ab#9 : V#1), ∀ (v00_abp#10 : V#1), ∀ (v01_abp#11 : V#1), ∀ (v10_abp#12 : V#1), ∀ (v00_apb#13 : V#1), ∀ (v01_apb#14 : V#1), ∀ (v10_apb#15 : V#1), ∀ (v00_apbp#16 : V#1), ∀ (v11_apbp#17 : V#1), Eq.{(u_1+1)} V#1 (Theorem101.AddCommGrp.sub.{u_1} V#1 v#2 v00_apbp#16 v11_apbp#17) (Theorem101.AddCommGrp.sub.{u_1} V#1 v#2 (Theorem101.AddCommGrp.add.{u_1} V#1 v#2 vAp0#5 vBp0#7) vXi#3) → Eq.{(u_1+1)} V#1 (Theorem101.AddCommGrp.sub.{u_1} V#1 v#2 v00_ab#8 v11_ab#9) (Theorem101.AddCommGrp.sub.{u_1} V#1 v#2 (Theorem101.AddCommGrp.add.{u_1} V#1 v#2 vA0#4 vB0#6) vXi#3) → Eq.{(u_1+1)} V#1 v01_abp#11 (Theorem101.AddCommGrp.sub.{u_1} V#1 v#2 vA0#4 v00_abp#10) → Eq.{(u_1+1)} V#1 v10_abp#12 (Theorem101.AddCommGrp.sub.{u_1} V#1 v#2 vBp0#7 v00_abp#10) → Eq.{(u_1+1)} V#1 v10_apb#15 (Theorem101.AddCommGrp.sub.{u_1} V#1 v#2 vB0#6 v00_apb#13) → Eq.{(u_1+1)} V#1 v01_apb#14 (Theorem101.AddCommGrp.sub.{u_1} V#1 v#2 vAp0#5 v00_apb#13) → Eq.{(u_1+1)} V#1 (Theorem101.AddCommGrp.add.{u_1} V#1 v#2 (Theorem101.AddCommGrp.add.{u_1} V#1 v#2 (Theorem101.AddCommGrp.sub.{u_1} V#1 v#2 v00_apbp#16 v11_apbp#17) v01_abp#11) v10_apb#15) (Theorem101.AddCommGrp.add.{u_1} V#1 v#2 (Theorem101.AddCommGrp.add.{u_1} V#1 v#2 v01_apb#14 v10_abp#12) (Theorem101.AddCommGrp.sub.{u_1} V#1 v#2 v00_ab#8 v11_ab#9))
Theorem101.ThreePartyCounter.indicator_q1_marginals_1 :
  ∀ (k#1 : Fin 6), ∀ (o#2 : Fin 2), Eq Nat (Theorem101.ThreePartyCounter.count1 k#1 o#2) 32
Theorem101.ThreePartyCounter.indicator_q1_marginals_2 :
  ∀ (p1#1 : Fin 3), ∀ (p2#2 : Fin 3), LT.lt Nat instLTNat (Fin.val 3 p1#1) (Fin.val 3 p2#2) → ∀ (s1#4 : Fin 2), ∀ (s2#5 : Fin 2), ∀ (o1#6 : Fin 2), ∀ (o2#7 : Fin 2), Eq Nat (Theorem101.ThreePartyCounter.count2 (Fin.mk 6 (HAdd.hAdd Nat Nat Nat (instHAdd Nat instAddNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) 2 (Fin.val 3 p1#1)) (Fin.val 2 s1#4)) (Decidable.byContradiction (LT.lt Nat instLTNat (HAdd.hAdd Nat Nat Nat (instHAdd Nat instAddNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) 2 (Fin.val 3 p1#1)) (Fin.val 2 s1#4)) 6) (Nat.decLt (HAdd.hAdd Nat Nat Nat (instHAdd Nat instAddNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) 2 (Fin.val 3 p1#1)) (Fin.val 2 s1#4)) 6) (fun (v#8 : Not (LT.lt Nat instLTNat (HAdd.hAdd Nat Nat Nat (instHAdd Nat instAddNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) 2 (Fin.val 3 p1#1)) (Fin.val 2 s1#4)) 6)) => Theorem101.ThreePartyCounter.indicator_q1_marginals_2._proof_1 p1#1 s1#4 v#8))) (Fin.mk 6 (HAdd.hAdd Nat Nat Nat (instHAdd Nat instAddNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) 2 (Fin.val 3 p2#2)) (Fin.val 2 s2#5)) (Decidable.byContradiction (LT.lt Nat instLTNat (HAdd.hAdd Nat Nat Nat (instHAdd Nat instAddNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) 2 (Fin.val 3 p2#2)) (Fin.val 2 s2#5)) 6) (Nat.decLt (HAdd.hAdd Nat Nat Nat (instHAdd Nat instAddNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) 2 (Fin.val 3 p2#2)) (Fin.val 2 s2#5)) 6) (fun (v#9 : Not (LT.lt Nat instLTNat (HAdd.hAdd Nat Nat Nat (instHAdd Nat instAddNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) 2 (Fin.val 3 p2#2)) (Fin.val 2 s2#5)) 6)) => Theorem101.ThreePartyCounter.indicator_q1_marginals_2._proof_1 p2#2 s2#5 v#9))) o1#6 o2#7) 16
Theorem101.ThreePartyCounter.thm_3party_no_spjqm.{u_1, u_2} :
  ∀ (R#1 : (Sort (u_1+1))), ∀ (V#2 : (Sort (u_2+1))), ∀ (v#3 : Theorem101.OrderedCommRing.{u_1} R#1), ∀ (v#4 : Theorem101.AddCommGrp.{u_2} V#2), ∀ (v#5 : Theorem101.RealInnerProd.{u_1, u_2} R#1 V#2 v#3 v#4), ∀ (A0#6 : V#2), ∀ (A1#7 : V#2), ∀ (G00#8 : V#2), ∀ (G11#9 : V#2), Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.normSq.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 A0#6) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.normSq.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 A1#7) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.normSq.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 G00#8) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.normSq.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 G11#9) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.inner.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 A0#6 G00#8) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.inner.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 A0#6 G11#9) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.inner.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 A1#7 G00#8) (Theorem101.OrderedCommRing.one.{u_1} R#1 v#3) → Eq.{(u_1+1)} R#1 (Theorem101.RealInnerProd.inner.{u_1, u_2} R#1 V#2 v#3 v#4 v#5 A1#7 G11#9) (Theorem101.OrderedCommRing.neg.{u_1} R#1 v#3 (Theorem101.OrderedCommRing.one.{u_1} R#1 v#3)) → False
Theorem101.ThreePartyCounter.three_party_correlators_exact :
  ∀ (x#1 : Fin 2), ∀ (y#2 : Fin 2), ∀ (z#3 : Fin 2), Eq Int (Theorem101.ThreePartyCounter.correlator4 x#1 y#2 z#3) (ite Int (Eq Bool (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) (Fin.val 2 x#1) (Fin.val 2 y#2)) (Fin.val 2 z#3)) 1) Bool.true) (instDecidableEqBool (BEq.beq Nat (instBEqOfDecidableEq Nat instDecidableEqNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) (Fin.val 2 x#1) (Fin.val 2 y#2)) (Fin.val 2 z#3)) 1) Bool.true) (Neg.neg Int Int.instNegInt (OfNat.ofNat Int (#lit 4) (instOfNat (#lit 4)))) (OfNat.ofNat Int (#lit 4) (instOfNat (#lit 4))))
```

## The same, as Lean prints them
Easier to read, but printed by the project's rules, and one line of `notation` can make 2 < 5 look like 5 < 2. Where it seems to say something else than the above, the above counts. A proof doesn't show that a statement means what its author intends. `⋯` stands for a proof inside a statement.
```
| @Theorem101.BipartiteLift.lem_lifting_step_a : ∀ {V : Type u_1} [inst : Theorem101.AddCommGrp V] (dims : List Nat)
|   (f : (x : Fin dims.length) → Fin (dims.get x) → V) (h : V),
|   (∀ (x : Fin dims.length), Theorem101.BipartiteLift.finSum (f x) = h) →
|     ∀ (x0 : Fin dims.length) (a0 : Fin (dims.get x0)),
|       (Theorem101.BipartiteLift.sumTupleFix x0 a0 fun t =>
|           Theorem101.AddCommGrp.sub
|             (Theorem101.BipartiteLift.finSum fun x =>
|               Theorem101.BipartiteLift.nsmul (dims.get x) (f x (Theorem101.BipartiteLift.proj x t)))
|             (Theorem101.BipartiteLift.nsmul (dims.length - 1) h)) =
|         Theorem101.BipartiteLift.nsmul (Theorem101.BipartiteLift.prodDims dims) (f x0 a0)
| Theorem101.DS23Refutation.hardy18_3party_spjqm_exact : ∀ (x y z a1 b1 c1 a2 b2 c2 : Fin 2),
|   Theorem101.DS23Refutation.ip4 (Theorem101.DS23Refutation.hardy3CellVec x y z a1 b1 c1)
|       (Theorem101.DS23Refutation.hardy3CellVec x y z a2 b2 c2) =
|     if (a1 == a2 && b1 == b2 && c1 == c2 && ↑c1 == 0) = Bool.true then
|       65536 * Theorem101.DS23Refutation.hardyTarget8 x y a1 b1
|     else 0
| Theorem101.DS23Refutation.hardy18_spjqm_exact : ∀ (x y a1 b1 a2 b2 : Fin 2),
|   Theorem101.DS23Refutation.ip4 (Theorem101.DS23Refutation.hardyCellVec x y a1 b1)
|       (Theorem101.DS23Refutation.hardyCellVec x y a2 b2) =
|     if (a1 == a2 && b1 == b2) = Bool.true then 65536 * Theorem101.DS23Refutation.hardyTarget8 x y a1 b1 else 0
| Theorem101.DS23Refutation.j3_delta_branching_sum : List.foldl
|     (fun acc1 g1 =>
|       if (↑g1 >>> 3 &&& 1 == 0 && ↑g1 >>> 1 &&& 1 == 0) = Bool.true then
|         acc1 +
|           List.foldl
|             (fun acc2 g2 =>
|               if (↑g2 >>> 3 &&& 1 == 1 && ↑g2 &&& 1 == 0) = Bool.true then
|                 acc2 + Theorem101.DS23Refutation.deltaEntry g1 g2
|               else acc2)
|             0 (List.finRange 16)
|       else acc1)
|     0 (List.finRange 16) =
|   -16
| Theorem101.DS23Refutation.j3_delta_context_zero : ∀ (x y a1 b1 a2 b2 : Fin 2),
|   List.foldl
|       (fun acc1 g1 =>
|         if Theorem101.DS23Refutation.inCell g1 x y a1 b1 = Bool.true then
|           acc1 +
|             List.foldl
|               (fun acc2 g2 =>
|                 if Theorem101.DS23Refutation.inCell g2 x y a2 b2 = Bool.true then
|                   acc2 + Theorem101.DS23Refutation.deltaEntry g1 g2
|                 else acc2)
|               0 (List.finRange 16)
|         else acc1)
|       0 (List.finRange 16) =
|     0
| @Theorem101.DS23Refutation.thm_ds23_no_model : ∀ {H : Type u_1} [inst : Theorem101.AddCommGrp H]
|   (A0 Ap0 Ap1 B0 Bp0 Bp1 : Theorem101.DS23Refutation.EventOp H) (Ω : H),
|   (∀ (v : H), Theorem101.AddCommGrp.add (Ap0.fn v) (Ap1.fn v) = v) →
|     (∀ (v : H), Theorem101.AddCommGrp.add (Bp0.fn v) (Bp1.fn v) = v) →
|       (∀ (v : H), A0.fn (B0.fn v) = B0.fn (A0.fn v)) →
|         (∀ (v : H), Ap1.fn (B0.fn v) = B0.fn (Ap1.fn v)) →
|           Ap0.fn (Bp0.fn Ω) = Theorem101.AddCommGrp.zero →
|             Ap1.fn (Bp1.fn Ω) = Theorem101.AddCommGrp.zero →
|               A0.fn (Bp1.fn Ω) = Theorem101.AddCommGrp.zero →
|                 Ap1.fn (B0.fn Ω) = Theorem101.AddCommGrp.zero → A0.fn (B0.fn Ω) = Theorem101.AddCommGrp.zero
| Theorem101.Instances.typeclasses_nonvacuous : Nonempty (Theorem101.OrderedCommRing Int) ∧
|   Nonempty (Theorem101.RealInnerProd Int Int)
| @Theorem101.QABInequality.cor_hardy_face_zero : ∀ {R : Type u_1} [inst : Theorem101.OrderedCommRing R] {p00 : R},
|   Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero p00 →
|     Theorem101.OrderedCommRing.le p00
|         (Theorem101.OrderedCommRing.add Theorem101.OrderedCommRing.zero
|           (Theorem101.OrderedCommRing.sq
|             (Theorem101.OrderedCommRing.add
|               (Theorem101.OrderedCommRing.add Theorem101.OrderedCommRing.zero Theorem101.OrderedCommRing.zero)
|               Theorem101.OrderedCommRing.zero))) →
|       p00 = Theorem101.OrderedCommRing.zero
| @Theorem101.QABInequality.cor_peps_violates_pyth : ∀ {R : Type u_1} [inst : Theorem101.OrderedCommRing R] {ε s : R},
|   Theorem101.OrderedCommRing.sq s = ε →
|     Theorem101.OrderedCommRing.le (Theorem101.OrderedCommRing.add Theorem101.OrderedCommRing.one ε)
|         (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.mul Theorem101.OrderedCommRing.two ε)
|           (Theorem101.OrderedCommRing.mul Theorem101.OrderedCommRing.two
|             (Theorem101.OrderedCommRing.sq (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add s s) s)))) →
|       Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.one
|         (Theorem101.OrderedCommRing.mul
|           (Theorem101.OrderedCommRing.add Theorem101.OrderedCommRing.eight
|             (Theorem101.OrderedCommRing.add Theorem101.OrderedCommRing.eight
|               (Theorem101.OrderedCommRing.add Theorem101.OrderedCommRing.two Theorem101.OrderedCommRing.one)))
|           ε)
| @Theorem101.QABInequality.prop_face_max_bound : ∀ {R : Type u_1} [inst : Theorem101.OrderedCommRing R]
|   {p w1 w2 w4 w5 : R},
|   Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero p →
|     Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero w1 →
|       Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero w2 →
|         Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero w4 →
|           Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero w5 →
|             Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w1) w4)
|                   (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w2) w5) =
|                 Theorem101.OrderedCommRing.one →
|               Theorem101.OrderedCommRing.lt Theorem101.OrderedCommRing.zero
|                   (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w1) w4) →
|                 Theorem101.OrderedCommRing.lt Theorem101.OrderedCommRing.zero
|                     (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w2) w5) →
|                   Theorem101.OrderedCommRing.le
|                       (Theorem101.OrderedCommRing.mul (Theorem101.OrderedCommRing.sq p)
|                         (Theorem101.OrderedCommRing.mul
|                           (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w1) w4)
|                           (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w2) w5)))
|                       (Theorem101.OrderedCommRing.mul
|                         (Theorem101.OrderedCommRing.mul (Theorem101.OrderedCommRing.add p w1) w4)
|                         (Theorem101.OrderedCommRing.mul (Theorem101.OrderedCommRing.add p w2) w5)) →
|                     Theorem101.OrderedCommRing.le (Theorem101.OrderedCommRing.mul Theorem101.OrderedCommRing.eight p)
|                       Theorem101.OrderedCommRing.one
| @Theorem101.QABInequality.prop_face_max_unique : ∀ {R : Type u_1} [inst : Theorem101.OrderedCommRing R]
|   {p w1 w2 w4 w5 : R},
|   Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero p →
|     Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero w1 →
|       Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero w2 →
|         Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero w4 →
|           Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero w5 →
|             Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w1) w4)
|                   (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w2) w5) =
|                 Theorem101.OrderedCommRing.one →
|               Theorem101.OrderedCommRing.lt Theorem101.OrderedCommRing.zero
|                   (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w1) w4) →
|                 Theorem101.OrderedCommRing.lt Theorem101.OrderedCommRing.zero
|                     (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w2) w5) →
|                   Theorem101.OrderedCommRing.le
|                       (Theorem101.OrderedCommRing.mul (Theorem101.OrderedCommRing.sq p)
|                         (Theorem101.OrderedCommRing.mul
|                           (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w1) w4)
|                           (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add p w2) w5)))
|                       (Theorem101.OrderedCommRing.mul
|                         (Theorem101.OrderedCommRing.mul (Theorem101.OrderedCommRing.add p w1) w4)
|                         (Theorem101.OrderedCommRing.mul (Theorem101.OrderedCommRing.add p w2) w5)) →
|                     Theorem101.OrderedCommRing.mul Theorem101.OrderedCommRing.eight p = Theorem101.OrderedCommRing.one →
|                       Theorem101.OrderedCommRing.mul Theorem101.OrderedCommRing.four w4 =
|                           Theorem101.OrderedCommRing.one ∧
|                         Theorem101.OrderedCommRing.mul Theorem101.OrderedCommRing.four w5 =
|                             Theorem101.OrderedCommRing.one ∧
|                           Theorem101.OrderedCommRing.mul Theorem101.OrderedCommRing.eight w1 =
|                               Theorem101.OrderedCommRing.one ∧
|                             Theorem101.OrderedCommRing.mul Theorem101.OrderedCommRing.eight w2 =
|                               Theorem101.OrderedCommRing.one
| @Theorem101.QABInequality.prop_qab_pythagoras_bound : ∀ {R : Type u_1} {V : Type u_2}
|   [inst : Theorem101.OrderedCommRing R] [inst_1 : Theorem101.AddCommGrp V] [inst_2 : Theorem101.RealInnerProd R V]
|   (v00_ab v11_ab v01_apb v10_abp r1 r2 r3 r4 : V),
|   Theorem101.AddCommGrp.add (Theorem101.AddCommGrp.add (Theorem101.AddCommGrp.sub r1 r2) r3) r4 =
|       Theorem101.AddCommGrp.add (Theorem101.AddCommGrp.add v01_apb v10_abp) (Theorem101.AddCommGrp.sub v00_ab v11_ab) →
|     Theorem101.RealInnerProd.inner v01_apb v00_ab = Theorem101.OrderedCommRing.zero →
|       Theorem101.RealInnerProd.inner v10_abp v00_ab = Theorem101.OrderedCommRing.zero →
|         Theorem101.RealInnerProd.inner v11_ab v00_ab = Theorem101.OrderedCommRing.zero →
|           Theorem101.RealInnerProd.inner r1 r2 = Theorem101.OrderedCommRing.zero →
|             Theorem101.RealInnerProd.inner r1 r3 = Theorem101.OrderedCommRing.zero →
|               Theorem101.RealInnerProd.inner r1 r4 = Theorem101.OrderedCommRing.zero →
|                 ∀ {s2 s3 s4 : R},
|                   Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero s2 →
|                     Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero s3 →
|                       Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero s4 →
|                         Theorem101.OrderedCommRing.sq s2 = Theorem101.RealInnerProd.normSq r2 →
|                           Theorem101.OrderedCommRing.sq s3 = Theorem101.RealInnerProd.normSq r3 →
|                             Theorem101.OrderedCommRing.sq s4 = Theorem101.RealInnerProd.normSq r4 →
|                               Theorem101.OrderedCommRing.le (Theorem101.RealInnerProd.normSq v00_ab)
|                                 (Theorem101.OrderedCommRing.add (Theorem101.RealInnerProd.normSq r1)
|                                   (Theorem101.OrderedCommRing.sq
|                                     (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add s2 s3) s4)))
| @Theorem101.QABInequality.prop_qab_sqrt_bound : ∀ {R : Type u_1} [inst : Theorem101.OrderedCommRing R]
|   {p00 p1 p2 s0 s2 s3 s4 t : R},
|   Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero s0 →
|     Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero s2 →
|       Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero s3 →
|         Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero s4 →
|           Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero t →
|             Theorem101.OrderedCommRing.le Theorem101.OrderedCommRing.zero p1 →
|               Theorem101.OrderedCommRing.sq s0 = p00 →
|                 Theorem101.OrderedCommRing.sq s2 = p2 →
|                   Theorem101.OrderedCommRing.sq t = Theorem101.OrderedCommRing.add p1 p2 →
|                     Theorem101.OrderedCommRing.le p00
|                         (Theorem101.OrderedCommRing.add p1
|                           (Theorem101.OrderedCommRing.sq
|                             (Theorem101.OrderedCommRing.add (Theorem101.OrderedCommRing.add s2 s3) s4))) →
|                       Theorem101.OrderedCommRing.le s0
|                         (Theorem101.OrderedCommRing.add t (Theorem101.OrderedCommRing.add s3 s4))
| @Theorem101.QABInequality.prop_qab_vector_identity : ∀ {V : Type u_1} [inst : Theorem101.AddCommGrp V]
|   (vXi vA0 vAp0 vB0 vBp0 v00_ab v11_ab v00_abp v01_abp v10_abp v00_apb v01_apb v10_apb v00_apbp v11_apbp : V),
|   Theorem101.AddCommGrp.sub v00_apbp v11_apbp = Theorem101.AddCommGrp.sub (Theorem101.AddCommGrp.add vAp0 vBp0) vXi →
|     Theorem101.AddCommGrp.sub v00_ab v11_ab = Theorem101.AddCommGrp.sub (Theorem101.AddCommGrp.add vA0 vB0) vXi →
|       v01_abp = Theorem101.AddCommGrp.sub vA0 v00_abp →
|         v10_abp = Theorem101.AddCommGrp.sub vBp0 v00_abp →
|           v10_apb = Theorem101.AddCommGrp.sub vB0 v00_apb →
|             v01_apb = Theorem101.AddCommGrp.sub vAp0 v00_apb →
|               Theorem101.AddCommGrp.add
|                   (Theorem101.AddCommGrp.add (Theorem101.AddCommGrp.sub v00_apbp v11_apbp) v01_abp) v10_apb =
|                 Theorem101.AddCommGrp.add (Theorem101.AddCommGrp.add v01_apb v10_abp)
|                   (Theorem101.AddCommGrp.sub v00_ab v11_ab)
| Theorem101.ThreePartyCounter.indicator_q1_marginals_1 : ∀ (k : Fin 6) (o : Fin 2),
|   Theorem101.ThreePartyCounter.count1 k o = 32
| Theorem101.ThreePartyCounter.indicator_q1_marginals_2 : ∀ (p1 p2 : Fin 3),
|   ↑p1 < ↑p2 →
|     ∀ (s1 s2 o1 o2 : Fin 2), Theorem101.ThreePartyCounter.count2 ⟨2 * ↑p1 + ↑s1, ⋯⟩ ⟨2 * ↑p2 + ↑s2, ⋯⟩ o1 o2 = 16
| @Theorem101.ThreePartyCounter.thm_3party_no_spjqm : ∀ {R : Type u_1} {V : Type u_2}
|   [inst : Theorem101.OrderedCommRing R] [inst_1 : Theorem101.AddCommGrp V] [inst_2 : Theorem101.RealInnerProd R V]
|   (A0 A1 G00 G11 : V),
|   Theorem101.RealInnerProd.normSq A0 = Theorem101.OrderedCommRing.one →
|     Theorem101.RealInnerProd.normSq A1 = Theorem101.OrderedCommRing.one →
|       Theorem101.RealInnerProd.normSq G00 = Theorem101.OrderedCommRing.one →
|         Theorem101.RealInnerProd.normSq G11 = Theorem101.OrderedCommRing.one →
|           Theorem101.RealInnerProd.inner A0 G00 = Theorem101.OrderedCommRing.one →
|             Theorem101.RealInnerProd.inner A0 G11 = Theorem101.OrderedCommRing.one →
|               Theorem101.RealInnerProd.inner A1 G00 = Theorem101.OrderedCommRing.one →
|                 Theorem101.RealInnerProd.inner A1 G11 = Theorem101.OrderedCommRing.neg Theorem101.OrderedCommRing.one →
|                   False
| Theorem101.ThreePartyCounter.three_party_correlators_exact : ∀ (x y z : Fin 2),
|   Theorem101.ThreePartyCounter.correlator4 x y z = if (↑x * ↑y * ↑z == 1) = Bool.true then -4 else 4
```

## The names each statement uses, read from the compiled proofs
```
Theorem101.BipartiteLift.lem_lifting_step_a: Eq, Fin, HSub.hSub, List, List.get, List.length, Nat, OfNat.ofNat, Theorem101.AddCommGrp, Theorem101.AddCommGrp.sub, Theorem101.BipartiteLift.Tuple, Theorem101.BipartiteLift.finSum, Theorem101.BipartiteLift.nsmul, Theorem101.BipartiteLift.prodDims, Theorem101.BipartiteLift.proj, Theorem101.BipartiteLift.sumTupleFix, instHSub, instOfNatNat, instSubNat
Theorem101.DS23Refutation.hardy18_3party_spjqm_exact: BEq.beq, Bool, Bool.and, Bool.true, Eq, Fin, Fin.instLinearOrderPackage, Fin.val, HMul.hMul, Int, Int.instMul, Nat, OfNat.ofNat, Std.LinearOrderPackage.toLinearPreorderPackage, Std.LinearPreorderPackage.toPreorderPackage, Std.PreorderPackage.toBEq, Theorem101.DS23Refutation.hardy3CellVec, Theorem101.DS23Refutation.hardyTarget8, Theorem101.DS23Refutation.ip4, instBEqOfDecidableEq, instDecidableEqBool, instDecidableEqNat, instHMul, instOfNat, instOfNatNat, ite
Theorem101.DS23Refutation.hardy18_spjqm_exact: BEq.beq, Bool, Bool.and, Bool.true, Eq, Fin, Fin.instLinearOrderPackage, HMul.hMul, Int, Int.instMul, Nat, OfNat.ofNat, Std.LinearOrderPackage.toLinearPreorderPackage, Std.LinearPreorderPackage.toPreorderPackage, Std.PreorderPackage.toBEq, Theorem101.DS23Refutation.hardyCellVec, Theorem101.DS23Refutation.hardyTarget8, Theorem101.DS23Refutation.ip4, instDecidableEqBool, instHMul, instOfNat, instOfNatNat, ite
Theorem101.DS23Refutation.j3_delta_branching_sum: BEq.beq, Bool, Bool.and, Bool.true, Eq, Fin, Fin.val, HAdd.hAdd, HAnd.hAnd, HShiftRight.hShiftRight, Int, Int.instAdd, Int.instNegInt, List.finRange, List.foldl, Nat, Nat.instAndOp, Nat.instShiftRight, Neg.neg, OfNat.ofNat, Theorem101.DS23Refutation.deltaEntry, instBEqOfDecidableEq, instDecidableEqBool, instDecidableEqNat, instHAdd, instHAndOfAndOp, instHShiftRightOfShiftRight, instOfNat, instOfNatNat, ite
Theorem101.DS23Refutation.j3_delta_context_zero: Bool, Bool.true, Eq, Fin, HAdd.hAdd, Int, Int.instAdd, List.finRange, List.foldl, Nat, OfNat.ofNat, Theorem101.DS23Refutation.deltaEntry, Theorem101.DS23Refutation.inCell, instDecidableEqBool, instHAdd, instOfNat, instOfNatNat, ite
Theorem101.DS23Refutation.thm_ds23_no_model: Eq, Theorem101.AddCommGrp, Theorem101.AddCommGrp.add, Theorem101.AddCommGrp.zero, Theorem101.DS23Refutation.EventOp, Theorem101.DS23Refutation.EventOp.fn
Theorem101.Instances.typeclasses_nonvacuous: And, Int, Nonempty, Theorem101.Instances.instAddCommGrpInt, Theorem101.Instances.instOrderedCommRingInt, Theorem101.OrderedCommRing, Theorem101.RealInnerProd
Theorem101.QABInequality.cor_hardy_face_zero: Eq, Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.zero
Theorem101.QABInequality.cor_peps_violates_pyth: Eq, Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.eight, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.mul, Theorem101.OrderedCommRing.one, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.two
Theorem101.QABInequality.prop_face_max_bound: Eq, Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.eight, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.lt, Theorem101.OrderedCommRing.mul, Theorem101.OrderedCommRing.one, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.zero
Theorem101.QABInequality.prop_face_max_unique: And, Eq, Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.eight, Theorem101.OrderedCommRing.four, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.lt, Theorem101.OrderedCommRing.mul, Theorem101.OrderedCommRing.one, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.zero
Theorem101.QABInequality.prop_qab_pythagoras_bound: Eq, Theorem101.AddCommGrp, Theorem101.AddCommGrp.add, Theorem101.AddCommGrp.sub, Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.zero, Theorem101.RealInnerProd, Theorem101.RealInnerProd.inner, Theorem101.RealInnerProd.normSq
Theorem101.QABInequality.prop_qab_sqrt_bound: Eq, Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.zero
Theorem101.QABInequality.prop_qab_vector_identity: Eq, Theorem101.AddCommGrp, Theorem101.AddCommGrp.add, Theorem101.AddCommGrp.sub
Theorem101.ThreePartyCounter.indicator_q1_marginals_1: Eq, Fin, Nat, OfNat.ofNat, Theorem101.ThreePartyCounter.count1, instOfNatNat
Theorem101.ThreePartyCounter.indicator_q1_marginals_2: Decidable.byContradiction, Eq, Fin, Fin.mk, Fin.val, HAdd.hAdd, HMul.hMul, LT.lt, Nat, Nat.decLt, Not, OfNat.ofNat, Theorem101.ThreePartyCounter.count2, Theorem101.ThreePartyCounter.indicator_q1_marginals_2._proof_1, instAddNat, instHAdd, instHMul, instLTNat, instMulNat, instOfNatNat
Theorem101.ThreePartyCounter.thm_3party_no_spjqm: Eq, False, Theorem101.AddCommGrp, Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.neg, Theorem101.OrderedCommRing.one, Theorem101.RealInnerProd, Theorem101.RealInnerProd.inner, Theorem101.RealInnerProd.normSq
Theorem101.ThreePartyCounter.three_party_correlators_exact: BEq.beq, Bool, Bool.true, Eq, Fin, Fin.val, HMul.hMul, Int, Int.instNegInt, Nat, Neg.neg, OfNat.ofNat, Theorem101.ThreePartyCounter.correlator4, instBEqOfDecidableEq, instDecidableEqBool, instDecidableEqNat, instHMul, instMulNat, instOfNat, instOfNatNat, ite
```
Of these, the ones that aren't from Lean's own library, so that what they mean is up to the project or to another library:
```
Theorem101.BipartiteLift.lem_lifting_step_a: Theorem101.AddCommGrp, Theorem101.AddCommGrp.sub, Theorem101.BipartiteLift.Tuple, Theorem101.BipartiteLift.finSum, Theorem101.BipartiteLift.nsmul, Theorem101.BipartiteLift.prodDims, Theorem101.BipartiteLift.proj, Theorem101.BipartiteLift.sumTupleFix
Theorem101.DS23Refutation.hardy18_3party_spjqm_exact: Theorem101.DS23Refutation.hardy3CellVec, Theorem101.DS23Refutation.hardyTarget8, Theorem101.DS23Refutation.ip4
Theorem101.DS23Refutation.hardy18_spjqm_exact: Theorem101.DS23Refutation.hardyCellVec, Theorem101.DS23Refutation.hardyTarget8, Theorem101.DS23Refutation.ip4
Theorem101.DS23Refutation.j3_delta_branching_sum: Theorem101.DS23Refutation.deltaEntry
Theorem101.DS23Refutation.j3_delta_context_zero: Theorem101.DS23Refutation.deltaEntry, Theorem101.DS23Refutation.inCell
Theorem101.DS23Refutation.thm_ds23_no_model: Theorem101.AddCommGrp, Theorem101.AddCommGrp.add, Theorem101.AddCommGrp.zero, Theorem101.DS23Refutation.EventOp, Theorem101.DS23Refutation.EventOp.fn
Theorem101.Instances.typeclasses_nonvacuous: Theorem101.Instances.instAddCommGrpInt, Theorem101.Instances.instOrderedCommRingInt, Theorem101.OrderedCommRing, Theorem101.RealInnerProd
Theorem101.QABInequality.cor_hardy_face_zero: Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.zero
Theorem101.QABInequality.cor_peps_violates_pyth: Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.eight, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.mul, Theorem101.OrderedCommRing.one, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.two
Theorem101.QABInequality.prop_face_max_bound: Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.eight, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.lt, Theorem101.OrderedCommRing.mul, Theorem101.OrderedCommRing.one, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.zero
Theorem101.QABInequality.prop_face_max_unique: Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.eight, Theorem101.OrderedCommRing.four, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.lt, Theorem101.OrderedCommRing.mul, Theorem101.OrderedCommRing.one, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.zero
Theorem101.QABInequality.prop_qab_pythagoras_bound: Theorem101.AddCommGrp, Theorem101.AddCommGrp.add, Theorem101.AddCommGrp.sub, Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.zero, Theorem101.RealInnerProd, Theorem101.RealInnerProd.inner, Theorem101.RealInnerProd.normSq
Theorem101.QABInequality.prop_qab_sqrt_bound: Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.add, Theorem101.OrderedCommRing.le, Theorem101.OrderedCommRing.sq, Theorem101.OrderedCommRing.zero
Theorem101.QABInequality.prop_qab_vector_identity: Theorem101.AddCommGrp, Theorem101.AddCommGrp.add, Theorem101.AddCommGrp.sub
Theorem101.ThreePartyCounter.indicator_q1_marginals_1: Theorem101.ThreePartyCounter.count1
Theorem101.ThreePartyCounter.indicator_q1_marginals_2: Theorem101.ThreePartyCounter.count2, Theorem101.ThreePartyCounter.indicator_q1_marginals_2._proof_1
Theorem101.ThreePartyCounter.thm_3party_no_spjqm: Theorem101.AddCommGrp, Theorem101.OrderedCommRing, Theorem101.OrderedCommRing.neg, Theorem101.OrderedCommRing.one, Theorem101.RealInnerProd, Theorem101.RealInnerProd.inner, Theorem101.RealInnerProd.normSq
Theorem101.ThreePartyCounter.three_party_correlators_exact: Theorem101.ThreePartyCounter.correlator4
```

Letters in them that aren't plain ASCII, since some look alike:
```
Ω U+03A9 GREEK CAPITAL LETTER OMEGA (in Ω)
ε U+03B5 GREEK SMALL LETTER EPSILON (in ε)
```
