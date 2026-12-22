# secondcheck: Theorem, 6 theorems

Run 2026-12-20 14:31, 1380 s. Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)

Made by secondcheck.py f26a8e3b3a07d602, core.py b913b5ddd85e05f9, readback.py 2dac0c35760417a9, tie.py 725430b45f014e61, Types.lean 58511049eb9cdce3, Fixture.lean c9267364d82cf551, core-4.35.0.bin b73069a08b6c207b (SHA-256).

| checker | the theorems | false control | true control | fault in this project's export | time | memory |
|---|---|---|---|---|---|---|
| lean | **accepted** | refused | accepted | refused | 327.8 s | 931 MB |
| nanoda | **accepted** | refused | accepted | refused | 65.1 s | 1712 MB |
| con-leche | **accepted** | refused | accepted | refused | 108.1 s | 2507 MB |
| con-ron | **accepted** | refused | accepted | refused | 49.0 s | 2515 MB |
| antt | **accepted** | refused by the elaborator and main kernel | accepted | not run | 211.3 s | 7883 MB |

The fault in this project's export is a wrong proof of one of the theorems:
```
Witness.not_posSemidef: lean refused at Witness.not_posSemidef; nanoda refused; con-leche refused at Witness.not_posSemidef; con-ron refused at Witness.not_posSemidef
```

For `lean`, proofs written another way: 14662. A proof `p` of `T` becomes `(fun (x : T) _ => x) p c`, with one `_` for each thing named in `c`, which is right exactly when `p` is. Without that, Lean 4.35.0 can refuse a right one that leans on text (leanprover/lean4#15643): 14662 of them, with `String.ofList Char.ofNat` for `c`.

What each said of the theorems:
```
lean: Lean default kernel accepts the solution
nanoda: nothing (exit status 0)
con-leche: con-leche: accepted 66642 declarations (--verified)
con-ron: con-ron: accepted 66642 declarations (--verified)
antt: PASSED: 58663 of 58663 declarations; each kernel checked 69146 items. The axioms and statements, with all that they mention, are in WORK/antt-project/statements
```

What each said of the faults:
```
lean, the false theorem: Lean default kernel rejects the solution: while replaying declaration 'SecondCheckFixture.false_sum._proof_1_1': (kernel) application type mismatch
nanoda, the false theorem: thread 'thread_0' (379888) panicked at src/tc.rs:955:71: assertion failed: self.def_eq(u, v)
con-leche, the false theorem: con-leche: invalid: application type mismatch [at theorem SecondCheckFixture.false_sum._proof_1_1, fold position 81] (--verified) t=0.0s
con-ron, the false theorem: con-ron: rejected: application type mismatch [at theorem SecondCheckFixture.false_sum._proof_1_1, fold position 81] (--verified) t=0.032s
antt, the false theorem: SecondCheckFixture.true_sum true_sum rejected TypeMismatch: computed as far as they go, the two types are `Path Bool false true` (expected) and `Path Bool true true` (found): expected type `(inst_decidable_eq_nat (List-foldl Nat-add 0 (List-range 6)) 16).decide ≡ true`, but this has type `true ≡ tru
lean, Witness.not_posSemidef: Lean default kernel rejects the solution: while replaying declaration 'Witness.not_posSemidef': (kernel) application type mismatch
nanoda, Witness.not_posSemidef: thread 'thread_2' (380922) panicked at src/tc.rs:955:71: assertion failed: self.def_eq(u, v)
con-leche, Witness.not_posSemidef: con-leche: invalid: application type mismatch [at theorem Witness.not_posSemidef, fold position 66641] (--verified) t=109.8s
con-ron, Witness.not_posSemidef: con-ron: rejected: application type mismatch [at theorem Witness.not_posSemidef, fold position 66641] (--verified) t=48.704s
```

## Lean's own library
7495 of the 68953 declarations in the export have a name of Lean's library (Init, Std, Lean and Lake, 178920 names), and each says there what it says in the official release 4.35.0. Of a theorem only the statement was compared, since its proof is judged again anyway. As a test of this comparison, one definition was altered, List.brecOn.go, and it was found. Other libraries, Mathlib too, aren't compared with anything.

## Axioms
Beyond Lean's three standard ones: none.

What they rest on in AnTT, where propext and Quot.sound are proved and so aren't axioms:
```
excluded middle, AnTT's choice function (6 of 6)
```

Statements that came out in translation as `x = x`, or with a part that did, so that AnTT's pass says nothing of that part:
```
none
```

Its translator wrote these another way, and checked only that the new one has the same type:
```
instDecidableEqRat.decEq: body: idle cast
_private.Mathlib.Tactic.NormNum.Basic.0.Mathlib.Meta.NormNum.invertibleOfMul.match_1: body: idle cast
Int.Internal.Linear.le_combine_cert: body: native arithmetic
Int.Internal.Linear.le_neg_cert: body: native arithmetic
Int.Internal.Linear.norm_eq_cert: body: native arithmetic
Lean.Grind.CommRing.norm_cnstr_cert: body: native arithmetic
Fin.induction.go._f: body: idle cast
Fin.snoc: body: idle cast
Int.Internal.Linear.eq_le_subst_nonpos_cert: body: native arithmetic
Int.Internal.Linear.eq_eq_subst'_cert: body: native arithmetic
Int.Internal.Linear.eq_def_struct_cert: body: native arithmetic
Int.Internal.Linear.eq_of_core_cert: body: native arithmetic
Int.Internal.Linear.eq_le_subst_nonneg_cert: body: native arithmetic
Int.Internal.Linear.le_of_le_diseq_cert: body: native arithmetic
Int.Internal.Linear.diseq_eq_subst_cert: body: native arithmetic
Int.Internal.Linear.eq_of_le_ge_cert: body: native arithmetic
Lean.Grind.CommRing.Stepwise.unsat_eq_cert: body: native arithmetic
Lean.Grind.CommRing.Stepwise.simp_cert: body: native arithmetic
Lean.Grind.CommRing.Stepwise.core_cert: body: native arithmetic
Lean.Grind.CommRing.Stepwise.imp_1eq_cert: body: native arithmetic
Lean.Grind.CommRing.Stepwise.d_step1_cert: body: native arithmetic
Polynomial.recOnHorner._unary: body: idle cast
Lean.Grind.CommRing.Stepwise.superpose_cert: body: native arithmetic
Lean.Grind.CommRing.Stepwise.mul_cert: body: native arithmetic
Lean.Grind.Linarith.lt_lt_combine_cert: body: native arithmetic
Lean.Grind.Linarith.le_lt_combine_cert: body: native arithmetic
Lean.Grind.Linarith.norm_cert: body: native arithmetic
Lean.Grind.Linarith.le_le_combine_cert: body: native arithmetic
Lean.Grind.CommRing.norm_int_cert: body: native arithmetic
Int.Internal.Linear.norm_eq_coeff_cert: body: native arithmetic
Lean.Grind.AC.simp_ac_cert: body: native arithmetic
Lean.Grind.AC.eq_norm_ac_cert: body: native arithmetic
Sigma.instDecidableEqSigma.match_3: body: case analysis
Sigma.instDecidableEqSigma.match_1: body: case analysis
Lean.Grind.CommRing.cancel_var_cert: body: native arithmetic
Lean.Grind.CommRing.mul_ineq_cert: body: native arithmetic
Lean.Grind.Linarith.eq_diseq_subst1_cert: body: native arithmetic
Int.Internal.Linear.eq_def'_cert: body: native arithmetic
Lean.Grind.AC.diseq_unsat_cert: body: native arithmetic
Int.Internal.Linear.eq_unsat_coeff_cert: body: native arithmetic
and 2 more
```

AnTT's statements are in antt-project/statements, by the numbers in antt-project/theorems.tsv. AnTT has a reader of its own for compiled files. What it read was compared with the export, and is the same: the statements, and what stands under them, 5988 declarations in all. Lean's kernel declared these again from nothing: that the statements make sense is its word, not AnTT's. Of a proof AnTT takes the first copy in the compiled files, and the export has the last. The modules it read have 29 copies that differ from the export's, and it read 110 declarations that the export doesn't have. Lean's kernel checked each of those, and took the theorems that they use at their word.

## To look at in the sources
Nothing: no mention of kernel switched off, debug option, sorry, axiom, native_decide, code in place of a proof, adds declarations by program, its own way of writing or printing.

## Sources: 35 .lean files (SHA-256)
As they are now. The checkers read the compiled files. Lake calls those up to date by its own records; it doesn't notice if somebody altered them.
```
c889cd0fbcb72471 Bounds.lean
b250ce96b1e7b3c0 Check.lean
f2eb2f244261c8a7 Det.lean
9a51fc3d70a1cd99 Floor.lean
3174daf0515e7ec8 Gauge.lean
2f9c8c2b53cffbd8 Haar.lean
9addeba586c4da2f InvSqrt.lean
6ba0b394d2363951 Kernel.lean
0f6f2cc775752fae Lattice.lean
04f9a7d589eab3a0 Limit.lean
cd002cb7dd6eb8e8 Mean.lean
9f96c33e133f9f79 Null.lean
1d6ff7d2b49f7c63 Num.lean
6259fedfff3f4f54 Op.lean
923c74301b593cc3 Peak.lean
b7214003d8c8ca02 Period.lean
907ba554f6116576 Point.lean
2ccba1ffd5d50294 Positive.lean
32f0a3c07a3264e4 Roots.lean
5333ccb534c2df03 Sound.lean
816295b819894a68 Symm.lean
1dcfd35a0f5c4369 Theorem.lean
66f0daf824cd8116 Trig.lean
21dfa5ca7fa3b909 Twist.lean
48efccc976070d1b Violation.lean
55ec61abd74b863c points/P00_0.lean
5fd1b9b967890c46 points/P00_1.lean
53b828ed29fe9851 points/P00_2.lean
e1d71f4d96a98402 points/P00_3.lean
dc07e1c83cbf48f8 points/P00_4.lean
ef208ed5b8bafb6d points/P01_0.lean
20bf6576b6e7b9a1 points/P01_1.lean
305351046d96ebc4 points/P01_2.lean
44c8401c791ed5da points/P01_3.lean
232140311779557d points/P01_4.lean
```
The compiled files came from these folders, dependencies included:
```
.lake/packages/Cli/.lake/build/lib/lean
.lake/packages/batteries/.lake/build/lib/lean
.lake/packages/Qq/.lake/build/lib/lean
.lake/packages/aesop/.lake/build/lib/lean
.lake/packages/proofwidgets/.lake/build/lib/lean
.lake/packages/importGraph/.lake/build/lib/lean
.lake/packages/LeanSearchClient/.lake/build/lib/lean
.lake/packages/plausible/.lake/build/lib/lean
.lake/packages/mathlib/.lake/build/lib/lean
./.lake/build/lib/lean
```

## The statements, read from the compiled proofs
**These are what was checked.** This program writes them out itself, every argument in its place, so nothing in the project can change how they look. `LT.lt Nat instLTNat 2 5` is 2 < 5. A variable has a number after its name, `o#1`. `(#2 S x)` is the second part of `x`, a structure `S`, and `(#lit 2)` a bare number. `#num5` is not a number but something that was given the name 5. Universe levels are left out only where the arguments settle them. 6 of 6 were read back and compared with the export.
**Cut here, so read these in statements-read.txt:**
```
Overlap.theorem_one
Witness.proposition_two
```
```
Overlap.theorem_one :
  ∀ (b#1 : Real), Exists (Overlap.Config → Complex) (fun (F#3 : Overlap.Config → Complex) => And (∀ (U#5 : Overlap.Config), Eq Real (Complex.im (F#3 U#5)) (OfNat.ofNat Real (#lit 0) (Zero.toOfNat0 Real Real.instZero))) (And (∀ (U#6 : Overlap.Config), ∀ (V#7 : Overlap.Config), (∀ (t#9 : Fin 8), Membership.mem (Fin 8) (Finset (Fin 8)) (SetLike.instMembership (Finset (Fin 8)) (Fin 8) (Finset.instSetLike (Fin 8))) (Insert.insert (Fin 8) (Finset (Fin 8)) (Finset.instInsert (Fin 8) (instDecidableEqFin 8)) (OfNat.ofNat (Fin 8) (#lit 4) (Fin.instOfNat 8 (Nat.instNeZeroSucc 7) (#lit 4))) (Insert.insert (Fin 8) (Finset (Fin 8)) (Finset.instInsert (Fin 8) (instDecidableEqFin 8)) (OfNat.ofNat (Fin 8) (#lit 5) (Fin.instOfNat 8 (Nat.instNeZeroSucc 7) (#lit 5))) (Insert.insert (Fin 8) (Finset (Fin 8)) (Finset.instInsert (Fin 8) (instDecidableEqFin 8)) (OfNat.ofNat (Fin 8) (#lit 6) (Fin.instOfNat 8 (Nat.instNeZeroSucc 7) (#lit 6))) (Singleton.singleton (Fin 8) (Finset (Fin 8)) (Finset.instSingleton (Fin 8)) (OfNat.ofNat (Fin 8) (#lit 7) (Fin.instOfNat 8 (Nat.instNeZeroSucc 7) (#lit 7))))))) t#9 → Eq Circle (Prod.snd Overlap.Links Overlap.Links U#6 t#9) (Prod.snd Overlap.Links Overlap.Links V#7 t#9)) → Eq Complex (F#3 U#6) (F#3 V#7)) (And (Overlap.GaugeInvariant F#3) (And (ContDiff Real (DenselyNormedField.toNontriviallyNormedField Real Real.denselyNormedField) (Prod (Fin 8 → Real) (Fin 8 → Real)) (Prod.normedAddCommGroup (Fin 8 → Real) (Fin 8 → Real) (Pi.normedAddCommGroup.{0, 0} (Fin 8) (fun (x#15 : Fin 8) => Real) (Fin.fintype 8) (fun (i#16 : Fin 8) => Real.normedAddCommGroup)) (Pi.normedAddCommGroup.{0, 0} (Fin 8) (fun (x#17 : Fin 8) => Real) (Fin.fintype 8) (fun (i#18 : Fin 8) => Real.normedAddCommGroup))) (Prod.normedSpace Real (Fin 8 → Real) (Fin 8 → Real) (NontriviallyNormedField.toNormedField Real (DenselyNormedField.toNontriviallyNormedField Real Real.denselyNormedField)) (NormedAddCommGroup.toSeminormedAddCommGroup (Fin 8 → Real) (Pi.normedAddCommGroup.{0, 0} (Fin 8) (fun (x#22 : Fin 8) => Real) (Fin.fintype 8) (fun (i#23 : Fin 8) => Real.normedAddCommGroup))) (NormedAddCommGroup.toSeminormedAddCommGroup (Fin 8 → Real) (Pi.normedAddCommGroup.{0, 0} (Fin 8) (fun (x#25 : Fin 8) => Real) (Fin.fintype 8) (fun (i#26 : Fin 8) => Real.normedAddCommGroup))) (Pi.normedSpace.{0, 0, 0} Real (NontriviallyNormedField.toNormedField Real (DenselyNormedField.toNontriviallyNormedField Real Real.denselyNormedField)) (Fin 8) (fun (x#27 : Fin 8) => Real) (Fin.fintype 8) (fun (i#28 : Fin 8) => NonUnitalSeminormedRing.toSeminormedAddCommGroup Real (NonUnitalSeminormedCommRing.toNonUnitalSeminormedRing Real (SeminormedCommRing.toNonUnitalSeminormedCommRing Real (NormedCommRing.toSeminormedCommRing Real Real.normedCommRing)))) (fun (i#29 : Fin 8) => InnerProductSpace.toNormedSpace Real Real Real.instRCLike (NonUnitalSeminormedRing.toSeminormedAddCommGroup Real (NonUnitalSeminormedCommRing.toNonUnitalSeminormedRing Real (SeminormedCommRing.toNonUnitalSeminormedCommRing Real (Nor … (cut here. It has 6353 letters, SHA-256 deadbdc53506c9fa83f1bc0c22bbbbd9, and is in statements-read.txt. It ends in:) …  Complex (CommSemiring.toSemiring Complex Complex.instCommSemiring)) (Semiring.toNonAssocSemiring Complex (CommSemiring.toSemiring Complex Complex.instCommSemiring))) (starRingEnd Complex Complex.instCommSemiring Complex.instStarRing) (F#3 (Overlap.θ U#47))) (F#3 U#47))) (Complex.ofReal x#46))))))))
Overlap.not_reflectionPositive :
  ∀ (v#1 : Real), LE.le Real Real.instLE (OfNat.ofNat Real (#lit 0) (Zero.toOfNat0 Real Real.instZero)) v#1 → Not (Overlap.ReflectionPositive v#1)
Overlap.convention :
  ∀ (v#1 : Overlap.Config → Complex), (∀ (U#4 : Overlap.Config), Ne Complex (Matrix.det (Prod (Fin 8) (Fin 2)) (fun (a#6 : Prod (Fin 8) (Fin 2)) => fun (b#7 : Prod (Fin 8) (Fin 2)) => instDecidableEqProd (Fin 8) (Fin 2) (instDecidableEqFin 8) (instDecidableEqFin 2) a#6 b#7) (instFintypeProd (Fin 8) (Fin 2) (Fin.fintype 8) (Fin.fintype 2)) Complex Complex.commRing (Overlap.X U#4)) (OfNat.ofNat Complex (#lit 0) (Zero.toOfNat0 Complex Complex.instZero)) → Eq Complex (v#1 U#4) (Matrix.det (Prod (Fin 8) (Fin 2)) (fun (a#8 : Prod (Fin 8) (Fin 2)) => fun (b#9 : Prod (Fin 8) (Fin 2)) => instDecidableEqProd (Fin 8) (Fin 2) (instDecidableEqFin 8) (instDecidableEqFin 2) a#8 b#9) (instFintypeProd (Fin 8) (Fin 2) (Fin.fintype 8) (Fin.fintype 2)) Complex Complex.commRing (Overlap.D U#4))) → ∀ (v#10 : Real), ∀ (F#11 : Overlap.Config → Complex), Eq Complex (HMul.hMul Complex Complex Complex (instHMul Complex Complex.instMul) (Inv.inv Complex Complex.instInv (MeasureTheory.integral Overlap.Config Complex Complex.instNormedAddCommGroup (InnerProductSpace.toNormedSpace Real Complex Real.instRCLike (NormedAddCommGroup.toSeminormedAddCommGroup Complex Complex.instNormedAddCommGroup) instInnerProductSpaceRealComplex) (Prod.instMeasurableSpace Overlap.Links Overlap.Links (MeasurableSpace.pi.{0, 0} (Fin 8) (fun (v#13 : Fin 8) => Circle) (fun (a#14 : Fin 8) => Circle.instMeasurableSpace)) (MeasurableSpace.pi.{0, 0} (Fin 8) (fun (v#15 : Fin 8) => Circle) (fun (a#16 : Fin 8) => Circle.instMeasurableSpace))) Overlap.haar (fun (U#17 : Overlap.Config) => HMul.hMul Complex Complex Complex (instHMul Complex Complex.instMul) (v#1 U#17) (Complex.ofReal (Real.exp (HMul.hMul Real Real Real (instHMul Real Real.instMul) (Neg.neg Real Real.instNeg v#10) (Overlap.S U#17))))))) (MeasureTheory.integral Overlap.Config Complex Complex.instNormedAddCommGroup (InnerProductSpace.toNormedSpace Real Complex Real.instRCLike (NormedAddCommGroup.toSeminormedAddCommGroup Complex Complex.instNormedAddCommGroup) instInnerProductSpaceRealComplex) (Prod.instMeasurableSpace Overlap.Links Overlap.Links (MeasurableSpace.pi.{0, 0} (Fin 8) (fun (v#18 : Fin 8) => Circle) (fun (a#19 : Fin 8) => Circle.instMeasurableSpace)) (MeasurableSpace.pi.{0, 0} (Fin 8) (fun (v#20 : Fin 8) => Circle) (fun (a#21 : Fin 8) => Circle.instMeasurableSpace))) Overlap.haar (fun (U#22 : Overlap.Config) => HMul.hMul Complex Complex Complex (instHMul Complex Complex.instMul) (F#11 U#22) (HMul.hMul Complex Complex Complex (instHMul Complex Complex.instMul) (v#1 U#22) (Complex.ofReal (Real.exp (HMul.hMul Real Real Real (instHMul Real Real.instMul) (Neg.neg Real Real.instNeg v#10) (Overlap.S U#22)))))))) (Overlap.expect v#10 F#11)
Overlap.gauge_positive :
  ∀ (v#1 : Real), LE.le Real Real.instLE (OfNat.ofNat Real (#lit 0) (Zero.toOfNat0 Real Real.instZero)) v#1 → ∀ (F#3 : Overlap.Config → Complex), Continuous Overlap.Config Complex (instTopologicalSpaceProd Overlap.Links Overlap.Links (Pi.topologicalSpace.{0, 0} (Fin 8) (fun (v#6 : Fin 8) => Circle) (fun (i#7 : Fin 8) => instTopologicalSpaceCircle)) (Pi.topologicalSpace.{0, 0} (Fin 8) (fun (v#8 : Fin 8) => Circle) (fun (i#9 : Fin 8) => instTopologicalSpaceCircle))) (UniformSpace.toTopologicalSpace Complex (PseudoMetricSpace.toUniformSpace Complex (SeminormedRing.toPseudoMetricSpace Complex (SeminormedCommRing.toSeminormedRing Complex (NormedCommRing.toSeminormedCommRing Complex (CommCStarAlgebra.toNormedCommRing Complex instCommCStarAlgebraComplex)))))) F#3 → Overlap.InHalf F#3 → LE.le Real Real.instLE (OfNat.ofNat Real (#lit 0) (Zero.toOfNat0 Real Real.instZero)) (Complex.re (Overlap.expectGauge v#1 (fun (U#11 : Overlap.Config) => HMul.hMul Complex Complex Complex (instHMul Complex Complex.instMul) (DFunLike.coe.{1, 1, 1} (RingHom Complex Complex (Semiring.toNonAssocSemiring Complex (CommSemiring.toSemiring Complex Complex.instCommSemiring)) (Semiring.toNonAssocSemiring Complex (CommSemiring.toSemiring Complex Complex.instCommSemiring))) Complex (fun (v#12 : Complex) => Complex) (RingHom.instFunLike Complex Complex (Semiring.toNonAssocSemiring Complex (CommSemiring.toSemiring Complex Complex.instCommSemiring)) (Semiring.toNonAssocSemiring Complex (CommSemiring.toSemiring Complex Complex.instCommSemiring))) (starRingEnd Complex Complex.instCommSemiring Complex.instStarRing) (F#3 (Overlap.θ U#11))) (F#3 U#11))))
Witness.proposition_two :
  And (∀ (i#1 : Fin 2), ∀ (j#2 : Fin 2), Eq Real (Complex.im (Witness.K i#1 j#2)) (OfNat.ofNat Real (#lit 0) (Zero.toOfNat0 Real Real.instZero))) (And (Eq Complex (Witness.K (OfNat.ofNat (Fin 2) (#lit 1) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 1))) (OfNat.ofNat (Fin 2) (#lit 1) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 1)))) (Witness.K (OfNat.ofNat (Fin 2) (#lit 0) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 0))) (OfNat.ofNat (Fin 2) (#lit 0) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 0))))) (And (Eq Complex (Witness.K (OfNat.ofNat (Fin 2) (#lit 1) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 1))) (OfNat.ofNat (Fin 2) (#lit 0) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 0)))) (Witness.K (OfNat.ofNat (Fin 2) (#lit 0) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 0))) (OfNat.ofNat (Fin 2) (#lit 1) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 1))))) (And (LE.le Real Real.instLE (abs Real Real.lattice Real.instAddGroup (HSub.hSub Real Real Real (instHSub Real Real.instSub) (Complex.re (Witness.K (OfNat.ofNat (Fin 2) (#lit 0) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 0))) (OfNat.ofNat (Fin 2) (#lit 0) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 0))))) (OfScientific.ofScientific Real (NNRatCast.toOfScientific Real Real.instNNRatCast) (#lit 3784508295226) Bool.true (#lit 16)))) (OfScientific.ofScientific Real (NNRatCast.toOfScientific Real Real.instNNRatCast) (#lit 251) Bool.true (#lit 14))) (And (LE.le Real Real.instLE (abs Real Real.lattice Real.instAddGroup (HSub.hSub Real Real Real (instHSub Real Real.instSub) (Complex.re (Witness.K (OfNat.ofNat (Fin 2) (#lit 0) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 0))) (OfNat.ofNat (Fin 2) (#lit 1) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 1))))) (OfScientific.ofScientific Real (NNRatCast.toOfScientific Real Real.instNNRatCast) (#lit 3784549537596) Bool.true (#lit 16)))) (OfScientific.ofScientific Real (NNRatCast.toOfScientific Real Real.instNNRatCast) (#lit 251) Bool.true (#lit 14))) (Membership.mem Real (Set Real) (Set.instMembership Real) (Set.Icc Real Real.instPreorder (Neg.neg Real Real.instNeg (OfScientific.ofScientific Real (NNRatCast.toOfScientific Real Real.instNNRatCast) (#lit 8264675148) Bool.true (#lit 18))) (Neg.neg Real Real.instNeg (OfScientific.ofScientific Real (NNRatCast.toOfScientific Real Real.instNNRatCast) (#lit 8232272695) Bool.true (#lit 18)))) (Complex.re (HSub.hSub Complex Complex Complex (instHSub Complex Complex.instSub) (HSub.hSub Complex Complex Complex (instHSub Complex Complex.instSub) (HAdd.hAdd Complex Complex Complex (instHAdd Complex Complex.instAdd) (Witness.K (OfNat.ofNat (Fin 2) (#lit 0) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 0))) (OfNat.ofNat (Fin 2) (#lit 0) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 0)))) (Witness.K (OfNat.ofNat (Fin 2) (#lit 1) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 1))) (OfNat.ofNat (Fin 2) (#lit 1) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 1))))) (Witness.K (OfNat.ofNat (Fin 2) (#lit 0) (Fin.instOf … (cut here. It has 3303 letters, SHA-256 975cc62ed8638234f351f8b7c0ffb0f7, and is in statements-read.txt. It ends in:) …  2 (Nat.instNeZeroSucc 1) (#lit 0))) (OfNat.ofNat (Fin 2) (#lit 1) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 1))))) (Witness.K (OfNat.ofNat (Fin 2) (#lit 1) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 1))) (OfNat.ofNat (Fin 2) (#lit 0) (Fin.instOfNat 2 (Nat.instNeZeroSucc 1) (#lit 0)))))))))))
Witness.not_posSemidef :
  Not (Matrix.PosSemidef (Fin 2) Complex Complex.instRing Complex.partialOrder Complex.instStarRing (DFunLike.coe.{1, 1, 1} (Equiv (Fin 2 → Fin 2 → Complex) (Matrix (Fin 2) (Fin 2) Complex)) (Fin 2 → Fin 2 → Complex) (fun (v#5 : Fin 2 → Fin 2 → Complex) => Matrix (Fin 2) (Fin 2) Complex) (EquivLike.toFunLike (Equiv (Fin 2 → Fin 2 → Complex) (Matrix (Fin 2) (Fin 2) Complex)) (Fin 2 → Fin 2 → Complex) (Matrix (Fin 2) (Fin 2) Complex) (Equiv.instEquivLike (Fin 2 → Fin 2 → Complex) (Matrix (Fin 2) (Fin 2) Complex))) (Matrix.of (Fin 2) (Fin 2) Complex) (fun (i#14 : Fin 2) => fun (j#15 : Fin 2) => Witness.K i#14 j#15)))
```

## The same, as Lean prints them
Easier to read, but printed by the project's rules, and one line of `notation` can make 2 < 5 look like 5 < 2. Where it seems to say something else than the above, the above counts. A proof doesn't show that a statement means what its author intends. `⋯` stands for a proof inside a statement.
```
| Overlap.theorem_one : ∀ (b : ℝ),
|   ∃ F,
|     (∀ (U : Overlap.Config), (F U).im = 0) ∧
|       (∀ (U V : Overlap.Config), (∀ t ∈ {4, 5, 6, 7}, U.2 t = V.2 t) → F U = F V) ∧
|         Overlap.GaugeInvariant F ∧
|           (ContDiff ℝ ⊤ fun a => F (fun t => Circle.exp (a.1 t), fun t => Circle.exp (a.2 t))) ∧
|             ∀ β ∈ Set.Icc 0 b, ∃ x < 0, (Overlap.expect β fun U => (starRingEnd ℂ) (F (Overlap.θ U)) * F U) = ↑x
| @Overlap.not_reflectionPositive : ∀ {β : ℝ}, 0 ≤ β → ¬Overlap.ReflectionPositive β
| @Overlap.convention : ∀ {δ : Overlap.Config → ℂ},
|   (∀ (U : Overlap.Config), (Overlap.X U).det ≠ 0 → δ U = (Overlap.D U).det) →
|     ∀ (β : ℝ) (F : Overlap.Config → ℂ),
|       (∫ (U : Overlap.Config), δ U * ↑(Real.exp (-β * Overlap.S U)) ∂Overlap.haar)⁻¹ *
|           ∫ (U : Overlap.Config), F U * (δ U * ↑(Real.exp (-β * Overlap.S U))) ∂Overlap.haar =
|         Overlap.expect β F
| @Overlap.gauge_positive : ∀ {β : ℝ},
|   0 ≤ β →
|     ∀ {F : Overlap.Config → ℂ},
|       Continuous F → Overlap.InHalf F → 0 ≤ (Overlap.expectGauge β fun U => (starRingEnd ℂ) (F (Overlap.θ U)) * F U).re
| Witness.proposition_two : (∀ (i j : Fin 2), (Witness.K i j).im = 0) ∧
|   Witness.K 1 1 = Witness.K 0 0 ∧
|     Witness.K 1 0 = Witness.K 0 1 ∧
|       |(Witness.K 0 0).re - 3784508295226e-16| ≤ 251e-14 ∧
|         |(Witness.K 0 1).re - 3784549537596e-16| ≤ 251e-14 ∧
|           (Witness.K 0 0 + Witness.K 1 1 - Witness.K 0 1 - Witness.K 1 0).re ∈
|             Set.Icc (-8264675148e-18) (-8232272695e-18)
| Witness.not_posSemidef : ¬(Matrix.of fun i j => Witness.K i j).PosSemidef
```

## The names each statement uses, read from the compiled proofs
```
Overlap.theorem_one: And, Circle, Circle.exp, CommSemiring.toSemiring, Complex, Complex.im, Complex.instCommSemiring, Complex.instMul, Complex.instNormedAddCommGroup, Complex.instStarRing, Complex.ofReal, ContDiff, ContinuousMap, ContinuousMap.instFunLike, DFunLike.coe, DenselyNormedField.toNontriviallyNormedField, ENat, Eq, Exists, Fin, Fin.fintype, Fin.instOfNat, Finset, Finset.instInsert, Finset.instSetLike, Finset.instSingleton, HMul.hMul, InnerProductSpace.toNormedSpace, Insert.insert, LT.lt, Membership.mem, Nat, Nat.instNeZeroSucc, NonUnitalSeminormedCommRing.toNonUnitalSeminormedRing, NonUnitalSeminormedRing.toSeminormedAddCommGroup, NontriviallyNormedField.toNormedField, NormedAddCommGroup.toSeminormedAddCommGroup, NormedCommRing.toSeminormedCommRing, OfNat.ofNat, Overlap.Config, Overlap.GaugeInvariant, Overlap.Links, Overlap.expect, Overlap.θ, Pi.normedAddCommGroup, Pi.normedSpace, Prod, Prod.fst, Prod.mk, Prod.normedAddCommGroup, Prod.normedSpace, Prod.snd, PseudoMetricSpace.toUniformSpace, RCLike.toInnerProductSpaceReal, Real, Real.denselyNormedField, Real.instLT, Real.instPreorder, Real.instRCLike, Real.instZero, Real.normedAddCommGroup, Real.normedCommRing, Real.pseudoMetricSpace, RingHom, RingHom.instFunLike, SeminormedCommRing.toNonUnitalSeminormedCommRing, Semiring.toNonAssocSemiring, Set, Set.Icc, Set.instMembership, SetLike.instMembership, Singleton.singleton, Top.top, UniformSpace.toTopologicalSpace, WithTop, WithTop.top, Zero.toOfNat0, instDecidableEqFin, instHMul, instInnerProductSpaceRealComplex, instOfNatNat, instTopologicalSpaceCircle, starRingEnd
Overlap.not_reflectionPositive: LE.le, Not, OfNat.ofNat, Overlap.ReflectionPositive, Real, Real.instLE, Real.instZero, Zero.toOfNat0
Overlap.convention: Circle, Circle.instMeasurableSpace, Complex, Complex.commRing, Complex.instInv, Complex.instMul, Complex.instNormedAddCommGroup, Complex.instZero, Complex.ofReal, Eq, Fin, Fin.fintype, HMul.hMul, InnerProductSpace.toNormedSpace, Inv.inv, Matrix.det, MeasurableSpace.pi, MeasureTheory.integral, Nat, Ne, Neg.neg, NormedAddCommGroup.toSeminormedAddCommGroup, OfNat.ofNat, Overlap.Config, Overlap.D, Overlap.Links, Overlap.S, Overlap.X, Overlap.expect, Overlap.haar, Prod, Prod.instMeasurableSpace, Real, Real.exp, Real.instMul, Real.instNeg, Real.instRCLike, Zero.toOfNat0, instDecidableEqFin, instDecidableEqProd, instFintypeProd, instHMul, instInnerProductSpaceRealComplex, instOfNatNat
Overlap.gauge_positive: Circle, CommCStarAlgebra.toNormedCommRing, CommSemiring.toSemiring, Complex, Complex.instCommSemiring, Complex.instMul, Complex.instStarRing, Complex.re, Continuous, DFunLike.coe, Fin, HMul.hMul, LE.le, Nat, NormedCommRing.toSeminormedCommRing, OfNat.ofNat, Overlap.Config, Overlap.InHalf, Overlap.Links, Overlap.expectGauge, Overlap.θ, Pi.topologicalSpace, PseudoMetricSpace.toUniformSpace, Real, Real.instLE, Real.instZero, RingHom, RingHom.instFunLike, SeminormedCommRing.toSeminormedRing, SeminormedRing.toPseudoMetricSpace, Semiring.toNonAssocSemiring, UniformSpace.toTopologicalSpace, Zero.toOfNat0, instCommCStarAlgebraComplex, instHMul, instOfNatNat, instTopologicalSpaceCircle, instTopologicalSpaceProd, starRingEnd
Witness.proposition_two: And, Bool.true, Complex, Complex.im, Complex.instAdd, Complex.instSub, Complex.re, Eq, Fin, Fin.instOfNat, HAdd.hAdd, HSub.hSub, LE.le, Membership.mem, NNRatCast.toOfScientific, Nat, Nat.instNeZeroSucc, Neg.neg, OfNat.ofNat, OfScientific.ofScientific, Real, Real.instAddGroup, Real.instLE, Real.instNNRatCast, Real.instNeg, Real.instPreorder, Real.instSub, Real.instZero, Real.lattice, Set, Set.Icc, Set.instMembership, Witness.K, Zero.toOfNat0, abs, instHAdd, instHSub, instOfNatNat
Witness.not_posSemidef: Complex, Complex.instRing, Complex.instStarRing, Complex.partialOrder, DFunLike.coe, Equiv, Equiv.instEquivLike, EquivLike.toFunLike, Fin, Matrix, Matrix.PosSemidef, Matrix.of, Nat, Not, OfNat.ofNat, Witness.K, instOfNatNat
```
Of these, the ones that aren't from Lean's own library, so that what they mean is up to the project or to another library:
```
Overlap.theorem_one: Circle, Circle.exp, CommSemiring.toSemiring, Complex, Complex.im, Complex.instCommSemiring, Complex.instMul, Complex.instNormedAddCommGroup, Complex.instStarRing, Complex.ofReal, ContDiff, ContinuousMap, ContinuousMap.instFunLike, DFunLike.coe, DenselyNormedField.toNontriviallyNormedField, ENat, Fin.fintype, Finset, Finset.instInsert, Finset.instSetLike, Finset.instSingleton, InnerProductSpace.toNormedSpace, NonUnitalSeminormedCommRing.toNonUnitalSeminormedRing, NonUnitalSeminormedRing.toSeminormedAddCommGroup, NontriviallyNormedField.toNormedField, NormedAddCommGroup.toSeminormedAddCommGroup, NormedCommRing.toSeminormedCommRing, Overlap.Config, Overlap.GaugeInvariant, Overlap.Links, Overlap.expect, Overlap.θ, Pi.normedAddCommGroup, Pi.normedSpace, Prod.normedAddCommGroup, Prod.normedSpace, PseudoMetricSpace.toUniformSpace, RCLike.toInnerProductSpaceReal, Real, Real.denselyNormedField, Real.instLT, Real.instPreorder, Real.instRCLike, Real.instZero, Real.normedAddCommGroup, Real.normedCommRing, Real.pseudoMetricSpace, RingHom, RingHom.instFunLike, SeminormedCommRing.toNonUnitalSeminormedCommRing, Semiring.toNonAssocSemiring, Set, Set.Icc, Set.instMembership, SetLike.instMembership, Top.top, UniformSpace.toTopologicalSpace, WithTop, WithTop.top, instInnerProductSpaceRealComplex, instTopologicalSpaceCircle, starRingEnd
Overlap.not_reflectionPositive: Overlap.ReflectionPositive, Real, Real.instLE, Real.instZero
Overlap.convention: Circle, Circle.instMeasurableSpace, Complex, Complex.commRing, Complex.instInv, Complex.instMul, Complex.instNormedAddCommGroup, Complex.instZero, Complex.ofReal, Fin.fintype, InnerProductSpace.toNormedSpace, Matrix.det, MeasurableSpace.pi, MeasureTheory.integral, NormedAddCommGroup.toSeminormedAddCommGroup, Overlap.Config, Overlap.D, Overlap.Links, Overlap.S, Overlap.X, Overlap.expect, Overlap.haar, Prod.instMeasurableSpace, Real, Real.exp, Real.instMul, Real.instNeg, Real.instRCLike, instFintypeProd, instInnerProductSpaceRealComplex
Overlap.gauge_positive: Circle, CommCStarAlgebra.toNormedCommRing, CommSemiring.toSemiring, Complex, Complex.instCommSemiring, Complex.instMul, Complex.instStarRing, Complex.re, Continuous, DFunLike.coe, NormedCommRing.toSeminormedCommRing, Overlap.Config, Overlap.InHalf, Overlap.Links, Overlap.expectGauge, Overlap.θ, Pi.topologicalSpace, PseudoMetricSpace.toUniformSpace, Real, Real.instLE, Real.instZero, RingHom, RingHom.instFunLike, SeminormedCommRing.toSeminormedRing, SeminormedRing.toPseudoMetricSpace, Semiring.toNonAssocSemiring, UniformSpace.toTopologicalSpace, instCommCStarAlgebraComplex, instTopologicalSpaceCircle, instTopologicalSpaceProd, starRingEnd
Witness.proposition_two: Complex, Complex.im, Complex.instAdd, Complex.instSub, Complex.re, NNRatCast.toOfScientific, Real, Real.instAddGroup, Real.instLE, Real.instNNRatCast, Real.instNeg, Real.instPreorder, Real.instSub, Real.instZero, Real.lattice, Set, Set.Icc, Set.instMembership, Witness.K, abs
Witness.not_posSemidef: Complex, Complex.instRing, Complex.instStarRing, Complex.partialOrder, DFunLike.coe, Equiv, Equiv.instEquivLike, EquivLike.toFunLike, Matrix, Matrix.PosSemidef, Matrix.of, Witness.K
```

Letters in them that aren't plain ASCII, since some look alike:
```
β U+03B2 GREEK SMALL LETTER BETA (in β)
δ U+03B4 GREEK SMALL LETTER DELTA (in δ)
θ U+03B8 GREEK SMALL LETTER THETA (in Overlap.θ)
```
