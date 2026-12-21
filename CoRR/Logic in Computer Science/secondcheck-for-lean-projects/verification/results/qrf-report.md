# secondcheck: QrfNorm1, 19 theorems

Run 2026-12-20 21:15, 20 s. Lean (version 4.35.0, x86_64-unknown-linux-gnu, commit eb6cafb7290e8bd5f2937522d8d804f58f02bafc, Release)

Made by secondcheck.py f26a8e3b3a07d602, core.py b913b5ddd85e05f9, readback.py 2dac0c35760417a9, tie.py 725430b45f014e61, Types.lean 58511049eb9cdce3, Fixture.lean c9267364d82cf551, core-4.35.0.bin b73069a08b6c207b (SHA-256).

| checker | the theorems | false control | true control | fault in this project's export | time | memory |
|---|---|---|---|---|---|---|
| lean | **accepted** | refused | accepted | refused | 0.8 s | 111 MB |
| nanoda | **accepted** | refused | accepted | refused | 0.2 s | 26 MB |
| con-leche | **accepted** | refused | accepted | refused | 0.5 s | 73 MB |
| con-ron | **accepted** | refused | accepted | refused | 0.3 s | 151 MB |
| antt | **accepted** | refused by the elaborator and main kernel | accepted | not run | 7.3 s | 2003 MB |

The fault in this project's export is a wrong proof of one of the theorems:
```
QrfNorm1.wick_supercritical_iff: lean refused at QrfNorm1.wick_supercritical_iff; nanoda refused; con-leche refused at QrfNorm1.wick_supercritical_iff; con-ron refused at QrfNorm1.wick_supercritical_iff
```

For `lean`, proofs written another way: 2. A proof `p` of `T` becomes `(fun (x : T) _ => x) p c`, with one `_` for each thing named in `c`, which is right exactly when `p` is. Without that, Lean 4.35.0 can refuse a right one that leans on text (leanprover/lean4#15643): 2 of them, with `String.ofList Char.ofNat` for `c`.

What each said of the theorems:
```
lean: Lean default kernel accepts the solution
nanoda: nothing (exit status 0)
con-leche: con-leche: accepted 1703 declarations (--verified)
con-ron: con-ron: accepted 1703 declarations (--verified)
antt: PASSED: 1363 of 1363 declarations; each kernel checked 6010 items. The axioms and statements, with all that they mention, are in /home/clawd/rattle-1218/rel-h/qrf-work/antt-project/statements
```

What each said of the faults:
```
lean, the false theorem: Lean default kernel rejects the solution: while replaying declaration 'SecondCheckFixture.false_sum._proof_1_1': (kernel) application type mismatch
nanoda, the false theorem: thread 'thread_1' (377924) panicked at src/tc.rs:955:71: assertion failed: self.def_eq(u, v)
con-leche, the false theorem: con-leche: invalid: application type mismatch [at theorem SecondCheckFixture.false_sum._proof_1_1, fold position 81] (--verified) t=0.0s
con-ron, the false theorem: con-ron: rejected: application type mismatch [at theorem SecondCheckFixture.false_sum._proof_1_1, fold position 81] (--verified) t=0.027s
antt, the false theorem: SecondCheckFixture.true_sum true_sum rejected TypeMismatch: computed as far as they go, the two types are `Path Bool false true` (expected) and `Path Bool true true` (found): expected type `(inst_decidable_eq_nat (List-foldl Nat-add 0 (List-range 6)) 16).decide ≡ true`, but this has type `true ≡ tru
lean, QrfNorm1.wick_supercritical_iff: Lean default kernel rejects the solution: while replaying declaration 'QrfNorm1.wick_supercritical_iff': (kernel) application type mismatch
nanoda, QrfNorm1.wick_supercritical_iff: thread 'thread_0' (378410) panicked at src/tc.rs:955:71: assertion failed: self.def_eq(u, v)
con-leche, QrfNorm1.wick_supercritical_iff: con-leche: invalid: application type mismatch [at theorem QrfNorm1.wick_supercritical_iff, fold position 1703] (--verified) t=0.5s
con-ron, QrfNorm1.wick_supercritical_iff: con-ron: rejected: application type mismatch [at theorem QrfNorm1.wick_supercritical_iff, fold position 1703] (--verified) t=0.258s
```

## Lean's own library
1783 of the 1910 declarations in the export have a name of Lean's library (Init, Std, Lean and Lake, 178920 names), and each says there what it says in the official release 4.35.0. Of a theorem only the statement was compared, since its proof is judged again anyway. As a test of this comparison, one definition was altered, List.brecOn.go, and it was found. Other libraries, Mathlib too, aren't compared with anything.

## Axioms
Beyond Lean's three standard ones: none.

What they rest on in AnTT, where propext and Quot.sound are proved and so aren't axioms:
```
excluded middle (15 of 19)
excluded middle, AnTT's choice function (4 of 19)
```

Statements that came out in translation as `x = x`, or with a part that did, so that AnTT's pass says nothing of that part:
```
none
```

AnTT's statements are in antt-project/statements, by the numbers in antt-project/theorems.tsv. AnTT has a reader of its own for compiled files. What it read was compared with the export, and is the same: the statements, and what stands under them, 152 declarations in all. Lean's kernel declared these again from nothing: that the statements make sense is its word, not AnTT's. Of a proof AnTT takes the first copy in the compiled files, and the export has the last. The modules it read have 16 copies that differ from the export's, and it read 21 declarations that the export doesn't have. Lean's kernel checked each of those, and took the theorems that they use at their word.

## To look at in the sources
Nothing: no mention of kernel switched off, debug option, sorry, axiom, native_decide, code in place of a proof, adds declarations by program, its own way of writing or printing.

## Sources: 6 .lean files (SHA-256)
As they are now. The checkers read the compiled files. Lake calls those up to date by its own records; it doesn't notice if somebody altered them.
```
b066aaecdbe195f3 QrfNorm1/AlgebraicBounds.lean
5495c4e1329c27b1 QrfNorm1/Basic.lean
b575f013d2380271 QrfNorm1/MassBand.lean
90b028b4529f0afc QrfNorm1/PhaseSpaceCoeff.lean
527d82b38a00f7fa QrfNorm1/ScalingLaw.lean
7534ad971934e62d QrfNorm1.lean
```
The compiled files came from these folders, dependencies included:
```
/home/clawd/rattle-1218/rel-h/qrf/.lake/build/lib/lean
```

## The statements, read from the compiled proofs
**These are what was checked.** This program writes them out itself, every argument in its place, so nothing in the project can change how they look. `LT.lt Nat instLTNat 2 5` is 2 < 5. A variable has a number after its name, `o#1`. `(#2 S x)` is the second part of `x`, a structure `S`, and `(#lit 2)` a bare number. `#num5` is not a number but something that was given the name 5. Universe levels are left out only where the arguments settle them. 19 of 19 were read back and compared with the export.
```
QrfNorm1.alpha_integrability_bound :
  ∀ (d#1 : Nat), ∀ (n#2 : Nat), LE.le Nat instLENat 3 d#1 → LE.le Nat instLENat 3 n#2 → LE.le Nat instLENat d#1 (HAdd.hAdd Nat Nat Nat (instHAdd Nat instAddNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) (HSub.hSub Nat Nat Nat (instHSub Nat instSubNat) n#2 1) (HSub.hSub Nat Nat Nat (instHSub Nat instSubNat) d#1 2)) 1)
QrfNorm1.alpha_integrability_eq_iff :
  ∀ (d#1 : Nat), ∀ (n#2 : Nat), LE.le Nat instLENat 3 d#1 → LE.le Nat instLENat 3 n#2 → Iff (Eq Nat (HAdd.hAdd Nat Nat Nat (instHAdd Nat instAddNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) (HSub.hSub Nat Nat Nat (instHSub Nat instSubNat) n#2 1) (HSub.hSub Nat Nat Nat (instHSub Nat instSubNat) d#1 2)) 1) d#1) (And (Eq Nat d#1 3) (Eq Nat n#2 3))
QrfNorm1.cauchy_schwarz_2d :
  ∀ (R#1 : Type), ∀ (v#2 : QrfNorm1.OrderedCommRing R#1), ∀ (A#3 : R#1), ∀ (B#4 : R#1), ∀ (x#5 : R#1), ∀ (y#6 : R#1), LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) A#3 x#5) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) B#4 y#6)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) A#3 x#5) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) B#4 y#6))) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) A#3 A#3) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) B#4 B#4)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) x#5 x#5) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) y#6 y#6)))
QrfNorm1.dim_1p1_always_subcritical :
  ∀ (n#1 : Int), Eq Int (HSub.hSub Int Int Int (instHSub Int Int.instSub) (HMul.hMul Int Int Int (instHMul Int Int.instMul) n#1 (HSub.hSub Int Int Int (instHSub Int Int.instSub) (OfNat.ofNat Int (#lit 2) (instOfNat (#lit 2))) (OfNat.ofNat Int (#lit 2) (instOfNat (#lit 2))))) (OfNat.ofNat Int (#lit 2) (instOfNat (#lit 2)))) (Neg.neg Int Int.instNegInt (OfNat.ofNat Int (#lit 2) (instOfNat (#lit 2))))
QrfNorm1.ex5c_char_poly :
  ∀ (R#1 : Type), ∀ (v#2 : QrfNorm1.OrderedCommRing R#1), ∀ (a2#3 : R#1), ∀ (d#4 : R#1), ∀ (s#5 : R#1), ∀ (lam#6 : R#1), Eq R#1 (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) s#5 s#5) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) a2#3 d#4) → Eq R#1 (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) lam#6 a2#3) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) lam#6 d#4)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) s#5 s#5)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) lam#6 (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) lam#6 (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) a2#3 d#4)))
QrfNorm1.kaiserDenom_closed_form :
  ∀ (n#1 : Nat), LE.le Nat instLENat 2 n#1 → Eq Nat (QrfNorm1.kaiserDenom n#1) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) 4 (HPow.hPow Nat Nat Nat (instHPow Nat Nat (instPowNat Nat instNatPowNat)) 4 (HSub.hSub Nat Nat Nat (instHSub Nat instSubNat) n#1 2))) (QrfNorm1.fact (HSub.hSub Nat Nat Nat (instHSub Nat instSubNat) n#1 2)))
QrfNorm1.kaiserDenom_values :
  And (Eq Nat (QrfNorm1.kaiserDenom 2) 4) (And (Eq Nat (QrfNorm1.kaiserDenom 3) 16) (And (Eq Nat (QrfNorm1.kaiserDenom 4) 128) (Eq Nat (QrfNorm1.kaiserDenom 5) 1536)))
QrfNorm1.kallen_diff_identity :
  ∀ (R#1 : Type), ∀ (v#2 : QrfNorm1.OrderedCommRing R#1), ∀ (t#3 : R#1), ∀ (u1#4 : R#1), ∀ (u2#5 : R#1), Eq R#1 (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) (QrfNorm1.kallen R#1 v#2 (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) t#3 u1#4) (QrfNorm1.kallen R#1 v#2 (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) t#3 u2#5)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) u2#5 u1#4) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) t#3) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) t#3)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) u1#4 u2#5)))
QrfNorm1.kallen_monotone_in_mu_sq :
  ∀ (R#1 : Type), ∀ (v#2 : QrfNorm1.OrderedCommRing R#1), ∀ (s#3 : R#1), ∀ (mu1#4 : R#1), ∀ (mu2#5 : R#1), LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (OfNat.ofNat R#1 (#lit 0) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing R#1 v#2)) s#3 → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (OfNat.ofNat R#1 (#lit 0) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing R#1 v#2)) mu1#4 → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) mu1#4 mu2#5 → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) mu2#5 s#3) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (QrfNorm1.kallen R#1 v#2 (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) s#3 s#3) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) mu2#5 mu2#5)) (QrfNorm1.kallen R#1 v#2 (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) s#3 s#3) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) mu1#4 mu1#4))
QrfNorm1.lsk_factor_identity :
  ∀ (R#1 : Type), ∀ (v#2 : QrfNorm1.OrderedCommRing R#1), ∀ (delta#3 : R#1), Eq R#1 (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) delta#3) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) delta#3))) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) delta#3 (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2))) delta#3))
QrfNorm1.phase_N2_char_poly :
  ∀ (R#1 : Type), ∀ (v#2 : QrfNorm1.OrderedCommRing R#1), ∀ (c#3 : R#1), ∀ (lam#4 : R#1), Eq R#1 (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) lam#4 (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2))) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) lam#4 (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)))) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) c#3 c#3)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) lam#4 (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) c#3)) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) lam#4 (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) c#3)))
QrfNorm1.phase_N2_necessary :
  ∀ (R#1 : Type), ∀ (v#2 : QrfNorm1.OrderedCommRing R#1), ∀ (c#3 : R#1), Iff (Eq R#1 (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) c#3) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)))) (Eq R#1 c#3 (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)))
QrfNorm1.tonelli_floor_step :
  ∀ (R#1 : Type), ∀ (v#2 : QrfNorm1.OrderedCommRing R#1), ∀ (beta#3 : R#1), ∀ (eta#4 : R#1), LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) beta#3 (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (OfNat.ofNat R#1 (#lit 0) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing R#1 v#2)) eta#4 → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) beta#3 eta#4) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) beta#3 eta#4)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) beta#3 eta#4) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) beta#3 eta#4))) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2)) (OfNat.ofNat R#1 (#lit 1) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1 R#1 v#2))) eta#4) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) beta#3 beta#3) eta#4))
QrfNorm1.vertical_slice_bound :
  ∀ (R#1 : Type), ∀ (v#2 : QrfNorm1.OrderedCommRing R#1), ∀ (r#3 : R#1), ∀ (m1#4 : R#1), ∀ (m2#5 : R#1), ∀ (a#6 : R#1), ∀ (b#7 : R#1), LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (OfNat.ofNat R#1 (#lit 0) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing R#1 v#2)) m1#4 → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) m1#4 m2#5 → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (OfNat.ofNat R#1 (#lit 0) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing R#1 v#2)) a#6 → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (OfNat.ofNat R#1 (#lit 0) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing R#1 v#2)) b#7 → Eq R#1 (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) a#6 a#6) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) r#3 r#3) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) m2#5 m2#5)) → Eq R#1 (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) b#7 b#7) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) r#3 r#3) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) m1#4 m1#4)) → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) a#6 b#7) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) m2#5 m1#4)
QrfNorm1.vertical_slice_eq_iff :
  ∀ (R#1 : Type), ∀ (v#2 : QrfNorm1.OrderedCommRing R#1), ∀ (r#3 : R#1), ∀ (m1#4 : R#1), ∀ (m2#5 : R#1), ∀ (a#6 : R#1), ∀ (b#7 : R#1), LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (OfNat.ofNat R#1 (#lit 0) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing R#1 v#2)) m1#4 → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) m1#4 m2#5 → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (OfNat.ofNat R#1 (#lit 0) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing R#1 v#2)) a#6 → LE.le R#1 (QrfNorm1.OrderedCommRing.toLE R#1 v#2) (OfNat.ofNat R#1 (#lit 0) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing R#1 v#2)) b#7 → Eq R#1 (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) a#6 a#6) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) r#3 r#3) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) m2#5 m2#5)) → Eq R#1 (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) b#7 b#7) (HAdd.hAdd R#1 R#1 R#1 (instHAdd R#1 (QrfNorm1.OrderedCommRing.toAdd R#1 v#2)) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) r#3 r#3) (HMul.hMul R#1 R#1 R#1 (instHMul R#1 (QrfNorm1.OrderedCommRing.toMul R#1 v#2)) m1#4 m1#4)) → Iff (Eq R#1 (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) a#6 b#7) (HSub.hSub R#1 R#1 R#1 (instHSub R#1 (QrfNorm1.OrderedCommRing.toSub R#1 v#2)) m2#5 m1#4)) (Or (Eq R#1 r#3 (OfNat.ofNat R#1 (#lit 0) (QrfNorm1.instOfNatOfNatNatOfOrderedCommRing R#1 v#2))) (Eq R#1 m1#4 m2#5))
QrfNorm1.wick_critical_iff :
  ∀ (d#1 : Nat), ∀ (n#2 : Nat), LE.le Nat instLENat 3 d#1 → LE.le Nat instLENat 2 n#2 → Iff (Eq Nat (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) n#2 (HSub.hSub Nat Nat Nat (instHSub Nat instSubNat) d#1 2)) d#1) (Or (And (Eq Nat d#1 4) (Eq Nat n#2 2)) (And (Eq Nat d#1 3) (Eq Nat n#2 3)))
QrfNorm1.wick_exponent_identity :
  ∀ (d#1 : Int), ∀ (n#2 : Int), Eq Int (HSub.hSub Int Int Int (instHSub Int Int.instSub) (HMul.hMul Int Int Int (instHMul Int Int.instMul) n#2 (HSub.hSub Int Int Int (instHSub Int Int.instSub) d#1 (OfNat.ofNat Int (#lit 2) (instOfNat (#lit 2))))) d#1) (HSub.hSub Int Int Int (instHSub Int Int.instSub) (HMul.hMul Int Int Int (instHMul Int Int.instMul) (HSub.hSub Int Int Int (instHSub Int Int.instSub) n#2 (OfNat.ofNat Int (#lit 1) (instOfNat (#lit 1)))) (HSub.hSub Int Int Int (instHSub Int Int.instSub) d#1 (OfNat.ofNat Int (#lit 2) (instOfNat (#lit 2))))) (OfNat.ofNat Int (#lit 2) (instOfNat (#lit 2))))
QrfNorm1.wick_subcritical_iff :
  ∀ (d#1 : Nat), ∀ (n#2 : Nat), LE.le Nat instLENat 3 d#1 → LE.le Nat instLENat 2 n#2 → Iff (LT.lt Nat instLTNat (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) n#2 (HSub.hSub Nat Nat Nat (instHSub Nat instSubNat) d#1 2)) d#1) (And (Eq Nat d#1 3) (Eq Nat n#2 2))
QrfNorm1.wick_supercritical_iff :
  ∀ (d#1 : Nat), ∀ (n#2 : Nat), LE.le Nat instLENat 3 d#1 → LE.le Nat instLENat 2 n#2 → Iff (LT.lt Nat instLTNat d#1 (HMul.hMul Nat Nat Nat (instHMul Nat instMulNat) n#2 (HSub.hSub Nat Nat Nat (instHSub Nat instSubNat) d#1 2))) (Not (Or (And (Eq Nat d#1 4) (Eq Nat n#2 2)) (Or (And (Eq Nat d#1 3) (Eq Nat n#2 3)) (And (Eq Nat d#1 3) (Eq Nat n#2 2)))))
```

## The same, as Lean prints them
Easier to read, but printed by the project's rules, and one line of `notation` can make 2 < 5 look like 5 < 2. Where it seems to say something else than the above, the above counts. A proof doesn't show that a statement means what its author intends. `⋯` stands for a proof inside a statement.
```
| QrfNorm1.alpha_integrability_bound : ∀ (d n : Nat), 3 ≤ d → 3 ≤ n → d ≤ (n - 1) * (d - 2) + 1
| QrfNorm1.alpha_integrability_eq_iff : ∀ (d n : Nat), 3 ≤ d → 3 ≤ n → ((n - 1) * (d - 2) + 1 = d ↔ d = 3 ∧ n = 3)
| @QrfNorm1.cauchy_schwarz_2d : ∀ {R : Type} [inst : QrfNorm1.OrderedCommRing R] (A B x y : R),
|   (A * x + B * y) * (A * x + B * y) ≤ (A * A + B * B) * (x * x + y * y)
| QrfNorm1.dim_1p1_always_subcritical : ∀ (n : Int), n * (2 - 2) - 2 = -2
| @QrfNorm1.ex5c_char_poly : ∀ {R : Type} [inst : QrfNorm1.OrderedCommRing R] (a2 d s lam : R),
|   s * s = a2 * d → (lam - a2) * (lam - d) - s * s = lam * (lam - (a2 + d))
| QrfNorm1.kaiserDenom_closed_form : ∀ (n : Nat), 2 ≤ n → QrfNorm1.kaiserDenom n = 4 * 4 ^ (n - 2) * QrfNorm1.fact (n - 2)
| QrfNorm1.kaiserDenom_values : QrfNorm1.kaiserDenom 2 = 4 ∧
|   QrfNorm1.kaiserDenom 3 = 16 ∧ QrfNorm1.kaiserDenom 4 = 128 ∧ QrfNorm1.kaiserDenom 5 = 1536
| @QrfNorm1.kallen_diff_identity : ∀ {R : Type} [inst : QrfNorm1.OrderedCommRing R] (t u1 u2 : R),
|   QrfNorm1.kallen 1 t u1 - QrfNorm1.kallen 1 t u2 = (u2 - u1) * (1 + t + (1 + t) - (u1 + u2))
| @QrfNorm1.kallen_monotone_in_mu_sq : ∀ {R : Type} [inst : QrfNorm1.OrderedCommRing R] (s mu1 mu2 : R),
|   0 ≤ s →
|     0 ≤ mu1 → mu1 ≤ mu2 → mu2 + s ≤ 1 → QrfNorm1.kallen 1 (s * s) (mu2 * mu2) ≤ QrfNorm1.kallen 1 (s * s) (mu1 * mu1)
| @QrfNorm1.lsk_factor_identity : ∀ {R : Type} [inst : QrfNorm1.OrderedCommRing R] (delta : R),
|   1 - (1 - delta) * (1 - delta) = delta * (1 + 1 - delta)
| @QrfNorm1.phase_N2_char_poly : ∀ {R : Type} [inst : QrfNorm1.OrderedCommRing R] (c lam : R),
|   (lam - 1) * (lam - 1) - c * c = (lam - (1 + c)) * (lam - (1 - c))
| @QrfNorm1.phase_N2_necessary : ∀ {R : Type} [inst : QrfNorm1.OrderedCommRing R] (c : R), 1 + c = 1 + 1 ↔ c = 1
| @QrfNorm1.tonelli_floor_step : ∀ {R : Type} [inst : QrfNorm1.OrderedCommRing R] (beta eta : R),
|   beta ≤ 1 → 0 ≤ eta → beta - eta + (beta - eta) + (beta - eta + (beta - eta)) ≤ (1 + 1 - eta) * (beta + beta - eta)
| @QrfNorm1.vertical_slice_bound : ∀ {R : Type} [inst : QrfNorm1.OrderedCommRing R] (r m1 m2 a b : R),
|   0 ≤ m1 → m1 ≤ m2 → 0 ≤ a → 0 ≤ b → a * a = r * r + m2 * m2 → b * b = r * r + m1 * m1 → a - b ≤ m2 - m1
| @QrfNorm1.vertical_slice_eq_iff : ∀ {R : Type} [inst : QrfNorm1.OrderedCommRing R] (r m1 m2 a b : R),
|   0 ≤ m1 →
|     m1 ≤ m2 → 0 ≤ a → 0 ≤ b → a * a = r * r + m2 * m2 → b * b = r * r + m1 * m1 → (a - b = m2 - m1 ↔ r = 0 ∨ m1 = m2)
| QrfNorm1.wick_critical_iff : ∀ (d n : Nat), 3 ≤ d → 2 ≤ n → (n * (d - 2) = d ↔ d = 4 ∧ n = 2 ∨ d = 3 ∧ n = 3)
| QrfNorm1.wick_exponent_identity : ∀ (d n : Int), n * (d - 2) - d = (n - 1) * (d - 2) - 2
| QrfNorm1.wick_subcritical_iff : ∀ (d n : Nat), 3 ≤ d → 2 ≤ n → (n * (d - 2) < d ↔ d = 3 ∧ n = 2)
| QrfNorm1.wick_supercritical_iff : ∀ (d n : Nat),
|   3 ≤ d → 2 ≤ n → (d < n * (d - 2) ↔ ¬(d = 4 ∧ n = 2 ∨ d = 3 ∧ n = 3 ∨ d = 3 ∧ n = 2))
```

## The names each statement uses, read from the compiled proofs
```
QrfNorm1.alpha_integrability_bound: HAdd.hAdd, HMul.hMul, HSub.hSub, LE.le, Nat, OfNat.ofNat, instAddNat, instHAdd, instHMul, instHSub, instLENat, instMulNat, instOfNatNat, instSubNat
QrfNorm1.alpha_integrability_eq_iff: And, Eq, HAdd.hAdd, HMul.hMul, HSub.hSub, Iff, LE.le, Nat, OfNat.ofNat, instAddNat, instHAdd, instHMul, instHSub, instLENat, instMulNat, instOfNatNat, instSubNat
QrfNorm1.cauchy_schwarz_2d: HAdd.hAdd, HMul.hMul, LE.le, QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toLE, QrfNorm1.OrderedCommRing.toMul, instHAdd, instHMul
QrfNorm1.dim_1p1_always_subcritical: Eq, HMul.hMul, HSub.hSub, Int, Int.instMul, Int.instNegInt, Int.instSub, Neg.neg, OfNat.ofNat, instHMul, instHSub, instOfNat
QrfNorm1.ex5c_char_poly: Eq, HAdd.hAdd, HMul.hMul, HSub.hSub, QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, instHAdd, instHMul, instHSub
QrfNorm1.kaiserDenom_closed_form: Eq, HMul.hMul, HPow.hPow, HSub.hSub, LE.le, Nat, OfNat.ofNat, QrfNorm1.fact, QrfNorm1.kaiserDenom, instHMul, instHPow, instHSub, instLENat, instMulNat, instNatPowNat, instOfNatNat, instPowNat, instSubNat
QrfNorm1.kaiserDenom_values: And, Eq, Nat, OfNat.ofNat, QrfNorm1.kaiserDenom, instOfNatNat
QrfNorm1.kallen_diff_identity: Eq, HAdd.hAdd, HMul.hMul, HSub.hSub, OfNat.ofNat, QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1, QrfNorm1.kallen, instHAdd, instHMul, instHSub
QrfNorm1.kallen_monotone_in_mu_sq: HAdd.hAdd, HMul.hMul, LE.le, OfNat.ofNat, QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toLE, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1, QrfNorm1.kallen, instHAdd, instHMul
QrfNorm1.lsk_factor_identity: Eq, HAdd.hAdd, HMul.hMul, HSub.hSub, OfNat.ofNat, QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1, instHAdd, instHMul, instHSub
QrfNorm1.phase_N2_char_poly: Eq, HAdd.hAdd, HMul.hMul, HSub.hSub, OfNat.ofNat, QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1, instHAdd, instHMul, instHSub
QrfNorm1.phase_N2_necessary: Eq, HAdd.hAdd, Iff, OfNat.ofNat, QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1, instHAdd
QrfNorm1.tonelli_floor_step: HAdd.hAdd, HMul.hMul, HSub.hSub, LE.le, OfNat.ofNat, QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toLE, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1, instHAdd, instHMul, instHSub
QrfNorm1.vertical_slice_bound: Eq, HAdd.hAdd, HMul.hMul, HSub.hSub, LE.le, OfNat.ofNat, QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toLE, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing, instHAdd, instHMul, instHSub
QrfNorm1.vertical_slice_eq_iff: Eq, HAdd.hAdd, HMul.hMul, HSub.hSub, Iff, LE.le, OfNat.ofNat, Or, QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toLE, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing, instHAdd, instHMul, instHSub
QrfNorm1.wick_critical_iff: And, Eq, HMul.hMul, HSub.hSub, Iff, LE.le, Nat, OfNat.ofNat, Or, instHMul, instHSub, instLENat, instMulNat, instOfNatNat, instSubNat
QrfNorm1.wick_exponent_identity: Eq, HMul.hMul, HSub.hSub, Int, Int.instMul, Int.instSub, OfNat.ofNat, instHMul, instHSub, instOfNat
QrfNorm1.wick_subcritical_iff: And, Eq, HMul.hMul, HSub.hSub, Iff, LE.le, LT.lt, Nat, OfNat.ofNat, instHMul, instHSub, instLENat, instLTNat, instMulNat, instOfNatNat, instSubNat
QrfNorm1.wick_supercritical_iff: And, Eq, HMul.hMul, HSub.hSub, Iff, LE.le, LT.lt, Nat, Not, OfNat.ofNat, Or, instHMul, instHSub, instLENat, instLTNat, instMulNat, instOfNatNat, instSubNat
```
Of these, the ones that aren't from Lean's own library, so that what they mean is up to the project or to another library:
```
QrfNorm1.alpha_integrability_bound: none
QrfNorm1.alpha_integrability_eq_iff: none
QrfNorm1.cauchy_schwarz_2d: QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toLE, QrfNorm1.OrderedCommRing.toMul
QrfNorm1.dim_1p1_always_subcritical: none
QrfNorm1.ex5c_char_poly: QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub
QrfNorm1.kaiserDenom_closed_form: QrfNorm1.fact, QrfNorm1.kaiserDenom
QrfNorm1.kaiserDenom_values: QrfNorm1.kaiserDenom
QrfNorm1.kallen_diff_identity: QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1, QrfNorm1.kallen
QrfNorm1.kallen_monotone_in_mu_sq: QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toLE, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1, QrfNorm1.kallen
QrfNorm1.lsk_factor_identity: QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1
QrfNorm1.phase_N2_char_poly: QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1
QrfNorm1.phase_N2_necessary: QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1
QrfNorm1.tonelli_floor_step: QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toLE, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing_1
QrfNorm1.vertical_slice_bound: QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toLE, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing
QrfNorm1.vertical_slice_eq_iff: QrfNorm1.OrderedCommRing, QrfNorm1.OrderedCommRing.toAdd, QrfNorm1.OrderedCommRing.toLE, QrfNorm1.OrderedCommRing.toMul, QrfNorm1.OrderedCommRing.toSub, QrfNorm1.instOfNatOfNatNatOfOrderedCommRing
QrfNorm1.wick_critical_iff: none
QrfNorm1.wick_exponent_identity: none
QrfNorm1.wick_subcritical_iff: none
QrfNorm1.wick_supercritical_iff: none
```
