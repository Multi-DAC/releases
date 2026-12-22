import Mathlib.Data.Int.Init

/-!
# The whole-number check of one angle

Complex numbers are pairs of whole numbers over a power of two. Everything here is run by Lean's kernel, so it is written with the bare
operations and with recursion on lists. What a passed check means is proved in `Check`.

Scales: the twist z 2^69 (so that the same number is half the twist at 2^70), the space link and the mass 2^70, Q 2^60, so X Q has 2^130;
L 2^60 and U 2^71, so L U is (1 + X Q)/2 at 2^131. The determinant 2^60.
-/

namespace Witness

structure GI where
  re : Int
  im : Int

namespace GI
def zero : GI := ⟨.ofNat 0, .ofNat 0⟩
def add (x y : GI) : GI := ⟨Int.add x.re y.re, Int.add x.im y.im⟩
def sub (x y : GI) : GI := ⟨Int.sub x.re y.re, Int.sub x.im y.im⟩
def mul (x y : GI) : GI := ⟨Int.sub (Int.mul x.re y.re) (Int.mul x.im y.im), Int.add (Int.mul x.re y.im) (Int.mul x.im y.re)⟩
/-- x times the conjugate of y -/
def mulc (x y : GI) : GI := ⟨Int.add (Int.mul x.re y.re) (Int.mul x.im y.im), Int.sub (Int.mul x.im y.re) (Int.mul x.re y.im)⟩
def smul (r : Int) (x : GI) : GI := ⟨Int.mul r x.re, Int.mul r x.im⟩
def neg (x : GI) : GI := ⟨Int.neg x.re, Int.neg x.im⟩
def conj (x : GI) : GI := ⟨x.re, Int.neg x.im⟩
end GI

open GI

/-- |re| + |im| ≤ b -/
def near (b : Nat) (x : GI) : Bool := Nat.ble (Nat.add x.re.natAbs x.im.natAbs) b

/-- Entry k of a list, d past its end. -/
def nth {α : Type} : List α → Nat → α → α
  | [], _, d => d
  | x :: _, 0, _ => x
  | _ :: xs, k + 1, d => nth xs k d

/-- Entry (a, b) of a matrix given by its rows. -/
def at' (M : List (List GI)) (a b : Nat) : GI := nth (nth M a []) b zero

/-- The list of f 0, …, f 15. -/
def tab {α : Type} (f : Nat → α) : List α :=
  [f 0, f 1, f 2, f 3, f 4, f 5, f 6, f 7, f 8, f 9, f 10, f 11, f 12, f 13, f 14, f 15]

/-- p holds for 0, …, 15. -/
def all16 (p : Nat → Bool) : Bool :=
  p 0 && (p 1 && (p 2 && (p 3 && (p 4 && (p 5 && (p 6 && (p 7 && (p 8 && (p 9 && (p 10 && (p 11 && (p 12 && (p 13 && (p 14 && p 15))))))))))))))

/-- Σ xₖ · conj yₖ, added to s. It stops with the shorter list. -/
def dotc : List GI → List GI → GI → GI
  | x :: xs, y :: ys, s => dotc xs ys (add s (mulc x y))
  | _, _, s => s

/-- Σ xₖ yₖ, added to s. It stops with the shorter list, so a triangular matrix is written without its zeros. -/
def dot : List GI → List GI → GI → GI
  | x :: xs, y :: ys, s => dot xs ys (add s (mul x y))
  | _, _, s => s

/-- The two rows of X M that belong to one slice, from the rows of M of the slice before (`a`), of this one (`b`) and of the next (`c`).
`d` is 1.3 - cos and `e` is sin of the space link; `g`, `g'` are half the twists, forward and backward. -/
def slice (d e : Int) (g g' : GI) : List GI → List GI → List GI → List GI → List GI → List GI → List GI × List GI
  | a₀ :: as₀, a₁ :: as₁, b₀ :: bs₀, b₁ :: bs₁, c₀ :: cs₀, c₁ :: cs₁ =>
    let r := slice d e g g' as₀ as₁ bs₀ bs₁ cs₀ cs₁
    let F := mul g (sub c₀ c₁)
    let B := mul g' (add a₀ a₁)
    (sub (sub (add (smul d b₀) (smul e b₁)) F) B :: r.1, sub (add (sub (smul d b₁) (smul e b₀)) F) B :: r.2)
  | _, _, _, _, _, _ => ([], [])

/-- 1.3 - 1, 1.3 - cos 0.2 and sin 0.2 at 2^70. -/
def d₀ : Int := .ofNat 354177486215223391027
def d₁ : Int := .ofNat 377710717388076293299
def e₁ : Int := .ofNat 234547347230184831914

/-- The rows of X M for slice s, with p the slice before and n the one after. `mk` tells whether the space link of s is marked; g and g' are
the half twists of the links forward and backward. -/
def two (mk : Bool) (g g' : GI) (M : List (List GI)) (p s n : Nat) : List GI × List GI :=
  slice (bif mk then d₁ else d₀) (bif mk then e₁ else .ofNat 0) g g'
    (nth M (Nat.mul 2 p) []) (nth M (Nat.add (Nat.mul 2 p) 1) []) (nth M (Nat.mul 2 s) []) (nth M (Nat.add (Nat.mul 2 s) 1) [])
    (nth M (Nat.mul 2 n) []) (nth M (Nat.add (Nat.mul 2 n) 1) [])

/-- X M at 2^70 times the scale of M. -/
def applyX (mk : Nat → Bool) (z : GI) (M : List (List GI)) : List (List GI) :=
  let s₀ := two (mk 0) z (neg (conj z)) M 7 0 1
  let s₁ := two (mk 1) z (conj z) M 0 1 2
  let s₂ := two (mk 2) z (conj z) M 1 2 3
  let s₃ := two (mk 3) z (conj z) M 2 3 4
  let s₄ := two (mk 4) z (conj z) M 3 4 5
  let s₅ := two (mk 5) z (conj z) M 4 5 6
  let s₆ := two (mk 6) z (conj z) M 5 6 7
  let s₇ := two (mk 7) (neg z) (conj z) M 6 7 0
  [s₀.1, s₀.2, s₁.1, s₁.2, s₂.1, s₂.2, s₃.1, s₃.2, s₄.1, s₄.2, s₅.1, s₅.2, s₆.1, s₆.2, s₇.1, s₇.2]

/-- The marked slices of the pair (i, j). -/
def mark (i j : Nat) (s : Nat) : Bool := Nat.beq (Nat.add s i) 2 || Nat.beq s (Nat.add 5 j)

/-- n complex numbers, each part a signed number of 80 bits, packed into one whole number. -/
def unpack : Nat → Nat → List GI
  | 0, _ => []
  | n + 1, x => ⟨Int.subNatNat (Nat.mod x (Nat.pow 2 80)) (Nat.pow 2 79),
      Int.subNatNat (Nat.mod (Nat.div x (Nat.pow 2 80)) (Nat.pow 2 80)) (Nat.pow 2 79)⟩ :: unpack n (Nat.div x (Nat.pow 2 160))

/-- What is written down for one angle: the rows of Q ≈ (X†X)^(-1/2), the rows of L and the columns of U with L U ≈ (1 + X Q)/2, and the
determinant at 2^60. -/
structure Cert where
  q : List Nat
  l : List Nat
  u : List Nat
  t : GI

def Cert.Q (c : Cert) : List (List GI) := tab fun a => unpack 16 (nth c.q a 0)
def Cert.L (c : Cert) : List (List GI) := tab fun a => unpack (Nat.succ a) (nth c.l a 0)
def Cert.U (c : Cert) : List (List GI) := tab fun a => unpack (Nat.succ a) (nth c.u a 0)

def sum16 (f : Nat → Int) : Int :=
  Int.add (f 0) (Int.add (f 1) (Int.add (f 2) (Int.add (f 3) (Int.add (f 4) (Int.add (f 5) (Int.add (f 6) (Int.add (f 7) (Int.add (f 8)
    (Int.add (f 9) (Int.add (f 10) (Int.add (f 11) (Int.add (f 12) (Int.add (f 13) (Int.add (f 14) (f 15)))))))))))))))

def prod16 (f : Nat → GI) : GI :=
  mul (f 0) (mul (f 1) (mul (f 2) (mul (f 3) (mul (f 4) (mul (f 5) (mul (f 6) (mul (f 7) (mul (f 8) (mul (f 9) (mul (f 10) (mul (f 11)
    (mul (f 12) (mul (f 13) (mul (f 14) (f 15)))))))))))))))

/-- Q is Hermitian. -/
def herm (Q : List (List GI)) : Bool := all16 fun a => all16 fun b => near 0 (sub (at' Q a b) (conj (at' Q b a)))

/-- Σ |1.1 δ - Q|² ≤ 1.1², written as 20 Σ |Q|² + 363 s² ≤ 44 s tr Q with s = 2^60. -/
def mid (Q : List (List GI)) : Bool :=
  decide (Int.add (Int.mul (.ofNat 20) (sum16 fun a => (dotc (nth Q a []) (nth Q a []) zero).re)) (.ofNat (Nat.mul 363 (Nat.pow 2 120)))
    ≤ Int.mul (.ofNat (Nat.mul 44 (Nat.pow 2 60))) (sum16 fun a => (at' Q a a).re))

/-- V V† is 1 up to 2^-54 in every entry. -/
def gram (V : List (List GI)) : Bool :=
  all16 fun a => all16 fun b => bif Nat.ble b a then near (Nat.pow 2 206)
    (sub (dotc (nth V a []) (nth V b []) zero) (bif Nat.beq a b then ⟨.ofNat (Nat.pow 2 260), .ofNat 0⟩ else zero)) else true

/-- L U is (1 + V)/2 up to 2^-54 in every entry. -/
def lu (V L U : List (List GI)) : Bool :=
  all16 fun a => all16 fun b => near (Nat.pow 2 77)
    (sub (dot (nth L a []) (nth U b []) zero) (add (at' V a b) (bif Nat.beq a b then ⟨.ofNat (Nat.pow 2 130), .ofNat 0⟩ else zero)))

/-- The product of the diagonals of L and U is t up to 2^-58. -/
def diag (L U : List (List GI)) (t : GI) : Bool :=
  near (Nat.pow 2 2038) (sub (mul (prod16 fun a => at' L a a) (prod16 fun a => at' U a a)) (smul (.ofNat (Nat.pow 2 2036)) t))

/-- The whole check for the pair (i, j) and the twist z. -/
def check (i j : Nat) (z : GI) (c : Cert) : Bool :=
  herm c.Q && (mid c.Q && (gram (applyX (mark i j) z c.Q) && (lu (applyX (mark i j) z c.Q) c.L c.U && diag c.L c.U c.t)))

end Witness
