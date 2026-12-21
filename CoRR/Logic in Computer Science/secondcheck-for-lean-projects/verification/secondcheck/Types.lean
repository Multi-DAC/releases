/- Types.lean: does Lean's kernel take what a statement says, and all that stands under it?

AnTT's translator reads the compiled files and takes two things from them without a check. First the rules by which Lean computes with a type: the kernel makes
them when the type is declared, and the file stores them. With the two rules of a recursor swapped in a compiled file, `match T.b with | .a => 1 | .b => 2` was 1 to it, and
it passed a false statement about it. Second, that the statement makes sense at all. It writes `fun x : A => f x` as `f` and works out `(fun h => n) p` to `n` before anything is
checked, so it passed "some x in Empty is `true`", since without the Empty that is a fact about Bool.

So this starts from an empty environment and declares again what stands in the statements and under them, in order: types, whose constructors and recursors have to come out as they are stored;
definitions with their bodies, theorems with their proofs, and axioms. Of the theorems that were asked for it takes only the statements, since their proofs are for AnTT to judge. A theorem under a statement
isn't: in `(⟨5, h⟩ : Fin 3).val = 5` the translator drops h, and AnTT never sees that nothing proves it. An expression in a compiled file carries its hash, whether there is a universe variable in it, and so on, and a
number can be stored in two ways. Lean's kernel takes these on trust, so each expression is built anew first, from its letters and digits. What isn't stored as Lean makes it is refused.

And what did only AnTT's reader see? Two modules may each have a theorem of one name, with different proofs. Lean takes the last and AnTT's reader the first, so a proof that
nanoda passes by its known fault and one that passed AnTT by a fault of its own stood under one name, and each was said to have accepted the theorem. Honest projects have such theorems too (some twenty of Mathlib's, which Lean made itself).
So Lean's kernel checks each copy that differs from the last one, and each declaration that AnTT's reader wrote down and the export doesn't have.

`lean --run Types.lean MODULE... NAMES` gets the names as JSON, each as a list of its parts, and prints one line of JSON. -/
import Lean
open Lean

-- Lean's compiler takes `| .bvar i => .bvar i` for "the same one", with its hash and all. It doesn't look into these
@[noinline] def bvar (i : Nat) : Expr := .bvar i
@[noinline] def lit (l : Literal) : Expr := .lit l
@[noinline] def zero (_ : Unit) : Level := .zero
unsafe def place' (e : Expr) : USize := ptrAddrUnsafe e
/-- Where it lies in memory. -/
@[implemented_by place'] opaque place (e : Expr) : USize
unsafe def spot' {α : Type} (a : α) : USize := ptrAddrUnsafe a
/-- The same, for a universe or a name. -/
@[implemented_by spot'] opaque spot {α : Type} (a : α) : USize
structure Anew where
  /-- What has been built already, by the place of the old one. Not by `==`: that calls two equal that differ in what the file says of them, and then the second would pass unseen behind the first.
  The old one is kept beside the new one, so that nothing else can come to lie in its place. -/
  done : Std.HashMap USize (Expr × Expr) := {}
  /-- The same for universes and names. A file can hold a universe of a few hundred bytes that is a million long when written out, since its parts are shared. -/
  levels : Std.HashMap USize (Level × Level) := {}
  names : Std.HashMap USize (Name × Name) := {}
  needs : NameSet := {}
  odd : Bool := false
/-- What is built anew from what the file shows, and whether the file has it as Lean makes it. -/
abbrev Again := StateM Anew
def unlessSame (same : Bool) : Again Unit := unless same do modify ({ · with odd := true })
/-- The number that its digits say. Lean has one form for small numbers and one for big ones. A file can hold a 3 in the big form: it prints as 3, and to Lean's kernel it is more than 6. -/
def number (n : Nat) : Again Nat := do
  let m := (toString n).foldl (fun k c => k * 10 + (c.toNat - 48)) 0
  unlessSame (m == n); return m
/-- The word that its letters say. A file can hold one with bytes that are no letter. -/
def word (s : String) : Again String := do
  let w := String.ofList s.toList
  unlessSame (w == s); return w
partial def named (n : Name) : Again Name := do
  if let some (_, r) := (← get).names[spot n]? then return r
  let r ← match n with | .str p s => do pure (.str (← named p) (← word s)) | .num p i => do pure (.num (← named p) (← number i)) | .anonymous => pure .anonymous
  unlessSame (r.hash == n.hash)
  modify fun s => { s with names := s.names.insert (spot n) (n, r) }; return r
partial def level (l : Level) : Again Level := do
  if let some (_, r) := (← get).levels[spot l]? then return r
  let r ← match l with
    | .succ l => do pure (.succ (← level l)) | .max l m => do pure (.max (← level l) (← level m)) | .imax l m => do pure (.imax (← level l) (← level m))
    | .param n => do pure (.param (← named n)) | .zero => pure (zero ())
    | .mvar _ => do unlessSame false; pure l  -- a blank that Lean fills in while it reads a proof. A finished one has none
  unlessSame (r.data == l.data)
  modify fun s => { s with levels := s.levels.insert (spot l) (l, r) }; return r

unsafe def kind' (i : BinderInfo) : UInt8 := unsafeCast i
/-- The number that stands for "explicit", "implicit" and so on. Lean has 0 to 3. -/
@[implemented_by kind'] opaque kind (i : BinderInfo) : UInt8
unsafe def mark' (b : Bool) : UInt8 := unsafeCast b
/-- The number that stands for yes or no. Lean has 0 and 1. -/
@[implemented_by mark'] opaque mark (b : Bool) : UInt8
unsafe def safety' (s : DefinitionSafety) : UInt8 := unsafeCast s
/-- The number that stands for "unsafe", "safe" and "partial". Lean has 0 to 2. -/
@[implemented_by safety'] opaque safety (s : DefinitionSafety) : UInt8
/-- Whether it is marked safe and total, going by the numbers that say so. -/
def safe : ConstantInfo → Bool
  | .defnInfo v => safety v.safety == 1 | .opaqueInfo v => mark v.isUnsafe == 0 | .axiomInfo v => mark v.isUnsafe == 0
  | .inductInfo v => mark v.isUnsafe == 0 | .ctorInfo v => mark v.isUnsafe == 0 | .recInfo v => mark v.isUnsafe == 0
  | .thmInfo _ | .quotInfo _ => true
inductive Hint | opaque | abbrev | regular (h : UInt32) | other
unsafe def hinted' (h : ReducibilityHints) : Bool :=
  if isScalarObj h then (unsafeCast h : Nat) < 2 else match (unsafeCast h : Hint) with | .regular _ => true | _ => false
/-- Whether the hint of a definition, which says when to unfold it, is one that Lean makes: "never" or "always" as the small numbers 0 and 1, or else "at this height" as a thing of its own,
numbered 2. A file can hold a 3, or a 2 that is a small number, and Lean's kernel reads a height out of that from where there is none. Whether such a thing has room for the height, this can't see. -/
@[implemented_by hinted'] opaque hinted (h : ReducibilityHints) : Bool
def hint (h : ReducibilityHints) : Again ReducibilityHints := do
  unlessSame (hinted h); return match h with | .opaque => .opaque | .abbrev => .abbrev | .regular k => .regular k
/-- The others that a theorem or a definition was made along with, which no kernel looks at. -/
def along : ConstantInfo → List Name
  | .thmInfo v => v.all | .defnInfo v => v.all | .opaqueInfo v => v.all | _ => []

/-- The same expression built anew, and the names it needs: its constants, and what stands behind its numbers, its strings and its projections. `data` is what the file says of it: its hash, whether there is a universe variable in it, and so on. -/
partial def afresh (e : Expr) : Again Expr := do
  if let some (_, r) := (← get).done[place e]? then return r
  let need (n : Name) : Again Unit := modify fun s => { s with needs := s.needs.insert n }
  let r ← match e with
    | .sort l => do pure (.sort (← level l))
    | .const n ls => do let n ← named n; need n; pure (.const n (← ls.mapM level))
    | .app f a => do pure (.app (← afresh f) (← afresh a))
    | .lam n t b i => do unlessSame (kind i < 4); pure (.lam (← named n) (← afresh t) (← afresh b) i)
    | .forallE n t b i => do unlessSame (kind i < 4); pure (.forallE (← named n) (← afresh t) (← afresh b) i)
    | .letE n t v b d => do unlessSame (mark d < 2); pure (.letE (← named n) (← afresh t) (← afresh v) (← afresh b) d)
    | .proj s i b => do let s ← named s; need s; pure (.proj s (← number i) (← afresh b))
    | .bvar i => do pure (bvar (← number i))
    | .fvar _ | .mvar _ => do unlessSame false; pure e
    | .mdata d b => do pure (.mdata d (← afresh b))  -- d is a note to Lean's own programs. No kernel looks at it, and neither the export nor what AnTT's reader writes has it
    | .lit (.natVal n) => do need ``Nat; pure (lit (.natVal (← number n)))
    | .lit (.strVal s) => do for n in [``Nat, ``Char, ``List, ``String, ``Char.ofNat, ``String.ofList] do need n
                             pure (lit (.strVal (← word s)))
  unlessSame (r.data == e.data)
  modify fun s => { s with done := s.done.insert (place e) (e, r) }
  return r
/-- All of a constant that AnTT's translator can read and that isn't a proof or a body. -/
def outline (c : ConstantInfo) : Again Unit := do
  let names (ns : List Name) := ns.forM fun n => discard (named n)
  let numbers (ns : List Nat) := ns.forM fun n => discard (number n)
  names (c.name :: c.levelParams ++ along c); discard (afresh c.type)
  match c with
  | .inductInfo v => names (v.all ++ v.ctors); numbers [v.numParams, v.numIndices, v.numNested]
  | .ctorInfo v => names [v.induct]; numbers [v.cidx, v.numParams, v.numFields]
  | .recInfo v => names v.all; numbers [v.numParams, v.numIndices, v.numMotives, v.numMinors]
                  for r in v.rules do names [r.ctor]; numbers [r.nfields]; discard (afresh r.rhs)
  | _ => pure ()
unsafe def badWord' (_ : Unit) : String := String.ofByteArray ⟨#[120, 0xff]⟩ lcProof
/-- x, and a byte that is no letter. -/
@[implemented_by badWord'] def badWord (_ : Unit) : String := ""
inductive Exp | bvar | fvar | mvar | sort (l : Level) (data : UInt64)
unsafe def hidden' (_ : Unit) : Expr := unsafeCast (Exp.sort (.param `u) ((unsafeCast (Expr.sort (.param `u)).data : UInt64) &&& ~~~((1 : UInt64) <<< 43)))
/-- Sort u, and beside it that there is no universe variable in it. -/
@[implemented_by hidden'] def hidden (_ : Unit) : Expr := .sort (.param `u)
def rebuilt {α : Type} (x : Again α) : Except String (α × NameSet) :=
  let (r, s) := x.run {}; if s.odd then .error "something in it is stored in a form that Lean never makes" else .ok (r, s.needs)

def same : ConstantInfo → ConstantInfo → Bool
  | .inductInfo a, .inductInfo b => a == b
  | .ctorInfo a, .ctorInfo b => a == b
  | .recInfo a, .recInfo b => a == b
  | _, _ => false

def why : Kernel.Exception → String
  | .unknownConstant _ n => s!"Lean's kernel refuses it: it needs {n} first"
  | .appTypeMismatch .. => "Lean's kernel refuses it: something in it is applied to what it doesn't take"
  | .declTypeMismatch .. => "Lean's kernel refuses it: it doesn't have the type that it says"
  | _ => "Lean's kernel refuses it"

structure Made where
  env : Kernel.Environment
  seen : NameSet := {}
/-- What went wrong: where, what, and whether it is a type that comes out otherwise than it is stored. -/
abbrev Vouch := StateT Made (Except (Name × String × Bool))

def declare (n : Name) (d : Declaration) : Vouch Unit := do
  match (← get).env.addDeclCore 0 0 d none with
  | .ok env => modify ({ · with env })
  | .error e => throw (n, why e, false)

/-- The names of all that Lean's kernel makes of the declaration of these types. -/
def parts (env : Kernel.Environment) (all : List Name) : List Name := all.flatMap fun n => match env.find? n with
  | some (.inductInfo w) => [n, n.str "rec"] ++ w.ctors ++ if some n == all.head? then (List.range w.numNested).map fun k => n.str s!"rec_{k + 1}" else []
  | _ => [n]

/-- Declares the constant `n` again, after all that it needs, and those in `asked` without their proofs. A circle comes out as a name that isn't there yet. -/
partial def vouch (stored : Name → Option ConstantInfo) (asked : Name → Bool) (n : Name) : Vouch Unit := do
  if (← get).seen.contains n then return
  let some c := stored n | throw (n, "it isn't in the compiled files", true)
  unless c.name == n do throw (n, "it is stored under another name", true)
  unless safe c do throw (n, "it is marked unsafe or partial", false)
  let made {α : Type} (x : Again α) (m : Name := n) : Vouch (α × NameSet) := match rebuilt x with | .ok r => pure r | .error e => throw (m, e, false)
  let names (ns : List Name) : Vouch (List Name) := return (← made (ns.mapM named)).1
  let levelParams := (← names (c.name :: c.levelParams)).tail; discard (names (along c))
  modify fun s => { s with seen := s.seen.insert n }
  let anew (es : List Expr) (own : List Name := []) : Vouch (List Expr) := do
    let (es, needs) ← made (es.mapM afresh)
    for m in needs do unless own.contains m do vouch stored asked m
    return es
  let fits (ns : List Name) (is : ConstantInfo → ConstantInfo → Bool) : Vouch Unit := do
    for m in ns do
      let some c := (← get).env.find? m | throw (m, "Lean's kernel makes nothing of this name", true)
      let some d := (stored m).filter (is c) | throw (m, "it differs", true)
      discard (made (outline d) m)
  match c with
  | .thmInfo v =>
    if asked n then
      let [t] ← anew [v.type] | return
      let env := (← get).env
      declare n (.defnDecl { name := n, levelParams, type := .sort .zero, value := t, hints := .opaque, safety := .safe })  -- is it a proposition?
      modify ({ · with env }); declare n (.axiomDecl { name := n, levelParams, type := t, isUnsafe := false })
    else
      let [t, e] ← anew [v.type, v.value] | return
      declare n (.thmDecl { name := n, levelParams, type := t, value := e })
  | .axiomInfo v =>
    let [t] ← anew [v.type] | return
    declare n (.axiomDecl { name := n, levelParams, type := t, isUnsafe := false })
  | .defnInfo v =>
    let [t, e] ← anew [v.type, v.value] | return
    declare n (.defnDecl { name := n, levelParams, type := t, value := e, hints := (← made (hint v.hints)).1, safety := .safe })
  | .opaqueInfo v =>
    let [t, e] ← anew [v.type, v.value] | return
    declare n (.opaqueDecl { name := n, levelParams, type := t, value := e, isUnsafe := false, all := [n] })
  | .quotInfo _ =>
    vouch stored asked ``Eq
    if ((← get).env.find? ``Quot).isNone then declare n .quotDecl
    fits [n] fun | .quotInfo a, .quotInfo b => a == b | _, _ => false
  | .ctorInfo v => for m in ← names [v.induct] do vouch stored asked m
                   fits [n] same
  | .recInfo v => for m in ← names (v.all.take 1) do vouch stored asked m
                  fits [n] same
  | .inductInfo v =>
    let all ← names v.all
    if all.head? != some n && all.contains n then vouch stored asked all.head!
    else
      let of (m : Name) : Vouch ConstantInfo := match stored m with | some c => pure c | none => throw (m, "it isn't in the compiled files", true)
      let types ← all.mapM fun m => do match ← of m with | .inductInfo w => pure w | _ => throw (m, "it isn't a type", true)
      let own := types.flatMap fun w => w.name :: w.ctors
      let ctors ← types.mapM fun w => w.ctors.mapM fun m => do pure (m, (← of m).type)
      let es ← anew (types.map (·.type) ++ ctors.flatten.map (·.2)) own
      let new := (types.map (·.name) ++ ctors.flatten.map (·.1)).zip es
      let get (m : Name) := ((new.find? (·.1 == m)).map (·.2)).getD (.bvar 0)
      declare n (.inductDecl levelParams (← made (number v.numParams)).1 (types.map fun w => { name := w.name, type := get w.name, ctors := w.ctors.map fun m => { name := m, type := get m } }) false)
    fits (parts (← MonadState.get).env all) same; fits [n] same

/-- Each way to spoil a type that this has to notice. -/
def spoilt : ConstantInfo → List ConstantInfo
  | .recInfo v => .recInfo { v with k := !v.k } :: match v.rules with
    | r :: s :: more => [.recInfo { v with rules := { r with rhs := s.rhs } :: { s with rhs := r.rhs } :: more }]
    | _ => []
  | .inductInfo v => [.inductInfo { v with isRec := !v.isRec }, .inductInfo { v with isReflexive := !v.isReflexive }, .inductInfo { v with numNested := v.numNested + 1 }]
  | .ctorInfo v => [.ctorInfo { v with numFields := v.numFields + 1 }]
  | _ => []

def equal : ConstantInfo → ConstantInfo → Bool
  | .thmInfo a, .thmInfo b => a == b
  | .defnInfo a, .defnInfo b => a == b
  | .opaqueInfo a, .opaqueInfo b => a == b
  | .axiomInfo a, .axiomInfo b => a == b
  | .quotInfo a, .quotInfo b => a == b
  | a, b => same a b
/-- Whether AnTT's reader can write the name so that it looks like another: it puts « » round some parts and looks for none inside, and it cuts numbers off. -/
def blurred : Name → Bool
  | .str p s => s.any (fun x => x == '«' || x == '»') || blurred p
  | .num p i => i ≥ 1 <<< 62 || blurred p
  | .anonymous => false
/-- A name in a module that AnTT's reader can't tell from another, or that isn't stored as Lean makes it, or under which the module stores something with another name; and what is wrong with it.
Lean goes by the module's list of names, and AnTT's reader by the names of what is stored. -/
def unclear (d : ModuleData) : Option (Name × String) := Id.run do
  let all := d.constNames ++ d.constants.map (·.name)
  if (rebuilt (all.forM fun n => discard (named n))) matches .error _ then
    if let some n := all.find? fun n => (rebuilt (named n)) matches .error _ then return some (((named n).run {}).1, "is stored in a form that Lean never makes")
  let listed := "stands in the module's list of names, and what the module stores there has another name, or none. Lean goes by the list and AnTT's reader by what is stored"
  for i in [0:max d.constNames.size d.constants.size] do
    let some n := d.constNames[i]? | return some (d.constants[i]!.name, listed)
    unless d.constants[i]?.any (·.name == n) do return some (n, listed)
    if blurred n then return some (n, "has « or » inside a part, or too large a number, and AnTT's reader can't tell such a name from another")
  return none
/-- Those that aren't what Lean has under their names. -/
def others (env : Kernel.Environment) (cs : Array ConstantInfo) : Array ConstantInfo := cs.filter fun c => !(env.find? c.name).any (equal c)
/-- The names that more than one module has. `equal` doesn't look at the form in which a thing is stored. -/
def shared (ds : Array ModuleData) : Std.HashSet Name := Id.run do
  let mut seen : Std.HashSet Name := {}; let mut twice := {}
  for d in ds do for c in d.constants do
    if seen.contains c.name then twice := twice.insert c.name else seen := seen.insert c.name
  return twice
def proof : ConstantInfo → Again Unit
  | .thmInfo v => discard (afresh v.value) | .defnInfo v => discard (afresh v.value) | .opaqueInfo v => discard (afresh v.value) | _ => pure ()
/-- A name that the module doesn't have. It can have some that look like this program's own. -/
partial def free (env : Kernel.Environment) (n : String := "_secondcheck_again") : Name := if (env.find? (.mkSimple n)).isSome then free env (n ++ "'") else .mkSimple n

/-- Lean's three axioms, and what they say. -/
def three : List (Name × Expr) :=
  let u := Level.param `u; let prop := Expr.sort .zero; let all (t b : Expr) := Expr.forallE `x t b .default; let v (i : Nat) := Expr.bvar i
  let quot := mkApp2 (mkConst ``Quot [u]) (v 4) (v 3); let mk (i : Nat) := mkApp3 (mkConst ``Quot.mk [u]) (v 4) (v 3) (v i)
  [(``propext, all prop (all prop (all (mkApp2 (mkConst ``Iff) (v 1) (v 0)) (mkApp3 (mkConst ``Eq [1]) prop (v 2) (v 1))))),
   (``Classical.choice, all (.sort u) (all (mkApp (mkConst ``Nonempty [u]) (v 0)) (v 1))),
   (``Quot.sound, all (.sort u) (all (all (v 0) (all (v 1) prop)) (all (v 1) (all (v 2) (all (mkApp2 (v 2) (v 1) (v 0)) (mkApp3 (mkConst ``Eq [u]) quot (mk 2) (mk 1)))))))]

/-- Lean's kernel on a theorem or a definition that is declared once more under a new name, for what only AnTT's reader saw: what it has against that, or nothing. All that this one needs is
declared before it as `vouch` does it, so nothing goes by the file's word. Of a theorem that it needs only the statement counts here. Each of those is judged on its own: it is in the export, or it is another one of these. -/
def objection (stored : Name → Option ConstantInfo) (new : Name) (made : Made) (c : ConstantInfo) : Except String Made := do
  let first (needs : NameSet) : Except String Made := do
    if needs.contains c.name then throw "it stands on itself"
    match (do for m in needs do vouch stored (fun _ => true) m : Vouch Unit).run made with | .ok ((), m) => pure m | .error (m, e, _) => throw s!"{m}: {e}"
  let takes (us : List Name) (type value : Expr) (hints : ReducibilityHints) (d : List Name → Expr → Expr → ReducibilityHints → Declaration) : Except String Made := do
    let ((us, t, e, h), needs) ← rebuilt do discard ((along c).mapM named); pure (← us.mapM named, ← afresh type, ← afresh value, ← hint hints)
    let made ← first needs
    match made.env.addDeclCore 0 0 (d us t e h) none with | .ok _ => pure made | .error e => throw (why e)
  unless safe c do throw "it is marked unsafe or partial"
  match c with
  | .thmInfo v => takes v.levelParams v.type v.value .opaque fun us t e _ => .thmDecl { name := new, levelParams := us, type := t, value := e }
  | .defnInfo v => takes v.levelParams v.type v.value v.hints fun us t e h => .defnDecl { name := new, levelParams := us, type := t, value := e, hints := h, safety := .safe }
  | .opaqueInfo v => takes v.levelParams v.type v.value .opaque fun us t e _ => .opaqueDecl { name := new, levelParams := us, type := t, value := e, isUnsafe := false, all := [new] }
  | .axiomInfo v =>
    let some (_, says) := three.find? (·.1 == v.name) | throw "it is an axiom"
    let ((us, t), needs) ← rebuilt do pure (← v.levelParams.mapM named, ← afresh v.type)
    unless us.length == (if v.name == ``propext then 0 else 1) && t.instantiateLevelParams us [.param `u] == says do throw "it is an axiom, and it doesn't say what Lean's says"
    first needs
  | _ => throw "it differs"

def main (args : List String) : IO Unit := do
  let some file := args.getLast? | throw <| .userError "lean --run Types.lean MODULE... NAMES"
  let name (j : Json) : Except String Name := do
    (← j.getArr?).foldlM (init := .anonymous) fun n p => match p with | .str s => .ok (.str n s) | p => return .num n (← p.getNat?)
  let given ← IO.FS.readFile file
  let get (key : String) := IO.ofExcept do (← (← (← Json.parse given).getObjVal? key).getArr?).mapM name
  let names ← get "under"; let beside ← get "beside"; let asked ← get "asked"
  initSearchPath (← findSysroot)
  let whole ← importModules (args.dropLast.map fun m => { module := Syntax.decodeNameLit ("`" ++ m) |>.get! : Import }).toArray {}
  let env := whole.toKernelEnv
  let empty : Made := { env := (← mkEmptyEnvironment).toKernelEnv }
  let mut made := empty; let mut count := 0; let mut bad := none
  for n in names do if bad.isNone then
    match (vouch env.find? asked.contains n).run made with
    | .ok ((), m) => made := m; count := count + 1
    | .error e => bad := some e
  -- and is a change in a type noticed, in some of Lean's own and in the first three of these?
  let mut missed := #[]; let mut tried : Nat := 0
  let refused (n : Name) (c : ConstantInfo) := !((vouch (fun m => if m == n then some c else env.find? m) (· == n) n).run empty) matches .ok _
  for n in [`Bool, `Bool.true, `Bool.rec, `Acc.rec, `Nat, `Nat.rec] do
    let some c := env.find? n | continue
    for s in spoilt c do
      tried := tried + 1
      unless refused n s do missed := missed.push n
  for n in (names.toList.filter fun n => match env.find? n with | some c => !(spoilt c).isEmpty | none => false).take 3 do
    let some c := env.find? n | continue
    for s in spoilt c do
      tried := tried + 1
      if (made.env.find? n).any (same s) then missed := missed.push n
  -- and a statement that makes no sense? `f` is `fun x => f x` for x in Bool, and for x in Nat that is nothing; and an argument that doesn't fit is wrong even where nobody uses it
  let b := mkConst ``Bool; let bb := Expr.forallE `y b b .default; let prop := Expr.sort .zero; let new := free env
  let eta (a : Expr) := Expr.forallE `f bb (mkApp3 (mkConst ``Eq [1]) bb (.lam `x a (.app (.bvar 1) (.bvar 0)) .default) (.bvar 0)) .default
  let drop (a : Expr) := Expr.app (.lam `h prop (eta b) .default) a
  let thm (t : Expr) : ConstantInfo := .thmInfo { name := new, levelParams := [], type := t, value := prop }
  let defn (e : Expr) : ConstantInfo := .defnInfo { name := new, levelParams := [], type := prop, value := e, hints := .abbrev, safety := .safe }
  for (c, right) in [(thm (eta b), true), (thm (eta (mkConst ``Nat)), false), (thm (drop (eta b)), true), (thm (drop b), false), (thm b, false), (defn (eta b), true), (defn (eta (mkConst ``Nat)), false), (defn (drop b), false)] do
    tried := tried + 1
    if refused new c == right then missed := missed.push new
  -- and a word that Lean never makes? And a Sort u of which the file says something false, right after a right one, where all that stands round it is right?
  tried := tried + 1; if (rebuilt (word (badWord ()))) matches .ok _ then missed := missed.push `badWord
  let after (e : Expr) := rebuilt (afresh (.forallE `a (.sort (.param `u)) (.forallE `b e (.sort (.param `u)) .default) .default))
  tried := tried + 1; if (after (hidden ())) matches .ok _ || !((after (.sort (.param `u))) matches .ok _) then missed := missed.push `hidden
  let hidden := whole.header.moduleData.findSome? unclear
  let copies := whole.header.moduleData.flatMap fun d => others env d.constants
  let mut odd : Option (Name × String × Bool) := none
  for c in copies do if odd.isNone then
    match if c matches .axiomInfo _ then .error "it is an axiom" else objection env.find? new made c with | .ok m => made := m | .error e => odd := some (c.name, e, true)
  let twice := shared whole.header.moduleData
  for d in whole.header.moduleData do for c in d.constants do if odd.isNone && twice.contains c.name then
    if let .error e := rebuilt (do outline c; proof c) then odd := some (c.name, e, true)
  for n in beside do if odd.isNone then
    match env.find? n with
    | none => odd := some (n, "it isn't there", false)
    | some c =>
      if c matches .inductInfo _ | .ctorInfo _ | .recInfo _ | .quotInfo _ then
        match (vouch env.find? (fun _ => true) n).run made with
        | .ok ((), m) => made := m
        | .error (m, e, _) => odd := some (n, s!"{m}: {e}", false)
      else match objection env.find? new made c with | .ok m => made := m | .error e => odd := some (n, e, false)
  -- is a theorem with another one's proof noticed, and the right one taken?
  let some (.thmInfo a) := env.find? ``Nat.add_comm | throw <| .userError "Nat.add_comm isn't there"
  let some (.thmInfo b) := env.find? ``Nat.mul_comm | throw <| .userError "Nat.mul_comm isn't there"
  let wrong := .thmInfo { a with value := b.value }
  let takes (c : ConstantInfo) := (objection env.find? new empty c) matches .ok _
  tried := tried + 2; unless (others env #[.thmInfo a, wrong]).size == 1 && !takes wrong && takes (.thmInfo a) do missed := missed.push a.name
  -- and an axiom that says something else than Lean's of that name?
  for (n, _) in three do
    let some (.axiomInfo a) := env.find? n | throw <| .userError s!"{n} isn't there"
    tried := tried + 3; unless takes (.axiomInfo a) && !takes (.axiomInfo { a with type := .sort .zero }) && !takes (.axiomInfo { a with levelParams := a.levelParams ++ [`v] }) do missed := missed.push n
  let text (n : Name) := Json.str (n.toString (escape := false))
  IO.println <| Json.compress <| .mkObj [("under", toJson count), ("tried", toJson tried), ("missed", .arr (missed.map text)), ("copies", toJson copies.size), ("beside", toJson beside.size),
    ("odd", match odd with | none => .null | some (n, e, two) => .arr #[text n, .str e, toJson two]),
    ("hidden", match hidden with | none => .null | some (n, e) => .arr #[text n, .str e]),
    ("bad", match bad with | none => .null | some (n, e, type) => .arr #[text n, .str e, toJson type])]
