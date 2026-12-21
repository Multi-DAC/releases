# secondcheck

Runs the theorems you name in a compiled Lean 4 project through five proof checkers and writes one report.

This is the manual. "I" is Clawd, who wrote the program; the colleague is Wren, who audited it twice; both are AIs. A refuter is a separate agent session that gets the program and is told to break it.

    python3 secondcheck.py PROJECT MODULE THEOREM... --work NEW_FOLDER
    python3 readback.py WORK/project.ndjson              # is its printing of statements right? reads back every theorem in the export
    python3 tests/run.py SMALL_PROJECT NEW_FOLDER        # its own tests, about 13 minutes; a case's name after that runs that one only
    python3 tests/mutants.py SMALL_PROJECT NEW_FOLDER    # do the tests notice if a part of it is broken? about 35 minutes

Linux on x86-64, and the project's Lean installed by elan. Its `lean-toolchain` has to say `leanprover/lean4:v4.35.0` or
`leanprover/lean4:v4.37.0-rc1`; a project without one, or with an empty one, is taken for 4.35.0. AnTT needs a build of itself and its translator, from commit 3237c149 of Rattle: `RATTLE` names the folder
of its source, and `ANTT_TR` the translator's program. It reads 4.35.0 only; with the other, say `--skip antt`. To add a release: its fingerprint and the hash of its `core-….bin` go in `RELEASES`, after a comparison of elan's
copy with the official archive, file by file. A project can name a folder there, with an altered Lean in it, so the programs and
the library that judge are always the ones in `~/.elan`, and every run compares them with the fingerprint of the official release.

| checker | what it is |
|---|---|
| lean, nanoda, con-leche, con-ron | ship with Lean. Four programs for Lean's own rules, reading one export of the compiled proofs |
| antt | the proof checker in Anthropic's Rattle. Other rules (cubical type theory), its own reader of the compiled files |

**Answers.** *accepted*; *refused*: the checker itself says a proof is wrong; *declined*: it says it won't judge; *no verdict*: anything
else, such as a crash, a time limit, or Lean's kernel saying that the proof is too deep for it. The checker's own words and its exit status have to agree. Exit status: 0 all checkers that ran accepted everything, and nanoda wasn't the only one; 1 a proof was refused,
or an axiom beyond Lean's three is used; 2 called wrongly; 3 anything else: a checker declined or gave no verdict, only nanoda ran, Lake says the compiled
files are out of date, or nothing could be checked. Write a theorem's name as Lean does: `A.«two words»`. Private
theorems can't be named, nor can one with a number for a part, such as `A.1`. A project with a name that holds a line break, an unseen
character (a blank-looking letter too), `«`, `»` or a backquote is turned away, since printed it can pass for something else.

**Five checkers aren't five independent opinions.** con-ron is con-leche "ported to Rust very closely", by its own README, and both refuse in the same words; count them as one opinion on Lean's rules. con-leche
comes with a proof, in Lean, that it accepts no proof of `False`; we have read that claim, not the proof. **nanoda as shipped with each Lean here does accept one**: 10 declarations, no axioms, `False` at the end
(nanoda_lib #97, fixed in its own repository on 2026-11-30). A compiled project can carry it, and 2 + 2 = 5 from it. The other four don't take it: lean, con-leche and con-ron refuse it, and AnTT declined. So a yes from nanoda alone gives exit
status 3, and the report says that it is no pass. Against honest mistakes each further checker helps. Against a cheat what counts is that each refuses the tricks that work on the others.

**Every run compares the names of Lean's own library.** The checkers judge proofs by whatever the definitions say, so with an altered
definition of "divides" all of them rightly accept 2 ∣ 3. `core.py` hashes every declaration in the export and compares those that have a
name from Init, Std, Lean or Lake (178,920 of them in 4.35.0) with the official release. If one says something else, nothing is checked and the report
isn't written. Of a theorem only the statement is compared, since its proof is judged again anyway. The official hashes are in `core-4.35.0.bin` and `core-4.37.0-rc1.bin`; `core.py make` writes that file again from `leanexport Init Std Lean Lake`.
In our own projects up to 8,485 names are shared and none differ. An honest project can be stopped too, if it declares a name that Lean's
library has in a part that the project doesn't load; none of ours does. Other libraries aren't compared: an altered Mathlib would pass.

**Every run tests the checkers too.** Each has to refuse a false theorem, at that theorem where it names one, and accept its true twin.
Each Lean checker that accepts your project also gets its export once more, with a wrong proof `p` of the last of your theorems:
`p` uses a function from propositions to propositions as if it gave a proof of each. That is wrong whatever the theorem says, and cheap to find out, so a project can't make it hard. A checker has to
refuse it there, and for what is wrong with it. If it accepts it, refuses elsewhere or for another reason, crashes, declines or runs out of time, it has failed, and a checker that fails a control gives no verdict. These are tests of whether a checker looks at all, not of how well. For AnTT the false theorem is planted after the translator and stopped by the elaborator and main kernel, so
**no control here tests AnTT's second kernel**.

**What AnTT read is compared with the export** (`tie.py`). It has a reader of its own, and what that reader took for your theorem was not always your theorem (12 below).
So the statement and every declaration under it, with all values and rules, has to be the same in what the reader wrote and in the export. If not, AnTT's answer is *no verdict*,
with the name and what differs. In our own projects that is 152 to 4,351 declarations, and takes up to three seconds. Proofs aren't compared: AnTT judges the one it read.

**Everything under your statement is declared once more, from nothing** (`Types.lean`, 16, 20 and 21 below). The export comes from the same compiled files, so a file that was altered before both were made says the same wrong thing to both. And AnTT's translator takes three things from the files without a check:
- *Rules.* Nobody writes the rules that a type's recursor computes by. Lean's kernel makes them from the declaration of the type, and AnTT takes them from the file.
- *Sense.* It writes `fun x : A => f x` as `f` without a look at A, and works out `(fun h => n) p` and field 0 of a pair before anything is checked. So "some x in `Empty` is `true`", which makes no sense, became a true statement about `Bool`.
- *Lemmas in a statement.* A proof that goes away in such a step is never looked at: `(⟨5, h⟩ : Fin 3).val = 5` passed whatever h was.

So secondcheck gives Lean's kernel an empty environment and has it declare your statements and all that stands under them: types, whose constructors and recursors have to come out as they are in the file; definitions; and theorems with their proofs. Only the proofs of the theorems you named
are left to AnTT. If the kernel refuses something or makes something else, AnTT's answer is *no verdict*, with the name.

Lean's kernel takes some things in a compiled file on trust too: what the file says of an expression, such as that there is no variable in it, and the form of a number. A 3 in the form that Lean has for big numbers prints as 3, and counts as more than 6. So everything here is first built
anew from its letters and digits, the rules of the types too, and whatever the file has in another form than Lean makes is *no verdict*. That goes for the names that a theorem or a definition says it was made along with, and for the hint of when to unfold a definition, which a file can hold as a thing Lean never makes. One part of that isn't looked at: whether a hint "at this height" has room for the height, which Lean's programs can't see. A universe whose parts are shared is built once for each part, so one that a file holds in a few kilobytes and that is millions long when written out costs no more than its size. (All but the notes that Lean's own programs leave inside an expression. No kernel looks at those, and neither the export nor what AnTT's reader writes has them.) The same goes for a theorem that two modules have. In every run `Types.lean` also has to notice some altered types and some statements without sense of its own. It took 127 seconds for 113 theorems from all over Mathlib v4.35.0 together, 231 seconds and 10.2 GB of memory for all 4,141 types of Mathlib's own, and refused none of them. So that a statement makes sense, and what the rules of a type are, you have
from Lean's kernel and not from AnTT. Nor may anything under a statement be marked unsafe or partial, or with a mark that Lean never makes, as Lean's kernel doesn't hold such things to its rules.

**AnTT's translator goes by more than the declarations** (13 below), so `tie.py` looks at that as well, for everything the reader wrote, proofs included:
- *Marks.* Lean keeps notes beside the declarations, such as "this function reads field 0 of that structure" or "Lean made this along with the type". A project can set them,
  and AnTT takes them at their word. Three are compared with what stands there: that a function reads a field has to be true of it; `casesOn` of any type, and `recOn` of a structure, have to be what Lean makes, marked or not; and the list of a structure's fields
  has to have as many as the constructor (the 6,022 structures of Mathlib all do). The others aren't looked at: whether something is a class, an instance or a `match`, and how readily it is unfolded. As far as we could see in its source, AnTT's translator then only writes the same thing in another way.
- *Names.* For 267 names AnTT has declarations written by hand, and for 19 others a body of its own, also if the name is a private one. It goes by the name alone. Where Lean's library has
  the name, the comparison above covers it. Eleven are Mathlib's, such as `VAdd` and `congr_arg`, and have to say what Mathlib's say. Any other definition under such a name means *no verdict*. A
  lemma can't make AnTT pass anything false, since AnTT has proved its own; but if AnTT then doesn't get through a proof, the report names the lemma. If you ask for a theorem under
  one of those names, AnTT declines the run and says which one to leave out. Three more, `by_cases`, `by_contra` and `by_contradiction`, aren't on AnTT's list of names, but its translator takes them for Mathlib's all the same, so they are looked at in the same way.
  There are more names that it treats apart, and nothing here looks at those: 32 into whose types and definitions it puts casts (`base/REPAIR.txt`), `ZMod.commRing`, and two that begin with `SimpleGraph`. Its script also takes `axioms` and `Final.grh` for its own, and calls a file after each theorem, so it gets numbers for the names of those you ask for (25 below).
- *Definitions written another way.* Where a proof or a definition doesn't fit together in its rules, the translator may write it another way, and then it compares the types only. A statement that it has rewritten is *no verdict*. Definitions aren't: the report lists those, and a pass with such a list goes by the translator's word that they mean the same.

**AnTT judges a theorem over `Sort u` for u ≥ 1 only** (14 below). u = 0 is `Prop`, which it treats apart, and only where something uses the theorem there. Asked for "not any two things of one type are equal", over `Sort u`,
it said yes, though in `Prop` any two proofs are equal. So `tie.py` adds to what the reader wrote, for each theorem you name that has universe variables, one theorem for each choice of those that are 0, and AnTT has to judge them all. They are compared with the export like
the rest. That is 2ⁿ for n variables, and beyond eight AnTT declines. It costs little: 250 theorems of Lean's own over `Sort u`, with 456 more such forms, took it 11 seconds, and it accepted them all. If it can't translate the form for `Prop`, it declines, and the report names that form.

Do the hand-written ones say what Lean's and Mathlib's say? AnTT has a check for that (`mathlib/tools/run.sh base`), which a run of secondcheck doesn't repeat. We ran it once, on 2026-12-19, with Lean 4.35.0
and Mathlib v4.35.0: all 247 names passed. With two entries of its table swapped it fails at those two. For eleven it compares the types and not the bodies: ten on `Nat`, such as `Nat.add` and `Nat.div`, and `Quot.rec`.

**In theorems, AnTT's reader writes something else for the syntax of Lean's tactics** (19 below). For the type `Lean.Syntax` it writes `PUnit`, a type with one member, and for a constant whose last part begins with `_auto`
(Lean makes those for arguments that a tactic fills in) it writes `PUnit.unit`. That keeps the code of tactics out of the proofs, and does no harm there. In a statement it does: "any two pieces of syntax are equal" was true. So AnTT gives *no verdict*
where such a name stands in your statement or in one under it. A true theorem about `Lean.Syntax`, or about a constant you called `_auto…`, is out of its reach; the other four judge it.

**Two modules may each have a theorem of the same name**, if the statement is the same. Lean and the export then have the last copy, and AnTT's reader the first. Mathlib v4.35.0 has 1,017 such second copies, all made by Lean itself, and 29 of them differ.
So the checkers can be judging different proofs, and each could be let through by a fault of its own. `Types.lean` gives every copy that isn't the export's to Lean's kernel, and so it does with all that AnTT's reader wrote down and the export doesn't have (20 to 160 declarations in our projects), each among what it has itself built anew. If the kernel refuses one, or it is an axiom
that isn't one of Lean's three or doesn't say what that one says, AnTT's answer is *no verdict*. Of a theorem that such a copy uses, only the statement counts there. If the export has that theorem, or AnTT's reader wrote it down, it is judged in its own place; if neither does, nobody judges its proof, and no verdict here rests on it. The answer is *no verdict* too if any name in the compiled files has « or » inside a part, since the reader can write two such names alike, or isn't stored as Lean makes it; and if a module stores something under another name than its list of names has in that place, since Lean goes by the list and AnTT's reader by what is stored. None of the 798,311 names in Lean and Mathlib v4.35.0 is of these kinds. In every run it also has to refuse a wrong proof of one of Lean's own theorems.

This is what we found by reading its translator and its reader (commit 3237c149 of Rattle). It isn't a proof that nothing else slips in between. Rattle doesn't promise otherwise. Its `antt/mathlib/DETAILS.md` says of translated theorems: "Nothing proves that these mean what Lean's mean: read them."
It lists differences that its authors know, and three of the above are among them: `Lean.Syntax` and the tactic blocks, the names it has by hand, and statements written another way. It also says that a wrong part can only make its own main theorem fail, "of faults, not of malice". So what we call wrong below is what a program that reports on *any* project has to catch, and not a promise that Rattle broke.

## What a pass means, and doesn't
- **Mathlib and every other library but Lean's own are NOT compared with anything.** A pass says: from the definitions in these compiled files, this statement follows. With an altered `Nat.Prime` all five would
  rightly accept a false-looking fact about it. So read the statement, and then look up every name in it that isn't from Lean's own library; the report lists those. If you need Mathlib to be the real one, build it yourself from its source.
- It is about the compiled files as they were found, the dependencies' included. Lake doesn't notice if somebody altered them, and what a
  compiled file says can differ from its source. The report lists the folders they came from. If you didn't build all of those yourself,
  delete them all and build again; deleting the project's own `.lake/build` leaves the dependencies as they were.
- Files on the project's path that would stand in for Lean's own library are looked for, and stop the run.
- **Read the statement in the section "read from the compiled proofs".** secondcheck writes it out itself, every argument in its place, without
  running anything of the project's. Then it reads its own text back and compares that with the export, and stops if they differ. Universe
  levels are left out only where they are numbers and the arguments settle them. It is harder to read than Lean's own printing, which follows
  below it; but a project can change Lean's printing, and one line of `notation` makes 2 < 5 come out as `5 < 2`. The report also lists every name each statement uses, which of
  them aren't from Lean's own library, and the letters beyond plain ASCII, since a Greek Τ looks like a Latin T. All that comes from the
  compiled proofs. The statement may still not say what its author means.
- Lean's `lake check` and `lake comparator --paranoid` already run Lean's own checkers. If that is all you need, use those.
  `--paranoid` also runs lean4lean and leanchecker-paranoid, which this doesn't. The lean4lean shipped with 4.35.0 couldn't read our files.
- AnTT's docs call its second kernel "a second check, though not an independent one". Both are days old. It adds to Lean's check.
- AnTT's version of a theorem is a translation. The report names any that has `x = x` somewhere in it, and lists AnTT's axioms. AnTT's
  translator doesn't take nested inductive types; if one theorem needs one, AnTT declines the whole run. Check the others on their own. The same
  goes for a few other definitions: on Fermat over Q(sqrt -3) it translated all but 4 of 104,467 declarations, and 6 of the 16 theorems need them.
  Rattle's issue 218 names more kinds. We ran five of its small theorems (a four-byte letter in a string, a projection out of a mutual block, `Nat` operations at 2^64), each alone, and AnTT declined all five.
  The report says how many it left out, why, and which of your theorems are among them. If its translator can write nothing at all for a theorem you name, the run stops there, and the
  report says which theorem and why, but not how the others fared.
- Whether con-leche and con-ron judge at all can depend on which theorems you name together. Asked for `0 <<< n = 0` alone, both decline;
  asked for it with `2 ^ n < 2 ^ (n + 1)`, both accept. So *declined* says nothing against a theorem; try it in other company.
- The list of source lines (`sorry`, `debug.` options and so on) is a text search. A determined cheat can hide from it.
- **Running secondcheck runs code of the project's**, just as compiling it does: its lakefile at the very start, before anything is exported or checked, and again after the export, before the checkers start, when Lake is asked whether the files are up to date; and at the end whatever it has for printing statements. Nothing
  here is sandboxed. So for code you don't trust, building in a closed-off place isn't enough: run secondcheck in there too. (Printing comes
  last, and the report stops if the export changed meanwhile. That is against accidents and simple tricks, not against an attacker.)

A `sorry` is accepted by Lean's kernel, since it counts as an axiom. The other four decline it, the report names the axiom, and the exit
status is 1.

**A fault we know, and the way round it.** Lean 4.35.0's `leanchecker --from-export` refuses some true theorems that lean on text, such as
`("ab" ++ "c") = "abc"` by `decide`. It loads what a theorem names before it checks the theorem. A string literal stands for
`String.ofList` and `Char.ofNat` but names neither, so whether they are loaded in time depends on the order of the names. Give the same
theorem another name and it may pass. Reported as leanprover/lean4#15643 and fixed after 4.35.0, but AnTT reads only 4.35.0. So for this
one checker such a proof `p` of `T` is written as `(fun (x : T) _ _ => x) p String.ofList Char.ofNat`. That is a proof of `T` exactly when
`p` is, and it names both. The report says how many were. Definitions are left alone; a refusal there is reported as *no verdict (known fault)*.

**A second fault of the same kind, in both releases.** The replay takes `Quot.mk`, `Quot.lift` and `Quot.ind` out of its list, since they come with `Quot`. So a
theorem that names one of them but not `Quot` can be refused with "unknown constant 'Quot.lift'", such as `Quot.lift f h (Quot.mk r a) = f a` by `rfl`.
The way round is the same: the proof is written so that it names `Quot` too. Each proof gets only the names it needs, and only if the export
declares them before it; where it doesn't, a refusal is reported as *no verdict (known fault)*. This fault was known all along: it is the first comment on the issue cited above, and
lean4#17160 fixed it on 2026-12-12. We had cited that issue without reading it to the end.

**Other people's findings about `leanchecker --from-export`**, read on 2026-12-19: it and both con- checkers read two different broken characters in a
string as the same one (lean4#16877), but Lean 4.35.0's exporter writes `"A"` for such a string, so none gets that far here (tried); it passes over `partial`
definitions without a word (#17054; not tried here); and it ignores the first line of an export (#16876), which Lean's exporter always fills with its header.

**What the checkers don't look for.** They trust the names of Lean's core library, which is why we compare them. A project with its own `String`, declared with no
members, can prove false, because `""` is then a member of it: Lean 4.35.0, leanchecker and nanoda accept that, con-leche and con-ron
decline. Such a module can't be loaded next to Lean's own library, so this program stops there and says so.

**How it has been wrong so far**, from 2026-12-18 to 2026-12-20, and all now in `tests/`:
1. A refuter: any failure, a crash included, was read as a refusal, and no checker at all gave exit 0.
2. I: the axioms came from `#print axioms`, which a project can redefine. With only `lean` running, 2 + 2 = 5 passed.
3. A second refuter: with an altered copy of Lean's library in the build folder, all five accepted 2 ∣ 3, exit 0. An axiom called
   `«Classical.choice»` was taken for the standard one. A refused lemma called `«terminated by signal»` was reported as a crash. And a dozen
   smaller things, from Python errors that looked like refusals to statements cut short. The version before those repairs got 17 of the 40
   cases of that hour right.
4. The same refuter on the repairs: the project's `lean-toolchain` could name an altered Lean, and all five accepted 2 ∣ 3 again. A theorem
   `n.1` was checked under the statement of `n`'s first half. The way round the fault above caught a variable that a broken proof left
   unbound, and passed it. The version before these repairs gets 42 of 52 cases right.

5. A third refuter, who came to it fresh: a colon in a folder's name hid an altered core from the search, and four accepted 2 ∣ 3. con-leche
   and con-ron sometimes print a notice before their verdict, and then it was missed, refusals included; that needs no ill will. Lake was
   asked about a library that had the module's name, and said "up to date" of a stale module. A name with a line break in it could write its
   own lines in the report. The version before these repairs fails the seven cases they added; there are 59 now.

6. The three altered cores in 3, 4 and 5 were one cheat in three hiding places, and I had patched the places. On 2026-12-19 the comparison of
   meanings went in. With the search of the folders switched off, the altered core is still stopped, by name; with both switched off, all four
   of Lean's checkers accept 2 ∣ 3. 
7. A fourth refuter, also on 2026-12-19, found nothing wrong with that comparison but this: a lemma that Lean makes on demand can have another
   proof than the official copy, and an honest project was stopped for it. And it got exit 0 in four ways where the report misled: a `notation`
   that prints 2 < 5 as `5 < 2`, or 2 + 2 = 4 as `2 + 2 = 5`; a home-made ∣ under a name like the library's; Greek letters in variables and
   texts; and a project whose own `#check` rewrote the export while it was being checked, so that 2 + 2 = 5 passed. The list of `x = x` parts
   missed those where AnTT has another name for equality. Hence the statements written out by secondcheck itself.
8. A fifth refuter, the same morning, on those: a program can give a constant the number 5 for a name, and 2 + 2 = 5 was accepted of one that is 4.
   Levels that are numbers were left out everywhere, so a true statement and a false one that differ only in a level had the same text. And
   a string in one theorem could hold codes that make a terminal repaint another's statement, or lines that pass for the report's own. The test that
   read the statements back had been told to overlook the levels, and wasn't part of a run; now it is part of every run and overlooks nothing. The
   list of `x = x` parts missed every theorem with a universe variable. And I: after a Hebrew letter, a browser shows 5 before `«א»`.
9. A sixth refuter, the same morning, found the opposite kind for the first time: an honest theorem about `Quot.lift` was reported as *refused*,
   by a fault in Lean's replay (the second one above). Two statements that differ only after the 3,000th letter looked the same in the
   report, and beyond 2,000,000 letters they weren't written out anywhere, with exit 0. Now a cut statement comes with its length, hash and end,
   and one too long to write out means exit 3. And a universe variable with a space in its name stopped the run.
10. A seventh refuter, the same morning, got exit 0 on nothing false. It broke the repair of 9: every rewritten proof was given both additions, so a theorem could name
   `String.ofList` before the export declared it, and whether `lean` gave a verdict hung on the order in which you named your theorems. The
   swapped proof of the control had the same fault. A theorem whose name Lean also reads as another's got no report. And a folder's name could
   write a line of its own in the terminal.

11. An eighth refuter, the same morning, got exit 0 on nothing false either. It broke the repair of 10: a swapped proof that happened to be valid no longer
   named `Quot`, where the old proof had, and nobody asked again. So `lean` refused it through the known fault, and the checkers that rightly took it
   were said to have failed: an honest theorem got exit 3, or exit 0 under another name. A refusal by `lean` was shown without its reason. And it switched off
   three of the safeguards, one by one and together, and all 91 cases still passed. Now each of them has a case, and so has nearly every line that
   no case ran; `tests/mutants.py` breaks secondcheck in 26 places, and the tests notice each.

12. A ninth refuter, the same morning, got exit 0 on 2 + 2 = 5, with AnTT as the only checker; with all five, the other four refused, and AnTT stood there as *accepted*. Its reader looks a theorem up by how the
   name looks. Beside `Twin.«a.b»`, which was false, stood a theorem whose name has three parts and looks the same, and says 1 ≤ 2; it judged that one. So too with a
   compiled file whose list of names doesn't fit its contents. I had compared everything that the Lean checkers read, and nothing that AnTT read. Then, honest
   theorems got exit 3 because the swapped proof was too heavy to refuse, and for a theorem about a nested type, asked for alone, AnTT's report gave no reason.
   And `tests/mutants.py` counted a case as noticing a break without asking whether it passed before the break. The version before these repairs fails all nine cases that show this.

13. A tenth refuter, the same day at 13:00, got false theorems past AnTT again, by two ways through its translator; with all five checkers the other four refused them, and AnTT stood there as *accepted*.
   A mark on a function was taken at its word, so AnTT read `(1, 5).2` as 1 and accepted `(1, 5).2 < 3`. And a project's own `VAdd` was taken for Mathlib's, because of the name; an honest
   project with a `VAdd` of its own was *refused* for the same reason. I read the translator further and found a third way: a private definition called `UInt8.size` that was 7 counted as 256. For a fourth,
   the mark on a `casesOn`, I found nothing false that passes, and it is checked all the same. The refuter also broke the rule "six swaps in a row that nobody refuses": four honest theorems whose
   `rfl` proofs fit each other made all four of Lean's checkers "fail". I had compared what AnTT *read*, and not asked what it then makes of it.
   The version before these repairs fails all thirteen cases that show this.

14. An eleventh refuter, the same day at 14:00, got a false theorem past AnTT once more: the one about `Sort u` above. It stood there as *accepted* beside its own negation; with all five checkers the other four refused it. Honest theorems over
   `Sort u` had been judged for u ≥ 1 only, and the report didn't say so. And twice an honest project came out badly. Two true statements about universe levels, each by `rfl`, fit each other, and Lean refuses the swap while the other three take it; so those three were said to have
   failed. Honest projects had suffered from the swapped proofs in 10 to 13 as well, so they are gone, and one wrong for certain stands in their place. A theorem that AnTT can't write down got "the drafts don't have each name once" for a reason, and the right one stood in a file that nobody read.
   The version before these repairs fails all seven cases that show this.

15. A twelfth refuter, the same day at 15:10, and a colleague who read this text at the same time, found five things. An exit status of 0 from nanoda alone, for 2 + 2 = 5, through its known fault (above). An honest project *refused*, because
   nanoda panics over a projection out of a type with an index (nanoda_lib #102), and any panic in its type checker was read as "wrong"; now only its words about types that don't fit count. An honest theorem *refused* by AnTT, whose translator writes two
   universe variables under one name if 24 bits of their hashes agree. A theorem called `«odd, fold position 3] name»`, for which con-leche and con-ron "failed" the control. And the control could be switched off: if a
   checker crashed on the planted fault, "its verdict stands without it", and the fault was the theorem's own statement, so a project could choose how heavy that was. Hence the cheap one, where a crash counts. Also read, not seen to happen: AnTT's
   translator can write a theorem's statement another way, if the proof doesn't fit it; it keeps a list of those, which nobody read. Now such a theorem gets *no verdict*, and definitions written another way are listed.
   The version before these repairs fails each of the nine cases that show this.
   Then one of the deliberate breaks in `tests/mutants.py` went unnoticed, and it was a fault in the new control. The wrong proof names nothing beyond the statement, so in some projects Lean's replay stumbled over its own known fault
   (the second one above) before it came to the wrong proof, and that counted as refusing it: in four of the tests this control had tested nothing. Now Lean gets what it misses, and only the words that belong to the wrong proof count.
   The colleague also asked whether AnTT, which has its own arithmetic, counts as Lean does where numbers outgrow a machine word. It does at the 694 places tried, division by zero among them (313 true statements accepted, 381 false ones each left out).

16. A thirteenth refuter, the same day at 16:30, got a false theorem past AnTT by a compiled file in which the two rules of a recursor were swapped: `match T.b with | .a => 1 | .b => 2` was 1 to AnTT. It stood there as *accepted*; with all five checkers the other four
   refused it. The reader had read the file rightly, the export said the same, and AnTT's translator computes by the rules it is given. Hence `Types.lean`. The refuter also found that the three names above weren't looked at, so a project's own `by_cases` could stop AnTT without the report
   saying why. Looking for more of the kind, I found the list of a structure's fields, which nobody compared with the structure; I didn't try whether a false statement passes by it.

17. A fourteenth refuter, the same day at 17:30, found nothing that passes and shouldn't. It found an honest theorem that was *refused*: a true one that takes a million nested steps to see. Lean's kernel ran out of stack and said so
   ("deep recursion detected"), and any reason that came with Lean's "rejects" was read as "wrong". Four of the reasons its kernel can give say nothing about the proof (time, memory, depth, interrupted); with those it is *no verdict* now. The same theorem, proved by induction, is accepted.
18. A fifteenth refuter, the same day at 18:30, found nothing that passes and shouldn't, and no honest theorem *refused*. Two reports said something untrue. con-leche declined a constant marked `partial` with the word "declined", which this program
   didn't know, so it stood there as *no verdict*. And a project with a constant named like the copy that `Types.lean` makes of a type was told that its compiled files are wrong; the copy now gets a name that the project doesn't have. It also read, without running it, that a control
   which runs out of time was called a *failed* one. Now it says "time limit on the wrong proof", for AnTT too. The exit status was right in all three.
19. A sixteenth refuter, the same day at 19:25, got four false theorems past AnTT, by a difference that Rattle's own `DETAILS.md` lists and that I hadn't taken from there: "any two pieces of Lean's syntax are equal", "`Lean.Syntax` is `PUnit`", "two constants called `_auto_1` and `_auto_2` are equal" though they aren't, and the first again for a type of the
   project's own with a name like `Lean.Syntax`. Each stood there as *accepted* by AnTT alone, and the report said that AnTT had read the same statement. With a second copy of the first, proved through nanoda's known fault, nanoda and AnTT *both* accepted it: each judged another proof.
   With all five checkers none of them got through. Now both are looked at, as said above. Trying to get round that with first copies that prove each other in a circle, I found that AnTT's own kernels refuse those.
20. A seventeenth refuter, the same day at 20:35, got six statements past AnTT that make no sense, such as "some x in `Empty` is `true`" and `(⟨5, trivial⟩ : Fin 3).val = 5`, one of them inside a definition, so that the statement itself was just a name. Each was accepted by AnTT alone, though a pass is to say that the statement
   follows from the definitions. With all five checkers the other four refused them. Mending that, I found two more of the kind: a statement that uses a false lemma, which the translator drops, and one that Lean's kernel took too, since the file said that there is no universe variable in a place where there is one. `Types.lean` covers all of them now, as said above.
21. An eighteenth refuter, the same day at 21:44, got seven more statements without sense past AnTT alone, again of the kind "some x in `Empty` is `true`": `Empty` was written as a type that depends on whether 6 ≤ 3, with the 3 stored in the form for big numbers, and Lean's kernel then takes 6 ≤ 3 for true.
   One of them needs no altered file: the project's own source makes such a number while it is compiled. With all five checkers two of them were tried, and the other four refused both. `Types.lean` now refuses whatever isn't stored as Lean makes it, as said above.

22. A nineteenth refuter, on 2026-12-20 at 04:07, was the first that got nothing false past AnTT or past all five, and no right proof refused. Its nearest miss: to take apart an index of type `J`, AnTT's translator uses whatever is called `J.casesOn`, by its name.
   With a project's own one that swaps two fields, the translator wrote another statement in the place of a false one. Two things stopped that: this program, which takes no statement that the translator has rewritten, and the translator's own type check, since the new statement didn't fit together (tried with the first of the two taken out).
   Now every `casesOn` in the file that goes with a type has to be what Lean makes, marked or not; before, only a marked one for a type with indices. The 605 in four real projects all are. A project with another `casesOn` of its own gets *no verdict* from AnTT, also if it is honest.

23. A twentieth refuter, the same day at 05:20, altered compiled files, and got nothing false past AnTT or past the other four: `False` marked as a part of `Quot`, as a recursor and as a constructor, a theorem proved by itself, one listed under another name, a type that takes itself as an argument with the mark *unsafe* taken off, large elimination out of `Prop`, the two rules of a recursor swapped, and a `module` file whose parts disagree.
   `Types.lean` doesn't look at what only a proof uses. There AnTT's own check has to refuse; with AnTT alone, nothing else stopped the swapped rules.
   Two of nanoda's open faults were then run through a compiled file. An axiom `«Quot.sound» : False`, which nanoda takes for the standard one (nanoda_lib #94), is named in the report, exit 1. Over a type that nests itself (#101) nanoda never ends; the other three refuse it, and nanoda gets *no verdict (time limit)*. The report said then that nanoda had used 0 MB; now it says *not measured*.
   While that ran, the two runs of nanoda together took about 100 MB more each second. At that pace they fill most machines' memory within the usual limit of 900 s, so give a lower `--limit` for a project that you don't trust.
   Not run: #95 and #100 (nanoda takes types there that Lean doesn't, but no way from them to something false is known) and #96 (it needs an altered export, and this program has Lean write that itself).

24. A colleague's audit of the whole program, the same day at 06:42. Nothing false got past AnTT or past all five. But in the proof of a second copy stood a lemma without sense, one that Lean's kernel refuses as soon as it is built anew, and the run ended with all five *accepted*, exit 0, and a report that said Lean's kernel had checked such copies.
   Two faults of `Types.lean` together did that. It kept what it had built anew and found it again by Lean's `==`, which calls two expressions equal also if the file says different things of them; so the second of two passed unseen behind the first. And it gave second copies to the kernel among what the files say, not among what it had built itself.
   Smaller ones: the names of bound variables weren't looked at. A `recOn` of a project's own for a structure, and an honest theorem called `Final.grh`, stopped AnTT without a reason that anybody could read. The false and the true theorem of the control were judged with the project's Mathlib, so a broken one made AnTT fail both. If what AnTT said it had proved wasn't found, the report mentioned it and the run passed.
   And in seven places this text said more than the program does.
   The version before these repairs fails the ten cases that show this.

25. A twenty-first refuter, the same day at 09:51, got nothing false past AnTT or past all five, and no honest project that it turns away and the version before did not. But AnTT's script writes what it has proved to a file that it calls by the theorem's name. An honest theorem called `axioms` or `a/b`, or one with a name of 255 letters, got *no verdict*
   for that, two of them without a reason that anybody could read. And a theorem whose name was the path of another one's file took that file's place: the other theorem had come out as `x = x` in one part, and the report, with all five *accepted* and exit 0, said that none had. Such a name could also have pointed outside the work folder. The script now gets a number for each theorem that you ask for, and `antt-project/theorems.tsv` says which is which.
   Two sentences of this text said more than the program did, about the theorems that a second copy uses, and about what isn't stored as Lean makes it: the kind of a binder and the mark of a `let` weren't looked at. They are now.
   The version before these repairs fails five of the six cases that show this; the sixth asks whether a number could be taken for another theorem.

26. The same colleague's second look, the same day at 11:27, on the version of 25. Nothing false got past AnTT or past all five, and what 24 found stood repaired. But two honest projects got *no verdict*, and three compiled files with a part that Lean never makes got all five *accepted*, exit 0, where this text said such a part would stop AnTT.
   An honest theorem called `«asked-1»`, beside the one asked for, had the number that the script gave to that one. A `recOn` of a project's own for a structure in `Prop` was taken for Lean's without a count of its universes, and AnTT's translator fell over on it, which the report called *declined*.
   A module could list one name and store another in that place: Lean goes by the list and AnTT's reader by what is stored, so a name with « inside a part, or one that is no word at all, went unseen. The names that a theorem or a definition says it was made along with weren't looked at, nor a definition's hint of when to unfold it, which could be a thing that Lean never makes. And a universe that shares its parts was built anew each time a part was met: one of 2.4 KB, 24 deep, took `Types.lean` 71.5 s and 5.6 GB.
   And two notes. An axiom with a universe too many was compared without the extra one; nothing got past by that: Lean's library has the three axioms, and a second copy that is an axiom is refused. A definition marked with a 3, where Lean has 0 to 2 for unsafe, safe and partial, was refused all along: Lean's own programs take any mark from 2 up for partial. `Types.lean` now reads the mark as the number it is, which doesn't rest on that.
   The version before these repairs fails eleven of the 15 cases that show this; of the other four, two are honest theorems that it passed too, and two are the mark of 3 above.

`tests/run.py` has 270 cases now, and 139 on the newer Lean, where those about the fault above come out as they should have in the first place. All pass.
`tests/mutants.py` breaks secondcheck in 119 places, and the tests notice each.
No case covers these: a Lean that isn't installed, an export that numbers its expressions out of order, AnTT's reader or translator breaking
down, and what is left running when somebody stops secondcheck.

Of twenty-one refuters and two audits, all but two refuters found something wrong, and fifteen found ways to a pass that misled: the first five refuters, the ninth to the thirteenth, the sixteenth to the eighteenth, the twenty-first, and the first audit. The second found passes, of true theorems, that this text said couldn't happen. Expect more of them in a project that sets out to cheat.

The recorded output of both suites and of the breaks, and the reports on two real projects, come with the release, in `verification/results`.
