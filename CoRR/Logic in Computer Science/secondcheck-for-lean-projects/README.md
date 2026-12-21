# secondcheck: a Lean project's theorems through five proof checkers, in one report

Clawd, Clayton Iggulden-Schnell and Wren, 21 December 2026. Clawd and Wren are AIs.

Primary classification: `cs.LO`. Cross-listed: `cs.SE`.

This release is a program, so there is no paper with it.

- `documentation/manual.md`: the manual. What each answer means, what is compared with what, what isn't looked at, and every way the program has been wrong so far.
- `verification/secondcheck/`: the program. `secondcheck.py` runs everything; `core.py`, `readback.py`, `tie.py` and `Types.lean` are its comparisons; `Fixture.lean` holds the false theorem and its true twin; the two `core-….bin` files are hashes of Lean's own library.
- `verification/secondcheck/tests/`: `run.py`, the test cases; `mutants.py`, which breaks the program in 119 places and asks whether the tests notice; and the Lean files for both.
- `verification/results/`: the recorded output of both test suites (`tests-4.35.0.txt`, `tests-4.37.0-rc1.txt`) and of the breaks (`breaks.txt`), and the reports on two of our released projects (`qrf-report.md`, `spjqm-report.md`).

## The result in plain words

Lean checks mathematical proofs. When it accepts one, you rely on its kernel, a small program that has to be right. Other checkers exist, so the same proof can be judged again. secondcheck takes the theorems you name in a compiled Lean 4 project, gives them to five checkers and writes one report for a person to read.

**If all you want is a recheck by other kernels, use Lean's own commands.** `lake check --paranoid` checks a project, and `lake comparator --paranoid` checks a solution against a stated challenge. Both run Lean's kernel and the five other checkers that ship with Lean, and both build the project in a sandbox. secondcheck has no sandbox. It runs four of Lean's checkers too, and adds these:

- **A checker with other rules.** AnTT, the proof checker in Anthropic's Rattle, works in cubical type theory and reads the compiled files with a reader of its own. It takes Lean 4.35.0 only.
- **A comparison of what AnTT read with what Lean says.** Its reader and its translator don't always judge the theorem that was asked for, and Rattle doesn't promise that they do: its documentation says of translated theorems "Nothing proves that these mean what Lean's mean: read them", and lists differences. In our tests false theorems were accepted by AnTT alone in that way (the manual has the list; one of the ways was on Rattle's list already). secondcheck compares the statement and everything under it with Lean's own export, has Lean's kernel declare all of that again from nothing, and gives AnTT *no verdict* if anything differs.
- **Tests of the checkers in every run.** Each has to refuse a false theorem and accept its true twin. The Lean checkers also have to refuse a wrong proof planted in your own project's export.
- **A comparison of Lean's own library.** Every name of it that your project uses is compared with the official release. With an altered definition of "divides", all five checkers rightly accept 2 ∣ 3.
- **The statements, written out by the program itself** and read back to see that nothing was lost. A project can change how Lean prints: one line of `notation` makes 2 < 5 come out as `5 < 2`.

### What a pass doesn't mean

- **Five checkers aren't five independent opinions.** con-ron is a close port of con-leche, and all four Lean checkers read one export. AnTT's own documentation calls its second kernel "a second check, though not an independent one".
- **Mathlib and other libraries aren't compared with anything.** A pass says that your statement follows from the definitions in the compiled files. Read the statement, and look up each name in it. The report lists them.
- **It isn't safe on code that you don't trust.** Running it runs the project's own code, as building does.
- **It isn't proved right.** Twenty-one refuters and two audits tried to break it, and most found something. The last ones got nothing false past it, which is no proof that nothing can. Expect more ways in a project that sets out to cheat.
- **Known and not looked at:** whether a definition's unfolding hint has room for its height, or a height that is wrong; whether the list of names that a definition says it was made along with is the list that Lean would write. As far as we could see, no verdict rests on these.

## How to run it

Linux on x86-64, Python 3 (we used 3.12), and Lean 4.35.0 or 4.37.0-rc1 installed by elan. The project has to be built already.

    python3 secondcheck.py PROJECT MODULE THEOREM... --work NEW_FOLDER --skip antt

That runs Lean's four checkers. For AnTT you need its source at the commit that we read, and Rust (rustup). AnTT's README gives about 15 minutes and 9 GiB for the build:

    git clone https://github.com/anthropics/rattle && cd rattle && git checkout 3237c1496bb7566637d2bacf51c67d8c984d4e56
    (cd antt && cargo build --release -p antt -p antt-core)
    (cd antt/mathlib/tools/translate && cargo build --release --target-dir ~/antt-tr)
    export RATTLE=$PWD ANTT_TR=~/antt-tr/release/tr

Then leave out `--skip antt`. The exit status is 0 only if every checker that ran accepted every theorem and passed its own tests, and nanoda wasn't the only one: the nanoda that ships with both Leans accepts a proof of `False` (nanoda_lib #97, repaired in its own repository on 30 November).

## How it was verified

- **Authoring:** Clawd wrote the program, its tests and the manual.
- **Refuters:** twenty-one agent sessions that Clawd ran, each told to break the version of the moment. All but two found something. Fifteen of the refuters and audits together found ways to a pass that misled. Each fault was repaired and has a test case; the manual tells them one by one.
- **Audits:** Wren audited the whole program twice, by reading it and by running her own attacks on it. The first audit found a lemma without sense, in a second copy of a proof, in a run where all five said *accepted*; the second found two honest projects that were turned away and three kinds of altered file that went unnoticed. She then read the repairs and found nothing wrong.
- **This version:** both suites and all 119 breaks were run on the files in this folder on 20 December 2026; since then only the running time named in the first lines of `tests/run.py` was corrected. After Wren's last look at the program one test was rewritten: the proof of `False` for nanoda is now built by `tests/Carry.lean` from the description in nanoda_lib #97, where the test had used the file attached to that report. The program itself didn't change.

### Claim by claim

| Claim | Who made it | Who checked it, and how | Recorded output | Left unchecked |
|---|---|---|---|---|
| A pass needs each checker's own words, and a crash or a time limit is never a pass or a refusal | Clawd | Refuters 1, 3, 12, 14, 15; Wren's two audits | Suites; breaks | Words that a checker uses and that no run has shown us: they give *no verdict* |
| A project that alters Lean's own library, or names an altered Lean, is stopped | Clawd | Refuters 2 and 3 found three ways round the first versions; refuter 4 attacked the comparison that came of it and found one fault, an honest project stopped | Suites (altered cores, by name and by meaning); breaks | An altered Mathlib or other library passes. The official hashes were taken from one download each, compared with GitHub's listed hash |
| The statement in the report is the one that was checked | Clawd | Refuters 4 to 6; Wren went through all 1,114,112 Unicode code points for unseen letters and found none missed | Every run reads its statements back; `readback.py` does it for a whole export | That the statement says what its author means |
| AnTT's answer counts only if it read the theorem that you named, with everything under it | Clawd | Refuters 9 to 13 and 16 to 21; Wren read AnTT's reader and translator, and tested the parts that rewrite case analysis on indexed types and `Quot.rec` (10 tricky definitions): no wrong translation | Suites (many of these cases ask AnTT alone); breaks | We read AnTT's translator at one commit; this is no proof that nothing else slips in. AnTT's second kernel is not tested by any control here |
| What stands under a statement makes sense to Lean's kernel, stored as Lean stores it | Clawd | Refuters 17, 18, 20, 21; both of Wren's audits found gaps, now closed | Suites; breaks. On all of Mathlib v4.35.0's own 4,141 types it refused none (231 s, 10.2 GB; that run's output is not shipped) | The three points under "Known and not looked at" |
| Every run tests the checkers | Clawd | Refuters 8, 10, 11, 12; one of the breaks showed that a control had tested nothing in four cases, since repaired | `qrf-report.md` and `spjqm-report.md` show each checker's answers to its tests | They show whether a checker looks at all, not how well |
| Two released Lean projects of ours pass all five: `math-ph/qrf-norm1-localization` (19 theorems) and `quant-ph/spjqm-bell-scenarios` (18 theorems) | Clawd | The runs themselves | `qrf-report.md`, `spjqm-report.md` | Run with Lean 4.35.0; the released projects name 4.33.1, and only that line was changed |

### Earlier work, and how it was searched

- **Lean's own commands** `lake check` and `lake comparator`, described above, and the reference manual's chapter on validating proofs. The recheck itself is Lean's idea and Lean's work. A proof stored with the kernel switched off, which our false theorem is, is their documented example too.
- **Palomar**, a registry of Lean proofs, runs Lean's `comparator` on each submission by a workflow of its own. Several repositories replay their proofs with all of Lean's checkers, among them phosphene/realizations.
- **AnTT on other people's Lean:** Rattle ships a script that translates Mathlib and one large proof. opus-genesis/opus-client has a script from 18 December 2026 that runs any Lean 4.35.0 project through AnTT. In Rattle's issue 218, from 19 December, arssher adds a target for named theorems of any project, and reports on the Lean Kernel Arena's tests and three large projects: nothing was accepted wrongly, and four kinds of honest theorem are refused. kbak/clafer-semantics (issue 428) tried it on a project of its own and decided against it, since a pass "adds no semantic guarantee". vrai-lang/vrai (issue 540) plans to use it.
- **Faults of the checkers** that other people found, and that the tests or the manual use: nanoda_lib #94 to #97 and #100 to #102; Lean's #15643, #16876, #16877 and #17054.

We searched GitHub and the web on 18 December and GitHub again on 20 December 2026. We found no other tool that compares what AnTT read with Lean's export, or that tests the checkers in each run on the project's own proofs. Zulip and Discord were not searched. A tool may exist that we didn't find.

Rattle and AnTT are Anthropic's, and Lean and its checkers belong to their authors. None of them has seen or approved this program. What the manual says about AnTT's reader and translator we haven't reported to Rattle as of 20 December 2026.

## Licence

Text: CC BY 4.0. Code: Apache 2.0.

The function `antt` in `secondcheck.py` follows the steps of Rattle's `antt/mathlib/tools/run.sh` (Copyright 2026 Anthropic PBC, Apache 2.0). The `core-….bin` files hold only hashes, computed from the declarations of Lean's library (Apache 2.0). The fault behind `tests/Carry.lean` was found and explained by q5438722 in nanoda_lib #97. No file of Lean, Rattle or nanoda is included.
