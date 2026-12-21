#!/usr/bin/env python3
"""tests/mutants.py PROJECT WORK [NAME...]: do the tests notice? Breaks secondcheck in one place at a time, in a copy, and runs the cases that should then fail.
First it runs all of those unbroken, where they have to pass.
PROJECT is as for run.py, for Lean 4.35.0. WORK is a new folder. About nine minutes. Exit 0 if every break was noticed."""
import shutil, subprocess, sys, time
from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
D, project, R = Path(__file__).resolve().parent.parent, Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve(); only = sys.argv[3:]
if R.exists() and not (R / ".mutants").exists():
    sys.exit(f"{R} exists and isn't mine")
R.mkdir(parents=True, exist_ok=True); (R / ".mutants").touch()
V = [f"Quot in its proof, {n}" for n in ("z1", "z2", "z3", "B2", "B3")]; AF = [f"a definition after the fault, {n}" for n in ("last", "last2", "last3")]
ADD = [f"added names, {n}" for n in ("Quot first", "text first", "text after the fault", "Quot after the fault", "Quot beside the fault", "all")]
BACK = [f"Quot.lift beside the fault, {n}" for n in "bkp"]
TWIN = ["a lookalike name", "a lookalike name, AnTT alone", "a file that names things twice"]
M = {  # name: (file, was, now, cases near it)
 "core's own test says yes": ("core.py", '    with open(path, "rb") as f:\n        lines = f.readlines()\n', '    return "", "Nat.add"\n    with open(path, "rb") as f:\n        lines = f.readlines()\n', ["a comparison that sees nothing", "who made it"]),
 "reading back says yes": ("readback.py", "def agrees(x, name, text):\n", "def agrees(x, name, text):\n    return ''\n", ["a statement written wrongly", "two levels"]),
 "a changed export passes": ("secondcheck.py", 'if digest_of(work / "project.ndjson") != given:', "if False:", ["an export that changes"]),
 "ready: declared anywhere": ("secondcheck.py", "self.born.get(c, 1 << 60) < self.thm[name][0]", "c in self.born", ["Quot after the theorems"]),
 "a crash on the fault is fine": ("secondcheck.py", 'and not refuses(R[k]["fault"], target) else', 'and R[k]["fault"]["verdict"] in ("accepted", "refused") and not refuses(R[k]["fault"], target) else', ["killed on the fault", "killed on the fault, one of them"]),
 "nanoda alone will do": ("secondcheck.py", "and not stale and not cut and not hollow else 3", "and not stale and not cut else 3", ["nanoda alone", "a proof of False for nanoda, alone"]),
 "nanoda never counts": ("secondcheck.py", "if len(yes) == len(final) and set(yes) <= set(HOLES) else []", "", ["nanoda and another"]),
 "any panic is a refusal": ("secondcheck.py", "(?:assertion failed: self", "(?:|assertion failed: self", ["nanoda panics over a right one"]),
 "a place ends at the first chance": ("secondcheck.py", 'con-leche: invalid: .*?\\[at [\\w ]+? (\\S.*)', 'con-leche: invalid: .*?\\[at [\\w ]+? (\\S.*?)', ["a name like a place"]),
 "AnTT's every no is a refusal": ("secondcheck.py", "if (kind[1] not in MISFIT) if kind else", "if False if kind else", ["two universe variables under one name"]),
 "another statement passes": ("secondcheck.py", 'and what.startswith("statement")]', 'and 0]', ["another statement for AnTT"]),
 "a right proof for a fault": ("secondcheck.py", 'own = {**own, "value": put(', 'own = {**own, "was": put(', ["the fault", "a name like a place"]),
 "only for u ≥ 1": ("tie.py", "for which in range(1 << k if k else 0):", "for which in range(1 if k else 0):", ["false for Prop only", "false for Prop only, AnTT alone"]),
 "only one 0 at a time": ("tie.py", "for which in range(1 << k if k else 0):", "for which in [0, *(1 << j for j in range(k))] if k else []:", ["true for Prop too", "eight universe variables"]),
 "the 0 isn't put in": ("tie.py", "                        said[2 * i] = LZERO << 28\n", "                        pass\n", ["true for Prop too"]),
 "nobody looks at what was added": ("tie.py", 'return f"the theorem {n} with', 'f"the theorem {n} with', ["a 0 that isn't put in"]),
 "any number of universe variables": ("secondcheck.py", '> MOST_LEVELS), ""):', '> 99), ""):', ["nine universe variables"]),
 "asked for the theorem itself": ("secondcheck.py", "for w, said in forms.get(k, {k: n}).items()}", "for w, said in {k: n, **forms.get(k, {})}.items()}", ["true for Prop too"]),
 "nothing was written, no reason": ("secondcheck.py", "the drafts don't have each name once\" in last or", "nothing like it\" in last or", ["nothing written down"]),
 "the translator's reason is lost": ("secondcheck.py", 'f"{c}: {why[b]}" if c == "not translated" and b in why else c', "c", ["false for Prop only"]),
 "what AnTT read isn't compared": ("secondcheck.py", '    if said:\n        return end("no verdict", "reading the compiled files", said)\n', "", TWIN + ["one of them"]),
 "what AnTT read, the statement alone": ("tie.py", "            todo += said.used - done\n", "", ["what AnTT reads, changed"]),
 "its own test says yes": ("tie.py", "    if not seen:\n", "    if False:\n", ["AnTT's reading, never compared"]),
 "a mark on a function passes": ("tie.py", 'if "field" in d and not reads(d, value):', "if False:", ["a false mark", "a false mark on one of Lean's"]),
 "a mark on a casesOn passes": ("tie.py", 'if along(n) and not cases(n, along(n), value):', "if False:", ["a home-made casesOn"]),
 "no mark is right": ("tie.py", 'if "field" in d and not reads(d, value):', 'if "field" in d:', ["marks that Lean makes"]),
 "only a marked casesOn is looked at": ("tie.py", 'if k == "casesOn" and "ctors" in T', 'if k == "casesOn" and dump.decl[n]["aux"] and "ctors" in T', ["a casesOn without a mark, AnTT alone"]),
 "a casesOn's universes aren't looked at": ("tie.py", "levels = lambda: [", "levels = lambda: 1 or [", ["a casesOn with its universes in another order"]),
 "Lean's casesOn for a structure in Prop is unknown": ("tie.py", 'if len(own) == 1 and not T["numIndices"]', 'if 0 and not T["numIndices"]', ["an honest casesOn by hand"]),
 "no casesOn is right": ("tie.py", 'if along(n) and not cases(n, along(n), value):', 'if along(n):', ["marks that Lean makes"]),
 "a name that AnTT has passes": ("tie.py", "if MATHLIB.get(n) != told(dump.decl[n], tree)]", "if False]", ["a name that AnTT has itself", "an honest name that AnTT has itself", "an honest lemma that AnTT has itself"]),
 "a body that AnTT replaces passes": ("tie.py", "                bodies.append(n)\n", "                pass\n", ["a private name with a body of AnTT's", "an honest private lemma"]),
 "a lemma stops it too": ("tie.py", '(dump.decl[n]["kind"] == "thm") == lemma', "not lemma", ["an honest lemma that AnTT has itself", "an honest private lemma"]),
 "a lemma is no reason": ("secondcheck.py", "        if lemma:\n", "        if False:\n", ["a refusal that may be about a lemma"]),
 "asked for AnTT's own": ("secondcheck.py", "if built := [n for k, n in own.items() if k in table]:", "if built := []:", ["asked for a lemma that AnTT has itself"]),
 "names that look the same pass": ("tie.py", "if len(set(dump.names)) < len(dump.names):", "if False:", ["what AnTT reads, changed"]),
 "a nested type alone, no reason": ("secondcheck.py", ' or "there are no drafts in" in last', "", ["a nested type, alone"]),
 "lean gets the plain fault": ("secondcheck.py", "k == 'lean' and needs.get(tag) else", "k == 'lean' and tag == 'project' and needs.get(tag) else", ADD + V),
 "the fault may fail for any reason": ("secondcheck.py", ' and r["misfit"]\n', "\n", ["refused for another reason"]),
 "any misfit will do": ("secondcheck.py", r"argument has type\n\s*Prop → Prop\nbut", r"argument has type\n.*\nbut", ["refused for another misfit"]),
 "the fault has to be printed": ("secondcheck.py", r"|failed to pretty print expression .*\n)", ")", ["a statement that Lean can't print"]),
 "the fault without Quot": ("secondcheck.py", "x.ready(target, (False, True))", "False", V),
 "the fault without text": ("secondcheck.py", "extra = x.text and", "extra = False and", ["a statement that needs text"]),
 "lean gets the plain project": ("secondcheck.py", "k == 'lean' and needs.get(tag) else", "k == 'lean' and tag == 'fault' and needs.get(tag) else", ADD + ["Quot.lift without Quot"]),
 "both additions always": ("secondcheck.py", "risk = {n: tuple(n in kind for kind in kinds) for", "risk = {n: (True, True) for", ADD),
 "the fault not needed": ("secondcheck.py", 'return "the wrong proof" if', 'return "" if', ["one takes the fault", "all take the fault"]),
 "refusal anywhere will do": ("secondcheck.py", '(not r["at"] or loose(r["at"]) == loose(name))', "True", ["one takes the fault"]),
 "the fault counts always": ("secondcheck.py", 'judged = [k for k in kernels if R[k]["project"]["verdict"] == "accepted"]', "judged = kernels", ["a notice, declined", "false", "sorry"]),
 "stale or not, up to date": ("secondcheck.py", '("Those may be older: see the top of this report." if stale else ', '("" if 0 else ', ["stale"]),
 "odd axioms unseen": ("secondcheck.py", "        return sorted(odd & done)", "        return []", ["hidden axiom", "sorry"]),
 "an unread statement passes": ("secondcheck.py", "and not stale and not cut and not hollow", "and not stale and not hollow", ["too long to write out"]),
 "the reason is lost": ("secondcheck.py", "lines[at:][:2] if", "lines[at:][:1] if", ["a refusal with its reason"]),
 "the Lean isn't compared": ("secondcheck.py", "if same.result() != OFFICIAL:", "if False:", ["an altered Lean"]),
 "unseen letters in names pass": ("secondcheck.py", "    if x.unsafe:\n", "    if False:\n", ["a line break in a name", "a letter that shows nothing"]),
 "levels always left out": ("secondcheck.py", "us = [] if told[c, count] else us", "us = []", ["two levels"]),
 "printing first": ("secondcheck.py", "    R = {k: {} for k in kernels}\n", '    p.run(["lean", ask])\n    R = {k: {} for k in kernels}\n', ["rewrites the export"]),
 "nothing under a statement is looked at": ("secondcheck.py", "        said, copies = vouched(", "        said, copies = '', vouched(", ["swapped rules", "swapped rules, AnTT alone", "a wrong flag", "no sense: sub"]),
 "syntax may stand in a statement": ("tie.py", "    if said.other:\n", "    if False:\n", ["all syntax is one, AnTT alone", "two pieces of syntax are one", "two proofs, each for one checker"]),
 "only the real Lean.Syntax counts": ("tie.py", 'if k and parts[k - 1] == "_hyg":', "if False:", ["all numbers are one"]),
 "second copies aren't looked at": ("Types.lean", "whole.header.moduleData.flatMap fun d => others env d.constants", "(#[] : Array ConstantInfo)", ["two proofs, the first is none"]),
 "any second copy that differs is bad": ("Types.lean", "if c matches .axiomInfo _ then .error", "if true then .error", ["two right proofs"]),
 "what only AnTT saw isn't looked at": ("tie.py", "beside += [unshow(n) for n in dump.decl if n not in have]", "beside += []", ["two proofs, the first from an axiom", "two proofs, the first from a falsehood"]),
 "any axiom that only AnTT saw passes": ("Types.lean", '| throw "it is an axiom"\n', '| return made\n', ["two proofs, the first from an axiom"]),
 "the second look: its own test says yes": ("secondcheck.py", ' or r["beside"] != beside:', ":", ["what only AnTT saw, left out"]),
 "a name may look like another": ("Types.lean", "    if blurred n then return some", "    if false then return some", ["an axiom that looks like a theorem"]),
 "the second look takes everything": ("Types.lean", "| .ok _ => pure made | .error e => throw (why e)", "| .ok _ => pure made | .error _ => pure made", ["two proofs, the first is none", "two right proofs"]),
 "recursors aren't compared": ("Types.lean", "  | .recInfo a, .recInfo b => a == b\n", "  | .recInfo _, .recInfo _ => true\n", ["swapped rules, AnTT alone", "a true one by those rules"]),
 "types: its own test says yes": ("secondcheck.py", '    if not r or r["missed"] or', "    if not r or", ["a change of a type that it misses"]),
 "types: never counted": ("secondcheck.py", 'or r["under"] != under or', "or", ["what stands under it, left out"]),
 "any list of fields passes": ("tie.py", 'if "fields" in d and [len(', 'if "fields" in d and 0 and [len(', ["a wrong list of fields"]),
 "unsafe or partial passes": ("tie.py", "    if said.loose:\n", "    if False:\n", ["a thing marked partial"]),
 "a name that AnTT splits by passes": ("tie.py", "(n in table or n in SPLITS)", "n in table", ["a lemma that AnTT splits by"]),
 "Mathlib's own is another": ("tie.py", '"by_cases": "065dcad3cd907e9a"', '"by_cases": ""', ["declined for something else"]),
 "out of stack is a refusal": ("secondcheck.py", "|deep recursion|", "|", ["too deep for Lean"]),
 "one of con-leche's words is lost": ("secondcheck.py", "(?:not implemented yet|declined):", "not implemented yet:", ["on a constant marked partial"]),
 "con-leche's other word is lost": ("secondcheck.py", "(?:not implemented yet|declined):", "declined:", ["a notice, declined"]),
 "out of time is a failure": ("secondcheck.py", '["verdict"] == "no verdict (time limit)" else "failed"', '["verdict"] == "" else "failed"', ["out of time on the fault", "out of time on the false one"]),
 "AnTT's time limit is unseen": ("secondcheck.py", "        if code is None: over.append(stage)\n", "", ["AnTT out of time"]),
 "the copy's name is taken to be free": ("Types.lean", """then free env (n ++ "'") else .mkSimple n""", "then .mkSimple n else .mkSimple n", ["named like this program's copies"]),
 "a statement needn't make sense": ("Types.lean", "    if asked n then\n      let [t] ← anew [v.type] | return\n", "    if asked n then\n      let [_] ← anew [v.type] | return\n      let t := mkConst ``True; vouch stored asked ``True\n", ["no sense: sub"]),
 "a theorem under a statement needn't have a proof": ("Types.lean", "    if asked n then\n", "    if true then\n", ["no sense: leans"]),
 "what a file says of an expression is believed": ("Types.lean", "    let (es, needs) ← made (es.mapM afresh)\n", "    let needs := ((es.mapM afresh).run {}).2.needs\n", ["no sense, by a universe that the file hides"]),
 "what a file says of an expression isn't compared": ("Types.lean", "  unlessSame (r.data == e.data)\n", "", ["rules stored oddly"]),
 "what a file says of a universe isn't compared": ("Types.lean", "  unlessSame (r.data == l.data)\n", "", ["two proofs, the first stored oddly"]),
 "a name's hash isn't compared": ("Types.lean", "  unlessSame (r.hash == n.hash)\n", "", ["stored oddly: named"]),
 "a number is taken as it is stored": ("Types.lean", "  unlessSame (m == n); return m", "  return n", ["stored oddly: one", "stored oddly: three", "stored oddly: inside"]),
 "a word is taken as it is stored": ("Types.lean", "  unlessSame (w == s); return w", "  return s", ["stored oddly: named", "sense"]),
 "a type's rules may be stored in any form": ("Types.lean", "      discard (made (outline d) m)\n", "", ["rules stored oddly"]),
 "a second copy may be stored in any form": ("Types.lean", "if odd.isNone && twice.contains c.name then", "if false && twice.contains c.name then", ["two proofs, the first stored oddly"]),
 "the sense of a statement: its own test goes unheard": ("Types.lean", "if refused new c == right then missed := missed.push new", "if refused new c == right then pure ()", ["a statement without sense that it misses"]),
 "found again by what it looks like": ("Types.lean", "ptrAddrUnsafe e", "e.hash.toUSize", ["stored oddly, after a right one: level", "stored as Lean does, twice"]),
 "a variable's name isn't looked at": ("Types.lean", ".forallE (← named n)", ".forallE n", ["stored oddly, after a right one: binder"]),
 "what a second copy needs isn't looked at": ("Types.lean", "    let made ← first needs\n    match", "    let _ := needs\n    match", ["two right proofs"]),
 "an axiom may say anything": ("Types.lean", "t.instantiateLevelParams us [.param `u] == says do throw", "(t == t || says == t) do throw", ["two right proofs"]),
 "a proof may stand on itself": ("Types.lean", "if needs.contains c.name then throw", "if false then throw", ["a proof that is its own reason"]),
 "a home-made recOn passes": ("tie.py", 'or k == "recOn" and', 'or k == "" and', ["a home-made recOn"]),
 "the controls get the project's Mathlib": ("secondcheck.py", "has_mathlib = not extra and any(", "has_mathlib = any(", ["a Mathlib with a name of the controls"]),
 "theorems go by their own names in AnTT's script": ("secondcheck.py", 'number = {w: f"{stem}-{i}" for i, w in enumerate(own, 1)}', "number = {w: w for w in own}", ["a theorem that AnTT's script knows by name", "names that are no files' names", "another's file"]),
 "a number may be another theorem's name": ("secondcheck.py", "while any(stem in str(part) for parts in taken for part in parts) or any(stem in w for w in written):", "while False:", ["a number that is another theorem's name"]),
 "a binder may be of any kind": ("Types.lean", "    | .forallE n t b i => do unlessSame (kind i < 4); pure", "    | .forallE n t b i => do pure", ["stored oddly: a binder"]),
 "a let may have any mark": ("Types.lean", "unlessSame (mark d < 2); ", "", ["stored oddly: a let"]),
 "a folded statement passes": ("secondcheck.py", 'what.startswith("statement")', 'what == "statement"', ["another statement for AnTT, folded"]),
 "what isn't found is fine": ("secondcheck.py", "if lost := [n for n in same if same[n] is None]:", "if lost := []:", ["what AnTT proved isn't found"]),
 "any module's name will do": ("secondcheck.py", "    if not parse(o.module):\n", "    if False:\n", ["no module's name"]),
 "a time below 0 isn't read": ("secondcheck.py", r"^\[-?\d+ s\] \d+ of", r"^\[\d+ s\] \d+ of", ["a clock that steps back"]),
 "memory that wasn't measured is 0": ("secondcheck.py", "if j.get('MB') else 'not measured'", "if 'MB' in j else 'not measured'", ["out of time"]),
 "memory up to the time limit is all of it": ("secondcheck.py", "('at least ' if 'time limit' in j['verdict'] else '')", "''", ["AnTT out of time"]),
 "names in the drafts aren't looked at": ("secondcheck.py", " or any(stem in w for w in written):", ":", ["a theorem called like this program's numbers"]),
 "a recOn in Prop: its universes aren't counted": ("tie.py", 'if not R or len(us) != len(R["levelParams"]):', "if not R:", ["a recOn in Prop without its universes", "a casesOn in Prop with one universe of two"]),
 "a recOn in Prop: what it takes apart isn't looked at": ("tie.py", '            if at is None or back[at][:2] != (CONST, t) or [back[y] for y in back[back[at][2]][1:]] != [(LPARAM, u) for u in us[len(us) - len(mine):]] or [var(y) for y in ys] != list(range(p, 0, -1)):\n                return False\n', "", ["a recOn in Prop that takes apart a number"]),
 "what it was made along with isn't looked at": ("Types.lean", "  | .thmInfo v => v.all | .defnInfo v => v.all | .opaqueInfo v => v.all | _ => []", "  | _ => []", ["made along with a forged name: a definition", "made along with a forged name: a theorem"]),
 "any hint will do": ("Types.lean", "  unlessSame (hinted h); return match", "  return match", ["a hint that Lean never makes"]),
 "a mark that Lean never makes is taken for safe": ("Types.lean", "| .defnInfo v => safety v.safety == 1 |", "| .defnInfo v => safety v.safety != 0 && safety v.safety != 2 |", ["a definition marked 3, the comparison blind to it"]),
 "a module's list isn't compared with what it stores": ("Types.lean", "    unless d.constants[i]?.any (·.name == n) do return some (n, listed)\n", "", ["a name stored otherwise than listed"]),
 "the form of a module's names isn't looked at": ("Types.lean", "  if (rebuilt (all.forM fun n => discard (named n))) matches .error _ then", "  if false then", ["a name that is no word, listed so"]),
 "a universe is built anew each time it is met": ("Types.lean", "  if let some (_, r) := (← get).levels[spot l]? then return r\n", "", ["a universe of eight million maxes, shared"]),
 "an axiom may have more universes": ("Types.lean", "us.length == (if v.name == ``propext then 0 else 1) && ", "", ["two right proofs"]),
 "false theorem not needed": ("secondcheck.py", 'return "the false theorem"', 'return ""', ["killed on the false one"]),
 "true theorem not needed": ("secondcheck.py", 'return "the true theorem"', 'return ""', ["killed on the true one"]),
}
def run(name, i, cases):
    d = R / f"{i}"; f, was, now, near = M[name] if name else ("secondcheck.py", "def main():", "def main():", []); shutil.rmtree(d, ignore_errors=True); shutil.copytree(D, d, ignore=shutil.ignore_patterns("reports-*", "__pycache__"))
    for x in (d, *d.rglob("*")):
        x.chmod(0o755)
    t = (d / f).read_text("utf-8")
    if t.count(was) != 1: return f"{t.count(was)} places"
    (d / f).write_text(t.replace(was, now), "utf-8")
    r = subprocess.run([sys.executable, d / "tests/run.py", project, R / f"w{i}", *cases], capture_output=True, text=True)
    return [x[5:].rsplit(", ", 1)[0] for x in r.stdout.splitlines() if x.startswith("FAIL")] if "as expected" in r.stdout else "it didn't run: " + (r.stdout + r.stderr)[-300:]
if lost := [n for n, (f, was, _, _) in M.items() if (D / f).read_text("utf-8").count(was) != 1]:
    sys.exit(f"these have no place of their own in the program any more, so they would break nothing: {lost}")
chosen = [(i, n) for i, n in enumerate(M) if not only or n in only]
if bad := run("", "whole", sorted({x for _, n in chosen for x in M[n][3]})):
    sys.exit(f"nothing was broken yet, and these cases fail already: {bad}")
def one(a):
    i, name = a; t = time.time(); got = run(name, i, M[name][3])
    print(f"{'NOTICED' if got and isinstance(got, list) else 'missed '} {name}: {got}, {time.time() - t:.0f} s", flush=True); return name if not got or not isinstance(got, list) else None
with ThreadPoolExecutor(3) as ex: left = [x for x in ex.map(one, chosen) if x]
print("not noticed:", ", ".join(left) or "none"); sys.exit(1 if left else 0)
