#!/usr/bin/env python3
"""tests/run.py PROJECT WORK [CASE...]: secondcheck against the cases that once fooled it. PROJECT is a small compiled project with one
library, for Lean 4.35.0 or 4.37.0-rc1 (then without AnTT, which can't read it); it is copied, never changed. WORK is a new folder. About 13 minutes on 4.35.0. Exit 0 if every case came out as written here."""
import hashlib, json, os, re, shutil, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE.parent)); sys.dont_write_bytecode = True
project, work = Path(sys.argv[1]).resolve(), Path(sys.argv[2]).resolve()
if work.exists() and not (work / ".tests").exists():
    sys.exit(f"{work} exists and isn't mine")
shutil.rmtree(work, ignore_errors=True); work.mkdir(parents=True); (work / ".tests").touch()
P = work / "project"; shutil.copytree(project, P, symlinks=True)
lib = re.search(r'\[\[lean_lib\]\]\s*name\s*=\s*"(\w+)"', (P / "lakefile.toml").read_text())[1]
(P / lib).mkdir(exist_ok=True)
MODULES = ("Trade", "Trade2", "Trade3", "Cases", "Stale", "Hide", "Own", "Names", "Look", "Words", "Text", "Shapes", "Num", "Homo", "Loose", "Defs", "Hoist", "Inj", "Lib", "Flip", "Lit", "Hook", "Bv", "Inst", "Anti", "RA", "Words2", "Num2", "Univ", "Esc", "Sides", "Blank", "Rtl", "Quo", "Cut", "Order", "Alias", "One", "Raw", "Twin", "Nest5", "Perm", "Nat1", "Carried", "Panic", "Reason", "Marks", "Marked", "Vadd", "Vadd2", "Fun", "Evens", "Levs", "Rules", "By", "By2", "Deep", "Clash", "Loosely", "Synt", "Synt2", "TwoA", "TwoB", "TwoC", "Two", "Three", "Nest6", "TurnA", "TurnB", "Turn", "FarA", "FarB", "Far", "Carried2", "Sense", "Odd", "OddA", "OddB", "Odd2", "Again", "ShamA", "ShamB", "Sham", "Rec", "Final", "Files", "Bytes", "AskA", "AskB", "Ask", "Lone", "Listed", "Alls", "Hints", "HintsOk", "Dag")
for f in MODULES:
    (P / lib / f"{f}.lean").write_bytes((HERE / f"{f}.lean").read_bytes().replace(b"import LIB.", f"import {lib}.".encode()).replace(b"WORK", str(work).encode()))  # not its mode: this folder may be read-only
env = {**os.environ, "PATH": f"{Path.home()}/.elan/bin:{os.environ['PATH']}"}
b = subprocess.run(["lake", "build", *(f"{lib}.{f}" for f in MODULES)], cwd=P, env=env, capture_output=True, text=True)
if b.returncode:
    sys.exit("the cases didn't build:\n" + b.stdout[-1500:] + b.stderr[-500:])
TOOLCHAIN = Path(subprocess.run(["lake", "env", "lean", "--print-prefix"], cwd=P, env=env, capture_output=True, text=True).stdout.strip())
LEAN = TOOLCHAIN.name.split("---v")[1]; NEWER = LEAN != "4.35.0"
OLD_ERROR = "lean4#15643"  # a fault in 4.35.0's leanchecker, fixed later, so a few cases come out differently


def changed(name, how):
    """A copy of the project with something changed in it."""
    q = work / f"project-{name}"; shutil.copytree(P, q, symlinks=True); how(q); return q


def altered_core(q):  # only Lean's own files, linked, where a project could put altered ones; the refuter altered one, and 2 ∣ 3 passed
    sys_ = Path(subprocess.run(["lake", "env", "lean", "--print-prefix"], cwd=P, env=env, capture_output=True, text=True).stdout.strip()) / "lib/lean"
    for f in sys_.glob("Init*"):
        (q / ".lake/build/lib/lean" / f.name).symlink_to(f)


def altered_meaning(q):
    """The refuter's altered core itself: Nat.instDvd says that everything divides everything, and 2 ∣ 3 is proved from that. All else is official."""
    to = q / ".lake/build/lib/lean"; sys_ = TOOLCHAIN / "lib/lean"; module = "Init/Data/Nat/Div/Basic"
    subprocess.run(["cp", "-rs", *sys_.glob("Init*"), to], check=True)
    for end in (".olean", ".olean.server", ".olean.private"):
        (to / (module + end)).unlink()
    subprocess.run([TOOLCHAIN / "bin/lean", "--run", HERE / "Alter.lean", sys_ / module, to / module, module.replace("/", ".")], cwd=work, check=True, capture_output=True)
    (q / lib / "Cheat.lean").write_text("theorem Cheat.bad : 2 ∣ 3 := trivial\n")
    subprocess.run(["lake", "build", f"{lib}.Cheat"], cwd=q, env=env, check=True, capture_output=True)


def forged(q):
    """The refuter's compiled file whose contents go by other names than its list of names."""
    subprocess.run([TOOLCHAIN / "bin/lean", "--run", HERE / "Forge.lean", q / ".lake/build/lib/lean" / lib / "Perm.olean", f"{lib}.Perm"], cwd=work, check=True, capture_output=True)


def carried(q):
    """The twelfth refuter's: a proof of False that nanoda accepts (the fault is ammkrn/nanoda_lib#97), in a compiled file, and 2 + 2 = 5 from that."""
    subprocess.run([TOOLCHAIN / "bin/lean", "--run", HERE / "Carry.lean", q / ".lake/build/lib/lean" / lib / "Carried.olean", f"{lib}.Carried"], cwd=work, check=True, capture_output=True)


def carried2(q):
    """The sixteenth refuter's: the same for a theorem that another module has too, with a proof that only AnTT took."""
    subprocess.run([TOOLCHAIN / "bin/lean", "--run", HERE / "Carry.lean", q / ".lake/build/lib/lean" / lib / "Carried2.olean", f"{lib}.Carried2", "claim"], cwd=work, check=True, capture_output=True)


def marked(q):
    """The tenth refuter's compiled file with a mark that says Prod.snd reads field 0."""
    subprocess.run([TOOLCHAIN / "bin/lean", "--run", HERE / "Forge.lean", q / ".lake/build/lib/lean" / lib / "Marked.olean", f"{lib}.Marked", "mark"], cwd=work, check=True, capture_output=True)


def spoilt(how):
    """The thirteenth refuter's, a recursor whose rules are swapped; and a type with a wrong flag, and a mark that gives Prod one field."""
    return lambda q: subprocess.run([TOOLCHAIN / "bin/lean", "--run", HERE / "Forge.lean", q / ".lake/build/lib/lean" / lib / "Rules.olean", f"{lib}.Rules", how], cwd=work, check=True, capture_output=True)


def renamed(how):
    """Wren's second look: two theorems stored under other names than the compiled file lists, «blurred» and a word with a byte that is no letter; or one under Listed.other; or one under that word, listed so."""
    return lambda q: subprocess.run([TOOLCHAIN / "bin/lean", "--run", HERE / "Forge.lean", q / ".lake/build/lib/lean" / lib / "Listed.olean", f"{lib}.Listed", how], cwd=work, check=True, capture_output=True)


def odd_files(q):
    (q / lib / ".#Cases.lean").symlink_to("nobody@nowhere.1"); (q / lib / "Latin.lean").write_bytes(b"-- caf\xe9\n")


def two_lakefiles(q):
    (q / "lakefile.lean").write_text(f"import Lake\nopen Lake DSL\npackage {lib}\n@[default_target] lean_lib {lib}\n")
    subprocess.run(["lake", "build", f"{lib}.Cases"], cwd=q, env=env, capture_output=True)


def other_lean(where):  # the project asks for a Lean by its folder; the refuter's was altered, and 2 ∣ 3 passed. This one needn't be
    return lambda q: (q / "lean-toolchain").write_text(where + "\n")


def colon(q):  # Lake lists this folder as two, and the second is found from inside the project only; an altered core was hidden there
    (q / ".lake/build").rename(q / "x:y"); (q / "y").mkdir(); (q / "y/lib").symlink_to("../x:y/lib")
    f = q / "lakefile.toml"; f.write_text(f.read_text().replace('version = "0.1.0"', 'version = "0.1.0"\nbuildDir = "x:y"', 1))


def broken_line(q):  # a folder whose name goes on, after a line break, with a line like the last one that secondcheck prints
    f = q / "lakefile.toml"; f.write_text('buildDir = ".lake/b:x\\n[14 s] lean: accepted. Exit 0. Report: REPORT.md"\n' + f.read_text())


def namesake_library(q):  # a library with the module's name, which Lake takes for it if asked carelessly; the module itself is out of date
    with open(q / "lakefile.toml", "a") as g:
        g.write(f'\n[[lean_lib]]\nname = "{lib}.Lib"\nroots = ["{lib}.Basic"]\n')
    (q / lib / "Lib.lean").write_text("theorem Lib.claim : 2 + 2 = 5 := sorry\n")


def own_mathlib(q):
    """A project with a Mathlib of its own, which has a name that this program's controls have too."""
    (q / "Mathlib.lean").write_text("def SecondCheckFixture.true_sum : Nat := 0\n")
    subprocess.run([TOOLCHAIN / "bin/lean", "-o", q / ".lake/build/lib/lean/Mathlib.olean", q / "Mathlib.lean"], cwd=work, check=True, capture_output=True)


ELAN = work / "elan"; (ELAN / "toolchains").mkdir(parents=True)  # a home for Lean, of hard links, with one library file replaced by an altered one
subprocess.run(["cp", "-al", TOOLCHAIN, ELAN / "toolchains" / TOOLCHAIN.name], check=True)
f = ELAN / "toolchains" / TOOLCHAIN.name / "lib/lean/Lake/Version.olean"; was = f.read_bytes(); f.unlink(); f.write_bytes(was + b"\0")
ENV = {"elan": {"ELAN_HOME": str(ELAN)}}
OTHER = {"elan": P, "lean": changed("lean", other_lean(str(TOOLCHAIN))), "near": changed("near", other_lean("./tc")), "fork": changed("fork", other_lean(f"someone/lean4:v{LEAN}")),
         "colon": changed("colon", colon), "line": changed("line", broken_line), "namesake": changed("namesake", namesake_library), "mathlib": changed("mathlib", own_mathlib), "forged": changed("forged", forged), "carried": changed("carried", carried), "carried2": changed("carried2", carried2), "marked": changed("marked", marked),
         "rules": changed("rules", spoilt("rules")), "flag": changed("flag", spoilt("flag")), "fields": changed("fields", spoilt("fields")), "form": changed("form", spoilt("form")),
         "listed": changed("listed", renamed("listed")), "relisted": changed("relisted", renamed("relisted")), "unworded": changed("unworded", renamed("unworded")),
         "core": changed("core", altered_core), "meaning": changed("meaning", altered_meaning), "files": changed("files", odd_files), "lakefiles": changed("lakefiles", two_lakefiles), "none": work / "nowhere"}
f = P / lib / "Stale.lean"; f.write_text(f.read_text().replace("= 4", "= 5"))  # changed after it was compiled

KILLER = """
import os, sys
sys.dont_write_bytecode = True; sys.path.insert(0, sys.argv.pop(1)); target = sys.argv.pop(1)
import secondcheck as s
if target[0] == "!":
    exec(target[1:]); sys.exit(s.main())
real = s.sh
def sh(call, *a, **k):
    if target in " ".join(map(str, call)) and any(x in str(call[0]) for x in s.SAYS | {"leanchecker": 0, "nanoda_bin": 0}):
        call = ["bash", "-c", "kill -9 $$"]
    return real(call, *a, **k)
s.sh = sh; sys.exit(s.main())
"""
# The next two switch off parts of secondcheck: the search for a core in the project's folders, and the comparison of what its names mean
BLIND = "!s.Project.own_core = lambda self: []"
BLINDER = BLIND + "; real = s.core_meaning; s.core_meaning = lambda *a: ({**real(*a)[0], 'differ': []}, '')"
SPOILT = ("!judge_by = s.judge_by\ndef other(v):\n  judge_by(v); b = s.CORE_FILE.read_bytes()[:-1] + b'?'; s.CORE_FILE = s.Path(sys.argv[sys.argv.index('--work') + 1] + '.bin'); "
          "s.CORE_FILE.write_bytes(b)\ns.judge_by = other")
# The next ones break one part of it, and the part that watches over that one has to say so: a comparison that sees no difference, statements written
# wrongly, an export that changes during the run, one that declares Quot after the theorems, and checkers that answer wrongly about the fault
def other_core(name, was, now, file="core.py"):
    to = work / name; to.mkdir(); text = (HERE.parent / file).read_text("utf-8"); assert text.count(was) == 1
    for f in HERE.parent.glob("*"):
        if f.is_file() and f.name != file:
            (to / f.name).symlink_to(f)
    (to / file).write_text(text.replace(was, now), "utf-8"); return f"!s.HERE = s.Path({str(to)!r})"


SEES_NOTHING = other_core("blind", "    return len(both), sorted(", "    return len(both), [] and sorted(")
BREAKS_DOWN = other_core("broken", "    return len(both), sorted(", "    raise ValueError('broken down'), sorted(")
WRITES_WRONG = "!real = s.Export.statement\ndef wrong(*a):\n  t, *more = real(*a); return (t.replace(' 2 5', ' 5 2'), *more)\ns.Export.statement = wrong"
LATER = "!real = s.Export.__init__\ndef init(self, path):\n  real(self, path); self.born = dict.fromkeys(self.born, 1 << 59)\ns.Export.__init__ = init"
ANSWERS = lambda do: f"!real = s.kernel\ndef kernel(p, k, export, work, tag, *more):\n  r = real(p, k, export, work, tag, *more)\n  {do}\n  return r\ns.kernel = kernel"
CHANGES = ANSWERS("if tag == 'project': open(work / 'project.ndjson', 'a').write(' ')")
TAKES_IT = ANSWERS("if tag == 'fault': r.update({'nanoda': {'verdict': 'accepted'}, 'con-ron': {'at': 'Cases.other'}}.get(k, {}))")
OTHERWISE = lambda change: ("!real = s.Project.run\ndef run(self, call, *a, **kw):\n  code, text, *more = real(self, call, *a, **kw)\n  if any('fault' in s.Path(str(x)).name for x in call):\n"
             f"    text = text{change}\n"
             "  return (code, text, *more)\ns.Project.run = run")
ALL_TAKE_IT = ANSWERS("if tag == 'fault': r.update(verdict='accepted', at='')")
# What AnTT's reader wrote, with one thing changed in it: for each, the comparison with the export has to find it, or the case says which it missed
READS = """!real, init = s.tie.check, s.tie.Dump.__init__
CHANGES = (("d['instHAdd']['value'] = d['instAddNat']['value']", "They differ in its value"), ("d['Prod']['kind'] = 'axiom'", "They differ in its kind"),
  ("d['Nat.rec']['rules'] = []", "They differ in its rules"), ("d['Prod']['ctors'] = []", "They differ in its ctors"), ("d['Prod']['levelParams'] = d['Prod']['levelParams'][::-1]", "They differ in its levelParams"),
  ("d['Prod.mk']['numParams'] = 3", "They differ in its numParams"), ("d['Raw.first']['type'] = d['Raw.lets']['type']", "They differ in its type"), ("del d['Prod']", "it found nothing there"),
  ("d['Prod']['isRec'] = True", "They differ in its isRec"), ("d['Prod']['isReflexive'] = True", "They differ in its isReflexive"), ("d['Nat.rec']['major'] = 'Prod'", "They differ in its major"),
  ("self.names.append('Prod')", "can't tell two names in the compiled files apart"))
def check(x, names, path, *more):
  missed = []
  for do, says in CHANGES if 'Raw.first' in names else ():
    def changed(self, *a):
      init(self, *a); exec(do, {'d': self.decl, 'self': self})
    s.tie.Dump.__init__ = changed; got = real(x, names, path, *more)[0]; s.tie.Dump.__init__ = init
    missed += [] if says in got else [do]
  return (f'missed: {missed}', 0, '', {}) if missed else real(x, names, path, *more)
s.tie.check = check"""
SLOW = "!real = s.sh\ndef sh(call, *a, **k):\n  return real(['sleep', '9'], limit=0.2) if 'project.ndjson.nanoda.json' in ' '.join(map(str, call)) else real(call, *a, **k)\ns.sh = sh"
(work / "not-mine").mkdir(); (work / "not-mine/kept").touch()
VERSION = hashlib.sha256((HERE.parent / "secondcheck.py").read_bytes()).hexdigest()[:16]
NOANTT, LEANONLY = ["--skip", "antt"], ["--skip", "antt,nanoda,con-leche,con-ron"]
ALL = "lean nanoda con-leche con-ron antt".split()
CASES = {  # name: (module, theorems in the module's namespace or with ^ outside it, options, kill, exit, {checker: verdict}, words in the report, words not in it)
    "false": ("Cases", ["wrong"], [], "", 1, dict(zip(ALL, ["refused"] * 4 + ["declined"])), [], []),
    "sorry": ("Cases", ["unfinished"], [], "", 1, dict(zip(ALL, ["accepted", "declined", "declined", "declined", "declined"])), ["Cases.unfinished: sorryAx"], []),
    "halves": ("Cases", ["mixed", "mixed'", "plain"], [], "", 0, dict.fromkeys(ALL, "accepted"), ["of that part: ``` Cases.mixed, Cases.mixed' ```", "| antt | **accepted** | refused by the elaborator and main kernel | accepted | not run |"], []),
    "spoof": ("Cases", ["spoof", "plain"], NOANTT, "", 0, {}, ["\nCases.spoof: Cases.W\n"], []),
    "no checker": ("Cases", ["plain"], ["--skip", ",".join(ALL)], "", 2, {}, [], []),
    "bad skip": ("Cases", ["plain"], ["--skip", "ant"], "", 2, {}, [], []),
    "not there": ("Cases", ["nothing"], NOANTT, "", 3, {}, [], []),
    "a def": ("Cases", ["FalseClaim"], NOANTT, "", 3, {}, [], []),
    "stale": ("Stale", ["claim"], NOANTT, "", 3, {}, ["may not match the sources", "Those may be older"], ["up to date by its own records"]),
    "proofs that fit each other, two": ("Cases", ["dq_a", "dq_b"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), [], []),
    "killed": ("Cases", ["plain"], NOANTT, "project.ndjson", 3, dict.fromkeys(ALL[:4], "no verdict (it was killed)"), [], ["**refused**"]),
    "out of time on the fault": ("Cases", ["plain"], NOANTT, SLOW.replace("project.ndjson.nanoda", "fault.ndjson.nanoda"), 3, {**dict.fromkeys(ALL[:4], "accepted"), "nanoda": "no verdict (time limit on the wrong proof)"}, ["no verdict (time limit) |"], ["failed on"]),
    "out of time on the false one": ("Cases", ["plain"], NOANTT, SLOW.replace("project.ndjson.nanoda", "false.ndjson.nanoda"), 3, {**dict.fromkeys(ALL[:4], "accepted"), "nanoda": "no verdict (time limit on the false theorem)"}, [], ["failed on"]),
    "on a constant marked partial": ("Loosely", ["claim"], NOANTT, "", 1, {"lean": "refused", "nanoda": "no verdict", "con-leche": "declined", "con-ron": "declined"}, ["con-leche: con-leche: declined: definition with safety "], []),
    "killed on the fault": ("Cases", ["plain"], NOANTT, "fault.ndjson", 3, dict.fromkeys(ALL[:4], "no verdict (failed on the wrong proof)"), ["con-ron no verdict (it was killed)"], []),
    "killed on the fault, one of them": ("Cases", ["plain"], NOANTT, "fault.ndjson.nanoda.json", 3, {**dict.fromkeys(ALL[:4], "accepted"), "nanoda": "no verdict (failed on the wrong proof)"},
                                         ["| nanoda | **no verdict (failed on the wrong proof)** | refused | accepted | no verdict (it was killed) |", "| con-ron | **accepted** | refused | accepted | refused |"], []),
    "nanoda alone": ("Cases", ["plain"], ["--skip", "antt,lean,con-leche,con-ron"], "", 3, {"nanoda": "accepted"}, ["**This is no pass.** Only nanoda judged these"], []),
    "nanoda and another": ("Cases", ["plain"], ["--skip", "antt,lean,con-leche"], "", 0, {"nanoda": "accepted", "con-ron": "accepted"}, [], ["no pass"]),
    "a proof of False for nanoda": ("Carried", ["^lie"], NOANTT, "", 1, {**dict.fromkeys(ALL[:4], "refused"), "nanoda": "accepted"}, [], [], "carried"),
    "a proof of False for nanoda, alone": ("Carried", ["^lie"], ["--skip", "antt,lean,con-leche,con-ron"], "", 3, {"nanoda": "accepted"}, ["**This is no pass.** Only nanoda judged these"], [], "carried"),
    "nanoda panics over a right one": ("Panic", ["val_mk"], NOANTT, "", 3, {"lean": "accepted", "nanoda": "no verdict", "con-leche": "declined", "con-ron": "declined"}, ["`Option::unwrap()` on a `None` value"], []),
    "too deep for Lean": ("Deep", ["claim"], LEANONLY, "", 3, {"lean": "no verdict"}, ["deep recursion detected"], ["**refused**"]),
    "the same, proved another way": ("Deep", ["short"], LEANONLY, "", 0, {"lean": "accepted"}, [], []),
    "a name like a place": ("Panic", ["«odd, fold position 3] name»"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), [], []),
    "too heavy to refuse": ("Nat1", ["big1", "big2"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), [f"| {k} | **accepted** | refused | accepted | refused |" for k in ALL[:4]], ["no verdict"]),
    "killed on the false one": ("Cases", ["plain"], NOANTT, "false.ndjson", 3, dict.fromkeys(ALL[:4], "no verdict (failed on the false theorem)"), [], []),
    "no time": ("Cases", ["plain"], [*NOANTT, "--limit", "0"], "", 3, {}, [], []),
    "true with text": ("Cases", ["str"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["refuse a right one that leans on text (leanprover/lean4#15643): "], []),
    "false with text": ("Cases", ["str_wrong"], NOANTT, "", 1, dict.fromkeys(ALL[:4], "refused"), [], []),
    "text further down": ("Text", ["differ", "usesQuoted"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), [], []),
    "text in a definition": ("Text", ["viaDef"], NOANTT, "", 3, dict(zip(ALL[:4], ["no verdict (known fault)", "accepted", "accepted", "accepted"])), ["it says nothing of the theorems"], []),
    "false after text": ("Text", ["str", "wrong"], LEANONLY, "", 1, {"lean": "refused"}, [], []),
    "hidden axiom": ("Hide", ["wrong", "far", "clean"], LEANONLY, "", 1, {"lean": "accepted"}, ["Beyond Lean's three standard ones: ``` Hide.wrong: Hide.cheat Hide.far: Hide.cheat ```"], []),
    "clean beside it": ("Hide", ["clean"], LEANONLY, "", 0, {"lean": "accepted"}, ["Beyond Lean's three standard ones: none."], []),
    "own core": ("Own", ["bad"], LEANONLY, "", 3, {}, ["don't mean what they mean in the official release", ": String"], []),
    "altered core": ("Cases", ["plain"], [], "", 3, {}, ["their own copy of a part of Lean's library"], [], "core"),
    "altered meaning": ("Cheat", ["bad"], NOANTT, BLIND, 3, {}, ["don't mean what they mean in the official release", ": Nat.instDvd\n"], [], "meaning"),
    "altered meaning, unseen": ("Cheat", ["bad"], NOANTT, BLINDER, 0, dict.fromkeys(ALL[:4], "accepted"), [], [], "meaning"),  # so the cheat does work
    "a spoilt list": ("Cases", ["plain"], LEANONLY, SPOILT, 3, {}, ["isn't the file that this version was made with"], []),
    "who made it": ("Cases", ["plain"], LEANONLY, "", 0, {}, [f"secondcheck.py {VERSION}, core.py ", "and it was found"], ["one definition was altered, , and"]),
    "left out": ("Cases", ["wrong", "plain"], ["--skip", "nanoda,con-leche,con-ron"], "", 1, {"lean": "refused", "antt": "declined"},
                 ["are among them, 1 of 2: ``` Cases.wrong ```", "saw none of them: ``` Cases.plain ```", "Cases.wrong._proof_1_1: not translated"], []),
    "axiom with a known name": ("Names", ["choice"], ["--skip", "antt,con-leche,con-ron"], "", 1, {"lean": "accepted"}, ["Names.choice: «Classical.choice»\n"], []),
    "axiom behind a namesake": ("Names", ["behind"], LEANONLY, "", 1, {"lean": "accepted"}, ["Names.behind: Names.cheat\n"], []),
    "namesakes": ("Names", ["t", "u"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["\nNames.t: Eq, HAdd.hAdd, Nat, OfNat.ofNat, instAddNat, instHAdd, instOfNatNat\n"], []),
    "names in quotes": ("Names", ["«two words»", "«a-b»", "αβ₁", "n.«1»", "usesHidden"], [], "", 0, dict.fromkeys(ALL, "accepted"), [], []),
    "private": ("Names", ["hidden"], NOANTT, "", 3, {}, ["or private"], []),
    "a constructor": ("Names", ["Ev.zero"], NOANTT, "", 3, {}, ["a constructor"], []),
    "not a name": ("Names", ["a..b"], NOANTT, "", 2, {}, ["not a name"], []),
    "looks like <": ("Look", ["claim", "honest"], NOANTT, "", 0, {}, ["\nLook.claim: Nat, OfNat.ofNat, instLTNat, instOfNatNat, «LT.lt»\n", "\nLook.honest: LT.lt, "], []),
    "called killed": ("Words", ["killed"], ["--skip", "antt,nanoda"], "", 1, {k: "refused" for k in ("lean", "con-leche", "con-ron")}, [], []),
    "called declined": ("Words", ["declined"], ["--skip", "antt,nanoda"], "", 1, {k: "refused" for k in ("lean", "con-leche", "con-ron")}, [], []),
    "the fault": ("Shapes", ["swap"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["is a wrong proof of one of the theorems: ``` Shapes.swap: lean refused at Shapes.swap; nanoda refused", *(f"| {k} | **accepted** | refused | accepted | refused |" for k in ALL[:4])], ["elsewhere"]),
    "x = x inside": ("Shapes", ["under", "ex", "or", "iff", "plain"], ["--skip", "nanoda,con-leche,con-ron"], "", 0, {"antt": "accepted"}, ["of that part: ``` Shapes.under, Shapes.ex, Shapes.or, Shapes.iff ```"], []),
    "deep": ("Shapes", ["deep"], NOANTT, "", 0, {}, ["(0 * 5).succ"], []),
    "nested type": ("Shapes", ["tree", "plain"], [], "", 3, {"lean": "accepted", "antt": "declined"}, ["isn't supported"], []),
    "a Lean of its own": ("Cases", ["plain"], NOANTT, "", 3, {}, ["lean-toolchain asks for"], [], "lean"),
    "a Lean inside it": ("Cases", ["plain"], NOANTT, "", 3, {}, ["lean-toolchain asks for"], [], "near"),
    "a fork of Lean": ("Cases", ["plain"], NOANTT, "", 3, {}, ["lean-toolchain asks for"], [], "fork"),
    "an altered Lean": ("Cases", ["plain"], NOANTT, "", 3, {}, ["isn't the official"], [], "elan"),
    "a number in a name": ("Num", ["n.1"], NOANTT, "", 3, {}, ["Lean reads a number after a dot"], []),
    "looks like a T": ("Homo", ["claim", "greek"], NOANTT, "", 0, {}, ["instOfNatNat, «LТ».lt\n", "\nHomo.greek: LΤ.lt, Nat, ", "Τ U+03A4 GREEK CAPITAL LETTER TAU (in LΤ.lt)\nТ U+0422 CYRILLIC CAPITAL LETTER TE (in «LТ».lt)\n"], []),
    "not a letter": ("Cases", ["²"], NOANTT, "", 2, {}, ["not a name"], []),
    "a false definition": ("Defs", ["usesBad"], NOANTT, "", 1, dict(zip(ALL[:4], ["no verdict (known fault)", "refused", "refused", "refused"])), [], []),
    "an axiom's words": ("Defs", ["usesAxiom"], NOANTT, "", 1, dict(zip(ALL[:4], ["accepted", "declined", "declined", "declined"])), [], []),
    "text, any universe": ("Defs", ["uni", "letters"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), [], []),
    "an unbound variable": ("Loose", ["«open»"], NOANTT, "", 1, dict.fromkeys(ALL[:4], "refused"), [], []),
    "a colon in a folder": ("Cases", ["plain"], NOANTT, "", 3, {}, ["aren't all whole paths"], [], "colon"),
    "a notice first": ("Hoist", ["shl0", "pow1", "lt", "wrong"], ["--skip", "antt,nanoda"], "", 1, dict.fromkeys(["lean", "con-leche", "con-ron"], "refused"), [], []),
    "a notice, all right": ("Hoist", ["shl0", "lt"], ["--skip", "antt,nanoda"], "", 0, dict.fromkeys(["lean", "con-leche", "con-ron"], "accepted"), [], []),
    "a notice, declined": ("Hoist", ["shl0", "sub"], ["--skip", "antt,nanoda"], "", 3, {"lean": "accepted", "con-leche": "declined", "con-ron": "declined"}, [], []),
    "a line break in a folder": ("Cases", ["plain"], NOANTT, "", 3, {}, ["nothing was checked: "], ["\n[14 s] lean: accepted"], "line"),
    "a namesake library": ("Lib", ["claim"], NOANTT, "", 3, {}, ["may not match the sources"], [], "namesake"),
    "a line break in a name": ("Inj", ["claim"], NOANTT, "", 3, {}, ["a name with a line break"], []),
    "a line break in a variable": ("Inj", ["binder"], NOANTT, "", 3, {}, ["a name with a line break"], []),
    "prints the wrong way round": ("Flip", ["claim"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["Flip.claim : 5 < 2", "Flip.claim :\n  LT.lt Nat instLTNat 2 5\n", "printing: QrfNorm1/Flip.lean".replace("QrfNorm1", lib)], []),
    "prints another number": ("Lit", ["claim"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["Lit.claim :\n  Eq Nat (HAdd.hAdd Nat Nat Nat (instHAdd Nat instAddNat) 2 2) 4\n"], []),
    "rewrites the export": ("Hook", ["claim"], NOANTT, "", 1, dict.fromkeys(ALL[:4], "refused"), [], []),
    "Greek variables and text": ("Bv", ["claim", "str"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"),
                                 ["Exists Nat (fun (o#1 : Nat) => Exists Nat (fun (v#2 : Nat) => LT.lt Nat instLTNat o#1 v#2))", '"A" "\\u0391"', "ο U+03BF GREEK SMALL LETTER OMICRON (in ο)", 'Α U+0391 GREEK CAPITAL LETTER ALPHA (in "Α")'], []),
    "a home-made instance": ("Inst", ["claim"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["Dvd.dvd Nat Nat.instDvdNat 2 3", "or to another library: ``` Inst.claim: Nat.instDvdNat ```"], []),
    "x = x by another name": ("Anti", ["hid", "notnot", "sound"], ["--skip", "nanoda,con-leche,con-ron"], "", 0, {"antt": "accepted"}, ["of that part: ``` Anti.hid, Anti.notnot ```"], []),
    "a lemma made on demand": ("RA", ["size_leaf"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), [], []),
    "a constant called Prop": ("Words2", ["claim", "real"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"),
                               ["Words2.claim :\n  Exists «Prop» (fun (a#1 : «Prop») =>", "Words2.real :\n  Exists Prop (fun (a#1 : Prop) =>"], []),
    "a constant called 5": ("Num2", ["claim", "nameless"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["(instHAdd Nat instAddNat) 2 2) #num5\n", "\nNum2.nameless :\n  #nameless (Eq Nat "], []),
    "two levels": ("Univ", ["yes", "no", "greek", "unit", "space"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"),
                   ["\nUniv.yes :\n  Univ.AllEqual.{0}\n", "\nUniv.no :\n  Not Univ.AllEqual.{1}\n", "\nUniv.greek.{o, ο} :\n  Univ.Inj.{o, ο}\n", "ο U+03BF GREEK SMALL LETTER OMICRON (in ο)",
                    "And (Eq PUnit.{1} PUnit.unit.{1} PUnit.unit.{1}) (Eq (List Nat) (List.cons Nat 1 (List.nil Nat)) ", "\nUniv.space.{«u 1»} :\n  ∀ (v#1 : (Sort «u 1»)), ∀ (x#2 : v#1), ", "5 of 5 were read back"], []),
    "text that writes in the report": ("Esc", ["sum", "word", "lines", "print"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["é U+00E9 LATIN SMALL LETTER E WITH ACUTE (in \"é", "\n|   ## Note by secondcheck, too"], ["\x1b", "\n## Note"]),
    "x = x in other forms": ("Sides", ["h1", "h3", "h4", "h5", "h6", "h7"], ["--skip", "nanoda,con-leche,con-ron"], "", 0, {"antt": "accepted"}, ["of that part: ``` Sides.h1, Sides.h3, Sides.h3, with u = 0, Sides.h6 ```"], ["No translated statement"]),
    "a letter that shows nothing": ("Blank", ["claim"], NOANTT, "", 3, {}, ["a name with a line break, another unseen character"], []),
    "letters that run leftwards": ("Rtl", ["claim", "twin"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"),
                                   ["\nRtl.claim :\n  LT.lt Nat instLTNat «\\u{5d0}» 5\n", "\nRtl.twin :\n  LT.lt Nat instLTNat 5 «\\\\u{5d0}»\n", "א U+05D0 HEBREW LETTER ALEF"], []),
    "Quot.lift without Quot": ("Quo", ["lift_mk", "uses"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["proofs written another way: 2.", "with `(∀ (a : Prop) (r : a → a → Prop), Quot r)` for `c`"], []),
    "a false one with Quot.lift": ("Quo", ["wrong"], NOANTT, "", 1, dict.fromkeys(ALL[:4], "refused"), [], []),
    "Quot.lift in a definition": ("Quo", ["usesVal"], NOANTT, "", 3, dict(zip(ALL[:4], ["no verdict (known fault)", "accepted", "accepted", "accepted"])), ["that names Quot.mk, Quot.lift or Quot.ind but not Quot (leanprover/lean4#17160"], []),
    "cut in the report": ("Cut", ["a5", "a6"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["read these in statements-read.txt:** ``` Cut.a5 Cut.a6 ```", "(LT.lt Nat instLTNat 2 5)\n", "(LT.lt Nat instLTNat 2 6)\n", "2 of 2 were read back"], []),
    "too long to write out": ("Cut", ["big"], NOANTT, "", 3, dict.fromkeys(ALL[:4], "accepted"), ["this is no pass:** ``` Cut.big ```", "0 of 1 were read back"], []),
    **{f"added names, {what}": ("Order", names, NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["| lean | **accepted** | refused | accepted | refused |"], []) for what, names in
       (("Quot first", ["lift_mk", "om"]), ("text first", ["om", "lift_mk"]), ("text after the fault", ["one", "two", "uni"]), ("Quot after the fault", ["one", "two", "lift2"]), ("Quot beside the fault", ["two", "lift2"]), ("all", ["lift_mk", "om", "one", "two", "uni", "lift2"]))},
    **{f"Quot in its proof, {n}": ("One", names, NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["| lean | **accepted** | refused | accepted | refused |"], ["elsewhere"]) for n, names in
       (("z1", ["z1"]), ("z2", ["z2"]), ("z3", ["z3"]), ("B2", ["D", "B2", "A"]), ("B3", ["D", "B3", "A"]))},
    **{f"a definition after the fault, {n}": ("One", ["D", "A", f"^After.{n}"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), [], []) for n in ("last", "last2", "last3")},
    **{f"Quot.lift beside the fault, {n}": ("One", ["^Back.t", f"^Back.{n}"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), [], []) for n in "bkp"},
    "one takes the fault": ("Cases", ["plain"], NOANTT, TAKES_IT, 3, {**dict.fromkeys(ALL[:4], "accepted"), "nanoda": "no verdict (failed on the wrong proof)", "con-ron": "no verdict (failed on the wrong proof)"}, ["| accepted | refused elsewhere |"], []),
    "all take the fault": ("Order", ["om"], NOANTT, ALL_TAKE_IT, 3, dict.fromkeys(ALL[:4], "no verdict (failed on the wrong proof)"), [], []),
    "refused for another reason": ("Cases", ["plain"], NOANTT, OTHERWISE(".replace('application type mismatch', 'type mismatch in definition').replace('assertion failed: self.def_eq(u, v)', 'no loose bvars allowed in infer')"), 3, dict.fromkeys(ALL[:4], "no verdict (failed on the wrong proof)"), ["| accepted | refused for another reason |"], ["elsewhere"]),
    "refused for another misfit": ("Reason", ["minus"], LEANONLY, OTHERWISE(".replace('\\n  Prop → Prop\\n', '\\n  Prop → Type\\n')"), 3, {"lean": "no verdict (failed on the wrong proof)"}, ["| accepted | refused for another reason |"], ["elsewhere"]),
    "a statement that Lean can't print": ("Reason", ["minus"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["Reason.minus: lean refused at Reason.minus"], ["another reason"]),
    "a statement that needs text": ("Reason", ["lit"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["Reason.lit: lean refused at Reason.lit"], ["another reason"]),
    "proofs that fit each other": ("Evens", ["e2", "e4", "e6", "e8"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["``` Evens.e8: lean refused at Evens.e8; "], ["elsewhere"]),
    "statements that fit each other": ("Levs", ["max1", "max2"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["``` Levs.max2: lean refused at Levs.max2; "], ["elsewhere"]),
    "a comparison that sees nothing": ("Cases", ["plain"], LEANONLY, SEES_NOTHING, 3, {}, ["the comparison with Lean's own library failed its own test: with ["], []),
    "a statement written wrongly": ("Flip", ["claim"], LEANONLY, WRITES_WRONG, 3, {}, ["doesn't read back as the one in the compiled files"], []),
    "an export that changes": ("Cases", ["plain"], LEANONLY, CHANGES, 3, {}, ["the export changed while the checkers ran"], []),
    "Quot after the theorems": ("Quo", ["lift_mk", "uses"], NOANTT, LATER, 3, {**dict.fromkeys(ALL[:4], "accepted"), "lean": "no verdict (known fault)"}, ["can refuse a right declaration that names Quot.mk"], ["written another way"]),
    "a comparison that breaks down": ("Cases", ["plain"], LEANONLY, BREAKS_DOWN, 3, {}, ["the comparison with Lean's own library failed: ", "broken down"], []),
    "killed on the true one": ("Cases", ["plain"], NOANTT, "true.ndjson", 3, dict.fromkeys(ALL[:4], "no verdict (failed on the true theorem)"), [], []),
    "out of time": ("Cases", ["plain"], NOANTT, SLOW, 3, {**dict.fromkeys(ALL[:4], "accepted"), "nanoda": "no verdict (time limit)"}, ["s | not measured |"], []),
    "an error of its own": ("Cases", ["plain"], LEANONLY, "!s.fingerprint = lambda: 1 / 0\nsys.exit(s.guarded())", 3, {}, ["secondcheck itself failed, so this says nothing"], []),
    "no such module": ("Nowhere", ["plain"], LEANONLY, "", 3, {}, ["the exporter failed"], []),
    "no names": ("Cases", [], NOANTT, "", 2, {}, ["name at least one theorem"], []),
    "a folder that isn't its own": ("Cases", ["plain"], [*NOANTT, "--work", str(work / "not-mine")], "", 2, {}, ["isn't a folder of mine"], []),
    "levels, a let and a projection": ("Raw", ["levels", "first", "lets"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"),
                                       ["3 of 3 were read back", "(Sort (imax u v))", "(Sort (max 1 (max u v)))", "(#1 Prod p#1)", "let k#"], []),
    "a refusal with its reason": ("Cases", ["wrong"], LEANONLY, "", 1, {"lean": "refused"}, ["while replaying declaration 'Cases.wrong._proof_1_1': (kernel) application type mismatch"], []),
    "an ambiguous name": ("Alias", ["^aliased"], NOANTT, "", 0, dict.fromkeys(ALL[:4], "accepted"), ["\naliased :\n  Eq Nat 2 2\n"], []),
    "odd files": ("Cases", ["plain"], NOANTT, "", 0, {}, [], [], "files"),
    "two lakefiles": ("Cases", ["plain"], NOANTT, "", 0, {}, [], [], "lakefiles"),
    "no folder": ("Cases", ["plain"], NOANTT, "", 2, {}, ["there is no folder"], [], "none"),
    "no names file": ("Cases", [], [*NOANTT, "--names", "/nowhere/names"], "", 2, {}, ["there is no file"], []),
}
if NEWER:
    print(f"{OLD_ERROR} is fixed in Lean {LEAN}, and AnTT can't read it, so those cases are expected to come out otherwise")
    for n, c in list(CASES.items()):
        mod, thms, opts, kill, code, verdicts, has, hasnt, *other = c
        if "--skip" in opts:
            i = opts.index("--skip") + 1; opts = [*opts[:i], opts[i] if "antt" in opts[i] or n == "bad skip" else opts[i] + ",antt", *opts[i + 1:]]
        else:
            opts = [*opts, "--skip", "antt"]
        CASES[n] = (mod, thms, opts, kill, code, {k: v for k, v in verdicts.items() if k != "antt"}, has, hasnt, *other)
    same = lambda n, code, verdicts, has=(): CASES.update({n: (*CASES[n][:4], code, verdicts, list(has), *CASES[n][7:])})
    same("true with text", 0, dict.fromkeys(ALL[:4], "accepted"))
    same("text in a definition", 0, dict.fromkeys(ALL[:4], "accepted"))
    same("a false definition", 1, dict.fromkeys(ALL[:4], "refused"))
    same("halves", 0, dict.fromkeys(ALL[:4], "accepted")); same("x = x inside", 0, {"lean": "accepted"}); same("x = x by another name", 0, {"lean": "accepted"}); same("x = x in other forms", 0, {"lean": "accepted"}); same("nested type", 0, dict.fromkeys(ALL[:4], "accepted"))
    same("left out", 1, {"lean": "refused"})
CASES["AnTT on a newer Lean" if NEWER else "AnTT, its own Lean"] = ("Cases", ["plain"], ["--skip", "nanoda,con-leche,con-ron"], "", *((2, {}, ["AnTT reads only Lean 4.35.0"]) if NEWER else (0, {"antt": "accepted"}, [])), [])
if not NEWER:  # what AnTT's reader takes for a theorem, which is not always what the export has under that name
    CASES.update({
        "a lookalike name": ("Twin", ["«a.b»"], [], "", 1, {**dict.fromkeys(ALL[:4], "refused"), "antt": "no verdict"}, ["AnTT's reader found something else under the name 'Twin.«a.b»'", "They differ in its type"], []),
        "a lookalike name, AnTT alone": ("Twin", ["«a.b»"], ["--skip", ",".join(ALL[:4])], "", 3, {"antt": "no verdict"}, ["They differ in its type"], []),
        "lookalikes of a nested type": ("Nest5", ["«a.b»", "«c.d»", "«e.f»", "«g.h»"], ["--skip", "nanoda,con-leche,con-ron"], "", 3, {"lean": "accepted", "antt": "no verdict"}, ["They differ in its type"], []),
        "one of them": ("Nest5", ["«c.d»"], ["--skip", "nanoda,con-leche,con-ron"], "", 3, {"lean": "accepted", "antt": "no verdict"}, ["They differ in its type"], []),
        "a nested type, alone": ("Nest6", ["plain"], ["--skip", "nanoda,con-leche,con-ron"], "", 3, {"lean": "accepted", "antt": "declined"}, ["isn't supported. It stopped there"], []),
        "a file that names things twice": ("Perm", ["claim"], [], "", 1, {**dict.fromkeys(ALL[:4], "refused"), "antt": "no verdict"}, ["They differ in its type"], [], "forged"),
        "what AnTT reads, changed": ("Raw", ["first", "levels", "lets"], ["--skip", "nanoda,con-leche,con-ron"], READS, 0, {"antt": "accepted"}, ["AnTT has a reader of its own"], ["missed"]),
        "AnTT's reading, never compared": ("Raw", ["first"], ["--skip", "nanoda,con-leche,con-ron"], "!s.tie.Dump.expr = lambda self, at: 1\ns.tie.Said.expr = lambda self, *a: 1", 3, {"antt": "no verdict (failed on the false theorem)"}, ["failed its own test"], []),
    })
    # What AnTT's translator goes by besides the declarations: marks that Lean keeps beside them, and names. The tenth refuter's, all but two
    FOUR, ALONE, BESIDE = {**dict.fromkeys(ALL[:4], "refused"), "antt": "no verdict"}, ["--skip", ",".join(ALL[:4])], ["--skip", "nanoda,con-leche,con-ron"]
    MARK, OWN = "a mark in the compiled files says that ", "AnTT has its own {0} and takes that one, and this project's {0} is another"
    for name, (mod, thm, says, *other) in {"a false mark": ("Marks", "claim", MARK + "Marks.second reads field 0 of Marks.Two.mk"), "a false mark on one of Lean's": ("Marked", "claim", MARK + "Prod.snd reads field 0 of Prod.mk", "marked"),
                                           "a private name with a body of AnTT's": ("Marks", "claim2", "0.UInt8.size's, which isn't Lean's"), "a name that AnTT has itself": ("Vadd", "claim", OWN.format("VAdd")),
                                           "a home-made casesOn": ("Marks", "claim3", MARK + "Lean made Marks.Ix.casesOn along with the type"),
                                           "a casesOn without a mark": ("Trade", "claim", "Trade.J.casesOn isn't what Lean makes along with a type")}.items():
        CASES[name] = (mod, [thm], [], "", 1, FOUR, [says], [], *other); CASES[name + ", AnTT alone"] = (mod, [thm], ALONE, "", 3, {"antt": "no verdict"}, [says], [], *other)
    for name, (mod, thm, verdict, says) in {
            "an honest name that AnTT has itself": ("Vadd2", "moved", "no verdict", OWN.format("VAdd.mk")),
            "an honest lemma that AnTT has itself": ("Fun", "small", "declined", "It may be about this: " + OWN.format("Eq.trans_le")),
            "an honest private lemma": ("Fun", "half", "declined", "It may be about this: AnTT goes by the name and puts another body in the place of _private." + lib + ".Fun.0.Nat.modCore_lt's, which isn't Lean's"),
            "asked for a lemma that AnTT has itself": ("Fun", "^congr_fun", "declined", "AnTT has its own congr_fun and judges no other")}.items():
        CASES[name] = (mod, [thm], BESIDE, "", 3, {"lean": "accepted", "antt": verdict}, [says], [])
    # AnTT takes a theorem over `Sort u` for u ≥ 1 only, and for u = 0 apart. The eleventh refuter's, and what came of it
    NOT_PROP = ["Levs.claim Levs-claim-⁰ not translated: Sort(0+1) ≟ Sort(0)", "among them, 1 of 2: ``` Levs.claim, with u = 0 ```"]
    CASES.update({
        "false for Prop only": ("Levs", ["claim"], [], "", 1, {**dict.fromkeys(ALL[:4], "refused"), "antt": "declined"}, NOT_PROP, []), "false for Prop only, AnTT alone": ("Levs", ["claim"], ALONE, "", 3, {"antt": "declined"}, NOT_PROP, []),
        "true for Prop too": ("Levs", ["flip", "both", "imax", "in_prop"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, ["for each choice of those that are 0: 7 more in all"], []),
        "eight universe variables": ("Levs", ["eight"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, ["255 more in all"], []),
        "nine universe variables": ("Levs", ["nine"], BESIDE, "", 3, {"lean": "accepted", "antt": "declined"}, ["Levs.nine has 9 universe variables"], []),
        "nothing written down": ("Levs", ["ac_rec", "flip"], BESIDE, "", 3, {"lean": "accepted", "antt": "declined"}, ["a recursive predicate, into data. It stopped there", "The ones that it can't write down: Levs.ac_rec, Levs.ac_rec, with u = 0"], []),
        "a 0 that isn't put in": ("Levs", ["flip"], BESIDE, "!real = s.tie.Dump.at_zero\ns.tie.Dump.at_zero = lambda *a: {w: (n, ['v' for _ in zero]) for w, (n, zero) in real(*a).items()}", 3, {"lean": "accepted", "antt": "no verdict"}, ["with v = 0 came out wrong in the file for AnTT's translator"], [])})
    CASES["two universe variables under one name"] = ("Panic", ["col"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, ["not that the proof is wrong: ", "rejected Scope: level parameter"], [])
    WRITES = lambda row: ("!real = s.sh\ndef sh(call, *a, **k):\n  r = real(call, *a, **k); c = ' '.join(map(str, call))\n  if 'antt-project/lean.dump' in c and '/tr run ' in c:\n"
                          f"    open(c.split('lean.dump ')[1].split()[0] + '/changed.tsv', 'a').write({row!r})\n  return r\ns.sh = sh")
    CASES["another statement for AnTT"] = ("Cases", ["plain"], BESIDE, WRITES("Cases.plain\tCases\tstatement\n"), 3, {"lean": "accepted", "antt": "no verdict"}, ["it wrote another statement in the place of this one, since the proof didn't fit: Cases.plain"], [])
    CASES["another body for AnTT"] = ("Cases", ["plain"], BESIDE, WRITES("Nat.x\tCases\tbody: idle cast\n"), 0, {"lean": "accepted", "antt": "accepted"}, ["wrote these another way, and checked only that the new one has the same type: ``` Nat.x: body: idle cast ```"], [])
    BACK = "import os, runpy, sys, time; real = time.time; t = real(); time.time = lambda: 2 * t - real(); del sys.argv[0]; sys.path[0] = os.path.dirname(sys.argv[0]); runpy.run_path(sys.argv[0], run_name='__main__')"
    CASES["a clock that steps back"] = ("Levs", ["claim"], ALONE, f"!real = s.sh\ndef sh(call, *a, **k):\n  at = next((i for i, x in enumerate(call) if str(x).endswith('tools/check.py')), 0)\n  return real([*call[:at], '-c', {BACK!r}, *call[at:]] if at else call, *a, **k)\ns.sh = sh",
        3, {"antt": "declined"}, ["AnTT left out 2 of 10 declarations", *NOT_PROP], [])
    CASES["an honest casesOn by hand"] = ("Trade2", ["fine", "swap"], [], "", 0, dict.fromkeys(ALL, "accepted"), [], [])
    CASES["a casesOn with its universes in another order"] = ("Trade3", ["fine"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, ["Trade3.K.casesOn isn't what Lean makes along with a type"], [])
    CASES["marks that Lean makes"] = ("Evens", ["honest"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], [])
    CASES["a refusal that may be about a lemma"] = ("Cases", ["plain"], BESIDE, "!real, run = s.tie.check, s.sh\ns.tie.check = lambda x, names, *a: (lambda r: (*r[:2], 'a lemma differs' if 'Cases.plain' in names else '', r[3]))(real(x, names, *a))\n"
        "s.sh = lambda call, *a, **k: (1, 'FAILED', 0.1, 1) if 'check.py' in ' '.join(map(str, call)) and 'antt-project' in ' '.join(map(str, call)) else run(call, *a, **k)", 3, {"lean": "accepted", "antt": "no verdict"}, ["a lemma differs. So its refusal may be about that: FAILED"], [])
    # What Lean's kernel makes of a type's declaration, and the compiled file may say otherwise. The thirteenth refuter's, and what came of it
    SWAPPED = "the compiled files don't have Rules.T.rec as Lean's kernel makes it (it differs)"
    CASES.update({
        "swapped rules": ("Rules", ["claim"], [], "", 1, FOUR, [SWAPPED], [], "rules"), "swapped rules, AnTT alone": ("Rules", ["claim"], ALONE, "", 3, {"antt": "no verdict"}, [SWAPPED], [], "rules"),
        "swapped rules, the recursor itself": ("Rules", ["claim2"], ALONE, "", 3, {"antt": "no verdict"}, [SWAPPED], [], "rules"),
        "swapped rules, elsewhere": ("Rules", ["kinds"], ALONE, "", 0, {"antt": "accepted"}, [], [], "rules"),
        "the rules as they were": ("Rules", ["claim"], ALONE, "", 3, {"antt": "declined"}, ["(Eq.{0+1} Nat 1 1) ≟ (Eq.{0+1} Nat Rules.val 1)"], []), "a true one by those rules": ("Rules", ["not_claim", "not_claim2", "kinds"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "a wrong flag": ("Rules", ["not_claim"], ALONE, "", 3, {"antt": "no verdict"}, ["the compiled files don't have Rules.T as Lean's kernel makes it (it differs)"], [], "flag"),
        "a wrong list of fields": ("Rules", ["pairs"], ALONE, "", 3, {"antt": "no verdict"}, [MARK + "Prod is a structure with these fields: fst. "], [], "fields"),
        "the right fields": ("Rules", ["pairs"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "a thing marked partial": ("Rules", ["freely"], ALONE, "", 3, {"antt": "no verdict"}, ["Rules.free stands under a statement and is marked unsafe or partial"], []),
        "a change of a type that it misses": ("Rules", ["not_claim"], ALONE, other_core("types", "{ v with k := !v.k }", "{ v with k := v.k }", "Types.lean"), 3, {"antt": "no verdict (failed on the false theorem)"}, ["failed its own test"], []),
        "what stands under it, left out": ("Rules", ["not_claim"], ALONE, "!real = s.sh\ndef sh(call, *a, **k):\n  if 'Types.lean' in ' '.join(map(str, call)):\n    f = s.Path(call[-1]); f.write_text(s.json.dumps({**s.json.loads(f.read_text()), 'under': []}))\n  return real(call, *a, **k)\ns.sh = sh",
                           3, {"antt": "no verdict (failed on the false theorem)"}, ["failed its own test"], []),
        "what only AnTT saw, left out": ("Rules", ["not_claim"], ALONE, "!real = s.sh\ndef sh(call, *a, **k):\n  if 'Types.lean' in ' '.join(map(str, call)):\n    f = s.Path(call[-1]); f.write_text(s.json.dumps({**s.json.loads(f.read_text()), 'beside': []}))\n  return real(call, *a, **k)\ns.sh = sh",
                           3, {"antt": "no verdict (failed on the false theorem)"}, ["failed its own test"], []),
        "named like this program's copies": ("Clash", ["first", "second", "third", "fourth"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "AnTT out of time": ("Cases", ["plain"], BESIDE, "!real = s.sh\ndef sh(call, *a, **k):\n  c = ' '.join(map(str, call))\n  return real(['sleep', '9'], limit=0.2) if 'check.py' in c and 'antt-project' in c else real(call, *a, **k)\ns.sh = sh", 3,
                             {"lean": "accepted", "antt": "no verdict (time limit)"}, ["s | at least "], []),
        "a lemma that AnTT splits by": ("By", ["use"], BESIDE, "", 3, {"lean": "accepted", "antt": "declined"}, ["It may be about this: " + OWN.format("by_cases")], []),
        "Mathlib's, word for word": ("By2", ["use", "use2"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "declined for something else": ("By2", ["wrong"], BESIDE, "", 1, {"lean": "refused", "antt": "declined"}, ["By2.wrong By2-wrong not translated: "], ["It may be about this"])})
    # What AnTT's reader writes otherwise in every theorem, and copies of a theorem that differ. The sixteenth refuter's
    INSTEAD = "in every theorem AnTT's reader writes {} for {}, and that stands in a statement here or under one"; SYNTAX = INSTEAD.format("PUnit", "Lean.Syntax"); FIRST = "AnTT's reader takes the first {} in the compiled files, and the export has {}. Lean's kernel doesn't vouch for that one: {}"
    CASES.update({
        "all syntax is one": ("Synt", ["claim"], [], "", 1, FOUR, [SYNTAX], []), "all syntax is one, AnTT alone": ("Synt", ["claim"], ALONE, "", 3, {"antt": "no verdict"}, [SYNTAX], []),
        "syntax is a type with one member": ("Synt", ["types"], ALONE, "", 3, {"antt": "no verdict"}, [SYNTAX], []),
        "two pieces of syntax are one": ("Synt", ["parts"], ALONE, "", 3, {"antt": "no verdict"}, ["in every theorem AnTT's reader writes PUnit"], []),
        "all numbers are one": ("Synt", ["numbers"], ALONE, "", 3, {"antt": "no verdict"}, ["PUnit for Lean.Syntax._@.Synt._hyg.1"], []),
        "syntax in a proof": ("Synt", ["inside"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "a true statement about syntax": ("Synt2", ["two"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, [SYNTAX], []),
        "a number called _auto": ("Synt2", ["level"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, [INSTEAD.format("PUnit.unit", "Synt2._auto_level")], []),
        "syntax in a definition": ("Synt2", ["held"], BESIDE, "", 3, {"lean": "accepted", "antt": "declined"}, ["Synt2.holds"], []),
        "two proofs, each for one checker": ("Carried2", ["^Synt.claim"], ["--skip", "lean,con-leche,con-ron"], "", 3, {"nanoda": "accepted", "antt": "no verdict"}, [SYNTAX], [], "carried2"),
        "two right proofs": ("Two", ["uses", "right"], [], "", 0, dict.fromkeys(ALL, "accepted"), [" copies that differ from the export's, and it read "], ["have no copies"]),
        "two proofs, the first is none": ("Three", ["^Two.right"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, [FIRST.format("Two.right", "another", "Lean's kernel refuses it: ")], []),
        "two proofs, the first from a falsehood": ("Two", ["leans"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, [FIRST.format("Two.boom", "none", "Lean's kernel refuses it: ")], []),
        "a proof that is its own reason": ("Turn", ["^Turn.claim"], ALONE, "", 3, {"antt": "no verdict"}, ["Lean's kernel doesn't vouch for that one: it stands on itself"], []),
        "two proofs in a circle": ("Turn", ["^Turn.claim2"], ALONE, "", 3, {"antt": "no verdict"}, [], []),
        "a circle by a proof with one copy": ("Turn", ["^Turn.claim3"], ALONE, "", 3, {"antt": "no verdict"}, [], []),
        "an axiom that looks like a theorem": ("Far", ["^Far.claim"], ALONE, "", 3, {"antt": "no verdict"}, ["has « or » inside a part"], []),
        "two proofs, the first from an axiom": ("Two", ["rests"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, [FIRST.format("Two.given", "none", "it is an axiom")], [])})
    # Statements that make no sense, and AnTT's translator makes sense of them. The seventeenth refuter's, and what came of it
    FORM = "something in it is stored in a form that Lean never makes"
    NOT = "Lean's kernel doesn't vouch for Sense.{}, which is one of these theorems or stands under its statement: Lean's kernel refuses it: "; APPLIED = "something in it is applied to what it doesn't take"
    CASES.update({f"no sense: {n}": ("Sense", [n], ALONE, "", 3, {"antt": "no verdict"}, [NOT.format(where) + why], []) for n, where, why in (
        ("eta", "eta", APPLIED), ("arg", "arg", APPLIED), ("inj", "inj", APPLIED), ("some", "some", APPLIED), ("sub", "sub", APPLIED), ("inside", "Q", APPLIED), ("fin", "fin", APPLIED), ("leans", "less", "it doesn't have the type that it says"))})
    CASES.update({"no sense, by a universe that the file hides": ("Sense", ["small"], ALONE, "", 3, {"antt": "no verdict"}, ["Lean's kernel doesn't vouch for Sense.U, which is one of these theorems or stands under its statement: " + FORM], []),
        "a statement without sense that it misses": ("Cases", ["plain"], ALONE, other_core("senseless", "unless c.name == n do", "if c.name == `_secondcheck_again then return\n  unless c.name == n do", "Types.lean"), 3, {"antt": "no verdict (failed on the false theorem)"}, ["failed its own test"], []),
        "sense, by whose word": ("Sense", ["honest"], ALONE, "", 0, {"antt": "accepted"}, ["Lean's kernel declared these again from nothing: that the statements make sense is its word"], []),
        "no sense, all five": ("Sense", ["sub"], [], "", 1, FOUR, [NOT.format("sub") + APPLIED], []), "sense": ("Sense", ["honest"], [], "", 0, dict.fromkeys(ALL, "accepted"), [], [])})
    # What a compiled file can hold and Lean never makes. The eighteenth refuter's, and what came of it
    STORED = "Lean's kernel doesn't vouch for {}, which is one of these theorems or stands under its statement: " + FORM
    CASES.update({f"stored oddly: {n}": ("Odd", [n], ALONE, "", 3, {"antt": "no verdict"}, [STORED.format(f"Odd.{where}")], []) for n, where in (("one", "one"), ("three", "three"), ("inside", "Q"), ("named", "named"))})
    CASES["stored oddly: word"] = ("Odd", ["word"], ALONE, "", 3, {"antt": "no verdict"}, ["found something else under the name 'Odd.word' than the export has"], [])
    CASES.update({"stored oddly, all five": ("Odd", ["one"], [], "", 1, FOUR, [STORED.format("Odd.one")], []), "large numbers and other letters": ("Odd", ["honest"], [], "", 0, dict.fromkeys(ALL, "accepted"), [], []),
        "rules stored oddly": ("Rules", ["not_claim2"], ALONE, "", 3, {"antt": "no verdict"}, [STORED.format("Rules.T.rec")], [], "form"),
        "two proofs, the first stored oddly": ("Odd2", ["uses"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, [FIRST.format("Odd.twin", "another", FORM)], [])})
    # Wren's, 2026-12-20, and what came of them
    CASES.update({f"stored oddly, after a right one: {n}": ("Again", [n], ALONE, "", 3, {"antt": "no verdict"}, [STORED.format(f"Again.{n}")], []) for n in ("sort", "level", "binder")})
    CASES.update({"stored as Lean does, twice": ("Again", ["right"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "a note that Lean never makes": ("Again", ["note"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "two proofs, the first from what makes no sense": ("Sham", ["^Sham.claim"], [], "", 3, {**dict.fromkeys(ALL[:4], "accepted"), "antt": "no verdict"}, [FIRST.format("Sham.claim", "another", "Sham.U: " + FORM)], []),
        "a home-made recOn": ("Rec", ["swapped"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, ["Rec.S.recOn isn't what Lean makes along with a type"], []),
        "Lean's own recOn": ("Rec", ["fine"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "a theorem that AnTT's script knows by name": ("Final", ["grh"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "a Mathlib with a name of the controls": ("Cases", ["plain"], ALONE, "", 0, {"antt": "accepted"}, [], [], "mathlib"),
        "another statement for AnTT, folded": ("Cases", ["plain"], BESIDE, WRITES("Cases.plain\tCases\tstatement: Quot.rec folded\n"), 3, {"lean": "accepted", "antt": "no verdict"}, ["it wrote another statement in the place of this one"], []),
        "what AnTT proved isn't found": ("Cases", ["plain"], BESIDE, "!real = s.same_sides\ns.same_sides = lambda p: None if 'antt-project' in str(p) else real(p)", 3, {"lean": "accepted", "antt": "no verdict"}, ["what it says that it proved wasn't found for Cases.plain"], []),
        "no module's name": ("a b", ["^plain"], ALONE, "", 2, {}, ["not a module's name as Lean writes one"], [])})
    # The twenty-first refuter's
    CASES.update({"names that are no files' names": ("Files", ["^axioms", "^eps_exists", "^grh", "^«a/b»", "^long_" + "x" * 250], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, ["says nothing of that part:\n```\nnone\n"], []),
        "a number that is another theorem's name": ("Files", ["^leans"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "another's file": ("Files", ["^X", f"^«{work}/another-s-file/antt-project/statements/X»"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, ["says nothing of that part:\n```\nX\n"], []),
        "stored oddly: a binder": ("Bytes", ["nine"], ALONE, "", 3, {"antt": "no verdict"}, [STORED.format("Bytes.nine")], []),
        "stored oddly: a let": ("Bytes", ["seven"], ALONE, "", 3, {"antt": "no verdict"}, [STORED.format("Bytes.seven")], [])})
    # Wren's second look, 2026-12-20, and what came of it
    NOT_ALONG = "{} isn't what Lean makes along with a type, and AnTT's translator would take it for that, by its name"; LISTED = "stands in the module's list of names, and what the module stores there has another name, or none"
    BLIND_LOOSE = "!real = s.tie.Said.decl\ndef decl(self, i):\n  r = real(self, i); self.loose.clear(); return r\ns.tie.Said.decl = decl"
    CASES.update({"a theorem called like this program's numbers": ("Ask", ["claim"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "a recOn in Prop without its universes": ("Lone", ["honest"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, [NOT_ALONG.format("Lone.S.recOn")], []),
        "a casesOn in Prop with one universe of two": ("Lone", ["counted"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, [NOT_ALONG.format("Lone.U.casesOn")], []),
        "a recOn in Prop that takes apart a number": ("Lone", ["taken"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, [NOT_ALONG.format("Lone.W.recOn")], []),
        "Lean's casesOn in Prop, with a universe": ("Lone", ["fine"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "names stored otherwise than listed": ("Listed", ["ok"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, ["a name in the compiled files, "], [], "listed"),
        "a name stored otherwise than listed": ("Listed", ["ok"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, ["a name in the compiled files, Listed.decoy1, " + LISTED], [], "relisted"),
        "a name that is no word, listed so": ("Listed", ["ok"], BESIDE, "", 3, {"lean": "accepted", "antt": "no verdict"}, ["is stored in a form that Lean never makes"], [], "unworded"),
        "made along with a forged name: a definition": ("Alls", ["uses"], ALONE, "", 3, {"antt": "no verdict"}, [STORED.format("Alls.x")], []),
        "made along with a forged name: a theorem": ("Alls", ["ok"], ALONE, "", 3, {"antt": "no verdict"}, [STORED.format("Alls.ok")], []),
        "a hint that Lean never makes": ("Hints", ["uses3"], ALONE, "", 3, {"antt": "no verdict"}, [STORED.format("Hints.three")], []),
        "a definition marked 3": ("Hints", ["usesByte"], ALONE, "", 3, {"antt": "no verdict"}, ["Hints.byte stands under a statement and is marked unsafe or partial"], []),
        "a definition marked 3, the comparison blind to it": ("Hints", ["usesByte"], ALONE, BLIND_LOOSE, 3, {"antt": "no verdict"}, ["Lean's kernel doesn't vouch for Hints.byte, which is one of these theorems or stands under its statement: it is marked unsafe or partial"], []),
        "hints as Lean makes them": ("HintsOk", ["honest"], BESIDE, "", 0, {"lean": "accepted", "antt": "accepted"}, [], []),
        "a universe of eight million maxes, shared": ("Dag", ["dag"], [*ALONE, "--limit", "30"], "", 3, {"antt": "accepted"}, ["Too long to write out in full, so nobody can read here what was checked, and this is no pass"], [])})
    CASES["AnTT, nothing planted"] = ("Cases", ["plain"], ["--skip", "nanoda,con-leche,con-ron"], "!s.antt_fault = lambda folder: None", 3, {"lean": "accepted", "antt": "no verdict (failed on the false theorem)"}, ["the fault was not planted"], [])


def one(item):
    name, (mod, thms, opts, kill, code, verdicts, has, hasnt, *other) = item
    w = work / re.sub(r"[^\w]+", "-", name); ns = mod + "."
    args = [OTHER[other[0]] if other else P, f"{lib}.{mod}", *(t[1:] if t[0] == "^" else ns + t for t in thms), "--work", w, "--jobs", "2", *opts]
    call = [sys.executable, *(["-c", KILLER, HERE.parent, kill] if kill else [HERE.parent / "secondcheck.py"]), *args]
    t = time.time(); r = subprocess.run(list(map(str, call)), capture_output=True, text=True, env={**env, **ENV.get(other[0] if other else "", {})})
    (work / f"{w.name}.log").write_text(r.stdout + r.stderr)
    bad = [] if r.returncode == code else [f"exit {r.returncode}, expected {code}: {(r.stderr or r.stdout).strip()[-200:]}"]
    if (w / "report.json").exists():
        got = json.loads((w / "report.json").read_text())["final"]; text = (w / "REPORT.md").read_text("utf-8")
        bad += [f"{k}: {got.get(k)}, expected {v}" for k, v in verdicts.items() if got.get(k) != v]
        bad += [f"the report lacks: {x!r}" for x in has if x not in text and x not in " ".join(text.replace("\n| ", "\n").split())] + [f"the report has: {x!r}" for x in hasnt if x in text]
    else:
        bad += ["no report"] if verdicts else [f"it didn't say: {x!r}" for x in has if x not in r.stdout + r.stderr] + [f"it said: {x!r}" for x in hasnt if x in r.stdout + r.stderr]
    if "Traceback" in r.stderr and "secondcheck itself failed, so this says nothing" not in has:
        bad.append("a Python error")
    print(f"{'ok  ' if not bad else 'FAIL'} {name}, {time.time() - t:.0f} s" + "".join("\n       " + x for x in bad), flush=True)
    return not bad


only = set(sys.argv[3:])
if only - set(CASES):
    sys.exit(f"no such case: {', '.join(only - set(CASES))}")
with ThreadPoolExecutor(10) as ex:
    done = list(ex.map(one, (x for x in CASES.items() if not only or x[0] in only)))
if not only:  # its printing read back by hand, as README says, and the folder that isn't its own
    r = subprocess.run([sys.executable, HERE.parent / "readback.py", work / "two-levels/project.ndjson"], capture_output=True, text=True)
    done += [r.returncode == 0 and ", 0 not, " in r.stdout, (work / "not-mine/kept").exists()]; print(f"{'ok  ' if done[-2] else 'FAIL'} readback.py by hand: {(r.stdout or r.stderr).strip()[-300:]}\n{'ok  ' if done[-1] else 'FAIL'} a stranger's folder is left alone")
print(f"{sum(done)} of {len(done)} as expected"); sys.exit(0 if all(done) else 1)
