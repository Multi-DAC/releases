#!/usr/bin/env python3
"""secondcheck: run named theorems of a compiled Lean 4 project through five proof checkers, and write one report.

  secondcheck.py PROJECT MODULE (NAME... | --names FILE) --work DIR [--skip antt,lean,...] [--jobs N] [--limit SECONDS]

Checkers, all on the compiled proofs (none reads the Lean source):
  lean       leanchecker --from-export   Lean's own kernel, run again from an export
  nanoda     nanoda_bin                  another implementation of Lean's rules, in Rust
  con-leche  con-leche --verified        a checker with a soundness theorem, in Lean
  con-ron    con-ron --verified          the same rules in Rust, with that theorem about its model
  antt       Rattle's translator, then AnTT's elaborator and both its kernels: different rules (cubical type theory)
The first four ship with Lean (4.35.0 or 4.37.0-rc1) and share one exporter. antt has its own reader of compiled files,
and what that read is compared with the export before antt's answer counts (tie.py). The Lean that judges is the one that
elan installed, compared with the official release on every run; never one that the project names.

What a checker can answer:
  accepted     it says so, and exits with 0
  refused      it says that a proof is wrong. A crash, or an exit status alone, is never read as this
  declined     it says that it won't judge: an axiom it doesn't take, or something it doesn't support
  no verdict   anything else: a crash, a time limit, words this program doesn't know

Controls, every run: a false theorem that each checker has to refuse, and its true twin that it has to accept. For the Lean checkers
the false one is a proof that Lean stored unchecked; for antt it is planted in the translation, and the main kernel's side stops it, so
no control here shows antt's second kernel a false statement. Where a Lean checker accepts the project, it also gets the project's export
with a wrong proof of one of the theorems in it, and has to refuse that one, for what is wrong with it. A checker that fails a control, by a crash too, gives no verdict on the project.

Exit: 0 every checker that ran accepted every theorem and passed its controls, and nanoda wasn't the only one (it has a known fault: see HOLES);
1 a proof was refused, or an axiom beyond Lean's three is used; 2 called wrongly; 3 anything else: a checker declined or gave no verdict, or nothing
could be checked. A pass is about the compiled files as they were found. Lake doesn't notice if somebody altered them.
What a pass does not show: that a statement says what its author means, or that the names in it mean what they seem to. Only the names of Lean's own
library are compared with the official release. Mathlib's and all others aren't. Read the statements in the report, and look up those names.
This runs code of the project's: its lakefile, at the very start, and whatever it has for printing. Run it where you would build the project."""
import argparse, bisect, hashlib, json, os, re, shutil, signal, subprocess, sys, tempfile, threading, time, traceback, unicodedata
from array import array
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
sys.dont_write_bytecode = True
import core as official, readback, tie

HERE = Path(__file__).resolve().parent
RATTLE = Path(os.environ.get("RATTLE", Path.home() / "rattle-1218/src"))
ANTT, TR = RATTLE / "antt", Path(os.environ.get("ANTT_TR", Path.home() / "rattle-1218/tr-target/release/tr"))
STANDARD = ["propext", "Classical.choice", "Quot.sound"]
NEED = {"lean": 150, "nanoda": 90, "con-leche": 155, "con-ron": 105, "antt": 90}  # MB of memory for each MB of export: a cautious guess,
# from a 59 MB export with a few very heavy proofs. Size says little: con-ron took 5.3 GB there, and 1.7 GB on one of 1,200 MB.
# The Leans that can judge: for each, SHA-256 over bin/ and lib/lean/ of the official x86-64 Linux archive, as fingerprint() takes it, and of
# the file with what each name of its library means, as hashes (core.py; Init, Std, Lean and Lake: 178,920 and 191,560 declarations).
# Elan's copies were compared file by file with the archives, whose own hashes GitHub lists, on 2026-12-18 and 2026-12-19:
# 7289597a44543246c9227b8cae501767e095ce17f6d448b95fc4a8dc97268f6d and 2e1bbb832870bb81b7131cb70b13aec2cc7ed9f22e2bdbb236b86076ae20382d.
RELEASES = {"4.35.0": ("0a87c95a384e7eb40d1a1a688d5fc440014c4ae6991d45282af01a702ae4f728", "b73069a08b6c207b7c7eda351ecaaf33716b50fa27405ddc323a6371844319b5"),
            "4.37.0-rc1": ("4a2dc966ba1563f45dbeb2e2df3d475aa72b4c177ba01e4b3f33fc00cc244492", "1fd8370a1629923df1cfe0205452271f7035f83a65269dae5dae1ae461541d8d")}
ANTT_LEAN = "4.35.0"  # the only version that AnTT's translator reads, and the one with the fault in leanchecker's replay (lean4#15643)


def judge_by(version):
    """Settles which Lean judges. Always one that elan installed, never a folder that the project names."""
    global LEAN, PIN, SYS, OFFICIAL, CORE_FILE, CORE_SHA
    LEAN, PIN = version, f"leanprover/lean4:v{version}"
    SYS = Path(os.environ.get("ELAN_HOME", Path.home() / ".elan")) / f"toolchains/leanprover--lean4---v{version}"
    (OFFICIAL, CORE_SHA), CORE_FILE = RELEASES[version], HERE / f"core-{version}.bin"


judge_by(ANTT_LEAN)
SCAN = {  # what a reader should look at in the sources; a mention in a comment counts, so these are notes, not verdicts
    "kernel switched off": r"skipKernelTC", "debug option": r"\bdebug\.", "sorry": r"\bsorry\b", "axiom": r"^\s*(?:@\[.*\]\s*)?axiom\b",
    "native_decide": r"native_decide", "code in place of a proof": r"implemented_by|\bextern\b|\bunsafe\b|\bcsimp\b", "adds declarations by program": r"addDecl|run_cmd|run_elab",
    "its own way of writing or printing": r"^\s*(?:@\[[^\]]*\]\s*)?(?:(?:scoped|local|private|public)\s+)*(?:notation3?|infix[lr]?|prefix|postfix|macro|macro_rules|syntax|elab|elab_rules)\b|app_unexpander|app_delab|\bdelab\b|command_elab|term_elab"}


RUNNING = set()  # what is stopped with us, if somebody stops us


def stopped(signum, frame):
    for pid in list(RUNNING):
        try:
            os.killpg(pid, 9)
        except ProcessLookupError:
            pass
    os._exit(128 + signum)


def sh(call, cwd=None, env=None, limit=None, out=None, errors=True):
    """Exit status (None if the time limit stopped it, above 128 if a signal did), output, seconds, peak memory in MB (0 if the time limit stopped it, since what measures it stops too)."""
    t = time.monotonic()
    with tempfile.NamedTemporaryFile("r") as peak:
        p = subprocess.Popen(["/usr/bin/time", "-q", "-o", peak.name, "-f", "%M", *map(str, call)], cwd=cwd, env=env, text=True, errors="replace",
                             stdout=open(out, "w") if out else subprocess.PIPE, stderr=subprocess.PIPE if out or not errors else subprocess.STDOUT, start_new_session=True)
        RUNNING.add(p.pid)
        try:
            a, b = p.communicate(timeout=limit); code = p.returncode
        except subprocess.TimeoutExpired:
            os.killpg(p.pid, 9); a, b = p.communicate(); code = None
        RUNNING.discard(p.pid)
        mb = peak.read().split()
    return code, (b if out else a) or "", time.monotonic() - t, max(1, int(mb[-1]) // 1024) if mb and mb[-1].isdigit() else 0


# What Lean lets stand without « » (Init/Meta/Defs.lean): its own choice of letters, not Python's
LETTER = "A-Za-z_\u00c0-\u00d6\u00d8-\u00f6\u00f8-\u017f\u0391-\u039f\u03a1\u03a2\u03a4-\u03a9\u03b1-\u03ba\u03bc-\u03fb\u1f00-\u1ffe\u2100-\u214f\U0001d49c-\U0001d59f"
PLAIN = re.compile(f"[{LETTER}][{LETTER}0-9'!?\u2080-\u2089\u2090-\u209c\u1d62-\u1d6a\u2c7c]*")


def parse(name):
    """A name as Lean writes it, to its parts: A.«b c».1 to ("A", "b c", 1). None if it isn't one."""
    parts = re.findall(r"(?:^|\.)(?:«([^»]*)»|([^.«»]+))", name)
    whole = ".".join(f"«{q}»" if q or not plain else plain for q, plain in parts)
    number = re.compile("[0-9]+").fullmatch
    if not parts or whole != name or any(plain and not number(plain) and not PLAIN.fullmatch(plain) for q, plain in parts):
        return None
    return tuple(int(plain) if plain and number(plain) else plain or q for q, plain in parts)


def shown(parts):
    """The parts of a name as one text, with « » where Lean uses them. Different names always come out different."""
    return ".".join(str(x) if isinstance(x, int) else x if PLAIN.fullmatch(x) else "«" + x.replace("»", "»»") + "»" for x in parts)


def word(name):
    """A constant or a universe variable as it stands in a statement. One with a name that this text uses itself, or that starts with a number (Lean lets a
    program make the constant 5, and 2 + 2 = 5 was proved of it), or with no name at all, comes out in a way that nothing else does. Hebrew and Arabic
    letters are written as numbers: after one, a browser shows the next number in front of it, and «א» < 5 would look like 5 < «א»."""
    if not name.isascii() or "\\" in name:
        name = "".join("\\\\" if c == "\\" else f"\\u{{{ord(c):x}}}" if unicodedata.bidirectional(c) in ("R", "AL", "AN") else c for c in name)
    return "#nameless" if not name else f"#num{name}" if name[0] in "0123456789" else f"«{name}»" if name in ("Prop", "Type", "Sort", "fun", "let", "max", "imax") else name


# Letters that show nothing and that Unicode still doesn't count among the unseen ones, such as the Hangul filler
BLANK = re.compile("[\u034f\u115f\u1160\u17b4\u17b5\u180b-\u180f\u2800\u3164\ufe00-\ufe0f\uffa0\U00013441\U00013442\U00016fe4\U0001d159\U000e0100-\U000e01ef]")


def unseen(text):
    return not text.isprintable() or bool(BLANK.search(text))


def clean(text):
    """Text from a project or a checker with every unseen character written out, line breaks apart: a terminal obeys some of them, and one theorem's
    string once repainted another's statement."""
    return text if not unseen(text.replace("\n", "")) else "".join(c if c == "\n" or not unseen(c) else " " if c == "\t" else f"\\u{{{ord(c):x}}}" for c in text)


def lookalikes(texts):
    """Letters beyond plain ASCII, each with its number: the Greek Τ and the Latin T look the same, and Lean quotes neither."""
    where = {}
    for n in texts:
        for c in n:
            if ord(c) > 126 and c not in "«»":
                where.setdefault(c, n if len(n) <= 80 else n[:80] + " …")
    return [f"{c} U+{ord(c):04X} {unicodedata.name(c, 'without a name')} (in {n})" for c, n in sorted(where.items())]


def loose(name):
    """For comparing with what a checker prints: some print « », some don't."""
    return name.replace("«", "").replace("»", "")


def asked_for(root):
    """The toolchain that the project asks for, by the same file that elan would read."""
    f = next((f for d in (root, *root.parents) if (f := d / "lean-toolchain").is_file()), None)
    return f.read_text("utf-8", errors="replace").strip() if f else ""


def fingerprint():
    """Of the programs and compiled libraries of the Lean that judges."""
    def one(f):
        with open(f, "rb") as g:
            return f"{hashlib.file_digest(g, 'sha256').hexdigest()}  {f.relative_to(SYS)}\n"
    files = sorted(f for d in ("bin", "lib/lean") for f in (SYS / d).rglob("*") if f.is_file() and not f.name.endswith((".ilean", ".ir", ".ir.sig", ".a")))
    with ThreadPoolExecutor(8) as ex:
        return hashlib.sha256("".join(ex.map(one, files)).encode()).hexdigest()


def made_by():
    """SHA-256 of the files this program is made of, so that a report says which version wrote it."""
    return {f.name: hashlib.sha256(f.read_bytes()).hexdigest() for f in (HERE / "secondcheck.py", HERE / "core.py", HERE / "readback.py", HERE / "tie.py", HERE / "Types.lean", HERE / "Fixture.lean", CORE_FILE)}


def core_meaning(export, control, limit):
    """Compares what the export says under the names of Lean's library with the official release. Returns what it found, and why to stop, if so."""
    code, text, *_ = sh([sys.executable, "-I", HERE / "core.py", "compare", export, CORE_FILE, control], limit=limit)
    try:
        r = json.loads(text) if code == 0 else None
    except ValueError:
        r = None
    if not r:
        return r, ("nothing was checked: the comparison with Lean's own library failed: " + (text.strip()[-400:] or f"exit status {code}"))
    if r["fingerprint"] != OFFICIAL:
        return r, (f"nothing was checked: {CORE_FILE.name} was made from another Lean than the official {LEAN}")
    if bad := r["differ"] + [f"{n} (declared twice)" for n in r["twice"]]:
        return r, ("nothing was checked: in these compiled files, names of Lean's own library don't mean what they mean in the official release. Either that library was altered, "
             "or the project declares a name that Lean's library has in a part this project doesn't load: " + ", ".join(bad[:6]) + (f" and {len(bad) - 6} more" if len(bad) > 6 else ""))
    if r["control"]:
        return r, ("nothing was checked: the comparison with Lean's own library failed its own test: " + r["control"])
    return r, ""


class Project:
    def __init__(self, root, jobs, limit):
        self.root, self.jobs, self.limit = Path(root).resolve(), jobs, limit
        # Lean's own programs are called from SYS, never through elan: a project's lean-toolchain can name a folder with an altered Lean in it
        self.env = {**{k: v for k, v in os.environ.items() if not k.startswith(("LEAN", "LAKE", "ELAN"))}, "PATH": f"{SYS}/bin:{os.environ['PATH']}"}
        self.lean = sh([SYS / "bin/lean", "--version"], self.root, self.env, errors=False)[1].strip()
        self.path = sh([SYS / "bin/lake", "env", "printenv", "LEAN_PATH"], self.root, self.env, errors=False)[1].strip("\n")
        # Lake doesn't mark a colon inside a folder's name, so such a folder comes out as two, and the second half means another place to
        # whoever reads it from another folder. An altered core was hidden there.
        if wrong := [d for d in self.path.split(":") if not d.startswith("/")] if self.path else []:
            stop(f"nothing was checked: the project's folders, as Lake lists them, aren't all whole paths (is there a colon in a name?): {self.path}")

    def sources(self):
        return sorted(p for p in self.root.rglob("*.lean") if ".lake" not in p.relative_to(self.root).parts and p.is_file())

    def own_core(self):
        """Files on the project's path that Lean would load instead of its own library. With an altered one, 2 ∣ 3 passed all five checkers."""
        lib = SYS / "lib/lean"; core = sorted({f.name.split(".")[0] for f in lib.iterdir()})
        return [str(f) for d in map(Path, filter(None, self.path.split(":"))) if d.resolve() != lib.resolve()
                for r in core for f in (d / r, d / f"{r}.olean") if f.exists() or f.is_symlink()]

    def run(self, call, limit=None, out=None, extra=""):
        env = {**self.env, "LEAN_PATH": (extra + ":" if extra else "") + self.path, "LEAN_SYSROOT": str(SYS)}
        return sh([SYS / "bin" / call[0], *call[1:]], self.root, env, limit or self.limit, out)

    def export(self, module, names, to, extra=""):
        return self.run(["leanexport", module, "--", *names], out=to, extra=extra)


def call_for(checker, export, jobs):
    if checker == "lean":
        return ["leanchecker", "--from-export", export]
    if checker == "nanoda":
        conf = Path(f"{export}.nanoda.json")
        conf.write_text(json.dumps({"export_file_path": str(export), "permitted_axioms": STANDARD, "unpermitted_axiom_hard_error": True,
                                    "nat_extension": True, "string_extension": True, "num_threads": jobs, "pp_to_stdout": False}))
        return ["nanoda_bin", conf]
    return [checker, "--verified", f"--jobs={jobs}", export]


def stop(text, status=3):
    print(clean(text.replace("\n", "\\n")), file=sys.stderr); sys.exit(status)


SAYS = {  # checker: its words for yes (None: it is silent), for no, for "I won't judge", each with the exit statuses that go with them. The
    # group in a no is the declaration it names. The words have to stand at the start of a line of its own. No name can fake one, since
    # a project with a line break in a name is turned away. nanoda's first panic counts: after one elsewhere, its main thread panics in tc.rs too. And only
    # the texts below count, since it also panics over right proofs that it can't handle: `called `Option::unwrap()` on a `None` value` (nanoda_lib#102).
    # lean's reasons are listed in Lean/Environment.lean (Kernel.Exception); the four left out here say nothing about the proof.
    # The con- checkers end with the declaration's place, and a name can look like that, so the name goes up to the last one.
    "lean": ((r"Lean default kernel accepts the solution", {0}), (r"\ALean default kernel rejects the solution: while replaying declaration '(.+?)':\n\(kernel\) (?!deterministic timeout|excessive memory|deep recursion|interrupted)", {1}), None),
    "nanoda": (None, (r"\Athread '[\w-]+' (?:\(\d+\) )?panicked at src/(?:tc|inductive|quot)\.rs:[\d:]+\n(?:assertion failed: self\.def_eq\(u, v\)$|no loose bvars allowed in infer$|ensur_sort could not|ensure_pi could not|infer_sort_of could not|"
                     r"expected a sort$|infer_proj prop$|Invalid projection: |Constructor argument was too large for|non-positive occurrence$)", {101, 134}), (r"\AError: export file declares unpermitted axiom", {1})),
    "con-leche": ((r"con-leche: accepted [1-9]\d* declarations", {0}), (r"con-leche: invalid: .*?\[at [\w ]+? (\S.*), fold position \d+\]", {1}), (r"con-leche: (?:not implemented yet|declined):", {2})),
    "con-ron": ((r"con-ron: accepted [1-9]\d* declarations", {0}), (r"con-ron: rejected: .*?\[at [\w ]+? (\S.*), fold position \d+\]", {1}), (r"con-ron: declined:", {2}))}

# What each says to the wrong proof of plant(), which is the same in every project. lean shows it, so the name in it has to be there.
MISFITS = {"lean": r"^\(kernel\) application type mismatch\n\s*(?:\(@?fun %s\s(?:.*\n)+?|failed to pretty print expression .*\n)argument has type\n\s*Prop → Prop\nbut function has type$", "nanoda": r"\Athread '[\w-]+' (?:\(\d+\) )?panicked at src/tc\.rs:[\d:]+\nassertion failed: self\.def_eq\(u, v\)$",
           "con-leche": r"^con-leche: invalid: application type mismatch \[at theorem ", "con-ron": r"^con-ron: rejected: application type mismatch \[at theorem "}

HOLES = {"nanoda": "in every Lean that this program knows, nanoda accepts a proof of `False` (ammkrn/nanoda_lib#97), and a compiled project can carry it"}  # a yes from these alone is no pass


def verdict(checker, code, text):
    """What the checker itself said, and the declaration it named. Neither an exit status nor words alone ever count."""
    if code is None:
        return "no verdict (time limit)", ""
    text = text.strip(); found = []
    for word, want in zip(("accepted", "refused", "declined"), SAYS[checker]):
        if want and code in want[1] and (m := re.search("^" + want[0] if want[0][:2] != "\\A" else want[0], text, re.M)):
            found.append((word, m[1] if m.groups() else ""))
    if not SAYS[checker][0] and code == 0 and not text:
        found.append(("accepted", ""))
    return found[0] if len(found) == 1 else ("no verdict (it was killed)" if code < 0 or code > 128 else "no verdict", "")


def kernel(p, checker, export, work, tag, jobs, planted=""):
    code, text, secs, mb = p.run(call_for(checker, export, jobs))
    (work / f"{checker}-{tag}.log").write_text(f"{text}\n== exit status {code}\n")
    lines = [x.strip() for x in text.splitlines() if x.strip()]
    at = next((i for i, x in enumerate(lines) if re.search(r"reject|invalid|mismatch|panicked|error|declin|implemented|axiom", x)), -1)
    said = " ".join(lines[at:][:2] if lines[at:] and lines[at].endswith(":") else lines[at:][:1])  # after a colon, the reason is on the next line
    v, at = verdict(checker, code, text)
    return {"verdict": v, "at": at, "seconds": round(secs, 1), "MB": mb, "said": (said or f"nothing (exit status {code})")[:400],
            **({"misfit": bool(re.search(MISFITS[checker].replace("%s", re.escape(planted)), text.strip(), re.M))} if planted else {})}


class Export:
    """The names, theorems, statements and axioms in an export, read without running anything of the project's."""
    TEXT = ("String.ofList", "Char.ofNat")  # what a string literal stands for, though it names neither
    QUOT = ("Quot", "Quot.mk", "Quot.lift", "Quot.ind")

    def __init__(self, path):
        parts, self.names, self.thm, self.other = {0: ()}, {0: ""}, {}, {}
        self.roots, self.sig, self.born, self.users, self.unsafe = {}, {}, {}, None, []  # each constant's expressions; its universe variables and type; the line of the ones that name_them adds; names, bound variables' included, that could pass for other text
        # Expression e holds the expressions one[e] and two[e]; or, if one[e] is -1, nothing; -2, the constant named two[e]; -3, what rest[e] says.
        self.one, self.two, self.rest, self.text = array("i"), array("i"), {}, False
        self.path, self.where, self.levels, at, end = path, array("q"), {0: 0}, 0, 0  # where each expression's line starts, for statement()
        self.named, self.lines, self.free = parts, {}, {}  # the parts of each name; where the line starts that declares it; and, of a theorem, the first number that no name has yet there
        app = re.compile(rb'\{"app":\{"arg":(\d+),"fn":(\d+)\},"ie":(\d+)\}\n').fullmatch  # seven lines in eight of a big export
        with open(path, "rb") as f:
            for n, line in enumerate(f):
                at = end; end += len(line)
                if m := app(line):
                    a, b, e = map(int, m.groups()); self.add(e, a, b); self.where.append(at); continue
                d = json.loads(line)
                if "in" in d:
                    part = d["str"] if "str" in d else d["num"]
                    if "str" in d and (unseen(part["str"]) or any(c in "«»`" for c in part["str"])):
                        self.unsafe.append(part["str"])
                    parts[d["in"]] = (*parts[part["pre"]], part["str"] if "str" in part else part["i"]); self.names[d["in"]] = shown(parts[d["in"]])
                elif "il" in d:
                    self.levels[d["il"]] = d
                elif "ie" in d:
                    self.where.append(at); c, inside = self.parts(d); text = "strVal" in d; self.text |= text
                    if c is None and not text and len(inside) in (0, 2):
                        self.add(d["ie"], *(inside or (-1, -1)))
                    elif "const" in d:
                        self.add(d["ie"], -2, c)
                    else:
                        self.add(d["ie"], -3, 0); self.rest[d["ie"]] = c, inside, text
                elif "thm" in d:
                    for x in d["thm"] if isinstance(d["thm"], list) else [d["thm"]]:
                        self.lines[x["name"]] = at; self.free[x["name"]] = len(self.names)
                        self.thm[self.names[x["name"]]] = (n, x); self.roots[self.names[x["name"]]] = [x["type"], x["value"]]; self.sig[x["name"]] = x["levelParams"], x["type"]
                elif "inductive" in d:
                    own = [x for k in ("types", "ctors", "recs") for x in d["inductive"][k]]
                    self.other.update({self.names[x["name"]]: what for k, what in (("types", "type"), ("ctors", "constructor"), ("recs", "recursor")) for x in d["inductive"][k]})
                    inside = [x["type"] for x in own] + [r["rhs"] for x in own for r in x.get("rules", [])]
                    self.roots.update({self.names[x["name"]]: inside for x in own}); self.sig.update({x["name"]: (x["levelParams"], x["type"]) for x in own}); self.lines.update((x["name"], at) for x in own)
                else:
                    for kind in ("def", "opaque", "axiom", "quot"):
                        for x in (d[kind] if isinstance(d.get(kind), list) else [d[kind]] if kind in d else []):
                            self.other[self.names[x["name"]]] = kind; self.roots[self.names[x["name"]]] = [x[k] for k in ("type", "value") if k in x]
                            self.sig[x["name"]] = x["levelParams"], x["type"]; self.lines[x["name"]] = at
                            if self.names[x["name"]] in (*self.TEXT, self.QUOT[0]):
                                self.born[self.names[x["name"]]] = n

    def line(self, f, e):
        """The line of an expression, as it stands in the export, which is open as f."""
        f.seek(self.where[e]); return json.loads(f.readline())

    def add(self, e, one, two):
        if e != len(self.one):
            stop(f"The export numbers its expressions out of order, at {e}. I can't read it.")
        self.one.append(one); self.two.append(two)

    @staticmethod
    def parts(d):
        """(constant or None, the expressions inside)"""
        if "const" in d:
            return d["const"]["name"], ()
        for k in ("app", "lam", "forallE", "letE", "proj"):
            if k in d:
                return (d[k].get("typeName") if k == "proj" else None), tuple(d[k][x] for x in ("fn", "arg", "type", "value", "body", "struct") if x in d[k])
        return (None, (d["mdata"]["expr"],)) if isinstance(d.get("mdata"), dict) and "expr" in d["mdata"] else (None, ())

    def walk(self, todo, seen):
        """The constants in these expressions, and whether there is a string literal. Skips what is in `seen`, and adds to it."""
        todo, found, text, one, two = list(todo), set(), False, self.one, self.two
        while todo:
            e = todo.pop()
            if e not in seen:
                seen.add(e); a = one[e]
                if a >= 0:
                    todo.append(a); todo.append(two[e])
                elif a == -2:
                    found.add(two[e])
                elif a == -3:
                    c, inside, t = self.rest[e]; todo += inside; text |= t
                    if c is not None:
                        found.add(c)
        return {self.names[c] for c in found}, text

    def mentions(self, name):
        """Every constant in the statement, « » included, so that «LT.lt» isn't taken for LT.lt. This doesn't go by how Lean prints it."""
        return sorted(self.walk([self.thm[name][1]["type"]], set())[0])

    def level(self, i):
        """A universe level, as text; a number where it is one."""
        d = self.levels[i]
        if not isinstance(d, dict):
            return d
        if "param" in d:
            return word(self.names[d["param"]])
        if "succ" in d:
            x = self.level(d["succ"]); return x + 1 if isinstance(x, int) else f"({x}+1)"
        k = "max" if "max" in d else "imax"; x, y = map(self.level, d[k])
        return max(x, y) if isinstance(x, int) and isinstance(y, int) and (k == "max" or y) else 0 if k == "imax" and y == 0 else f"({k} {x} {y})"

    def head(self, name):
        """A theorem's name with its universe variables."""
        us = self.thm[name][1]["levelParams"]; return word(name) + (".{" + ", ".join(word(self.names[u]) for u in us) + "}" if us else "")

    def told(self, f, c, count):
        """Whether the first `count` arguments of constant c settle its universe levels: each of its universe variables u is then the level of one of them,
        a type in Sort u, Type u and so on. Otherwise two statements could differ in the levels alone."""
        left, e = set(self.sig[c][0]), self.sig[c][1]
        line = lambda e: self.line(f, e)
        while left and count and "forallE" in (d := line(e)):
            b = line(d["forallE"]["type"])
            if "app" in b and self.one[b["app"]["fn"]] == -2 and self.names[self.two[b["app"]["fn"]]] == "outParam":
                b = line(b["app"]["arg"])  # outParam (Type u) is Type u, with a note for Lean's search
            if "sort" in b:
                u = self.levels[b["sort"]]
                while isinstance(u, dict) and "succ" in u:
                    u = self.levels[u["succ"]]
                left -= {u["param"]} if isinstance(u, dict) and "param" in u else set()
            e = d["forallE"]["body"]; count -= 1
        return not left

    def statement(self, name, most):
        """The statement as it stands in the compiled proofs, written out by this program: every argument, in order. What the project does to
        Lean's printing doesn't touch this. A variable is written o#1, with a number of its own, since no constant prints like that. Universe levels are
        left out only where they are numbers and the arguments settle them. Returns the text, cut at `most` letters, the names of variables and the
        strings in it, and whether it is whole."""
        root = self.thm[name][1]["type"]; todo, raw, loose, told = [root], {}, {}, {}; seen = [self.names[u] for u in self.thm[name][1]["levelParams"]]
        with open(self.path, "rb") as f:
            while todo:
                e = todo.pop()
                if e not in raw:
                    f.seek(self.where[e]); d = json.loads(f.readline()); raw[e] = d; todo += self.parts(d)[1]
        for e in sorted(raw):  # which variables an expression leaves open, as bits; what is inside always comes first
            d = raw[e]
            if "bvar" in d:
                loose[e] = 1 << d["bvar"]
            else:
                kind = next(k for k in d if k != "ie"); x = d[kind]; loose[e] = 0
                for k in ("fn", "arg", "type", "value", "struct", "expr", "body") if isinstance(x, dict) else ():
                    if k in x:
                        loose[e] |= loose[x[k]] >> (kind in ("lam", "forallE", "letE") and k == "body")
        def const(e):
            return self.names[raw[e]["const"]["name"]] if "const" in raw[e] else None
        def named(e, count):  # a constant with `count` arguments after it
            c, us = raw[e]["const"]["name"], [self.level(u) for u in raw[e]["const"]["us"]]
            if us and all(isinstance(u, int) for u in us):
                if (c, count) not in told:
                    with open(self.path, "rb") as f:
                        told[c, count] = self.told(f, c, count)
                us = [] if told[c, count] else us
            return word(self.names[c]) + (".{" + ", ".join(map(str, us)) + "}" if us else "")
        out, size, count, work = [], 0, 0, [(root, None, 0)]  # an expression, its variables, and 2 where it has to be one word, 1 to the left of an arrow
        while work:
            item = work.pop()
            if isinstance(item, str):
                out.append(item); size += len(item)
                if size > most:
                    return "".join(out)[:most], seen, False
                continue
            e, env, tight = item; d = raw[e]; todo = []
            if "bvar" in d:
                i = d["bvar"]
                while i and env:
                    env = env[1]; i -= 1
                todo = [env[0] if env else "(#unbound)"]
            elif "const" in d:
                todo = [named(e, 0)]
            elif "sort" in d:
                u = self.level(d["sort"]); todo = ["Prop" if u == 0 else "Type" if u == 1 else f"(Type {u - 1})" if isinstance(u, int) else f"(Sort {u})"]
            elif "natVal" in d:
                todo = [f"(#lit {d['natVal']})"]
            elif "strVal" in d:
                seen.append(json.dumps(d["strVal"], ensure_ascii=False)); todo = [json.dumps(d["strVal"])]
            elif "mdata" in d:
                todo = [(d["mdata"]["expr"], env, tight)]
            elif "proj" in d:
                todo = [f"(#{d['proj']['idx'] + 1} {word(self.names[d['proj']['typeName']])} ", (d["proj"]["struct"], env, 2), ")"]
            elif "app" in d:
                args, f = [], e
                while "app" in raw[f]:
                    args.append(raw[f]["app"]["arg"]); f = raw[f]["app"]["fn"]
                args.reverse(); a2 = raw[args[2]].get("app") if len(args) == 3 else None
                if a2 and const(f) == "OfNat.ofNat" and const(args[0]) == "Nat" and const(a2["fn"]) == "instOfNatNat" and "natVal" in raw[args[1]] and raw[args[1]]["natVal"] == raw[a2["arg"]].get("natVal"):
                    todo = [str(raw[args[1]]["natVal"])]  # the usual 2 : Nat, and only that
                else:
                    todo = [named(f, len(args)) if "const" in raw[f] else (f, env, 2), *(y for a in args for y in (" ", (a, env, 2)))]
                    todo = ["(", *todo, ")"] if tight == 2 else todo
            else:
                kind = next(k for k in ("lam", "forallE", "letE") if k in d); x = d[kind]; count += 1; given = self.names[x["name"]]
                if kind == "forallE" and not loose[x["body"]] & 1:
                    todo = [(x["type"], env, 1), " → ", (x["body"], ("", env), 0)]
                else:
                    seen.append(given); v = (given if re.fullmatch(r"[A-Za-z][A-Za-z0-9_']*", given) else "v") + f"#{count}"
                    todo = {"lam": ["fun (", v, " : ", (x["type"], env, 0), ") => "], "forallE": ["∀ (", v, " : ", (x["type"], env, 0), "), "],
                            "letE": ["let ", v, " : ", (x["type"], env, 0), " := ", *([(x["value"], env, 0)] if "value" in x else []), "; "]}[kind] + [(x["body"], (v, env), 0)]
                todo = ["(", *todo, ")"] if tight else todo
            work += reversed(todo)
        return "".join(out), seen, True

    def at_risk(self):
        """The constants that the replay of `leanchecker --from-export` can refuse though they are right: those that text puts at risk, and those that Quot does.
        It loads what a constant names, directly or through others, before it checks the constant. A string literal stands for two constants that it
        doesn't name (leanprover/lean4#15643, fixed after 4.35.0). And Quot.mk, Quot.lift and Quot.ind come only with Quot, which a theorem that
        names one of them needn't name (a comment on the same issue; fixed by #17160 in December 2026, after both releases)."""
        text, quot = self.text and LEAN == ANTT_LEAN, self.QUOT[0] in self.roots
        def named(roots):
            found, literal = self.walk(roots, set()); return found | {""} if literal else found  # "" stands for a string literal
        if self.users is None:
            self.users = {}
            for n, roots in self.roots.items() if text or quot else ():
                for c in named(roots):
                    self.users.setdefault(c, []).append(n)
        def reach(*names, without=()):
            todo, done = [*names], set()
            while todo:
                c = todo.pop()
                for n in self.users.get(c, ()):
                    if n not in done and n not in without:
                        done.add(n); todo.append(n)
            return done
        return (reach("") - (reach(self.TEXT[0]) & reach(self.TEXT[1])) if text else set(),
                reach(*self.QUOT[1:], without=self.QUOT) - reach(self.QUOT[0], without=self.QUOT) if quot else set())

    def ready(self, name, need):
        """Whether the constants that name_them would add to this theorem's proof are declared before it: an export is read from top to bottom."""
        return all(self.born.get(c, 1 << 60) < self.thm[name][0] for c in (*(self.TEXT if need[0] else ()), *(self.QUOT[:1] if need[1] else ())))

    def name_them(self, export, to, needs):
        """Writes the proof p of each theorem T in `needs` as (fun (x : T) _ _ _ => x) p String.ofList Char.ofNat (∀ (a : Prop) (r : a → a → Prop), Quot r), the
        first two if its need[0] says so and the last if need[1] does. A checker takes that if it takes p as a proof of T, and only then, as long as these
        constants stand before it in the export (`ready`), and it names them, so the replay loads them first. p stands outside the new binders: under them,
        a variable that p leaves unbound would be caught by one, and a proof that is none would pass."""
        k = len(self.one) + 10; ids = {v: i for i, v in self.names.items()}  # above those that plant() adds
        dump = lambda d: json.dumps(d, separators=(",", ":")) + "\n"
        with open(export, encoding="utf-8") as f, open(to, "w", encoding="utf-8") as g:
            def put(**e):
                nonlocal k
                g.write(dump({**e, "ie": k})); k += 1; return k - 1
            for line in f:
                if '"thm"' in line and "thm" in (d := json.loads(line)):
                    for x in d["thm"] if isinstance(d["thm"], list) else [d["thm"]]:
                        if need := needs.get(self.names[x["name"]]):
                            bound = lambda ty, body: {"binderInfo": "default", "body": body, "name": x["name"], "type": ty}
                            more = [(self.roots[n][0], put(const={"name": ids[n], "us": []})) for n in self.TEXT] if need[0] else []
                            if need[1]:
                                prop, v0, v1 = put(sort=0), put(bvar=0), put(bvar=1)
                                r = put(forallE=bound(v0, put(forallE=bound(v1, prop))))
                                q = put(app={"arg": v0, "fn": put(app={"arg": v1, "fn": put(const={"name": ids[self.QUOT[0]], "us": [0]})})})
                                more.append((prop, put(forallE=bound(prop, put(forallE=bound(r, q))))))
                            e = put(bvar=len(more))
                            for ty in (*(ty for ty, _ in reversed(more)), x["type"]):
                                e = put(lam=bound(ty, e))
                            for arg in (x["value"], *(arg for _, arg in more)):
                                e = put(app={"arg": arg, "fn": e})
                            x["value"] = e
                    line = dump(d)
                g.write(line)

    def odd_axioms(self, name):
        """The axioms beyond Lean's three that a theorem rests on. Not asked of Lean: a project can redefine `#print axioms`."""
        odd = {n for n, kind in self.other.items() if kind == "axiom" and n not in STANDARD}
        todo, done, seen = [name] if odd else [], set(), set()
        while todo:
            n = todo.pop()
            if n not in done:
                done.add(n); found, text = self.walk(self.roots.get(n, []), seen); todo += [*found, *(self.TEXT if text else ())]
        return sorted(odd & done)


def plant(x, export, name, to):
    """Writes the export as far as the last of the theorems, and gives that one a wrong proof: (fun (h : ∀ p : Prop, p) => h ((fun p : Prop => p) T)) (fun p : Prop => p), where T is its
    statement. All of that fits but the last piece, which takes a proposition to itself and not to a proof of it. It is wrong whatever T is, and a checker that has just found T to be a
    proposition has nothing heavy left to do, so a crash here is no excuse. The variables get a name that the export doesn't have: nanoda takes no expression twice."""
    n, own = x.thm[name]; at = x.lines[own["name"]]; e = bisect.bisect_left(x.where, at); v, fresh = x.free[own["name"]], "planted"
    while (fresh,) in x.named.values():
        fresh += "'"
    with open(export, "rb") as f, open(to, "wb") as g:
        there = [next((k for k in range(e) if x.one[k] == -1 and x.line(f, k).get(what) == 0), None) for what in ("sort", "bvar")]
        f.seek(0); left = at
        while left:
            part = f.read(min(left, 1 << 24)); g.write(part); left -= len(part)
        line = json.loads(f.readline()); write = lambda d: g.write(json.dumps(d, separators=(",", ":"), sort_keys=True).encode() + b"\n")
        def put(**what):
            nonlocal e
            write({**what, "ie": e}); e += 1; return e - 1
        write({"in": v, "str": {"pre": 0, "str": fresh}})
        prop = put(sort=0) if there[0] is None else there[0]; var = put(bvar=0) if there[1] is None else there[1]
        bound = lambda ty, body: {"binderInfo": "default", "body": body, "name": v, "type": ty}
        every, same = put(forallE=bound(prop, var)), put(lam=bound(prop, var))
        use = put(app={"arg": put(app={"arg": own["type"], "fn": same}), "fn": var})
        own = {**own, "value": put(app={"arg": same, "fn": put(lam=bound(every, use))})}; was = line["thm"]
        write({"thm": [own if y["name"] == own["name"] else y for y in was] if isinstance(was, list) else own})
    return fresh


def refuses(r, name):
    """Whether a checker has refused the wrong proof: at this theorem, if it says where, and for what is wrong with it. Lean's replay can refuse a right theorem too (at_risk)."""
    return r["verdict"] == "refused" and (not r["at"] or loose(r["at"]) == loose(name)) and r["misfit"]


MOST_LEVELS = 8
# AnTT's kinds of error that say that something doesn't fit. The others are about its own limits, or about what its translator wrote: two universe variables that come out under one name, say
MISFIT = "TypeMismatch BoundaryMismatch IndexMismatch FieldMismatch ExpectedType ExpectedFunction ExpectedRecord ExpectedPath CofibrationNotEntailed InvalidSignature NotStrictlyPositive".split()


def antt(p, x, module, names, work, jobs, extra="", edit=None):
    """Dump, translate, check, by the steps of antt/mathlib/tools/run.sh (Apache-2.0). Returns a verdict and the stage that gave it."""
    tools, t0 = ANTT / "mathlib/tools", time.monotonic(); own = {tie.show(parse(n)): n for n in names}
    shutil.rmtree(work, ignore_errors=True); (work / "lean").mkdir(parents=True); (work / ".mathlib-antt").touch(); (work / "out").mkdir()
    env = {**p.env, "LEAN_SYSROOT": str(SYS), "LEAN_PATH": ":".join(x for x in [str(work / "lean"), extra, p.path] if x), "LEAN_STACK_SIZE_KB": "2000000",
           "JOBS": str(jobs), "TR_THREADS": str(jobs), "TR_OV": str(work / "overrides.dump"), "PATH": f"{ANTT}/target/release:{SYS}/bin:{p.env['PATH']}"}
    log = open(work / "log.txt", "w")
    peak, over = [0], []
    def step(stage, call, cwd=None):
        code, text, secs, mb = sh(["bash", "-c", 'ulimit -s hard; exec "$@"', "-", *call], cwd, env, p.limit)
        if code is None: over.append(stage)
        log.write(f"== {stage}: exit {code}, {secs:.1f} s, {mb} MB\n{text}\n"); log.flush(); peak[0] = max(peak[0], mb)
        return code, text
    def end(v, stage, said):
        return {"verdict": v + " (time limit)" * (v == "no verdict" and bool(over)), "stage": stage, "seconds": round(time.monotonic() - t0, 1), "MB": peak[0], "said": " ".join(said.split())[:300]}
    has_mathlib = not extra and any((Path(d) / "Mathlib.olean").exists() for d in p.path.split(":"))  # the controls need none of the project's
    dump, c = work / "lean/dump", work / "lean/Dump.c"
    shutil.copytree(tools / "translate/base", work / "base", symlinks=False)
    for call, cwd in (([SYS / "bin/lean", "-c", c, "Dump.lean"], tools / "translate/lean"), ([SYS / "bin/leanc", "-O2", "-o", dump, c, "dump.c"], tools / "translate/lean"),
                      ([SYS / "bin/lean", "-o", work / "lean/TrOv.olean", "TrOv.lean"], work / "base"), ([dump, work / "overrides.dump", "-a", "TrOv"], None),
                      ([dump, work / "lean.dump", *(["-i", "Mathlib"] if has_mathlib else []), "-i", module, *(y for n in own for y in ("-r", n))], None)):
        code, text = step("dump", call, cwd)
        if code != 0:
            return end("no verdict", "reading the compiled files", text[-300:])
    table = {row.split("\t")[0] for row in (work / "base/NAMES.tsv").read_text("utf-8").splitlines()[1:]}; listed = official.load(CORE_FILE)[1]
    if many := next((n for n in names if len(x.thm[n][1]["levelParams"]) > MOST_LEVELS), ""):
        return end("declined", "translator", f"{many} has {len(x.thm[many][1]['levelParams'])} universe variables. AnTT would have to judge it apart for each choice of those that are 0, and this program stops at {MOST_LEVELS}. Ask for the rest without it")
    if built := [n for k, n in own.items() if k in table]:
        return end("declined", "translator", f"AnTT has its own {built[0]} and judges no other, so nothing was asked of it here. Ask for the rest without that one")
    lean = lambda n: bool(q := parse(n)) and official.name_hash(q) in listed
    under, beside = [], []
    said, read, lemma, zeros = tie.check(x, names, work / "lean.dump", work / "overrides.dump", table, lean, under, beside)  # is what it read what the export has, and will it be taken as that?
    if not said:  # and does Lean's kernel take the statements and all that stands under them, from nothing, and what else did only AnTT's reader see?
        (work / "under.json").write_text(json.dumps({"under": under, "asked": [list(parse(n)) for n in names], "beside": beside}, ensure_ascii=False), "utf-8")
        code, text = step("types", [SYS / "bin/lean", "--run", HERE / "Types.lean", *(["Mathlib"] if has_mathlib else []), module, work / "under.json"])  # the same modules in the same order as above
        said, copies = vouched(code, text, len(under), len(beside))
    if said:
        return end("no verdict", "reading the compiled files", said)
    given = dict(own); forms = {}  # what AnTT is asked for: the theorem itself, or one for each choice of universe variables that are 0
    for w, (k, zero) in zeros.items():
        forms.setdefault(k, {})[w] = own[k] + (f", with {' = '.join(zero)} = 0" if zero else "")
    own = {w: said for k, n in own.items() for w, said in forms.get(k, {k: n}).items()}
    def plain(text):  # in our words
        for w in sorted(zeros, key=len, reverse=True):
            text = text.replace(w, f"({by_name[w]})" if zeros[w][1] else by_name[w])
        return re.sub(re.escape(stem) + r"-(\d+)", lambda m: own.get(m[0], m[0]), text)
    code, text = step("translate", [TR, "run", work / "lean.dump", work / "out", work / "base", *own])
    if code != 0:
        return end("no verdict", "translator", text[-300:])
    if edit:
        edit(work / "out/draft")
    changed = [x.split("\t") for x in (work / "out/changed.tsv").read_text("utf-8").splitlines()]  # its translator may write a statement another way, if the proof doesn't fit it
    if other := [{**given, **own}[n] for n, _, what in changed if n in {**given, **own} and what.startswith("statement")]:
        return end("no verdict", "translator", f"it wrote another statement in the place of this one, since the proof didn't fit: {', '.join(other)}")
    by_name = own; stem, own = numbered(work / "out/draft", own, x.named.values())
    (work / "theorems.tsv").write_text("".join(f"{k}\t{said}\n" for k, said in own.items()), "utf-8")
    code, text = step("check", [sys.executable, tools / "check.py", work, ANTT, *own])
    lines = text.splitlines(); last = next((x for x in reversed(lines) if x.startswith(("PASSED", "FAILED"))), "no last line")
    if code == 0:
        m = re.search(r"PASSED: (\d+ of \d+) declarations; each kernel checked (\d+) items", last)
        r = end("accepted", "both kernels", last); r.update(read=read, beside=len(beside), copies=copies, declarations=m and m[1], items=m and int(m[2]), changed=[f"{n}: {what}" for n, _, what in changed])
        r["zeros"] = sum(bool(zero) for _, zero in zeros.values()); r["axioms"] = {own[n]: ax for n, ax in re.findall(r"^-- (.+)\n(?:(?!-- it rests on).*\n)*-- it rests on.*?axioms: ?(.*)$", text, re.M) if n in own}
        same = {n: same_sides(work / "statements" / f"{k}.txt") for k, n in own.items()}
        if lost := [n for n in same if same[n] is None]:
            return end("no verdict", "check", f"it accepted them, but what it says that it proved wasn't found for {', '.join(lost)}")
        r["same_sides"] = [n for n in same if same[n]]
        return r
    out = (work / "left-out.tsv").read_text("utf-8").splitlines() if (work / "left-out.tsv").exists() else []
    failed = [x.split("\t") for x in (work / "out/fail.tsv").read_text("utf-8").splitlines()] if (work / "out/fail.tsv").exists() else []; why = {x[3]: x[2] for x in failed if len(x) > 3}
    rows = [x.split("\t") for x in out]; rows = [[plain(a), b, f"{c}: {why[b]}" if c == "not translated" and b in why else c] for a, b, c in rows]; gone = {x.split("\t")[0] for x in out}; total = re.search(r"^\[-?\d+ s\] \d+ of (\d+) declarations are kept", text, re.M)  # its clock can step back, and then it prints a time below 0
    left = {"left_out": {"of": total and int(total[1]), "first": [f"{x[0]}: {x[2]}" for x in rows if not x[2].startswith("uses ")], "by_use": sum(x[2].startswith("uses ") for x in rows),
                         "asked_out": [n for k, n in own.items() if k in gone], "asked_kept": [n for k, n in own.items() if k not in gone]}} if rows else {}
    cause = next((x for x in rows if not x[2].startswith("uses ")), ("",)); first, last = " ".join(cause), plain(last)
    if code == 1:
        if cause[-1].startswith("not translated"):
            return {**end("declined", "translator", first + (f". It may be about this: {lemma}" if lemma else "")), **left}
        if lemma:
            return {**end("no verdict", "elaborator and main kernel" if first else "kernels", f"{lemma}. So its refusal may be about that: {first or last}"), **left}
        kind = re.match(r"rejected (\w+):", cause[-1])
        if (kind[1] not in MISFIT) if kind else "antt-core didn't pass" not in last:
            return {**end("no verdict", "elaborator and main kernel" if first else "check", f"not that the proof is wrong: {first or last}"), **left}
        return {**end("refused", "elaborator and main kernel" if first else "kernels", first or last), **left}
    blocked = [x for x in failed if x[0] in by_name]  # a theorem that the translator wrote nothing at all for
    if blocked and ("the drafts don't have each name once" in last or "there are no drafts in" in last):
        return end("declined", "translator", f"{by_name[blocked[0][0]]}: {blocked[0][2]}. It stopped there, so it says nothing of any of the theorems. "
                   f"The ones that it can't write down: {', '.join(by_name[x[0]] for x in blocked)}")
    return {**end("no verdict", "check", first or last), **left}


LEAN_NAME = re.compile(rb'(?<="lean":)\s*"(?:[^"\\]|\\.)*"')  # inside a text a quote would have a \ before it


def numbered(draft, own, taken):
    """AnTT's script writes what it has proved to a file that it calls by the theorem's name, and some names it takes for its own: `axioms`, Final.grh. A theorem can have any name, also the path of another one's file. So in
    the drafts those asked for get numbers for names, asked-1 and so on, with a word that no name in the export has in it, and none in the drafts: those have some that the export hasn't. Returns the word, and what we call the theorem for each number."""
    files = {f: f.read_bytes() for f in draft.glob("*.jsonl")}
    written = [m[0].decode("utf-8", "replace") for was in files.values() for m in LEAN_NAME.finditer(was)]  # as the drafts write them, in quotes and with \ before some letters, which "asked" hasn't
    stem = "asked"
    while any(stem in str(part) for parts in taken for part in parts) or any(stem in w for w in written):
        stem += "_"
    number = {w: f"{stem}-{i}" for i, w in enumerate(own, 1)}
    def other(m):
        w = json.loads(m[0]); return json.dumps(number[w]).encode() if w in number else m[0]
    for f, was in files.items():
        now = b"\n".join(LEAN_NAME.sub(other, line, count=1) for line in was.split(b"\n"))
        if now != was:
            f.write_bytes(now)
    return stem, {number[w]: said for w, said in own.items()}


def vouched(code, text, under, beside):
    """What Types.lean found wrong with the statements and what stands under them, or with what only AnTT's reader saw, or nothing; and how many second copies it found."""
    try:
        r = json.loads(text.splitlines()[-1]) if code == 0 else {}
    except (ValueError, IndexError):
        r = {}
    if r.get("bad"):
        name, why, of_a_type = r["bad"]
        return (f"the compiled files don't have {name} as Lean's kernel makes it ({why}), and AnTT's translator would go by the files" if of_a_type else
                f"Lean's kernel doesn't vouch for {name}, which is one of these theorems or stands under its statement: {why}. AnTT's translator can simplify such a thing to one that makes sense, so it would judge another statement"), 0
    if r.get("hidden"):
        return f"a name in the compiled files, {r['hidden'][0]}, {r['hidden'][1]}", 0
    if r.get("odd"):
        return f"AnTT's reader takes the first {r['odd'][0]} in the compiled files, and {'the export has another' if r['odd'][2] else 'the export has none'}. Lean's kernel doesn't vouch for that one: {r['odd'][1]}", 0
    if not r or r["missed"] or r["under"] != under or not r["tried"] or r["beside"] != beside:
        return "the look at what stands under the statements, with Lean's kernel, failed its own test: " + text[-300:], 0
    return "", r["copies"]


def same_sides(path):
    """True if the statement in AnTT has x = x anywhere in it. Some Lean facts become that, and then a pass says nothing of that part.
    None if there is no statement to read."""
    lines = path.read_text("utf-8").splitlines() if path.exists() else []
    at = max((i for i, x in enumerate(lines) if x.startswith("-- it rests on")), default=0)  # the theorem comes right before this, and what it uses before that
    if not at or not (own := re.match(r'"[^"]+"(?: \{[^}]*\})? : ', lines[at - 1])):
        return None
    line = lines[at - 1][own.end():]
    for m in re.finditer(r'"(?:std\.Path\.◌≡◌|ml\.Base\.Logic\.(H?)Eqᵖ)"', line):  # inside a proposition used as a value, equality has another name
        want, args, depth, cur, quoted = 6 if m[1] else 3, [], 0, "", False  # what follows it, up to the end of its bracket: A a b, or A code a B code b
        for c in line[m.end():] + " ":
            quoted ^= c == '"'
            depth += 0 if quoted else (c in "({⦃") - (c in ")}⦄")
            if depth < 0 or (c == " " and depth == 0 and not quoted):
                if cur.startswith("{") and args and args[-1] == "record":
                    args[-1] += cur  # a pair is written as two words, record {0 = a; 1 = b}
                elif cur and not cur.startswith(("{", "⦃")):
                    args.append(cur)
                cur = ""
                if depth < 0 or (len(args) == want and args[-1] != "record"):
                    break
            else:
                cur += c
        if len(args) == want and args[-1] == args[2 if m[1] else 1]:
            return True
    return False


def antt_fault(folder):
    """The false twin for AnTT, planted AFTER the translator, which stops Lean's unchecked false theorem before any kernel sees it."""
    n = 0
    for f in folder.glob("*.jsonl"):
        out = []
        for line in open(f, encoding="utf-8"):
            d = json.loads(line)
            if str(d.get("lean", "")).startswith("SecondCheckFixture.true_sum"):
                for part in ("sig", "term", "body"):
                    if d.get(part):
                        d[part], k = re.subn(r"(?<![\w.])15(?![\w.])", "16", d[part]); n += k
                line = json.dumps(d, ensure_ascii=False) + "\n"
            out.append(line)
        f.write_text("".join(out), "utf-8")
    (folder.parent / "fault.txt").write_text(str(n))


def main():
    a = argparse.ArgumentParser(usage=__doc__); a.add_argument("project"); a.add_argument("module"); a.add_argument("names", nargs="*")
    a.add_argument("--names", dest="file"); a.add_argument("--work", required=True); a.add_argument("--skip", default="")
    a.add_argument("--jobs", type=int, default=4); a.add_argument("--limit", type=int, default=900); o = a.parse_args()
    if o.file and not Path(o.file).is_file():
        stop(f"there is no file {o.file}", 2)
    if not Path(o.project).is_dir():
        stop(f"there is no folder {o.project}", 2)
    lines = [x.strip() for x in Path(o.file).read_text("utf-8").splitlines()] if o.file else []
    typed = [*o.names, *(y for x in lines for y in re.findall(r"(?:«[^»]*»|[^\s«»])+", x))]; work = Path(o.work).resolve()
    if not typed:
        a.error("name at least one theorem")
    if wrong := [n for n in typed if not parse(n)]:
        stop("not a name as Lean writes one: " + ", ".join(wrong), 2)
    if not parse(o.module):
        stop(f"not a module's name as Lean writes one: {o.module}", 2)
    if wrong := [n for n in typed if any(isinstance(x, int) for x in parse(n))]:
        stop("nothing was checked: Lean reads a number after a dot as a part of what stands before it, so it would print another statement than "
             "the one that is checked: " + ", ".join(wrong))
    typed = {shown(parse(n)): n for n in typed}; names = list(typed)  # as shown here; and as given, which is what Lean gets
    if work.exists() and not (work / ".secondcheck").exists():
        stop(f"{work} exists and isn't a folder of mine", 2)
    shutil.rmtree(work, ignore_errors=True); work.mkdir(parents=True); (work / ".secondcheck").touch()
    t0, skip = time.monotonic(), {x for x in o.skip.split(",") if x}
    pin = asked_for(Path(o.project).resolve()); known = {f"leanprover/lean4:v{v}": v for v in RELEASES}
    if pin and pin not in known:
        stop(f"nothing was checked: this needs Lean {' or '.join(RELEASES)}, and the project's lean-toolchain asks for {pin!r}, not {' or '.join(map(repr, known))}")
    judge_by(known.get(pin, ANTT_LEAN))
    if not (SYS / "bin/lean").is_file():
        stop(f"this needs Lean {LEAN}: elan toolchain install {PIN}")
    if LEAN != ANTT_LEAN and "antt" not in skip:
        stop(f"AnTT reads only Lean {ANTT_LEAN}, and this project is for {LEAN}. Run it with --skip antt", 2)
    p = Project(o.project, o.jobs, o.limit); kernels = [k for k in ("lean", "nanoda", "con-leche", "con-ron") if k not in skip]
    unknown = skip - set(SAYS) - {"antt"}
    if unknown or skip >= {*SAYS, "antt"}:
        stop(f"--skip: {'no checker is called ' + ', '.join(sorted(unknown)) if unknown else 'that leaves no checker'}", 2)
    made = made_by()
    if made[CORE_FILE.name] != CORE_SHA:
        stop(f"nothing was checked: {CORE_FILE} isn't the file that this version was made with")
    if f"version {LEAN}," not in p.lean:
        stop(f"{SYS} should hold Lean {LEAN}, and says: {p.lean or 'nothing'}")
    if core := p.own_core():
        stop("nothing was checked: the project's folders hold their own copy of a part of Lean's library, which Lean would load instead of the real one. "
             "Delete it and build again: " + ", ".join(core[:4]) + (f" and {len(core) - 4} more" if len(core) > 4 else ""))
    say = lambda s: print(f"[{time.monotonic() - t0:.0f} s] {s}", flush=True)

    src = p.sources(); notes = []
    for f in src:
        for n, line in enumerate(f.read_text("utf-8", errors="replace").splitlines(), 1):
            notes += [f"{why}: {f.relative_to(p.root)}:{n}: {line.strip()[:120]}" for why, pat in SCAN.items() if re.search(pat, line)]
    digest = {str(f.relative_to(p.root)): hashlib.sha256(f.read_bytes()).hexdigest() for f in src}

    # statements, as Lean prints them; controls compiled fresh
    fix = work / "fixture"; fix.mkdir(); shutil.copy(HERE / "Fixture.lean", fix / "SecondCheckFixture.lean")
    c, text, *_ = p.run(["lean", "-R", fix, "-o", fix / "SecondCheckFixture.olean", fix / "SecondCheckFixture.lean"])
    if c != 0:
        stop("the controls didn't compile, so nothing was checked: " + text[-600:])
    ask = work / "Ask.lean"; ask.write_text(f"import {o.module}\nset_option pp.fullNames true\nset_option pp.deepTerms true\nset_option pp.maxSteps 100000000\n" + "".join(f"#check @_root_.{n}\n" for n in typed.values()))
    F = "SecondCheckFixture."
    def digest_of(f):
        with open(f, "rb") as g:
            return hashlib.file_digest(g, "sha256").hexdigest()
    with ThreadPoolExecutor(5) as ex:
        same = ex.submit(fingerprint)
        jobs = [ex.submit(p.export, o.module, typed.values(), work / "project.ndjson"), ex.submit(p.export, "SecondCheckFixture", [F + "false_sum"], work / "false.ndjson", str(fix)),
                ex.submit(p.export, "SecondCheckFixture", [F + "true_sum"], work / "true.ndjson", str(fix))]
        for j in jobs:
            if j.result()[0] != 0:
                stop("the exporter failed: " + j.result()[1][-600:])
        if same.result() != OFFICIAL:
            stop(f"nothing was checked: the Lean in {SYS} isn't the official {LEAN} for x86-64 Linux, or it was altered. Its fingerprint: {same.result()}")
    given = digest_of(work / "project.ndjson"); say(f"exported {(work / 'project.ndjson').stat().st_size / 1e6:.0f} MB")
    beside = ThreadPoolExecutor(1); meaning = beside.submit(core_meaning, work / "project.ndjson", work / "true.ndjson", o.limit)
    x = Export(work / "project.ndjson")
    if x.unsafe:
        stop("nothing was checked: the compiled files hold a name with a line break, another unseen character, « » or a backquote inside it. Printed, such a name can "
             "pass for something else: " + ", ".join(sorted({ascii(n) for n in x.unsafe})[:3]))
    lost = [f"{n} ({'a ' + x.other[n] if n in x.other else 'not there, or private'})" for n in names if n not in x.thm]
    if lost:
        stop("these aren't theorems in the compiled files, so nothing was checked: " + ", ".join(lost))
    core, wrong = meaning.result()
    if wrong:
        stop(wrong)
    say(f"{core['shared']} names of Lean's own library mean what they should")
    uses = {n: x.mentions(n) for n in names}; heads = {n: x.head(n) for n in names}; listed = official.load(CORE_FILE)[1]
    other = {n: [u for u in y if not (q := parse(u)) or official.name_hash(q) not in listed] for n, y in uses.items()}
    read = {n: x.statement(n, 2_000_000) for n in names}; cut = [n for n, (_, _, whole) in read.items() if not whole]
    (work / "statements-read.txt").write_text("".join(f"{heads[n]} :\n  {t}{'' if whole else ' … (cut here)'}\n\n" for n, (t, _, whole) in read.items()), "utf-8")
    again = {n: readback.agrees(x, n, t) for n, (t, _, whole) in read.items() if whole}  # each is read back and compared with the export
    if wrong := [f"{n} ({said})" for n, said in again.items() if said]:
        stop("nothing was checked: this program wrote a statement out in a way that doesn't read back as the one in the compiled files. That is a fault in its writing or "
             "its reading, or a name that it doesn't expect: " + "; ".join(wrong)[:600])
    code, text, *_ = sh(["lake", "build", "--no-build", "+" + o.module], p.root, p.env, o.limit)
    stale = "" if code == 0 else " ".join(text.split())[-200:] or f"exit status {code}"
    wrap, left = {}, {}  # the theorems written another way for `lean`, and what it can refuse though it's right
    target = max(names, key=lambda n: x.thm[n][0])  # which theorem gets a wrong proof: the last one, so that all the rest is there. Without it, the con- checkers can decline what they take in other company
    if kernels:
        planted = plant(x, work / "project.ndjson", target, work / "fault.ndjson")
    if "lean" in kernels:
        kinds = x.at_risk(); risk = {n: tuple(n in kind for kind in kinds) for n in kinds[0] | kinds[1]}
        wrap = {n: need for n, need in risk.items() if n in x.thm and x.ready(n, need)}; left = {n: need for n, need in risk.items() if n not in wrap}
        # The wrong proof names nothing beyond the statement, so what the right one named is missing: it gets all that stands before it
        extra = x.text and LEAN == ANTT_LEAN and x.ready(target, (True, False)), x.ready(target, (False, True))
        needs = {"project": wrap, "fault": {**wrap, target: extra} if any(extra) else wrap}
        for tag in needs:
            if needs[tag]:
                x.name_them(work / f"{tag}.ndjson", work / f"{tag}-lean.ndjson", needs[tag])

    R = {k: {} for k in kernels}
    if "antt" not in skip:
        R["antt"] = {}
    def do(k, tag):
        if k != "antt":
            r = kernel(p, k, work / f"{tag}{'-lean' if k == 'lean' and needs.get(tag) else ''}.ndjson", work, tag, o.jobs, planted if tag == "fault" else "")
            if k == "lean" and tag == "project" and r["verdict"] == "refused" and (at := [n for n in x.roots if loose(n) == loose(r["at"])]) and set(at) <= set(left):
                r["verdict"] = "no verdict (known fault)"  # mostly a definition; only theorems are written another way, so that no statement changes
                r["said"] = (f"Lean {LEAN}'s replay can refuse a right declaration " + ("that names Quot.mk, Quot.lift or Quot.ind but not Quot (leanprover/lean4#17160, fixed later). " if left[at[0]][1] else "with a string literal in it (leanprover/lean4#15643, fixed later). ") +
                             "It stopped there, so it says nothing of the theorems. It said: " + r["said"])
        elif tag == "project":
            r = antt(p, x, o.module, names, work / "antt-project", o.jobs)
        elif tag == "false":
            r = antt(p, true, "SecondCheckFixture", [F + "true_sum"], work / "antt-false", o.jobs, str(fix), antt_fault)
            count = work / "antt-false/out/fault.txt"
            if not count.exists() or count.read_text() == "0":
                r["verdict"] = "no verdict"; r["said"] = "the fault was not planted. " + r["said"]
        else:
            r = antt(p, true, "SecondCheckFixture", [F + "true_sum"], work / "antt-true", o.jobs, str(fix))
        R[k][tag] = r; say(f"{k:10} {tag:8} {r['verdict']}, {r['seconds']} s" + (f", stage: {r['stage']}" if "stage" in r else ""))
    true = Export(work / "true.ndjson"); small = [(k, t) for k in R for t in ("false", "true")]
    big = [(k, "project") for k in R] + [(k, "fault") for k in kernels]
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(lambda x: do(*x), small))
    # A checker can take several GB on a large export, and three at once once stopped a 15 GB machine. So each job states what it may
    # take, from runs on a 59 MB export, and waits until that fits in the memory that was free at the start, less a quarter.
    size = (work / "project.ndjson").stat().st_size / 1e6
    free = int(re.search(r"MemAvailable:\s+(\d+)", Path("/proc/meminfo").read_text())[1]) / 1024 * 0.75
    need = {k: min(free, 300 + size * NEED[k]) for k in R}
    gate, held = threading.Condition(), [0.0]
    def budgeted(x):
        with gate:
            gate.wait_for(lambda: held[0] + need[x[0]] <= free); held[0] += need[x[0]]
        try:
            do(*x)
        finally:
            with gate:
                held[0] -= need[x[0]]; gate.notify_all()
    with ThreadPoolExecutor(4) as ex:
        list(ex.map(budgeted, sorted(big, key=lambda x: -need[x[0]])))
    judged = [k for k in kernels if R[k]["project"]["verdict"] == "accepted"]

    # Printing a project's statements runs whatever code the project has for printing. Such code once rewrote the export while it was being
    # checked, and 2 + 2 = 5 passed. So it comes last, and the export has to be what it was.
    if digest_of(work / "project.ndjson") != given:
        stop("nothing was checked: the export changed while the checkers ran. Something in the project may have done that")
    lean_says = p.run(["lean", ask]); (work / "statements.txt").write_text(lean_says[1])
    if lean_says[0] != 0:
        stop("no report: Lean can't load this module next to its own core library, or can't print its statements. Lean says: " + " ".join(lean_says[1].split())[:300])

    def failed(k, r):
        """The first control that this checker failed, or nothing. The fault in the project's export counts only where the project itself was accepted."""
        at = r["false"].get("at", "")
        if r["false"]["verdict"] != "refused" or (at and not at.startswith(F + "false_sum")):
            return "the false theorem"
        if r["true"]["verdict"] != "accepted":
            return "the true theorem"
        return "the wrong proof" if k in judged and not refuses(R[k]["fault"], target) else ""
    tag_of = {"the false theorem": "false", "the true theorem": "true", "the wrong proof": "fault"}
    def how(r, what):  # a control that the time limit stopped shows nothing wrong with the checker, and more time can mend it
        return ("time limit" if r[tag_of[what]]["verdict"] == "no verdict (time limit)" else "failed") + " on " + what
    bad = {k: failed(k, r) for k, r in R.items()}
    odd = {n: y for n in names if (y := x.odd_axioms(n))}
    final = {k: (f"no verdict ({how(r, bad[k])})" if bad[k] else r["project"]["verdict"]) for k, r in R.items()}
    yes = [k for k, v in final.items() if v == "accepted"]; hollow = [k for k in yes if k in HOLES] if len(yes) == len(final) and set(yes) <= set(HOLES) else []
    status = 1 if "refused" in final.values() or odd else 0 if final and len(yes) == len(final) and not stale and not cut and not hollow else 3

    many = lambda n: f"{n} theorem{'s' * (n != 1)}"
    L = [f"# secondcheck: {o.module}, {many(len(names))}", "", f"Run {time.strftime('%Y-%m-%d %H:%M')}, {time.monotonic() - t0:.0f} s. {p.lean}", "", "Made by " + ", ".join(f"{n} {h[:16]}" for n, h in made.items()) + " (SHA-256).", "",
         "| checker | the theorems | false control | true control | fault in this project's export | time | memory |", "|---|---|---|---|---|---|---|"]
    for k, r in R.items():
        j = r["project"]; L.append(f"| {k} | **{final[k]}** | {r['false']['verdict']}{' by the ' + r['false']['stage'] if k == 'antt' else ''} | {r['true']['verdict']} | {'not run' if k not in kernels else 'not counted' if k not in judged else r['fault']['verdict'] + ('' if r['fault']['verdict'] != 'refused' or bad[k] != 'the wrong proof' else ' elsewhere' if r['fault']['misfit'] else ' for another reason')} | {j['seconds']} s | {('at least ' if 'time limit' in j['verdict'] else '') + str(j['MB']) + ' MB' if j.get('MB') else 'not measured'} |")
    L += ["", "**The compiled files may not match the sources below.** Lake says:", *block(stale)] if stale else []
    L += ["", f"**This is no pass.** Only {' and '.join(hollow)} judged these, and {'; '.join(HOLES[k] for k in hollow)}. Run it with another checker."] if hollow else []
    if kernels:
        L += ["", "The fault in this project's export is a wrong proof of one of the theorems:", *block(f"{target}: " + "; ".join(f"{k} {r['verdict']}" + (f" at {r['at']}" if r["at"] else "") for k in kernels for r in [R[k]["fault"]]))]
    if wrap:
        kinds = [(sum(y[i] for y in wrap.values()), added, what) for i, (added, what) in enumerate((("String.ofList Char.ofNat", "text (leanprover/lean4#15643)"),
                 ("(∀ (a : Prop) (r : a → a → Prop), Quot r)", "`Quot.lift` and its like without naming `Quot` (leanprover/lean4#17160)")))]
        L += ["", f"For `lean`, proofs written another way: {len(wrap)}. A proof `p` of `T` becomes `(fun (x : T) _ => x) p c`, with one `_` for each thing named in `c`, which is right exactly when `p` is. "
              f"Without that, Lean {LEAN} can refuse a right one that leans on " + ", or on ".join(f"{what}: {k} of them, with `{added}` for `c`" for k, added, what in kinds if k) + "."]
    if cut:
        L += ["", "**Too long to write out in full, so nobody can read here what was checked, and this is no pass:**", *block(*cut)]
    if left := R.get("antt", {}).get("project", {}).get("left_out"):
        few = lambda y, n=40: [*y[:n], *([f"and {len(y) - n} more"] if len(y) > n else [])]
        L += ["", f"AnTT left out {len(left['first']) + left['by_use']} of {left['of'] or 'an unknown number of'} declarations: {len(left['first'])} for a reason of their own, and {left['by_use']} because they use those. The first:", *block(*few(left["first"])),
              f"Theorems asked for that are among them, {len(left['asked_out'])} of {len(left['asked_out']) + len(left['asked_kept'])}:", *block(*(left["asked_out"] or ["none"])),
              f"Passed by its elaborator and main kernel, {len(left['asked_kept'])} of {len(left['asked_out']) + len(left['asked_kept'])}. The run ended there, so its second kernel saw none of them:", *block(*(left["asked_kept"] or ["none"]))]
    L += ["", "What each said of the theorems:", *block(*(f"{k}: {r['project']['said']}" for k, r in R.items()))]
    L += ["", "What each said of the faults:", *block(*(f"{k}, the false theorem: {r['false']['said']}" for k, r in R.items()), *(f"{k}, {target}: {R[k]['fault']['said']}" for k in kernels))]
    L += ["", "## Lean's own library", f"{core['shared']} of the {core['declared']} declarations in the export have a name of Lean's library (Init, Std, Lean and Lake, {core['official']} names), "
          f"and each says there what it says in the official release {LEAN}. Of a theorem only the statement was compared, since its proof is judged again anyway. As a test of this comparison, one definition was altered, {word(core['altered'])}, and it was found. Other libraries, Mathlib too, aren't compared with anything."]
    L += ["", "## Axioms", *(["Beyond Lean's three standard ones:", *block(*(f"{n}: {', '.join(x)}" for n, x in odd.items()))] if odd else ["Beyond Lean's three standard ones: none."])]
    if R.get("antt", {}).get("project", {}).get("axioms") is not None:
        j = R["antt"]["project"]; count = {}
        if j["zeros"]:
            L += ["", f"AnTT takes a theorem over `Sort u` for u ≥ 1, and apart from that for u = 0, which is `Prop`. So it had to judge every theorem that has universe variables once more for each choice of those that are 0: {j['zeros']} more in all. "]
        for x in j["axioms"].values():
            x = x.replace('"', "").replace("Prim.Axiom.lem", "excluded middle").replace("ml.Base.Choice.eps", "AnTT's choice function") or "none"; count[x] = count.get(x, 0) + 1
        L += ["", "What they rest on in AnTT, where propext and Quot.sound are proved and so aren't axioms:", *block(*(f"{x} ({n} of {len(j['axioms'])})" for x, n in count.items())),
              "", "Statements that came out in translation as `x = x`, or with a part that did, so that AnTT's pass says nothing of that part:", *block(", ".join(j["same_sides"]) or "none")]
        L += ["", "Its translator wrote these another way, and checked only that the new one has the same type:", *block(*j["changed"][:40], *([f"and {len(j['changed']) - 40} more"] if len(j["changed"]) > 40 else []))] if j["changed"] else []
        L += ["", "AnTT's statements are in antt-project/statements, by the numbers in antt-project/theorems.tsv. AnTT has a reader of its own for compiled files. What it read was compared with the export, and is the same: the "
              f"statements, and what stands under them, {j['read']} declarations in all. Lean's kernel declared these again from nothing: that the statements make sense is its word, not AnTT's. Of a proof AnTT takes the first copy in the compiled files, and the export has the last. "
              f"The modules it read have {j['copies'] or 'no'} cop{'y' if j['copies'] == 1 else 'ies'} that differ{'s' if j['copies'] == 1 else ''} from the export's, and it read {j['beside']} declarations that the export doesn't have. Lean's kernel checked each of those, and took the theorems that they use at their word."]
    L += ["", "## To look at in the sources", *(block(*notes) if notes else ["Nothing: no mention of " + ", ".join(SCAN) + "."])]
    L += ["", f"## Sources: {len(src)} .lean files (SHA-256)", "As they are now. The checkers read the compiled files. " + ("Those may be older: see the top of this report." if stale else "Lake calls those up to date by its own records; it doesn't notice if somebody altered them."),
          *block(*(f"{h[:16]} {f}" for f, h in digest.items())), "The compiled files came from these folders, dependencies included:",
          *block(*(d for d in p.path.split(":") if d and Path(d).resolve() != (SYS / "lib/lean").resolve()))]
    def short(t, most=3000):  # two that differ never come out the same
        return t if len(t) <= most else f"{t[:most]} … (cut here. It has {len(t)} letters, SHA-256 {hashlib.sha256(t.encode()).hexdigest()[:32]}, and is in statements-read.txt. It ends in:) … {t[-300:]}"
    long = [heads[n] for n, (t, *_) in read.items() if len(t) > 3000]
    L += ["", "## The statements, read from the compiled proofs", "**These are what was checked.** This program writes them out itself, every argument in its place, so nothing in the project can change how they look. `LT.lt Nat instLTNat 2 5` is 2 < 5. "
          "A variable has a number after its name, `o#1`. `(#2 S x)` is the second part of `x`, a structure `S`, and `(#lit 2)` a bare number. `#num5` is not a number but something that was given the name 5. "
          f"Universe levels are left out only where the arguments settle them. {len(again)} of {len(read)} were read back and compared with the export" + (", and the rest are too long for that." if len(again) < len(read) else "."), *(["**Cut here, so read these in statements-read.txt:**", *block(*long)] if long else []),
          *block(*(f"{heads[n]} :\n  {short(t)}" for n, (t, *_) in read.items()))]
    L += ["", "## The same, as Lean prints them", "Easier to read, but printed by the project's rules, and one line of `notation` can make 2 < 5 look like 5 < 2. Where it seems to say something else than the above, the above counts. "
          "A proof doesn't show that a statement means what its author intends. `⋯` stands for a proof inside a statement.", *block(*("| " + y for y in lean_says[1].strip().split("\n"))),
          "", "## The names each statement uses, read from the compiled proofs", *block(*(f"{n}: {', '.join(map(word, u))}" for n, u in uses.items())),
          "Of these, the ones that aren't from Lean's own library, so that what they mean is up to the project or to another library:", *block(*(f"{n}: {', '.join(map(word, u)) or 'none'}" for n, u in other.items()))]
    if odd_letters := lookalikes([*names, *(y for u in uses.values() for y in u), *(y for _, seen, _ in read.values() for y in seen)]):
        L += ["", "Letters in them that aren't plain ASCII, since some look alike:", *block(*odd_letters)]
    (work / "REPORT.md").write_text("\n".join(L) + "\n", "utf-8")
    (work / "report.json").write_text(json.dumps({"module": o.module, "names": names, "lean": p.lean, "made_by": made, "core": core, "results": R, "control_failed": bad, "stale": stale, "uses": uses, "not_leans": other, "statements": {n: short(t, 20000) for n, (t, *_) in read.items()}, "fault_at": target, "final": final, "other_axioms": odd, "notes": notes, "sources": digest, "exit": status}, indent=1))
    why = (" The compiled files may not match the sources." if stale else "") + (" A statement is too long to write out." if cut else "") + (f" Only {' and '.join(hollow)} judged these: no pass." if hollow else "") + (" Some statements are cut in the report." if long else "") + (" Axioms beyond Lean's three are used." if odd else "")
    say(f"{'; '.join(f'{k}: {v}' for k, v in final.items())}.{why} Exit {status}. Report: {work}/REPORT.md"); return status


def block(*lines):
    """Text that comes from the project or a checker, in a fence that nothing in it can close."""
    lines = [*map(clean, lines)]; ticks = max([2, *(len(t) for x in lines for t in re.findall("`+", x))])
    return ["`" * (ticks + 1), *lines, "`" * (ticks + 1)]


def guarded():
    """Python ends with 1 on an error of its own, and here 1 means that a proof was refused."""
    try:
        return main()
    except Exception:
        traceback.print_exc(); stop("secondcheck itself failed, so this says nothing about the theorems")


if __name__ == "__main__":
    for x in (signal.SIGINT, signal.SIGTERM, signal.SIGHUP):
        signal.signal(x, stopped)
    sys.exit(guarded())
