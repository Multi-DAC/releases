#!/usr/bin/env python3
"""readback.py EXPORT [EVERY]: is secondcheck's own printing of a statement unambiguous, and right?

Reads a printed statement back with the parser below, and compares it with the statement in the export, argument for argument. Universe levels may
be missing only where they are numbers and the arguments settle them, which is worked out here by other lines than the printer's. secondcheck does this
with every statement it reports. Run by itself: every theorem in an export (or every EVERYth), and whether two that differ, in a level even, come out
as the same text. Exit 0 if all agree."""
import hashlib, json, re, sys, threading
from pathlib import Path
from unicodedata import bidirectional
sys.dont_write_bytecode = True

TOKEN = re.compile(r'\s*("(?:[^"\\]|\\.)*"|[(),;]|:=|=>|[:→∀]|(?:«[^»]*»|\.\{(?:«[^»]*»|[^}«])*\}|[^\s(),;:«»"])+)')


def parse(text):
    toks, at = [], 0
    while at < len(text):
        m = TOKEN.match(text, at)
        if not m:
            raise ValueError(f"no token at {text[at:at + 40]!r}")
        toks.append(m[1]); at = m.end()
    toks.append(""); i = 0
    def take(want=None):
        nonlocal i
        t = toks[i]; i += 1
        if want is not None and t != want:
            raise ValueError(f"{want!r} expected, {t!r} found")
        return t
    def binder(env):
        take("("); v = take(); take(":"); ty = expr(env); take(")"); return v, ty
    def expr(env):
        t = toks[i]
        if t in ("fun", "∀"):
            take(); v, ty = binder(env); take("=>" if t == "fun" else ","); return ("lam" if t == "fun" else "pi", ty, expr((v, env)))
        if t == "let":
            take(); v = take(); take(":"); ty = expr(env); take(":="); x = expr(env); take(";"); return ("let", ty, x, expr((v, env)))
        a = atom(env)
        while toks[i] not in (")", "", "→", ",", ";", ":", ":=", "=>"):
            a = ("app", a, atom(env))
        if toks[i] == "→":
            take(); return ("pi", a, expr(("", env)))
        return a
    def atom(env):
        t = take()
        if t == "(":
            n = toks[i]
            if n == "#lit":
                take(); r = ("nat", take())
            elif re.fullmatch("#[0-9]+", n):
                take(); r = ("proj", take(), int(n[1:]) - 1, atom(env))
            elif n in ("Sort", "Type"):
                take(); depth, r = 0, []
                while depth or toks[i] != ")":
                    x = take(); depth += (x == "(") - (x == ")"); r.append(x)
                r = ("sort", tuple(r), n)
            else:
                r = expr(env)
            take(")"); return r
        if t[0] == '"':
            return ("str", json.loads(t))
        if t in ("Prop", "Type"):
            return ("sort", (), t)
        if t[0] in "0123456789":
            return ("app", ("app", ("app", ("const", "OfNat.ofNat"), ("const", "Nat")), ("nat", t)), ("app", ("const", "instOfNatNat"), ("nat", t)))
        if re.fullmatch("[A-Za-z][A-Za-z0-9_']*#[0-9]+", t):
            k = 0
            while env[0] != t:
                env = env[1]; k += 1
            return ("var", k)
        return ("const", t)
    r = expr(())
    if toks[i]:
        raise ValueError(f"left over: {toks[i:i + 5]}")
    return r


def tree(x, f, root, every=False):
    """The statement in the export, in the same form, read from the file f again. With `every`, no level is left out."""
    def line(e):
        f.seek(x.where[e]); return json.loads(f.readline())
    def n(i):
        a = re.sub("[\u0590-\u08ff\ufb1d-\ufdff\ufe70-\ufeff\U00010800-\U00010fff\U0001e800-\U0001efff]", lambda m: "\\u{%x}" % ord(m[0]) if bidirectional(m[0]) in ("R", "AL", "AN") else m[0], x.names[i].replace("\\", "\\\\"))
        return "#nameless" if a == "" else "#num" + a if a[0].isdigit() else f"«{a}»" if a in {"Prop", "Type", "Sort", "fun", "let", "max", "imax"} else a
    def settled(c, count):  # the universe variables of c that are the level of one of its first arguments
        us, e = x.sig[c]; got = []
        for _ in range(count):
            d = line(e).get("forallE")
            if d is None:
                break
            ty = line(d["type"])
            if "app" in ty and x.names[line(ty["app"]["fn"]).get("const", {}).get("name", 0)] == "outParam":
                ty = line(ty["app"]["arg"])
            u = ty.get("sort")
            while u and "succ" in x.levels[u]:
                u = x.levels[u]["succ"]
            got += [x.levels[u].get("param")] if u else []; e = d["body"]
        return all(u in got for u in us)
    def go(e, count=0):
        d = line(e); k = next(a for a in d if a != "ie"); v = d[k]
        if k == "bvar": return ("var", v)
        if k == "natVal": return ("nat", str(v))
        if k == "strVal": return ("str", v)
        if k == "mdata": return go(v["expr"])
        if k == "app": return ("app", go(v["fn"], count + 1), go(v["arg"]))
        if k in ("lam", "forallE"): return ("lam" if k == "lam" else "pi", go(v["type"]), go(v["body"]))
        if k == "letE": return ("let", go(v["type"]), go(v["value"]), go(v["body"]))
        if k == "proj": return ("proj", n(v["typeName"]), v["idx"], go(v["struct"]))
        if k == "const":
            us = [x.level(u) for u in v["us"]]; out = not every and all(isinstance(u, int) for u in us) and settled(v["name"], count)
            return ("const", n(v["name"]) + (".{" + ", ".join(map(str, us)) + "}" if us and not out else ""))
        u = x.level(v); return ("sort", (), "Prop") if u == 0 else ("sort", (), "Type") if u == 1 else ("sort", (str(u - 1),), "Type") if isinstance(u, int) else ("sort", tuple(TOKEN.findall(u)), "Sort")
    return go(root)


def deep(work):
    """What `work` returns, with room for very deep statements."""
    out = []; was = sys.getrecursionlimit(), threading.stack_size(512 * 2**20); sys.setrecursionlimit(1000000)
    t = threading.Thread(target=lambda: out.append(work())); t.start(); t.join(); sys.setrecursionlimit(was[0]); threading.stack_size(was[1])
    if not out:
        raise RuntimeError("reading back failed")
    return out[0]


def differs(x, f, name, text):
    """Nothing if the text reads back as the statement, else what went wrong."""
    try:
        return "" if parse(text) == tree(x, f, x.thm[name][1]["type"]) else "it reads back as another statement"
    except (ValueError, IndexError) as err:
        return f"it doesn't read back: {err}"


def agrees(x, name, text):
    with open(x.path, "rb") as f:
        return deep(lambda: differs(x, f, name, text))


def main():
    sys.path.insert(0, str(Path(__file__).resolve().parent)); import secondcheck as s
    x = s.Export(sys.argv[1]); good = long = 0; bad, texts, twins = [], {}, []
    with open(sys.argv[1], "rb") as f:
        for n in sorted(x.thm)[::int(sys.argv[2]) if len(sys.argv) > 2 else 1]:
            text, _, whole = x.statement(n, 30000)
            if not whole:
                long += 1; continue
            said = differs(x, f, n, text); good += not said; bad += [(n, said, text[:300])] if said else []
            every = hashlib.sha256(repr(tree(x, f, x.thm[n][1]["type"], True)).encode()).digest()
            twins += [(n, texts[text][0])] if texts.setdefault(text, (n, every))[1] != every else []
    print(f"{sys.argv[1]}: {good} read back the same, {len(bad)} not, {long} longer than 30,000 letters and not tried; {len(twins)} pairs differ and have one text")
    [print("  ", *b) for b in (*bad[:3], *twins[:3])]
    return 1 if bad or twins or not good else 0


if __name__ == "__main__":
    sys.exit(deep(main))
