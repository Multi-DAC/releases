#!/usr/bin/env python3
"""core.py: do the names of Lean's own library mean in an export what they mean in the official release?

  core.py make EXPORT FILE FINGERPRINT     writes FILE from an export of Init, Std, Lean and Lake, made by the official release
  core.py compare EXPORT FILE [CONTROL]    prints one line of JSON. CONTROL is a small honest export; see controls()

Three altered cores got 2 ∣ 3 past every checker, each hidden another way and each with one definition changed, Nat.instDvd. The checkers
were right about what they were given. So this doesn't look for the file; it compares what the names mean.

Every declaration gets a hash over all that it says: kind, type, value, constructors and rules, down to the names of other constants. Names
are spelled out, so it doesn't matter how an export numbers things. The names of bound variables and their brackets are left out, since
no kernel looks at them. Of a theorem only the statement counts: the checkers judge its proof again, and Lean makes some lemmas on demand, with
a proof that names the module that asked first. A constant inside is hashed by its name; what that name means is compared at its own declaration, which the same export has."""
import hashlib, json, re, struct, sys

MAGIC = b"secondcheck core 1\n"
NAMES, EXPRS = {"name", "induct", "ctor", "levelParams", "all", "typeName", "ctors"}, {"type", "value", "rhs"}


def H(*parts):
    return hashlib.blake2b(b"".join(parts), digest_size=16).digest()


def name_hash(parts):
    """Of a name's parts, as load() has it."""
    h = H(b"")
    for x in parts:
        h = H(b"n" if isinstance(x, int) else b"s", h, str(x).encode("utf-8", "surrogatepass"))
    return h[:12]


def read(lines):
    """{hash of a name: (the name, hash of its declaration)} for all that an export declares."""
    parent, part, N, L, E, D, twice = {}, {}, {0: H(b"")}, {0: H(b"0")}, bytearray(), {}, []
    app = re.compile(rb'\{"app":\{"arg":(\d+),"fn":(\d+)\},"ie":(\d+)\}\n').fullmatch  # seven lines in eight
    blake, count = hashlib.blake2b, 0

    def name(i):
        out = []
        while i:
            out.append(str(part[i])); i = parent[i]
        return ".".join(reversed(out))

    def expr(i):
        if not 0 <= i < count:
            raise ValueError(f"expression {i} is used before it is written")
        return bytes(E[16 * i:16 * i + 16])

    def deep(v, k=""):
        """What a declaration says, with each number that stands for a name or an expression replaced by its hash."""
        if isinstance(v, dict):
            return {a: deep(b, a) for a, b in sorted(v.items())}
        if isinstance(v, list):
            return [deep(b, k) for b in v]
        if isinstance(v, int) and not isinstance(v, bool):
            return "n" + N[v].hex() if k in NAMES else "e" + expr(v).hex() if k in EXPRS else v
        return v

    def declare(i, h):
        if N[i] in D:
            twice.append(name(i))
        D[N[i]] = name(i), h

    for line in lines:
        if m := app(line):
            a, f, e = map(int, m.groups())
            if e != count or a >= e or f >= e:
                raise ValueError(f"expression {e} is out of order")
            E += blake(b"a" + E[16 * f:16 * f + 16] + E[16 * a:16 * a + 16], digest_size=16).digest(); count += 1
            continue
        d = json.loads(line)
        if "in" in d:
            p = d["str"] if "str" in d else d["num"]; i = d["in"]
            parent[i], part[i] = p["pre"], p["str"] if "str" in d else p["i"]
            N[i] = H(b"s" if "str" in d else b"n", N[p["pre"]], str(part[i]).encode("utf-8", "surrogatepass"))
        elif "il" in d:
            (k, v), = ((a, b) for a, b in d.items() if a != "il")
            L[d["il"]] = H(b"l" + k.encode() + b"\0", N[v] if k == "param" else L[v] if k == "succ" else b"".join(L[x] for x in v))
        elif "ie" in d:
            (k, v), = ((a, b) for a, b in d.items() if a != "ie"); tag = k.encode() + b"\0"
            if d["ie"] != count:
                raise ValueError(f"expression {d['ie']} is out of order")
            if k == "const":
                h = H(tag, N[v["name"]], *(L[u] for u in v["us"]))
            elif k == "sort":
                h = H(tag, L[v])
            elif k == "app":
                h = H(b"a", expr(v["fn"]), expr(v["arg"]))
            elif k in ("lam", "forallE") and v.keys() == {"binderInfo", "body", "name", "type"}:
                h = H(tag, expr(v["type"]), expr(v["body"]))
            elif k == "letE" and v.keys() <= {"body", "name", "type", "value", "nondep"}:
                h = H(tag, expr(v["type"]), expr(v["value"]), expr(v["body"]), b"1" if v.get("nondep") else b"0")
            elif k == "proj" and v.keys() == {"idx", "struct", "typeName"}:
                h = H(tag, N[v["typeName"]], expr(v["struct"]), str(v["idx"]).encode())
            elif k in ("bvar", "natVal", "strVal"):
                h = H(tag, str(v).encode("utf-8", "surrogatepass"))
            else:
                raise ValueError(f"I don't know this kind of expression: {str(d)[:200]}")
            E += h; count += 1
        else:
            for k, v in d.items():
                if k == "inductive":  # its types, constructors and recursors stand or fall together
                    h = H(json.dumps([k, deep(v)]).encode())
                    for x in (x for p in ("types", "ctors", "recs") for x in v[p]):
                        declare(x["name"], h)
                elif k in ("def", "thm", "opaque", "axiom", "quot"):
                    for x in v if isinstance(v, list) else [v]:
                        if k == "thm":
                            x = {a: x[a] for a in ("name", "levelParams", "type")}
                        declare(x["name"], H(json.dumps([k, deep(x)]).encode()))
                elif k != "meta":
                    raise ValueError(f"I don't know this kind of declaration: {k}")
    return D, sorted(set(twice))


def differences(D, core):
    both = [n for n in D if n[:12] in core]
    return len(both), sorted(D[n][0] for n in both if D[n][1][:12] != core[n[:12]])


def controls(path, core):
    """What went wrong with this comparison's own test, or nothing, and the definition that was altered for it. An honest export has to pass; and with
    one definition of the core given another's value, that name and no other has to be found."""
    with open(path, "rb") as f:
        lines = f.readlines()
    D, _ = read(lines); n, bad = differences(D, core)
    if bad or not n:
        return f"the honest export: {n} names of the core, these differ: {bad[:3]}", ""
    defs = [(i, d["def"] if isinstance(d["def"], list) else [d["def"]]) for i, line in enumerate(lines) if line.startswith(b'{"def"') for d in [json.loads(line)]]
    for i, own in defs:
        for j, other in defs:
            if j < i and own[0]["value"] != other[0]["value"]:
                own[0]["value"] = other[0]["value"]
                A, _ = read([*lines[:i], json.dumps({"def": own}, separators=(",", ":")).encode() + b"\n", *lines[i + 1:]])
                altered, found = [x for n, (x, h) in A.items() if D[n][1] != h], differences(A, core)[1]
                return "" if len(found) == 1 and found == altered else f"with {altered} altered it found {len(found)} differences: {found[:3]}", ", ".join(altered)
    return "there was no definition to alter", ""


def load(path):
    b = open(path, "rb").read()
    if not b.startswith(MAGIC):
        raise ValueError(f"{path} isn't a file of mine")
    at = len(MAGIC) + 64; n, = struct.unpack("<I", b[at:at + 4]); at += 4
    if len(b) != at + 24 * n:
        raise ValueError(f"{path} is cut short")
    return b[len(MAGIC):len(MAGIC) + 64].decode(), {b[i:i + 12]: b[i + 12:i + 24] for i in range(at, len(b), 24)}


def main(what, export, file, *more):
    with open(export, "rb") as f:
        D, twice = read(f)
    if what == "make":
        rows = sorted(n[:12] + h[:12] for n, (_, h) in D.items())
        if twice or len({r[:12] for r in rows}) != len(D) or len(more[0]) != 64:
            raise ValueError("two names alike, or no fingerprint")
        with open(file, "wb") as g:
            g.write(MAGIC + more[0].encode() + struct.pack("<I", len(rows)) + b"".join(rows))
        print(f"{len(rows)} declarations")
    else:
        mark, core = load(file); n, bad = differences(D, core); wrong, altered = controls(more[0], core) if more else ("not run", "")
        print(json.dumps({"fingerprint": mark, "official": len(core), "declared": len(D), "shared": n, "differ": bad, "twice": twice,
                          "control": wrong, "altered": altered}))


if __name__ == "__main__":
    main(*sys.argv[1:])
