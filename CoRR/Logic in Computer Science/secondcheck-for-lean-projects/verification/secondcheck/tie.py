#!/usr/bin/env python3
"""tie.py: did AnTT's reader find in the compiled files what the export says?

The Lean checkers get an export, and this program writes the statements out from that export. AnTT reads the compiled files itself, and looks a theorem up
by how its name looks. So with two names that look alike, or a compiled file whose list of names doesn't fit its contents, it judged 1 ≤ 2 and the
report said 2 + 2 = 5. This doesn't look for such tricks. It compares what AnTT's reader wrote down (its "dump") with the export: the statement of
each theorem asked for, and every declaration under it, down to the axioms and inductive types, with all values and rules. Of a theorem under a statement
only the statement counts.

The reader leaves a few things out on purpose, and so does this (antt/mathlib/tools/translate/lean/dump.c): Lean's notes inside expressions, outParam and its like, and in
theorems the code of tactics; but where that is in a statement, AnTT would judge another one, and this says so. The names of bound variables and their brackets are left out too, since no checker looks at them."""
import hashlib, itertools, json, mmap, re, struct, sys
sys.set_int_max_str_digits(0)

APP, VAR, CONST, SORT, LAM, PI, LET, PROJ, NAT, STR, LZERO, LSUCC, LMAX, LIMAX, LPARAM, LIST = range(16)
MAGIC, KINDS = 0x31504d55444e4c, ("axiom", "quot", "thm", "opaque", "def", "type", "constructor", "recursor")


class Dump:
    """The file that AnTT's reader writes; its translator reads it the same way (src/env.rs)."""

    def __init__(self, path, same):
        with open(path, "rb") as f:
            self.bytes = mmap.mmap(f.fileno(), 0, access=mmap.ACCESS_READ)
        magic, decls, order, names = struct.unpack("<4Q", self.bytes[:32])
        if magic != MAGIC:
            raise ValueError("it isn't complete")
        self.same, self.seen, self.decl, self.raw = same, {}, {}, {}  # raw: as the file has it, for at_zero
        n, = struct.unpack_from("<I", self.bytes, 8 * names); ends = struct.unpack_from(f"<{n}I", self.bytes, 8 * names + 4); text = 8 * names + 4 + 4 * n
        self.names = [self.bytes[text + a:text + b].decode("utf-8", "replace") for a, b in zip((0, *ends), ends)]
        w = memoryview(self.bytes)[8 * decls:8 * names].cast("I"); at = 0
        def one():
            nonlocal at
            at += 1; return w[at - 1]
        def some():
            return [self.names[one()] for _ in range(one())]
        for _ in range(one()):  # the modules, each with its imports
            one(); [one() for _ in range(one())]
        while name := one():
            module, levels = one(), [one() for _ in range(one())]; d = {"levelParams": [self.names[y] for y in levels], "type": one()}; f = one()
            self.raw[self.names[name]] = name, module, levels, d["type"], f
            if f >> 10 & 1:
                d["field"] = self.names[one()], one(), one(); one()  # marked as the function that reads this field: constructor, parameters, number
            for _ in range(2 * (f >> 11 & 1) + (f >> 12 & 1)):  # where it stands in its file, and the argument of a recursion
                one()
            d["aux"] = f >> 7 & 1  # marked as made by Lean along with a type
            d["kind"] = KINDS[one()]
            if d["kind"] in ("thm", "opaque", "def"):
                d["value"] = one()
                if d["kind"] == "def":
                    one()  # how eagerly to unfold it
            elif d["kind"] == "type":
                d.update(numParams=one(), numIndices=one(), all=some(), ctors=some(), numNested=one()); flags = one()
                d.update(isRec=flags & 1 == 1, isReflexive=flags >> 1 & 1 == 1)
                if flags >> 2 & 1:
                    d["fields"] = some()  # their names, as a mark has them
            elif d["kind"] == "constructor":
                d.update(induct=self.names[one()], cidx=one(), numParams=one(), numFields=one())
            elif d["kind"] == "recursor":
                d.update(all=some(), numParams=one(), numIndices=one(), numMotives=one(), numMinors=one(), k=one() == 1, major=self.names[one()])
                d["rules"] = [(self.names[one()], one(), one()) for _ in range(one())]
            if self.names[name] in self.decl:
                raise ValueError(f"it declares {self.names[name]} twice")
            self.decl[self.names[name]] = d
        self.words, self.decls_end, self.order = w, at - 1, struct.unpack_from(f"<{struct.unpack_from('<I', self.bytes, 8 * order)[0]}I", self.bytes, 8 * order + 4)

    def at_zero(self, path, names):
        """AnTT takes a declaration over `Sort u` for u ≥ 1 only, and once more for u = 0 where something uses it there. Of a theorem that was asked for it judges
        the first form and doesn't say that the other is missing: "not any two things of one type are equal" passed, and it is false in Prop. So this adds to the
        file, for each choice of universe variables that are 0, none included, a theorem that says the same with 0 in their place, and whose proof is the theorem
        itself. AnTT is asked for those, and not for the theorem, since its check can't take a name that has two forms. Returns {its name: (the theorem, those variables)}."""
        out, at, new = {}, len(self.bytes), []; at += -at % 8; terms = [b"\0" * (at - len(self.bytes))]
        def term(words):
            nonlocal at
            words += [0] * (len(words) % 2); terms.append(struct.pack(f"<{len(words)}I", *words)); at += 4 * len(words); return (at - 4 * len(words)) // 8
        for n in names:
            number, module, levels, root, f = self.raw[n]; k = len(levels)
            for which in range(1 << k if k else 0):
                zero = {y for j, y in enumerate(levels) if which >> j & 1}; w = f"{n}.at_zero_{which}"
                while w in self.decl or w in self.names:
                    w += "_"
                size = struct.unpack_from("<I", self.bytes, 8 * root + 4)[0]; said = list(struct.unpack_from(f"<{2 * size}I", self.bytes, 8 * root)); i = 1
                while i < size:
                    tag, a = said[2 * i] >> 28, said[2 * i] & 0xfffffff
                    if tag == LPARAM and a in zero:
                        said[2 * i] = LZERO << 28
                    i += 2 if tag in (LAM, PI, LET, PROJ) else a // 2 + 1 if tag in (NAT, LIST) else (a + 3) // 4 // 2 + 1 if tag == STR else 1
                args = [LIST << 28 | k, *range(1, k + 1)]; args += [0] * (len(args) % 2); last = k + 1 + len(args) // 2
                proof = [last, last + 1, *(y for p in levels for y in (LZERO << 28 if p in zero else LPARAM << 28 | p, 0)), *args, CONST << 28 | number, k + 1]
                rest = [p for p in levels if p not in zero]; out[w] = n, [self.names[p] for p in levels if p in zero]
                new.append([len(self.names) + len(new), module, len(rest), *rest, term(said), f & 15, KINDS.index("thm"), term(proof)])
        if out:
            decls = term([*self.words[:self.decls_end], *(y for d in new for y in d), 0]); order = term([len(self.order) + len(new), *self.order, *(d[0] for d in new)])
            text = [y.encode() for y in (*self.names, *out)]; ends = list(itertools.accumulate(map(len, text)))
            names = at // 8; terms += [struct.pack(f"<{1 + len(ends)}I", len(ends), *ends), *text]
            with open(path, "r+b") as f:  # what was there stays where it is, but for the header
                f.seek(0, 2); f.writelines(terms); f.seek(0); f.write(struct.pack("<4Q", MAGIC, decls, order, names))
        return out

    def expr(self, at):
        """The number of an expression: two that say the same get the same."""
        if at not in self.seen:
            root, size = struct.unpack_from("<2I", self.bytes, 8 * at); w = memoryview(self.bytes)[8 * at:8 * (at + size)].cast("I"); num, i, same, names = {}, 1, self.same, self.names
            while i < size:
                tag, a, b, here = w[2 * i] >> 28, w[2 * i] & 0xfffffff, w[2 * i + 1], i; i += 1
                if tag == APP:
                    key = APP, num[a], num[b]
                elif tag in (LAM, PI, LET, PROJ):
                    c = w[2 * i]; i += 1
                    key = (PROJ, num[a], names[b], c) if tag == PROJ else (LET, num[a], num[b], num[c]) if tag == LET else (tag, num[a], num[b])
                elif tag == CONST:
                    key = CONST, names[a], num[b]
                elif tag in (NAT, STR, LIST):
                    words = a if tag != STR else (a + 3) // 4; i += words // 2; data = w[2 * here + 1:2 * here + 1 + words]
                    key = (LIST, *(num[x] for x in data)) if tag == LIST else (NAT, int.from_bytes(data.tobytes(), "little")) if tag == NAT else (STR, data.tobytes()[:a])
                else:
                    key = (VAR, a) if tag == VAR else (LZERO,) if tag == LZERO else (LPARAM, names[a]) if tag == LPARAM else (tag, num[a], num[b]) if tag in (LMAX, LIMAX) else (tag, num[a])
                num[here] = same.setdefault(key, len(same))
            self.seen[at] = num[root]
        return self.seen[at]


def show(parts):
    """A name as AnTT's reader writes it: « » only round a part that is empty, starts with a digit or holds a dot (`show` in its dump.c)."""
    return ".".join(str(x) if isinstance(x, int) else f"«{x}»" if not x or x[0] in "0123456789" or "." in x else x for x in parts)


def unshow(text):
    """The parts of a name that `show` wrote, or None if it can't have written it."""
    parts = [int(plain) if plain and plain.isascii() and plain.isdigit() else plain or quoted for quoted, plain in re.findall(r"(?:^|\.)(?:«([^»]*)»|([^.«»]+))", text)]
    return parts if parts and show(parts) == text else None


def of_tactics(parts):
    """What the reader writes in a theorem for a name that only the code of tactics has, or nothing (`erase_scopes` and `term` in dump.c). In a proof that does no harm, since
    AnTT judges the proof that comes out. In a statement it does: all of `Lean.Syntax` was one thing, and AnTT passed `∀ s t : Lean.Syntax, s = t`. So `check` stops at those."""
    k = len(parts)
    while k and isinstance(parts[k - 1], int):
        k -= 1
    if k and parts[k - 1] == "_hyg":
        while k and parts[k - 1] != "_@":
            k -= 1
        parts = parts[:max(k - 1, 0)]
    return "PUnit" if parts == ("Lean", "Syntax") else "PUnit.unit" if parts and str(parts[-1]).startswith("_auto") else ""


class Said:
    """What an export says, with the same numbers for its expressions. x is a secondcheck.Export. The universe variables in `zero` are read as 0."""

    def __init__(self, x, same, zero=()):
        self.x, self.same, self.zero, self.done, self.levels, self.used, self.loose, self.other, self.file = x, same, zero, ({}, {}), {}, set(), [], [], open(x.path, "rb")

    def line(self, at):
        self.file.seek(at); return json.loads(self.file.readline())

    def key(self, *key):
        return self.same.setdefault(key, len(self.same))

    def name(self, i):
        return show(self.x.named[i])

    def level(self, i):
        if i not in self.levels:
            d = self.x.levels[i]; (k, v), = ((a, b) for a, b in d.items() if a != "il") if isinstance(d, dict) else (("zero", 0),)
            self.levels[i] = (self.key(LZERO) if k == "zero" or k == "param" and self.name(v) in self.zero else self.key(LPARAM, self.name(v)) if k == "param" else self.key(LSUCC, self.level(v)) if k == "succ"
                              else self.key({"max": LMAX, "imax": LIMAX}[k], *map(self.level, v)))
        return self.levels[i]

    def const(self, name, levels):
        return self.key(CONST, name, self.key(LIST, *levels))

    def expr(self, root, proof=False):
        """The number of an expression. Adds the constants in it to `used`. `proof`: it stands in a theorem."""
        done, todo, raw = self.done[proof], [root], {}
        def line(e):
            if e not in raw:
                raw[e] = self.line(self.x.where[e])
            return raw[e]
        def head(e):
            return self.name(line(e)["const"]["name"]) if "const" in line(e) else ""
        while todo:
            e = todo[-1]
            if e in done:
                todo.pop(); continue
            d = line(e); (k, v), = ((a, b) for a, b in d.items() if a != "ie"); instead = None  # an expression inside it that the reader writes instead
            if k == "app":
                f = line(v["fn"])
                if head(v["fn"]) in ("outParam", "semiOutParam"):
                    instead = v["arg"]
                elif "app" in f and head(f["app"]["fn"]) in ("optParam", "autoParam"):
                    instead = f["app"]["arg"]
            elif k == "mdata":
                instead = v["expr"]
            inside = [instead] if instead is not None else [v[y] for y in ("fn", "arg", "type", "value", "struct", "body") if y in v] if k in ("app", "lam", "forallE", "letE", "proj") else []
            if more := [y for y in inside if y not in done]:
                todo += more; continue
            num = [done[y] for y in inside]
            if instead is not None:
                n, = num
            elif k in ("app", "lam", "forallE", "letE"):
                n = self.key({"app": APP, "lam": LAM, "forallE": PI, "letE": LET}[k], *num)
            elif k == "const":
                if proof and (other := of_tactics(self.x.named[v["name"]])):
                    n = self.const(other, [self.key(LSUCC, self.key(LZERO))]); self.other.append((self.name(v["name"]), other))
                else:
                    n = self.const(self.name(v["name"]), map(self.level, v["us"])); self.used.add(v["name"])
            elif k == "proj":
                n = self.key(PROJ, *num, self.name(v["typeName"]), v["idx"]); self.used.add(v["typeName"])
            else:  # KeyError on a kind that isn't here
                n = self.key(*{"bvar": lambda: (VAR, v), "sort": lambda: (SORT, self.level(v)), "natVal": lambda: (NAT, int(v)),
                               "strVal": lambda: (STR, v.encode("utf-8", "surrogatepass"))}[k]())
            done[e] = n; todo.pop()
        return done[root]

    def decl(self, i):
        """What the export says under this name, all but a theorem's proof, in the form of Dump.decl."""
        (k, own), = ((a, b) for a, b in self.line(self.x.lines[i]).items() if a != "meta"); names = lambda y: [self.name(j) for j in y]
        if k == "inductive":
            k, d = next((kind, d) for part, kind in (("types", "type"), ("ctors", "constructor"), ("recs", "recursor")) for d in own[part] if d["name"] == i)
        else:
            d = next(d for d in (own if isinstance(own, list) else [own]) if d["name"] == i)
        if d.get("isUnsafe") or d.get("safety", "safe") != "safe":
            self.loose.append(self.name(i))
        proof = k == "thm" or self.x.named[i] == ("autoParam",)
        out = {"kind": k, "levelParams": names(d["levelParams"]), "type": self.expr(d["type"], proof)}
        if k in ("def", "opaque"):
            out["value"] = self.expr(d["value"], proof)
        for y in ("numParams", "numIndices", "numNested", "numFields", "numMotives", "numMinors", "cidx", "k", "isRec", "isReflexive"):
            if y in d:
                out[y] = d[y]
        for y in ("all", "ctors"):
            if y in d and k in ("type", "recursor"):
                out[y] = names(d[y]); self.used.update(d[y])
        if k == "constructor":
            out["induct"] = self.name(d["induct"]); self.used.add(d["induct"])
        if k == "recursor":
            out["rules"] = [(self.name(r["ctor"]), r["nfields"], self.expr(r["rhs"], proof)) for r in d["rules"]]
            e = self.line(self.x.where[d["type"]])  # whose elements it takes apart: the type of the last thing that it asks for
            for _ in range(sum(d[y] for y in ("numParams", "numMotives", "numMinors", "numIndices"))):
                e = self.line(self.x.where[e["forallE"]["body"]])
            e = self.line(self.x.where[e["forallE"]["type"]])
            while "app" in e:
                e = self.line(self.x.where[e["app"]["fn"]])
            out["major"] = self.name(e["const"]["name"])
        return out


# AnTT has these by hand for Mathlib's, and takes its own whenever it meets the name. What Mathlib's say, as `told` writes it, from Mathlib on Lean 4.35.0.
MATHLIB = {"VAdd": "8fffb207af1d929e", "VAdd.mk": "9b2bcb1ad4eb2c60", "VAdd.rec": "f9df93249389fec2", "congr_arg": "bf99d3f30f589cfa", "congr_fun": "df18f8f246d7f281",
           "congrArg₂": "14fbbc6428ab27a8", "congr_arg₂": "14fbbc6428ab27a8", "LE.le.trans_eq": "d67ab67b7e60c999", "Eq.trans_le": "861a2b69d097a392", "LT.lt.trans_eq": "48013015f5a7c8e0", "Eq.trans_lt": "9f54cbbae151c7b2",
           "by_cases": "065dcad3cd907e9a", "by_contra": "64ea9df45637c338", "by_contradiction": "64ea9df45637c338"}


SPLITS = {"by_cases", "by_contra", "by_contradiction"}  # these aren't in its NAMES.tsv but in its src/cases.rs; the others there are in Lean's library


def told(d, tree):
    """The hash of a declaration without the names of its variables and levels; of a theorem, only the statement."""
    level = {n: i for i, n in enumerate(d["levelParams"])}
    def plain(y):
        return ("level", level.get(y[1], y[1])) if y[:1] == (LPARAM,) else tuple(plain(z) if isinstance(z, tuple) else z for z in y)
    own = [d["kind"], len(level), plain(tree(d["type"])), plain(tree(d["value"])) if d["kind"] in ("def", "opaque") else 0, *(d.get(k) for k in ("ctors", "induct", "numParams", "numIndices", "numFields", "cidx"))]
    return hashlib.sha256(repr(own).encode()).hexdigest()[:16]


def astray(dump, over, table, lean):
    """What would make AnTT's translator write something else than the declarations say, or nothing; and what could make it refuse a right proof, or nothing.
    It goes by more than the declarations. Lean keeps marks beside
    them, which a project can set: "this function reads field 0" is taken at its word, whatever the function does, and so is "Lean made this along with the type".
    For the names in `table` (its NAMES.tsv) and in SPLITS it has declarations of its own, and for those in `over` other bodies, also if the name is a private one. Where Lean's own
    library has the name, that is in order: it is compared elsewhere, and lean(name) says so. With a theorem of its own AnTT can't pass anything false, since it has
    proved that one. But if the project's says something else, a proof that uses it may not fit."""
    def along(n):
        """The type that Lean would have made `n` along with, going by the name as the translator does: any type for casesOn, and one that is like a structure for recOn."""
        t, _, k = n.rpartition("."); T = dump.decl.get(t, {})
        return t if k == "casesOn" and "ctors" in T or k == "recOn" and len(T.get("ctors", ())) == 1 and not T["numIndices"] and dump.decl.get(t + ".rec", {}).get("numMotives") == 1 else ""
    need = []
    for n, d in dump.decl.items():
        if "field" in d or along(n):  # the mark on a casesOn is one way; to take an index apart, or a structure, the translator goes by the name alone
            need.append((n, dump.expr(d["value"]) if "value" in d else None))
    special = [n for n in sorted(dump.decl) if (n in table or n in SPLITS) and not lean(n)]
    for n in special:
        dump.expr(dump.decl[n]["type"]); dump.expr(dump.decl[n].get("value", dump.decl[n]["type"]))
    bodies = []
    for n, d in dump.decl.items():
        for m in {n, "TrOv." + (n.split(".0.", 1)[1] if n.startswith("_private.") and ".0." in n else n)} & over.keys():
            if not lean(n) and (d["kind"] != "thm" or dump.expr(d["type"]) != over[m]):
                bodies.append(n)
    back = list(dump.same)  # what each number stands for
    def tree(at):
        def of(i):
            y = back[i]
            return y if y[0] in (VAR, NAT, STR, LPARAM, LZERO) else (CONST, y[1], of(y[2])) if y[0] == CONST else (PROJ, of(y[1]), *y[2:]) if y[0] == PROJ else (y[0], *map(of, y[1:]))
        return of(dump.expr(at))
    def inside(i):
        """Under how many λ, and what."""
        k = 0
        while i is not None and back[i][0] == LAM:
            i = back[i][2]; k += 1
        return k, i
    def spine(i):
        args = []
        while i is not None and back[i][0] == APP:
            args.append(back[i][2]); i = back[i][1]
        return i, args[::-1]
    var = lambda i: back[i][1] if i is not None and back[i][0] == VAR else None
    def reads(d, value):
        ctor, params, i = d["field"]; c = dump.decl.get(ctor, {}); k, body = inside(value)
        return c.get("kind") == "constructor" and c["numParams"] == params and k == params + 1 and back[body][0] == PROJ and var(back[body][1]) == 0 and back[body][2:] == (c["induct"], i)
    def cases(n, t, value):
        """Whether `T.casesOn`, or `T.recOn` of a structure, is the recursor, at the same universes, with each case handed on as it is; or, as Lean writes casesOn for a structure in Prop, the one case at t.1, t.2, ...,
        with as many universes as the recursor and t of type T at the last of them."""
        T = dump.decl[t]; R = dump.decl.get(t + ".rec", {}); k, body = inside(value); head, args = spine(body); own = T["ctors"]
        levels = lambda: [back[y] for y in back[back[head][2]][1:]] == [(LPARAM, u) for u in dump.decl[n]["levelParams"]]
        if n == t + ".recOn" and not k and not args and back[head][:2] == (CONST, t + ".casesOn"):  # as Lean writes it for a structure in Prop. That casesOn is looked at itself
            return levels()
        if len(own) == 1 and not T["numIndices"] and k == T["numParams"] + 3 and var(head) == 0:
            p, us, mine, i = T["numParams"], dump.decl[n]["levelParams"], T["levelParams"], value  # and the thing taken apart is of this type, at the universes that the recursor would have
            for _ in range(p + 1):
                i = back[i][2]
            at, ys = spine(back[i][1])
            if not R or len(us) != len(R["levelParams"]):
                return False
            if at is None or back[at][:2] != (CONST, t) or [back[y] for y in back[back[at][2]][1:]] != [(LPARAM, u) for u in us[len(us) - len(mine):]] or [var(y) for y in ys] != list(range(p, 0, -1)):
                return False
            return [back[y][0] == PROJ and (var(back[y][1]), *back[y][2:]) for y in args] == [(1, t, j) for j in range(dump.decl[own[0]]["numFields"])]
        if not R or t not in T["all"] or head is None or back[head][:2] != (CONST, t + ".rec"):
            return False
        if not levels():
            return False
        p, q = T["numParams"], T["numIndices"]; at = T["all"].index(t); before = sum(len(dump.decl[y]["ctors"]) for y in T["all"][:at]); first = p + R["numMotives"]
        if k != p + 1 + q + 1 + len(own) or len(args) != first + R["numMinors"] + q + 1:
            return False
        def hands_on(i, which, fields):
            m, b = inside(i); h, ys = spine(b)
            return var(h) == k - 1 - which + m and (m == 0 and not ys or m >= fields and [var(y) for y in ys] == [m - 1 - j for j in range(fields)])
        outer = [*range(p), *range(p + 1, p + 1 + q + 1)]  # which variable each of the parameters, the indices and the thing itself has to be
        return ([var(y) for y in (*args[:p], *args[first + R["numMinors"]:])] == [k - 1 - j for j in outer] and var(args[p + at]) == k - 1 - p
                and all(hands_on(args[first + before + j], p + q + 2 + j, dump.decl[c]["numFields"]) for j, c in enumerate(own)))
    for n, d in dump.decl.items():
        if "fields" in d and [len(d["fields"])] != [dump.decl.get(c, {}).get("numFields") for c in d["ctors"]]:
            return f"a mark in the compiled files says that {n} is a structure with these fields: {', '.join(d['fields'])}. That doesn't fit its constructors, and AnTT's translator would go by the mark", ""
    for n, value in need:
        d = dump.decl[n]
        if "field" in d and not reads(d, value):
            return f"a mark in the compiled files says that {n} reads field {d['field'][2]} of {d['field'][0]}, and that isn't what it does. AnTT's translator would go by the mark", ""
        if along(n) and not cases(n, along(n), value):
            return (f"a mark in the compiled files says that Lean made {n} along with the type, and it isn't what Lean makes. AnTT's translator would go by the mark" if d["aux"] else
                    f"{n} isn't what Lean makes along with a type, and AnTT's translator would take it for that, by its name"), ""
    other = [(n, f"AnTT has its own {n} and takes that one, and this project's {n} is another") for n in special if MATHLIB.get(n) != told(dump.decl[n], tree)]
    other += [(n, f"AnTT goes by the name and puts another body in the place of {n}'s, which isn't Lean's") for n in bodies]
    return tuple(next((said for n, said in other if (dump.decl[n]["kind"] == "thm") == lemma), "") for lemma in (False, True))


def check(x, names, path, over, table, lean, under, beside):
    """Compares what AnTT's reader wrote to `path` with the export x, for the theorems `names` and all that stands under their statements. Returns what is
    wrong, or nothing; how many declarations were compared; what could make AnTT refuse a right proof; and the theorems that `at_zero` added to the file for AnTT to
    judge as well. Puts all that was compared into `under`, each as the parts of its name, and into `beside` the names of what the reader wrote down and the export
    doesn't have; both for Types.lean. The rest is for `astray`, which looks at the whole file, proofs too."""
    same, zeros = {}, {}
    try:
        dump = Dump(path, same)
    except (ValueError, IndexError, struct.error) as e:
        return f"what AnTT's reader wrote can't be read: {e}", 0, "", zeros
    if len(set(dump.names)) < len(dump.names):
        seen = set(); twice = next(n for n in dump.names if n in seen or seen.add(n))
        return f"AnTT's reader can't tell two names in the compiled files apart, since it shows both as {twice}", 0, "", zeros
    said, done, todo = Said(x, same), set(), [x.thm[n][1]["name"] for n in names]; first = todo[0]
    def differs(i):
        """In what the two differ about this name, or nothing."""
        want, d = said.decl(i), {k: v for k, v in dump.decl.get(said.name(i), {}).items() if k not in ("field", "aux", "fields")}
        got = {k: dump.expr(v) if k in ("type", "value") else [(c, n, dump.expr(e)) for c, n, e in v] if k == "rules" else v for k, v in d.items() if k != "value" or d["kind"] != "thm"}
        return next((k for k in ("kind", "type", "value", *want, *got) if want.get(k) != got.get(k)), "") if got else "everything: it found nothing there"
    while todo:
        i = todo.pop()
        if i not in done:
            done.add(i)
            if said.name(i) == "" or (bad := differs(i)):
                return f"AnTT's reader found something else under the name {said.name(i)!r} than the export has, so it would judge something else. They differ in its {bad if said.name(i) else 'name'}", len(done), "", zeros
            todo += said.used - done
    if said.other:
        return f"in every theorem AnTT's reader writes {said.other[0][1]} for {said.other[0][0]}, and that stands in a statement here or under one. So it would judge another statement", len(done), "", zeros
    have = {said.name(i) for i in x.lines}; beside += [unshow(n) for n in dump.decl if n not in have]
    if None in beside:
        return "AnTT's reader wrote down something that the export doesn't have, under a name that can't be read", len(done), "", zeros
    if said.loose:
        return f"{said.loose[0]} stands under a statement and is marked unsafe or partial. Lean's kernel doesn't hold such a thing to its rules", len(done), "", zeros
    under += [list(x.named[i]) for i in done]
    claim = dump.decl[said.name(first)]; was = claim["type"]  # and now with another statement in its place: is that seen?
    claim["type"] = next((d["type"] for d in dump.decl.values() if dump.expr(d["type"]) != dump.expr(was)), was); seen = differs(first) == "type"; claim["type"] = was
    if not seen:
        return "the comparison of what AnTT's reader wrote with the export failed its own test", len(done), "", zeros
    zeros = dump.at_zero(path, [said.name(x.thm[n][1]["name"]) for n in names])
    if zeros:
        try:
            dump = Dump(path, same)  # as AnTT's translator will find it
        except (ValueError, IndexError, struct.error) as e:
            return f"what was added to the file of AnTT's reader can't be read: {e}", len(done), "", zeros
    own = {said.name(x.thm[n][1]["name"]): x.thm[n][1] for n in names}
    for w, (n, zero) in zeros.items():
        d, want = dump.decl[w], Said(x, same, set(zero))
        if d["kind"] != "thm" or dump.expr(d["type"]) != want.expr(own[n]["type"], True) or sorted([*zero, *d["levelParams"]]) != sorted(map(said.name, own[n]["levelParams"])):
            return f"the theorem {n} with {' = '.join(zero) or 'nothing'} = 0 came out wrong in the file for AnTT's translator", len(done), "", zeros
    try:
        theirs = Dump(over, same); bad, lemma = astray(dump, {n: theirs.expr(d["type"]) for n, d in theirs.decl.items()}, table, lean)
    except (ValueError, IndexError, KeyError, struct.error) as e:
        bad, lemma = f"AnTT's reader wrote something down that doesn't fit together: {type(e).__name__} {e}", ""
    return bad, len(done), lemma, zeros
