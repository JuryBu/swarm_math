import ast
import hashlib
import itertools
import pathlib
import subprocess
import sys
import tempfile
from functools import lru_cache


def cs(v, label):
    if not v:
        raise ValueError("CHECK:" + label)


def words(abc, n):
    return ["".join(p) for p in itertools.product(abc, repeat=n)]


def upto(abc, n):
    return [w for i in range(n + 1) for w in words(abc, i)]


def power(w, d):
    n, r = divmod(len(w), d)
    return r == 0 and w[:n] * d == w


def subs(w):
    return {w[i:j] for i in range(len(w) + 1) for j in range(i, len(w) + 1)}


def gram(g, samples, mode="strong"):
    names = tuple(g)
    size = 1 << len(names)
    top = (1 << size) - 1
    axes = {a: sum(1 << j for j in range(size) if (j >> i) & 1) for i, a in enumerate(names)}
    table = {}
    domain = set().union(*(subs(w) for w in samples))
    for w in sorted(domain, key=lambda v: (len(v), v)):
        @lru_cache(None)
        def match(seq, v):
            if not seq:
                return top if not v else 0
            if len(seq) == 1:
                s = seq[0]
                if s not in axes:
                    return top if v == s else 0
                if v == w:
                    return axes[s]
                return top if s in table[v] else 0
            mask = 0
            for h in range(len(v) + 1):
                mask |= match(seq[:1], v[:h]) & match(seq[1:], v[h:])
            return mask

        outputs = []
        fixed = top
        for a in names:
            out = 0
            for line in g[a]:
                bit = top
                for item in line:
                    neg = item.startswith("!")
                    val = match(item[1:] if neg else item, w)
                    bit &= top ^ val if neg else val
                out |= bit
            outputs.append(out)
            fixed &= top ^ (out ^ axes[a])
        if mode == "strong":
            if not fixed or fixed & (fixed - 1):
                raise ArithmeticError("nonunique")
            choice = fixed.bit_length() - 1
        else:
            cs(len(names) == 1, "natural arity")
            choice = outputs[0] & 1
            if not (fixed >> choice) & 1:
                raise ArithmeticError("cycle")
        table[w] = {a for i, a in enumerate(names) if (choice >> i) & 1}
        match.cache_clear()
    return {w for w in samples if "S" in table[w]}


def line(x):
    return [(x,)]


def asymmetric(d):
    abc = "ab"
    g = {"S": [], "Q": line("")}
    g["Q"] += [(p + "Q",) for p in words(abc, d)]
    veto = ["Q"]
    for x, y, u, v in (("a", "b", "A", "D"), ("b", "a", "B", "C")):
        g[u] = line(x) + [(p + u + t,) for p in words(abc, d - 1) for t in abc]
        g[v] = line(y) + [(t + v + p,) for p in words(abc, d - 1) for t in abc]
        for r in range(d - 1):
            for z in words(abc, r):
                for h in words(abc, d - 2 - r):
                    veto.append("!" + z + u + v + h)
    g["S"] = [tuple(veto)]
    return g


def square():
    g = {"S": [("!A", "!B", "!AB", "!BA")]}
    for a, x in (("a", "A"), ("b", "B")):
        g[x] = line(a) + [(p + x + q,) for p in "ab" for q in "ab"]
    return g


def bnf(w, terminals, pos, neg, bare, eps):
    @lru_cache(None)
    def accept(v):
        if not v:
            return eps
        cut = any(accept(v[:i]) and accept(v[i:]) for i in range(1, len(v)))
        return v in terminals or bare or (pos and cut) or (neg and not cut)
    return accept(w)


def forms():
    for m in range(1, 4):
        abc = "abc"[:m]
        samples = upto(abc, 4)
        for spec, delta in (("positive", -1), ("signed", 0), ("bare", 1)):
            family = set()
            for bits in itertools.product((False, True), repeat=m + 4):
                pos, neg, bare, eps = bits[-4:]
                if (eps and (pos or neg)) or (bare and spec != "bare") or (neg and spec == "positive"):
                    continue
                terms = {x for i, x in enumerate(abc) if bits[i]}
                def prediction(w):
                    if not w:
                        return eps
                    if bare or (pos and neg):
                        return True
                    if neg:
                        return len(w) % 2 == 1
                    if pos:
                        return set(w) <= terms
                    return w in terms
                row = tuple(bnf(w, terms, pos, neg, bare, eps) for w in samples)
                cs(row == tuple(map(prediction, samples)), "bnf law")
                family.add(row)
            cs(len(family) == 3 * (1 << m) + delta, "bnf count")


def triangles():
    for d in range(2, 8):
        for j in range(7):
            for i in range(j + 1):
                w = "a" * i + "b" + ("a" * j + "b") * (d - 1)
                cs(power(w, d) == (i == j), "diagonal")
                for v in subs(w) - {w}:
                    reg = v.count("b") == 0 and len(v) % d == 0
                    cs(power(v, d) == reg, "proper factor")
    for j in range(1, 9):
        for i in range(1, j + 1):
            w = "a" * i + "b" * j + "c" * j
            for v in subs(w) - {w}:
                t = v.count("a")
                hit = v == "a" * t + "b" * t + "c" * t
                cs(hit == (v == ""), "three block trace")


@lru_cache(None)
def slot(w):
    n = len(w)
    if n >= 16:
        return slot(w[8:n - 8])
    return n in (0, 6) or w == "a" or (n == 3 and w[1] == "b")


def marker(w, j):
    q = (j - 6) % 16
    return len(w) >= q + 6 and slot(w[q:]) and slot(w[q + 6:])


def packed(w, j):
    n = len(w)
    for p in range(8):
        if (2 * p + 2) % 16 == j and n >= 2 * p + 2:
            if (w[-1] == "b" and slot(w[p:n - 1 - p])) or (w[0] == "b" and slot(w[p + 1:n - p])):
                return False
        for q in range(8):
            if (2 * p + 2 * q + 4) % 16 != j:
                continue
            for k in range(p, n - p - 2 * q + 1):
                if slot(w[p:k]) and slot(w[k + p + q:n - q]):
                    return False
    return True


def packed_checks():
    import random
    rng = random.Random(829)
    batch = upto("ab", 7)
    for n in range(1, 49):
        u = "".join(rng.choice("ab") for _ in range(n))
        batch.append(u)
        batch.append(u + u)
        batch += [u + u[:i] + ("b" if u[i] == "a" else "a") + u[i + 1:] for i in range(n)]
    for w in batch:
        j = len(w) % 16
        got = [t for t in range(16) if marker(w, t)]
        cs(got in ([], [j]) and (len(w) < 21 or got == [j]), "marker")
        if not (j & 1):
            cs(packed(w, j) == power(w, 2), "packed cut")
        short = divmod(len(w), 2)[0]
        answer = len(w) < 21 and w in {x + x for x in words("ab", short)}
        if got and not (got[0] & 1):
            answer |= packed(w, got[0])
        cs(answer == power(w, 2), "combined grammar")


def suite():
    cs(words("ab", 2) == ["aa", "ab", "ba", "bb"], "words")
    cs(subs("ab") == {"", "a", "b", "ab"}, "factors")
    forms()
    triangles()
    samples = upto("ab", 8)
    want = {w for w in samples if power(w, 2)}
    cs(gram(square(), samples) == want, "square")
    for d in (2, 3, 4):
        batch = samples + [s * d for s in words("ab", 3)]
        batch += [w[:h] + ("b" if w[h] == "a" else "a") + w[h + 1:]
                  for w in [s * d for s in words("ab", 3)] for h in range(len(w))]
        cs(gram(asymmetric(d), batch) == {w for w in batch if power(w, d)}, "asymmetric")
    g = {"S": [("",), ("aSb",)]}
    cs(gram(g, samples) == {"a" * n + "b" * n for n in range(5)}, "balanced")
    cs(gram({"S": line("bAb"), "A": [("",), ("aA",)]}, samples)
       == {"b" + "a" * n + "b" for n in range(7)}, "regular")
    g = {"S": [("S",)]}
    cs(gram(g, ["", "a"], "natural") == set(), "reachable")
    for value, mode in (("S", "strong"), ("!S", "natural"), ("!S", "strong")):
        try:
            gram({"S": line(value)}, [""], mode)
        except ArithmeticError:
            continue
        cs(False, "must reject")
    packed_checks()
    return "OKHOTIN_BOOLEAN_SQUARES_VERIFIED"


def source_checks(raw):
    cs(raw.isascii() and raw.endswith(bytes([10])) and 13 not in raw, "format")
    cs(max(map(len, raw.splitlines())) <= 115, "width")
    cs(all(x not in raw for x in (bytes([47]), bytes([92]), bytes([42, 42]))), "punctuation")
    tree = ast.parse(raw)
    for n in ast.walk(tree):
        cs(not isinstance(n, ast.Assert), "bare check")
        cs(not isinstance(n, ast.Constant) or not isinstance(n.value, float), "decimal")
    main_node = next(n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "main")
    cs(all(n.value.func.attr == "reconfigure" for n in main_node.body[:2]), "main prefix")


def mutations():
    return [
        ("return slot(w[", "8:n - 8])", "7:n - 9])"),
        ("or (n == 3 and ", 'w[1] == "b")', 'w[1] == "a")'),
        ("q = (j - ", "6) % 16", "5) % 16"),
        ("2 * p + 2 * q + ", "4) % 16", "6) % 16"),
        ("w[k + p + ", "q:n - q]", "q + 1:n - q]"),
        ("repeat=", "n)]", "n + 1)]"),
        ("r == ", "0 and w[:n]", "1 and w[:n]"),
        ("w[:n] * ", "d == w", "1 == w"),
        ("for j in ", "range(i, len(w) + 1)", "range(i + 1, len(w) + 1)"),
        ("return top if ", "not v else 0", "v else 0"),
        ("return top if ", "v == s else 0", "v != s else 0"),
        ("return ", "axes[s]", "top"),
        ("return top if ", "s in table[v] else 0", "s not in table[v] else 0"),
        ("mask |= match(seq[:1], v[:h]) ", "& match", "| match"),
        ("bit &= top ^ val if ", "neg else val", "not neg else val"),
        ("out ", "|= bit", "&= bit"),
        ("fixed &= top ^ (", "out ^ axes[a]", "out & axes[a]"),
        ("choice = fixed.bit_length()", " - 1", " - 0"),
        ("choice = outputs[0] ", "& 1", "| 1"),
        ("p + ", '"Q",) for p in words(abc, d)', '"Q",) for p in words(abc, d - 1)'),
        ("g[u] = ", "line(x)", "line(y)"),
        ("g[v] = ", "line(y)", "line(x)"),
        ('veto = [', '"Q"]', '"!Q"]'),
        ('veto.append("!" + z + ', "u + v + h)", "v + u + h)"),
        ('("!A", "!B", ', '"!AB", "!BA")', '"!AB", "!AB")'),
        ("if not v:", chr(10) + "            return eps", chr(10) + "            return not eps"),
        ("for i in range(1, ", "len(v)))", "len(v) - 1))"),
        ("or (pos and ", "cut) or", "not cut) or"),
        ("or (neg and ", "not cut)", "cut)"),
        ("len(family) == ", "3 * (1 << m)", "2 * (1 << m)"),
        ('w = "a" * i + "b" + ', '("a" * j + "b") * (d - 1)', '("a" * j + "b") * d'),
        ('reg = v.count("b") == ', "0 and len(v)", "1 and len(v)"),
        ('w = "a" * i + "b" * j + ', '"c" * j', '"c" * (j + 1)'),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) > 1 and sys.argv[1] == "case":
        print(suite())
        return
    raw = pathlib.Path(__file__).read_bytes()
    source_checks(raw)
    msg = suite()
    source = raw.decode("ascii")
    entries = mutations()
    originals = set()
    with tempfile.TemporaryDirectory() as path:
        for i, (left, right, change) in enumerate(entries):
            anchor = left + right
            cs(anchor not in originals and source.count(anchor) == 1, "anchor " + str(i))
            originals.add(anchor)
            altered = source.replace(anchor, left + change)
            cs(altered != source, "physical")
            fn = pathlib.Path(path, "mut" + str(i) + ".py")
            fn.write_bytes(altered.encode("ascii"))
            for flags in ([], ["-O"]):
                run = subprocess.run([sys.executable, "-B", "-S"] + flags + [str(fn), "case"], capture_output=True)
                cs(run.returncode != 0 and b"Traceback" in run.stderr and b"SyntaxError" not in run.stderr,
                   "survived or invalid " + str(i))
    print(msg)
    print("MUTANTS", len(entries), "MODES 2")
    print("SOURCE", hashlib.sha256(raw).hexdigest())


if __name__ == "__main__":
    main()
