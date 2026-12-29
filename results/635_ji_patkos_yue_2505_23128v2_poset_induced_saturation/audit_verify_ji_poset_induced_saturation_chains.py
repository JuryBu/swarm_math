"""Independent audit of induced saturation by unions of chains. Offline; Python 3.9+."""
import ast
import hashlib
import itertools
import os
import subprocess
import sys
import tempfile
from functools import lru_cache

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Fault(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Fault(label)


def le(x, y):
    return (x & y) == x


def apart(x, y):
    return not le(x, y) and not le(y, x)


def indexes(mask):
    while mask:
        one = mask & -mask
        yield one.bit_length() - 1
        mask ^= one


def pop(x):
    return bin(x).count("1")


class Core:
    """Grow strict chains vertex by vertex; check incomparability to EVERY chosen member."""
    def __init__(self, words):
        self.words = tuple(sorted(words))
        ys = self.words
        self.all = (1 << len(ys)) - 1
        self.up = [sum(1 << j for j, y in enumerate(ys) if le(x, y) and x != y) for x in ys]
        self.inc = [sum(1 << j for j, y in enumerate(ys) if apart(x, y)) for x in ys]

        @lru_cache(maxsize=32000)
        def count(ls, pool):
            if not ls:
                return 1
            if pop(pool) < sum(ls):
                return 0
            if ls == (1,):
                return pop(pool)
            return sum(count(ls[1:], rem) for rem in self.walk(ls[0], pool, pool))
        self.count = count

    def walk(self, j, candidates, other):
        if j == 0:
            yield other
        elif pop(candidates) >= j:
            for i in indexes(candidates):
                yield from self.walk(j - 1, candidates & self.up[i], other & self.inc[i])

    def extra(self, ls, x):
        # Counts exactly the ordered embeddings that use x, independently of pre-existing copies.
        inc = sum(1 << i for i, y in enumerate(self.words) if apart(x, y))
        comp = self.all ^ inc
        total = 0
        for pos, j in enumerate(ls):
            rest = ls[:pos] + ls[pos + 1:]
            for rem in self.walk(j - 1, comp, inc):
                total += self.count(rest, rem)
        return total


def slow(words, ls):
    # Small calibration oracle: assign actual vertices to labelled positions by permutations.
    owner = tuple(i for i, j in enumerate(ls) for unused in range(j))
    answer = 0
    for p in itertools.permutations(words, len(owner)):
        if all((le(p[i], p[j]) and owner[i] == owner[j]) or (apart(p[i], p[j]) and owner[i] != owner[j])
               for i in range(len(owner)) for j in range(i + 1, len(owner))):
            answer += 1
    return answer


def calibrate():
    for ys in [(0, 1, 2, 3, 4, 7), (0, 2, 3, 4, 5, 6), (1, 2, 4, 6, 8, 9)]:
        core = Core(ys)
        for ls in [(1,), (2,), (3,), (4,), (1, 1), (2, 1), (2, 2), (2, 1, 1), (3, 2)]:
            base = slow(ys, ls)
            need(core.count(ls, core.all) == base, "permutations: inner")
            for x in (10, 11):
                need(core.extra(ls, x) == slow(ys + (x,), ls) - base, "permutations: extra")


def induced(parts, ls, available):
    need(tuple(map(len, parts)) == ls, "component lengths")
    flat = tuple(v for part in parts for v in part)
    need(len(set(flat)) == len(flat) and set(flat) <= available, "injective supported embedding")
    for i, a in enumerate(parts):
        for j, b in enumerate(parts):
            for v, x in enumerate(a):
                for w, y in enumerate(b):
                    need(le(x, y) == (i == j and v <= w), "induced ordered-pair matrix")


def seed(ls, d):
    r = len(ls) - 1
    k = ls[-1]
    h = max(0, k - 3)
    H = ((1 << h) - 1) << r
    tails = [1 << (r + h + j) for j in range(d)]
    U = sum(tails) | ((1 << r) - 1)
    pref = [0]
    for t in tails:
        pref.append(pref[-1] | t)
    D = [[(1 << e) | p for p in pref] for e in range(r)]
    E = set()
    if k == 2:
        E.update(tails)
    if k >= 3:
        for z in range(1 << h):
            A = z << r
            for t in tails:
                E.add(A | t)
                E.add(A | (U ^ t))
    return H, U, tails, D, E


def inversions(x, tails, L):
    return [(a, b) for a, t in enumerate(tails) if not x & t
            for b in range(a + L, len(tails)) if x & tails[b]]


def witness(ls, x, a, b, H, U, tails, D):
    # Zero-based a,b: prefix after tail[a] has prefix index a+1.
    parts = [D[i][a + 1:a + 1 + j] for i, j in enumerate(ls[:-1])]
    k = ls[-1]
    t, v = tails[a], tails[b]
    if k == 1:
        special = [x]
    elif k == 2:
        special = [v, x]
    else:
        A = H & x
        lower = [v]
        for i in indexes(A):
            lower.append(lower[-1] | (1 << i))
        upper = [A | (U ^ t)]
        for i in indexes(H ^ A):
            upper.append(upper[-1] | (1 << i))
        special = lower + [x] + upper
    return parts + [special]


def run_seed(ls, d, greedy):
    L, k = ls[0], ls[-1]
    r, h = len(ls) - 1, max(0, k - 3)
    H, U, ts, D, E = seed(ls, d)
    F = E.union(*map(set, D))
    n = r + h + d
    need(U | H == (1 << n) - 1 and not U & H, "partition")
    need(len(set(ts)) == d and H == sum(1 << i for i in range(r, r + h)), "markers")
    for e, chain in enumerate(D):
        need(chain == [(1 << e) + sum(ts[:j]) for j in range(d + 1)], "prefix definition")
    e_size = [0, d][k - 1] if k <= 2 else (2 << h) * d
    need(len(E) == e_size, "auxiliary cardinality")
    ranks = {}
    for y in sorted(E):
        ranks[y] = 1 + max((v for z, v in ranks.items() if le(z, y)), default=0)
    need(max(ranks.values(), default=0) == k - 1, "auxiliary height")
    need(Core(F).count(ls, (1 << len(F)) - 1) == 0, "seed internal")
    ex = set()
    witnesses = 0
    for x in range(1 << n):
        pairs = inversions(x, ts, L)
        digits = "".join("1" if x & t else "0" for t in ts)
        none = "0" not in digits or "1" not in digits or digits.rfind("1") - digits.find("0") < L
        need(none == (not pairs), "separation test")
        if none:
            ex.add(x)
        elif x not in F:
            for a, b in pairs:
                induced(witness(ls, x, a, b, H, U, ts, D), ls, F | {x})
                witnesses += 1
    word_count = 1 + sum(1 << min(L - 1, j) for j in range(d))
    need(len(ex) == word_count * (1 << (r + h)), "exception count including off-tail choices")
    need(word_count <= 1 + (d << (L - 1)), "word upper bound")
    final = []
    if greedy:
        for order in [range(1 << n), reversed(range(1 << n))]:
            G = set(F)
            engine = Core(G)
            for x in order:
                if x not in G and not engine.extra(ls, x):
                    need(x in ex, "greedy addition exceptional")
                    G.add(x)
                    engine = Core(G)
            need(not engine.count(ls, engine.all), "completion free")
            need(all(engine.extra(ls, x) for x in range(1 << n) if x not in G), "completion maximal")
            final.append(len(G))
    return len(F), word_count, witnesses, tuple(final)

# Literal problem data from manuscript lines 69-77 and 99-107, NOT generated families or counts.
ROWS = [
    ((2,1), 2, "0 1 2 3", [(),(2,1,1),()]),
    ((3,2), 3, "0 1 2 3 4 5 6 7", [(),(4,1,2),()]),
    ((3,1,1), 4, "0 2 3 4 6 9 11 12 13 15", [(3,2,4),(8,2,8),(3,2,4)]),
    ((2,2,1), 4, "0 3 4 5 6 9 10 11 12 15", [(3,8,8),(8,8,12),(3,8,8)]),
    ((3,3,2), 5, "0 1 4 5 6 7 8 10 12 18 19 21 25 26 27 29 30 31", [(7,2,8),(16,4,16),(7,2,8)]),
    ((2,2,2,1), 5, "0 1 2 3 4 5 6 11 13 14 19 21 22 27 29 30 31", [(6,24,90),(16,24,150),(9,24,120)]),
    ((2,2,1,1), 5, "0 4 5 6 8 11 19 20 23 25 26 28 31", [(10,24,108),(16,8,132),(9,8,108)]),
    ((3,3,2,2), 6, "0 1 2 3 4 6 8 9 10 14 15 17 18 21 24 27 30 31 "
     "32 33 37 38 41 43 46 47 49 52 54 55 57 61 62 63", [(14,16,500),(32,8,900),(16,4,304)]),
    ((3,3,3,1), 6, "0 4 6 7 8 10 12 13 14 16 19 20 21 22 23 25 27 28 31 "
     "32 35 37 38 40 41 43 44 45 46 49 50 51 52 53 54 55 56 57 58 60 61 63",
     [(13,1428,16398),(32,114,25338),(9,840,12738)])
]
SIZES = [4, 8, 10, 10, 18, 17, 13, 34, 42]


def lift(v, q, b):
    bulk = (1 << b) - 1 if v & q else 0
    return (v % q) + q * bulk


def templates():
    grand = 0
    for row, (ls, d, code, expected) in enumerate(ROWS):
        S = tuple(map(int, code.split()))
        q = 1 << (d - 1)
        need(len(set(S)) == len(S) == SIZES[row], "template size")
        need(all(0 <= v < 2 * q for v in S), "template coordinate range")
        canon = {}
        lifted = []
        for b in (2, 1, 3):
            D = {lift(v, q, b) for v in S}
            core = Core(D)
            need(len(D) == len(S) and not core.count(ls, core.all), "lifted internal")
            full = (1 << b) - 1
            direct = 0
            if ls == (3, 3, 2) and b == 2:
                induced([(4,6,7),(16,50,51),(8,10)], ls, D | {16})
            for x in range(q << b):
                if x in D:
                    continue
                z, bulk = x % q, x // q
                tag = 0 if bulk == 0 else (2 if bulk == full else 1)
                key = (z, tag)
                val = core.extra(ls, x)
                need(val > 0, "omitted actual set has no witness")
                if key in canon:
                    need(canon[key] == val, "lifting changed labelled witness count")
                elif b == 2:
                    canon[key] = val
                else:
                    raise Fault("missing canonical type")
                direct += 1
            need(direct == (q << b) - len(S), "direct outsider count")
            lifted.append(direct)
        got = []
        for group in (0, 1, 2):
            vals = [v for (z, tag), v in canon.items() if tag == group]
            got.append((len(vals), min(vals), max(vals)) if vals else ())
        need(got == expected, "external type or exact extrema " + str(ls))
        grand += len(canon)
        print("template", ls, "inner=0", got, "actual(1,2,3)", (lifted[1], lifted[0], lifted[2]))
    need(grand == 246, "canonical grand total")
    print("canonical types", grand)


CASES = [
    ((1,), 3, True), ((2,), 4, True), ((3,), 5, True), ((4,), 6, True), ((5,), 7, False),
    ((2,1), 4, True), ((3,2), 5, True), ((3,3), 5, True), ((3,2,1), 5, True),
    ((3,3,2), 5, True), ((4,3), 6, True), ((5,4), 7, False), ((5,5), 7, False),
    ((3,3,1), 3, True), ((1,1,1), 3, True), ((3,3,3), 5, True)
]


def run():
    calibrate()
    for ls, d, greedy in CASES:
        print("seed", ls, "d", d, "F,words,witnesses,greedy", run_seed(ls, d, greedy))
    templates()
    print("PASS")


# Every pair below applies to ONE physical source line of the calculation.
# The runner refuses syntax/import errors or traceback/nonzero-stderr as mutant kills.
MUT = [
    ("return (x & y) == x", "== y"),
    ("return not le(x, y) and not le(y, x)", "and not le(x, y)"),
    ("yield one.bit_length() - 1", "- 2"),
    ('return bin(x).count("1")', 'count("0")'),
    ("self.all = (1 << len(ys)) - 1", "- 2"),
    ("if le(x, y) and x != y) for x in ys]", "and x == y) for x in ys]"),
    ("if apart(x, y)) for x in ys]", "if not apart(x, y)) for x in ys]"),
    ("if pop(pool) < sum(ls):", "<= sum(ls):"),
    ("return pop(pool)", "return pop(pool) + 1"),
    ("yield other", "yield 0"),
    ("elif pop(candidates) >= j:", "> j:"),
    ("candidates & self.up[i], other & self.inc[i])", "other & self.up[i])"),
    ("inc = sum(1 << i for i, y in enumerate(self.words) if apart(x, y))", "if le(x, y))"),
    ("comp = self.all ^ inc", "self.all & inc"),
    ("rest = ls[:pos] + ls[pos + 1:]", "ls[pos:]"),
    ("for rem in self.walk(j - 1, comp, inc):", "self.walk(j, comp, inc):"),
    ("total += self.count(rest, rem)", "self.count(rest, rem) + 1"),
    ("H = ((1 << h) - 1) << r", "<< (r + 1)"),
    ("tails = [1 << (r + h + j) for j in range(d)]", "range(d - 1)]"),
    ("U = sum(tails) | ((1 << r) - 1)", "| (1 << r)"),
    ("pref.append(pref[-1] | t)", "pref.append(t)"),
    ("D = [[(1 << e) | p for p in pref] for e in range(r)]", "for p in pref[1:]] for e in range(r)]"),
    ("E.update(tails)", "E.update(tails[:-1])"),
    ("A = z << r", "z << (r + 1)"),
    ("E.add(A | t)", "E.add(A & t)"),
    ("E.add(A | (U ^ t))", "E.add(A | U)"),
    ("for b in range(a + L, len(tails)) if x & tails[b]]", "range(a + L + 1, len(tails)) if x & tails[b]]"),
    ("D[i][a + 1:a + 1 + j]", "D[i][a:a + j]"),
    ("special = [x]", "special = [v]"),
    ("special = [v, x]", "special = [x, v]"),
    ("A = H & x", "H ^ (H & x)"),
    ("lower = [v]", "lower = [t]"),
    ("lower.append(lower[-1] | (1 << i))", "lower.append(lower[-1])"),
    ("upper = [A | (U ^ t)]", "upper = [A | (U ^ v)]"),
    ("upper.append(upper[-1] | (1 << i))", "upper.append(upper[-1])"),
    ("special = lower + [x] + upper", "lower + upper"),
    ("word_count = 1 + sum(1 << min(L - 1, j) for j in range(d))", "range(d - 1))"),
    ("bulk = (1 << b) - 1 if v & q else 0", "1 if v & q else 0"),
    ("return (v % q) + q * bulk", "q + bulk"),
]


def micro():
    calibrate()
    for b in (1, 2, 3):
        for z in range(4):
            for present in (0, 1):
                actual = lift(z + 4 * present, 4, b)
                viewed = tuple(bool(actual & (4 << j)) for j in range(b))
                need(actual & 3 == z and viewed == (bool(present),) * b, "block bits")
    # Small independent examples cover boundary gaps, both nonempty/off auxiliary traces,
    # empty prefix/singleton/full marker chains, and each of the three special-chain cases.
    for ls in [(1,), (2,), (3,1), (3,2), (4,3), (4,4), (5,4,4)]:
        run_seed(ls, ls[0] + 2, False)


def altered(source, old, new):
    # If the replacement is a suffix, retain the matching prefix. Explicit starts listed
    # below are literal replacements for the corresponding prefix-free fragments.
    starts = {
        "== y": "== x", "and not le(x, y)": "and not le(y, x)", "- 2": "- 1",
        'count("0")': 'count("1")', "and x == y) for x in ys]": "and x != y) for x in ys]",
        "<= sum(ls):": "< sum(ls):", "> j:": ">= j:", "other & self.up[i])": "other & self.inc[i])",
        "if le(x, y))": "if apart(x, y))", "self.all & inc": "self.all ^ inc",
        "ls[pos:]": "ls[pos + 1:]", "self.walk(j, comp, inc):": "self.walk(j - 1, comp, inc):",
        "self.count(rest, rem) + 1": "self.count(rest, rem)", "<< (r + 1)": "<< r",
        "range(d - 1)]": "range(d)]", "| (1 << r)": "| ((1 << r) - 1)",
        "for p in pref[1:]] for e in range(r)]": "for p in pref] for e in range(r)]",
        "z << (r + 1)": "z << r", "range(a + L + 1, len(tails)) if x & tails[b]]":
            "range(a + L, len(tails)) if x & tails[b]]",
        "H ^ (H & x)": "H & x", "lower + upper": "lower + [x] + upper",
        "range(d - 1))": "range(d))", "1 if v & q else 0": "(1 << b) - 1 if v & q else 0",
        "q + bulk": "q * bulk",
    }
    sub = starts.get(new, old)
    need(sub in old, "invalid replacement recipe")
    code, recipes = source.split("# Every pair below", 1)
    need(code.count(old) == 1, "mutation target not unique: " + old)
    edited = code.replace(old, old.replace(sub, new, 1), 1) + "# Every pair below" + recipes
    lines = list(zip(source.splitlines(), edited.splitlines()))
    delta = [i for i, (x, y) in enumerate(lines, 1) if x != y]
    need(len(delta) == 1 and len(source.splitlines()) == len(edited.splitlines()), "not single line")
    return edited, delta[0]


def mutate(source):
    seen = set()
    with tempfile.TemporaryDirectory() as tmp:
        for no, (old, new) in enumerate(MUT, 1):
            modified, line = altered(source, old, new)
            digest = hashlib.sha256(modified.encode("ascii")).hexdigest()
            need(digest not in seen, "duplicate mutant")
            seen.add(digest)
            path = os.path.join(tmp, "variant_%02d.py" % no)
            with open(path, "wb") as f:
                f.write(modified.encode("ascii"))
            log = []
            for opts in [[], ["-O"]]:
                cmd = [sys.executable, "-B", "-S"] + opts + [path, "--child"]
                p = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=180)
                need(not p.stderr and p.returncode == 3 and p.stdout.startswith(b"REJECT "),
                     "unclean kill or survivor %d: %r %r" % (no, p.stdout[-150:], p.stderr[-150:]))
                log.append(p.stdout)
            need(log[0] == log[1], "mutant diagnostics differ")
            print("KILL %02d line %03d %s %s" % (no, line, digest[:12], log[0].decode("ascii").strip()))
    print("physical mutants", len(seen), "killed in BOTH modes")


def lint(source):
    need(source.isascii() and "\r" not in source and source.endswith("\n"), "ASCII LF")
    need(not source.startswith("#!") and max(map(len, source.splitlines())) <= 115, "source layout")
    for node in ast.walk(ast.parse(source)):
        need(not isinstance(node, (ast.Assert, ast.Div)), "forbidden statement or division")
        if isinstance(node, ast.Constant):
            need(type(node.value).__name__ != "fl" + "oat", "noninteger literal")
        if isinstance(node, ast.Attribute):
            need(node.attr not in ("write_text", "bit" + "_count"), "forbidden attribute")


def main():
    if sys.argv[1:] == ["--child"]:
        micro()
        return
    with open(__file__, "rb") as f:
        source = f.read().decode("ascii")
    lint(source)
    if sys.argv[1:] == ["--mutate"]:
        mutate(source)
    elif not sys.argv[1:]:
        run()
    else:
        raise Fault("unknown arguments")


if __name__ == "__main__":
    try:
        main()
    except Fault as exc:
        print("REJECT", str(exc))
        sys.exit(3)
