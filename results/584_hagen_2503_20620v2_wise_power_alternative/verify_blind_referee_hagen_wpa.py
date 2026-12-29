"""Offline independent checks. Lowercase = positive letter, uppercase = inverse. Run with --mutate for faults."""
import ast
import collections
import itertools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Fault(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Fault(label)


def inv(w):
    return w[::-1].swapcase()


def red(w):
    stk = []
    for c in w:
        if stk and c == stk[-1].swapcase():
            stk.pop()
        else:
            stk.append(c)
    return "".join(stk)


def bracket(x, y):
    return x + y + inv(x) + inv(y)


def data():
    f = "bab"
    g = "aa" + "bab" + "aa"
    h = "aa" + "bb" + "aa" + "bab" + "aa" + "b" + "aa"
    heads = ["a" * 4, "b" * 3, "ba" * 5, bracket(f, g), bracket(f, h)]
    stable = [bracket("s", c) for c in "uvd"]
    heads += [t + k + inv(t) for t in "aAbB" for k in "uvd"]
    blocks = ["d" + format(j, "011b").translate(str.maketrans("01", "uv")) for j in range(1088)]
    rels = [v + "".join(blocks[64 * i:64 * (i + 1)]) for i, v in enumerate(heads)]
    return heads, blocks, rels, stable


def present():
    heads, blocks, rels, stable = data()
    need(len(heads) == len(rels) == 17, "17 cover relators")
    need(stable == ["suSU", "svSV", "sdSD"], "three commutators")
    need([len(h) for h in heads] == [4, 3, 10, 20, 34] + [3] * 12, "head sizes")
    need(heads[:3] == ["aaaa", "bbb", "bababababa"], "elliptic relators")
    need(heads[3] == "babaababaaBAB" + "AABABAA", "short commutator")
    need(heads[4] == "bab" + "aabbaababaabaa" + "BAB" + "AABAABABAABBAA", "long commutator")
    need(len(blocks) == 1088, "number of markers")
    all_cyclic = []
    for i, (h, w) in enumerate(zip(heads, rels)):
        need(h == red(h) and h[0].lower() in "ab" and h[-1].lower() in "ab", "endpoint alphabets")
        need(w == red(w) and w[0] != inv(w[-1]), "cyclic reduction")
        need(len(w) == len(h) + 768, "tail length")
        if i >= 5:
            t = "aAbB"[(i - 5) // 3]
            k = "uvd"[(i - 5) % 3]
            need(h == t + k + inv(t), "kernel normality")
        for j in range(64):
            b = w[len(h) + 12 * j:len(h) + 12 * (j + 1)]
            need(len(b) == 12 and b[0] == "d" and set(b[1:]) <= set("uv"), "block alphabet")
            index = sum((c == "v") << k for k, c in enumerate(reversed(b[1:])))
            need(index == 64 * i + j, "marker number/order")
        all_cyclic.extend(((i, 1, w), (i, -1, inv(w))))
    rows = []
    marked = set(blocks)
    multiplicity = collections.Counter()
    for i, sign, w in all_cyclic:
        double = w + w
        for j in range(len(w)):
            piece = double[j:j + 12]
            if piece in marked:
                multiplicity[piece] += 1
                need(sign == 1 and j >= len(heads[i]) and (j - len(heads[i])) % 12 == 0, "alien marker")
            rows.append((double[j:j + len(w)], i, sign, j))
    need(len(multiplicity) == 1088 and set(multiplicity.values()) == {1}, "unique positive markers")
    rows.sort()
    maxima = [0] * len(heads)
    witness = None
    longest = 0
    for a, b in zip(rows, rows[1:]):
        u, v = a[0], b[0]
        k = 0
        while k < min(len(u), len(v)) and u[k] == v[k]:
            k += 1
        need(k < min(len(u), len(v)), "duplicate reading or full inclusion")
        need(6 * k < min(len(u), len(v)) and k <= 56, "strict piece")
        for i in (a[1], b[1]):
            maxima[i] = max(maxima[i], k)
        if k > longest:
            longest, witness = k, (a[1:], b[1:])
    return len(rows), maxima, witness


def leaves(m):
    return ["1" * j + "0" for j in range(m - 1)] + ["1" * (m - 1)]


def cycle(m, k):
    h = leaves(m)
    return {s: h[(j + k) % m] for j, s in enumerate(h)}


def compact(tab):
    tab = dict(tab)
    for s in sorted(list(tab), key=lambda k: (-len(k), k)):
        p = s
        while p and p[-1] == "0" and p in tab:
            t = tab[p]
            q = p[:-1] + "1"
            if not t.endswith("0") or tab.get(q) != t[:-1] + "1":
                break
            del tab[p], tab[q]
            p = p[:-1]
            tab[p] = t[:-1]
    return tab


def compose(f, g):
    out = {}
    for x, y in g.items():
        for z, t in f.items():
            if y.startswith(z):
                out[x] = t + y[len(z):]
            elif z.startswith(y):
                out[x + z[len(y):]] = t
    return compact(out)


def inverse(f):
    return {y: x for x, y in f.items()}


ID = {"": ""}


def word_map(w, a, b):
    alphabet = {"a": a, "b": b, "A": inverse(a), "B": inverse(b)}
    f = ID
    for c in w:
        f = compose(f, alphabet[c])
    return f


def q(s):
    return Fraction(int(s or "0", 2), 1 << len(s))


def lift_a(x):
    if x <= Fraction(3, 4):
        return (x + 1) * Fraction(1, 2)
    if x <= Fraction(7, 8):
        return x + Fraction(1, 8)
    return 4 * x - Fraction(5, 2)


def lift_b(x):
    if x <= Fraction(1, 2):
        return (x + 1) * Fraction(1, 2)
    if x <= Fraction(3, 4):
        return x + Fraction(1, 4)
    return 2 * x - Fraction(1, 2)


def check_lift(table, pl, breaks):
    for left, right in table.items():
        start = q(left)
        stop = start + Fraction(1, 1 << len(left))
        need(not any(start < t < stop for t in breaks), "missing branch break")
        need(pl(start) % 1 == q(right), "BHM left endpoint")
        need(pl(stop) - pl(start) == Fraction(1, 1 << len(right)), "BHM affine slope")


def thompson():
    a = cycle(4, 1)
    b = cycle(3, 1)
    check_lift(a, lift_a, [Fraction(3, 4), Fraction(7, 8)])
    check_lift(b, lift_b, [Fraction(1, 2), Fraction(3, 4)])
    for r in data()[0][:5]:
        need(word_map(r, a, b) == ID, "T relator")
    A = word_map("aaB", a, b)
    B = word_map("Ba", a, b)
    need(A == {"00": "0", "01": "10", "1": "11"}, "A table")
    need(B == {"0": "0", "10": "100", "110": "101", "111": "11"}, "B table")
    curr = inverse(b)
    for m in range(3, 33):
        tree = leaves(m)
        pred = {leaf: tree[i - 1] for i, leaf in enumerate(tree)}
        n = m - 3
        explicit = "aaB" * n + "B" + "Ba" * n
        need(curr == pred == word_map(explicit, a, b), "power formula versus all cones")
        seq, s = set(), tree[0]
        while s not in seq:
            seq.add(s)
            s = curr[s]
        need(len(seq) == m and s == tree[0], "exact orbit length")
        curr = compose(A, compose(curr, B))
    return sum(range(3, 33))


# Normal forms in the permutational semidirect product:
# ((orbit, position, sign) letters, integer height); modulus zero denotes an infinite orbit.
def nf(w):
    out = []
    for orb, j, sig in w:
        if out and out[-1] == (orb, j, -sig):
            out.pop()
        else:
            out.append((orb, j, sig))
    return tuple(out)


def times(a, b, mod):
    u, n = a
    v, h = b
    translated = ((r, (j + n) % mod if mod else j + n, s) for r, j, s in v)
    return nf(itertools.chain(u, translated)), n + h


def ep(orb, j, sign):
    return ((orb, j, sign),), 0


ONE = (), 0
Z = (), 1


def powering(x, n, mod):
    res = ONE
    for _ in range(n):
        res = times(res, x, mod)
    return res


def evaluate(w, mod):
    f = ONE
    for c in w:
        if c.lower() == "z":
            letter = ((), 1 if c == "z" else -1)
        else:
            letter = ep(c.lower(), 0, 1 if c.islower() else -1)
        f = times(f, letter, mod)
    return f


def spell(pair):
    w, n = pair

    def z(k):
        return "z" * k if k >= 0 else "Z" * (-k)

    out = []
    for r, j, s in w:
        out.append(z(j) + (r if s == 1 else r.upper()) + z(-j))
    return red("".join(out) + z(n))


def orbit_tests():
    pool = [""]
    count = 0
    for _ in range(6):
        next_pool = []
        for w in pool:
            need(spell(evaluate(w, 0)) == w, "inverse free basis map")
            count += 1
            if len(w) < 5:
                next_pool.extend(w + c for c in "zZrRtT" if not w or c != inv(w[-1]))
        pool = next_pool
    need(count == 4687, "free ball count")
    for j, k, n in itertools.product(range(-3, 4), repeat=3):
        raw = ((("r", j, 1), ("t", k, -1)), n)
        need(evaluate(spell(raw), 0) == raw, "other inverse on normal forms")
    pairs = 0
    for m in range(1, 19):
        x = Z
        y = evaluate("rzR", m)
        for n in range(1, 2 * m + 2):
            u, v = powering(x, n, m), powering(y, n, m)
            r = n % m
            explicit = nf((("r", 0, 1), ("r", r, -1)))
            need(v == (explicit, n) and u == ((), n), "conjugate powers")
            commute = times(u, v, m) == times(v, u, m)
            need(commute == (r == 0) == (u == v), "commuting exponents")
            central = (), m * n
            need(central != ONE and powering(u, m, m) == central == powering(v, m, m), "central equality")
            pairs += 1
        for w in ("r", "z", "RzTrZ", "zzRTzr", "TZrzT"):
            f, h = powering(evaluate(w, m), m, m)
            need(h % m == 0, "power lands in preimage")
            for j in (0, m - 1):
                g = ep("t", j, -1)
                need(times((f, h), g, m) == (nf(f + g[0]), h), "direct product law")
    return count, pairs


# (line fragment, before, after). Rewrite the computational code, never the oracle or its message.
FAULTS = [
    ("return w[::-1]", "[::-1]", "[:]"),
    ("return x + y + inv", "inv(x) + inv(y)", "inv(y) + inv(x)"),
    ('f = "bab"', '"bab"', '"aba"'),
    ('g = "aa"', '"bab"', '"bba"'),
    ('h = "aa"', '"bb"', '"b"'),
    ("heads = [", '"a" * 4', '"a" * 5'),
    ("heads = [", '"b" * 3', '"b" * 4'),
    ("heads = [", '"ba" * 5', '"ab" * 5'),
    ("stable = [bracket", '"uvd"', '"vud"'),
    ("heads += [", '"aAbB"', '"abAB"'),
    ("heads += [", '"uvd"', '"udv"'),
    ("heads += [", "inv(t)", "t"),
    ('blocks = ["d"', '"011b"', '"010b"'),
    ('blocks = ["d"', '"uv"', '"vu"'),
    ('blocks = ["d"', "1088", "1087"),
    ("rels = [v", "64 * i:", "63 * i:"),
    ("all_cyclic.extend(", "(i, -1, inv(w))", "(i, 1, w)"),
    ("return [\"1\" * j", '["1" * (m - 1)]', '["1" * m]'),
    ("return {s: h[", "(j + k)", "(j - k)"),
    ("f = compose(f, alphabet[c])", "compose(f, alphabet[c])", "compose(alphabet[c], f)"),
    ("return x + Fraction(1, 8)", "(1, 8)", "(1, 4)"),
    ("return 4 * x - Fraction", "(5, 2)", "(3, 2)"),
    ("return x + Fraction(1, 4)", "(1, 4)", "(1, 8)"),
    ("return 2 * x - Fraction", "(1, 2)", "(1, 4)"),
    ("a = cycle(4, 1)", "(4, 1)", "(4, -1)"),
    ("b = cycle(3, 1)", "(3, 1)", "(3, -1)"),
    ('A = word_map("aaB"', '"aaB"', '"aBa"'),
    ('B = word_map("Ba"', '"Ba"', '"aB"'),
    ("curr = inverse(b)", "inverse(b)", "b"),
    ('explicit = "aaB"', '"Ba" * n', '"aB" * n'),
    ("curr = compose(A", "compose(curr, B)", "compose(B, curr)"),
    ("if out and out[-1]", "(orb, j, -sig)", "(orb, j, sig)"),
    ("translated = ", "(j + n) % mod", "(j - n) % mod"),
    ("translated = ", "else j + n", "else j - n"),
    ("return nf(itertools.chain", "n + h", "n - h"),
    ('out.append(z(j)', "z(-j)", "z(j)"),
    ('y = evaluate("rzR"', '"rzR"', '"Rzr"'),
    ("res = times(res, x, mod)", "times(res, x, mod)", "times(x, x, mod)"),
]


def run():
    rows, maxima, witness = present()
    need(rows == 26326 and maxima == [11, 11, 11, 12, 14] + [11] * 12, "per-relator LCP maxima")
    cones = thompson()
    free, finite = orbit_tests()
    print("17+3 relators; 1088 unique markers; rotations=%d; exact LCP=%d" % (rows, max(maxima)))
    print("per-relator LCP:", *maxima)
    print("LCP witness (relator, sign, offset):", witness)
    print("T: 5 identities; m=3..32; all %d cone images; exact BHM slopes" % cones)
    print("orbit basis: %d free words, 343 reverse checks; finite conjugate-power pairs=%d" % (free, finite))


def lint(src):
    raw = src.encode("ascii")
    need(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "line encoding")
    need(max(map(len, raw.splitlines())) <= 115 and "bit" + "_count" not in src, "source contract")
    for node in ast.walk(ast.parse(src)):
        need(not isinstance(node, (ast.Div, getattr(ast, "As" + "sert"))), "prohibited node")
        need(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "inexact literal")


def mode():
    f = sys.flags
    return (int(f.dont_write_bytecode), int(f.no_site), f.optimize)


def mutate(src):
    body, sep, appendix = src.partition("# (line fragment")
    need(sep != "", "source split")
    flags = mode()
    args = ["-B"] * flags[0] + ["-S"] * flags[1] + ["-O"] * flags[2]
    original = body.splitlines()
    altered = set()
    with tempfile.TemporaryDirectory() as tmp:
        for i, (selector, old, new) in enumerate(FAULTS):
            indices = [j for j, line in enumerate(original) if line.strip().startswith(selector)]
            need(len(indices) == 1 and original[indices[0]].count(old) == 1, "mutation anchor " + str(i))
            j = indices[0]
            lines = original.copy()
            lines[j] = lines[j].replace(old, new)
            need(sum(a != b for a, b in zip(lines, original)) == 1, "not a physical one-line edit")
            key = (j, lines[j])
            need(key not in altered, "repeated mutation")
            altered.add(key)
            changed = "\n".join(lines) + "\n" + sep + appendix
            path = pathlib.Path(tmp, "mutant_%03d.py" % i)
            path.write_bytes(changed.encode("ascii"))
            cmd = [sys.executable] + args + [str(path), "--child", ",".join(map(str, flags))]
            res = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
            ok = res.returncode == 13 and res.stdout.startswith(b"REJECT: ") and not res.stderr
            need(ok, "mutant %d: rc=%d; %r %r" % (i, res.returncode, res.stdout[:100], res.stderr[:120]))
    print("physical single-line mutants killed: %d/%d (all child exit 13)" % (len(altered), len(FAULTS)))


if __name__ == "__main__":
    args = sys.argv[1:]
    try:
        if args[:1] == ["--child"]:
            if args[1:] != [",".join(map(str, mode()))]:
                print("child mode mismatch", file=sys.stderr)
                sys.exit(2)
        elif args not in ([], ["--mutate"]):
            sys.exit(2)
        source = pathlib.Path(__file__).read_bytes().decode("ascii")
        if args[:1] != ["--child"]:
            lint(source)
        run()
        if args == ["--mutate"]:
            mutate(source)
    except Fault as exc:
        print("REJECT:", exc)
        sys.exit(13)
