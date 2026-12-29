"""Exact finite certificates; the infinite quantifiers are proved in the accompanying manuscript."""
import hashlib
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Reject(Exception):
    pass


def check(p, tag):
    if not p:
        raise Reject(tag)


def iv(w):
    return w[::-1].swapcase()  # @inverse


def red(w):
    a = []
    for c in w:
        if a and a[-1] == c.swapcase():  # @cancel
            a.pop()
        else:
            a.append(c)
    return "".join(a)


def comm(a, b):
    return red(a + b + iv(a) + iv(b))  # @comm


def comb(n):
    return ["1" * j + "0" for j in range(n - 1)] + ["1" * (n - 1)]  # @comb


def rot(n, step):
    c = comb(n)
    return list(zip(c, c[step:] + c[:step]))


def prod(f, g):
    h = []
    for a, b in g:
        for c, d in f:
            if b.startswith(c):
                h.append((a, d + b[len(c):]))  # @compose1
            elif c.startswith(b):
                h.append((a + c[len(b):], d))  # @compose2
    return h


ID = [("", "")]


def plinv(g):
    return [(b, a) for a, b in g]  # @plinv


def same(f, g):
    h = prod(f, plinv(g))
    return bool(h) and all(x == y for x, y in h)  # @same


def ev(w):
    s = ID
    for c in w:
        g = rot(4 if c.lower() == "a" else 3, 1)  # @generators
        s = prod(s, plinv(g) if c.isupper() else g)  # @word
    return s


def rotation_checks():
    check(comb(4) == ["0", "10", "110", "111"], "comb partition")
    check(iv("aBA") == "abA" and red("aBBbA") == "aBA", "word algebra")
    check(comm("a", "b") == "abAB", "commutator convention")
    check(not same(ev("a"), ID) and same(ev("aaaa"), ID), "a order")
    check(not same(ev("b"), ID) and same(ev("bbb"), ID), "b order")
    check(same(ev("aaB"), [("00", "0"), ("01", "10"), ("1", "11")]), "left prefix rule")
    right = [("0", "0"), ("10", "100"), ("110", "101"), ("111", "11")]
    check(same(ev("Ba"), right), "right prefix rule")
    check(not same(right, ID), "one fixed cylinder is not identity")
    for m in range(3, 30):
        w = "aaB" * (m - 3) + "B" + "Ba" * (m - 3)  # @lift
        check(same(ev(w), rot(m, -1)), "negative comb rotation")
        check(len(set(comb(m))) == m and len(rot(m, -1)) == m, "leaf count")
        c = comb(m)
        p = dict(rot(m, -1))
        t = c[0]
        for i in range(1, m + 1):
            t = p[t]
            check((t == c[0]) == (i == m), "first return")


def prefixes():
    p = "bab"  # @p
    q = "aa" + "bab" + "aa"  # @q
    r = "aa" + "bb" + "aa" + "bab" + "aa" + "b" + "aa"  # @r
    rel = ["a" * 4, "b" * 3, "ba" * 5, comm(p, q), comm(p, r)]  # @rels
    normal = [s + k + iv(s) for s in "aAbB" for k in "uvd"]  # @normal
    return list(map(red, rel + normal))


def tag(j):
    return "d" + format(j, "011b").replace("0", "u").replace("1", "v")  # @digits


def presentation():
    p = prefixes()
    check(len(p) == 17 and len(set(p)) == 17, "prefix count")
    check(p[:3] == ["aaaa", "bbb", "ba" * 5], "three orders")
    check(p[3] == "babaababaaBABAABABAA", "first commutator")
    check(p[4] == "babaabbaababaabaaBABAABAABABAABBAA", "second commutator")
    check(all(same(ev(w), ID) for w in p[:5]), "quotient relations")
    expect = {s + k + iv(s) for k in "duv" for s in "bBaA"}
    check(set(p[5:]) == expect, "both directions of normality")
    span = max(map(len, p))
    nums = set()
    allwords = []
    for i, head in enumerate(p):
        tiles = [tag(64 * i + j) for j in range(64)]  # @tiles
        for j, t in enumerate(tiles):
            check(len(t) == 12 and t[0] == "d" and set(t[1:]) <= set("uv"), "marker")
            n = int(t[1:].replace("u", "0").replace("v", "1"), 2)
            check(n == 64 * i + j and n not in nums, "unique marker index")
            nums.add(n)
        body = "".join(tiles)
        w = head + body  # @join
        check(len(body) == 768 and len(w) == len(head) + 768, "tail size")
        check(w.startswith(head) and w.endswith(tiles[-1]), "tail attachment")
        check(red(w) == w and w[0] != iv(w[-1]), "cyclic reduction")
        check(w not in (w + w)[1:-1], "no proper power")
        check(red("".join(c for c in w if c.lower() in "ab")) == (head if i < 5 else ""), "quotient")
        allwords.extend((w, iv(w)))
    check(len(nums) == 1088 and min(nums) == 0 and max(nums) == 1087, "tile universe")
    # Enumerate every cyclic start in both orientations, independently of marker arguments.
    k = span + 23  # @piece
    check(6 * (k - 1) < min(map(len, allwords)), "strict small cancellation")
    check(k == 57, "certified window")
    windows = set()
    for w in allwords:
        double = w + w
        for j in range(len(w)):
            v = double[j:j + k]
            check(len(v) == k and v not in windows, "all starts unique")
            windows.add(v)
    final = [comm("s", k) for k in "uvd"]  # @central
    check(final == ["suSU", "svSV", "sdSD"], "extension relators")
    return len(windows)


def fred(w):
    out = []
    for a in w:
        if out and out[-1] == -a:  # @fcancel
            out.pop()
        else:
            out.append(a)
    return tuple(out)


def shift(w, k, m):
    def move(a):
        sign = 1 if a > 0 else -1
        return sign * (1 + ((abs(a) - 1 + k) % m))  # @shift
    return tuple(map(move, w))


def times(s, t, m):
    a, i = s
    b, j = t
    return fred(a + shift(b, i, m)), i + j  # @semi


def spow(s, n, m):
    result = ((), 0)
    while n:
        if n % 2:
            result = times(result, s, m)
        s = times(s, s, m)
        n //= 2
    return result


def witnesses():
    count = 0
    check(fred((1, 2, -2, -1, 3)) == (3,), "free reduction")
    for m in range(2, 31):
        lamp = ((1,), 0)
        invlamp = ((-1,), 0)
        x = ((), 1)  # @trans
        y = times(times(lamp, x, m), invlamp, m)  # @conjugate
        check(y == ((1, -2), 1), "first shift")
        for n in range(1, 2 * m + 2):
            X = spow(x, n, m)
            Y = spow(y, n, m)
            desired = fred((1, -1 - (n % m)))  # @desired
            check(Y == (desired, n), "conjugate power normal form")
            check(spow(X, m, m) == spow(Y, m, m) == ((), n * m), "common nonidentity power")
            xy, yx = times(X, Y, m), times(Y, X, m)
            check((xy == yx) == (n % m == 0), "commute iff order divides")
            if n % m:
                check(xy[0][0] == 1 + n % m and yx[0][0] == 1, "first letters")
            count += 1
    return count


def finite_fibers():
    size = 0
    for m in range(2, 8):
        pool = [(w, k) for w in ((), (1,), (-2,), (2, -1)) for k in (-2, -1, 0, 1, 3)]
        batch = [spow(t, m, m) for t in pool]  # @fiber
        for a in batch:
            check(a[1] % m == 0, "full preimage after powering")
            for b in batch:
                check(times(a, b, m) == (fred(a[0] + b[0]), a[1] + b[1]), "direct product law")
                size += 1
    return size


def infinite_case():
    # Eliminate generators for the shift orbit. Coding uses t=1 and orbit representative u=2.
    def decode(w):
        h, a = 0, []
        for l in w:
            if abs(l) == 1:
                h += l  # @height
            else:
                a.append((h, 1 if l == 2 else -1))  # @axis
        reduced = []
        for j, e in a:
            if reduced and reduced[-1] == (j, -e):
                reduced.pop()
            else:
                reduced.append((j, e))
        return tuple(reduced), h

    def tp(n):
        return ((1,) if n > 0 else (-1,)) * abs(n)  # @tword

    count = 0
    for size in range(5):
        for w in itertools.product((-2, -1, 1, 2), repeat=size):
            a, h = decode(w)
            output = ()
            for j, e in a:
                output += tp(j) + (2 * e,) + tp(-j)  # @encode
            check(fred(output + tp(h)) == fred(w), "infinite-orbit inverse")
            count += 1
    return count


def index_check():
    def mult(p, q):
        return tuple(p[i] for i in q)
    p, q = (1, 0, 2), (0, 2, 1)
    e = (0, 1, 2)
    check(mult(p, p) == mult(q, q) == e and mult(p, q) != mult(q, p), "index three obstruction")


def run():
    rotation_checks()
    w = presentation()
    n = witnesses()
    t = infinite_case()
    f = finite_fibers()
    index_check()
    return "PASS: 17+3 relators; %d cyclic starts; %d exponents; %d shift words; %d fiber products" % (w, n, t, f)


CHANGES = {
    "inverse": ("[::-1]", "[::1]"), "cancel": ("==", "!="), "comm": ("iv(a) + iv(b)", "iv(b) + iv(a)"),
    "comb": ("range(n - 1)", "range(n - 2)"), "compose1": ("b[len(c):]", "b[:len(c)]"),
    "compose2": ("c[len(b):]", "c[:len(b)]"), "plinv": ("(b, a)", "(a, b)"), "same": ("all(", "any("),
    "generators": ("else 3", "else 4"), "word": ("c.isupper()", "c.islower()"),
    "lift": ('"aaB"', '"aBB"'), "p": ('"bab"', '"baa"'), "q": ('"bab"', '"bbb"'),
    "r": ('"bb"', '"b"'), "rels": ('"ba" * 5', '"ba" * 4'), "normal": ('"aAbB"', '"aaBB"'),
    "digits": ('"011b"', '"010b"'), "tiles": ("64 * i", "63 * i"), "join": ("head + body", "body + head"),
    "piece": ("+ 23", "+ 22"), "central": ('"uvd"', '"uud"'), "fcancel": ("== -a", "== a"),
    "shift": ("- 1 + k", "- 1 - k"), "semi": ("shift(b, i", "shift(b, j"), "trans": ("(), 1", "(), 2"),
    "conjugate": ("invlamp, m", "lamp, m"), "desired": ("-1 -", "-1 +"), "height": ("+= l", "-= l"),
    "fiber": ("spow(t, m, m)", "spow(t, 1, m)"),
    "axis": ("l == 2", "l == -2"), "tword": ("n > 0", "n < 0"), "encode": ("tp(-j)", "tp(j)"),
}


def modes():
    return sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize


def mutate(path):
    source = path.read_text("ascii")
    lines = source.splitlines()
    flags = []
    b, s, o = modes()
    if b:
        flags.append("-B")
    if s:
        flags.append("-S")
    flags.extend(["-O"] * o)
    digest = hashlib.sha256()
    with tempfile.TemporaryDirectory() as where:
        for label, (a, b) in CHANGES.items():
            matches = [i for i, line in enumerate(lines) if line.endswith("# @" + label)]
            check(len(matches) == 1, "mutation site " + label)
            i = matches[0]
            check(lines[i].count(a) == 1, "old expression " + label)
            new = lines[:]
            new[i] = new[i].replace(a, b)
            target = Path(where, label + ".py")
            target.write_bytes(("\n".join(new) + "\n").encode("ascii"))
            env = dict(os.environ, MODE_SIGNATURE=str(modes()))
            cmd = [sys.executable] + flags + [str(target), "--child"]
            proc = subprocess.run(cmd, capture_output=True, env=env)
            killed = proc.returncode == 13 and proc.stdout.startswith(b"KILL:") and not proc.stderr
            check(killed, "survivor " + label)
            digest.update(proc.stdout)
    return "%d/%d physical single-line mutants killed (13); %s" % (len(CHANGES), len(CHANGES), digest.hexdigest())


def main():
    child = sys.argv[1:] == ["--child"]
    if child and os.environ.get("MODE_SIGNATURE") != str(modes()):
        return 42
    try:
        result = run()
        if sys.argv[1:] == ["--mutate"]:
            result += "\n" + mutate(Path(__file__))
        print(result)
        return 0
    except Reject as exc:
        print(("KILL:" if child else "REJECT:") + str(exc))
        return 13


if __name__ == "__main__":
    sys.exit(main())
