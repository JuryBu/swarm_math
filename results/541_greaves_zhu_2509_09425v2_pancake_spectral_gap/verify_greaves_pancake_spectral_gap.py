"""Exact colored-prefix spectral diagnostics. Options: --blocks, --fast, --mutate."""
import ast
import hashlib
import itertools
import math
import subprocess
import sys
import tempfile
from functools import reduce
from pathlib import Path


class MathFailure(Exception):
    pass


def need(test, message):
    if not test:
        raise MathFailure(message)


def rev(p, k):
    return p[:k][::-1] + p[k:]


def pos(p, k):
    return k + 1 - p if p <= k else p


def charpoly(neighbors, starts):
    # Weighted walks, traces, then Newton identities (monic coefficients, high first).
    n = len(neighbors)
    traces = [0] * (n + 1)
    for j, w in starts:
        vec = [int(i == j) for i in range(n)]
        for t in range(1, n + 1):
            vec = [sum(a * vec[h] for h, a in row) for row in neighbors]
            traces[t] += w * vec[j]
    coeff = [1]
    for k in range(1, n + 1):
        val = -sum(coeff[i] * traces[k - i] for i in range(k))
        need(val % k == 0, "Newton division")
        coeff.append(val // k)
    return coeff


def strip(p):
    i = 0
    while i < len(p) and not p[i]:
        i += 1
    return p[i:]


def prim(p):
    p = strip(p)
    d = reduce(math.gcd, p, 0)
    return [v // d for v in p] if p else []


def prem(a, b):
    while len(a) >= len(b):
        z = len(a) - len(b)
        den, num = b[0], a[0]
        a = prim([x * den - y * num for x, y in zip(a, b + [0] * z)])
    return a


def gcdpoly(a, b):
    while b:
        a, b = b, prem(a, b)
    a = prim(a)
    return [x * (1 if a[0] > 0 else -1) for x in a]


def div(a, b):
    out = []
    while len(a) >= len(b):
        q, r = divmod(a[0], b[0])
        need(r == 0, "nonintegral polynomial division")
        out.append(q)
        a = [x - q * y for x, y in zip(a, b)] + a[len(b):]
        a = a[1:]
    need(not any(a), "polynomial remainder")
    return out


def above(p, num, den):
    # Descartes on p(x+num/den); all roots real, hence equality with multiplicities.
    a = [1]
    power = 1
    for c in p[1:]:
        b = [0] * (len(a) + 1)
        for j, x in enumerate(a):
            b[j] += x * num
            b[j + 1] += x * den
        power *= den
        b[0] += c * power
        a = b
    signs = [v > 0 for v in a if v]
    return sum(u != v for u, v in zip(signs, signs[1:]))



def sturm_above(p, num, den):
    if len(p) <= 1:
        return 0
    der = [a * (len(p) - i - 1) for i, a in enumerate(p[:-1])]
    p = div(p, gcdpoly(p, der))
    der = [a * (len(p) - i - 1) for i, a in enumerate(p[:-1])]
    chain = [p, der]
    while len(chain[-1]) > 1:
        b = chain[-1]
        b = b if b[0] > 0 else [-v for v in b]
        r = prem(chain[-2], b)
        need(bool(r), "squarefree Sturm chain")
        chain.append([-v for v in r])
    left, right = [], []
    for q in chain:
        v, powden = q[0], 1
        for a in q[1:]:
            powden *= den
            v = num * v + a * powden
        if v:
            left.append(v > 0)
        right.append(q[0] > 0)
    return sum(a != b for a, b in zip(left, left[1:])) - sum(a != b for a, b in zip(right, right[1:]))


def check_bonds(m, n):
    def flip(deck, k, sign):
        head = tuple((h, (s + sign) % m) for h, s in reversed(deck[:k]))
        return head + deck[k:]
    def compress(deck, i):
        left, right = deck[i:i + 2]
        a, b = sorted((left, right))
        bit = (int(left == b) + a[1]) % 2
        name = (a[0], b[0], (b[1] - a[1]) % m, bit)
        return name, deck[:i] + (a,) + deck[i + 2:]
    signs = (1,) if m == 2 else (1, -1)
    for p in itertools.permutations(range(n)):
        for colors in itertools.product(range(m), repeat=n):
            deck = tuple(zip(p, colors))
            move_counts = {}
            bond_count = 0
            for i in range(n - 1):
                bond_count += 1
                name, smaller = compress(deck, i)
                for k in range(1, n + 1):
                    if k == i + 1:
                        continue
                    for sign in signs:
                        j = i if k <= i else k - i - 2
                        new, short = compress(flip(deck, k, sign), j)
                        need(name == new, "bond label")
                        need(short == flip(smaller, k - int(k > i + 1), sign), "compressed move")
                        move_counts[(k, sign)] = move_counts.get((k, sign), 0) + 1
            bond_count += 1
            bottom = deck[-1]
            for k in range(1, n):
                for sign in signs:
                    need(flip(deck, k, sign)[-1] == bottom, "bottom bond")
                    move_counts[(k, sign)] = move_counts.get((k, sign), 0) + 1
            need(bond_count == n, "bonds per deck")
            need(len(move_counts) == n * len(signs), "directed moves per deck")
            need(all(c == n - 1 for c in move_counts.values()), "retained bonds per directed move")


def blocks(m, n):
    ps = list(itertools.permutations(range(n)))
    pi = {p: j for j, p in enumerate(ps)}
    table = {2: (1, -1), 3: (2, -1, -1), 4: (2, 0, -2, 0), 6: (2, 1, -1, -2, -1, 1)}
    seen = set()
    for r in itertools.combinations_with_replacement(range(m), n):
        if r in seen:
            continue
        orb = {r}
        if m == 5:
            orb = {tuple(sorted(k * v % m for v in r)) for k in range(1, m)}
        seen |= orb
        count = sum(math.factorial(n) // math.prod(math.factorial(s.count(t)) for t in set(s)) for s in orb)
        lift = m == 5 and any(r)
        layers = 5 if lift else 1
        rows = []
        first = {}
        for idx, p in enumerate(ps):
            word = tuple(r[h] for h in p)
            first.setdefault(word, idx * layers)
            for j in range(layers):
                row = {}
                s = 0
                for k in range(1, n + 1):
                    s = (s + word[k - 1]) % m
                    h = pi[rev(p, k)] * layers
                    if lift:
                        for sign in (-1, 1):
                            y = h + (j + sign * s) % m
                            need(0 <= y < len(ps) * layers, "layer index bound")
                            row[y] = row.get(y, 0) + 1
                    else:
                        val = table[m][s] if m != 5 else 2
                        row[h] = row.get(h, 0) + val
                rows.append(tuple(row.items()))
        starts = [(j, len(rows) // len(first)) for j in first.values()]
        pol = charpoly(rows, starts)
        if not any(r):
            plain = pol
        if lift:
            pol = div(pol, plain)
            need(count % 4 == 0, "Galois orbit")
            count //= 4
        yield r, count, pol


def quotient(m, n):
    rows = []
    for h in range(m):
        for p in range(1, n + 1):
            row = {}
            for k in range(1, n + 1):
                for s in ((1,) if m == 2 else (1, -1)):
                    j = (h + s * int(k >= p)) % m * n + pos(p, k) - 1
                    row[j] = row.get(j, 0) + 1
            rows.append(tuple(row.items()))
    return charpoly(rows, [(p, m) for p in range(n)])


def signed(n):
    labels = range(1, n + 1)
    for ix in labels:
        z = [int(i == ix) for i in range(n + 1)]
        b = [0] + [(n - j) * z[j] - sum(z[n + 1 - j:]) for j in labels]
        def t(v, p, q):
            need(1 <= p <= n and 1 <= q <= n, "signed index bound")
            return -v[n + 1 - min(p, q)] + (1 if p > q else -1) * v[abs(p - q)]
        for p, q in itertools.permutations(labels, 2):
            w = sum((-1 if k >= p else 1) * t(z, pos(p, k), pos(q, k)) for k in labels)
            need(w == t(b, p, q), "signed intertwiner")
    for p, q in itertools.combinations(labels, 2):
        lf, lg = n * int(q == p + 1), n * int(p == 1)
        for k in labels:
            a, b = sorted((pos(p, k), pos(q, k)))
            sgn = -1 if p <= k < q else 1
            lf -= sgn * int(b == a + 1)
            lg -= sgn * int(a == 1)
        need(lf == int(q == p + 1) + int(p == 1), "adjacent action")
        need(lg == n * int(p == 1), "top action")


def fast():
    need(sturm_above([1, -4, 5, -2], 1, 1) == 1, "repeated Sturm root")
    for n in range(2, 9):
        signed(n)
    check_bonds(2, 3)
    need(div([1, -3, 2], [1, -1]) == [1, -2], "quotient")
    need(gcdpoly([1, -3, 2], [1, 0, -1]) == [1, -1], "gcd")
    need(above([1, -3, 2], 3, 2) == 1 and above([1, -3, 2], 1, 1) == 1, "real-root count")
    need(rev((1, 3, 2, 4), 3) == (2, 3, 1, 4), "prefix")
    need(quotient(2, 2) == [1, -2, -2, 4, 0], "natural degree four")
    q = quotient(6, 2)
    b = list(blocks(6, 2))
    need(sum(w * (len(p) - 1) for _, w, p in b) == 72, "dimension 72")
    need(any(r == (1, 5) and p == [1, -2, -3] for r, _, p in b), "mixed witness")
    need(above(div(q, [1, -4]), 3, 1) == 0 and not (len(gcdpoly(q, [1, -3])) > 1), "strict")
    b = list(blocks(5, 2))
    need(sum(w * (len(p) - 1) for _, w, p in b) == 50, "dimension 50")
    out = repr([(r, w, p) for r, w, p in b]).encode("ascii")
    seal5 = "0ef4c31eb63d7fc00427ef677acea5edf5cdca686172f9268650d4445031a37b"
    need(hashlib.sha256(out).hexdigest() == seal5, "rank two pentagonal certificate")
    for m in (2, 3, 4, 6):
        b = list(blocks(m, 3))
        out = repr([(r, w, p) for r, w, p in b]).encode("ascii")
        need(hashlib.sha256(out).hexdigest() == SEALS[m], "rank three block certificate")


SEALS = {
    2: "027026c284c06369b116cebb1962f13596cb2c693ad218b07f0a0b4e7b1134ee",
    3: "c34d3919f258073ed7d35f469ac92a6e4adaed44470a1cfbdf5df5d23612e432",
    4: "3058aa6e715ad3db288f00f0dc95b7f50eedc4663cb79718b86859c8d22e132e",
    6: "3c7cd838804bba73aa0f6f70b35091e943b7d473e2d9755cdc3030e6527edea2",
}


def lab(m, n, dump):
    deg = n if m == 2 else 2 * n
    q = quotient(m, n)
    nong = div(q, [1, -deg])
    if dump:
        print("quotient", m, n, q)
    den = 4096
    lo, hi = 0, deg * den
    while hi - lo > 1:
        mid = (hi + lo) // 2
        if above(nong, mid, den) > 0:
            lo = mid
        else:
            hi = mid
    need(sturm_above(nong, lo, den) >= 1 and sturm_above(nong, hi, den) == 0, "Sturm Q isolation")
    dim, num, foreign = 0, 0, 0
    seal = hashlib.sha256()
    for r, w, p in blocks(m, n):
        num += 1
        dim += w * (len(p) - 1)
        data = repr((r, w, p)).encode("ascii")
        seal.update(data + b"\n")
        if dump:
            print(r, w, p)
        b = p
        while len(b) > 1:
            g = gcdpoly(b, q)
            if len(g) <= 1:
                break
            b = div(b, g)
        roots = above(b, lo, den)
        need(bool(roots) == bool(sturm_above(b, lo, den)), "Sturm block isolation")
        foreign += w * roots
        if m == 6 and n == 2:
            need(above(b, 3, 1) == 0, "Gu upper bound")
    need(dim == m ** n * math.factorial(n), "all regular dimensions")
    need(bool(foreign) == (m == 6 and n == 2), "comparison")
    print("m=%d n=%d dim=%d blocks=%d Q2=(%d,%d]/%d outside=%d sha=%s"
          % (m, n, dim, num, lo, hi, den, foreign, seal.hexdigest()))
    return lo, hi


def mutate():
    src = Path(__file__).read_bytes()
    need(b"\r" not in src, "CR byte present")
    text = src.decode("ascii")
    rows = text.splitlines()
    need(max(len(line) for line in rows) <= 115, "max line length exceeded")
    tree = ast.parse(text, filename=str(__file__))
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Div, ast.Assert)), "forbidden AST node")
        if isinstance(node, ast.Constant):
            need(not isinstance(node.value, float), "float constant forbidden")
    mutants = []
    for k, line in enumerate(rows):
        if line.startswith("def mutate"):
            break
        if " #!" in line:
            continue
        for old, new in CHANGES:
            if old in line:
                mutants.append((k, line.replace(old, new, 1)))
                break
    need(len(mutants) >= 30, "mutation count")
    opt = int(sys.flags.optimize)
    cmd_base = [sys.executable, "-B", "-S"] + ["-O"] * opt
    with tempfile.TemporaryDirectory() as tmp:
        dest = Path(tmp).joinpath("mutant.py")
        for k, edited in mutants:
            lines = rows[:]
            lines[k] = edited
            dest.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            cmd = cmd_base + [str(dest), "--fast", "--child-opt=%d" % opt]
            try:
                r = subprocess.run(cmd, capture_output=True, timeout=12)
            except subprocess.TimeoutExpired:
                need(False, "timeout line %d" % (k + 1))
            need(r.returncode == 73 and r.stdout.startswith(b"MATH-KILL:") and not r.stderr,
                 "non-math kill line %d rc=%d" % (k + 1, r.returncode))
    print("physical mathematical mutants killed: %d/%d" % (len(mutants), len(mutants)))


CHANGES = (
    ("p[:k][::-1]", "p[:k]"),
    ("k + 1 - p if", "k - p if"),
    ("int(i == j)", "int(i != j)"),
    ("traces[t] +=", "traces[t] -="),
    ("val = -sum", "val = sum"),
    ("coeff.append(val // k)", "coeff.append(val // k + 1)"),
    ("q, r = divmod(a[0], b[0])", "q, r = divmod(a[0] + 1, b[0])"),
    ("out.append(q)", "out.append(-q)"),
    ("b[j] += x * num", "b[j] -= x * num"),
    ("b[j + 1] += x * den", "b[j + 1] -= x * den"),
    ("power *= den", "power *= -den"),
    ("sum(u != v for", "sum(u == v for"),
    ("2: (1, -1)", "2: (1, 1)"),
    ("k * v % m", "(k + v) % m"),
    ("count = sum(", "count = 1 + sum("),
    ("m == 5 and any(r)", "m == 5 and not any(r)"),
    ("layers = 5 if lift", "layers = 4 if lift"),
    ("r[h] for h in p", "r[0] for h in p"),
    ("s + word[k - 1]", "s - 2 * word[k - 1]"),
    ("pi[rev(p, k)] * layers", "pi[p] * layers"),
    ("j + sign * s", "j + sign + s"),
    ("row.get(y, 0) + 1", "row.get(y, 0) + 2"),
    ("table[m][s] if", "table[m][0] if"),
    ("row.get(h, 0) + val", "row.get(h, 0) - val"),
    ("count //= 4", "count //= 2"),
    ("s * int(k >= p)", "s * int(k > p)"),
    ("row.get(j, 0) + 1", "row.get(j, 0) + 2"),
    ("(n - j) * z[j]", "(n - j + 1) * z[j]"),
    ("return -v[n + 1", "return v[n + 1"),
    ("-1 if k >= p else 1", "-1 if k > p else 1"),
    ("n * int(q == p + 1)", "n * int(q == p)"),
    ("-1 if p <= k < q", "-1 if p < k < q"),
    ("lf -= sgn", "lf += sgn"),
    ("lg -= sgn", "lg -= 1"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    for arg in sys.argv[1:]:
        if arg.startswith("--child-opt="):
            want = int(arg.split("=", 1)[1])
            need(int(sys.flags.optimize) == want, "child optimize flag mismatch")
    try:
        fast()
        if "--mutate" in sys.argv:
            mutate()
        elif "--fast" not in sys.argv:
            for m in (2, 4, 6):
                check_bonds(m, 3)
            print("bond compression: all internal retained moves m=2,4,6 n=3")
            for m, size in ((2, 5), (3, 4), (4, 3), (5, 3), (6, 2)):
                last = None
                for n in range(2, size + 1):
                    lo, hi = lab(m, n, "--blocks" in sys.argv)
                    degree = n if m == 2 else 2 * n
                    a, b = 4096 * degree - hi, 4096 * degree - lo
                    if last is not None:
                        need(a > last, "finite quotient gap monotonicity")
                    last = b
        print("PASS (finite checks, not an asymptotic proof)")
        return 0
    except MathFailure as exc:
        print("MATH-KILL: %s" % exc)
        return 73


if __name__ == "__main__":
    sys.exit(main())
