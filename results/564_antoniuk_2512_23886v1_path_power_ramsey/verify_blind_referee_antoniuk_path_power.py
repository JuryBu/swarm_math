"""Standalone exact audit; default runs full mathematics, --mutate tests physical copies."""
import hashlib
import itertools
import os
import random
import subprocess
import sys
import tempfile
from collections import Counter
from fractions import Fraction as F
from pathlib import Path


def ck(cond, msg):
    if not cond:
        raise ValueError("AUDIT " + msg)


def c2(z):
    return z * (z - 1) // 2  # M01


def old(k, m, x):
    return F(c2(x) + c2(m - k * x + 1), x)  # M02


def g(k, m, t):
    a, b = divmod(t, k)
    intern = k * c2(a) + b * a  # M03
    bridge = k * c2(m - t + 1)  # M04
    return F(intern + bridge, t)  # M05


def sign(k, m, t):
    a = t // k
    return t * (t + 1) + a * (a + 1) - m * (m + 1)  # M06


def best(k, m):
    return min(range(k, m + 1), key=lambda t: g(k, m, t))


def word(k, t):
    a, b = divmod(t, k)
    ls = [a] * (k - b) + [a + 1] * b  # M07
    return tuple(j % (k + 1) for j in range(k * (k + 1)) for unused in range(ls[j % k]))  # M08


def edge_counts(w, k, m):
    v = [0] * (k + 1)
    e = [0] * (k + 1)
    for j, col in enumerate(w):
        v[col] += 1
        for i in range(max(0, j - m), j):  # M09
            e[col] += int(w[i] == col)
    return v, e


def explicit():
    w = tuple(map(int, "011200122"))
    ck([old(2, 3, j) for j in (1, 2, 3)] == [1, F(1, 2), 2], "integer-run values")
    for n in (1, 2, 5, 19):
        v, e = edge_counts(w * n, 2, 3)
        ck(v == [3 * n] * 3 and e == [n] * 3, "counterexample per class")
        ck(all(2 * E - V == -n for E, V in zip(e, v)), "equal deficits")


def periodic(k, m):
    t = best(k, m)
    price = g(k, m, t)
    ck(t == next(z for z in range(k, m + 1) if sign(k, m, z) >= 0), "sign test")
    a, b = divmod(t, k)
    r = m - t
    ck(0 <= r <= a and 2 * t + a >= m, "nonadjacent exclusion")
    for z in range(k, m):
        delg = g(k, m, z + 1) - g(k, m, z)
        ck(F(2 * z * (z + 1), k) * delg == sign(k, m, z), "grid difference")
    w = word(k, t)
    ck(len(w) == (k + 1) * t, "period length")
    v, e = edge_counts(w, k, m)
    v2, e2 = edge_counts(w + w, k, m)
    ck(v == [t] * (k + 1) and all(z == 2 * t for z in v2), "period counts")
    ck(all(F(y - x, t) == price for x, y in zip(e, e2)), "infinite counts by subtraction")
    ck(0 <= sum(e2) - 2 * sum(e) <= c2(m + 1), "finite boundary")
    return t


def grid_tables(short):
    n = 0
    kk = range(2, 5 if short else 10)
    for k in kk:
        for m in range(k + 1, k + (9 if short else 32)):
            periodic(k, m)
            n += 1
    return n


def pell1(m, a):
    return 9 * m + 20 * a + 14, 4 * m + 9 * a + 6  # M10


def pell2(m, a):
    return 9 * m + 20 * a + 4, 4 * m + 9 * a + 2  # M11


def pells(n):
    large = 0
    for typ, (m, a) in enumerate(((5, 2), (2, 1)), 1):
        for j in range(n):
            target = m * (m + 1)
            large = max(large, target.bit_length())
            if typ == 1:
                ck(target == 5 * a * (a + 1), "first norm")
                t = 2 * a + 1  # M12
                ck(2 * a + 1 <= m <= 3 * a + 1, "bridge range")
                ck(old(2, m, a) == old(2, m, a + 1), "integer tie")
                ck(old(2, m, a) - g(2, m, t) == F(1, t), "strict discrete improvement")
                nxt = pell1(m, a)
            else:
                ck(target == 5 * a * a + 1, "second norm")
                t = 2 * a  # M13
                ck(5 * a * a < target < 5 * (a + 1) ** 2, "noninteger stationary point")
                ck(old(2, m, a) == g(2, m, t), "exact match")
                ck(old(2, m, a) < old(2, m, a + 1), "right integer test")
                if a > 1:
                    ck(old(2, m, a) < old(2, m, a - 1), "left integer test")
                nxt = pell2(m, a)
                if j == 0:
                    ck(nxt == (42, 19), "Pell seed")
            ck(sign(2, m, t) > 0 and sign(2, m, t - 1) < 0, "strict grid bracket")
            ck(nxt[0] > m and nxt[1] > a, "recurrence growth")
            m, a = nxt
    return large


def marked_edges(w, m):
    return sum(w[max(0, i - m):i].count("1") for i, z in enumerate(w) if z == "1")  # M14


def normalize(w, m, hits):
    lead = len(w) - len(w.lstrip("0"))
    x, y = [], []
    for z, group in itertools.groupby(w[lead:]):
        amt = len(list(group))
        if z == "1":
            x.append(amt)
            y.append(0)
        else:
            y[-1] = amt
    prev = marked_edges(w, m)
    orig = w.count("1")

    def state(stage):
        nonlocal prev
        s = "0" * lead + "".join("1" * a + "0" * b for a, b in zip(x, y))
        ck(len(x) == len(y) and len(s) == len(w) and s.count("1") == orig, "conservation " + stage)
        ck(all(a > 0 for a in x) and all(b >= 0 for b in y), "positive active runs")
        new = marked_edges(s, m)
        ck(new <= prev, "step energy " + stage)
        prev = new
        hits[stage] += 1

    def fixed(upto):
        for j in range(upto):
            ck(1 <= x[j] <= m, "fixed run")
            if j + 1 < len(x):
                ck(y[j] <= m and x[j] + y[j] >= m, "fixed left")
            if j + 2 < len(x):
                ck(y[j] + x[j + 1] >= m, "fixed right")

    i = 0
    while i < len(x):
        if x[i] > m:
            if i + 1 == len(x):
                x.append(0)
                y.append(0)
                hits["terminal split"] += 1
            while x[i] > m:
                x[i] -= 1  # M15
                x[i + 1] += 1
                state("push")
        while i + 1 < len(x):
            if y[i] > m:
                u = y[i] - m  # M16
                y[i] -= u
                y[i + 1] += u
                state("trim")
            if x[i] + y[i] >= m:
                break
            u = min(m - x[i] - y[i], x[i + 1])  # M17
            x[i] += u
            x[i + 1] -= u
            if x[i + 1] == 0:
                x.pop(i + 1)
                y[i] += y.pop(i + 1)
                state("exhaust marks")
            else:
                state("pull")
                break
        while i + 2 < len(x) and y[i] + x[i + 1] < m:
            u = min(m - y[i] - x[i + 1], y[i + 1])  # M18
            y[i] += u
            y[i + 1] -= u
            if y[i + 1] == 0:
                x[i + 1] += x.pop(i + 2)
                y[i + 1] = y.pop(i + 2)
                if x[i + 1] > m:
                    hits["oversize merge"] += 1
                state("exhaust blanks")
            else:
                state("slide")
                break
        i += 1
        fixed(i)
        ck(i <= orig, "advances charged to distinct marks")
    if x:
        ck(prev >= sum(c2(a) + c2(max(1, m - b + 1)) for a, b in zip(x, y)) - m * (m + 1), "drop two")
        exact = sum(c2(z) for z in x)
        for j in range(len(x) - 2):
            tri = sum(1 for p in range(x[j]) for q in range(x[j + 1]) if p + q + y[j] < m)
            ck(tri == c2(m - y[j] + 1), "complete triangle")
            exact += tri
        ck(prev >= exact, "dropped disjoint edges")
    return prev


def norms(short):
    h = Counter()
    n = 0
    for m in range(1, 7):
        for L in range(1, 7 if short else 12):
            for word0 in itertools.product("01", repeat=L):
                w = "".join(word0)
                normalize(w, m, h)
                n += 1
    rng = random.Random(753905)
    for j in range(45 if short else 900):
        m = rng.randrange(3, 13)
        w = "".join(rng.choice("01") * rng.randrange(1, 12) for i in range(21))
        normalize(w, m, h)
        n += 1
    for m, w in ((8, "11111111010011111111101"), (5, "110100001"), (3, "111111111"), (4, "0111001001")):
        normalize(w, m, h)
        n += 1
    for stage in ("push", "terminal split", "trim", "pull", "exhaust marks", "exhaust blanks", "slide",
                  "oversize merge"):
        ck(h[stage] > 0, "exercise " + stage)
    return n, sorted(h.items())


def canon(z):
    names = {}
    return tuple(names.setdefault(a, len(names)) for a in z)


def automaton(k, m):
    states = sorted({canon(z) for z in itertools.product(range(k + 1), repeat=m)})
    lab = {s: i for i, s in enumerate(states)}
    inc = [[] for s in states]
    arcs = []
    for i, s in enumerate(states):
        for col in range(min(k, max(s) + 1) + 1):
            j = lab[canon(s[1:] + (col,))]  # M19
            wt = s.count(col)  # M20
            inc[j].append((i, wt))
            arcs.append((i, j, wt))
    return inc, arcs


def karp(inc):
    n = len(inc)
    big = 10 ** 9
    row = [big] * n
    row[0] = 0
    hist = [row]
    for d in range(n):
        row = [min(row[i] + w for i, w in incoming) for incoming in inc]
        hist.append(row)
    ratios = []
    for i in range(n):
        if row[i] >= big:
            continue
        hi, den = -big, 1
        for d, prev in enumerate(hist[:-1]):
            if prev[i] >= big:
                continue
            num, denom = row[i] - prev[i], n - d  # M21
            if num * den > hi * denom:
                hi, den = num, denom
        ratios.append(F(hi, den))
    return min(ratios)  # M22


def dual(inc, arcs, val):
    n = len(inc)
    pot = [0] * n
    p, q = val.numerator, val.denominator
    scaled = [(i, j, q * w - p) for i, j, w in arcs]  # M23
    for step in range(n):
        changed = False
        for i, j, w in scaled:
            cand = pot[i] + w  # M24
            if cand < pot[j]:
                pot[j] = cand
                changed = True
        if not changed:
            break
    ck(not changed, "no negative cycle")
    ck(all(w + pot[i] - pot[j] >= 0 for i, j, w in scaled), "dual feasibility")
    # Kahn deletion searches for a tight directed cycle independent of the run construction.
    indeg = [0] * n
    adj = [[] for d in pot]
    for i, j, w in scaled:
        if w + pot[i] == pot[j]:
            adj[i].append(j)
            indeg[j] += 1
    todo = [i for i in range(n) if not indeg[i]]
    done = 0
    while todo:
        i = todo.pop()
        done += 1
        for j in adj[i]:
            indeg[j] -= 1
            if not indeg[j]:
                todo.append(j)
    ck(done < n, "tight-cycle upper witness")
    return hashlib.sha256(",".join(map(str, pot)).encode()).hexdigest()[:16]


def optimal(short):
    pairs = [(2, m) for m in range(3, 9)] + [(3, m) for m in range(4, 7)]
    lines = []
    for k, m in (pairs[:3] if short else pairs):
        inc, arcs = automaton(k, m)
        val = karp(inc)
        ck(val == g(k, m, best(k, m)), "independent optimum")
        lines.append((k, m, len(inc), len(arcs), str(val), dual(inc, arcs, val)))
    return lines


def countwindows(w, m):
    total = 0
    for j in range(len(w) - m):
        a = w[j:j + m + 1]
        total += sum(c2(a.count(i)) for i in set(a))  # M25
    return total


def finite(short):
    cnt = 0
    for k, m in ((2, 3), (2, 4), (3, 4)):
        L = 5 if short else 8
        t = best(k, m)
        p = g(k, m, t)
        for w in itertools.product(range(k + 1), repeat=L):
            v, e = edge_counts(w, k, m)
            total = sum(e)
            if k == 2 and m == 3:
                windows = countwindows(w, m)
                ck(L - 3 <= windows <= 3 * total, "four-windows")
            if w[0] == w[1] == 0:
                ww = tuple((col + z) % (k + 1) for z in range(k + 1) for col in w)  # M26
                v2, e2 = edge_counts(ww, k, m)
                ck(v2 == [L] * (k + 1), "cyclic balance")
                delta = sum(e2) - (k + 1) * total
                ck(0 <= delta <= k * c2(m + 1), "cut accounting")
            for V, E in zip(v, e):
                if (k + 1) * V >= L:
                    ck(E >= p * V - m * (m + 1), "subset bound")
            cnt += 1
    return cnt


def random_obstruction(short):
    cnt = 0
    for k, m in ((2, 3), (2, 5), (3, 9), (4, 53)):
        val = g(k, m, best(k, m))
        for mu in (F(1, 19), F(7, 29), F(3)):
            d = F(1, val) + mu  # M27
            loss = m * (m + 1)
            vmin = (d * loss) // (mu * val) + 1  # M28
            L = (k + 1) * vmin
            eps = F(1, 8 * (k + 1) * (L + 1))
            for n in (100 * eps.denominator + 3, 1003 * eps.denominator - 1):
                exc = -((-2 * eps * n) // 1)  # M29
                ck(exc - 1 < 2 * eps * n <= exc, "exception rounding")
                parts = [n // (k + 1) + int(j < n % (k + 1)) for j in range(k + 1)]
                ck(sum(parts) == n and all(exc < s for s in parts), "exception sets fit")
                ck(n - max(parts) + exc >= (F(k, k + 1) + eps) * n, "host minimum degree")
                W = (k + 1) * exc
                ck(n - W > (L - 1) * W, "cyclic deletion bound")
            for v in (vmin, vmin + 1, L):
                ex = v - d * (val * v - loss)  # M30
                ck(ex < 0 and val * v > loss, "first moment sign")
                ck(ex == d * loss - mu * val * v, "exponent expansion")
            cnt += 1
    return cnt


def suite(short):
    explicit()
    grids = grid_tables(short)
    bits = pells(8 if short else 241)
    finite_n = finite(short)
    rand = random_obstruction(short)
    rows = optimal(short)
    nw, nh = norms(short)
    if not short:
        print("G grids", grids, "Pell pairs", 482, "maximum product bits", bits)
        print("finite full colourings", finite_n, "obstruction triples", rand)
        print("normalized words", nw, "events", nh)
        for row in rows:
            print("k m states arcs optimum potentialSHA256prefix:", *row)


def mutate():
    changes = (
        ("z - 1", "z + 1"), ("k * x + 1", "k * x"), ("b * a", "b * (a + 1)"),
        ("m - t + 1", "m - t"), ("bridge, t", "bridge, t + 1"), ("a * (a + 1)", "a * a"),
        ("(k - b)", "(k - b + 1)"), ("j % (k + 1)", "j % k"), ("j - m", "j - m + 1"),
        ("20 * a", "19 * a"), ("9 * a + 2", "9 * a + 3"), ("2 * a + 1", "2 * a"),
        ("2 * a", "2 * a + 1"), ("i - m", "i - m + 1"), ("-= 1", "-= 2"),
        ("y[i] - m", "y[i] - m - 1"), ("m - x[i] - y[i]", "m - x[i] - y[i] - 1"),
        ("m - y[i] - x[i + 1]", "m - y[i] - x[i + 1] - 1"), ("s[1:] + (col,)", "(col,) + s[1:]"),
        ("s.count(col)", "s.count(col) + 1"), ("n - d", "n - d + 1"), ("min(ratios)", "max(ratios)"),
        ("q * w - p", "q * w + p"), ("pot[i] + w", "pot[i] - w"),
        ("for i in set(a)", "for i in set(a) if i != 0"), ("(col + z)", "(col + 2 * z)"),
        ("+ mu", "- mu"), (" + 1", " + 0"), ("-((-2 * eps * n) // 1)", "(2 * eps * n) // 1"),
        ("v - d", "v + d"),
    )
    src = Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    flags = ["-B", "-S"]
    opt = sys.flags.optimize
    ck(opt in (0, 1) and sys.flags.no_site and sys.dont_write_bytecode, "physical parent flags")
    if opt:
        flags.append("-O")
    with tempfile.TemporaryDirectory() as tmp:
        for ix, (a, b) in enumerate(changes, 1):
            tag = "  # M%02d\n" % ix
            pos = [j for j, s in enumerate(src) if s.endswith(tag)]
            ck(len(pos) == 1, "mutation target")
            j = pos[0]
            ck(src[j].count(a) == 1, "mutation match " + tag.strip())
            dest = list(src)
            dest[j] = dest[j].replace(a, b)
            ck(sum(i != j for i, j in zip(src, dest)) == 1, "single physical line")
            name = Path(tmp).joinpath("mut%02d.py" % ix)
            name.write_bytes("".join(dest).encode("ascii"))
            cmd = [sys.executable] + flags + [str(name), "--child", str(opt)]
            p = subprocess.run(cmd, capture_output=True, timeout=90)
            ck(p.returncode == 7 and not p.stderr and p.stdout.startswith(b"KILLED AUDIT "),
               "mutant %02d not killed as intended: %s %r %r" % (ix, p.returncode, p.stdout, p.stderr))
            print("M%02d" % ix, p.stdout.decode("ascii").strip())
    print("physical mathematical mutants killed", len(changes))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if len(sys.argv) == 3 and sys.argv[1] == "--child":
        ck(sys.flags.no_site and sys.dont_write_bytecode and sys.flags.optimize == int(sys.argv[2]), "child flags")
        try:
            suite(True)
        except ValueError as ex:
            if not str(ex).startswith("AUDIT "):
                raise
            print("KILLED", ex)
            return 7
        return 0
    if sys.argv[1:] == ["--mutate"]:
        suite(True)
        mutate()
    elif not sys.argv[1:]:
        suite(False)
    else:
        raise SystemExit("Unknown mode")
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
