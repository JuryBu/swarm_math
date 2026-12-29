from collections import Counter, defaultdict, deque
from fractions import Fraction as F
from pathlib import Path
import ast
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
O = (0, 0)
GS = ("jump", "ladder", "dihedral", "twist")


def check(ok, why):
    if not ok:
        raise ValueError(why)


def nb(g, x):
    n, k = x
    if g == "jump":
        return [(n + d, 0) for d in (-2, -1, 1, 2)]  # m01
    if g == "ladder":
        return [(n - 1, k), (n + 1, k), (n, 1 - k)]  # m02
    if g == "dihedral":
        return [(n - 1, 0), (n + 1, 0)]
    h = pow(2, n % 4, 5)  # m03
    return [(n - 1, k), (n + 1, k), (n, (k - h) % 5), (n, (k + h) % 5)]


def dist(g, x):
    n, k = x
    if g == "jump":
        return (abs(n) + 1) // 2  # m04
    if g == "dihedral":
        return abs(n)  # m05
    if g == "ladder":
        return abs(n) + k  # m06
    if n:
        return abs(n) + int(k != 0)  # m07
    return min(k, 5 - k)  # m08


def size(g, r):
    if r == 0:
        return 1
    if g == "jump":
        return 4 * r + 1  # m09
    if g == "dihedral":
        return 2 * r + 1  # m10
    if g == "ladder":
        return 4 * r  # m11
    return 5 if r == 1 else 10 * r - 3  # m12


def bfs(g, r):
    d = {O: 0}
    q = deque([O])
    while q:
        x = q.popleft()
        if d[x] >= r:
            continue
        for y in nb(g, x):
            if y not in d:
                d[y] = d[x] + 1
                q.append(y)
    return d


def c(g, x, y, l):
    return F(1, l ** min(dist(g, x), dist(g, y)))  # m13


def move(g, x, l):
    ns = nb(g, x)
    w = [l if dist(g, y) < dist(g, x) else 1 for y in ns]  # m14
    return [(y, F(v, sum(w))) for y, v in zip(ns, w)]


def solve(a, b):
    n = len(b)
    w = [[F(t) for t in row] + [F(tar)] for row, tar in zip(a, b)]
    for i in range(n):
        j = next(j for j in range(i, n) if w[j][i])
        w[i], w[j] = w[j], w[i]
        w[i] = [F(z, w[i][i]) for z in w[i]]  # m15
        for j in range(n):
            if i != j and w[j][i]:
                p = w[j][i]
                w[j] = [x - p * y for x, y in zip(w[j], w[i])]  # m16
    return [row[-1] for row in w]


def escape(g, r, l):
    bs = bfs(g, r)
    inner = sorted(x for x, a in bs.items() if 0 < a < r)
    a, b = [], []
    for x in inner:
        ps = dict(move(g, x, l))
        a.append([int(x == y) - ps.get(y, 0) for y in inner])  # m17
        b.append(sum(p for y, p in ps.items() if bs[y] == r))  # m18
    h = dict(zip(inner, solve(a, b)))
    return sum(p * h.get(y, int(bs[y] == r)) for y, p in move(g, O, l))  # m19


def schur(g, r, l):
    bs = bfs(g, r)
    xs = sorted((x for x in bs if bs[x] < r), key=lambda x: -bs[x])
    # Ground the entire last sphere. Eliminate one layer at a time (block Schur transfer).
    a = {(x, y): -c(g, x, y, l) for x in xs for y in nb(g, x) if bs[y] < r}
    for x in xs:
        a[x, x] = sum(c(g, x, y, l) for y in nb(g, x))  # m20
    for i, x in enumerate(xs[:-1]):
        js = [y for y in xs[i + 1:] if a.get((y, x), 0)]
        for u in js:
            for v in js:
                a[u, v] = a.get((u, v), 0) - F(a[u, x] * a[x, v], a[x, x])  # m21
    return a[O, O]  # m22


def range_dp(g, steps, l, q):
    d = {(O, frozenset([O])): F(1)}
    for _ in range(steps):
        e = defaultdict(F)
        for (x, seen), mass in d.items():
            for y, p in move(g, x, l):
                e[y, seen | {y}] += p * mass  # m23
        d = e
    return sum(F(w, q ** len(seen)) for (x, seen), w in d.items() if x == O)  # m24


def switches(states, x, w, mod):
    for lamps, mass in states.items():
        for s in w:
            arr = dict(lamps)
            arr[x] = (arr.get(x, 0) + s) % mod  # m25
            if not arr[x]:
                del arr[x]
            yield tuple(sorted(arr.items())), F(mass, len(w))


def lamps_dp(g, steps, l, w, mod):
    d = {(O, ()): F(1)}
    for _ in range(steps):
        e = defaultdict(F)
        for (x, lamps), mass in d.items():
            for a, z in switches({lamps: mass}, x, w, mod):
                for y, p in move(g, x, l):
                    for b, t in switches({a: z * p}, y, w, mod):
                        e[y, b] += t  # m26
        d = e
    check(sum(d.values()) == 1, "lamp mass")
    return d.get((O, ()), F(0))  # m27


def normalizer(g, l):
    j = lambda s: F(1, (l - 1) * l ** (s - 1))
    if g == "jump":
        return 4 + F(4 * (l + 3), l) + (6 * l + 10) * j(2)  # m28
    if g == "ladder":
        return 3 + F(3 * (l + 2), l) + (6 * l + 6) * j(2)  # m29
    if g == "dihedral":
        return 2 + 2 * (l + 1) * j(1)  # m30
    return 4 + F(4 * (l + 3), l) + F(12 * (l + 3), l * l) + (14 * l + 26) * j(3)  # m31


def qbd(g, l):
    # Homogeneous outward blocks. prob[v] is an exact stationary vector, not an arbitrary rate matrix.
    w, f = {"jump": (2, 1), "ladder": (1, 2), "dihedral": (1, 1), "twist": (4, 5)}[g]
    shift = 1 if g == "jump" else w
    base = 4 * w
    states = [(n, k) for n in range(base, base + w) for k in range(f)]
    prob = {x: sum(c(g, x, y, l) for y in nb(g, x)) for x in states}
    incoming = defaultdict(F)
    for x in states:
        n, k = x
        shifted = {(ny + w, ky): p for (ny, ky), p in move(g, x, l)}
        check(shifted == dict(move(g, (n + w, k), l)), "QBD periodic matrices")
        for (ny, ky), p in move(g, x, l):
            step, rem = divmod(ny - base, w)
            check(step in (-1, 0, 1), "block bandwidth")
            v = (base + rem, ky)
            incoming[v] += prob[x] * p * F(l) ** (step * shift)  # m33
    check(incoming == prob, "stationary transfer eigenpair")
    if g == "dihedral":
        # R solves R = A_plus + R*A_zero + R*R*A_minus; its least nonnegative root is 1/l.
        a = dict(move(g, (base, 0), l))
        down, up = a[base - 1, 0], a[base + 1, 0]
        rat = F(1, l)  # m34
        check(0 < rat < 1 and down * rat * rat - rat + up == 0 and down - 1 + up == 0, "rate roots")


def soft_return(g, n, l):
    # C2 lazy switch [0,0,0,1]: the squared convolution eigenvalues are 1 and 1/4.
    def visit(x, rem, counts, prob):
        if not rem:
            if x != O:
                return F(0)
            for m in counts.values():
                prob *= F(1 + F(1, 4) ** m, 2)  # m35
            return prob
        counts[x] += 1
        result = sum(visit(y, rem - 1, counts, prob * t) for y, t in move(g, x, l))
        counts[x] -= 1
        return result
    return visit(O, n, Counter(), F(1))


def parity_models():
    # With two involutory generators, the actual dihedral action in translation/reflection coordinates.
    policy = lambda j, z: 2 * j + z
    for j in range(-9, 10):
        for z in (0, 1):
            u = policy(j, z)
            a = (j, 1 - z)
            b = (j + (1 if z else -1), 1 - z)
            check({policy(*a), policy(*b)} == {u - 1, u + 1}, "dihedral labeling")
    # Non-factorization: a single excursion can hit deep positive and negative levels avoiding zero.
    path = [0, 2, 4, 6, 4, 2, 1, -1, -3, -5, -3, -1, 0]
    check(0 not in path[1:-1] and all(abs(x - y) in (1, 2) for x, y in zip(path, path[1:])), "two ends")


def run():
    parity_models()
    result = []
    for g, b, ht, dl in zip(GS, (4, 4, 2, 10), (2, 1, 2, 4), (1, 1, 2, 4)):
        bs = bfs(g, 28)
        check(all(d == dist(g, x) for x, d in bs.items()), "word length " + g)
        counts = Counter(bs.values())
        check(all(sum(counts[i] for i in range(r + 1)) == size(g, r) for r in range(29)), "balls")
        check(size(g, 28) - size(g, 27) == b, "slope")
        for (n, k), r in bs.items():
            if abs(n) >= 4:
                nn = n + (ht if n > 0 else -ht)
                check(dist(g, (nn, k)) == r + dl, "distance period")
        if g == "twist":
            check((1, 2) in nb(g, (1, 0)) and (1, 1) not in nb(g, (1, 0)), "semidirect action")
        for l in (2, 3, 5):
            qbd(g, l)
            shell = Counter()
            for x, depth in bs.items():
                if depth > 8:
                    continue
                m = sum(c(g, x, y, l) for y in nb(g, x))
                for y, p in move(g, x, l):
                    check(m * p == c(g, y, x, l), "reversibility")
                shell[depth] += m
            check(sum(shell.values()) + F(shell[8], l - 1) == normalizer(g, l), "stationary total")
            for r in (1, 2, 3, 4):
                prob = escape(g, r, l)
                ce = schur(g, r, l)
                check(prob == F(ce, len(nb(g, O))) and 0 < prob <= 1, "conductance transfer")
                check(ce >= F(l - 1, l ** r - 1), "geodesic")
                if g == "dihedral":
                    check(prob == F(l - 1, l ** r - 1), "line hitting")
        for q in (2, 3):
            crit = q ** b  # m32
            check(crit ** 3 == q ** (size(g, 25) - size(g, 22)), "threshold")
        l = 3
        p4 = range_dp(g, 4, l, 2)
        check(p4 == lamps_dp(g, 4, l, [0, 1], 2), "uniform range identity")
        check(p4 == lamps_dp(g, 4, l, [1, 3], 4), "periodic effective alphabet")
        check(soft_return(g, 4, l) == lamps_dp(g, 4, l, [0, 0, 0, 1], 2), "soft spectral marks")
        p2 = lamps_dp(g, 2, l, [1], 2)
        base2 = sum(p * dict(move(g, y, l)).get(O, 0) for y, p in move(g, O, l))
        check(p2 == base2 and p2 > range_dp(g, 2, l, 2), "deterministic flip")
        result.append((g, b, escape(g, 4, l), schur(g, 4, l), p4))
    for g, b, h, ce, p4 in result:
        print("%s b=%s hit4=%s C4=%s p4=%s" % (g, b, h, ce, p4))


# Each pair specifies a single replacement on one physically marked mathematics line.
REPL = [
    ("(-2, -1, 1, 2)", "(-1, 1)"), ("1 - k", "k"), ("pow(2, n % 4, 5)", "1"),
    ("abs(n) + 1", "abs(n)"), ("abs(n)", "abs(n) + 1"), ("+ k", "- k"),
    ("k != 0", "k == 0"), ("5 - k", "4 - k"), ("4 * r", "3 * r"),
    ("2 * r", "3 * r"), ("4 * r", "5 * r"), ("10 * r", "9 * r"),
    ("min(dist", "max(dist"), ("else 1", "else 2"), ("F(z, w[i][i])", "z"),
    ("x - p", "x + p"), ("- ps.get", "+ ps.get"), ("== r", "< r"),
    ("p * h", "2 * p * h"), ("sum(c(", "1 + sum(c("), ("- F(a", "+ F(a"),
    ("a[O, O]", "2 * a[O, O]"), ("p * mass", "p + mass"), ("q ** len(seen)", "q ** (len(seen) + 1)"),
    ("+ s", "+ 2 * s"), ("+= t", "+= 2 * t"), ("d.get", "2 * d.get"),
    ("6 * l", "5 * l"), ("6 * l", "7 * l"), ("(l + 1)", "(l + 2)"),
    ("14 * l", "13 * l"), ("q ** b", "q ** (b + 1)"),
    ("step * shift", "-step * shift"), ("F(1, l)", "F(1, l + 1)"), ("F(1, 4)", "F(1, 2)"),
]


def mutants(src):
    with tempfile.TemporaryDirectory() as tmp:
        target = Path(tmp, "mutant.py")
        lines = src.splitlines(True)
        for ix, (old, new) in enumerate(REPL, 1):
            key = "# m%02d" % ix
            pos = [i for i, line in enumerate(lines) if line.rstrip().endswith(key)]
            check(len(pos) == 1, "marker")
            i = pos[0]
            check(lines[i].count(old) == 1, "selector " + key)
            clone = list(lines)
            clone[i] = clone[i].replace(old, new)
            payload = "".join(clone)
            compile(payload, str(target), "exec")
            target.write_bytes(payload.encode("ascii"))
            for opt in [[], ["-O"]]:
                cmd = [sys.executable, "-B", "-S"] + opt + [str(target)]
                q = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE)
                check(q.returncode != 0, "surviving mutation " + key)
                check(b"ValueError" in q.stderr, "mutation did not reach a semantic check " + key)
    print("physical mathematical mutations killed: %d/%d in both modes" % (len(REPL), len(REPL)))


def main():
    src = Path(__file__).read_bytes().decode("ascii")
    check("\r" not in src and max(map(len, src.splitlines())) <= 115, "format")
    for node in ast.walk(ast.parse(src)):
        check(not isinstance(node, (ast.Div, ast.Assert)), "syntax")
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "inexact literal")
    if sys.argv[1:] == ["--mutate"]:
        mutants(src)
    elif not sys.argv[1:]:
        run()
    else:
        raise ValueError("unknown arguments")


if __name__ == "__main__":
    main()
