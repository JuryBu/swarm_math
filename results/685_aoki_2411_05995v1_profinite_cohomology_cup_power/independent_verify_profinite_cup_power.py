"""Independent finite algebra checks. No finite sample proves a statement about alephs or sheaves."""
import itertools as it
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Failure(label)


def parity(x):
    return bin(x).count("1") % 2


def rank(columns):
    piv = {}
    for v in columns:
        while v:
            h = v.bit_length() - 1
            if h not in piv:
                piv[h] = v
                break
            v ^= piv[h]
    return len(piv)


def lin(cols, x):
    y = 0
    for i, col in enumerate(cols):
        if x & (1 << i):
            y ^= col
    return y


def bit(x, j):
    return (x >> j) & 1


def cut(t, j):
    return t[:j] + t[j + 1:]


def alternating(x, n):
    return all(bit(x, j) != bit(x, j + 1) for j in range(n - 1))


def cube(d):
    n = d + 1
    mask = (1 << n) - 1
    comp = lambda x: mask ^ x
    orbs = {tuple(sorted((x, comp(x)))) for x in range(1 << n)}
    need(len(orbs) == 2 ** d and all(a != b and a + b == mask for a, b in orbs), "deck")
    reps = sorted(a for a, b in orbs)
    coord = {v: j for j, pair in enumerate(sorted(orbs)) for v in pair}
    m = len(reps)
    generators = []
    for i in range(n):
        flip = lambda x: x ^ (1 << i)
        pi = [coord[flip(x)] for x in reps]
        need(all(coord[flip(comp(x))] == pi[j] for j, x in enumerate(reps)), "descent")
        need(all(pi[j] != j and pi[pi[j]] == j for j in range(m)), "free flip")
        # Test the action against restriction to all coordinates *except* i, modulo complementation.
        rest = mask ^ (1 << i)
        fibers = {}
        for j, x in enumerate(reps):
            key = min(x & rest, comp(x) & rest)
            fibers[key] = fibers.get(key, 0) | (1 << j)
        edges = {(1 << j) | (1 << pi[j]) for j in range(m)}
        need(set(fibers.values()) == edges, "face fibers")
        need(rank(edges) == m // 2 and all(parity(v) == 0 for v in edges), "face rank")
        generators.extend(edges)
    a = sum(1 << j for j, x in enumerate(reps) if alternating(x, n))
    words = [x for x in range(1 << n) if alternating(x, n)]
    seed = sum(1 << i for i in range(1, n, 2))
    need(set(words) == {seed, comp(seed)} and a == 1 << coord[seed], "alternating orbit")
    need(parity(a) == 1, "orbit functional")
    r = rank(generators)
    need(r == 2 ** d - 1, "total face rank")
    need(rank(generators + [a]) == r + 1, "not a boundary")
    # Local sections for a finite face I depend on its signs modulo one global flip.
    # The actual ordered Cech top differential pulls every delta-function back along deletion.
    full = tuple(range(n))
    top = [(full, canonical(full, x)) for x in reps]
    need(len(set(top)) == m, "top cells")
    pred = {}
    for j, (t, x) in enumerate(top):
        for i in range(n):
            v = cut(t, i)
            key = (v, canonical(v, x))
            pred[key] = pred.get(key, 0) ^ (1 << j)
    need(sorted(pred.values()) == sorted(generators), "Cech top boundary")
    powers = [aw1(t, x) for t, x in top]
    need(sum(z << j for j, z in enumerate(powers)) == a, "top AW")
    # Columns of component restrictions in H^1; top product restricts to u^d.
    matrix = [1 | (1 << (j + 1)) for j in range(d)]
    need(rank(matrix) == d and [v >> 1 for v in matrix] == [2 ** j for j in range(d)], "factor rank")
    for k in range(d + 1):
        row = [bit(v, k) for v in matrix]
        expect = int(k == 0 or d == 1)
        need(int(all(row)) == expect, "component product")
    return d, m, r, r + 1


def canonical(t, x):
    support = sum(1 << i for i in set(t))
    return min(x & support, (~x) & support)


def edge(t, x):
    return bit(x, t[0]) ^ bit(x, t[1])


def aw(f, g, p, t, x):
    return f(t[:p + 1], x) * g(t[p:], x)


def aw1(t, x):
    if len(t) == 1:
        return 1
    return aw(aw1, edge, len(t) - 2, t, x)


def cells(n, p, strict):
    inds = it.combinations(range(n), p + 1) if strict else it.product(range(n), repeat=p + 1)
    return [(t, x) for t in inds for x in sorted({canonical(t, s) for s in range(1 << n)})]


def diff(src, dest):
    idx = {e: j for j, e in enumerate(src)}
    cols = [0] * len(src)
    for k, (t, x) in enumerate(dest):
        for j in range(len(t)):
            v = cut(t, j)
            pos = idx[v, canonical(v, x)]
            cols[pos] ^= 1 << k
    return cols


def cech(n):
    levels = {}
    dims = {}
    for strict in (False, True):
        L = [cells(n, p, strict) for p in range(4)]
        D = [diff(a, b) for a, b in zip(L, L[1:])]
        for p in (0, 1):
            need(all(lin(D[p + 1], v) == 0 for v in D[p]), "Cech squared")
        prev = 0
        for p in range(3):
            r = rank(D[p])
            h = len(L[p]) - prev - r
            need(h == int(p < n), "Cech Betti")
            prev = r
        levels[strict] = (L, D)
        dims[strict] = [len(x) for x in L]
    U, D = levels[False]
    L, B = levels[True]
    # Restriction to increasing indices is a surjective cochain map. Check every basis column.
    # Acyclic kernel in degrees 0,1,2 certifies that this very map is an isomorphism in those degrees.
    K = []
    for p in range(4):
        place = {v: j for j, v in enumerate(L[p])}
        K.append([1 << place[v] if v in place else 0 for v in U[p]])
    kr = 0
    for p in range(3):
        for j, c in enumerate(D[p]):
            need(lin(K[p + 1], c) == lin(B[p], K[p][j]), "ordered comparison")
        nr = rank(D[p][j] for j, v in enumerate(K[p]) if v == 0)
        need(len(U[p]) - len(L[p]) - kr - nr == 0, "comparison kernel")
        kr = nr
    c = sum(edge(t, x) << j for j, (t, x) in enumerate(U[1]))
    need(lin(D[1], c) == 0, "transition cocycle")
    cp = sum(aw(edge, edge, 1, t, x) << j for j, (t, x) in enumerate(U[2]))
    need(lin(D[2], cp) == 0, "cup cocycle")
    alt = sum(aw1(t, x) << j for j, (t, x) in enumerate(L[2]))
    need(lin(K[2], cp) == alt, "product restriction")
    t = (0, 1, 0)
    need(aw(edge, edge, 1, t, 2) == 1 and len(set(t)) < len(t), "nonalternating product")
    # Leibniz for every pair of degree-one basis cochains on the all-tuples nerve.
    def cob(f, t, x):
        return sum(f(cut(t, j), x) for j in range(len(t))) % 2
    basis = [lambda t, x, v=v: int((t, canonical(t, x)) == v) for v in U[1]]
    for t, x in U[3]:
        for f in basis:
            for g in basis:
                lhs = cob(lambda s, y: aw(f, g, 1, s, y), t, x)
                rhs = aw(lambda s, y: cob(f, s, y), g, 2, t, x) ^ aw(f, lambda s, y: cob(g, s, y), 1, t, x)
                need(lhs == rhs, "Leibniz")
    return dims


def add(d, k, v):
    d[k] = d.get(k, 0) + v
    if d[k] == 0:
        del d[k]


def bd(t):
    out = {}
    for i in range(len(t)):
        add(out, cut(t, i), (-1) ** i)
    return out


def stalk():
    # Compact opens of a four-point discrete test space, all stalks; integer chain contraction.
    top = 15
    for v in range(4):
        sets = [k for k in range(16) if bit(k, v)]
        L = [[()]]
        for size in range(1, 6):
            L.append([t for t in it.combinations(sets, size) if all((a & b) == a for a, b in zip(t, t[1:]))])
        need(len(sets) == 8 and len(L[2]) == 19 and len(L[4]) == 6, "poset counts")
        incoming = 0
        for p, lev in enumerate(L):
            inds = {t: i for i, t in enumerate(lev)}
            outgoing = rank(sum(1 << inds[s] for s in bd(t)) for t in L[p + 1]) if p + 1 < len(L) else 0
            need(len(lev) == incoming + outgoing, "augmented Betti")
            incoming = outgoing
            for t in lev:
                def cone(s):
                    return {} if top in s else {s + (top,): (-1) ** len(s)}
                out = {}
                for s, coef in cone(t).items():
                    for b, x in bd(s).items():
                        add(out, b, coef * x)
                for b, coef in bd(t).items():
                    for s, x in cone(b).items():
                        add(out, s, coef * x)
                need(out == {t: 1}, "integral cone")


def tower():
    # Truncate an actual infinite tower G_n = F2^n; compatible right inverse to 1-shift on products.
    # x_1=0, x_(n+1) is the zero-padded lift of x_n+y_n. Prefix choice does not use a last group.
    for n in range(1, 9):
        mask = (1 << n) - 1
        res = lambda x: x & mask
        need({res(x) for x in range(2 ** (n + 1))} == set(range(2 ** n)), "tower surjective")
        for x, y in it.product(range(1 << n), repeat=2):
            z = x ^ y
            need((x ^ res(z)) == y, "shift preimage")
    for seed in range(17):
        x = 0
        for n in range(1, 21):
            m = (1 << n) - 1
            y = ((seed + 7) ** n) & m
            nx = (x ^ y) & m
            need(x ^ (nx & m) == y, "compatible prefix")
            x = nx


def suite():
    need(rank([3, 5, 6]) == 2 and rank([1, 2, 4]) == 3, "Gaussian pivot")
    out = [cube(d) for d in range(1, 10)]
    cech(2)
    cech(3)
    stalk()
    tower()
    return out


# Physical variants. Each replaces exactly one line of algorithm, not a test termination or CLI flag.
MUTATIONS = [
    ("return len(piv)", "return len(piv) + 1", "Gaussian pivot"),
    ("mask = (1 << n) - 1", "mask = (1 << n) - 2", "deck"),
    ("comp = lambda x: mask ^ x", "comp = lambda x: x", "deck"),
    ("flip = lambda x: x ^ (1 << i)", "flip = lambda x: x", "free flip"),
    ("flip = lambda x: x ^ (1 << i)", "flip = lambda x: x ^ mask", "free flip"),
    ("rest = mask ^ (1 << i)", "rest = mask", "face fibers"),
    ("rest = mask ^ (1 << i)", "rest = 0", "face fibers"),
    ("key = min(x & rest, comp(x) & rest)", "key = x & rest", "face fibers"),
    ("edges = {(1 << j) | (1 << pi[j]) for j in range(m)}", "edges = {1 << j for j in range(m)}", "face fibers"),
    ("generators.extend(edges)", "generators.extend(edges if i == 0 else [])", "Cech top boundary"),
    ("return bin(x).count(\"1\") % 2", "return 0", "orbit functional"),
    ("!= bit(x, j + 1)", "== bit(x, j + 1)", "alternating orbit"),
    ("range(1, n, 2)", "range(0, n, 3)", "alternating orbit"),
    ("matrix = [1 | (1 << (j + 1)) for j in range(d)]", "matrix = [1 for j in range(d)]", "factor rank"),
    ("row = [bit(v, k) for v in matrix]", "row = [0 for v in matrix]", "component product"),
    ("return bit(x, t[0]) ^ bit(x, t[1])", "return bit(x, t[0]) & bit(x, t[1])", "top AW"),
    ("return f(t[:p + 1], x) * g(t[p:], x)", "return f(t[:p + 1], x) * g(t[:len(t)-p], x)", "top AW"),
    ("pos = idx[v, canonical(v, x)]", "pos = idx[v, 0]", "Cech Betti"),
    ("cols[pos] ^= 1 << k", "cols[pos] |= 1 << k", "Cech squared"),
    ("return min(x & support, (~x) & support)", "return x & support", "Cech top boundary"),
    ("add(out, cut(t, i), (-1) ** i)", "add(out, cut(t, i), 1)", "integral cone"),
    ("(top,): (-1) ** len(s)", "(top,): 1", "integral cone"),
    ("if bit(k, v)]", "if bit(k, 0) and bit(k, 1)]", "poset counts"),
    ("res = lambda x: x & mask", "res = lambda x: 0", "tower surjective"),
    ("z = x ^ y", "z = x | y", "shift preimage"),
    ("nx = (x ^ y) & m", "nx = y & m", "compatible prefix"),
]


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    core, rest = src.split("# Physical variants.", 1)
    logs = []
    with tempfile.TemporaryDirectory() as td:
        path = Path(td, "variant.py")
        for i, (old, new, reason) in enumerate(MUTATIONS, 1):
            lines = core.splitlines(True)
            targets = [k for k, row in enumerate(lines) if old in row]
            if not targets:
                raise RuntimeError(("mutation target absent", i))
            k = targets[0]
            lines[k] = lines[k].replace(old, new, 1)
            path.write_bytes(("".join(lines) + "# Physical variants." + rest).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            r = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, timeout=60)
            want = ("FAIL: " + reason + "\n").encode("ascii")
            if r.returncode != 1 or r.stdout != want or r.stderr:
                raise RuntimeError((i, reason, r.returncode, r.stdout[:200], r.stderr[:200]))
            logs.append("KILL %02d: %s" % (i, reason))
    return logs


def main():
    if sys.argv[1:] not in ([], ["--mutate"]):
        raise SystemExit(2)
    try:
        rows = suite()
        logs = mutate() if sys.argv[1:] else []
    except Failure as exc:
        print("FAIL:", exc)
        return 1
    for row in rows:
        print("d=%d orbits=%d face_rank=%d augmented_rank=%d" % row)
    for row in logs:
        print(row)
    print("Only finite checks: no test proves infinite thinning or a sheaf cohomology theorem.")
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(main())
