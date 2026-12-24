import ast
import hashlib
import itertools
import os
import subprocess
import sys
import tempfile
from collections import Counter, deque
from pathlib import Path


def check(ok, why):
    if not ok:
        raise RuntimeError("AUDIT: " + why)


def edge(i, j):
    return tuple(sorted((i, j)))


def cycle(n):
    return {edge(i, (i + 1) % n) for i in range(n)}


def supported(n, edges):
    out = []
    for p in itertools.permutations(range(n)):
        if not all(i == j or edge(i, j) in edges for i, j in enumerate(p)):
            continue
        seen = set()
        c = 0
        for i in range(n):
            if i not in seen:
                c += 1
                while i not in seen:
                    seen.add(i)
                    i = p[i]
        f = sum(i == j for i, j in enumerate(p))
        out.append((p, c, f))
    return out


def ranks(order):
    return {v: i for i, v in enumerate(order)}


def poly(perms, order):
    r = ranks(order)
    out = Counter()
    for p, c, f in perms:
        e = sum(r[i] < r[j] for i, j in enumerate(p))
        out[c, f, e] += 1
    return out


def pm(u, v):
    a, b = u
    c, d = v
    return (a * c - b * d, a * d + b * c - 4 * b * d)


def plus(a, b):
    return (a[0] + b[0], a[1] + b[1])


def powers(t, n):
    vals = [(1, 0)]
    for _ in range(n):
        vals.append(pm(vals[-1], t))
    return vals


def matrix(n, edges, order, y, t, signed):
    r = ranks(order)
    a = [[(y, 0) if i == j else (0, 0) if edge(i, j) not in edges
          else t if r[i] < r[j] else (1, 0) for j in range(n)] for i in range(n)]
    dp = {0: (1, 0)}
    for row in a:
        nxt = {}
        for mask, old in dp.items():
            for j, v in enumerate(row):
                flag = 1 << j
                if mask & flag or not any(v):
                    continue
                neg = signed and bin(mask >> (j + 1)).count("1") % 2
                prod = pm(old, v)
                if neg:
                    prod = (-prod[0], -prod[1])
                key = mask | flag
                nxt[key] = plus(nxt.get(key, (0, 0)), prod)
        dp = nxt
    return dp.get((1 << n) - 1, (0, 0))


def edge_matrix_check(P, n, edges, order):
    for t in [(0, 1), (3, 0)]:
        pp = powers(t, n)
        for signed in (False, True):
            ans = (0, 0)
            for (c, f, k), v in P.items():
                z = pow(2, f) * v
                if signed and (n - c) % 2:
                    z = -z
                ans = plus(ans, pm((z, 0), pp[k]))
            check(ans == matrix(n, edges, order, 2, t, signed), "matrix")


def bfs(n, edges, a, b, c):
    ds = {c: 0}
    todo = deque([c])
    while todo:
        v = todo.popleft()
        for u in range(n):
            if u != b and u not in ds and edge(u, v) in edges:
                ds[u] = ds[v] + 1
                todo.append(u)
    return ds


def graph_case(n, edges, a, b, c, want_d, want_g, expect_far=False):
    check(edge(a, c) not in edges, "slot endpoints")
    perms = supported(n, edges)
    ds = bfs(n, edges, a, b, c)
    k = ds[a] + 2
    d = k - 4
    check(d == want_d and b not in ds, "geodesic length")
    rem = [v for v in range(n) if v not in (a, b, c)]
    if expect_far:
        check(any(v not in ds for v in rem), "infinite layer")
    pset = []
    for p, nc, nf in perms:
        if not ((p[a] == b and p[b] == c) or (p[c] == b and p[b] == a)):
            continue
        tail = c if p[b] == c else a
        v = p[tail]
        seq = []
        while v not in (a, c):
            seq.append(v)
            v = p[v]
        ell = len(seq) + 3
        sharp = ell == k and nf == n - k
        check((nc == n - k + 1) == sharp and (nf == n - k) == sharp, "extrema")
        check(nc <= n - k + 1 and nf <= n - k, "bounds")
        if sharp:
            arr = seq if tail == c else seq[::-1]
            check([ds[v] for v in arr] == list(range(1, d + 2)), "rigidity")
        pset.append((p, nc, nf, sharp))
    check(sum(z[-1] for z in pset) == 2 * want_g, "cycle multiplicity")
    got = []
    for swap in ((False, True) if d >= 2 else (False,)):
        def layer(v):
            h = ds.get(v, n + 1)
            return (3 - h if swap and h in (1, 2) else h, v)
        suffix = sorted(rem, key=layer)
        delta = Counter()
        orders = [(a, b, c), (b, a, c), (c, a, b), (c, b, a)]
        signs = [1, -1, -1, 1]
        for w, sign in zip(orders, signs):
            order = list(w) + suffix
            P = poly(perms, order)
            edge_matrix_check(P, n, edges, order)
            delta.update({key: sign * v for key, v in P.items()})
        r = ranks(list(orders[0]) + suffix)
        direct = Counter()
        lead = Counter()
        for p, nc, nf, sharp in pset:
            e = sum(r[i] < r[j] for i, j in enumerate(p)
                    if edge(i, j) not in {edge(a, b), edge(b, c)})
            for step, coef in [(0, 1), (1, -2), (2, 1)]:
                direct[nc, nf, e + step] += coef
            if sharp:
                lead[e] += 1
        check({z: v for z, v in delta.items() if v} ==
              {z: v for z, v in direct.items() if v}, "four-slot identity")
        exp = [2, d] if swap else [1, d + 1]
        check(lead == Counter({j: exp.count(j) * want_g for j in exp}), "two layers")
        pp = powers((0, 1), n)
        reduced = (0, 0)
        for (nc, nf, e), v in delta.items():
            if nc == n - k + 1:
                reduced = plus(reduced, pm((v, 0), pp[e]))
        oracle = (0, 0)
        for j in exp:
            oracle = plus(oracle, pm(pm((-1, 1), (-1, 1)), pm((want_g, 0), pp[j])))
        check(reduced == oracle, "Eulerian remainder")
        got.append(reduced)
    check(any(any(z) for z in got), "Eulerian witness")
    return len(perms)


def kernel():
    check(pm((0, 1), (0, 1)) == (-1, -4), "quadratic quotient")
    counts = [graph_case(n, cycle(n), 0, 1, 2, n - 4, 1) for n in range(4, 8)]
    check(counts == [9, 13, 20, 31], "cycle covers")
    diamond = cycle(4) | {(1, 3)}
    graph_case(4, diamond, 0, 1, 2, 0, 1)
    graph_case(7, {(i, j) for i in (0, 1) for j in (2, 3, 4)} | {(5, 6)}, 0, 2, 1, 0, 2, True)
    graph_case(7, cycle(6) | {(1, 6)}, 0, 1, 2, 2, 1, True)
    graph_case(7, cycle(4) | {(2, 4), (4, 5), (5, 6)}, 0, 1, 2, 0, 1)
    bow = {(0, 1), (0, 2), (1, 2), (0, 3), (0, 4), (3, 4)}
    perms = supported(5, bow)
    target = poly(perms, range(5))
    for order in itertools.permutations(range(5)):
        P = poly(perms, order)
        check(P == target, "bowtie order")
        edge_matrix_check(P, 5, bow, order)
    check(len(target) > 3 and sum(target.values()) == len(perms), "bowtie count")
    print("PASS: YAQUBI_2612_39302 CYCLE_COUNTS=" + str(counts) +
          " BOWTIE_ORDERS=120 EULERIAN_A3_OK")


# END KERNEL
MUTATIONS = [
    ("i == j or edge(i, j) in edges", "i == j and edge(i, j) in edges"),
    ("c += 1", "c += 2"),
    ("f = sum(i == j", "f = sum(i != j"),
    ("out[c, f, e] += 1", "out[c, f, e] += 2"),
    ("a * c - b * d", "a * c + b * d"),
    ("a * d + b * c - 4 * b * d", "a * d + b * c - 3 * b * d"),
    ("else t if r[i] < r[j]", "else t if r[i] < r[j] and i == 0"),
    ("neg = signed and", "neg = not signed and"),
    ("if signed and (n - c) % 2", "if signed and c % 2"),
    ("if u != b and u not in ds", "if u not in ds"),
    ("ds[u] = ds[v] + 1", "ds[u] = ds[v] + 2"),
    ("ell = len(seq) + 3", "ell = len(seq) + 4"),
    ("nf == n - k", "nf == n - k + 1"),
    ("arr = seq if tail == c", "arr = seq if tail == a"),
    ("3 - h if swap", "h if swap"),
    ("(c, a, b), (c, b, a)", "(c, b, a), (c, b, a)"),
    ("signs = [1, -1, -1, 1]", "signs = [1, 1, -1, 1]"),
    ("(1, -2), (2, 1)", "(1, -1), (2, 1)"),
    ("[2, d] if swap", "[2, d + 1] if swap"),
]


def process(path, opt):
    args = [sys.executable, "-B", "-S"]
    if opt:
        args.append("-O")
    env = dict(os.environ, PYTHONUTF8="0")
    return subprocess.run(args + [str(path)], env=env, capture_output=True, timeout=60)


def physical():
    here = Path(__file__)
    data = here.read_bytes()
    check(max(data) < 128 and not any(x in data for x in (47, 92)), "source characters")
    txt = data.decode("ascii")
    a = process(here, False)
    b = process(here, True)
    check(a.returncode == b.returncode == 0 and a.stdout == b.stdout and not a.stderr and not b.stderr,
          "cold baseline")
    prefix, rest = txt.split("# END KERNEL" + chr(10), 1)
    with tempfile.TemporaryDirectory() as tmp:
        for i, (before, after) in enumerate(MUTATIONS):
            check(before in prefix, "anchor " + str(i + 1))
            mutated = prefix.replace(before, after, 1) + "# END KERNEL" + chr(10) + rest
            ast.parse(mutated)
            dest = Path(tmp).joinpath("m" + str(i + 1) + ".py")
            dest.write_bytes(mutated.encode("ascii"))
            for opt in (False, True):
                result = process(dest, opt)
                check(result.returncode != 0 and b"RuntimeError: AUDIT:" in result.stderr,
                      "survivor " + str(i + 1) + " " + str(opt))
    print("PASS: YAQUBI_2612_39302 PHYSICAL_MUTATIONS=" + str(len(MUTATIONS)) +
          "_IN_BOTH_MODES BASELINE_SHA16=" + hashlib.sha256(a.stdout).hexdigest()[:16])


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["--mutate"]:
        physical()
    else:
        check(len(sys.argv) == 1, "unknown option")
        kernel()


if __name__ == "__main__":
    main()
