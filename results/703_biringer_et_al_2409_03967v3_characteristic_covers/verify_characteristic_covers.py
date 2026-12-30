"""Finite checks for locally finite characteristic covers. No finite sample proves an end theorem."""

from collections import deque
from itertools import combinations_with_replacement, permutations, product
from pathlib import Path
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, name):
    if not ok:
        raise ValueError(name)


def perm_group(n, family):
    rows = list(permutations(range(n)))
    if family == "even":
        rows = [p for p in rows if sum(a > b for i, a in enumerate(p) for b in p[i + 1:]) % 2 == 0]
    if family == "square":
        rows = [p for p in rows if all((p[(i + 1) % 4] - p[i]) % 4 in (1, 3) for i in range(4))]
    mul = [[rows.index(tuple(a[b[i]] for i in range(n))) for b in rows] for a in rows]
    check(all(mul[0][i] == i == mul[i][0] for i in range(len(rows))), "identity")
    return mul


def close(mul, gens):
    seen = {0}
    todo = [0]
    while todo:
        x = todo.pop()
        for g in gens:
            y = mul[x][g]
            if y not in seen:
                seen.add(y)
                todo.append(y)
    return frozenset(seen)


def subgroups(mul):
    found = {frozenset([0])}
    todo = list(found)
    while todo:
        h = todo.pop()
        for x in range(len(mul)):
            if x not in h:
                k = close(mul, list(h) + [x])
                if k not in found:
                    found.add(k)
                    todo.append(k)
    return sorted(found, key=lambda s: (len(s), tuple(sorted(s))))


def cosets(mul, h):
    result = {frozenset(mul[x][y] for y in h) for x in range(len(mul))}
    check(sum(map(len, result)) == len(mul), "coset-partition")
    return sorted(result, key=lambda s: tuple(sorted(s)))


def reached(adj, start, banned):
    todo = deque([start])
    seen = {start}
    while todo:
        x = todo.popleft()
        for y in adj[x]:
            if y != banned and y not in seen:
                todo.append(y)
                seen.add(y)
    return seen


def link(adj, a, b):
    adj[a].add(b)
    adj[b].add(a)


def coset_checks(mul):
    groups = subgroups(mul)
    cs = {h: cosets(mul, h) for h in groups}
    kept = skipped = deleted = branches = 0
    for h in groups:
        for k, l in combinations_with_replacement(groups, 2):
            black = cs[h]
            white = cs[k] + cs[l]
            n = len(black)
            adj = [set() for _ in range(n + len(white))]
            for i, b in enumerate(black):
                for j, w in enumerate(white):
                    if b & w:
                        link(adj, i, n + j)
            if any(len(t) < 2 for t in adj[n:]):
                skipped += 1
                continue
            conn = len(reached(adj, 0, -1)) == len(adj)
            check(conn == (len(close(mul, h | k | l)) == len(mul)), "monodromy-connectivity")
            if not conn:
                continue
            kept += 1
            branches += sum(map(len, adj[:n]))
            for b in range(n):
                start = min(adj[b])
                check(len(reached(adj, start, b)) == len(adj) - 1, "black-cut")
                deleted += 1
    return len(groups), kept, skipped, deleted, branches


def heis():
    # Upper unitriangular matrices over F_3, order 27; the third coordinate is central.
    els = list(product(range(3), repeat=3))
    def times(x, y):
        a, b, c = x
        d, e, f = y
        return ((a + d) % 3, (b + e) % 3, (c + f + a * e) % 3)
    mul = [[els.index(times(x, y)) for y in els] for x in els]
    check(all(mul[mul[x][x]][x] == 0 for x in range(len(els))), "exponent-three")
    check(mul[9][3] != mul[3][9], "nonabelian")
    gens = {(a, b) for a in range(27) for b in range(27) if len(close(mul, (a, b))) == 27}
    for move in (lambda a, b: (b, a), lambda a, b: (mul[a][a], b), lambda a, b: (mul[a][b], b)):
        check({move(a, b) for a, b in gens} == gens, "Nielsen-permutation")
    # These substitutions permute ALL assignments, so preserve the intersection of their kernels.
    allpairs = set(product(range(27), repeat=2))
    check({(mul[a][b], b) for a, b in allpairs} == allpairs, "all-pairs")
    return len(gens), sum(mul[a][b] == mul[b][a] for a, b in allpairs)


def peripheral(m, dims, vectors):
    els = set(product(range(m), repeat=dims))
    count = []
    for v in vectors:
        unseen = set(els)
        orbits = []
        while unseen:
            start = min(unseen)
            x = start
            orbit = []
            while x in unseen:
                orbit.append(x)
                unseen.remove(x)
                x = tuple((a + b) % m for a, b in zip(x, v))
            check(x == start, "monodromy-orbit")
            orbits.append(len(orbit))
        check(len(set(orbits)) == 1, "uniform-boundary-degree")
        count.append(len(orbits))
    return sum(count)


def surface_checks():
    logs = []
    for m in range(2, 7):
        p = peripheral(m, 2, [(1, 0), (0, 1), (-1, -1)])
        t = peripheral(m, 2, [(0, 0)])
        f = peripheral(m, 3, [(1, 0, 0), (0, 1, 0), (0, 0, 1), (-1, -1, -1)])
        g_pants = (2 + m ** 2 - p) // 2
        g_torus = (2 + m ** 2 - t) // 2
        g_four = (2 + 2 * m ** 3 - f) // 2
        check((p, t, f) == (3 * m, m ** 2, 4 * m ** 2), "boundary-counts")
        check(g_pants == (m - 1) * (m - 2) // 2, "pants-genus")
        check(g_torus == 1 and g_four == 1 + m ** 3 - 2 * m ** 2, "torus-four-genus")
        logs.append((g_pants, g_torus, g_four))
    return logs


def grid_checks():
    # Square lattice annulus is connected; free rank-two sphere branches already at the identity.
    sizes = []
    for r in range(1, 7):
        shell = {(i, j) for i, j in product(range(-r, r + 1), repeat=2) if max(abs(i), abs(j)) == r}
        adj = {v: set() for v in shell}
        for x, y in shell:
            for dx, dy in [(0, 1), (1, 0), (0, -1), (-1, 0)]:
                w = (x + dx, y + dy)
                if w in shell:
                    adj[x, y].add(w)
        check(len(reached(adj, (r, 0), None)) == 8 * r, "grid-shell")
        sphere = [()]
        for _ in range(r):
            sphere = [w + (s,) for w in sphere for s in [-2, -1, 1, 2] if not w or w[-1] != -s]
        check(len(sphere) == 4 * 3 ** (r - 1), "tree-shell")
        sizes.append((len(shell), len(sphere)))
    return sizes


def run():
    tab = tuple(coset_checks(perm_group(n, f)) for n, f in [(3, "all"), (4, "square"), (4, "even")])
    expect = ((6, 51, 71, 176, 547), (10, 225, 267, 880, 2992), (10, 280, 238, 1533, 6126))
    check(tab == expect, "coset-census")
    check(heis() == (432, 297), "Heisenberg-census")
    check(surface_checks() == [(0, 1, 1), (1, 1, 10), (3, 1, 33), (6, 1, 76), (10, 1, 145)], "genus")
    check(grid_checks()[-1] == (48, 972), "end-models")
    print("Finite coset graphs: (subgroups, retained, leaf rejected, deletions, edges)")
    print(tab)
    print("Heisenberg(3): 432 generating ordered pairs; 297 commuting pairs; Nielsen permutations exact")
    print("Euler and peripheral orbit tests m=2..6; grid/tree shell tests r=1..6 PASS")


def mutations():
    return [
        ("a > b for i", "a >= 0 for i"),
        ("(1, 3) for i", "(1, 2) for i"),
        ("tuple(a[b[i]] for i", "tuple(b[i] for i"),
        ("y = mul[x][g]", "y = mul[g][g]"),
        ("list(h) + [x]", "list(h)"),
        ("mul[x][y] for y in h", "mul[x][0] for y in h"),
        ("cs[k] + cs[l]", "cs[k] + cs[k]"),
        ("if b & w:", "if b == w:"),
        ("len(t) < 2 for t", "len(t) < 3 for t"),
        ("len(close(mul, h | k | l))", "len(close(mul, h))"),
        ("y != banned and", "y == banned and"),
        ("sum(map(len, adj[:n]))", "len(adj[:n])"),
        ("deleted += 1", "deleted += n"),
        ("c + f + a * e", "c + f + a * b"),
        ("(b + e) % 3", "(b + d) % 3"),
        ("mul[mul[x][x]][x] == 0", "mul[x][x] == 0"),
        ("mul[9][3] != mul[3][9]", "mul[9][3] == mul[3][9]"),
        ("(mul[a][a], b)", "(mul[a][a], a)"),
        ("(mul[a][b], b) for a, b in allpairs", "(mul[a][b], mul[a][b]) for a, b in allpairs"),
        ("(a + b) % m for a, b", "(a + a) % m for a, b"),
        ("(-1, -1, -1)", "(0, 0, 0)"),
        ("2 + m ** 2 - p", "2 + m ** 2 + p"),
        ("2 + m ** 2 - t", "2 + m ** 2 + t"),
        ("2 + 2 * m ** 3 - f", "2 + m ** 3 - f"),
        ("max(abs(i), abs(j)) == r", "abs(i) + abs(j) == r"),
        ("w[-1] != -s", "w[-1] != s + 1"),
    ]


def mutate():
    s = Path(__file__).read_bytes().decode("ascii")
    body, tail = s.split("\ndef mutations():", 1)
    flags = ["-B", "-S"]
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    modes = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    env = dict(os.environ, A2384_CHILD=modes)
    with tempfile.TemporaryDirectory() as tmp:
        worker = Path(tmp).joinpath("candidate.py")
        for k, (old, new) in enumerate(mutations(), 1):
            check(body.count(old) == 1 and "\n" not in old + new, "unique single-line mutant %d" % k)
            altered = body.replace(old, new) + "\ndef mutations():" + tail
            check(sum(a != b for a, b in zip(s.splitlines(), altered.splitlines())) == 1, "physical")
            worker.write_bytes(altered.encode("ascii"))
            p = subprocess.run([sys.executable] + flags + [str(worker)], env=env, capture_output=True, timeout=20)
            check(p.returncode == 7 and p.stdout.startswith(b"CHECK-FAIL:") and p.stderr == b"", "kill %d" % k)
    print("Physical one-line mutants killed: %d/%d; child flags checked" % ((len(mutations()),) * 2))


if __name__ == "__main__":
    wanted = os.environ.get("A2384_CHILD")
    if wanted and wanted != "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize):
        raise RuntimeError("child flags differ")
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            run()
        else:
            raise ValueError("unexpected arguments")
    except (ValueError, IndexError, KeyError) as exc:
        print("CHECK-FAIL:", exc)
        sys.exit(7)
