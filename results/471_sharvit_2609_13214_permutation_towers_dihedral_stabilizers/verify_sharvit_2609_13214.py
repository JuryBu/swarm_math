import ast
import hashlib
import itertools
import math
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Bad(Exception):
    pass


def check(ok, tag):
    if not ok:
        raise Bad(tag)


def unit(n):
    return tuple(range(n))


def mul(p, q):
    return tuple(p[i] for i in q)


def inverse(p):
    return tuple(p.index(i) for i in range(len(p)))


def length(p):
    return sum(x > y for i, x in enumerate(p) for y in p[i + 1:])


def cycles(p):
    seen = set()
    c = 0
    for i in p:
        if i not in seen:
            c += 1
            while i not in seen:
                seen.add(i)
                i = p[i]
    return c


def support(p):
    return {i for i in range(1, len(p)) if max(p[:i]) >= i}


def avoid(p):
    for i, j, k in itertools.combinations(range(len(p)), 3):
        if p[i] > p[j] > p[k]:
            return False
    for i, j, k, h in itertools.combinations(range(len(p)), 4):
        if p[k] < p[h] < p[i] < p[j]:
            return False
    return True


def match(n, edges):
    p = list(range(n))
    for j in edges:
        p[j-1], p[j] = p[j], p[j-1]
    return tuple(p)


def brick(n):
    return match(n, range(n-1, 0, -2))


def pair_test(n):
    good = 0
    checks = 0
    for p in itertools.permutations(range(n)):
        ell = length(p)
        t = n - cycles(p)
        edges = support(p)
        check(ell >= t and (ell == t) == (ell == len(edges)) == avoid(p), "boolean")
        if ell != t:
            continue
        good += 1
        for mask in range(1 << (n-1)):
            if mask & (mask << 1):
                continue
            a = {j for j in range(1, n) if mask & (1 << (j-1))}
            count = cycles(mul(match(n, a), p))
            check(count == cycles(p) + len(a & edges) - len(a - edges), "chords")
            checks += 1
    return good, checks


def tower_rows(limit):
    prev = {(0,): (1, 0, 1)}
    rows = []
    for k in range(2, limit+1):
        pb = brick(k-1) + (k-1,)
        check(length(brick(k)) == k//2 and cycles(mul(inverse(pb), brick(k))) == 1, "brick witness")
        ps = list(itertools.permutations(range(k)))
        us = [p for p in ps if cycles(p) == 1]
        lengths = {p: length(p) for p in ps}
        cur = {}
        for h, (mass, cost, ways) in prev.items():
            h = h + (k-1,)
            for u in us:
                p = mul(h, u)
                val = cost + lengths[p]
                old, low, nb = cur.get(p, (0, val, 0))
                tot = nb + ways if val == low else (ways if val < low else nb)
                cur[p] = old + mass, min(val, low), tot
        total = sum(z[0] for z in cur.values())
        best = min(z[1] for z in cur.values())
        win = sum(z[2] for z in cur.values() if z[1] == best)
        check(best == k*k//4 and win == 1 and cur[brick(k)][1] == best, "tower")
        check(total == math.prod(math.factorial(j) for j in range(1, k)), "tower count")
        rows.append((k, total, best, win))
        prev = cur
    return rows


def direct(limit):
    hist = [[], [(0, (0,))]]
    for k in range(2, limit+1):
        ll = {p: length(p) for p in itertools.permutations(range(k))}
        q = [u for u in ll if cycles(u) == 1]
        hist.append([(s + ll[v], v) for s, p in hist[-1] for u in q for v in [mul(p+(k-1,), u)]])
    return [(k, len(xs), min(xs)[0], sum(t == minval for t, _ in xs))
            for k, xs in enumerate(hist) if k >= 2 for minval in [min(xs)[0]]]


def signed(s):
    return tuple(v + len(s) if v < 0 else v + len(s) - 1 for v in tuple(-x for x in reversed(s)) + s)


def blength(s):
    neg = sum(x < 0 for x in s)
    pairs = sum((a > b) + (-a > b) for i, a in enumerate(s) for b in s[i+1:])
    return neg + pairs


def signed_rows(limit):
    prev = {(): (1, 0, 1)}
    out = []
    for k in range(1, limit+1):
        ss = [tuple(x*y for x, y in zip(p, s)) for p in itertools.permutations(range(1, k+1))
              for s in itertools.product((-1, 1), repeat=k)]
        letters = [tuple([-1] + list(range(2, k+1)))]
        for j in range(1, k):
            letters.append(tuple(i+1 for i in match(k, [j])))
        ids = tuple(range(1, k+1))
        dist = {signed(ids): 0}
        queue = [signed(ids)]
        for p in queue:
            for t in letters:
                v = mul(p, signed(t))
                if v not in dist:
                    dist[v] = dist[p]+1
                    queue.append(v)
        check(all(dist[signed(s)] == blength(s) for s in ss), "signed length")
        b = signed(ids)
        for t in letters[::-2]:
            b = mul(b, signed(t))
        neg = tuple(-j for j in range(1, k+1))
        prev_neg = neg[:-1] + (k,)
        check((cycles(mul(inverse(signed(prev_neg)), signed(neg))) == 1) == (k == 1), "B longest")
        cur = {}
        for h, (mass, cost, ways) in prev.items():
            ih = inverse(signed(h+(k,)))
            for s in ss:
                if cycles(mul(ih, signed(s))) != 1:
                    continue
                val = cost + blength(s)
                old, low, nb = cur.get(s, (0, val, 0))
                count = nb+ways if val == low else (ways if val < low else nb)
                cur[s] = old+mass, min(low, val), count
        best = min(v[1] for v in cur.values())
        wins = [s for s, v in cur.items() if v[1] == best]
        check(len(wins) == 1 and cur[wins[0]][2] == 1 and signed(wins[0]) == b, "signed brick")
        check(best == (k+1)**2//4, "signed cost")
        out.append((k, sum(v[0] for v in cur.values()), best))
        prev = cur
    return out


def subgroup(a, b):
    one = unit(len(a))
    seen = {one}
    stack = [one]
    for h in stack:
        for g in (a, b):
            p = mul(h, g)
            if p not in seen:
                seen.add(p)
                stack.append(p)
    return frozenset(seen)


def edge(x, y):
    return tuple(sorted((x, y)))


def test_group(group, hset, a):
    one = unit(len(a))
    pending = set(group) - hset
    last = set()
    if len(hset) == 2:
        x = next(z for z in sorted(pending) if mul(z, a) != mul(a, z))
        last = {mul(h, x) for h in hset}
    path = [one]
    while pending:
        y = min(pending - last or pending)
        coset = {mul(h, y) for h in hset}
        y = min(coset - {mul(path[-1], a)})
        path.append(y)
        pending -= coset
    x = path[-1]
    b = next(b for b in sorted(hset) if b != one and mul(b, b) == one and subgroup(a, b) == hset
             and mul(inverse(x), mul(b, x)) != a)
    edges = set()
    for h in hset:
        hp = [mul(h, y) for y in path]
        edges.update(edge(u, v) for u, v in zip(hp, hp[1:]))
        edges.add(edge(h, mul(h, a)))
        edges.add(edge(hp[-1], mul(h, mul(b, x))))
    adj = {p: set() for p in group}
    for u, v in edges:
        adj[u].add(v)
        adj[v].add(u)
    check(all(len(nei) == 2 for nei in adj.values()), "degree")
    visited = {one}
    queue = [one]
    for y in queue:
        for z in adj[y] - visited:
            visited.add(z)
            queue.append(z)
    check(visited == set(group), "connected")
    labels = {v for u, w in edges if mul(inverse(u), w) == a for v in (u, w)}
    check(labels == hset, "marker")
    actual = {z for z in group if all(edge(mul(z, u), mul(z, v)) in edges for u, v in edges)}
    check(actual == hset, "stabilizer")


def dihedral(n):
    group = list(itertools.permutations(range(n)))
    one = unit(n)
    invs = [p for p in group if p != one and mul(p, p) == one]
    groups = {}
    for a, b in itertools.combinations(invs, 2):
        hset = subgroup(a, b)
        if hset not in groups:
            groups[hset] = a
    by = {}
    for h, a in groups.items():
        test_group(group, h, a)
        by[len(h)] = by.get(len(h), 0) + 1
    for a in invs:
        test_group(group, frozenset((one, a)), a)
    return sorted(by.items())


def small():
    check(brick(3) == (0, 2, 1), "brick parity")
    p = (2, 0, 1, 3)
    q = (0, 2, 3, 1)
    check(mul(p, q) == (2, 1, 3, 0), "product")
    check(inverse(p) == (1, 2, 0, 3) and length(p) == 2 and cycles(p) == 2, "basics")
    check(support(p) == {1, 2} and match(4, (1, 3)) == (1, 0, 3, 2), "cuts")
    check(pair_test(4) == (13, 65), "small chords")
    rows = tower_rows(4)
    check(rows == direct(4) == [(2, 1, 1, 1), (3, 2, 2, 1), (4, 12, 4, 1)], "small towers")
    check(signed_rows(3) == [(1, 1, 1), (2, 2, 2), (3, 16, 4)], "small B")
    check(dihedral(4) == [(4, 4), (6, 4), (8, 3)], "small D")


def main_run():
    small()
    rows = tower_rows(7)
    check(direct(6) == rows[:5], "direct")
    print("A towers (rank parameter, total, minimum, multiplicity):", rows)
    print("Boolean permutations / matching tests:", [pair_test(n) for n in range(2, 8)])
    print("B towers (rank, total, minimum):", signed_rows(4))
    print("Dihedral subgroups (single reflections also tested):", [dihedral(n) for n in (3, 4, 5)])


# END OF KERNEL
MUT = [
    ("tuple(p[i] for i in q)", "tuple(q[i] for i in p)"),
    ("tuple(p.index(i) for i in range(len(p)))", "tuple(p)"),
    ("sum(x > y for i", "sum(x < y for i"),
    ("p[i + 1:]", "p[i + 2:]"),
    ("c = 0", "c = 1"),
    ("max(p[:i]) >= i", "max(p[:i]) > i"),
    ("p[i] > p[j] > p[k]", "p[i] < p[j] < p[k]"),
    ("p[k] < p[h] < p[i] < p[j]", "p[k] < p[h] < p[j] < p[i]"),
    ("range(n-1, 0, -2)", "range(n-2, 0, -2)"),
    ("p[j-1], p[j] = p[j], p[j-1]", "p[j-1], p[j] = p[j-1], p[j]"),
    ("good += 1", "good += 2"),
    ("checks += 1", "checks += 2"),
    ("range(1 << (n-1))", "range(1 << (n-2))"),
    ("len(a & edges) - len(a - edges)", "len(a & edges) + len(a - edges)"),
    ("range(2, limit+1):\n        pb", "range(2, limit):\n        pb"),
    ("if cycles(p) == 1]", "if cycles(p) >= 1]"),
    ("val = cost + lengths[p]", "val = lengths[p]"),
    ("nb + ways if val == low", "nb + ways + 1 if val == low"),
    ("cur[p] = old + mass", "cur[p] = old + mass + 1"),
    ("min(val, low), tot", "max(val, low), tot"),
    ("best == k*k//4", "best == k*(k+1)//4"),
    ("total, best, win", "total, best, win+1"),
    ("for u in q for v", "for u in q[:1] for v"),
    ("return neg + pairs", "return pairs"),
    ("sum((a > b) + (-a > b)", "sum((a > b) + (-a < b)"),
    ("for t in letters[::-2]", "for t in letters[-2::-2]"),
    ("best == (k+1)**2//4", "best == k*k//4"),
    ("out.append((k, sum(v[0] for v in cur.values()), best))",
     "out.append((k, sum(v[0] for v in cur.values()), best+1))"),
    ("edges.add(edge(h, mul(h, a)))", "edges.add(edge(h, h))"),
    ("edges.add(edge(hp[-1], mul(h, mul(b, x))))", "edges.add(edge(hp[-1], hp[-1]))"),
    ("edges.update(edge(u, v) for u, v in zip(hp, hp[1:]))", "edges.update([])"),
    ("mul(inverse(u), w) == a", "mul(inverse(u), w) != a"),
    ("for v in (u, w)", "for v in (u,)"),
    ("in edges for u, v in edges", "in edges for u, v in ()"),
    ("by.get(len(h), 0) + 1", "by.get(len(h), 0) + 2"),
]


def source_checks(raw):
    check(raw.isascii() and b"\r" not in raw and not raw.startswith(b"#!"), "source encoding")
    check(raw.endswith(b"\n") and max(map(len, raw.splitlines())) <= 115, "source lines")
    for node in ast.walk(ast.parse(raw)):
        check(not isinstance(node, (ast.Assert, ast.Div)), "unsafe node")
        check(not isinstance(node, ast.Constant) or not isinstance(node.value, (float, complex)), "inexact")


def both(path, arg):
    outputs = []
    for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
        r = subprocess.run([sys.executable] + flags + [str(path)] + arg, capture_output=True, timeout=90)
        outputs.append((r.returncode, r.stdout, r.stderr))
    check(outputs[0] == outputs[1] and outputs[0][2] == b"", "child mode divergence")
    return outputs[0][:2]


def mutations():
    me = pathlib.Path(__file__)
    raw = me.read_bytes()
    source_checks(raw)
    code, output = both(me, [])
    check(code == 0 and output.startswith(b"A towers"), "baseline failure")
    print("Default dual-mode SHA256", hashlib.sha256(output).hexdigest(), "stderr 0")
    core, tail = raw.decode("ascii").split("# END OF KERNEL\n")
    receipts = []
    with tempfile.TemporaryDirectory() as folder:
        for i, (old, new) in enumerate(MUT):
            check(core.count(old) == 1, "selector " + str(i))
            text = core.replace(old, new) + "# END OF KERNEL\n" + tail
            fn = pathlib.Path(folder).joinpath("variant_" + str(i) + ".py")
            fn.write_bytes(text.encode("ascii"))
            code, out = both(fn, ["--probe"])
            check(code == 37 and out.startswith(b"REJECT:"), "survived " + str(i) + " " + str(out))
            receipts.append(str(i).encode("ascii") + b":" + out)
    digest = hashlib.sha256(b"".join(receipts)).hexdigest()
    print("Physical mutations:", len(MUT), "each rejected in both modes; transcript SHA256", digest)


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutations"]:
            mutations()
        elif sys.argv[1:] == ["--probe"]:
            small()
        elif not sys.argv[1:]:
            source_checks(pathlib.Path(__file__).read_bytes())
            main_run()
        else:
            raise Bad("argument")
    except Bad as exc:
        print("REJECT:", exc)
        sys.exit(37)
