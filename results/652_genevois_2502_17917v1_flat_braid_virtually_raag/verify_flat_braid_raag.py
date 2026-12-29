import itertools
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(condition, label):
    if not condition:
        raise ValueError(label)


def span(cols):
    a = {0}
    for col in cols:
        a = a | {v ^ col for v in a}
    return a


def count_orbits(cols, ids, total):
    image = span(cols[i - 1] for i in ids)
    need(total % len(image) == 0, "index")
    return total // len(image)


def cliques(m):
    counts = [0] * (m + 1)
    for mask in range(1 << m):
        if mask & (mask << 1) == 0:
            counts[bin(mask).count("1")] += 1
    return [v for v in counts if v]


def euler(m):
    co = cliques(m)
    return sum((-1) ** k * c * (1 << (m - k)) for k, c in enumerate(co))


def splitting():
    ca = (1, 2, 2, 4, 4, 8)
    cb = (1, 2, 2, 16, 4, 4, 8)
    for cols, n in ((ca, 16), (cb, 32)):
        need(len(span(cols)) == n, "quotient order")
        for sub in itertools.chain.from_iterable(itertools.combinations(range(len(cols)), k)
                                                  for k in range(len(cols) + 1)):
            if all(y - x >= 2 for x, y in zip(sub, sub[1:])):
                need(len(span(cols[i] for i in sub)) == 1 << len(sub), "finite special subgroup kernel")
    parts = ((1, 2, 3, 5, 6), (1, 2, 4, 5, 6), (1, 2, 5, 6))
    other = ((1, 2, 3, 5, 6, 7), (1, 2, 4, 6, 7), (1, 2, 6, 7))
    for cols, data, total, expected in ((ca, parts, 16, (1, 1, 1)), (cb, other, 32, (2, 1, 2))):
        vv, ww, ee = map(set, data)
        need(vv & ww == ee and vv | ww == set(range(1, len(cols) + 1)), "join overlap")
        need(all(abs(i - j) == 1 for i in vv - ee for j in ww - ee), "absent relations")
        need(tuple(count_orbits(cols, part, total) for part in data) == expected, "tree orbits")
    pure = ((2, 1), (3, 7), (4, 31), (5, 91))
    for m, minus in pure:
        need(euler(m) * math.factorial(m + 1) == (1 - minus) * (1 << m), "small Euler")
    path = {(0, 1), (1, 2), (2, 3)}
    cycle = {(0, 1), (1, 2), (2, 3), (0, 3)}
    twin = cycle | {(0, 5), (1, 4), (4, 5)}
    for m, degree, vertices, edges in ((6, 16, 4, path), (7, 32, 6, twin)):
        need(not any({(i, j), (i, k), (j, k)} <= edges
                     for i, j, k in itertools.combinations(range(vertices), 3)), "triangles")
        need(euler(m) * degree == (1 - vertices + len(edges)) * (1 << m), "kernel Euler")
    need(cliques(6) == [1, 6, 10, 4] and cliques(7) == [1, 7, 15, 10, 1], "cliques")
    abel = tuple(1 << i for i in range(6))
    need(tuple(count_orbits(abel, part, 64) for part in parts) == (2, 2, 4), "commutator square")
    need(4 - 2 - 2 + 1 == 1, "commutator Betti")


def components(verts):
    v = sorted(verts)
    parts = []
    for x in v:
        if parts and x == parts[-1][-1] + 1:
            parts[-1].append(x)
        else:
            parts.append([x])
    return parts


def cuts():
    for m in range(9, 50):
        full = set(range(1, m + 1))
        wanted = [[1, 2], [4, 5, 6], [m - 1, m]]
        s = set(itertools.chain.from_iterable(wanted))
        need(len(s) == 7 and components(s) == wanted, "three factors")
        allowed = set(range(3, m - 1))
        need(full - s <= allowed and {4, 6} <= allowed, "admissible cuts")
        for i in allowed:
            cc = components(full - {i})
            need(len(cc) == 2 and min(map(len, cc)) >= 2, "maximal joins")
        need(components(s - {4})[1] == [5, 6], "right peripheral")
        need(components(s - {6})[1] == [4, 5], "left peripheral")
    need(not any(components({1, 2, i, i + 1, i + 2, 7, 8}) == [[1, 2], [i, i + 1, i + 2], [7, 8]]
                 for i in range(1, 7)), "nine strands threshold")


def pairings(verts):
    if not verts:
        yield {}
        return
    a = verts[0]
    for i in range(1, len(verts)):
        b = verts[i]
        for dic in pairings(verts[1:i] + verts[i + 1:]):
            yield dic | {a: b, b: a}


def subsets(n, gens):
    unseen = set(range(n))
    groups = []
    while unseen:
        q = [min(unseen)]
        seen = set(q)
        for x in q:
            for f in gens:
                y = f[x]
                if y not in seen:
                    seen.add(y)
                    q.append(y)
        unseen -= seen
        groups.append(seen)
    return groups


def boundary_circuits(ref, mid, left, right):
    n = len(ref)
    out = []
    for domain in subsets(n, (ref, mid)):
        s = min(domain)
        x = s
        path = []
        while True:
            path.extend((x, ref[x]))
            x = mid[ref[x]]
            if x == s:
                break
            need(len(path) <= n, "translation period")
        need(set(path) == domain and len(path) == len(domain), "edge multiplicity")
        odd = set()
        for i in path:
            odd.symmetric_difference_update({(0, left[i]), (1, right[i])})
        need(not odd, "cycle boundary")
        out.append(sum(1 << i for i in path))
    total = 0
    for v in out:
        need(not (total & v), "same-family disjointness")
        total ^= v
    need(total == (1 << n) - 1, "all-edge chain")
    return tuple(out)


def peripheral():
    counts = []
    for n in (4, 8):
        e = list(range(n))
        a = [i ^ 1 for i in e]
        c = [i ^ 2 for i in e]
        left = [i // 4 for i in e]
        count = 0
        for b in pairings(e):
            if len(subsets(n, (a, b, c))) != 1:
                continue
            right = [min(i, b[i]) for i in e]
            rank = n - len(set(left)) - len(set(right)) + 1
            need(rank == 1 + n // 4, "free rank")
            xs = boundary_circuits(a, b, left, right)
            ys = boundary_circuits(c, b, left, right)
            dep = 0
            for chain in xs + ys:
                dep ^= chain
            need(not dep and xs and ys, "nonempty dependence")
            count += 1
        counts.append(count)
    need(counts == [3, 96], "connected covers")
    a, b = [1, 0, 3, 2], [2, 3, 0, 1]
    path = [0, a[0], b[a[0]], a[b[a[0]]]]
    need(path == [0, 1, 3, 2] and b[path[-1]] == 0, "primitive circuit")
    need(span([1, 2]) != span([2, 4]), "peripheral abelian images")


def middle():
    full = set(range(1, 9))
    lv, rv = full - {5}, full - {4}
    edge = lv & rv
    need(components(lv) == [[1, 2, 3, 4], [6, 7, 8]], "left split")
    need(components(rv) == [[1, 2, 3], [5, 6, 7, 8]], "right split")
    need(components(edge) == [[1, 2, 3], [6, 7, 8]], "edge split")
    need(not any(all(abs(j - k) >= 2 for k in edge) for j in full - edge), "edge link")
    need(all(any(abs(j - k) == 1 for k in edge) for j in edge), "edge cones")
    for size in (3, 4):
        need(4 * euler(size) == -(1 << size), "block characteristic")
    for x, y in ((3, 4), (4, 3), (3, 3)):
        need(16 * euler(x) * euler(y) == 1 << (x + y), "stabilizer Euler")
    for p, q in itertools.product(range(2, 16), repeat=2):
        for r in range(2, p + 1):
            for s in range(2, q + 1):
                if (p, q) != (r, s):
                    need(1 - r - s + r * s < (p - 1) * (q - 1), "proper parabolic Euler")
    for size in range(6, 60):
        ds = set(range(1, size))
        vis = {1}
        while True:
            nxt = vis | {j for j in ds if any(abs(i - j) >= 3 for i in vis)}
            if nxt == vis:
                break
            vis = nxt
        need(set().union(*({i, i + 1} for i in vis)) == set(range(1, size + 1)), "square support")
        need(size == 6 or vis == ds, "square connectedness")


def run():
    splitting()
    cuts()
    peripheral()
    middle()
    print("indices 16 32; commutator quotient cycle rank 1; cut templates 9..49")
    print("middle split: two blocks of characteristic -one quarter; square support verified")
    print("connected labelled peripheral covers: 3 + 96; all-edge dependency verified")


# Mutation driver.
CHANGES = (
    ("lv, rv = full - {5}, full - {4}", "lv, rv = full - {6}, full - {4}"),
    ("4 * euler(size)", "2 * euler(size)"),
    ("16 * euler(x) * euler(y)", "8 * euler(x) * euler(y)"),
    ("1 - r - s + r * s", "2 - r - s + r * s"),
    ("abs(i - j) >= 3", "abs(i - j) >= 4"),
    ("ca = (1, 2, 2, 4, 4, 8)", "ca = (1, 2, 1, 4, 4, 8)"),
    ("2, 16, 4, 4, 8)", "2, 4, 4, 4, 8)"),
    ("(1, 2, 5, 6))", "(1, 3, 5, 6))"),
    ("(1, 2, 6, 7))", "(1, 2, 5, 7))"),
    ("(2, 1, 2)", "(1, 1, 2)"),
    ("(1, 1, 1)", "(1, 2, 1)"),
    ("(4, 31)", "(4, 30)"),
    ("(5, 91)", "(5, 90)"),
    ("mask << 1", "mask << 2"),
    ("(2, 3), (0, 3)", "(2, 3), (0, 2)"),
    ("(1, 4), (4, 5)", "(1, 5), (4, 5)"),
    ("(2, 2, 4)", "(2, 2, 3)"),
    ("[4, 5, 6], [m - 1, m]", "[3, 5, 6], [m - 1, m]"),
    ("allowed = set(range(3, m - 1))", "allowed = set(range(3, m - 2))"),
    ("s - {4}", "s - {5}"),
    ("s - {6}", "s - {5}"),
    ("mid[ref[x]]", "mid[x]"),
    ("(0, left[i]), (1, right[i])", "(0, i), (1, right[i])"),
    ("== (1 << n) - 1", "== (1 << n) - 2"),
    ("== 1 + n // 4", "== 2 + n // 4"),
    ("[3, 96]", "[3, 95]"),
    ("[0, 1, 3, 2]", "[0, 1, 2, 3]"),
    ("span([2, 4])", "span([2, 1])"),
)


def mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    header, driver = src.split("# Mutation driver.", 1)
    flags = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as d:
        for i, (old, new) in enumerate(CHANGES):
            need(header.count(old) == 1, "mutation anchor " + str(i))
            path = Path(d, "case_" + str(i) + ".py")
            path.write_bytes((header.replace(old, new) + "# Mutation driver." + driver).encode("ascii"))
            proc = subprocess.run(flags + [os.fspath(path)], capture_output=True, timeout=15)
            need(proc.returncode == 2 and b"CHECK FAILED:" in proc.stderr, "survivor or crash " + str(i))
    print("physical mutants killed:", len(CHANGES), "; survivors: 0")


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            run()
        else:
            raise ValueError("unknown option")
    except ValueError as error:
        print("CHECK FAILED:", error, file=sys.stderr)
        sys.exit(2)
