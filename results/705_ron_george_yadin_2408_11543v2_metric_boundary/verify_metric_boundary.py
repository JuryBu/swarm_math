"""Finite exact witnesses for a length-gradient argument; no infinite theorem is tested by exhaustion."""
import collections
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def need(ok, label):
    if not ok:
        raise Mismatch(label)


def mul(g, h):
    a, e = g
    b, f = h
    return a + (-1) ** e * b, (e + f) % 2


def inv(g):
    a, e = g
    return -((-1) ** e) * a, e


def length(g):
    a, e = g
    return max(3 * abs(a), e)


def dist(g, h):
    return length(mul(inv(g), h))


def principal(g, x):
    return dist(g, x) - length(g)


def limiting(sign, x):
    return -3 * sign * x[0]


def action(v, fun, x):
    w = inv(v)
    return fun(mul(w, x)) - fun(w)


def edge_change(s, x):
    return length(mul(s, x)) - length(x)


def signof(n):
    return 1 if n > 0 else -1


def rod(n, t):
    k = t % 7
    return max(2 * abs(n), min(k, 7 - k))


def rod_h(n, t, x, y):
    return rod(x - n, y - t) - rod(n, t)


def grid_dist(p, q):
    return abs(p[0] - q[0]) + abs(p[1] - q[1])


def slice_h(j, p):
    return -p[0] + abs(p[1] - j) - abs(j)


def shell(r):
    return {(a, b) for a in range(-r, r + 1) for b in range(-r, r + 1) if max(abs(a), abs(b)) == r}


def shell_edges(points):
    return {p: {(p[0] + i, p[1] + j) for i, j in ((0, 1), (1, 0), (-1, 0), (0, -1))} & points for p in points}


def visit(graph, start):
    seen = {start}
    queue = collections.deque([start])
    while queue:
        p = queue.popleft()
        for q in graph[p] - seen:
            seen.add(q)
            queue.append(q)
    return seen


def shear(g, h):
    a, b, z = g
    x, y, w = h
    return a + x, b + y, (z + w + a * y) % 5


def back(g):
    a, b, z = g
    return -a, -b, (a * b - z) % 5


def comm(g, h):
    return shear(shear(g, h), shear(back(g), back(h)))


def test_lifts():
    unit = (0, 0, 0)
    pts = list(itertools.product(range(-2, 3), range(-2, 3), range(5)))
    for g in pts:
        need(shear(g, back(g)) == shear(back(g), g) == unit, "central extension inverse")
        five = unit
        for _ in range(5):
            five = shear(five, g)
        for h in pts:
            a, b, _ = g
            x, y, _ = h
            c = comm(g, h)
            need(c == (0, 0, (a * y - b * x) % 5), "determinant commutator")
            need(shear(c, h) == shear(h, c) and shear(c, g) == shear(g, c), "central kernel")
            need(comm(five, h) == unit, "commuting power")
    return len(pts) ** 2


def test_dihedral():
    unit = (0, 0)
    trans = (1, 0)
    refl = (0, 1)
    need(mul(refl, trans) == (-1, 1) and mul(trans, refl) == (1, 1), "order of left action")
    points = list(itertools.product(range(-3, 4), range(2)))
    for g, x in itertools.product(points, repeat=2):
        a, e = g
        b, f = x
        expected = max(3 * abs(a - b), int(e != f))
        need(dist(g, x) == expected, "independent dihedral distance table")
        need(inv(g) == ((-a if e == 0 else a), e), "dihedral inverse table")
        need(mul(inv(g), g) == unit and mul(g, inv(g)) == unit, "two-sided inverse")
        need(principal(g, x) == expected - max(3 * abs(a), e), "normalized point kernel")
        for z in points:
            need(dist(g, z) <= dist(g, x) + dist(x, z), "triangle inequality")
            need(dist(mul(z, g), mul(z, x)) == dist(g, x), "left invariance")
            need(mul(mul(g, x), z) == mul(g, mul(x, z)), "associativity")
            need(action(z, lambda p: principal(g, p), x) == principal(mul(z, g), x), "finite action table")
    for n, t, x in itertools.product((-13, -9, 9, 13), range(2), points):
        g = n, t
        sg = signof(n)
        need(sg * n == abs(n), "tail orientation")
        need(principal(g, x) == limiting(sg, x), "tail functional")
        for s in points:
            need(action(s, lambda z: principal(g, z), x) == principal(mul(s, g), x), "equivariance")
            chi = lambda z: limiting(sg, z)
            r = 1 if s[1] == 0 else -1
            need(action(s, chi, x) == limiting(sg * r, x), "boundary flip")
            need(edge_change(s, g) == principal(g, inv(s)), "left increment")
            if s[1] == 0:
                need(edge_change(s, g) == -limiting(sg, s), "frozen negative character")
                need(length(g) + limiting(sg, g) == 0, "component constant")
    need(length(trans) == 3 and length(refl) == 1, "non-word calibration")
    return len(points) ** 3


def test_rod():
    for n, t in itertools.product(range(-5, 6), range(-9, 10)):
        k = min(abs(t - 7 * v) for v in range(-3, 4))
        need(rod(n, t) == max(2 * abs(n), k), "cyclic fiber calibration")
    for n, t, x, y in itertools.product((-12, -8, 8, 12), range(7), range(-4, 5), range(7)):
        need(rod_h(n, t, x, y) == -2 * signof(n) * x, "finite fiber tails")
    pts = list(itertools.product(range(-4, 5), range(7)))
    kernel = {(x, y) for x, y in pts if rod_h(12, 1, x, y) == rod_h(-12, 3, x, y) == 0}
    need(kernel == {(0, y) for y in range(7)}, "joint kernel, not action kernel")
    for g, x in itertools.product(pts, repeat=2):
        n, t = g
        b, f = x
        need(rod(n + b, t + f) <= rod(n, t) + rod(b, f), "product triangle")
    return len(pts) ** 2


def test_grid():
    origin = (0, 0)
    pts = list(itertools.product(range(-5, 6), repeat=2))
    need(grid_dist((-2, 4), (3, -1)) == 10, "grid distance calibration")
    rows = []
    for j in range(-4, 5):
        v = (13, j)
        row = tuple(slice_h(j, p) for p in pts)
        row2 = tuple(grid_dist(v, p) - grid_dist(v, origin) for p in pts)
        need(row == row2, "rank-two slice formula")
        need([b for b in range(-5, 6) if slice_h(j, (0, b)) == -abs(j)] == [j], "transverse minimum")
        rows.append(row)
    need(len(set(rows)) == 9, "distinct lattice boundary samples")
    for r in range(1, 7):
        ring = shell(r)
        graph = shell_edges(ring)
        need(len(ring) == 8 * r, "shell cardinality")
        need(all(len(nb) == 2 for nb in graph.values()), "shell degree")
        need(visit(graph, (r, 0)) == ring, "exterior connectivity witnesses")
        for a, b in itertools.product(range(-2, 3), repeat=2):
            if a or b:
                vals = [a * x + b * y for x, y in ring]
                need(min(vals) == -r * (abs(a) + abs(b)), "affine obstruction lower tail")
                need(max(vals) == r * (abs(a) + abs(b)), "affine obstruction upper tail")
    return len(rows), len(pts)


def baseline():
    triples = test_dihedral()
    pairs = test_rod()
    rows, cols = test_grid()
    lifts = test_lifts()
    return "PASS dihedral_triples=%d rod_pairs=%d lattice_rows=%d lattice_sites=%d shells=6 lift_pairs=%d" % (
        triples, pairs, rows, cols, lifts)


# Every pair edits only a single executable mathematical line, not the check harness.
def mutations():
    return [
        ("(z + w + a * y) % 5", "(z + w + b * x) % 5"),
        ("(a * b - z) % 5", "(-z) % 5"),
        ("shear(back(g), back(h))", "shear(back(h), back(g))"),
        ("a + (-1) ** e * b", "a + b"),
        ("(e + f) % 2", "e"),
        ("-((-1) ** e) * a, e", "-a, e"),
        ("max(3 * abs(a), e)", "max(2 * abs(a), e)"),
        ("max(3 * abs(a), e)", "3 * abs(a) + e"),
        ("length(mul(inv(g), h))", "length(mul(g, inv(h)))"),
        ("dist(g, x) - length(g)", "dist(g, x) - length(x)"),
        ("-3 * sign * x[0]", "3 * sign * x[0]"),
        ("-3 * sign * x[0]", "-3 * sign * x[0] + x[1]"),
        ("w = inv(v)", "w = v"),
        ("fun(mul(w, x)) - fun(w)", "fun(mul(x, w)) - fun(w)"),
        ("fun(mul(w, x)) - fun(w)", "fun(mul(w, x))"),
        ("length(mul(s, x)) - length(x)", "length(mul(x, s)) - length(x)"),
        ("1 if n > 0 else -1", "1 if n > 0 else 0"),
        ("k = t % 7", "k = t % 6"),
        ("min(k, 7 - k)", "k"),
        ("max(2 * abs(n), min(k, 7 - k))", "2 * abs(n) + min(k, 7 - k)"),
        ("rod(x - n, y - t) - rod(n, t)", "rod(x + n, y - t) - rod(n, t)"),
        ("abs(p[0] - q[0]) + abs(p[1] - q[1])", "abs(p[0] - q[0])"),
        ("-p[0] + abs(p[1] - j) - abs(j)", "-p[0] + abs(p[1] + j) - abs(j)"),
        ("-p[0] + abs(p[1] - j) - abs(j)", "-p[0] + abs(p[1] - j)"),
        ("max(abs(a), abs(b)) == r", "abs(a) + abs(b) == r"),
        ("(0, -1))} & points", "(0, 1))} & points"),
    ]


def mode():
    s = sys.flags
    return (int(s.dont_write_bytecode), int(s.no_site), s.optimize)


def child_args():
    b, s, o = mode()
    args = [sys.executable] + ["-B"] * b + ["-S"] * s + ["-O"] * o
    return args


def run_mutations():
    source = pathlib.Path(__file__).read_bytes().decode("ascii").splitlines(keepends=True)
    cutoff = next(i for i, line in enumerate(source) if line.startswith("def test_lifts"))
    killed = 0
    drv_src = (
        "import importlib.util, sys\n"
        "sp = importlib.util.spec_from_file_location('cand', sys.argv[1])\n"
        "m = importlib.util.module_from_spec(sp)\n"
        "sp.loader.exec_module(m)\n"
        "if sys.argv[2] != ','.join(map(str, m.mode())):\n"
        "    print('MODE MISMATCH')\n"
        "    sys.exit(3)\n"
        "try:\n"
        "    print(m.baseline())\n"
        "except m.Mismatch as exc:\n"
        "    print('FAIL: ' + str(exc))\n"
        "    sys.exit(1)\n"
    )
    with tempfile.TemporaryDirectory() as tmp:
        path = pathlib.Path(tmp).joinpath("candidate.py")
        drv = pathlib.Path(tmp).joinpath("run_mut.py")
        drv.write_bytes(drv_src.encode("ascii"))
        for old, new in mutations():
            ids = [i for i, line in enumerate(source[:cutoff]) if old in line]
            need(len(ids) == 1, "unique mutation target: " + old)
            i = ids[0]
            copy = source[:]
            copy[i] = copy[i].replace(old, new)
            need(sum(a != b for a, b in zip(copy, source)) == 1, "physical single line")
            path.write_bytes("".join(copy).encode("ascii"))
            expect_mode = ",".join(map(str, mode()))
            proc = subprocess.run(child_args() + [str(drv), str(path), expect_mode], capture_output=True)
            need(proc.returncode == 1 and not proc.stderr and proc.stdout.startswith(b"FAIL: "), "kill: " + old)
            killed += 1
    return "PASS physical_mathematical_mutants=%d/%d" % (killed, len(mutations()))


def main():
    args = sys.argv[1:]
    if args == ["--mutate"]:
        baseline()
        print(run_mutations())
    elif not args:
        print(baseline())
    else:
        return 2
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Mismatch as exc:
        print("FAIL: " + str(exc))
        sys.exit(1)
