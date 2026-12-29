"""Exact companion: use -B -S or -B -S -O, optionally with --mutate."""
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
FAIL = 71
HERE = pathlib.Path(__file__)


class CheckError(Exception):
    pass


def ck(condition):
    if not condition:
        raise CheckError()


def mul(a, b, n, q, r, h=0):
    x, i = a
    y, j = b
    return ((x + pow(r, i, n) * y + h * ((i + j) // q)) % n, (i + j) % q)


def inverse(a, n, q, r, h=0):
    x, i = a
    j = (-i) % q
    return ((-pow(r, j, n) * x - h * ((i + j) // q)) % n, j)


def quotient(s, group):
    return {mul(x, inverse(y, *group), *group) for x in s for y in s}


def witness():
    g = (1295, 2, 36, 0)
    n, q, r, _ = g
    ck(pow(r, q, n) == 1 and r not in (1, n - 1))
    a = [x + 6 * y for x in range(2, 6) for y in range(5)]
    b = [36 * x for x in range(5)]
    c = [216 * x for x in range(1, 6)]
    s, t, u = [list(itertools.product(z, range(q))) for z in (a, b, c)]
    ck(tuple(map(len, (s, t, u))) == (40, 10, 10))
    ck(len(s) * len(t) * len(u) == 4000)
    ck(3 * len(s) * len(t) * len(u) > 4 * n * q)
    qa, qb, qc = [quotient(z, g) for z in (s, t, u)]
    ck(tuple(map(len, (qa, qb, qc))) == (455, 34, 34))
    bc = {mul(v, w, *g) for v in qb for w in qc}
    ck(len(bc) == 993)
    ck(qa & bc == qb & qc == {(0, 0)})
    tab = [[0] * q for _ in range(q)]
    for v, w in itertools.product(qb, qc):
        if inverse(mul(v, w, *g), *g) in qa:
            tab[v[1]][w[1]] += 1
    ck(tab == [[1, 0], [0, 0]])
    return "N=1295 r=36 sizes=40,10,10 product=4000 ratio=400:259 Q=455,34,34 QTQU=993"


def coefficient_terms(lab, d, ell, j):
    m = len(lab)
    h = (j - 2 * d) % m
    k = (j - 2 * ell) % m
    terms = [(1, "A", j), (-1, "C", j), (1, "B", h), (-1, "A", h), (1, "C", k), (-1, "B", k)]
    return [(sign, pos) for sign, col, pos in terms if lab[pos] == col]


def carry_cycle(base, options):
    for first in range(-3, 4):
        states = {first}
        for opts in options:
            states = {(x + y) // base for x in states for y in opts if (x + y) % base == 0}
        if first in states:
            return True
    return False


def carry_checks():
    lab = "AABC"
    alph = [range(2, 6), range(5), range(5), range(1, 6)]
    for d, ell in itertools.product(range(2), repeat=2):
        options = []
        for j in range(4):
            terms = coefficient_terms(lab, d, ell, j)
            vals = (alph[idx] for _, idx in terms)
            options.append({sum(s * v for (s, _), v in zip(terms, vs)) for vs in itertools.product(*vals)})
        ck(carry_cycle(6, options) == (d == ell == 0))
    ok = 0
    for coords in itertools.product(range(-4, 5), repeat=3):
        residue = sum(v * 3 ** j for j, v in enumerate(coords)) % 26 == 0
        ck(carry_cycle(3, [{v} for v in coords]) == residue)
        ok += 1
    ck(ok == 729)
    ck(carry_cycle(6, [{-1}, {6}]) is True)
    ck(carry_cycle(6, [{-1}, {5}]) is False)
    return "independent digit automaton: four concrete layer pairs and 729 signed carry vectors"


def construction():
    checks = 0
    for q in range(2, 32):
        m = 2 * q
        base = 100 * q
        n = base ** m - 1
        r = base ** 2
        b = base - 7
        lab = "BC" + "A" * (m - 2)
        ck(pow(r, q, n) == 1)
        ck(all(pow(r, k, n) != 1 for k in range(1, q)))
        ck(q ** 3 * b ** m * (2 * q - 1) > q ** 3 * n)
        ck(50 * b ** m >= 43 * (n + 1))
        for d, ell in itertools.product(range(q), repeat=2):
            rows = [coefficient_terms(lab, d, ell, j) for j in range(m)]
            ck(max(map(len, rows)) <= 3)
            if q <= 5:
                def digit(s, j):
                    return 5 + (j + 3 * s + q) % 13
                value = sum(sum(s * digit(s, k) for s, k in row) * base ** j for j, row in enumerate(rows))
                def word(s, color):
                    return sum(digit(s, j) * base ** j for j, c in enumerate(lab) if c == color)
                v0 = word(1, "A") - word(-1, "C")
                v1 = word(1, "B") - word(-1, "A")
                v2 = word(1, "C") - word(-1, "B")
                ck(value % n == (v0 + r ** d * v1 + r ** ell * v2) % n)
            if ell:
                ck(len(rows[0]) == 1)
            elif d:
                ck(len(rows[2 * d + 1]) == 1)
            else:
                ck(all(len(z) == 2 and sum(sign for sign, _ in z) == 0 for z in rows))
            checks += 1
    ck(checks == 10415)
    return "all 10415 pairs of shifts for q=2..31; witness digits, carry budget and exact size bounds"


def general_formula():
    cases = [(3, 2, 2, 0), (4, 2, 3, 2), (7, 3, 2, 0), (11, 5, 3, 0)]
    total = 0
    for g in cases:
        n, q, r, h = g
        group = list(itertools.product(range(n), range(q)))
        for x in group:
            ck(mul(x, inverse(x, *g), *g) == mul(inverse(x, *g), x, *g) == (0, 0))
        for a, b, c in itertools.product(group, repeat=3):
            ck(mul(mul(a, b, *g), c, *g) == mul(a, mul(b, c, *g), *g))
        for indices in itertools.product(range(q), repeat=6):
            ip, i, jp, j, kp, k = indices
            d, e, f = ip - i, jp - j, kp - k
            for v in (0, 1):
                coords = [(i0 * 3 + pos * pos + v * (pos + 1)) % n for pos, i0 in enumerate(indices)]
                xp, x, yp, y, zp, z = coords
                direct = (0, 0)
                for a, aa, b, bb in ((xp, ip, x, i), (yp, jp, y, j), (zp, kp, z, k)):
                    direct = mul(direct, mul((a, aa), inverse((b, bb), *g), *g), *g)
                deg = d + e + f
                hpos = xp - pow(r, d % q, n) * x + pow(r, d % q, n) * yp - pow(r, (d + e) % q, n) * y
                hpos += pow(r, (d + e) % q, n) * zp - pow(r, deg % q, n) * z + h * (deg // q)
                ck(direct == (hpos % n, deg % q))
                total += 1
    ck(total == 32964)
    return "nonsplit carry h=2 in Q8; all layer sextuples in four groups, two coordinate samples each"


def sizes(order):
    return sorted(((a * b * c, a, b, c)
                   for a in range(1, order + 1) for b in range(a, order + 1) for c in range(b, order + 1)
                   if max(a * (b + c - 1), b * (a + c - 1), c * (a + b - 1)) <= order), reverse=True)


def finite_capacity(g):
    n, q, r, h = g
    group = list(itertools.product(range(q), range(n)))
    elems = [(x, i) for i, x in group]
    pos = {v: i for i, v in enumerate(elems)}
    count = n * q
    op = [[pos[mul(v, w, *g)] for w in elems] for v in elems]
    inv = [pos[inverse(v, *g)] for v in elems]
    diff = [[op[a][inv[b]] for b in range(count)] for a in range(count)]
    qcache = {}

    def quotients(k):
        if k not in qcache:
            gathered = set()
            for rest in itertools.combinations(range(1, count), k - 1):
                a = (0,) + rest
                gathered.add(tuple(sorted({diff[x][y] for x in a for y in a})))
            qcache[k] = sorted(gathered)
        return qcache[k]

    def extends(vertices, need, forbid):
        if need == 0:
            return True
        for i, v in enumerate(vertices):
            if len(vertices) - i < need:
                break
            keep = [w for w in vertices[i + 1:] if diff[v][w] not in forbid and diff[w][v] not in forbid]
            if extends(keep, need - 1, forbid):
                return True
        return False

    for value, a, b, c in sizes(count):
        if value <= count:
            return count
        for qa in quotients(a):
            for qb in quotients(b):
                if set(qa).intersection(qb) != {0}:
                    continue
                forbid = {op[x][y] for x in qa for y in qb}
                avail = [x for x in range(1, count) if x not in forbid and inv[x] not in forbid]
                if extends(avail, c - 1, forbid):
                    return value
    raise CheckError()


def small():
    rows = [((3, 2, 2, 0), 8), ((4, 2, 3, 0), 8), ((5, 2, 4, 0), 12),
            ((6, 2, 5, 0), 16), ((4, 2, 3, 2), 8), ((7, 3, 2, 0), 27)]
    for g, goal in rows:
        ck(finite_capacity(g) == goal)
    ck(sizes(55)[0] == (150, 5, 5, 6))
    ck(150 * 9 < 55 * 25)
    g = (11, 5, 3, 0)
    comps = [{((t * (1 - 3 ** i)) % 11, i) for i in range(5)} for t in range(11)]
    ruled = 0
    for a, b, c in itertools.combinations(comps, 3):
        bc = {mul(x, y, *g) for x in b for y in c}
        ck(len(a & bc) > 1)
        ruled += 1
    ck(ruled == 165)
    return "exact beta D6,D8,D10,D12,Q8,C7:C3=8,8,12,16,8,27; order55 integer relaxation max=150"


def layout(data):
    ck(data.isascii() and data.endswith(b"\n") and b"\r" not in data)
    ck(not data.startswith(b"#!") and max(map(len, data.splitlines())) <= 115)
    nodes = list(ast.walk(ast.parse(data)))
    ck(not any(isinstance(x, (ast.Div, ast.Assert)) for x in nodes))
    ck(not any(isinstance(x, ast.Constant) and type(x.value) in (float, complex) for x in nodes))
    ck(not any(isinstance(x, ast.Attribute) and x.attr == ("bit" + "_count") for x in nodes))


def mutations():
    return [
        ("(1295, 2, 36, 0)", "(1297, 2, 36, 0)"),
        ("for x in range(2, 6)", "for x in range(1, 6)"),
        ("for y in range(5)]", "for y in range(4)]"),
        ("b = [36 * x", "b = [35 * x"),
        ("c = [216 * x", "c = [215 * x"),
        ("(455, 34, 34)", "(455, 33, 34)"),
        ("len(bc) == 993", "len(bc) == 992"),
        ("[[1, 0], [0, 0]]", "[[0, 1], [0, 0]]"),
        ("(40, 10, 10)", "(40, 11, 10)"),
        ("len(u) == 4000", "len(u) == 4001"),
        ("range(1, 6)]", "range(0, 5)]"),
        ("(j - 2 * d) % m", "(j - d) % m"),
        ("(j - 2 * ell) % m", "(j + 2 * ell) % m"),
        ('lab = "AABC"', 'lab = "ABAC"'),
        ("(x + y) % base == 0", "(x + y) % base == 1"),
        ("if first in states:", "if -first in states:"),
        ("ok == 729", "ok == 728"),
        ("ck(carry_cycle(6, [{-1}, {6}])", "ck(carry_cycle(6, [{0}, {6}])"),
        ("m = 2 * q", "m = 2 * q + 1"),
        ("n = base ** m - 1", "n = base ** m + 1"),
        ("r = base ** 2", "r = base ** 3"),
        ("b = base - 7", "b = base - 17"),
        ('lab = "BC" +', 'lab = "CB" +'),
        ("rows[2 * d + 1]", "rows[2 * d]"),
        ("range(2, 32):", "range(2, 31):"),
        ("pow(r, i, n) * y", "pow(r, i, n) + y"),
        ("h * ((i + j) // q)", "h * ((i + j) % q)"),
        (" + h * (deg // q)", " - h * (deg + 1)"),
        ("deg % q))", "(deg + 1) % q))"),
        ("total == 32964", "total == 32965"),
        ("a * (b + c - 1)", "a * (b + c + 1)"),
        ("((7, 3, 2, 0), 27)", "((7, 3, 2, 0), 28)"),
        ("ruled == 165", "ruled == 164"),
        ("3 ** i)) % 11", "2 ** i)) % 11"),
    ]


def mutate():
    raw = HERE.read_bytes().decode("ascii")
    core, tail = raw.split("\ndef mutations():", 1)
    records = mutations()
    flags = (["-B"] if sys.flags.dont_write_bytecode else []) + (["-S"] if sys.flags.no_site else [])
    flags += ["-O"] * sys.flags.optimize
    mode = "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    with tempfile.TemporaryDirectory() as td:
        for ix, (old, new) in enumerate(records):
            lines = core.splitlines(keepends=True)
            hit = next((j for j, line in enumerate(lines) if old in line), None)
            ck(hit is not None and old != new)
            lines[hit] = lines[hit].replace(old, new, 1)
            script = "".join(lines) + "\ndef mutations():" + tail
            ck(sum(a != b for a, b in zip(raw.splitlines(), script.splitlines())) == 1)
            path = pathlib.Path(td, "changed_%02d.py" % ix)
            layout(script.encode("ascii"))
            path.write_bytes(script.encode("ascii"))
            cmd = [sys.executable] + flags + [str(path), "--child", mode]
            child = subprocess.run(cmd, capture_output=True)
            ck(child.returncode == FAIL and not child.stderr and child.stdout == b"COUNTERCHECK\n")
    total = (len(records), len(records))
    return "physical single-line mutants %d/%d; exit 71, stdout sentinel, empty stderr" % total


def main():
    args = sys.argv[1:]
    if args[:1] == ["--child"]:
        mode = "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if args[1:] != [mode]:
            return 74
    elif args not in ([], ["--mutate"]):
        return 75
    try:
        layout(HERE.read_bytes())
        lines = [witness(), carry_checks(), construction(), general_formula(), small()]
        if args == ["--mutate"]:
            lines.append(mutate())
        if args[:1] != ["--child"]:
            print("\n".join(lines))
    except CheckError:
        print("COUNTERCHECK")
        return FAIL
    return 0


if __name__ == "__main__":
    sys.exit(main())
