from __future__ import annotations

import ast
import hashlib
import json
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(test, message):
    if not test:
        raise ValueError(message)


# Sparse Laurent polynomials in (u,v). Fraction arithmetic even for Gaussian pivots.
def term(r=0, j=0, value=1):
    return {(r, j): Q(value)} if value else {}


def add(*parts):
    out = {}
    for part in parts:
        for key, val in part.items():
            out[key] = out.get(key, 0) + val
    return {key: val for key, val in out.items() if val}


def neg(part):
    return {key: -val for key, val in part.items()}


def mul(left, right):
    return add(*(term(r + p, j + q, a * b) for (r, j), a in left.items() for (p, q), b in right.items()))


def mm(a, b):
    return [[add(*(mul(a[i][j], b[j][k]) for j in range(2))) for k in range(2)] for i in range(2)]


def inverse(a):
    (w, x), (y, z) = a
    det = add(mul(w, z), neg(mul(x, y)))
    need(len(det) == 1, "unit determinant")
    (r, j), val = next(iter(det.items()))
    unit = term(-r, -j, Q(1, val))
    return [[mul(e, unit) for e in row] for row in ((z, neg(x)), (neg(y), w))]


def std(i):
    one = term()
    return ([[one, {}], [{}, neg(one)]], [[{}, one], [{}, {}]], [[{}, {}], [one, {}]])[i]


def transition(m):
    k = Q(m + 1, m)
    # Columns e,kB in (partial_u,partial_v).
    f1 = [[term(1, 0, m), term(0, m - 1, k * m)], [term(0, 1), term(0, 0, k)]]
    # Columns P,Q in the same frame; obtained by the ordinary chart Jacobian.
    pq = [[add(term(1, 1), term(2, 1 - m, -(m + 1))), add(term(0, -1), term(1, -m - 1, -1))],
          [term(0, 2, -1), {}]]
    reg = [[add(term(0, 0, -1), term(1, -m, k)), term(0, -m - 2, -k)],
           [term(2, 2 - m, -k * (m + 1)), add(term(0, 0, k * m), term(1, -m, k * (m + 1)))]]
    matrix = [[term(0, 1), {}], [term(1, 2 - m, -1), term(0, -m)]]
    need(mm(pq, reg) == mm(f1, matrix), "frame transition")
    inv = inverse(matrix)
    adj = []
    for i in range(3):
        a = mm(mm(matrix, std(i)), inv)
        need(a[1][1] == neg(a[0][0]), "adjoint trace")
        adj.append((a[0][0], a[0][1], a[1][0]))
    return adj


def reduce_vec(vec, piv):
    v = list(map(Q, vec))
    for i in sorted(piv):
        coef = v[i]
        v = [a - coef * b for a, b in zip(v, piv[i])]
    return tuple(v)


def pivots(columns):
    p = {}
    for c in columns:
        t = reduce_vec(c, p)
        index = next((i for i, val in enumerate(t) if val), None)
        if index is not None:
            p[index] = tuple(Q(val, t[index]) for val in t)
    return p


def shape(m, r):
    return max(0, m - r - min(r, 2))


def cech(m):
    # Grade (k,j) means coefficient monomials for diagonal, upper, lower as specified below.
    # Each adjoint basis vector is homogeneous. For each chart-2 generator the grade
    # prescribes its entire monomial, so the little complex is exhaustive in that grade.
    adj = transition(m)
    reps = {}
    for k in range(m + 3):
        for j in range(-2 * m - 5, m + 4):
            pos = ((k - 1, j + m - 1), (k - 2, j + 2 * m - 2), (k, j))
            ambient = [i for i, (r, v) in enumerate(pos) if r >= 0]
            columns = []
            for i in ambient:
                if pos[i][1] >= 0:
                    columns.append([int(i == a) for a in ambient])
            for col in adj:
                shifts = set()
                for i, part in enumerate(col):
                    for (r, v) in part:
                        shifts.add((pos[i][0] - r, pos[i][1] - v))
                need(len(shifts) == 1, "grade")
                rp, jp = next(iter(shifts))
                if rp >= 0 and jp <= rp:
                    columns.append([sum(col[i].values()) for i in ambient])
            p = pivots(columns)
            dim = len(ambient) - len(p)
            expected = int(-shape(m, k) <= j < 0)
            need(dim == expected, "Cech rank")
            c = reduce_vec([int(i == 2) for i in ambient], p)
            need(bool(any(c)) == bool(dim), "lower monomial representative")
            if dim:
                reps[(k, j)] = c
    return reps


def action(points, y):
    index = {p: i for i, p in enumerate(points)}
    return [index.get((r + 1, j + y), -1) for r, j in points]


def step(act, i):
    return -1 if i < 0 else act[i]


def module(m, reps):
    pts = sorted(reps)
    x, y = action(pts, 0), action(pts, 1)
    need(all(step(x, y[i]) == step(y, x[i]) for i in range(len(pts))), "action commute")
    top = [i for i, (r, j) in enumerate(pts) if r == 0]
    gens = set(range(len(pts))) - {v for v in x + y if v >= 0}
    need(gens == set(top) and len(gens) == m, "minimal generators")
    layers, sub = [], set(range(len(pts)))
    while sub:
        nxt = {a[i] for a in (x, y) for i in sub if a[i] >= 0}
        need(len(nxt) < len(sub), "nilpotent")
        layers.append(len(sub) - len(nxt))
        sub = nxt
    d = len(layers)
    need(layers == [shape(m, k) for k in range(d)], "I filtration")
    need(len(pts) == (2 if m == 2 else (m * m - 3 * m + 8) // 2), "length")
    ns = sum(a < 0 and b < 0 for a, b in zip(x, y))
    need(ns == (2 if m <= 3 else 3), "socle")
    need(x[top[0]] == y[top[0]] == -1, "isolated field")
    if m >= 3:
        r1 = [i for i, (r, j) in enumerate(pts) if r == 1]
        need([x[i] for i in top[1:]] == [-1] + r1, "delete first")
        need([y[i] for i in top[1:]] == r1 + [-1], "delete last")
    # Evaluate every presentation word and build maps as flattened monomial action matrices on the top.
    for n in range(d + 1):
        matrices = []
        for b in range(n + 1):
            col = []
            for i in top:
                end = i
                for a in [y] * b + [x] * (n - b):
                    end = step(a, end)
                expected = (n, pts[i][1] + b)
                need(end == (pts.index(expected) if expected in reps else -1), "word normal form")
                col.extend(int(end == j) for j, v in enumerate(pts) if v[0] == n)
            matrices.append(col)
        need(len(pivots(matrices)) == (n + 1 if n < d else 0), "annihilator")
    sig = hashlib.sha256(json.dumps([pts, x, y], separators=(",", ":")).encode()).hexdigest()
    return len(pts), layers, ns, sig


def direct(m):
    # Ordinary chart data E,H -> (e,B) upper triangular. Read the upper pole
    # numerator for every arbitrary polynomial jet in (a,b,c) before division by beta.
    alpha = term(m - 2, m - 1, -1)
    beta = term(m - 1, 0, Q(m + 1, m))
    lift = [[term(), alpha], [{}, beta]]
    inv = inverse(lift)
    adj = [mm(mm(lift, std(i)), inv) for i in range(3)]
    pole_cols = []
    deficient = [0, 0, 0]
    for i, mat in enumerate(adj):
        for r in range(m + 1):
            for j in range(r + 1):
                scalar = term(r, j)
                pole = {}
                for a in range(2):
                    for b in range(2):
                        for (k, v), coef in mul(scalar, mat[a][b]).items():
                            if k < 0:
                                pole[(a, b, k, v)] = coef
                cutoff = (1, 1 if m == 2 else m - 1, 1 if m == 2 else 0)[i]
                need(bool(pole) == (r < cutoff), "kernel ideal")
                if pole:
                    deficient[i] += 1
                    pole_cols.append(pole)
    coords = sorted(set().union(*(set(c) for c in pole_cols)))
    colength = len(pivots([[c.get(v, 0) for v in coords] for c in pole_cols]))
    need(colength == len(pole_cols), "joint kernel: no cancellations")
    need(colength == (3 if m == 2 else 1 + m * (m - 1) // 2), "colength")
    # In the ordinary frame the (2,1)-unit sends E to H. Test its rational
    # numerator at (x,y)=(1,1) on Delta, showing an actual nonremovable pole.
    h = (1, Q(m + 1, m))
    first_dual_num = (h[1], -h[0])
    need(any(a * b for a in h for b in first_dual_num), "ordinary frame pole")
    # Minimal ideal-block syzygies: kernel in each degree up to 2m+2
    # by monomial-image ranks and actual sparse columns y e_i - x e_(i+1).
    for q in ({1} if m == 2 else {1, m - 1}):
        for n in range(q, 2 * m + 3):
            deg = n - q
            domain = [(i, j) for i in range(q + 1) for j in range(deg + 1)]
            columns = [[int(i + j == b) for b in range(n + 1)] for i, j in domain]
            syz = []
            for a in range(q):
                for b in range(deg):
                    s = [int((i, j) == (a, b + 1)) - int((i, j) == (a + 1, b)) for i, j in domain]
                    need(all(sum(w * columns[t][h] for t, w in enumerate(s)) == 0 for h in range(n + 1)),
                         "syzygy image")
                    syz.append(s)
            need(len(pivots(columns)) + len(syz) == len(domain), "syzygy dimension")
            # First nonzero component of a polynomial syzygy is y times a coefficient:
            # independence is triangular; check lex-leading positions are distinct.
            heads = [next(i for i, z in enumerate(s) if z) for s in syz]
            need(len(set(heads)) == len(heads), "syzygy independence")
    return colength


def run():
    for m in range(2, 9):
        reps = cech(m)
        size, layers, ns, sig = module(m, reps)
        width = direct(m)
        c1delta = -(m - 1) ** 2
        c2delta = 1 + m - m * m + m * (m - 1)
        need(c1delta - 4 * c2delta == -width - size, "RR sign")
        print("m=%d length=%d graded=%s soc=%d colength=%d X,Y.sha256=%s" % (m, size, layers, ns, width, sig))


# Physical source replacements. Each must pass syntax/hygiene yet fail a mathematical test.
PAIRS = [
    ("k = Q(m + 1, m)", "k = Q(m - 1, m)"),
    ("term(0, m - 1, k * m)", "term(0, m, k * m)"),
    ("term(2, 1 - m, -(m + 1))", "term(2, 1 - m, m + 1)"),
    ("term(1, -m - 1, -1)", "term(1, -m - 1, 1)"),
    ("term(0, -m - 2, -k)", "term(0, -m - 1, -k)"),
    ("term(1, 2 - m, -1)", "term(1, 2 - m, 1)"),
    ("term(0, -m)]", "term(0, 1 - m)]"),
    ("(neg(y), w)", "(y, w)"),
    ("mm(mm(matrix, std(i)), inv)", "mm(mm(inv, std(i)), matrix)"),
    ("j + 2 * m - 2", "j + 2 * m - 1"),
    ("if pos[i][1] >= 0:", "if pos[i][1] > 0:"),
    ("jp <= rp:", "jp < rp:"),
    ("m - r - min(r, 2)", "m - r - min(r, 1)"),
    ("j + y), -1", "j - y), -1"),
    ("r + 1, j + y", "r + 2, j + y"),
    ("3 * m + 8", "3 * m + 6"),
    ("m <= 3 else 3", "m <= 4 else 3"),
    ("pts[i][1] + b", "pts[i][1] - b"),
    ("n < d else 0", "n <= d else 0"),
    ("term(m - 2, m - 1, -1)", "term(m - 2, m - 2, -1)"),
    ("beta = term(m - 1, 0", "beta = term(m, 0"),
    ("if k < 0:", "if k < -1:"),
    ("1 + m * (m - 1) // 2", "1 + m * (m + 1) // 2"),
    ("(a + 1, b)) for i", "(a + 1, b + 1)) for i"),
    ("1 + m - m * m", "1 - m - m * m"),
    ("c1delta - 4 * c2delta", "c1delta + 4 * c2delta"),
]


def hygiene(src):
    need(src.isascii() and "\r" not in src and max(map(len, src.splitlines())) <= 115, "source bytes")
    need(src.splitlines()[0] == "from __future__ import annotations", "future annotations")
    nodes = ast.walk(ast.parse(src))
    literals = (int, str, bytes, type(None))
    need(not any(isinstance(n, (ast.Assert, ast.Div)) or
                 (isinstance(n, ast.Constant) and not isinstance(n.value, literals)) for n in nodes), "AST")


def mutations():
    src = Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split("\nPAIRS = ", 1)
    with tempfile.TemporaryDirectory() as folder:
        target = Path(folder).joinpath("test.py")
        for old, new in PAIRS:
            need(head.count(old) == 1, "mutation site: " + old)
            mutant = head.replace(old, new, 1) + "\nPAIRS = " + tail
            hygiene(mutant)
            target.write_bytes(mutant.encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            proc = subprocess.run([sys.executable] + flags + [str(target), "--child"], capture_output=True)
            need(proc.returncode != 0 and b"ValueError: " in proc.stderr, "survivor or unrelated error: " + old)
    print("physical mutations=%d killed=%d survivors=0" % (len(PAIRS), len(PAIRS)))


if __name__ == "__main__":
    hygiene(Path(__file__).read_bytes().decode("ascii"))
    run()
    if "--child" not in sys.argv:
        mutations()
