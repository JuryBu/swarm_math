"""Exact finite graph-jet certificates. Use --self-test for physical source mutations."""
import sys
import tempfile
import subprocess
from pathlib import Path
from fractions import Fraction as F


def demand(cond, why):
    if not cond:
        raise ValueError(why)


def zeros(m, n):
    return [[0 for _ in range(n)] for _ in range(m)]


def dot(row, col):
    return sum(x * y for x, y in zip(row, col))


def rref(raw, n):
    rows = [list(map(F, r)) for r in raw]
    demand(all(len(r) == n for r in rows), "rectangular")
    piv = []
    for j in range(n):
        h = len(piv)
        k = next((k for k in range(h, len(rows)) if rows[k][j]), None)
        if k is None:
            continue
        rows[h], rows[k] = rows[k], rows[h]
        z = rows[h][j]
        unit = F(z.denominator, z.numerator)
        rows[h] = [unit * a for a in rows[h]]
        for i, r in enumerate(rows):
            if i != h and r[j]:
                rows[i] = [a - r[j] * b for a, b in zip(r, rows[h])]
        piv.append(j)
    return rows[:len(piv)], piv


def canon(v, n):
    return rref(v, n)[0]


def null(v, n):
    red, piv = rref(v, n)
    result = []
    for k in range(n):
        if k in piv:
            continue
        w = [0] * n
        w[k] = 1
        for r, j in zip(red, piv):
            w[j] = -r[k]
        result.append(w)
    return result


def add(*pieces):
    q = {}
    for p in pieces:
        for k, m in p.items():
            d = len(m)
            out = q.setdefault(k, zeros(d, d))
            for i in range(d):
                for j in range(d):
                    out[i][j] += m[i][j]
    return q


def gram_curve(cols, p, sign):
    q = {}
    d = len(cols[0])
    for i, a in enumerate(cols):
        for j, b in enumerate(cols):
            m = q.setdefault(i + j - p, zeros(d, d))
            for h in range(d):
                for k in range(d):
                    m[h][k] += sign * a[h] * b[k]
    return q


def graph(q):
    d = len(next(iter(q.values())))
    p = max(0, -min(q))
    n = (p + 1) * d
    constraints = []
    output = []
    zero = zeros(d, d)
    for k in range(-p, 1):
        for i in range(d):
            r = [q.get(k - h, zero)[i][j] for h in range(p + 1) for j in range(d)]
            if k < 0:
                constraints.append(r)
            else:
                output.append(r)
    pairs = [w[:d] + [dot(r, w) for r in output] for w in null(constraints, n)]
    ans = canon(pairs, 2 * d)
    demand(len(ans) == d, "maximal graph")
    for u in ans:
        for v in ans:
            demand(dot(u[:d], v[d:]) == dot(u[d:], v[:d]), "isotropy")
    return ans


def expected(normals, c):
    d = len(c)
    vertical = [[0] * d + a for a in normals]
    finite = [x + [dot(row, x) for row in c] for x in null(normals, d)]
    return canon(vertical + finite, 2 * d)


def sumrel(left, right):
    d = len(left[0]) // 2
    both = left + right
    s = len(left)
    eq = [[r[i] * (1 if j < s else -1) for j, r in enumerate(both)] for i in range(d)]
    result = []
    for w in null(eq, len(both)):
        x = [sum(w[j] * left[j][i] for j in range(s)) for i in range(d)]
        y = [sum(t * r[d + i] for t, r in zip(w, both)) for i in range(d)]
        result.append(x + y)
    return canon(result, 2 * d)


def defect(rel, d, vertical):
    coord = 0 if vertical else d
    return len(rel) - len(canon([r[coord:coord + d] for r in rel], d))


def test_regular(q, d):
    for z in (7, 11, 13):
        evaluated = zeros(d, d)
        for k, m in q.items():
            zk = F(z) ** k
            for i in range(d):
                for j in range(d):
                    evaluated[i][j] += zk * m[i][j]
        if len(canon(evaluated, d)) == d:
            return
    raise ValueError("regularity witness missing")


def test_family(d, p, q, sign, tilt):
    a = [1, 0, 0, 0][:d]
    b = [1, 1, 0, 0][:d]
    av = [a, [0, 2, 1, -2][:d], [-1, 1, 2, 3][:d]]
    bv = [b, [2, -1, 3, 1][:d], [1, 2, -1, 2][:d]]
    c = [[(i + 1) * (j + 1) for j in range(d)] for i in range(d)]
    e = zeros(d, d)
    e[-1][-1] = tilt
    f = [[e[i][j] - c[i][j] for j in range(d)] for i in range(d)]
    eye = [[int(i == j) for j in range(d)] for i in range(d)]
    m = add(gram_curve(av, p, 1), {0: c, 1: eye})
    t = add(gram_curve(bv, q, sign), {0: f, 1: eye})
    total = add(m, t)
    for obj in (m, t, total):
        test_regular(obj, d)
    lm, lt, ls = graph(m), graph(t), graph(total)
    demand(lm == expected([a], c), "first summand")
    demand(lt == expected([b], f), "second summand")
    demand(ls == expected([a, b], e), "sum graph")
    demand(ls == sumrel(lm, lt), "unordered witness vs common input")
    demand(defect(ls, d, True) == 2, "independent singular directions")
    kd = defect(ls, d, False)
    demand(kd == max(0, d - 2 - tilt), "root dimension")
    return kd


def controls():
    m = {-1: [[1, 0], [0, 0]], 0: [[0, 1], [1, 0]], 1: [[0, 0], [0, 2]]}
    t = {-1: [[-1, 0], [0, 0]], 0: [[0, 1], [1, 0]], 1: [[0, 0], [0, -2]]}
    gr, se = graph(add(m, t)), sumrel(graph(m), graph(t))
    demand(defect(gr, 2, False) == 0, "erased common root")
    demand(defect(se, 2, False) == 1, "separate common root")
    demand(defect(se, 2, True) == 1, "common pole")
    m = {-2: [[1, 0], [0, 0]], -1: [[-1, 1], [1, 0]], 0: [[0, 0], [0, 1]]}
    t = {-4: [[1, 0], [0, 0]], -2: [[0, 1], [1, 0]], 0: [[1, 0], [0, 0]]}
    gr, se = graph(add(m, t)), sumrel(graph(m), graph(t))
    demand(defect(gr, 2, False) == 1, "created common root")
    demand(defect(se, 2, False) == 0, "separate missing root")
    demand(defect(se, 2, True) == 1, "shared vertical direction")
    demand(graph({0: [[1]]}) == [[1, 1]], "constant sum")
    vertical = [[0, 1]]
    demand(graph({-1: [[1]]}) == vertical, "scalar pole")
    demand(graph({-1: [[-1]], 0: [[1]]}) == vertical, "shifted scalar pole")


def run():
    controls()
    n = count = total_roots = 0
    for d in (2, 3, 4):
        for p, q in ((2, 3), (3, 4), (4, 2)):
            for sign in (-1, 1):
                for tilt in (0, 1):
                    k = test_family(d, p, q, sign, tilt)
                    n += 1
                    count += int(k > 0)
                    total_roots += k
    demand((n, count, total_roots) == (36, 18, 24), "sample counts")
    print("PASS: 36 coupled jets; 18 with roots; 24 total root dimensions; 3 shared-pole controls.")


# Each pair edits an executable source line, not a test description.
MUTATIONS = (
    ("return sum(x * y", "return sum(x + y"),
    ("rows = [list(map(F, r))", "rows = [list(map(int, r))"),
    ("for j in range(n):", "for j in range(1, n):"),
    ("unit = F(z.denominator, z.numerator)", "unit = F(z.numerator, z.denominator)"),
    ("rows[h] = [unit * a", "rows[h] = [unit + a"),
    ("if i != h and r[j]:", "if i == h and r[j]:"),
    ("rows[i] = [a - r[j] * b", "rows[i] = [a + r[j] * b"),
    ("piv.append(j)", "piv.append(h)"),
    ("return rows[:len(piv)], piv", "return rows[1:len(piv)], piv"),
    ("if k in piv:", "if k not in piv:"),
    ("w[k] = 1", "w[k] = 0"),
    ("w[j] = -r[k]", "w[j] = r[k]"),
    ("out[i][j] += m[i][j]", "out[i][j] -= m[i][j]"),
    ("q.setdefault(i + j - p,", "q.setdefault(i + j + p,"),
    ("m[h][k] += sign * a[h] * b[k]", "m[h][k] += sign * a[k] * b[k]"),
    ("p = max(0, -min(q))", "p = max(0, -min(q) - 1)"),
    ("n = (p + 1) * d", "n = p * d"),
    ("for k in range(-p, 1):", "for k in range(-p, 0):"),
    ("q.get(k - h, zero)", "q.get(k + h, zero)"),
    ("if k < 0:", "if k < -1:"),
    ("pairs = [w[:d]", "pairs = [w[-d:]"),
    ("vertical = [[0] * d + a", "vertical = [a + [0] * d"),
    ("finite = [x + [dot(row, x)", "finite = [x + [-dot(row, x)"),
    ("s = len(left)", "s = 0"),
    ("(1 if j < s else -1)", "(1 if j < s else 1)"),
    ("r[d + i] for t, r", "r[i] for t, r"),
    ("coord = 0 if vertical else d", "coord = d if vertical else 0"),
    ("return len(rel) - len(canon", "return len(rel) + len(canon"),
    ("b = [1, 1, 0, 0][:d]", "b = [1, 0, 0, 0][:d]"),
    ("e[-1][-1] = tilt", "e[0][0] = tilt"),
    ("e[i][j] - c[i][j]", "e[i][j] + c[i][j]"),
    ("total = add(m, t)", "total = add(m, m)"),
    ("for tilt in (0, 1):", "for tilt in (1, 1):"),
)


def mutate():
    src = Path(__file__).read_bytes()
    lines = src.decode("ascii").splitlines(True)
    tail = next(i for i, t in enumerate(lines) if t.startswith("MUTATIONS ="))
    flags = ["-B", "-S"] + ["-O"] * sys.flags.optimize
    killed = []
    with tempfile.TemporaryDirectory() as tmp:
        mod = Path(tmp).joinpath("specimen.py")
        for i, (a, b) in enumerate(MUTATIONS):
            at = [k for k in range(tail) if a in lines[k]]
            demand(len(at) == 1, "mutation site " + str(i + 1))
            edits = list(lines)
            edits[at[0]] = edits[at[0]].replace(a, b, 1)
            mod.write_bytes("".join(edits).encode("ascii"))
            r = subprocess.run([sys.executable] + flags + [str(mod)], capture_output=True, timeout=60)
            demand(r.returncode == 1 and r.stderr == b"", "survivor " + str(i + 1))
            killed.append(i + 1)
    print("PASS: " + str(len(killed)) + " physical single-line source mutations rejected; empty stderr.")


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    try:
        if sys.argv[1:] == ["--self-test"]:
            mutate()
        else:
            demand(len(sys.argv) == 1, "unknown option")
            run()
        return 0
    except Exception as err:
        print("FAIL: " + str(err))
        return 1


if __name__ == "__main__":
    sys.exit(main())
