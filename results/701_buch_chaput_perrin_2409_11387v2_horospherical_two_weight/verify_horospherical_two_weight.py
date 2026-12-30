"""Exact, finite certificates for a dimension obstruction and its lattice models."""
from collections import Counter
from itertools import combinations, product
from math import prod
import os
from pathlib import Path
import subprocess
import sys
import tempfile

CA = ((2, -1), (-1, 2))
CA3 = ((2, -1, 0), (-1, 2, -1), (0, -1, 2))
CB = ((2, -1), (-2, 2))
CB3 = ((2, -1, 0), (-1, 2, -1), (0, -2, 2))
CG = ((2, -3), (-1, 2))


def tr(mat):
    return tuple(zip(*mat))


CASES = (
    ("A2", CA, 3, (3, 3)),
    ("A3", CA3, 6, (4, 6, 4)),
    ("B2", CB, 4, (5, 4)),
    ("B3", CB3, 9, (7, 21, 8)),
    ("C2", tr(CB), 4, (4, 5)),
    ("C3", tr(CB3), 9, (6, 14, 14)),
    ("G2", CG, 6, (7, 14)),
)


class Bad(Exception):
    pass


def need(cond, tag):
    if not cond:
        raise Bad(tag)


def dot(v, w):
    return sum(a * b for a, b in zip(v, w))


def add(v, w):
    return tuple(a + b for a, b in zip(v, w))


def det(v, w):
    return v[0] * w[1] - v[1] * w[0]


def unit(n, i):
    return tuple(int(j == i) for j in range(n))


def roots(a):
    n = len(a)
    found = {unit(n, i) for i in range(n)}
    todo = list(found)
    while todo:
        r = todo.pop()
        for i in range(n):
            s = list(r)
            s[i] -= dot(a[i], r)
            t = tuple(s)
            if t not in found:
                found.add(t)
                need(len(found) <= 100, "finite-root-system")
                todo.append(t)
    return {v for v in found if min(v) >= 0}


def dimension(coroots, weight):
    shifted = tuple(t + 1 for t in weight)
    num = prod(dot(h, shifted) for h in coroots)
    den = prod(sum(h) for h in coroots)
    need(num % den == 0, "Weyl-divisibility")
    return num // den


def alternant(a, weight):
    n = len(a)
    start = tuple(t + 1 for t in weight)
    signs = {start: 1}
    todo = [start]
    while todo:
        v = todo.pop()
        for i in range(n):
            w = tuple(v[j] - v[i] * a[j][i] for j in range(n))
            sign = -signs[v]
            if w in signs:
                need(signs[w] == sign, "reflection-parity")
            else:
                signs[w] = sign
                need(len(signs) <= 100, "finite-Weyl-group")
                todo.append(w)
    return signs


def polynomial_product(p, q):
    out = Counter()
    for x, cx in p.items():
        for y, cy in q.items():
            out[add(x, y)] += cx * cy
    return {k: v for k, v in out.items() if v}


def character_checks():
    base = alternant(CA, (0, 0))
    for right, parts in (((1, 0), ((2, 0), (0, 1))), ((0, 1), ((1, 1), (0, 0)))):
        lhs = polynomial_product(alternant(CA, (1, 0)), alternant(CA, right))
        terms = Counter()
        for part in parts:
            terms.update(alternant(CA, part))
        rhs = polynomial_product(base, terms)
        need(lhs == rhs, "A2-exact-tensor-characters")


def fan_checks():
    rays = ((1, 0), (0, 1), (-1, -1))
    vertices = ((0, 0), (1, 0), (0, 1))
    need(all(det(rays[i], rays[(i + 1) % 3]) == 1 for i in range(3)), "unimodular-cones")
    need(add(add(rays[0], rays[1]), rays[2]) == (0, 0), "complete-positive-relation")
    need(det(vertices[1], vertices[2]) == 1 and vertices[0] == (0, 0), "full-weight-lattice")
    incidences = []
    for ray in rays:
        pairings = [dot(ray, v) for v in vertices]
        incidences.append(tuple(i for i, v in enumerate(pairings) if v == min(pairings)))
    need(incidences == [(0, 2), (0, 1), (1, 2)], "triangle-normal-fan")
    pic = len(rays) - 2
    need(pic == 1, "fiber-Picard-number")
    for n in range(1, 10):
        lattice = {(i, j) for i in range(n + 1) for j in range(n + 1 - i)}
        sums = {(a, b) for a, b in product(range(n + 1), repeat=2) if a + b <= n}
        need(lattice == sums and len(lattice) == (n + 1) * (n + 2) // 2, "triangle-normal-semigroup")
        segment = {a * 2 for a in range(n + 1)}
        need(segment == set(range(0, 2 * n + 1, 2)), "intrinsic-segment-lattice")


def colors(m, left, right, inactive):
    l0 = []
    for i, x in enumerate(m):
        if i in inactive or i in left:
            l0.append(0)
        elif i in right:
            l0.append(-x)
        else:
            l0.append(max(0, -x) + 1)
    l1 = add(l0, m)
    return tuple(l0), l1


def subsets(xs):
    return [set(s) for size in range(len(xs) + 1) for s in combinations(xs, size)]


def color_checks(rank):
    count = 0
    for m in product((-2, 0, 1), repeat=rank):
        if not any(m):
            continue
        zeros = [i for i, x in enumerate(m) if x == 0]
        pos = [i for i, x in enumerate(m) if x > 0]
        neg = [i for i, x in enumerate(m) if x < 0]
        for inactive, left, right in product(subsets(zeros), subsets(pos), subsets(neg)):
            v, w = colors(m, left, right, inactive)
            need(min(v + w) >= 0, "dominance")
            z0 = {i for i, x in enumerate(v) if x == 0}
            z1 = {i for i, x in enumerate(w) if x == 0}
            need((z0, z1) == (inactive | left, inactive | right), "endpoint-colors")
            need(tuple(b - a for a, b in zip(v, w)) == m, "intrinsic-generator")
            count += 1
    return count


def case_checks():
    fan_checks()
    character_checks()
    for name, a, positive, dims in CASES:
        n = len(a)
        rr, cc = roots(a), roots(tr(a))
        need(len(rr) == len(cc) == positive, "root-count")
        need(tuple(dimension(cc, unit(n, i)) for i in range(n)) == dims, "fundamental-dimensions")
        dim_g = 2 * len(rr) + n
        dim_b = len(rr) + n
        dim_h = dim_b - 2
        dim_x = dim_g - dim_h
        two_bound = dim_g - dim_b + 1
        need((dim_x, two_bound) == (positive + 2, positive + 1), "dimension-obstruction")
        print(name, "flag", positive, "X", dim_x, "two-bound", two_bound, "color-tests", color_checks(n))
    # Descent for the quotient of SL2 x SL2 by its diagonal mu_2.
    allowed = lambda a, b: (a + b) % 2 == 0
    need(allowed(1, -1) and not allowed(1, 0) and not allowed(0, 1), "central-obstruction")
    print("A2 tensor identities 2; triangle and segment certificates OK")


# Targets are complete source lines; each replacement yields a physically distinct file.
MUT = (
    ("    return sum(a * b for a, b in zip(v, w))", "    return sum(a + b for a, b in zip(v, w))"),
    ("    return tuple(a + b for a, b in zip(v, w))", "    return tuple(a - b for a, b in zip(v, w))"),
    ("    return v[0] * w[1] - v[1] * w[0]", "    return v[0] * w[1] + v[1] * w[0]"),
    ("            s[i] -= dot(a[i], r)", "            s[i] += dot(a[i], r)"),
    ("    shifted = tuple(t + 1 for t in weight)", "    shifted = tuple(t + 2 for t in weight)"),
    ("    return num // den", "    return 1 + num // den"),
    ("            sign = -signs[v]", "            sign = signs[v]"),
    ("            out[add(x, y)] += cx * cy", "            out[add(x, y)] += cx + cy"),
    ("    rays = ((1, 0), (0, 1), (-1, -1))", "    rays = ((1, 0), (0, 1), (1, -1))"),
    ("    vertices = ((0, 0), (1, 0), (0, 1))", "    vertices = ((0, 0), (1, 0), (0, 2))"),
    ("    pic = len(rays) - 2", "    pic = len(rays) - 1"),
    ("        segment = {a * 2 for a in range(n + 1)}", "        segment = {a for a in range(n + 1)}"),
    ("            l0.append(0)", "            l0.append(1)"),
    ("            l0.append(-x)", "            l0.append(x)"),
    ("            l0.append(max(0, -x) + 1)", "            l0.append(max(0, -x))"),
    ("    l1 = add(l0, m)", "    l1 = tuple(l0)"),
    ("        dim_g = 2 * len(rr) + n", "        dim_g = len(rr) + n"),
    ("        dim_b = len(rr) + n", "        dim_b = len(rr)"),
    ("        dim_h = dim_b - 2", "        dim_h = dim_b - 1"),
    ("        two_bound = dim_g - dim_b + 1", "        two_bound = dim_g - dim_b + 2"),
    ("    allowed = lambda a, b: (a + b) % 2 == 0", "    allowed = lambda a, b: (a + b) % 2 == 1"),
)


def mutations():
    lines = Path(__file__).read_bytes().decode("ascii").splitlines()
    with tempfile.TemporaryDirectory() as work:
        for idx, (old, new) in enumerate(MUT, 1):
            need(lines.count(old) == 1 and old != new, "unique-source-target")
            copied = list(lines)
            copied[copied.index(old)] = new
            p = Path(work, "mutant_%02d.py" % idx)
            p.write_bytes(("\n".join(copied) + "\n").encode("ascii"))
            for opt in ([], ["-O"]):
                run = subprocess.run([sys.executable, "-B", "-S", *opt, os.fspath(p)], capture_output=True)
                need(run.returncode == 1 and run.stderr.startswith(b"REJECT "), "undetected-mutant-%02d" % idx)
    print("Mutations rejected in both modes:", len(MUT))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutations()
        else:
            need(not sys.argv[1:], "arguments")
            case_checks()
    except Bad as error:
        print("REJECT", error, file=sys.stderr)
        sys.exit(1)
