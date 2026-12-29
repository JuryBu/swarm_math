import ast
import itertools as it
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Miss(Exception):
    pass


def need(value, label):
    if not value:
        raise Miss(label)


def one_over(x):
    return Q(x.denominator, x.numerator)  # M01


def vmax(v):
    return max((abs(x) for x in v), default=Q(0))  # M02


def join(x, y):
    return tuple(map(max, x, y))  # M03


def pos(x):
    return max(0, x)  # M04


def graph(n, es):
    # Edge (i,j,c) means x_i=c*x_j. A conflicting component contributes only its zero vector.
    adj = [[] for i in range(n)]
    for i, j, c in es:
        adj[j].append((i, c))  # M05
        adj[i].append((j, one_over(c)))  # M06
    seen = set()
    out = []
    for i in range(n):
        if i in seen:
            continue
        p = {i: Q(1)}
        stack = [i]
        ok = True
        while stack:
            h = stack.pop()
            for j, rate in adj[h]:
                y = p[h] * rate  # M07
                if j in p:
                    ok = ok and p[j] == y  # M08
                else:
                    p[j] = y
                    stack.append(j)
        seen.update(p)
        if ok:
            m = max(p.values())  # M09
            out.append(tuple(p.get(j, 0) * one_over(m) for j in range(n)))  # M10
    return out


def rank(rows, n):
    a = [list(z) for z in rows]
    k = 0
    for h in range(n):
        i = next((i for i in range(k, len(a)) if a[i][h]), None)
        if i is None:
            continue
        a[k], a[i] = a[i], a[k]
        inv = Q(1, a[k][h])
        a[k] = [z * inv for z in a[k]]
        for j in range(k + 1, len(a)):
            c = a[j][h]
            a[j] = [x - c*y for x, y in zip(a[j], a[k])]  # M11
        k += 1
    return k


def matrix(n, edges):
    r = []
    for i, j, c in edges:
        v = [Q(0)] * n
        v[i] += 1
        v[j] -= c  # M12
        r.append(v)
    return r


def valid(v, edges):
    return all(v[i] == c*v[j] for i, j, c in edges)  # M13


def lin(b, a, n):
    return tuple(sum(t*s[i] for t, s in zip(a, b)) for i in range(n))  # M14


def corners(b, n, vals):
    return [lin(b, a, n) for a in it.product(vals, repeat=len(b))]


def meet_test(v, u, corners_):
    return all(min(t, pos(s-r)) == 0 for x in corners_ for t, r, s in zip(v, u, x))  # M15


def ray_test(v, u, norms):
    return all(t == 0 or r >= f for t, r, f in zip(v, u, norms))  # M16


def ball_test(v, u, signed):
    cuts = [x for x in signed if all(t or not s for t, s in zip(v, x))]  # M17
    return all(abs(s) <= r for x in cuts for s, r in zip(x, u))  # M18


def times(w, x, y):
    return tuple(c * t * s for c, t, s in zip(w, x, y))  # M19


def weight(v, u):
    return tuple(t*one_over(r*r) if r else Q(0) for t, r in zip(v, u))  # M20


def weighted_ok(w, b, edges):
    return all(valid(times(w, x, y), edges) for x in b for y in b)  # M21


def models():
    e = [(0, 1, Q(2)), (1, 2, Q(3)), (0, 2, Q(6)), (0, 2, Q(5)), (2, 3, Q(4))]
    data = [(4, tuple(edge for k, edge in enumerate(e) if m & (1 << k))) for m in range(32)]
    data += [(0, ()), (1, ((0, 0, Q(2)),)), (2, ((0, 0, Q(2)), (1, 1, Q(3))))]
    return data


def finite():
    cases = tests = yes = no = live = 0
    for n, es in models():
        b = graph(n, es)
        need(len(b) == n-rank(matrix(n, es), n), "graph nullity")
        need(all(valid(v, es) and vmax(v) == 1 and min(v) >= 0 for v in b), "ray basis")
        need(all(not any(t and s for t, s in zip(x, y)) for x, y in it.combinations(b, 2)), "disjoint")
        pc = corners(b, n, [0, 1])
        sc = corners(b, n, [-1, 0, 1])
        norms = tuple(max((abs(x[i]) for x in sc), default=0) for i in range(n))
        need(tuple(sum(x[i] for x in b) for i in range(n)) == norms, "evaluation norm")
        # All positive cube corners suffice for monotone meet tests; signed box extrema for ideal bounds.
        # Norms of evaluations need not be 1 at glued coordinates. Products are tested independently below.
        choices = pc[1:] if len(b) else []
        hits_m = hits_i = False
        for v in choices:
            for a in it.product([Q(0), Q(1, 2), Q(1)], repeat=len(b)):
                u = lin(b, a, n)
                m = meet_test(v, u, pc)
                r = ray_test(v, u, norms)
                c = ball_test(v, u, sc)
                need(m == r == c, "meet ray ideal")
                hits_m |= m
                hits_i |= c
                tests += 1
                if not r:
                    no += 1
                    continue
                yes += 1
                w = weight(v, u)
                need(weighted_ok(w, b, es) and times(w, u, u) == v, "weight reconstruction")
                need(any(w) and all(z >= 0 for z in w), "nonnegative nonzero weight")
        # Independent product existence: on each free component take reciprocal coordinate slope;
        # on distinct components a pointwise product vanishes. Test closure on a spanning set.
        products = False
        for x in b:
            w = tuple(Q(1, z) if z else Q(0) for z in x)
            products |= weighted_ok(w, b, es) and any(times(w, x, x))
        need(products == hits_m == hits_i == bool(b), "existential theorem tests")
        cases += 1
        live += int(products)
    return cases, live, tests, yes, no


def dmul(c, x):
    return tuple(a*b for a, b in zip(c, x))  # M22


def central(c, bases, es):
    return all(valid(dmul(c, x), es) for x in bases)  # M23


def mixed(x):
    return 2*x[0] == x[1]+x[2]  # M24


def f(t):
    if t <= Q(1, 2):
        return 2*t  # M25
    return 3-4*t  # M26


def tent(t, eps):
    return max(Q(0), 1-t*one_over(eps))  # M27


def majorant(t, eps):
    return abs(f(t))+tent(t, eps)  # M28


def cylinder(q, locked, j):
    need(j not in locked, "fresh coordinate")
    r = list(q)
    r[j] = Q(1)  # M29
    return tuple(r)


def read_u(q, k):
    return max((abs(x) for x in q[:k]), default=0)  # M30


def read_v(q, k):
    return sum(abs(q[i])*Q(1, 2**(1+i)) for i in range(k))  # M31


def radial(t, q):
    return tuple(t*x for x in q)  # M32


def cut(h, delta, a):
    return pos(h-delta)*a  # M33


def eval_weight(t, f1):
    return f1*one_over(t)  # M34


def climit_x(p, step, j):
    return cylinder(radial(Q(1, step), p), set(), j)  # M35


def distance_inf(p, q):
    return vmax(tuple(x-y for x, y in zip(p, q)))  # M36


def examples():
    need(one_over(Q(3, 4)) == Q(4, 3), "inverse")
    need(vmax([Q(-2), Q(1)]) == 2 and vmax([]) == 0, "abs norm")
    need(join((-1, 4), (2, 3)) == (2, 4) and pos(-2) == 0, "positive lattice")
    es = [(0, 1, Q(2))]
    b = graph(2, es)
    need(b == [(1, Q(1, 2))], "gluing orientation")
    need(graph(2, [(1, 0, Q(2))]) == [(Q(1, 2), 1)], "reverse root normalization")
    need(graph(3, es + [(0, 1, Q(3))]) == [(0, 0, 1)], "dead cycle plus free axis")
    need(rank([[1, 1], [2, 2]], 2) == 1 and matrix(2, es) == [[1, -2]], "linear eliminator")
    need(valid([2, 1], es) and not valid([1, 2], es), "ratio oracle")
    need(lin(b, (-3,), 2) == (-3, Q(-3, 2)), "basis coefficients")
    zeros = (0, 0)
    pc = [(0, 0), (1, Q(1, 2))]
    sc = [(0, 0), (1, Q(1, 2)), (-1, Q(-1, 2))]
    for z in (True, False):
        u = pc[1] if z else zeros
        need(meet_test(pc[1], u, pc) == z, "meet")
        need(ray_test(pc[1], u, pc[1]) == z, "norm endpoint")
        need(ball_test(pc[1], u, sc) == z, "ideal bound")
    need(ray_test(zeros, zeros, pc[1]) and ball_test(zeros, zeros, sc), "inactive ideal")
    t = (1, 2)
    need(dmul((2, 3), (4, -5)) == (8, -15), "central action")
    need(central((3, 3), b, es) and not central(t, b, es), "equal centre")
    need(weighted_ok(t, b, es) and not weighted_ok((2, 1), b, es), "reverse coefficient")
    need(weight((4, 2), (2, 1)) == (1, 2), "squared denominator")
    need(times(t, (2, 1), (-6, -3)) == (-12, -6), "endpoint multiplication")
    q = (2, 1, 0)
    r = (0, 0, 5)
    need(times((1, 2, 3), q, r) == (0, 0, 0), "mixed summand products")
    x, y, z = (4, 2), (-6, -3), (8, 4)
    need(times(t, times(t, x, y), z) == times(t, x, times(t, y, z)), "associativity")
    need(mixed((0, 1, -1)) and not mixed((0, 1, 1)), "mixed relation modulus")
    knots = (Q(0), Q(1, 2), Q(1))
    need(tuple(map(f, knots)) == (0, 1, -1), "signed polyline")
    for k in range(3, 13):
        eps = Q(1, k)
        knots2 = sorted(set(knots + (eps, Q(3, 4), Q(1, 2*k))))
        need(mixed(tuple(majorant(t0, eps) for t0 in knots)), "admissible piecewise upper bound")
        need(all(majorant(t0, eps) >= abs(f(t0)) for t0 in knots2), "upper envelope at all knots")
        need(tent(Q(1, 2*k), eps) == Q(1, 2) and tent(eps, eps) == 0, "tent support")
        need(majorant(eps, eps) == 2*eps and majorant(0, eps) == 1, "boundary obstruction")
    esc = 0
    for k in range(1, 8):
        p = tuple(Q((-1)**i, i+1) for i in range(k)) + (0, 0)
        for j in (k, k+1):
            q = radial(Q(1, 4), p)
            r = cylinder(q, set(range(k)), j)
            need(r[:k] == q[:k] and vmax(r) == 1, "escape cylinder")
            need(read_u(r, k) == Q(1, 4) and read_v(r, k) == read_v(q, k) > 0, "continuous witnesses")
            need(read_v(r, k) == sum(Q(1, 4*(i+1)*2**(i+1)) for i in range(k)), "dyadic bump")
            need(read_u(radial(Q(1, 2), q), k) == Q(1, 8), "homogeneity")
            esc += 1
    a = (Q(1), Q(-1, 2), Q(0))
    unit = (Q(0), Q(0), Q(1))
    for n in range(2, 9):
        r = climit_x(a, n, 2)
        need(r[2] == 1 and distance_inf(r, unit) == Q(1, n), "fresh axis limit")
    need(distance_inf((1, 2), (-2, 1)) == 3, "difference norm")
    for t in (Q(1), Q(1, 3), Q(2, 7)):
        h = eval_weight(t, Q(3))*t*2
        need(h == 6 and cut(h, 1, t*2) == 10*t and cut(h, 7, t*2) == 0, "localization")
    return esc


# Each replacement edits exactly one different production line, preserving indentation.
CHANGES = (
    "return Q(x.numerator, x.denominator)",
    "return max(v, default=Q(0))",
    "return tuple(map(min, x, y))",
    "return min(0, x)",
    "adj[j].append((i, one_over(c)))",
    "adj[i].append((j, c))",
    "y = p[h] + rate",
    "ok = ok and p[j] != y",
    "m = min(p.values())",
    "out.append(tuple(p.get(j, 0) * m for j in range(n)))",
    "a[j] = [x + c*y for x, y in zip(a[j], a[k])]",
    "v[j] += c",
    "return all(v[j] == c*v[i] for i, j, c in edges)",
    "return tuple(sum(t+s[i] for t, s in zip(a, b)) for i in range(n))",
    "return all(min(t, pos(r-s)) == 0 for x in corners_ for t, r, s in zip(v, u, x))",
    "return all(t == 0 or r > f for t, r, f in zip(v, u, norms))",
    "cuts = [x for x in signed if all(not t or not s for t, s in zip(v, x))]",
    "return all(abs(s) < r for x in cuts for s, r in zip(x, u))",
    "return tuple(c * (t+s) for c, t, s in zip(w, x, y))",
    "return tuple(t*one_over(r) if r else Q(0) for t, r in zip(v, u))",
    "return all(valid(dmul(w, x), edges) for x in b)",
    "return tuple(a+b for a, b in zip(c, x))",
    "return all(valid(times(c, x, x), es) for x in bases)",
    "return x[0] == x[1]+x[2]",
    "return t",
    "return 2-4*t",
    "return max(Q(0), 1-t*eps)",
    "return f(t)+tent(t, eps)",
    "r[j] = Q(0)",
    "return min((abs(x) for x in q[:k]), default=0)",
    "return sum(abs(q[i])*Q(1, 2**i) for i in range(k))",
    "return tuple(t*t*x for x in q)",
    "return pos(h+delta)*a",
    "return f1*t",
    "return cylinder(radial(Q(1, step+1), p), set(), j)",
    "return vmax(tuple(x+y for x, y in zip(p, q)))",
)


def mutations(src):
    rows = src.decode("ascii").splitlines(True)
    used = set()
    with tempfile.TemporaryDirectory() as tmp:
        for i, replacement in enumerate(CHANGES, 1):
            tag = "# M%02d" % i
            where = [j for j, s in enumerate(rows) if s.rstrip().endswith(tag)]
            need(len(where) == 1 and where[0] not in used, "unique production locus")
            j = where[0]
            used.add(j)
            old = rows[j]
            mutated = rows[:]
            mutated[j] = old[:len(old)-len(old.lstrip())] + replacement + "\n"
            need(len([1 for s, t in zip(rows, mutated) if s != t]) == 1, "physical delta")
            p = Path(tmp, "mutant%02d.py" % i)
            p.write_bytes("".join(mutated).encode("ascii"))
            flags = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                flags.append("-O")
            res = subprocess.run(flags+[str(p), "--child"], capture_output=True, timeout=20)
            need(res.returncode == 3 and res.stdout.startswith(b"REJECT ") and not res.stderr,
                 "survivor or non-mathematical rejection: " + tag + " " + repr(res.stderr[:180]))
    return len(used)


def main():
    argv = sys.argv[1:]
    need(argv in ([], ["--child"], ["--mutate"]), "arguments")
    esc = examples()
    c, live, tests, yes, no = finite()
    if argv == ["--child"]:
        return
    src = Path(__file__).read_bytes()
    need(src.isascii() and b"\r" not in src and src.endswith(b"\n") and not src.startswith(b"#!"), "bytes")
    need(max(map(len, src.splitlines())) <= 115, "line width")
    tree = ast.parse(src)
    need(not any(isinstance(x, (ast.Div, ast.Assert)) for x in ast.walk(tree)), "syntax")
    need(all(x.value is None or isinstance(x.value, (str, bytes, int))
             for x in ast.walk(tree) if isinstance(x, ast.Constant)), "literals")
    print("ray_complexes=%d live=%d witness_tests=%d true=%d false=%d" % (c, live, tests, yes, no))
    print("tent_families=10 fresh_axis_escapes=%d center_limits=7 reverse_glue=OK" % esc)
    if argv == ["--mutate"]:
        print("distinct_single_line_math_rejections=%d" % mutations(src))


if __name__ == "__main__":
    try:
        main()
    except Miss as error:
        print("REJECT", error)
        sys.exit(3)
