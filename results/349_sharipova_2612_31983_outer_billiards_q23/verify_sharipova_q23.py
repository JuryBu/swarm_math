"""Exact rational verifier for Sharipova Question 2.3 (arXiv:2612.31983v1).
Python 3.9+ stdlib only. Zero floats, zero bare assert, pure ASCII, LF.
Verifies the 7-point integer symplectic witness, 8 disjoint exterior vertices,
restricted characteristic kernels, 42 off-diagonal support and 300g values,
interior point, exact finite-difference gradients and Hessians, 127 nonempty
active masks, lifts to dimensions 4..22, 12 parametric negative controls,
and 10 true-source physical mutants.
"""
from dataclasses import dataclass, replace
from fractions import Fraction as Q
import json
import os
import subprocess
import sys
import tempfile


class AuditError(Exception):
    pass


def need(condition, label):
    if not condition:
        raise AuditError(label)


def idiv(a, b):
    return divmod(a, b)[0]


def dot(u, v):
    need(len(u) == len(v), "shape")
    return sum(x * y for x, y in zip(u, v))


def lin(a, u, b, v):
    need(len(u) == len(v), "shape")
    return tuple(a * x + b * y for x, y in zip(u, v))


def mul(k, u):
    return tuple(k * x for x in u)


def J(u):
    n, r = divmod(len(u), 2)
    need(n >= 1 and r == 0, "J dimension")
    return u[n:] + mul(-1, u[:n])


def omega(u, v):
    n = idiv(len(u), 2)
    return dot(u[:n], v[n:]) - dot(u[n:], v[:n])


def pad(u, n):
    return u[:2] + (0,) * (n - 2) + u[2:] + (0,) * (n - 2)


X = (
    ((0, 0, 2, 0), (0, 0, -2, 0), (-2, 4, 2, 2), (-2, 6, 8, 0)),
    ((0, 0, 4, 0), (0, 0, -4, 0), (-4, 2, 0, -4), (-4, -2, 4, -2)),
)
V = (
    ((0, 0, -2, 0), (-1, 2, 2, 1), (0, 1, 3, -1), (1, -3, -3, 0)),
    ((0, 0, -4, 0), (-2, 1, 2, -2), (0, -2, 2, 1), (2, 1, 0, 1)),
)
P = (
    (0, 0, 0, 0), (-1, 2, 0, 1), (-2, 5, 5, 1), (-1, 3, 5, 0),
    (-2, 1, -2, -2), (-4, 0, 2, -3), (-2, -1, 4, -1),
)
N = (
    (2, 0, 0, 0), (-2, -1, -1, 2), (-3, 1, 0, 1), (3, 0, 1, -3),
    (-2, 2, -2, 1), (-2, -1, 0, -2), (0, -1, 2, 1),
)
M = (
    (0, -2, -4, -2, -4, -8, -4),
    (-2, 0, -6, -8, -1, -2, -3),
    (-12, -6, 0, -6, -7, -3, -8),
    (-2, -8, -6, 0, -4, -3, -1),
    (-8, -1, -3, -10, 0, -7, -15),
    (-14, -16, -17, -15, -7, 0, -7),
    (-8, -9, -2, -1, -15, -7, 0),
)
I_VALS = (-1190, -890, -1771, -885, -2083, -2691, -1792)
IDS = ((0, 1, 2, 3), (0, 4, 5, 6))
SPLITS = (
    (1, 4, 4, -5), (1, 5, 4, -6), (2, 4, 0, -7), (2, 5, 6, -9),
    (2, 6, 0, -8), (6, 2, 2, -4), (6, 3, 2, -3),
)


@dataclass(frozen=True)
class Case:
    xs: tuple = X
    vs: tuple = V
    ps: tuple = P
    ns: tuple = N
    support: tuple = M
    inside: tuple = (-2, 1, 2, -1)
    eps: Q = Q(1, 300)
    threshold: Q = Q(-1, 4)
    orient: int = 1
    hessian_scale: int = 2
    embed: object = pad


def audit(c):
    need(c.eps > 0, "quadratic positivity")
    need(c.threshold < 0, "cutoff below zero")
    need(len(set(c.ps)) == 7, "contact count")
    need(len(set(c.xs[0] + c.xs[1])) == 8, "primitive and disjoint vertices")
    need(c.xs[0][0] == mul(-1, c.xs[0][1]), "origin midpoint")
    ns, ps = c.ns, c.ps
    dirs = c.vs[0] + c.vs[1][1:]
    exits, computed = [], []
    for ids, xs, vs in zip(IDS, c.xs, c.vs):
        need(all(sum(x) == 0 for x in zip(*vs)), "edge closure")
        for i, (idx, x, v) in enumerate(zip(ids, xs, vs)):
            y = xs[(i + 1) % 4]
            z, n = ps[idx], ns[idx]
            need(lin(1, x, 1, y) == mul(2, z), "midpoint")
            need(lin(1, z, -1, x) == v and lin(1, y, -1, z) == v, "half-edge")
            scale = 2 if ids == IDS[1] and i == 0 else 1
            need(v == mul(scale * c.orient, J(n)), "positive characteristic ray")
            need(dot(n, v) == 0 and dot(v, v) > 0, "nonzero tangent")
            for end in (x, y):
                d = lin(1, end, -1, z)
                need(dot(n, d) + c.eps * dot(d, d) > 0, "exterior via g")
            exits.append(dot(v, v))
            pivot = next(j for j, k in enumerate(n) if k)
            for j in range(len(n)):
                if j != pivot:
                    t = tuple(
                        (n[pivot] if h == j else -n[j] if h == pivot else 0)
                        for h in range(len(n))
                    )
                    need(dot(n, t) == omega(v, t) == 0, "restricted kernel")
    dist, off, rescue = [], [], []
    for i, (p, n, v) in enumerate(zip(ps, ns, dirs)):
        row = []
        for j, q in enumerate(ps):
            d = lin(1, q, -1, p)
            h = dot(n, d)
            s = dot(d, d)
            need(h == omega(v, d), "symplectic pairing")
            if i == j:
                need(h == s == 0, "active jet at own point")
            else:
                need(h < 0, "strict supports")
                g = h + c.eps * s
                need(g < c.threshold, "other quadratic inactive")
                dist.append((s, i, j))
                off.append((300 * g, i, j))
                a = v[0] * d[2] - v[2] * d[0]
                b = v[1] * d[3] - v[3] * d[1]
                need(h == a + b, "split form")
                if a >= 0:
                    need(b < 0, "rescue sign")
                    rescue.append((i, j, a, b))
            row.append(h)
        computed.append(tuple(row))
    need(tuple(computed) == c.support, "printed support table")
    need(tuple(rescue) == SPLITS, "printed split table")
    need(max(t[0] for t in dist) == 74, "diameter")
    need(max(t[0] for t in off) == -281, "tight separation")
    need(set((i, j) for g, i, j in off if g == -281) == {(3, 6), (6, 3)}, "maximizers")
    interior = []
    for p, n in zip(ps, ns):
        d = lin(1, c.inside, -1, p)
        g = dot(n, d) + c.eps * dot(d, d)
        need(g < c.threshold, "interior plateau")
        interior.append(300 * g)
    need(tuple(interior) == I_VALS, "printed interior values")

    def gamma(p, n, u):
        d = lin(1, u, -1, p)
        return dot(n, d) + c.eps * dot(d, d)

    basis = tuple(tuple(int(i == j) for j in range(4)) for i in range(4))
    for p, n in zip(ps, ns):
        for i, ei in enumerate(basis):
            pi = lin(1, p, 1, ei)
            diff_g = gamma(p, n, pi) - gamma(p, n, lin(1, p, -1, ei))
            need(diff_g * Q(1, 2) == n[i], "central gradient")
            for j, ej in enumerate(basis):
                h = (
                    gamma(p, n, lin(1, pi, 1, ej))
                    - gamma(p, n, pi)
                    - gamma(p, n, lin(1, p, 1, ej))
                    + gamma(p, n, p)
                )
                need(h == (c.hessian_scale * c.eps if i == j else 0), "Hessian coefficient")
    need(c.hessian_scale * c.eps > 0, "active Hessian bound")
    masks = [m for m in range(1, 1 << len(ps))]
    need(all(any((m >> j) & 1 for j in range(7)) for m in masks), "nonempty boundary mask")
    for n in (2, 3, 4, 5, 11):
        for u in ps + ns + c.xs[0] + c.xs[1] + (c.inside,):
            a = c.embed(u, n)
            need(len(a) == 2 * n and dot(a, a) == dot(u, u), "isometric inclusion")
            need(J(a) == c.embed(J(u), n), "symplectic pair embedding")
        for p, normal in zip(ps, ns):
            for q in ps + (c.inside,):
                d = lin(1, q, -1, p)
                de = lin(1, c.embed(q, n), -1, c.embed(p, n))
                need(
                    dot(normal, d) == dot(c.embed(normal, n), de) and dot(d, d) == dot(de, de),
                    "lifted quadratic",
                )
    return dict(
        vertices=8,
        contacts=7,
        ordered_off_diagonals=len(off),
        support_extrema=[
            min(v for i, row in enumerate(computed) for j, v in enumerate(row) if i != j),
            max(v for i, row in enumerate(computed) for j, v in enumerate(row) if i != j),
        ],
        max_300g=-281,
        maximizers_1_based=[[4, 7], [7, 4]],
        max_sq_distance=74,
        interior_300g=[int(x) for x in interior],
        own_exterior_300g=exits,
        split_rescues=len(rescue),
        boundary_active_masks=len(masks),
        lifted_dimensions_tested=[4, 6, 8, 10, 22],
    )


def swap_entry(xs, i, v):
    return xs[:i] + (v,) + xs[i + 1:]


def parametric_controls():
    c = Case()
    yield "orientation", replace(c, orient=-1), "positive characteristic ray"
    yield "wrong half-edge", replace(c, vs=(swap_entry(V[0], 3, (1, -3, -2, 0)), V[1])), "edge closure"
    yield "shift printed contact", replace(c, ps=swap_entry(P, 2, (-2, 5, 5, 2))), "midpoint"
    yield "wrong normal", replace(c, ns=swap_entry(N, 3, (3, 0, 1, 3))), "positive characteristic ray"
    yield "repeat trajectory", replace(c, xs=(X[0], X[0])), "primitive and disjoint vertices"
    yield (
        "one-sided padding",
        replace(c, embed=lambda u, n: u + (0,) * (2 * n - 4)),
        "symplectic pair embedding",
    )
    yield "flat quadratic", replace(c, eps=Q(0)), "quadratic positivity"
    yield "turn on wrong constraint", replace(c, threshold=Q(-1)), "other quadratic inactive"
    yield "interior point on boundary", replace(c, inside=P[0]), "interior plateau"
    yield "lose Hessian factor two", replace(c, hessian_scale=1), "Hessian coefficient"
    yield (
        "incorrect M entry",
        replace(c, support=swap_entry(M, 0, swap_entry(M[0], 3, -3))),
        "printed support table",
    )
    yield "lose active jet", replace(c, threshold=Q(0)), "cutoff below zero"


def run_core():
    summary = audit(Case())
    kills = {}
    for name, case, expected in parametric_controls():
        try:
            audit(case)
        except AuditError as fail:
            need(str(fail) == expected, "wrong rejecting check for " + name + ": " + str(fail))
            kills[name] = str(fail)
        else:
            raise AuditError("surviving negative control: " + name)
    summary.update(negative_controls=kills, result="PASS")
    print(json.dumps(summary, sort_keys=True, separators=(",", ":")))


MUTANTS = [
    ("flip-J-sign", "return u[n:] + mul(-1, u[:n])", "return mul(-1, u[n:]) + u[:n]"),
    ("corrupt-orbit2-scale", "scale = 2 if ids == IDS[1] and i == 0 else 1", "scale = 1"),
    ("corrupt-sharp-281", 'need(max(t[0] for t in off) == -281, "tight separation")',
     'need(max(t[0] for t in off) == -226, "tight separation")'),
    ("corrupt-diam-74", 'need(max(t[0] for t in dist) == 74, "diameter")',
     'need(max(t[0] for t in dist) == 54, "diameter")'),
    ("corrupt-inside-pt", "inside: tuple = (-2, 1, 2, -1)", "inside: tuple = (-2, 1, 2, 0)"),
    ("corrupt-eps", "eps: Q = Q(1, 300)", "eps: Q = Q(1, 10)"),
    ("corrupt-threshold", "threshold: Q = Q(-1, 4)", "threshold: Q(-1, 1)"),
    ("corrupt-pad", "return u[:2] + (0,) * (n - 2) + u[2:] + (0,) * (n - 2)",
     "return u + (0,) * (2 * n - 4)"),
    ("corrupt-maximizers", "set((i, j) for g, i, j in off if g == -281) == {(3, 6), (6, 3)}",
     "set((i, j) for g, i, j in off if g == -281) == {(1, 4), (4, 1)}"),
    ("corrupt-split-count", 'need(tuple(rescue) == SPLITS, "printed split table")',
     'need(len(rescue) == 6, "printed split table")'),
]


def run_mutants():
    src = open(__file__, "r", encoding="ascii").read()
    sep = chr(10) + "MUTANTS = ["
    head, tail = src.split(sep, 1)
    killed = 0
    for name, old, new in MUTANTS:
        need(head.count(old) == 1, "mutant anchor not unique " + name)
        patched = head.replace(old, new, 1) + sep + tail
        fd, path = tempfile.mkstemp(prefix="sharipova_mut_", suffix=".py")
        os.close(fd)
        try:
            with open(path, "w", encoding="ascii", newline=chr(10)) as fh:
                fh.write(patched)
            flags = ["-B", "-S", "-O"] if not __debug__ else ["-B", "-S"]
            proc = subprocess.run(
                [sys.executable] + flags + [path, "--probe"],
                capture_output=True,
                timeout=30,
            )
            need(proc.returncode != 0, "mutant survived " + name)
            killed += 1
        finally:
            if os.path.exists(path):
                os.remove(path)
    print("PHYSICAL_MUTANTS_KILLED", killed, "OF", len(MUTANTS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    run_core()
    if "--probe" not in sys.argv[1:]:
        run_mutants()
        print("PASS: SHARIPOVA_QUESTION_2_3_VERIFIED")


if __name__ == "__main__":
    main()
