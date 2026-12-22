"""Finite exact controls; no finite test is a wildness theorem."""
import itertools
import json
from pathlib import Path
import sys


class CheckError(Exception):
    pass


def need(ok, tag):
    if not ok:
        raise CheckError(tag)


# CORE
def norm(d):
    return {k: v % 5 for k, v in d.items() if v % 5}


def add(p, q):
    return norm({k: p.get(k, 0) + q.get(k, 0) for k in p.keys() | q.keys()})


def neg(p):
    return norm({k: -v for k, v in p.items()})


def mul(p, q):
    d = {}
    for a, v in p.items():
        for b, w in q.items():
            k = tuple(a[i] + b[i] for i in range(3))
            d[k] = d.get(k, 0) + v * w
    return norm(d)


def powr(p, e):
    t = {(0, 0, 0): 1}
    for _ in range(e):
        t = mul(t, p)
    return t


def sub(p, frame):
    t = {}
    for e, c in p.items():
        term = {(0, 0, 0): c}
        for i in range(3):
            term = mul(term, powr(frame[i], e[i]))
        t = add(t, term)
    return t


def comp(a, b):
    return tuple(sub(p, b) for p in a)


def shear(f, i, p):
    return tuple(add(g, sub(p, f)) if j == i else g for j, g in enumerate(f))


def pattern(a, b):
    return a[0] <= b[0] and a[1] <= b[1] and b[2] < a[2] and b[1] < b[0]


def perm(t, s):
    return tuple(t[s[i]] for i in range(3))


def genuine(p):
    return any(i != 0 for i, j, k in norm(p))


def profile(p, w):
    return max((sum(e[i] * w[i] for i in range(3)) for e in norm(p)), default=-1)


def correction_shift(p, q):
    return add(q, neg(p))


def compatible(p, z, q):
    return add(sub(p, z), neg(q)) == {}


def term_window(candidates):
    return [(a, b) for a in candidates for b in candidates if pattern(a, b)]
def project(slot, direct, inverse, p):
    keep = ((1, 2), (2,), (0, 1))[slot]
    masked = tuple(direct[j] if j in keep else {} for j in range(3))
    return sub(sub(p, inverse), masked)


def third_tests(F, FI, G, GI):
    results = []
    for i, slot, a, inv in ((0, 0, F, FI), (1, 1, F, FI), (2, 2, G, GI)):
        h = add(G[i], neg(F[i]))
        results.append(h == project(slot, a, inv, h))
    return tuple(results)
def rays(limit):
    return [(s, t) for s in range(3, limit, 2) for t in range(3, limit, 2) if (s - 2) * t < 2 * s]


def top_shift(z, n0, w, F, FI):
    h = add(z, neg(n0))
    return degree_equal(z, n0, w) and project(2, F, FI, h) == h


def degree_equal(z, n0, w):
    return profile(z, w) == profile(n0, w)
# END CORE


def tests(ns):
    n, plus, minus, times, power, subst, compose, step, good, permute, hasx, degree, shift, compat, win = [
        ns[s] for s in ("norm", "add", "neg", "mul", "powr", "sub", "comp", "shear", "pattern", "perm",
                        "genuine", "profile", "correction_shift", "compatible", "term_window")]
    e0 = (0, 0, 0)
    x, y, z = var = tuple({tuple(int(i == j) for i in range(3)): 1} for j in range(3))
    one = {e0: 1}
    x2, y2 = power(x, 2), power(y, 2)
    need(n({e0: 5, (1, 0, 0): 7}) == {(1, 0, 0): 2}, "canonical field")
    need(minus(one) == {e0: 4} and plus(x, minus(x)) == {}, "additive inverse")
    need(times(plus(x, y), plus(x, y)) == {(2, 0, 0): 1, (1, 1, 0): 2, (0, 2, 0): 1}, "convolution")
    need(power({}, 0) == one and x2 == {(2, 0, 0): 1}, "powers")
    F, E = step(var, 1, x2), step(var, 0, y2)
    need(F == (x, plus(y, x2), z) and E == (plus(x, y2), y, z), "shear axes")
    invf, inve = step(var, 1, minus(x2)), step(var, 0, minus(y2))
    ef, fe = compose(E, F), compose(F, E)
    need(step(F, 0, y2) == ef and step(E, 1, x2) == fe, "nonlinear output action")
    need(ef[0].get((4, 0, 0)) == 1 and fe[0].get((4, 0, 0), 0) == 0, "orientation")
    need(compose(ef, compose(invf, inve)) == var and compose(compose(invf, inve), ef) == var, "reversal")
    w = (1, 0, 2)
    need(degree({}, w) == -1 and degree({(4, 2, 1): 1}, w) == 6, "weighted bound")
    need(not hasx({(1, 0, 0): 5}) and hasx(power(x, 5)) and not hasx(z), "inseparable")
    # Recover each formal correction through invertible nonlinear substitutions, not point tests.
    frame = compose(E, F)
    back = compose(invf, inve)
    need(compose(frame, back) == var, "inverse frame")
    cases = 0
    for m, h, c in itertools.product(range(6), range(3), range(5)):
        P = plus({(m, 0, h): c}, z)
        image = subst(P, frame)
        need(subst(image, back) == P, "faithful substitution")
        only_z = subst(P, ({}, {}, z))
        need((P == only_z) == (not hasx(P)), "independence")
        need(compat(P, frame, subst(only_z, frame)) == (not hasx(P)), "univariate image")
        cases += 1
    # Third shear: re-express a genuinely z-dependent old first correction after moving z.
    u = plus(y2, one)
    new = step(var, 2, u)
    R = plus(times(y, z), power(z, 2))
    T = subst(R, (x, y, plus(z, minus(u))))
    need(subst(T, new) == R, "third carry first")
    for c in range(5):
        gy = plus(y, {e0: c})
        qg = subst(u, (x, plus(y, {e0: -c}), z))
        need(subst(qg, (x, gy, z)) == u, "third carry second")
    for i, p, q in ((0, y2, z), (1, x2, z), (2, x2, y)):
        need(step(step(frame, i, p), i, shift(p, q)) == step(frame, i, q), "same-axis escape")
    proj, cuts = ns["project"], ns["third_tests"]
    for slot, positions in enumerate(((1, 2), (2,), (0, 1))):
        for exponents in itertools.product(range(3), repeat=3):
            q = {exponents: 1}
            qf = subst(q, frame)
            keep = all(t == 0 or i in positions for i, t in enumerate(exponents))
            need(proj(slot, frame, back, qf) == (qf if keep else {}), "pullback projection")
    yz = times(y, z)
    g1 = step(var, 0, yz)
    G = step(g1, 2, x2)
    GI = compose(step(var, 0, minus(yz)), step(var, 2, minus(x2)))
    need(compose(G, GI) == var, "cut frame inverse")
    for q, expected in ((y2, (True, True, True)), (x, (False, True, False))):
        J, JI = step(var, 2, q), step(var, 2, minus(q))
        need(cuts(J, JI, G, GI) == expected, "three exact coordinate cuts")
    need(ns["rays"](44) == [(3, 3), (3, 5), (5, 3)], "odd ray window")
    W = (1, 1, 2)
    shifted = plus(z, plus(x2, minus(y2)))
    need(ns["top_shift"](z, shifted, W, var, var), "same grade coset")
    need(not ns["top_shift"](z, plus(z, power(x, 4)), W, var, var), "changed grade")
    need(not ns["top_shift"](z, minus(z), W, var, var), "changed coset")
    # Independent enumeration, including all tie and strict boundary cases.
    profiles = list(itertools.product(range(4), repeat=3))
    ref = [(a, b) for a in profiles for b in profiles if b[0] >= a[0] and b[1] >= a[1] and a[2] > b[2] and b[0] > b[1]]
    need(win(profiles) == ref and ref, "profile enumeration")
    seen = 0
    for a, b in ref:
        orders = []
        for s in itertools.permutations(range(3)):
            need(permute(a, s) == tuple(a[j] for j in s), "permutation indexing")
            if good(permute(a, s), permute(b, s)):
                orders.append(s)
            seen += 1
        need(orders == [(0, 1, 2)], "rigid")
    return cases, len(ref), seen


MUTANTS = [
    ("v % 5 for k", "v % 3 for k"), ("if v % 5", "if v % 7"),
    ("p.get(k, 0) + q", "p.get(k, 0) - q"), ("p.keys() | q.keys()", "p.keys() & q.keys()"),
    ("k: -v for", "k: v for"), ("a[i] + b[i]", "a[i] + b[0]"),
    ("+ v * w", "+ v + w"), ("t = {(0, 0, 0): 1}", "t = {(0, 0, 0): 2}"),
    ("range(e):", "range(e + 1):"), ("term = {(0, 0, 0): c}", "term = {(0, 0, 0): 1}"),
    ("powr(frame[i], e[i])", "powr(frame[i], e[0])"), ("t = add(t, term)", "t = add(term, term)"),
    ("sub(p, b) for p in a", "sub(p, a) for p in b"), ("if j == i else", "if j != i else"),
    ("add(g, sub(p, f))", "add(g, p)"), ("a[0] <= b[0]", "a[0] < b[0]"),
    ("a[1] <= b[1]", "a[1] < b[1]"), ("b[2] < a[2]", "b[2] <= a[2]"), ("b[1] < b[0]", "b[1] <= b[0]"),
    ("t[s[i]]", "t[i]"), ("i != 0 for", "i % 5 != 0 for"), ("i, j, k in norm(p))", "i, j, k in p)"),
    ("e[i] * w[i]", "e[i] * w[0]"), ("default=-1", "default=0"),
    ("return add(q, neg(p))", "return add(p, neg(q))"), ("return add(q, neg(p))", "return add(q, p)"),
    ("sub(p, z), neg(q)", "sub(p, z), q"), ("== {}\n\n\n", "!= {}\n\n\n"),
    ("for b in candidates if pattern", "for b in candidates[::2] if pattern"),
    ("if pattern(a, b)]", "if pattern(b, a)]"),
    ("((1, 2), (2,), (0, 1))", "((0, 2), (2,), (0, 1))"),
    ("if j in keep else {}", "if j not in keep else {}"), ("sub(sub(p, inverse), masked)", "sub(sub(p, masked), inverse)"),
    ("(0, 0, F, FI)", "(0, 0, G, GI)"), ("(2, 2, G, GI)", "(2, 2, F, FI)"),
    ("h == project(slot", "h != project(slot"),
    ("range(3, limit, 2) for t", "range(4, limit, 2) for t"), ("(s - 2) * t < 2 * s", "(s - 2) * t < 3 * s"),
    ("add(z, neg(n0))", "add(z, n0)"), ("and project(2, F, FI, h) == h", "or project(2, F, FI, h) == h"),
    ("profile(z, w) == profile(n0, w)", "profile(z, w) <= profile(n0, w)")
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    core = Path(__file__).read_bytes().decode("utf-8").split("# CORE\n", 1)[1].split("# END CORE", 1)[0]
    baseline = {}
    exec(compile(core, "core", "exec"), baseline)
    cases, profiles, comparisons = tests(baseline)
    for old, new in MUTANTS:
        need(core.count(old) == 1, "nonunique mutant: " + old)
        trial = {}
        exec(compile(core.replace(old, new), "mutant", "exec"), trial)
        try:
            tests(trial)
        except CheckError:
            continue
        raise CheckError("survivor: " + old)
    print(json.dumps(dict(cases=cases, paired_profiles=profiles, permutations=comparisons, mutants=len(MUTANTS)), sort_keys=True))


if __name__ == "__main__":
    main()
