"""Exact Laurent-monomial and Frobenius-fibre checks for the shared-variable example."""

import itertools
import os
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def demand(ok, label):
    if not ok:
        raise ValueError(label)


def unit(n, i, a=1):
    return tuple(a if j == i else 0 for j in range(n))


def term(v, c, p):
    return {v: c % p} if c % p else {}


def add(a, b, p):
    out = dict(a)
    for key, value in b.items():
        val = (out.get(key, 0) + value) % p
        if val:
            out[key] = val
        else:
            out.pop(key, None)
    return out


def neg(a, p):
    return {v: (-c) % p for v, c in a.items()}


def mul(a, b, p):
    out = {}
    for v, c in a.items():
        for w, d in b.items():
            e = tuple(x + y for x, y in zip(v, w))
            out = add(out, term(e, c * d, p), p)
    return out


def deriv(a, j, p):
    out = {}
    for v, c in a.items():
        w = list(v)
        w[j] -= 1
        out = add(out, term(tuple(w), c * v[j], p), p)
    return out


def quad(a, n, p):
    out = {}
    for i in range(1, n):
        sq = term(unit(n, i, 2), 1, p)
        out = add(out, mul(sq, deriv(a, i, p), p), p)
    return out


def wedge(a, b, n, p):
    pos = mul(deriv(a, 0, p), quad(b, n, p), p)
    minus = mul(quad(a, n, p), deriv(b, 0, p), p)
    return add(pos, neg(minus, p), p)


def monobr(v, w, p):
    out = {}
    for i in range(1, len(v)):
        coeff = v[0] * w[i] - w[0] * v[i]
        e = [x + y for x, y in zip(v, w)]
        e[0] -= 1
        e[i] += 1
        out = add(out, term(tuple(e), coeff, p), p)
    return out


def basis_rank(columns, p):
    piv = {}
    for col in columns:
        w = dict(col)
        visits = set()
        while w:
            j = min(w)
            demand(j not in visits, "elimination must advance")
            visits.add(j)
            if j not in piv:
                inv = pow(w[j], -1, p)
                piv[j] = {k: (val * inv) % p for k, val in w.items()}
                break
            w = add(w, {k: (-w[j] * val) % p for k, val in piv[j].items()}, p)
    return len(piv)


def fibre(p, n):
    # Monomials in t,x1,... modulo all v^p=1. Every Hamiltonian descends.
    exp = list(itertools.product(range(p), repeat=n))
    cols = []
    for v in exp:
        col = {}
        for h in range(n):
            for w, c in monobr(unit(n, h), v, p).items():
                idx = (h,) + tuple(e % p for e in w)
                col = add(col, term(idx, c, p), p)
        cols.append(col)
    return len(exp) - basis_rank(cols, p)


def run():
    pairs = 0
    normals = 0
    three = 0
    fibres = []
    for p in (2, 3, 5, 7):
        n = 4
        z = (0,) * n
        one = {z: 1}
        gens = [{unit(n, j): 1} for j in range(n)]
        t = gens[0]
        us = [{unit(n, j, -1): 1} for j in range(1, n)]
        for u in us:
            demand(wedge(t, u, n, p) == neg(one, p), "inverse")
        for u in us[1:]:
            diff = add(u, neg(us[0], p), p)
            demand(all(not wedge(g, diff, n, p) for g in gens), "central differences")
        vectors = [z, (1, 2, 0, -1), (-2, 3, -3, 1), (3, -1, 2, -3)]
        vectors += list(itertools.product((0, 1), repeat=n))
        for v, w in itertools.product(vectors, repeat=2):
            a, b = {v: 1}, {w: 1}
            demand(monobr(v, w, p) == wedge(a, b, n, p), "two bracket formulas")
            pairs += 1
        for a, b, c in itertools.product(gens, repeat=3):
            ab = wedge(a, wedge(b, c, n, p), n, p)
            bc = wedge(b, wedge(c, a, n, p), n, p)
            ca = wedge(c, wedge(a, b, n, p), n, p)
            demand(not add(ab, add(bc, ca, p), p), "Jacobi")
            three += 1
        for i, j in itertools.combinations(range(1, n), 2):
            lin = add(gens[i], neg(gens[j], p), p)
            factor = add(one, {unit(n, 0, p): 1}, p)
            test = mul(mul(factor, lin, p), gens[i], p)
            deg = [max(e[k] for e in test) % p for k in range(n)]
            lead_cofactor = {unit(n, k): deg[k] for k in range(1, n) if deg[k]}
            demand(wedge(t, test, n, p) == mul(lead_cofactor, test, p), "top coefficient")
            demand(all(not wedge(g, test, n, p) for g in gens[1:]), "coprime test")
        vals = set()
        for alpha in itertools.product(range(p), repeat=3):
            f = {(0,) + alpha: 1}
            fi = {tuple(-a for a in next(iter(f))): 1}
            label = mul(fi, wedge(t, f, n, p), p)
            expected = {unit(4, j): alpha[j - 1] for j in range(1, 4) if alpha[j - 1]}
            demand(label == expected, "normal cofactor")
            demand(all(not wedge(g, f, n, p) for g in gens[1:]), "normal kills base")
            vals.add(tuple(sorted(label.items())))
            normals += 1
        demand(len(vals) == p ** 3 and len(vals) > p ** 2, "distinct labels")
        # Derivative columns of u^a t^b split into two target blocks.
        cols = []
        for a, b in itertools.product(range(p), repeat=2):
            first = term((0, a - 1, b), a, p)
            second = term((1, a, b - 1), b, p)
            cols.append(add(first, second, p))
        demand(basis_rank(cols, p) == p ** 2 - 1, "joint derivative kernel")
    for p, n in ((2, 3), (2, 4), (2, 5), (3, 3), (3, 4), (5, 3)):
        dim = fibre(p, n)
        demand(dim == p ** (n - 2), "Frobenius fibre center")
        fibres.append(dim)
    return "pairs=%d jacobi=%d product_labels=%d fibre_centers=%s" % (pairs, three, normals, fibres)


# Each replacement physically changes one arithmetic expression in one line of the verifier.
EDITS = (
    ("out.get(key, 0) + value", ("out.get(key, 0) - value", "value + 1", "out.get(key, 0)")),
    ("(-c) % p", ("c % p", "(1 - c) % p")),
    ("c * d, p", ("c + d, p", "c - d, p", "2 * c * d, p")),
    ("w[j] -= 1", ("w[j] += 1", "w[j] -= 2")),
    ("c * v[j]", ("c + v[j]", "c * (v[j] + 1)", "c * v[0]")),
    ("unit(n, i, 2)", ("unit(n, i, 1)", "unit(n, i, 3)", "unit(n, 0, 2)")),
    ("deriv(a, i, p)", ("deriv(a, 0, p)", "deriv(a, 1, p)")),
    ("neg(minus, p)", ("minus", "neg(pos, p)")),
    ("v[0] * w[i] - w[0] * v[i]", ("v[0] * w[i] + w[0] * v[i]", "v[0] * w[i]", "w[0] * v[i]")),
    ("e[0] -= 1", ("e[0] += 1", "e[0] -= 2")),
    ("e[i] += 1", ("e[i] -= 1", "e[i] += 2")),
    ("range(1, len(v))", ("range(2, len(v))", "range(1, len(v) - 1)")),
    ("j == i else 0", ("j != i else 0", "j == i else 1")),
    ("return len(piv)", ("return len(piv) + 1", "return len(piv) - 1")),
    ("return len(exp) - basis_rank", ("return len(exp) + basis_rank", "return 1 + len(exp) - basis_rank")),
    ("idx = (h,)", ("idx = (0,)",)),
    ("(h,) + tuple(e % p", ("(h,) + tuple(e % 1", "(h,) + tuple(e % (p + 1)")),
    ("(0, a - 1, b), a, p", ("(0, a - 1, b), 0, p", "(0, a - 1, b), 1, p")),
    ("(1, a, b - 1), b, p", ("(1, a, b - 1), 0, p", "(1, a, b - 1), 1, p")),
)


def mutate():
    with open(__file__, encoding="ascii") as fh:
        raw = fh.read()
    head, divider, tail = raw.partition("# Each replacement")
    count = 0
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "changed.py")
        for old, options in EDITS:
            demand(head.count(old) == 1, "mutation site: " + old)
            for new in options:
                changed = head.replace(old, new) + divider + tail
                demand(len(changed.splitlines()) == len(raw.splitlines()), "physical line count")
                with open(path, "w", encoding="ascii", newline="\n") as fh:
                    fh.write(changed)
                flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
                prog = subprocess.run([sys.executable] + flags + [path], capture_output=True, timeout=30)
                demand(prog.returncode == 1 and b"ValueError:" in prog.stderr, "survivor or crash: " + new)
                count += 1
    return "physical_arithmetic_mutants_killed=%d" % count


if __name__ == "__main__":
    print(run())
    if sys.argv[1:] == ["--mutate"]:
        print(mutate())
    elif sys.argv[1:]:
        raise SystemExit("unexpected option")
