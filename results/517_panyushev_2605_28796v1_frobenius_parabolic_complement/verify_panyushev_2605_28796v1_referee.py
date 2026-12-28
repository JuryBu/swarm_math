import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

import ast
import itertools
import os
import subprocess
import tempfile
from fractions import Fraction


class Failed(Exception):
    pass


def need(value, label):
    if not value:
        raise Failed(label)


def indices(n):
    k = n // 2
    if n % 2:
        return set(range(2, n, 2))  # A-odd
    left = set(range(2, k, 2))  # A-left
    right = {i for i in range(k + 1, n) if i % 2}  # A-right
    return left | right


def source_indices(n):
    # Direct transcription of the three separate progressions in P's displayed formula.
    m = n // 4
    if n % 2:
        return {2 * i for i in range(1, (n + 1) // 2)}
    if n % 4 == 0:
        return {2 * i for i in range(1, m)} | {2 * i + 1 for i in range(m, 2 * m)}
    return {2 * i for i in range(1, m + 1)} | {2 * i + 1 for i in range(m + 1, 2 * m + 1)}


def components(n, edges):
    adj = [[] for _ in range(n)]
    for i, j in edges:
        adj[i].append(j)
        adj[j].append(i)
    unseen = set(range(n))
    out = []
    while unseen:
        x = unseen.pop()
        q = [x]
        degs = []
        for y in q:
            degs.append(len(adj[y]))
            for z in adj[y]:
                if z in unseen:
                    unseen.remove(z)
                    q.append(z)
        out.append(degs)
    return out


def graph_tests():
    for n in range(3, 31):
        k = n // 2
        a = indices(n)
        need(a == source_indices(n), "root indices")
        need(len(a) == (n - 1) // 2 and all(i + 1 not in a for i in a), "simple Levi blocks")
        if n <= 24:
            def permitted(i, j):
                return i <= j or (i == j + 1 and j + 1 in a)

            # (i,j) is a zero-based coordinate AFTER conjugating the first flag by reversal.
            off = n - k  # last-start
            t = {(i, j) for i in range(k) for j in range(k)
                 if permitted(k - 1 - i, k - 1 - j) and permitted(off + i, off + j)}
            pred = {(j, j) for j in range(k)}
            for j in range(1, k):
                xy = (j - 1, j) if j % 2 == k % 2 else (j, j - 1)  # T-sign
                pred.add(xy)
            need(pred == t, "flag parity")
            edges = [(x, k + y) for x, y in t]  # bi-end
            d = components(2 * k, edges)
            need(len(d) == 1 and len(t) == 2 * k - 1 and len(d[0]) == 2 * k, "tree")
            # Weighted equations: exact rank on one dense nontrivial weighting.
            u = [i + 2 for i in range(k)]
            v = [1 - 2 * i for i in range(k)]
            weights = []
            for i, j in sorted(t):
                weights.append({i: u[j], k + j: v[i]})
            need(rank_rows(weights) == len(t), "weighted column independence")

        top = [(i - 1, i) for i in a]  # top-arc
        bottom = [(i, n - 1 - i) for i in range(k)]  # bot-arc
        b0 = components(n, bottom)
        need(len(b0) - 1 == (n - 1) // 2, "Borel index")
        lines = components(n, top + bottom)
        need(all(max(d) <= 2 for d in lines), "meander degrees")
        cycles = sum(all(x == 2 for x in d) for d in lines)
        paths = len(lines) - cycles
        need((cycles, paths) == (0, 1), "meander topology")


# Sparse integer matrices: keys (row,column), absent entries are zero.
def clean(m):
    return {x: v for x, v in m.items() if v}


def product(a, b):
    rows = {}
    for (i, j), x in b.items():
        rows.setdefault(i, []).append((j, x))
    out = {}
    for (i, j), x in a.items():
        for h, y in rows.get(j, ()):
            out[i, h] = out.get((i, h), 0) + x * y
    return clean(out)


def diff(a, b):
    return clean({s: a.get(s, 0) - b.get(s, 0) for s in a.keys() | b.keys()})


def comm(a, b):
    return diff(product(a, b), product(b, a))  # bracket


def tr(a):
    return sum(x for (i, j), x in a.items() if i == j)


def trpair(a, b):
    return sum(x * b.get((j, i), 0) for (i, j), x in a.items())  # trace-order


def rowform(rows, prime=0):
    # Sparse Gauss-Jordan over Q or F_p. Rows need not be linearly independent.
    basis = {}
    for row in rows:
        if prime:
            r = clean({k: v % prime for k, v in row.items()})
        else:
            r = clean({k: Fraction(v) for k, v in row.items()})
        while r:
            j = min(r)
            d = r[j]
            if j not in basis:
                z = pow(int(d), -1, prime) if prime else Fraction(1, 1) * d ** -1
                basis[j] = {i: (v * z) % prime if prime else v * z for i, v in r.items()}
                break
            for i, v in basis[j].items():
                x = r.get(i, 0) - d * v
                if prime:
                    x %= prime
                if x:
                    r[i] = x
                else:
                    r.pop(i, None)
    for j in sorted(basis, reverse=True):
        for i in basis:
            if i < j and j in basis[i]:
                d = basis[i][j]
                for h, val in basis[j].items():
                    x = basis[i].get(h, 0) - d * val
                    if prime:
                        x %= prime
                    if x:
                        basis[i][h] = x
                    else:
                        basis[i].pop(h, None)
    piv = set(basis)
    need(all(r[j] == 1 and (piv & r.keys()) == {j} for j, r in basis.items()), "RREF")
    return basis


def rank_rows(rows, prime=0):
    return len(rowform(rows, prime))


def matrix_rank(a, n, prime=0):
    rows = [{} for _ in range(n)]
    for (i, j), val in a.items():
        rows[i][j] = val
    return rank_rows(rows, prime)


def parabolic(n):
    a = indices(n)
    x = [{(i, i): 1, (n - 1, n - 1): -1} for i in range(n - 1)]  # diag-basis
    x.extend({(i, j): 1} for i in range(n) for j in range(i + 1, n))  # upper-basis
    x.extend({(i, i - 1): 1} for i in sorted(a))  # lower-basis
    return x


def nilpotent(n):
    k = n // 2
    out = {(n - 1 - j, j): 1 for j in range(k)}  # reverse-map
    if n % 2:
        a = [(-1) ** j for j in range(k)]
        a[-1] = 1  # last-a
        need(sum(a) == 2 - k % 2 and all(a), "pairing a")
        for i in range(k):
            out[k, k - 1 - i] = a[i]  # covector
            out[k + 1 + i, k] = 1  # odd-link
    else:
        v = [1, -1] * (k // 2) if k % 2 == 0 else [1, -1] * ((k - 3) // 2) + [1, 1, -2]  # v-tail
        need(len(v) == k and all(v) and sum(v) == 0, "pairing v")
        for i, j in itertools.product(range(k), repeat=2):
            out[k + i, k + j] = v[j]  # rank-one
    return clean(out)


def comm_system(e, basis, n):
    # These are actual matrix-coordinate EQUATIONS; columns are unknown coefficients of X.
    rows = [{} for _ in range(n * n)]
    for s, x in enumerate(basis):
        for (i, j), z in comm(e, x).items():
            rows[i * n + j][s] = z  # comm-coord
    return rows


def kirillov(basis, functional):
    return clean({(i, j): functional(comm(x, y)) for i, x in enumerate(basis) for j, y in enumerate(basis)})


def ranks_tests():
    for n in range(3, 25):
        e = nilpotent(n)
        k = n // 2
        p = parabolic(n)
        d = n * (n + 1) // 2 - 1 + (n - 1) // 2
        need(len(p) == d and all(tr(x) == 0 for x in p), "basis dimension and trace")
        need(all(0 <= i < n and 0 <= j < n for i, j in e), "entry range")
        square = product(e, e)  # square
        need(not product(square, e) and tr(e) == 0, "trace and cube")
        ranks = [n, matrix_rank(e, n), matrix_rank(square, n), 0, 0]
        need(ranks[1:3] == [(n + 1) // 2, 1], "ranks of powers")
        blocks = [ranks[i - 1] - 2 * ranks[i] + ranks[i + 1] for i in range(1, 4)]
        lam = [s for s in (3, 2, 1) for _ in range(blocks[s - 1])]
        target = [3] + [2] * (k - 2 + n % 2) + [1] * (1 - n % 2)
        need(lam == target and sum(lam) == n, "Jordan partition")
        cols = [sum(s >= j for s in lam) for j in (1, 2, 3)]
        need(n * n - sum(t * t for t in cols) == d, "orbit dimension")
        system = comm_system(e, p, n)
        if n <= 14:
            need(rank_rows(system) == d, "rational commutator")
        for prime in (101, 1009):
            need(rank_rows(system, prime) == d, "prime-field commutator")
        if n <= 10:
            b = kirillov(p, lambda x: trpair(e, x))
            need(all(v == -b.get((j, i), 0) for (i, j), v in b.items()), "alternating form")
            need(matrix_rank(b, d) == d, "rational Kirillov")  # form-dim
            for prime in (2, 3, 5, 7):
                if n % prime == 0:
                    # The sum of these n-1 diagonal basis elements equals I modulo p.
                    ident = {(i, i): 1 for i in range(n)}
                    need(tr(ident) % prime == 0 and not comm(e, ident), "scalar obstruction")
                    need(rank_rows(system, prime) < d and matrix_rank(b, d, prime) < d, "bad characteristic")
                    if prime != 2:
                        need(rank_rows(system, prime) == d - 1, "precisely one scalar")


def embed(a):
    out = a.copy()
    for (i, j), v in a.items():
        out[3 + j, 3 + i] = -v  # dual-action
    return out


def root_tests():
    # C3 in orthonormal epsilon coordinates, simple roots e1-e2,e2-e3,2e3.
    roots = []
    for i in range(3):
        e = [0, 0, 0]
        e[i] = 2  # long-root
        roots.append(tuple(e))
        for j in range(i + 1, 3):
            for sign in (-1, 1):
                f = [0, 0, 0]
                f[i], f[j] = 1, sign
                roots.append(tuple(f))
    coeff = {r: (r[0], r[0] + r[1], sum(r) // 2) for r in roots}  # simple-coord
    need(len(set(roots)) == 9 and all(sum(r) % 2 == 0 for r in roots), "C3 positive roots")
    for r, (a, b, c) in coeff.items():
        need((a, b - a, 2 * c - b) == r and min(a, b, c) >= 0, "simple roots reconstruction")
    results = []
    for mask in range(8):
        subset = {i for i in range(3) if mask & (1 << i)}
        rem = [r for r in roots if all(not a or i in subset for i, a in enumerate(coeff[r]))]
        cascade = []
        while rem:
            t = max(rem, key=lambda r: (sum(coeff[r]), r))
            cascade.append(t)
            rem = [r for r in rem if sum(x * y for x, y in zip(r, t)) == 0]  # cascade-orth
        if mask == 7:
            need(set(cascade) == {(2, 0, 0), (0, 2, 0), (0, 0, 2)}, "ambient cascade")
        results.append(len(cascade))
        # Independent type-C parabolic formula: GL block floors plus symplectic tail rank.
        cuts = [i + 1 for i in range(3) if i not in subset]
        sizes = [b - a for a, b in zip([0] + cuts, cuts)]
        tail = 3 - (cuts or [0])[-1]
        idx = sum(d // 2 for d in sizes) + tail  # c-index
        need(results[-1] == idx, "Levi index formula")
    need(results == [0, 1, 1, 1, 1, 2, 2, 3], "all seven non-Borel indices")


def symplectic_tests():
    p = parabolic(3)
    emb = [embed(x) for x in p]
    j = {(i, i + 3): 1 for i in range(3)}
    j.update({(i + 3, i): -1 for i in range(3)})  # J-sign
    need(matrix_rank(j, 6) == 6 and all(j.get((b, a), 0) == -v for (a, b), v in j.items()), "standard J")
    need(rank_rows(emb) == 6, "faithful embedding")
    for x in emb:
        xt = {(b, a): v for (a, b), v in x.items()}
        xj, jx = product(xt, j), product(j, x)
        need(all(xj.get(s, 0) + jx.get(s, 0) == 0 for s in xj.keys() | jx.keys()), "symplectic")
    derived = []
    for s, x in enumerate(emb):
        for t, y in enumerate(emb):
            z = comm(x, y)
            need(z == embed(comm(p[s], p[t])), "Lie homomorphism")
            derived.append(z)
    need(rank_rows(emb + derived) == 6, "bracket closure")
    # Exact powers generating the lower-right sl2; inclusion in h' AND perfectness.
    e = embed({(1, 2): 1})
    f = embed({(2, 1): 1})  # sl2-minus
    h = comm(e, f)
    sh = [e, f, h]
    need(rank_rows(sh) == 3 and rank_rows(derived + sh) == rank_rows(derived), "derived Levi")
    need(comm(h, e) == {s: 2 * v for s, v in e.items()}, "sl2 upper")
    need(comm(h, f) == {s: -2 * v for s, v in f.items()}, "sl2 lower")
    # Functional on the embedding = x12 + x23. No choice of gamma from the manuscript is needed.
    b = kirillov(emb, lambda x: x.get((0, 1), 0) + x.get((1, 2), 0))  # h-func
    need(matrix_rank(b, 6) == 6, "Frobenius embedding")
    root_tests()

    # Independent 2016 comparison: q^C_3((1)|(3)) in the conventions of Panyushev-Yakimova.
    q = [embed({(i, i): 1}) for i in range(3)]
    q.extend(embed({(i, j): 1}) for i, j in ((0, 1), (0, 2), (1, 2), (2, 1)))
    q.extend([{(4, 1): 1}, {(5, 2): 1}, {(4, 2): 1, (5, 1): 1}])
    qs = [comm(x, y) for x in q for y in q]
    need(rank_rows(q + qs) == rank_rows(q) == 10 and rank_rows(qs + sh) == rank_rows(qs), "seaweed Levi")
    bq = kirillov(q, lambda x: sum(x.get(s, 0) for s in ((0, 2), (4, 1), (5, 2))))
    need(matrix_rank(bq, 10) == 10, "comparison seaweed Frobenius")


# tag, materially changed expression, replacement, independent family to exercise in each child.
# Search for the comment on the source line, never inside the mutation table.
MUT = [
    ("A-odd", "range(2, n, 2)", "range(1, n, 2)", "g"),
    ("A-left", "range(2, k, 2)", "range(2, k + 1, 2)", "g"),
    ("A-right", "if i % 2", "if not i % 2", "g"),
    ("last-start", "n - k", "k", "g"),
    ("T-sign", "j % 2 == k % 2", "j % 2 != k % 2", "g"),
    ("bi-end", "k + y", "y", "g"),
    ("top-arc", "(i - 1, i)", "(i, i)", "g"),
    ("bot-arc", "n - 1 - i", "n - 2 - i", "g"),
    ("bracket", "product(b, a)", "product(a, b)", "s"),
    ("trace-order", "(j, i)", "(i, j)", "r"),
    ("diag-basis", ": -1", ": 1", "r"),
    ("upper-basis", "range(i + 1, n)", "range(i + 2, n)", "r"),
    ("lower-basis", "(i, i - 1)", "(i - 1, i)", "r"),
    ("reverse-map", "n - 1 - j", "n - 1", "r"),
    ("last-a", "= 1", "= -1", "r"),
    ("covector", "= a[i]", "= 0", "r"),
    ("odd-link", "= 1", "= 0", "r"),
    ("v-tail", "[1, 1, -2]", "[1, 1, -1]", "r"),
    ("rank-one", "= v[j]", "= 1", "r"),
    ("comm-coord", "i * n + j", "i", "r"),
    ("square", "product(e, e)", "dict(e)", "r"),
    ("form-dim", "== d,", "== d - 1,", "r"),
    ("dual-action", "= -v", "= v", "s"),
    ("long-root", "= 2", "= 1", "s"),
    ("simple-coord", "r[0] + r[1]", "r[1]", "s"),
    ("cascade-orth", "== 0]", "< 0]", "s"),
    ("c-index", "+ tail", "- tail", "s"),
    ("J-sign", ": -1", ": 0", "s"),
    ("sl2-minus", "(2, 1)", "(1, 2)", "s"),
    ("h-func", "+ x.get((1, 2), 0)", "+ x.get((0, 0), 0)", "s"),
]


def source_checks(raw):
    need(raw.isascii() and b"\r" not in raw and raw.endswith(b"\n"), "ASCII LF")
    need(max(map(len, raw.splitlines())) <= 115 and not raw.startswith(b"#!"), "source layout")
    tree = ast.parse(raw.decode("ascii"))
    need(not any(isinstance(t, (ast.Assert, ast.Div)) for t in ast.walk(tree)), "syntax constraints")
    need(not any(isinstance(t, ast.Constant) and isinstance(t.value, float) for t in ast.walk(tree)), "exact")


def mutation_tests():
    with open(__file__, "rb") as f:
        raw = f.read()
    source_checks(raw)
    base = raw.decode("ascii").splitlines()
    need(len({x[0] for x in MUT}) == len(MUT) >= 25, "unique mutations")
    with tempfile.TemporaryDirectory(prefix="panyushev-referee-") as d:
        for idx, (tag, old, new, mode) in enumerate(MUT):
            rows = [i for i, line in enumerate(base) if line.endswith("  # " + tag)]
            need(len(rows) == 1, "mutation selector " + tag)
            i = rows[0]
            need(base[i].count(old) == 1 and old != new, "mutation expression " + tag)
            copy = list(base)
            copy[i] = copy[i].replace(old, new)
            need(sum(x != y for x, y in zip(copy, base)) == 1, "one physical line")
            target = os.path.join(d, "mutant_%02d.py" % idx)
            with open(target, "wb") as f:
                f.write(("\n".join(copy) + "\n").encode("ascii"))
            for opts in (["-B", "-S"], ["-B", "-S", "-O"]):
                job = subprocess.run([sys.executable] + opts + [target, "--probe", mode], capture_output=True)
                need(job.returncode == 1 and job.stdout.startswith(b"FAIL ") and not job.stderr, "survived " + tag)
    return len(MUT)


def main(args):
    actions = {"g": graph_tests, "r": ranks_tests, "s": symplectic_tests}
    if len(args) == 2 and args[0] == "--probe" and args[1] in actions:
        actions[args[1]]()
        return
    need(not args, "usage")
    for action in actions.values():
        action()
    total = mutation_tests()
    print("PASS T and weighted ranks n=3..24; meanders and Borel n=3..30")
    print("PASS Jordan and commutator: Q n=3..14; F_101,F_1009 n=3..24; powers Q n=3..24")
    print("PASS Kirillov Q n=3..10; primes dividing n<=10: scalar and degeneracy")
    print("PASS sp6: symplectic Lie embedding; perfect sl2; Frobenius rank 6; C3 indices 0,1,1,1,1,2,2,3")
    print("PASS %d physical single-line mutants rejected in each of normal and -O modes" % total)


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except Failed as err:
        print("FAIL", err)
        sys.exit(1)
