"""Finite exact regression tests, not an infinite-dimensional proof. Python 3.9+, standard library."""
import itertools
import math
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


def need(ok, label):
    if not ok:
        raise ArithmeticError(label)


def dot(a, b):
    return sum(u * v for u, v in zip(a, b))


def act(a, z):
    return tuple(dot(row, z) for row in a)


def tr(a):
    return tuple(zip(*a))


def unit(n, j):
    return tuple(int(i == j) for i in range(n))


def mass(x, r):
    return sum(abs(t) ** r for t in x)


def diag_budget(a, r):
    return 1 - a ** r  # M01


def fixed_j(z, j):
    return tuple(F(abs(t), abs(z[j])) for t in z)  # M02


def amp(z, j, a, r):
    return diag_budget(a, r) * abs(z[j]) ** r  # M03


def head_to_tail(a, z, j, m, c):
    return act(a, z)[:m] + (c * z[j],)  # M04


def adj_formula(a, y, j, m, c):
    return tuple(dot(col[:m], y[:m]) + (c * y[m] if k == j else 0) for k, col in enumerate(tr(a)))  # M05


def abs2(z):
    return z[0] ** 2 + z[1] ** 2  # M06


def gauss(a, z):
    return tuple((dot(row, [u for u, v in z]), dot(row, [v for u, v in z])) for row in a)  # M07


def sqr(x):
    n, d = math.isqrt(x.numerator), math.isqrt(x.denominator)
    need(F(n * n, d * d) == x, "square-input")
    return F(n, d)


def gram2(a):
    u, v = tr(a)
    return 1 - dot(u, u), -dot(u, v), 1 - dot(v, v)  # M08


def schur(h, k, l):
    if l == 0:
        return h  # M09
    return h - F(k * k, l)  # M10


def in_range_e1(h, k, l):
    return h * l != k * k or (h != 0 and l == k == 0)  # M11


def energy(e, z):
    h, k, l = e
    return h * z[0] ** 2 + 2 * k * z[0] * z[1] + l * z[1] ** 2  # M12


def target_min(k, l):
    return F(-k, l) if l else F(0)  # M13


def avg(z):
    return F(sum(z), len(z))  # M14


def dense_perturb(a, eta):
    n = len(a)
    return tuple(tuple(F(v + F(eta, n), 1 + eta) for v in row) for row in a)  # M15


def lower_eta(e, n, eta):
    return tuple(v + F(eta, n) for v in e)  # M16


def slope(a, x, j, r):
    return r * sum(v ** (r - 1) * w for v, w in zip(act(a, x), tr(a)[j]))  # M17


def block(a, m):
    return tuple(tuple(v if i < m and j < m else int(i == j) for j, v in enumerate(row))
                 for i, row in enumerate(a))  # M18


def xsum(s, r):
    t = s ** r
    return F(1 + t, 1 - t)  # M19


def shift_sum(s, r):
    return F(2 * F(1 + s, 2) ** r, 1 - s ** r)  # M20


def gap(s, r):
    h = F(1 + s, 2)
    return F(1 + s ** r - 2 * h ** r, 1 - s ** r)  # M21


def shift_value(s, i, reverse):
    return F(s ** abs(i) + s ** abs(i + (1 if reverse else -1)), 2)  # M22


def rem_x(s, r, n):
    t = s ** r
    return F(2 * t ** (n + 1), 1 - t)  # M23


def rem_a(s, r, n):
    t = s ** r
    return F(F(1 + s, 2) ** r * (t ** n + t ** (n + 1)), 1 - t)  # M24


def coeff_num(k, r):
    return int(k == 0) + int(k == r) - F(math.comb(r, k), 2 ** (r - 1))  # M25


def prime_at_one(r):
    return -r  # M26


def second_num(r):
    return F(r * (r - 1), 2)  # M27


def pow_three_halves(t):
    return sqr(t) ** 3  # M28


def column_jpow(d, r):
    return F(1, d ** (r - 1))  # M29


def added_block_mass(a, x, tail, r):
    return mass(act(a, x), r) + mass(tail, r)  # M30


def open_inside(mask, opens):
    return any(u and (u & mask) == u for u in opens)  # M31


def dense_sets(opens, full):
    return {s for s in range(full + 1) if all(not u or u & s for u in opens)}  # M32


def nowhere(opens, full):
    return {s for s in range(full + 1) if all(not u or open_inside(u & (full ^ s), opens) for u in opens)}  # M33


def cat_ideal(nw, full):
    cover = 0
    for s in nw:
        cover |= s  # M34
    return {s for s in range(full + 1) if (s & cover) == s}


def truncate(x, n):
    return tuple(z if i < n else 0 for i, z in enumerate(x))  # M35


def scaled_budget(a, x, r, j):
    return F(mass(x, r) - mass(act(a, x), r), abs(x[j]) ** r)  # M36


def head_bound(a, x, j, m, r):
    return mass(act(a, x)[:m], r) + mass(tr(a)[j][m:], r)  # M37


def tests():
    counts = {}
    d = (F(2, 3), F(1), F(0))
    a = tuple(tuple(t * k for k in unit(3, i)) for i, t in enumerate(d))
    mat = ((F(1, 3), F(1, 6), 0), (F(1, 2), F(1, 5), 0), (0, F(1, 4), 1))
    # mat is only for linear pairing tests; it is not assumed contractive.
    budget_n = escape_n = 0
    for r in (2, 3, 4, 5):
        for j in range(3):
            for z in itertools.product((-2, 0, F(1, 2), 1), repeat=3):
                ref = mass(z, r) - mass(act(a, z), r)
                need(ref >= amp(z, j, d[j], r), "budget-bound")
                zz = unit(3, j)
                need(amp(zz, j, d[j], r) == mass(zz, r) - mass(act(a, zz), r), "sharp-budget")
                if z[j]:
                    x = fixed_j(z, j)
                    need(x[j] == 1 and all(t >= 0 for t in x), "anchored")
                    need(scaled_budget(a, z, r, j) == mass(x, r) - mass(act(a, x), r), "homogeneity")
                    for m in range(j + 1, 4):
                        t = truncate(x, m)
                        need(all(t[k] == (x[k] if k < m else 0) for k in range(3)), "truncation")
                        need(t[j] == 1 and mass(t, r) <= mass(x, r), "truncate-domain")
                budget_n += 1
    counts["coordinate-cases"] = budget_n
    c = F(3, 7)
    for m in range(4):
        for j in range(3):
            for z in itertools.product((-1, 0, 2), repeat=3):
                y = (2, -3, 5, 7)[:m + 1]
                b = head_to_tail(mat, z, j, m, c)
                ref = act(mat, z)[:m] + (c * z[j],)
                need(b == ref, "escape-output")
                cols = [head_to_tail(mat, unit(3, k), j, m, c) for k in range(3)]
                need(tuple(dot(t, y) for t in cols) == adj_formula(mat, y, j, m, c), "adjoint-rows")
                need(dot(y, b) == dot(z, adj_formula(mat, y, j, m, c)), "duality")
                escape_n += 1
    counts["escape-pairings"] = escape_n
    # Sharp nonzero escape: rational circle, x_j at an absent as well as a present head coordinate.
    a2 = ((F(3, 5), 0), (0, 1))
    for m in range(3):
        for z in itertools.product((-2, 0, 1), repeat=2):
            b = head_to_tail(a2, z, 0, m, F(4, 5))
            need(mass(b, 2) <= mass(z, 2), "escape-contractive")
            if m == 2:
                need(mass(b, 2) == mass(z, 2), "escape-sharp")
    # Complex rational phases, exact moduli, including strict triangle inequality and zero coordinates.
    phases = [(0, 0), (1, 0), (0, -1), (3, 4), (-4, 3)]
    k = ((F(1, 3), F(2, 3)), (F(2, 3), F(1, 3)))
    cn = 0
    for z in itertools.product(phases, repeat=2):
        y = gauss(k, z)
        need(all(abs2(t) == sum(v*v for v in t) for t in z), "euclidean-modulus")
        norms = tuple(sqr(F(abs2(t))) for t in z)
        for i, row in enumerate(k):
            ref = (sum(w * t[0] for w, t in zip(row, z)), sum(w * t[1] for w, t in zip(row, z)))
            need(y[i] == ref and abs2(y[i]) <= dot(row, norms) ** 2, "complex-domination")
        for r in (2, 4):
            need(sum(abs2(t) ** (r // 2) for t in y) <= mass(norms, r), "complex-jensen")
        cn += 1
    counts["complex-pairs"] = cn
    # Infinite rank-one output, exact rational geometric tails. Coordinates start at zero here.
    theta, a0, c0 = F(3, 5), F(12, 25), F(4, 5)
    norm_v = F(a0*a0, 1-theta**2)
    need(norm_v == 1-c0*c0, "rank-one-budget")
    for t in (F(1, 5), F(2, 3)):
        full_pairing = F(a0, 1-theta*t)
        for m in range(16):
            v = tuple(a0*theta**k for k in range(m+1))
            m_head = sum(v[k]*t**k for k in range(m))
            rest = F(v[-1]*t**m, 1-theta*t)
            need(full_pairing == m_head + rest, "weak-simple-geometric")
            b_pairing = m_head + c0*t**m
            need(b_pairing-full_pairing == c0*t**m-rest, "dual-strong-tail")
            true_sq = (c0-v[-1])**2 + F(v[-1]**2*theta**2, 1-theta**2)
            need(true_sq == c0*c0 - 2*c0*v[-1] + norm_v*theta**(2*m), "sharp-limit")
    counts["infinite-output-geometric-heads"] = 32
    # Rational orthogonal projector A=uu^T; its nonnegative entries do not imply D=I-A entrywise positive.
    u = (F(3, 5), F(4, 5))
    proj = tuple(tuple(v*w for w in u) for v in u)
    defect = tuple(tuple(int(i==j)-v for j,v in enumerate(row)) for i,row in enumerate(proj))
    need(defect[0][1] < 0 and act(defect, u) == (0, 0), "order-versus-hilbert-positive")
    for j in range(2):
        e = unit(2,j)
        De = act(defect,e)
        need(act(defect,De) == De, "defect-square-root")
        need(mass(De,2) == mass(e,2)-mass(act(proj,e),2), "defect-identity")
        need(dot(e,u) != 0 and dot(De,u) == 0, "range-separation")

    # Enumerate positive 2x2 rational matrices; PSD 2x2 criterion independently certifies contractivity.
    hn = types = 0
    for steps in itertools.product(range(4), repeat=4):
        a, b, c, d0 = (F(k, 3) for k in steps)
        e = (1 - a*a - c*c, -a*b - c*d0, 1 - b*b - d0*d0)
        if min(e[0], e[2]) < 0 or e[0]*e[2] < e[1]**2:
            continue
        arr = ((a, b), (c, d0))
        for src in (arr, tr(arr)):
            for mx in (src, tuple(tuple(reversed(row)) for row in src)):
                e = gram2(mx)
                h, k, l = e
                for z in [(1, 0), (0, 1), (2, -3), (2, 1)]:
                    need(energy(e, z) == mass(z, 2) - mass(act(mx, z), 2), "gram")
                t = target_min(k, l)
                need(t >= 0 and (l*t + k) == 0, "minimizer")
                val = energy(e, (1, t))
                need(val == schur(h, k, l), "exact-inf")
                for w in (F(0), F(1, 7), 5, -3):
                    need(energy(e, (1, w)) - val == l * (w-t)**2, "quadratic-sharpness")
                # colspace(P) for P=I-A^*A: independent linear solvability Pz=e_1 incl zero-pivot.
                feasible = False
                if l:
                    basis = (1, F(-k, l))
                    feasible = dot((h,k), basis) != 0
                elif k == 0:
                    feasible = h != 0
                need(in_range_e1(h, k, l) == feasible == (val > 0), "actual-range")
                types |= 1 << int(feasible)
                hn += 1
    need(types == 3, "range-both")
    counts["hilbert-coordinate-orientations"] = hn
    bn = 0
    for d0 in (2, 3, 4):
        jmat = tuple((F(1, d0),) * d0 for _ in range(d0))
        perm = tuple(unit(d0, (i + 1) % d0) for i in range(d0))
        for r in (2, 3, 5):
            for j in range(d0):
                need(mass(tr(jmat)[j], r) == column_jpow(d0, r) < 1, "individual-deficit")
            u = (1,) * d0
            need(mass(act(jmat, u), r) == mass(u, r), "simultaneous-saturation")
            need((1+2)**r > 1 + 2**r, "overlap")
            for eta in (F(1, 5), F(1, 17)):
                # D = cyclic permutation: D + eta J has exact norm 1+eta on primal and dual.
                H = dense_perturb(perm, eta)
                for S, D in [(H, perm), (tr(H), tr(perm))]:
                    need(all(t > 0 for row in S for t in row), "strict-matrix")
                    need(act(S, u) == u and act(tr(S), u) == u, "two-normalizations")
                    x = unit(d0, 0)
                    for j in range(1, d0):
                        fac = [math.comb(r, 1) * v**(r-1) * row[j] for v, row in zip(act(S, x), S)]
                        need(slope(S, x, j, r) == sum(fac) > 0, "right-slope")
                    for z in itertools.product((-1, 0, 1), repeat=d0):
                        Av, Dv = act(S, z), act(D, z)
                        need(act(jmat, z) == (avg(z),) * d0 and d0*abs(avg(z))**r <= mass(z, r), "mean")
                        need(mass(Av, r) <= mass(z, r), "strict-contraction")
                        need(mass(tuple(a-b for a,b in zip(Av, Dv)), r) <= (2*eta)**r * mass(z, r), "error")
                        dif = tuple(F((1+eta)*a - b, eta) for a, b in zip(Av, Dv))
                        need(dif == act(jmat, z), "normalized-identity")
                        bn += 1
                    need(added_block_mass(S, u, (F(1, 2), F(1, 4)), r)
                         == mass(u + (F(1, 2), F(1, 4)), r), "tail-norming")
                e = unit(d0, d0-1)
                ar = tuple(tuple(e[i]*e[j] for j in range(d0)) for i in range(d0))
                got = tuple(x+eta*y for x,y in zip(act(ar, e), act(jmat, e)))
                need(lower_eta(e, d0, eta) == got and mass(got, r) >= 1, "lower-normalization")
            # Actual head-tail bound with an overlapping head, comparing to a directly computed residual.
            for j in range(d0):
                z = tuple(1 if i == j else 2 for i in range(d0))
                for m in range(d0 + 1):
                    head = act(jmat, z)[:m]
                    coltail = act(jmat, unit(d0, j))[m:]
                    budget = mass(z, r) - mass(head, r)
                    need(mass(coltail, r) <= budget, "head-escape")
                    need(head_bound(jmat, z, j, m, r) == mass(head + coltail, r), "split")
        for m in range(d0 + 1):
            for a, b in ((perm, tr(perm)), (tr(perm), perm)):
                C = block(a, m)
                need(tr(C) == block(b, m), "block-dual")
                for z in itertools.product((-1, 2), repeat=d0):
                    qz = (0,) * m + z[m:]
                    pz = z[:m] + (0,) * (d0 - m)
                    ref = act(a, pz)[:m] + qz[m:]
                    need(act(C, z) == ref, "head-plus-identity")
    counts["jensen-perturbation-cases"] = bn
    sn = 0
    for r in (2, 3, 4, 5, 7):
        coef = [coeff_num(k, r) for k in range(r+1)]
        need(sum(coef) == sum(i*t for i,t in enumerate(coef)) == 0, "double-root")
        need(sum(i*(i-1)*t for i,t in enumerate(coef)) == second_num(r), "second-derivative")
        need(prime_at_one(r) == sum(-1 for _ in range(r)), "simple-root")
        for s in (F(1, 3), F(3, 5), F(7, 8), F(19, 20)):
            for n in (0, 1, 2, 5):
                x = tuple(s**abs(i) for i in range(-n,n+1))
                need(mass(x, r) + rem_x(s, r, n) == xsum(s, r), "bilateral-input")
                for reverse in (False, True):
                    y = tuple(shift_value(s, i, reverse) for i in range(-n,n+1))
                    ref = tuple(F(t + s**abs(i + (1 if reverse else -1)), 2) for t, i in zip(x, range(-n,n+1)))
                    need(y == ref, "shift-orientation")
                    full = mass(y, r) + rem_a(s, r, n)
                    need(full == shift_sum(s, r), "bilateral-output")
                    delta = xsum(s, r) - full
                    need(0 < delta == gap(s, r), "bilateral-defect")
                    need(delta*(1-s**r) == sum(c*s**i for i,c in enumerate(coef)), "coefficients")
                    sn += 1
    for a,b,c in ((1,5,7), (7,13,17)):
        s, h = F(a*a,c*c), F(b*b,c*c)
        need(h == F(1+s, 2), "rational-pair")
        t, v = pow_three_halves(s), pow_three_halves(h)
        need((t, v) == (F(a**3,c**3), F(b**3,c**3)), "nonintegral-exponent")
        xx = 1 + 2*t + F(2*t*t, 1-t)
        yy = 2*v + 2*t*v + F(2*t*t*v, 1-t)
        need(xx - yy == F(1+t-2*v, 1-t) > 0, "fractional-shift")
    counts["two-sided-geometric-sums"] = sn
    full = 7
    groups = {}
    tops = 0
    for bits in range(256):
        op = {u for u in range(8) if bits & (1 << u)}
        if 0 not in op or full not in op or any((u|v) not in op or (u&v) not in op for u in op for v in op):
            continue
        dd, nw = dense_sets(op,full), nowhere(op,full)
        for s in range(8):
            closure = full
            for u in op:
                if not (s & u):
                    closure &= full ^ u
            interior = 0
            for u in op:
                if not (u & (full ^ closure)):
                    interior |= u
            need((s in dd) == (closure == full), "dense-closure")
            need((s in nw) == (interior == 0), "nowhere-interior")
        cats = cat_ideal(nw,full)
        need(cats == nw, "finite-meager")
        other = groups.setdefault(tuple(sorted(dd)), (nw,cats))
        need(other == (nw,cats), "similar-meager")
        tops += 1
    need(tops == 29, "three-point-topologies")
    counts["finite-topologies"] = tops
    return counts


CHANGES = (
    ("1 - a ** r", "1 - a"),
    ("abs(z[j])", "1"),
    ("abs(z[j]) ** r", "abs(z[j])"),
    ("c * z[j]", "c * z[0]"),
    ("k == j", "k != j"),
    ("+ z[1] ** 2", "- z[1] ** 2"),
    ("[v for u, v in z]", "[u for u, v in z]"),
    ("-dot(u, v)", "dot(u, v)"),
    ("return h", "return 0"),
    ("h - F", "h + F"),
    ("h != 0 and l == k == 0", "l != 0 and h == k == 0"),
    ("+ 2 * k", "+ k"),
    ("F(-k, l)", "F(k, l)"),
    ("len(z)", "len(z) + 1"),
    ("1 + eta", "1 + 2*eta"),
    ("F(eta, n)", "F(eta, n+1)"),
    ("r - 1", "r"),
    ("enumerate(a)", "enumerate(reversed(a))"),
    ("1 + t", "1 + 2*t"),
    ("2 * F", "3 * F"),
    ("2 * h", "h"),
    ("1 if reverse else -1", "-1 if reverse else 1"),
    ("n + 1", "n + 2"),
    ("t ** n + t ** (n + 1)", "2 * t ** n"),
    ("2 ** (r - 1)", "2 ** r"),
    ("return -r", "return r"),
    ("(r - 1), 2", "(r - 1), 3"),
    ("** 3", "** 2"),
    ("r - 1", "r"),
    ("+ mass(tail, r)", "- mass(tail, r)"),
    ("== u", "!= u"),
    ("not u or u & s", "not u or not (u & s)"),
    ("full ^ s", "s"),
    ("cover |= s", "cover &= s"),
    ("i < n", "i <= n"),
    ("abs(x[j]) ** r", "abs(x[j])"),
    ("tr(a)[j][m:]", "tr(a)[j][:m]"),
)


def mutants():
    data = Path(__file__).read_bytes()
    lines = data.decode("ascii").splitlines(keepends=True)
    need(all(len(x.rstrip("\n")) <= 115 for x in lines), "source-width")
    need(b"\r" not in data and data.endswith(b"\n"), "source-newlines")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as loc:
        hits = []
        for i, (old, new) in enumerate(CHANGES, 1):
            token = "# M%02d\n" % i
            ids = [n for n,t in enumerate(lines) if t.endswith(token)]
            need(len(ids) == 1, "mutation-location")
            n = ids[0]
            need(lines[n].count(old) == 1, "mutation-pattern-%02d" % i)
            changed = lines[n].replace(old, new)
            need(changed != lines[n], "mutation-noop")
            path = Path(loc, "case_%02d.py" % i)
            path.write_bytes(("".join(lines[:n] + [changed] + lines[n+1:])).encode("ascii"))
            p = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True)
            need(p.returncode == 33 and p.stderr.startswith(b"CHECK:") and not p.stdout, "survivor-%02d" % i)
            hits.append(p.stderr.decode("ascii").strip()[6:])
    return hits


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] not in ([], ["--mutate"]):
        return 2
    counts = tests()
    msg = ["%s=%s" % (key, counts[key]) for key in sorted(counts)]
    if sys.argv[1:]:
        hits = mutants()
        msg += ["mathematical-mutants-killed=%s/%s" % (len(hits), len(CHANGES)), "witnesses=" + ",".join(hits)]
    print("\n".join(msg))
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except ArithmeticError as exc:
        print("CHECK:" + str(exc), file=sys.stderr)
        sys.exit(33)
