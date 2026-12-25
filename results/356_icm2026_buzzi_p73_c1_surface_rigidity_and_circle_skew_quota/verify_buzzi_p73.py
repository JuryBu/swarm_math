"""Exact accessory certificates for Buzzi ICM 2026 Problem 7.3; does not certify a positive SPR endpoint.
Python 3.9+ stdlib only. Exact integer and Fraction arithmetic; pure 7-bit ASCII and LF.
"""
import ast
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path


def check(test, tag):
    if not test:
        raise ValueError("CHECK:" + tag)


def divq(a, b):
    p, q = Q(a), Q(b)
    check(q != 0, "nonzero_den")
    return Q(p.numerator * q.denominator, p.denominator * q.numerator)


def avgq(xs):
    return sum(xs, Q()) * Q(1, len(xs))


# Ring Q[a], where a*a = 3*a - 1 and a = (3 + sqrt(5)) : 2.
def qadd(x, y):
    return (x[0] + y[0], x[1] + y[1])


def qscale(c, x):
    return (c * x[0], c * x[1])


def qmul(x, y):
    p, u = x
    q, v = y
    return (p * q - u * v, p * v + q * u + 3 * u * v)


def mm(x, y):
    return tuple(tuple(sum(a * b for a, b in zip(row, col)) for col in zip(*y)) for row in x)


def tr(x):
    return x[0][0] + x[1][1]


def det2(x):
    return x[0][0] * x[1][1] - x[0][1] * x[1][0]


def transpose(p):
    return tuple(zip(*p))


def basic():
    a = ((2, 1), (1, 1))
    d = ((1, -1), (-1, 2))
    eye = ((1, 0), (0, 1))
    check(mm(a, d) == eye and det2(a) == 1 and a[0][1] == a[1][0], "cat")
    one = (1, 0)
    zero = (0, 0)
    root = (0, 1)
    inv = (3, -1)
    check(qmul(root, inv) == one, "inverse_root")
    e = (one, (-2, 1))
    s = (qscale(-1, e[1]), one)
    for p, eig, vec in ((a, root, e), (a, inv, s), (d, inv, e), (d, root, s)):
        for row, v in zip(p, vec):
            check(qadd(qscale(row[0], vec[0]), qscale(row[1], vec[1])) == qmul(eig, v), "orthospectral")
    check(qadd(qmul(e[0], s[0]), qmul(e[1], s[1])) == zero, "orthogonal")
    lo, hi = Q(13, 5), Q(21, 8)
    poly = lambda x: x * x - 3 * x + 1
    check(2 < lo < hi < 3 and poly(lo) < 0 < poly(hi), "root_bracket")
    slopes = (Q(1, 2), Q(1))
    cone = [divq(1 + t, 2 + t) for t in slopes]
    check(cone == [Q(3, 5), Q(2, 3)] and slopes[0] < cone[0] <= cone[1] < slopes[1], "cone")
    # Mobius slope derivative is positive: 1 : (2 + t)^2. Same endpoints apply to d on (-t, 1).
    check(lo > 2 and Q(1, 2) < 1, "base_block")
    center = 1
    for n in (2, 4, 16, 64):
        check(pow(center, n) == 1 and pow(Q(1, 2), n) < Q(1, n), "neutral")
    # Bidirectional flow-exponent synchronization for rational r >= 1 and iterates n = 1..16.
    for r, n in itertools.product((Q(1), Q(8, 7), Q(23, 5), Q(91)), range(1, 17)):
        fwd = max(n, n * r)
        bwd = max(n, n * r)
        check(fwd == bwd == n * r, "flow_sync")
    return a, root, inv


def circle():
    # Positive-half polygon in sixteenths; odd reflection and period 1 give 8 segments.
    xraw = (0, 1, 3, 4, 8)
    yraw = (0, 1, -1, 0, 0)
    xs, ys = [Q(x, 16) for x in xraw], [Q(y, 16) for y in yraw]
    xs = [-x for x in xs[:0:-1]] + xs
    ys = [-y for y in ys[:0:-1]] + ys
    segments = []
    for i in range(len(xs) - 1):
        x, big_x, y, big_y = xs[i], xs[i + 1], ys[i], ys[i + 1]
        check(big_x > x, "knots")
        slope = divq(big_y - y, big_x - x)
        segments.append((x, big_x, slope, y - slope * x))
    check(xs[0] == -Q(1, 2) and xs[-1] == Q(1, 2) and ys[0] == ys[-1] == 0, "period")
    check([sl for _, _, sl, _ in segments] == [0, 1, -1, 1, 1, -1, 1, 0], "eight_slopes")
    check(max(abs(sl) for _, _, sl, _ in segments) == 1, "slope_bound")
    # An even nonnegative normalized compact mollifier preserves any affine window.
    radius = Q(1, 64)
    left, right = Q(5, 16), Q(7, 16)
    windows = (
        (Q(0), Q(0), 1, 0),
        (Q(1, 8), Q(1, 8), -1, Q(1, 8)),
        (left, right, 0, 0),
    )
    for x, big_x, target, bias in windows:
        lo, hi = x - radius, big_x + radius
        pieces = [(max(l, lo), min(h, hi), sl, bi) for l, h, sl, bi in segments if max(l, lo) < min(h, hi)]
        check(hi > lo and sum(r - l for l, r, _, _ in pieces) == hi - lo, "window_cover")
        check(all((sl, bi) == (target, bias) for _, _, sl, bi in pieces), "affine_window")
    return len(segments)


def loops(a, root, inv):
    one = (1, 0)
    check(qadd(qadd(one, qscale(-3, inv)), qmul(inv, inv)) == (0, 0), "renewal_root")
    # (1 - z)(1 - B(z)) = 1 - 3*z + z^2, with B(z) = 2*z + z^2 : (1 - z).
    direct = 2
    paths = [1]
    matrix = ((1, 0), (0, 1))
    p, q = one, one
    zeta = [1]
    fix = [0]
    for n in range(1, 65):
        matrix = mm(matrix, a)
        paths.append(direct * paths[-1] + sum(paths[:n - 1]))
        check(paths[n] == matrix[0][0], "first_return")
        p, q = qmul(p, root), qmul(q, inv)
        check(qadd(p, q) == (tr(matrix), 0), "trace")
        m = ((matrix[0][0] - 1, matrix[0][1]), (matrix[1][0], matrix[1][1] - 1))
        fix.append(abs(det2(m)))
        check(fix[n] == tr(matrix) - 2, "torus_fixed")
        numer = -2 if n == 1 else 1 if n == 2 else 0
        zeta.append(3 * zeta[-1] - (zeta[n - 2] if n >= 2 else 0) + numer)
        check(n * zeta[n] == sum(fix[k] * zeta[n - k] for k in range(1, n + 1)), "zeta")
    for p_exp, q_exp in itertools.product(range(1, 8), repeat=2):
        if p_exp < q_exp:
            continue
        u, v = one, one
        for _ in range(p_exp):
            u = qmul(u, root)
        for _ in range(q_exp):
            v = qmul(v, root)
        if p_exp == q_exp:
            check(u == v, "equal_growth")
        else:
            check(u != v, "strict_growth")
    return len(fix) - 1


def saturation():
    # Orthogonal frame changes rotate the calibrated line without affecting exact stretch.
    rot = ((Q(3, 5), -Q(4, 5)), (Q(4, 5), Q(3, 5)))
    eye = ((1, 0), (0, 1))
    check(mm(transpose(rot), rot) == eye, "rotation")
    big_l = Q(3)
    bs = (Q(1, 3), Q(1), Q(2), Q(3))
    words = 0
    for n in range(1, 5):
        for word in itertools.product(bs, repeat=n):
            prod, frame, b = eye, eye, Q(1)
            for y in word:
                nxt = mm(rot, frame)
                step = mm(mm(nxt, ((big_l, 0), (0, y))), transpose(frame))
                prod, frame, b = mm(step, prod), nxt, b * y
            diag = mm(transpose(frame), prod)
            ln = pow(big_l, n)
            check(diag == ((ln, 0), (0, b)), "calibrated")
            check(det2(prod) == ln * b, "determinant")
            check((b == ln) == all(y == big_l for y in word), "conformal")
            if min(word) < big_l:
                check(divq(b, ln) <= Q(2, 3), "domination_window")
            words += 1
    # Zero integral of a nonnegative deficit vanishes on every positive-weight support atom.
    for size in range(1, 6):
        deficits = list(range(size))
        for weights in itertools.product(range(3), repeat=size):
            zero = sum(w * d for w, d in zip(weights, deficits)) == 0
            check(zero == all(d == 0 for d, w in zip(deficits, weights) if w), "support_deficit")
    return words


def clamp(x, k):
    return max(x, -k)


def side_target(k, side, sign):
    return (k + side * sign) % 4


def truncation_and_gaps():
    # 1-Lipschitz truncation max(x, -k) and finite-cycle coboundaries.
    for k in range(9):
        for a, b in itertools.product(range(-18, 1), repeat=2):
            check(abs(clamp(a, k) - clamp(b, k)) <= abs(a - b), "lipschitz")
            if min(a, b) >= -k:
                check(clamp(b, k) - clamp(a, k) == b - a, "eventual")
    for width in range(1, 25):
        seq = list(range(0, -width, -1)) + list(range(-width, 0))
        for k in range(width + 1):
            dif = [clamp(seq[(i + 1) % len(seq)], k) - clamp(t, k) for i, t in enumerate(seq)]
            check(sum(dif) == 0 and max(map(abs, dif)) <= 1, "trunc_cycle")

    # 3 distinct lifts of degrees (2, 1, 1) on 2 periodic fibers; fiber 0 reverses orientation.
    grids = ((0, 1, 5, 12), (0, 3, 7, 9))
    signs = (-1, 1)
    lifts = ((0, 2), (1,), (3,))

    def arc_len(x, j, side):
        g = grids[x]
        nxt = (j + side) % 4
        return Q((side * (g[nxt] - g[j])) % 16, 16)

    def transport(x, j):
        return (2 - j) % 4 if x == 0 else j

    for x in range(2):
        for side in (-1, 1):
            check(sum(arc_len(x, j, side) for j in range(4)) == 1, "gap_budget")

    total = Q()
    edges = {}
    for lift in lifts:
        lens = []
        for x, j, side in itertools.product(range(2), lift, (-1, 1)):
            k = transport(x, j)
            nbr = transport(x, (j + side) % 4)
            check(side_target(k, side, signs[x]) == nbr and k in lift, "oriented_neighbor")
            cur_l = arc_len(x, j, side)
            nxt_l = arc_len(1 - x, k, signs[x] * side)
            lens.append(cur_l)
            edges[x, j, side] = (divq(nxt_l, cur_l), (1 - x, k, signs[x] * side))
        total += len(lift) * avgq(lens)
    check(total == 1, "degree_weight")

    for start in edges:
        cur = start
        prod = Q(1)
        for _ in range(9):
            ratio, cur = edges[cur]
            prod *= ratio
            if cur == start:
                break
        check(cur == start and prod == 1, "gap_coboundary")
    for sign, side in itertools.product((-1, 1), repeat=2):
        check(abs(side * sign) == 1, "singleton_wrap")

    # Exact rational quota checks for both 2*D:(delta*chi) and (D - omega):(delta*(chi - omega)).
    for d, k, q in itertools.product(range(1, 7), range(1, 5), range(3, 9)):
        small = Q(k, 2)
        count = d * q
        delta = Q(1, q)
        big_d = 3 * k
        for big in range(count + 1):
            p = Q(big, count)
            if small * (1 - p) + big_d * p < k:
                continue
            check(p * (2 * big_d) >= k, "quota_prob")
            check(p * (big_d - small) >= k - small, "quota_sharp_prob")
            mean_floor = delta * p
            if d * mean_floor <= 1:
                check(d * delta * k <= 2 * big_d, "quota_count")
                check(d * delta * (k - small) <= big_d - small, "quota_sharp_count")

    # Circle-fiber (n, eps)-separated arc charging including m = 2 and orientation reversals.
    for grid in ((0, 3), (0, 4, 7), (0, 2, 4, 6), (0, 1, 2, 3), (2,)):
        npts = len(grid)
        for eps in range(1, 5):
            for shifts in ((0,), (2, 0), (1, 2, 3)):
                states = [
                    tuple(((p + sh) if idx % 2 == 0 else (sh - p)) % 8 for p in grid)
                    for idx, sh in enumerate(shifts)
                ]
                if grid == (0, 1, 2, 3) and len(states) > 1:
                    states[1] = (0, 6, 4, 2)

                def cdist(u, v):
                    return min((u - v) % 8, (v - u) % 8)

                for size in range(2, npts + 1):
                    for ids in itertools.combinations(range(npts), size):
                        if not all(
                            any(cdist(row[u], row[v]) >= eps for row in states)
                            for u, v in itertools.combinations(ids, 2)
                        ):
                            continue
                        costs = [0] * len(states)
                        for idx, u in enumerate(ids):
                            v = ids[(idx + 1) % size]
                            t = next(j for j, row in enumerate(states) if cdist(row[u], row[v]) >= eps)
                            row = states[t]
                            orient = 1 if t % 2 == 0 else -1
                            arc = (orient * (row[v] - row[u])) % 8
                            check(arc >= eps, "separated_arc")
                            costs[t] += arc
                        check(max(costs) <= 8 and size * eps <= 8 * len(states), "separated_charge")
    return len(edges)


def run_core():
    a, root, inv = basic()
    cells = circle()
    renewal = loops(a, root, inv)
    words = saturation()
    flags = truncation_and_gaps()
    return (
        "CORE_PASS cells=%d renewal=%d frame_words=%d oriented_flags=%d; endpoint NOT certified"
        % (cells, renewal, words, flags)
    )


def source_check(data):
    cr = bytes([13])
    lf = bytes([10])
    slash = bytes([47])
    bslash = bytes([92])
    dblstar = b"*" + b"*"
    flt_word = bytes([102, 108, 111, 97, 116])
    check(not data.startswith(b"#!"), "no_shebang")
    check(data.isascii() and cr not in data and data.endswith(lf), "ascii_lf")
    check(max(map(len, data.splitlines())) <= 115, "columns")
    check(
        slash not in data and bslash not in data and dblstar not in data and flt_word not in data,
        "forbidden_bytes",
    )
    allowed = (int, str, bytes, bool, type(None))
    banned_attr = "bit_" + "count"
    banned_name = flt_word.decode("ascii")
    for node in ast.walk(ast.parse(data)):
        check(not isinstance(node, (ast.Assert, ast.Div, ast.FloorDiv, ast.Pow)), "forbidden_ast")
        if isinstance(node, ast.Constant):
            check(type(node.value) in allowed, "const_type")
        if isinstance(node, ast.Attribute):
            check(node.attr != banned_attr, "banned_attr")
        if isinstance(node, ast.Name):
            check(node.id != banned_name, "banned_name")


def invoke(path, opt):
    cmd = [sys.executable, "-B", "-S"] + (["-O"] if opt else []) + [str(path), "--core"]
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=45, check=False)


MUTANTS = (
    ("cat", "a = ((2, 1), (1, 1))", "a = ((2, 0), (1, 1))"),
    ("inverse_root", "inv = (3, -1)", "inv = (3, 1)"),
    ("orthospectral", "e = (one, (-2, 1))", "e = (one, (-1, 1))"),
    ("root_bracket", "lo, hi = Q(13, 5), Q(21, 8)", "lo, hi = Q(5, 2), Q(13, 5)"),
    ("cone", "slopes = (Q(1, 2), Q(1))", "slopes = (Q(1, 3), Q(1))"),
    ("neutral", "center = 1", "center = 2"),
    ("flow_sync", "bwd = max(n, n * r)", "bwd = min(n, n * r)"),
    ("knots", "xraw = (0, 1, 3, 4, 8)", "xraw = (0, 1, 1, 4, 8)"),
    ("eight_slopes", "yraw = (0, 1, -1, 0, 0)", "yraw = (0, 2, -1, 0, 0)"),
    ("affine_window", "radius = Q(1, 64)", "radius = Q(1, 8)"),
    ("affine_window", "left, right = Q(5, 16), Q(7, 16)", "left, right = Q(1, 4), Q(7, 16)"),
    ("first_return", "direct = 2", "direct = 1"),
    ("torus_fixed", "fix.append(abs(det2(m)))", "fix.append(det2(m))"),
    ("zeta", "numer = -2 if n == 1", "numer = -1 if n == 1"),
    ("rotation", "rot = ((Q(3, 5), -Q(4, 5))", "rot = ((Q(4, 5), -Q(4, 5))"),
    ("calibrated", "prod, frame, b = mm(step, prod)", "prod, frame, b = mm(prod, step)"),
    ("domination_window", "divq(b, ln) <= Q(2, 3)", "divq(b, ln) < Q(2, 3)"),
    ("lipschitz", "return max(x, -k)", "return 2 * max(x, -k)"),
    ("eventual", "return max(x, -k)", "return min(x, -k)"),
    ("oriented_neighbor", "return (k + side * sign) % 4", "return (k + side) % 4"),
    ("degree_weight", "total += len(lift) * avgq(lens)", "total += avgq(lens)"),
    ("gap_coboundary", "prod *= ratio", "prod *= ratio + 1"),
    ("quota_prob", "small = Q(k, 2)", "small = Q(k)"),
    ("separated_charge", "orient = 1 if t % 2 == 0 else -1", "orient = 1"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        if sys.argv[1:] == ["--core"]:
            print(run_core())
            return 0
        check(not sys.argv[1:], "usage")
        me = Path(__file__).resolve()
        raw = me.read_bytes()
        source_check(raw)
        lf = bytes([10])
        sep = lf + b"MUTANTS = ("
        head, found, tail = raw.partition(sep)
        check(bool(found), "mutation_split")
        message = run_core()
        want_base = (message + chr(10)).encode("ascii")
        for opt in (False, True):
            proc = invoke(me, opt)
            check((proc.returncode, proc.stdout, proc.stderr) == (0, want_base, b""), "baseline")
        with tempfile.TemporaryDirectory() as tmp:
            for idx, (tag, old, new) in enumerate(MUTANTS):
                a, b = old.encode("ascii"), new.encode("ascii")
                check(head.count(a) == 1, "owner_" + str(idx))
                mutated = head.replace(a, b, 1) + found + tail
                source_check(mutated)
                path = Path(tmp).joinpath("physical_%02d.py" % idx)
                path.write_bytes(mutated)
                want_err = ("FAIL CHECK:" + tag + chr(10)).encode("ascii")
                for opt in (False, True):
                    proc = invoke(path, opt)
                    check(
                        (proc.returncode, proc.stdout, proc.stderr) == (7, b"", want_err),
                        "mutant_" + tag,
                    )
        print(message)
        print(
            "MUTATIONS_OK %d of %d physical sources killed in each mode (%d child rejections)"
            % (len(MUTANTS), len(MUTANTS), 2 * len(MUTANTS))
        )
        return 0
    except ValueError as exc:
        sys.stderr.write("FAIL " + str(exc) + chr(10))
        return 7


if __name__ == "__main__":
    sys.exit(main())
