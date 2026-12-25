"""Exact exponent ledger, phase Gram, cap LP dual certificate, and physical mutation checks.
Python 3.9+ stdlib only. Exact integer and Fraction arithmetic; pure 7-bit ASCII and LF.
"""
import ast
import itertools
from fractions import Fraction as F
from pathlib import Path
import subprocess
import sys
import tempfile

NAMES = ("h", "eta", "evol", "fvol")


def need(ok, why):
    if not ok:
        raise ValueError("CHECK:" + why)


def add(*vectors):
    return tuple(sum(s) for s in zip(*vectors))


def scale(k, v):
    return tuple(k * x for x in v)


def mm(a, b):
    return [[sum(x * y for x, y in zip(r, c)) for c in zip(*b)] for r in a]


def mv(a, v):
    return [sum(x * y for x, y in zip(r, v)) for r in a]


def dot(u, v):
    return sum(x * y for x, y in zip(u, v))


def transpose(a):
    return list(map(list, zip(*a)))


def quat_gens():
    i = [[0, -1, 0, 0], [1, 0, 0, 0], [0, 0, 0, -1], [0, 0, 1, 0]]
    j = [[0, 0, -1, 0], [0, 0, 0, 1], [1, 0, 0, 0], [0, -1, 0, 0]]
    eye = [[int(a == b) for b in range(4)] for a in range(4)]
    return eye, i, j


def quat():
    eye, i, j = quat_gens()
    mats = [eye, i, j, mm(i, j)]
    for a, x in enumerate(mats):
        for b, y in enumerate(mats):
            z = mm(transpose(x), y)
            if a == b:
                need(z == eye, "unit")
            else:
                need(all(z[c][d] == -z[d][c] for c in range(4) for d in range(4)), "orthogonal")


def phase_and_diff():
    eye, j1, j2 = quat_gens()
    # Verify (2H)^T (2H) = (4*lam1^2 + 4*lam2^2 + tau^2) I for H = lam1*J1 + lam2*J2 + (tau:2)*I.
    for l1, l2, tau in ((1, 0, 0), (0, 1, 0), (0, 0, 1), (2, -3, 5), (-7, 4, -3)):
        two_h = [
            [2 * l1 * j1[r][c] + 2 * l2 * j2[r][c] + tau * eye[r][c] for c in range(4)]
            for r in range(4)
        ]
        gram = mm(transpose(two_h), two_h)
        scalar = 4 * l1 * l1 + 4 * l2 * l2 + tau * tau
        target = [[scalar * eye[r][c] for c in range(4)] for r in range(4)]
        need(gram == target, "phase-gram")
    # Verify double-difference signs for squared distance and center forms.
    x0 = (1, -2, 3, -1)
    x1 = (4, 1, -2, 5)
    y = (-3, 2, 1, 4)
    ys = (2, -1, 5, -2)
    d1 = tuple(a - b for a, b in zip(x1, x0))
    dy = tuple(a - b for a, b in zip(y, ys))
    sq_dd = (
        (dot(add(x1, scale(-1, y)), add(x1, scale(-1, y)))
         - dot(add(x0, scale(-1, y)), add(x0, scale(-1, y))))
        - (dot(add(x1, scale(-1, ys)), add(x1, scale(-1, ys)))
           - dot(add(x0, scale(-1, ys)), add(x0, scale(-1, ys))))
    )
    need(sq_dd == -2 * dot(d1, dy), "shell-sign")
    for jl in (j1, j2):
        # Center residual is v_l - u_{i,l} - x_i^T J_l y; double difference leaves -d_i^T J_l (y - y_*).
        cen_dd = (
            (-dot(x1, mv(jl, y)) - (-dot(x0, mv(jl, y))))
            - (-dot(x1, mv(jl, ys)) - (-dot(x0, mv(jl, ys))))
        )
        need(cen_dd == -dot(d1, mv(jl, dy)), "center-sign")


def ledger():
    h, eta, e, f = [tuple(int(i == j) for j in range(4)) for i in range(4)]
    det_low = add(scale(5, eta), f, scale(-2, h))
    proj_low = add(scale(5, eta), e, scale(-2, h))
    box_high = add(scale(4, h), scale(-1, det_low))
    frac_low = add(proj_low, scale(-1, box_high))
    need(frac_low == (-8, 10, 1, 1), "occupancy")
    path = (0, 1, 1, 2)
    proj_phi_pow = 1 - sum(path) - 4
    need(proj_phi_pow == -7, "hadamard")
    final = add(scale(4, h), scale(proj_phi_pow, frac_low), scale(-1, proj_low))
    need(final == (62, -75, -8, -7) and len(NAMES) == len(final), "thick")


def cap_lp():
    # Universal certificate: W >= 2D-r and W >= 3r.
    dual = (F(3, 4), F(1, 4))
    low = add(scale(dual[0], (2, -1)), scale(dual[1], (0, 3)))
    need(sum(dual) == 1 and min(dual) >= 0 and low == (F(3, 2), 0), "lp-dual")
    need(3 * low[0] - 4 == F(1, 2), "w-slack")
    # A nonzero two-by-two minor in the rotation pairs two distinct deficits.
    for perm in itertools.permutations(range(3)):
        ds = [2, 5, 8]
        need(ds[perm[0]] + ds[perm[1]] >= sum(ds) - max(ds), "matching")
    # Supplemental tests of the symbolic certificate, not its proof.
    grid = (F(0), F(1, 3), F(1, 2), F(2, 3), F(1))
    for tup in itertools.product(grid, repeat=3):
        d = (F(0),) + tup
        for a, b in itertools.product(grid + (F(2),), repeat=2):
            if a < d[1] or b < d[2]:
                continue
            tt = [max(d[k], d[k ^ 1] - a, d[k ^ 2] - b) for k in range(1, 4)]
            w = sum(tt) + a + b
            need(2 * w >= 3 * sum(d), "grid")
    # Input axes (2,2,3:2,3:2), centers (2,3:2).
    s, u, t = 5, F(7, 2), 1
    need((2 * (2 + s + u), 2 * s, 2 * (t + u)) == (21, 10, 9), "example")


def det2(v, w):
    return v[0] * w[1] - v[1] * w[0]


def area2(tri):
    return abs(sum(det2(tri[i - 1], tri[i]) for i in range(len(tri))))


def geometry():
    c = F(62, 75)
    weight = F(75, 238)
    other = 1 - weight
    # Coefficients after convex mixing for j >= k and j <= k.
    above = add(scale(other, (-2, 1)), scale(weight, (2, 1 - c)))
    below = add(scale(other, (0, -1)), scale(weight, (2 - c, 1)))
    need(above == (F(-88, 119), F(88, 119)), "j-above")
    need(below == (F(44, 119), F(-44, 119)), "j-below")
    a = other * F(1, 2) + weight * F(67, 75)
    b = 1 - other * F(1, 2) - weight * F(68, 75)
    q = (a, b)
    need(q == (F(297, 476), F(177, 476)), "newpoint")
    v = (F(10, 17), F(5, 17))
    u = (F(5, 8), F(3, 8))
    w = (F(3, 5), F(3, 10))
    need(6 * a == 3 + 2 * b and w[0] < a < u[0], "outer-edge")
    need(11 * a - 5 * b - 5 == F(1, 238), "old-facet")
    need(all(629 * x - 289 * y == 285 for x, y in (v, q)), "new-facet")
    need(629 * w[0] - 289 * w[1] > 285, "gap")
    tri = (v, q, u)
    p = tuple(sum(xs) * F(1, 3) for xs in zip(*tri))
    need(p == (F(583, 952), F(991, 2856)), "strongpoint")
    need(11 * p[0] - 5 * p[1] - 5 == F(1, 714), "strict")
    need(area2(tri) == F(1, 32368), "new-area")
    need(area2((v, w, u)) == F(1, 1360), "wedge")
    need(area2(tri) == F(5, 119) * area2((v, w, u)), "ratio")


def core():
    quat()
    phase_and_diff()
    ledger()
    cap_lp()
    geometry()


def source_check(data):
    cr = bytes([13])
    lf = bytes([10])
    slash = bytes([47])
    bslash = bytes([92])
    dblstar = b"*" + b"*"
    need(data.isascii() and cr not in data and data.endswith(lf), "encoding")
    need(slash not in data and bslash not in data and dblstar not in data, "syntax-chars")
    need(max(map(len, data.splitlines())) <= 115, "columns")
    allowed = (int, str, bytes, bool, type(None))
    banned_attr = "bit_" + "count"
    for n in ast.walk(ast.parse(data)):
        need(not isinstance(n, ast.Assert), "no-bare-stmt")
        need(not isinstance(n, ast.Div), "true-division")
        need(not isinstance(n, ast.Pow), "power-op")
        if isinstance(n, ast.Constant):
            need(type(n.value) in allowed, "const-type")
        if isinstance(n, ast.Attribute):
            need(n.attr != banned_attr, "banned-attr")


def invoke(path, opt):
    cmd = [sys.executable, "-B", "-S"] + (["-O"] if opt else []) + [str(path), "--core"]
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)


MUTANTS = (
    ("orthogonal", "[0, 0, 0, -1]", "[0, 0, 0, 1]"),
    ("orthogonal", "[0, -1, 0, 0]]", "[0, 1, 0, 0]]"),
    ("occupancy", "scale(5, eta), f", "scale(4, eta), f"),
    ("occupancy", "scale(5, eta), e", "scale(6, eta), e"),
    ("occupancy", "scale(4, h), scale(-1, det_low)", "scale(3, h), scale(-1, det_low)"),
    ("hadamard", "(0, 1, 1, 2)", "(0, 1, 2, 2)"),
    ("hadamard", "1 - sum(path) - 4", "1 - sum(path) - 3"),
    ("thick", "scale(4, h), scale(proj_phi_pow", "scale(5, h), scale(proj_phi_pow"),
    ("lp-dual", "F(3, 4), F(1, 4)", "F(2, 4), F(2, 4)"),
    ("grid", "for k in range(1, 4)]", "for k in range(1, 2)]"),
    ("j-above", "F(62, 75)", "F(61, 75)"),
    ("j-above", "F(75, 238)", "F(75, 239)"),
    ("j-above", "scale(other, (-2, 1))", "scale(other, (-1, 1))"),
    ("newpoint", "weight * F(67, 75)", "weight * F(66, 75)"),
    ("newpoint", "weight * F(68, 75)", "weight * F(69, 75)"),
    ("new-facet", "629 * x - 289 * y", "628 * x - 289 * y"),
    ("ratio", "F(5, 119) * area2", "F(6, 119) * area2"),
)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    core()
    if sys.argv[1:] == ["--core"]:
        print("CORE_OK")
        return
    need(not sys.argv[1:], "args")
    me = Path(__file__).resolve()
    raw = me.read_bytes()
    source_check(raw)
    sep = bytes([10]) + b"MUTANTS = ("
    head, found, tail = raw.partition(sep)
    need(bool(found), "mutation-split")
    lf = bytes([10])
    with tempfile.TemporaryDirectory() as tmp:
        p = Path(tmp).joinpath("mutant.py")
        for opt in (False, True):
            run = invoke(me, opt)
            need((run.returncode, run.stdout, run.stderr) == (0, b"CORE_OK" + lf, b""), "self-run")
        for tag, old, new in MUTANTS:
            a, b = old.encode("ascii"), new.encode("ascii")
            need(head.count(a) == 1, "owner:" + old)
            path_data = head.replace(a, b) + found + tail
            source_check(path_data)
            p.write_bytes(path_data)
            expected = b"ValueError: CHECK:" + tag.encode("ascii")
            for opt in (False, True):
                run = invoke(p, opt)
                need(
                    run.returncode != 0 and run.stdout == b"" and expected in run.stderr,
                    "survived:" + old,
                )
    print("THICK_OK eta^75 E^8 F^7 <= C delta^62")
    print("CAP_LP_OK continuous dual; w margin >= D:2")
    print("INNER_OK Q=(297:476,177:476) S=(583:952,991:2856) wedge_gain=5:119")
    print("MUTATIONS_OK %d physical sources x 2 modes" % len(MUTANTS))


if __name__ == "__main__":
    main()
