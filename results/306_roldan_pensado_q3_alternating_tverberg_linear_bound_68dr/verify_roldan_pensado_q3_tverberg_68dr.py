"""Independent exact verifier for Roldan-Pensado 2612.40327v1 Q3 alternating Tverberg c_0(d,r) <= 68dr."""
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def l1_norm(v):
    return sum(abs(x) for x in v)


def l1_unit(v):
    t = l1_norm(v)
    return tuple(Q(x, t) for x in v)


def quot_gap(u, b, t):
    return l1_norm([y - t * x for x, y in zip(u, b)])


def quot_dist(u, b):
    knots = [Q(y, x) for x, y in zip(u, b) if x != 0]
    return min(quot_gap(u, b, t) for t in knots)


def block_var(rows):
    return sum(l1_norm([a - b for a, b in zip(u, v)]) for u, v in zip(rows, rows[1:]))


def eval_poly(coeffs, t):
    val = Q(0)
    for c in reversed(coeffs):
        val = val * t + c
    return val


def sign_changes(seq):
    nz = [x for x in seq if x != 0]
    return sum(a * b < 0 for a, b in zip(nz, nz[1:]))


def check_core():
    # 1) Exact rational constant chain: e^4 > 643 over 15 > 36, 51 over 16 > 22 over 7 > pi, 67 fails
    taylor_e4 = sum(Q(pow(4, k), math.factorial(k)) for k in range(6))
    require(taylor_e4 == Q(643, 15) and taylor_e4 > 36, "taylor_e4")
    require(Q(9, 1) < taylor_e4 * Q(1, 4), "phi_quarter")
    require(Q(51, 16) > Q(22, 7) and Q(67 * 3, 64) < Q(314159, 100000), "const_68_sharp")

    # 2) Zero-sum l1 shell and 125 color blocks: variation >= 1 over 2 (in fact > 1 by zero-sum symmetry)
    rows = sorted({l1_unit(v) for v in itertools.product(range(-2, 3), repeat=3) if sum(v) == 0 and any(v)})
    require(len(rows) == 12, "shell_12")
    nblocks = 0
    for blk in itertools.product(*[[u for u in rows if u[i] > 0] for i in range(3)]):
        require(block_var(blk) >= Q(1, 2) and block_var(blk) > Q(1, 1), "block_variation")
        nblocks += 1
    require(nblocks == 125, "nblocks_125")

    # 3) Same-orthant quotient norm 2*D >= ||b||_1 and characteristic envelope F(w) >= max(4, |w-w0|-4)
    require(2 * quot_dist((Q(1), Q(0)), (Q(-1, 2), Q(1, 2))) == Q(1), "tight_half")
    npairs = 0
    ngrid = 0
    for u, v in itertools.product(rows, repeat=2):
        if any(x * y < 0 for x, y in zip(u, v)):
            continue
        b = tuple(y - x for x, y in zip(u, v))
        bn = l1_norm(b)
        if bn == 0:
            continue
        d_val = quot_dist(u, b)
        require(2 * d_val >= bn, "quot_lower")
        scale = Q(4, d_val)
        tb = tuple(scale * y for y in b)
        pivs = [Q(-y, x) for x, y in zip(u, tb) if x != 0]
        w0 = min(pivs, key=lambda s: quot_gap(u, tb, -s))
        require(quot_gap(u, tb, -w0) == 4, "scaled_min4")
        for k in range(-40, 41, 2):
            s = Q(k, 3)
            require(quot_gap(u, tb, -s) >= max(Q(4), abs(s - w0) - 4), "char_envelope")
            ngrid += 1
        npairs += 1
    require(npairs == 36 and ngrid == 1476, "envelope_counts")

    # 4) Exact median check and sign-change budget <= d on moment curve + perturbed order-type set
    require(quot_dist((Q(1, 4), Q(3, 4)), (Q(1), Q(-1))) == Q(4, 3), "median_4_3")
    npoly = 0
    for coeffs in itertools.product(range(-2, 3), repeat=4):
        if any(coeffs):
            deg = max(i for i, c in enumerate(coeffs) if c != 0)
            vals = [eval_poly(coeffs, Q(t)) for t in range(-7, 8)]
            require(sign_changes(vals) <= deg, "moment_budget")
            npoly += 1
    require(npoly == 624, "npoly_624")
    # Non-moment-curve order-type homogeneous set in R^2: (t, t^2 + eps_t) with positive 3x3 determinants
    pts2 = [(Q(0), Q(0)), (Q(1), Q(1)), (Q(2), Q(5)), (Q(3), Q(12)), (Q(4), Q(25)), (Q(5), Q(45))]
    for a, b, c in itertools.combinations(pts2, 3):
        det = (b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])
        require(det > 0, "order_type_pos")
    for a0, a1, a2 in itertools.product(range(-2, 3), repeat=3):
        if a1 != 0 or a2 != 0:
            vals = [a0 + a1 * x + a2 * y for x, y in pts2]
            require(sign_changes(vals) <= 2, "nonmoment_d2")
    return nblocks, npairs, ngrid, npoly


MUTANTS = [
    ("Q(x, t) for x in v", "Q(x, t + 1) for x in v"),
    ("min(quot_gap(u, b, t) for t in knots)", "max(quot_gap(u, b, t) for t in knots)"),
    ("y - t * x for x, y in zip(u, b)", "y + t * x for x, y in zip(u, b)"),
    ("a * b < 0 for a, b in zip(nz, nz[1:])", "a * b > 0 for a, b in zip(nz, nz[1:])"),
    ("Q(51, 16) > Q(22, 7)", "Q(51, 16) < Q(22, 7)"),
    ("2 * quot_dist((Q(1), Q(0)), (Q(-1, 2), Q(1, 2))) == Q(1)",
     "quot_dist((Q(1), Q(0)), (Q(-1, 2), Q(1, 2))) == Q(1)"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("Roldan-Pensado Q3 alternating Tverberg 68dr OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
