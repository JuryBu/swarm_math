"""Independent exact verifier for 4-color rainbow P_5 120-type QP, 15-var template, and strict local max."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def q2_add(a, b):
    return (a[0] + b[0], a[1] + b[1])


def q2_mul(a, b):
    return (a[0] * b[0] + 2 * a[1] * b[1], a[0] * b[1] + a[1] * b[0])


def q2_sgn(a):
    x, y = a
    if x * y >= 0:
        return (x + y > 0) - (x + y < 0)
    v = (x * x - 2 * y * y) * x
    return (v > 0) - (v < 0)


def check_core():
    pairs = tuple(itertools.combinations(range(4), 2))
    states = [
        set(q) for q in itertools.combinations(pairs, 3)
        if all(set(x) & set(y) for x, y in itertools.combinations(q, 2))
    ]
    require(len(states) == 8, "eight_states")
    csets = [{i for i in range(4) if mask & (1 << i)} for mask in range(1, 16)]
    types = [(m, cs) for m in states for cs in csets]
    require(len(types) == 120, "120_types")

    x_st = {p for p in pairs if 3 in p}
    y_st = set(pairs) - x_st
    active = [(x_st, {j, 3}) for j in range(3)] + [(y_st, {0, 1, 2})]

    def compat(t, u, col):
        m, c = t
        h, d = u
        if col not in (c & d):
            return False
        return (
            all(tuple(sorted((col, j))) in m for j in d - {col})
            and all(tuple(sorted((col, j))) in h for j in c - {col})
        )

    # Exact Q(sqrt(2)) active masses a = 3 - 2*sqrt(2), b = -8 + 6*sqrt(2)
    a = (3, -2)
    b = (-8, 6)
    require(q2_add(q2_mul((3, 0), a), b) == (1, 0), "mass_sum_1")
    val_star = q2_mul((9, 0), q2_mul(a, a))
    require(val_star == (153, -108) and q2_add(q2_mul(a, a), q2_mul(b, b)) == val_star, "equal_dens")

    # Check all 120 half-gradients with scaled multipliers (3, 3, 3, 6*sqrt(2) - 1)
    weights = [a, a, a, b]
    mults = [(3, 0), (3, 0), (3, 0), (-1, 6)]
    gap = q2_mul((-3, 0), a)
    eq_hits = 0
    for v_t in types:
        slack = q2_mul((-9, 0), b)
        for col in range(4):
            for u_t, w in zip(active, weights):
                if compat(v_t, u_t, col):
                    slack = q2_add(slack, q2_mul(w, mults[col]))
        if v_t in active:
            require(slack == (0, 0), "active_zero")
        else:
            require(q2_sgn(q2_add(slack, q2_mul((-1, 0), gap))) <= 0, "inactive_gap")
            if slack == gap:
                eq_hits += 1
    require(eq_hits > 0, "gap_attained")

    # Pure color-4 block (Y_4, {3}) is self-compatible on color 3 (refutes naive d_4 <= x^2)
    require(compat((y_st, {3}), (y_st, {3}), 3), "pure_c4_counterexample")

    # Exact 15-variable two-state saturation formulas cross-checked against direct 15x15 compatibility
    narrow = [(x_st, {3}), (x_st, {0, 1, 2}), (y_st, {0, 1, 2})]
    for c in range(3):
        narrow.extend([(x_st, {3, c}), (x_st, {c}), (y_st, {3, c}), (y_st, {c})])
    test_vecs = [[1 + i * i for i in range(15)]] + [[int(i == j) for i in range(15)] for j in range(15)]
    for ms in test_vecs:
        p_m, h_m, v_m = ms[:3]
        aa, ll, mm, uu = (ms[3 + j::4] for j in range(4))
        d4 = pow(p_m + sum(aa), 2) + 2 * p_m * sum(mm)
        d_sm = [
            pow(v_m + uu[c], 2) + pow(aa[c] + ll[c], 2) + 2 * (h_m + ll[c]) * (uu[c] + mm[c])
            for c in range(3)
        ]
        for col in range(4):
            direct = sum(
                w1 * w2 for t1, w1 in zip(narrow, ms) for t2, w2 in zip(narrow, ms) if compat(t1, t2, col)
            )
            require(direct == (d_sm + [d4])[col], "template_15")
    return len(types), eq_hits, val_star


MUTANTS = [
    ("if col not in (c & d):", "if col not in (c | d):"),
    ("mults = [(3, 0), (3, 0), (3, 0), (-1, 6)]", "mults = [(3, 0), (3, 0), (3, 0), (0, 6)]"),
    ("pow(p_m + sum(aa), 2) + 2 * p_m * sum(mm)", "pow(p_m + sum(aa), 2)"),
    ("val_star == (153, -108)", "val_star == (152, -108)"),
    ("q2_mul((-3, 0), a)", "q2_mul((-2, 0), a)"),
    ("a[0] * b[0] + 2 * a[1] * b[1]", "a[0] * b[0] + 3 * a[1] * b[1]"),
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
    print("Rainbow P5 120-type exact template and strict local max OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
