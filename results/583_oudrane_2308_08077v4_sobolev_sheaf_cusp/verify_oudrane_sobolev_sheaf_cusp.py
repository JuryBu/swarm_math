"""Exact, finite certificates for the estimates; the continuum statements are proved in the text."""
import ast
import math
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


def need(test, message):
    if not test:
        raise ValueError(message)


def radius(a):
    return a * F(1, 8)


def half_core(r):
    return r * F(1, 2)


def half_interval(r):
    return r * F(1, 4)


def low_scale(a):
    return 4 * a * a


def high_scale(r, m):
    return r * F(1, 8 * m)


def last_lo(h):
    return h * F(1, 2)


def last_hi(h):
    return h * F(3, 4)


def slice_measure(r, h):
    return r * h * F(1, 8)


def kernel_bound_sq(h):
    return 17 * h * h


def box_measure(r, h):
    return r * h ** 3 * F(1, 2)


def sample_exp(s):
    return 2 - 2 * s


def amp_exp(s):
    return s - 1


def power_gain(s):
    return 2 * s - 1


def step_exp(s):
    return -1 - 2 * s


def horn_exp(a, q, s):
    return 2 * a + q * (1 - 2 * s)


def cauchy_exp(a, q):
    return 2 * a - q


def morrey_exp(a, q, s):
    return a - q * (s - 1)


def fourier_exp(a, s):
    return 2 * s - 2 - 2 * a


def jth_weight(m, j):
    return (-1) ** (m - j) * math.comb(m, j)


def lacunary(k):
    return 8 ** k


def unit_cost(k):
    return F(1, 4 ** k)


def tail_bound(n):
    return F(2, 2 ** n)


def full_ratio(m):
    return 256 * m


def extra_halfline_energy(trace):
    return trace * trace


def vertical_increment_split(d):
    return (d, 1)


def monomial_sqdist(d):
    return 10 * d * d


def fourier_near_exp(m, s):
    return 2 * m - 1 - 2 * s


def count_bands(log_a):
    return max(0, log_a - 7)


def certificate():
    n = 0
    for k in (1, 2, 3):
        e = lacunary(k)
        need(e == 1 << (3 * k), "horizontal location")
        a = F(1, 1 << e)
        r = radius(a)
        need(8 * r == a and a - r > F(9, 16) * a, "disjoint horizontal projections")
        need(2 * half_core(r) == r and 4 * half_interval(r) == r, "inner square and x interval")
        need(4 * a ** 2 == low_scale(a), "first scale")
        need(unit_cost(k) * 2 ** (2 * k) == 1, "squared norm cost")
        step = low_scale(a)
        count = 0
        while step <= r * F(1, 8):
            count += 1
            squared = kernel_bound_sq(step)
            need(squared == step ** 2 + (4 * step) ** 2, "kernel rectangle diameter")
            mass = box_measure(r, step)
            need(mass == 2 * half_interval(r) * step ** 3, "kernel rectangle volume")
            need(mass ** 2 * 170 ** 2 >= r ** 2 * squared ** 3, "positive half-order packet")
            need(a + half_interval(r) + step < a + half_core(r), "sample x in plateau")
            need(2 * step <= half_core(r) and (a + half_interval(r)) ** 2 < step, "sample y in plateau")
            step *= 2
        need(count == count_bands(e), "disjoint dyadic logarithmic bands")
        for m in (1, 2, 3, 5, 8):
            cap = high_scale(r, m)
            need(8 * m * cap == r and cap * full_ratio(m) * a == low_scale(a), "step cap ratio")
            for h in (low_scale(a), cap):
                if h > cap:
                    continue
                left, right = last_lo(h), last_hi(h)
                need(2 * left == h and 4 * right == 3 * h, "finite difference sampling range")
                need(0 < left <= right < h and right - m * h > -r, "vertical geometry")
                if h >= low_scale(a):
                    need(left > (a + half_interval(r)) ** 2, "upper sample above horn")
                need(slice_measure(r, h) == 2 * half_interval(r) * (right - left), "slice volume")
                need(2 * slice_measure(r, h) * F(1, h) == r * F(1, 4), "positive normalized band")
            need(jth_weight(m, m) == 1 and sum(jth_weight(m, j) for j in range(m + 1)) == 0, "binomial")
            for j in range(m + 1):
                exact = math.factorial(m) * (-1) ** (m + j)
                need(jth_weight(m, j) * math.factorial(j) * math.factorial(m - j) == exact, "difference")
            n += 1
    for n0 in range(1, 9):
        for end in range(n0, n0 + 6):
            weights = [F(1, 2 ** j) for j in range(n0, end + 1)]
            mix = sum(w * v for i, w in enumerate(weights) for v in weights[:i])
            need(sum(w * w for w in weights) + 2 * mix == sum(weights) ** 2, "mixed terms")
            need(sum(weights) + F(1, 2 ** end) == tail_bound(n0), "infinite tail")
            n += 1
    for s in (F(1, 2), F(3, 5), F(7, 8), F(1), F(13, 8), F(2), F(7, 2), F(17)):
        m = int(s) + 1
        need(sample_exp(s) + 2 * (s - 1) == 0 and amp_exp(s) == -F(1, 2) * sample_exp(s), "rescaling")
        need(step_exp(s) + 1 == -2 * s and power_gain(s) + 1 == 2 * s, "step integral exponent")
        need(fourier_near_exp(m, s) == 2 * m + step_exp(s) and fourier_near_exp(m, s) > -1, "near zero")
        need(step_exp(s) < -1 and power_gain(s) >= 0, "far tail and critical inequality")
        n += 1
    for den in range(3, 16):
        for num in range(den // 2 + 1, den):
            s = F(num, den)
            if s <= F(1, 2):
                continue
            q = (2 * num) // (2 * num - den) + 1
            lo = s - F(1, 2)
            hi = (q * (2 * s - 1) - 1) * F(1, 2)
            a = (lo + hi) * F(1, 2)
            need(lo < a < hi and fourier_exp(a, s) < -1, "local monomial")
            independent = 2 * a + 3 * q - 2 * q * (1 + s)
            need(independent == horn_exp(a, q, s) and horn_exp(a, q, s) < -1, "Gagliardo scaling")
            n += 1
    for d in (F(1, 4), F(1, 256), F(1, 1024)):
        need(monomial_sqdist(d) == d ** 2 + (3 * d) ** 2, "monomial distance")
        p, v = vertical_increment_split(d)
        need(p * p * F(1, d) == p and v == 1 and p < v, "half-order upper estimate breakpoints")
        # The two non-logarithmic pieces have areas one, on integration against h^(-2).
        need(p * F(1, d) == 1 and F(1, v) == 1, "logarithmic correction")
        n += 1
    need(cauchy_exp(F(3, 4), 4) == F(-5, 2), "vertical slice at order one")
    need(fourier_exp(F(3, 4), 1) == F(-3, 2), "Fourier tail at order one")
    for s in (F(9, 8), F(5, 4), F(3, 2), F(13, 8), F(5, 3)):
        v = (s - F(1, 2)) * F(1, s - 1)
        q = int(v) + 1
        a = (s - F(1, 2) + q * (s - 1)) * F(1, 2)
        need(morrey_exp(a, q, s) == a + q - q * s < 0 and fourier_exp(a, s) < -1, "Morrey quotient")
        n += 1
    # At the golden ratio: alpha=3/2 q=4; 3>sqrt(5), 7<4sqrt(5).
    need(3 ** 2 > 5 and 7 ** 2 < 16 * 5, "golden endpoint")
    # On (0,1) the constant trace 1 has intrinsic H1 norm squared 1 but quotient norm squared 3.
    for b in (F(1), F(3, 2), F(-2, 3)):
        exterior = 2 * extra_halfline_energy(b)
        need(exterior + b ** 2 == 3 * b ** 2 > b ** 2, "quotient vs intrinsic norm")
    return n


MUT = (
    ("return a * F(1, 8)", "return a * F(1, 7)"),
    ("return r * F(1, 2)", "return r * F(1, 3)"),
    ("return r * F(1, 4)", "return r * F(1, 5)"),
    ("return 4 * a * a", "return 4 * a"),
    ("return r * F(1, 8 * m)", "return r * F(1, 4 * m)"),
    ("return h * F(1, 2)", "return h * F(1, 3)"),
    ("return h * F(3, 4)", "return h * F(2, 3)"),
    ("return r * h * F(1, 8)", "return r * h * F(1, 4)"),
    ("return 17 * h * h", "return 16 * h * h"),
    ("return r * h ** 3 * F(1, 2)", "return r * h ** 2 * F(1, 2)"),
    ("return 2 - 2 * s", "return 1 - 2 * s"),
    ("return s - 1", "return s"),
    ("return 2 * s - 1", "return 2 * s + 1"),
    ("return -1 - 2 * s", "return -2 * s"),
    ("return 2 * a + q * (1 - 2 * s)", "return 2 * a + q * (2 - 2 * s)"),
    ("return 2 * a - q", "return 2 * a + q"),
    ("return a - q * (s - 1)", "return a - (q - 1) * (s - 1)"),
    ("return 2 * s - 2 - 2 * a", "return 2 * s - 1 - 2 * a"),
    ("return (-1) ** (m - j) * math.comb(m, j)", "return math.comb(m, j)"),
    ("return 8 ** k", "return 4 ** k"),
    ("return F(1, 4 ** k)", "return F(1, 2 ** k)"),
    ("return F(2, 2 ** n)", "return F(1, 2 ** n)"),
    ("return 256 * m", "return 128 * m"),
    ("return trace * trace", "return 2 * trace * trace"),
    ("return (d, 1)", "return (d * d, 1)"),
    ("return 10 * d * d", "return 9 * d * d"),
    ("return 2 * m - 1 - 2 * s", "return m - 1 - 2 * s"),
    ("return max(0, log_a - 7)", "return max(0, log_a - 8)"),
)


def child_flags():
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    return flags


def run_one(path):
    mode = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    env = dict(os.environ, CUSP_EXPECT_MODE=repr(tuple(map(int, mode))))
    return subprocess.run([sys.executable] + child_flags() + [str(path), "--child"],
                          stdout=subprocess.PIPE, stderr=subprocess.PIPE, env=env, check=False)


def mutate():
    original = Path(__file__).read_bytes()
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("trial.py")
        path.write_bytes(original)
        baseline = run_one(path)
        need(baseline.returncode == 0 and baseline.stdout.startswith(b"PASS "), "child baseline")
        for old, new in MUT:
            before, after = [("    " + src + "\n").encode("ascii") for src in (old, new)]
            need(original.count(before) == 1 and before != after, "physical target")
            changed = original.replace(before, after, 1)
            need(sum(a != b for a, b in zip(original.splitlines(), changed.splitlines())) == 1, "one line")
            path.write_bytes(changed)
            result = run_one(path)
            need(result.returncode == 3 and result.stderr.startswith(b"FAIL certificate: "), "live mutant: " + old)
    print("MUTATIONS killed=%d count=%d baseline=pass" % (len(MUT), len(MUT)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    need(sys.version_info >= (3, 9), "version")
    args = sys.argv[1:]
    if args == ["--child"]:
        actual = (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if repr(tuple(map(int, actual))) != os.environ.get("CUSP_EXPECT_MODE"):
            raise SystemExit(9)
    else:
        need(args in ([], ["--mutate"]), "mode")
    raw = Path(__file__).read_bytes()
    src = raw.decode("ascii")
    need(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "encoding")
    need(max(map(len, src.splitlines())) <= 115, "line width")
    tree = ast.parse(src)
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Div, ast.Assert)), "forbidden syntax")
        need(not (isinstance(node, ast.Constant) and type(node.value) is float), "float literal")
    if args == ["--mutate"]:
        mutate()
    else:
        try:
            total = certificate()
        except ValueError as err:
            print("FAIL certificate: " + str(err), file=sys.stderr)
            raise SystemExit(3)
        print("PASS parameter_families=%d golden=exact endpoint=dyadic quotient=3:1" % total)


if __name__ == "__main__":
    main()
