"""Exact finite checks; no numerical test is a proof of the analytic theorems."""
import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
import ast
from fractions import Fraction as F
from math import comb, factorial, isqrt
from pathlib import Path
from subprocess import run
from tempfile import TemporaryDirectory


class Failure(Exception):
    pass


def check(value, tag):
    if not value:
        raise Failure(tag)


def inv(x):
    return F(x.denominator, x.numerator)


def mdiff(j):
    return F(2 ** (2 * j + 3), (2 * j + 1) * (2 * j + 2))  # C01


def energy(k, t, second=False):
    result = F()
    for j in range(k + 1):
        a, b = 2 * j + 2, 2 * (k - j) + 2  # C02
        coeff = comb(k, j) * mdiff(j) * mdiff(k - j)
        if second:
            result += coeff * ((a - b) ** 2 - a - b)  # C03
        else:
            result += coeff * (1 + t) ** a * (1 - t) ** b  # C04
    return result


def abs_mom_interval(j, r):
    # Independent binomial integration of (x-y)^(2j) on [-r,r]^2.
    return sum(comb(2 * j, k) * 4 * r ** (2 * j + 2)
               * F(1, (k + 1) * (2 * j - k + 1))
               for k in range(0, 2 * j + 1, 2))


def hfire(u):
    return isqrt(24 * u * u + 25)  # C05


def hg(u):
    return 2 * u - u * u * F(1, 4)  # C06


def drift(u):
    return F(69, 200) * u  # C07


def off_pair(h0, h1, u, step):
    return (h0(u - step) + h1(u + step)) * F(1, 2)  # C08


def poly_integral(c, b, q, extra):
    # Integral exp(-v) v^extra (c+b*v)^q on the positive half-line.
    return sum(comb(q, j) * c ** (q - j) * b ** j * factorial(j + extra)
               for j in range(q + 1))


def plateau(c, b, q, m):
    # Divide all masses by exp(-m). Levels at depth v are [0,c+b*v].
    jj = poly_integral(c, b, q, 0)
    kk = q * poly_integral(c, b, q - 1, 0)  # C09
    mu0 = c ** q  # C10
    mu1 = b * kk  # C11
    nu = kk  # C12
    gg = -m * mu0 + (c * inv(b) - m) * mu1
    ee = (q + 1) * jj - (m * jj + poly_integral(c, b, q, 1))  # C13
    return jj, (mu0, mu1, nu), gg, ee


def clipped_dual(y, r):
    # phi(x)=x^2/2 on [-r,r], optimized independently by a clamped point.
    x = max(-r, min(r, y))  # C14
    return y * x - x * x * F(1, 2)  # C15


def lifted(y, r):
    # Rational points only; y=3/4 gives a 3-4-5 unit direction.
    return r * y, r  # C16


def epi_test(z, s, endpoints):
    return max(z * x - s * cost for x, cost in endpoints)  # C17


def outer_interval(length, t):
    return max(F(), length + 2 * t)  # C18


def escaped(k):
    return [(-1, F(1, 2)), (1, F(1, 2)),
            (-k, F(1, 2 * k)), (k, F(1, 2 * k))]  # C19


def stats(atoms, cutoff):
    return (sum(w for _, w in atoms), sum(y * w for y, w in atoms),
            sum(abs(y) * w for y, w in atoms),  # C20
            sum(abs(y) * w for y, w in atoms if abs(y) > cutoff))  # C21


def scaled_layer_prefactor(a, d):
    # Exponential factor uses height-change v=a*u in the manuscript.
    return a ** (d + 1), a  # C22


def height_ratio(a, d, j):
    p, rate = scaled_layer_prefactor(a, d)
    return p * inv(rate ** (j + 1))  # C23


def run_checks():
    check([mdiff(i) for i in range(3)] == [4, F(8, 3), F(64, 15)], "mom")
    for k in range(5):
        for t in [F(), F(1, 2), F(-1, 3)]:
            direct = sum(comb(k, j) * abs_mom_interval(j, 1 + t)
                         * abs_mom_interval(k - j, 1 - t) for j in range(k + 1))
            check(energy(k, t) == direct, "energy")
        v = energy(k, 0, True) * inv(energy(k, 0))
        check(v == [-4, -2, F(56, 17), F(306, 29), F(3436, 187)][k], "curv")
    check(energy(2, F(1, 2)) * inv(energy(2, 0)) == F(4833, 4352) > 1, "rect")
    hh = [hfire(j) for j in range(3)]
    check(hh == [5, 7, 11] and 2 * hh[1] < hh[0] + hh[2], "firey")
    # Smooth nonconstant shift; levels are nested on this local test interval.
    one, e = F(1), F(1, 10)
    h1 = lambda u: hg(u) + drift(u)
    diff = off_pair(hg, h1, one, e) - off_pair(hg, h1, one, F())
    check(diff == F(59, 4000) > 0, "slide")
    # Two unequal slopes, depth zero on one body and two on the other.
    incl = off_pair(lambda u: u, lambda u: F(3, 2) * u, one, one)
    eqht = off_pair(lambda u: u, lambda u: F(3, 2) * u, one, F())
    check(incl == F(3, 2) > eqht == F(5, 4), "tent")
    for c, b, m in [(F(2), F(3), -1), (F(3, 2), F(2, 3), 3)]:
        for q in range(1, 8):
            jj, (w0, w1, nu), gg, ee = plateau(c, b, q, m)
            check(w0 + w1 == jj, "plateau")
            check(w1 * inv(b) - nu == 0, "center")
            check(gg == ee, "entropy")
    for y in [F(-9, 2), F(-1), F(1, 3), F(17, 3)]:
        old = F()
        for r in [F(), F(1), F(2), F(4), F(8)]:
            current = clipped_dual(y, r)
            gap = max(F(), abs(y) - r)
            check(old <= current and current + gap ** 2 * F(1, 2) == y ** 2 * F(1, 2),
                  "trunc")
            old = current
    z, s = lifted(F(3, 4), F(4, 5))
    check((z, s) == (F(3, 5), F(4, 5)) and z * z + s * s == 1, "lift")
    ends = [(F(-2), F(7)), (F(4), F(1))]
    check(epi_test(z, s, ends) == s * 2 and epi_test(1, 0, ends) == 4, "support")
    for width in [F(1, 2), F(2), F(5)]:
        for t in [F(-2), F(-1, 4), F(), F(1, 2)]:
            lo, hi = -width * F(1, 2) - t, width * F(1, 2) + t
            check(outer_interval(width, t) == max(0, hi - lo), "parallel")
    for k in [2, 7, 13, 127]:
        mass, mean, moment, tail = stats(escaped(k), k - 1)
        check((mass, mean) == (1 + F(1, k), 0), "weak")
        check(moment == 2 and tail == 1, "tail")
    check(stats(escaped(7), 7)[3] == 0, "tail")
    for a in [F(1, 2), F(2, 3), F(3, 4)]:
        for d in [1, 2, 5]:
            for j in range(d + 1):
                check(height_ratio(a, d, j) == a ** (d - j), "height")


# Each mutation changes executable arithmetic on a uniquely tagged physical line.
# A killed mutant must report the intended mathematical failure, not a crash.
MUTATIONS = [
    ("C01", "+ 3", "+ 2", "mom"),
    ("C02", "2 * j + 2", "2 * j + 1", "energy"),
    ("C03", "- a - b", "+ a - b", "curv"),
    ("C04", "(1 - t)", "(1 + t)", "energy"),
    ("C05", "24 * u", "23 * u", "firey"),
    ("C06", "F(1, 4)", "F(1, 2)", "slide"),
    ("C07", "69, 200", "0, 200", "slide"),
    ("C08", "u - step", "u + step", "slide"),
    ("C09", "q * poly", "(q + 1) * poly", "plateau"),
    ("C10", "c ** q", "0", "plateau"),
    ("C11", "b * kk", "kk", "plateau"),
    ("C12", "= kk", "= 0", "center"),
    ("C13", "(q + 1)", "(q + 0)", "entropy"),
    ("C14", "min(r, y)", "max(r, y)", "trunc"),
    ("C15", "y * x -", "y * x +", "trunc"),
    ("C16", "r * y", "y", "lift"),
    ("C17", "- s * cost", "+ s * cost", "support"),
    ("C18", "2 * t", "t", "parallel"),
    ("C19", "(k, F(1,", "(k, F(2,", "weak"),
    ("C20", "abs(y) * w", "y * w", "tail"),
    ("C21", "> cutoff", ">= cutoff", "tail"),
    ("C22", "** (d + 1)", "** d", "height"),
    ("C22", ", a  #", ", inv(a)  #", "height"),
    ("C23", "j + 1", "j", "height"),
]


def audit(src):
    check(b"\r" not in src and src.endswith(b"\n") and src.isascii(), "format")
    for node in ast.walk(ast.parse(src)):
        check(not isinstance(node, (ast.Div, ast.Assert)), "forbidden")
        if isinstance(node, ast.Constant):
            check(not isinstance(node.value, (complex, float)), "literal")


def mutations(src):
    lines = src.decode("ascii").splitlines(True)
    with TemporaryDirectory() as td:
        def execute(code, name, expected_rc, expected_text):
            path = Path(td).joinpath(name)
            path.write_bytes(code.encode("ascii"))
            same = []
            for args in [[], ["-O"]]:
                child = run([sys.executable, "-B", "-S"] + args + [str(path)],
                            capture_output=True, check=False)
                result = child.returncode, child.stdout, child.stderr
                check(result == (expected_rc, expected_text.encode("ascii"), b""), "child-" + name)
                same.append(result)
            check(same[0] == same[1], "different")
        execute("".join(lines), "control.py", 0, "PASS exact witnesses\n")
        for i, (tag, old, new, failure) in enumerate(MUTATIONS):
            target = [j for j, ln in enumerate(lines) if ln.rstrip().endswith("# " + tag)]
            check(len(target) == 1, "target")
            j = target[0]
            check(lines[j].count(old) == 1, "single")
            mutant = lines.copy()
            mutant[j] = lines[j].replace(old, new, 1)
            execute("".join(mutant), "mut_%02d.py" % i, 1, "FAIL " + failure + "\n")
    print("PASS %d physical mutants; %d rejected mode-runs; paired bytes equal"
          % (len(MUTATIONS), 2 * len(MUTATIONS)))


def main():
    src = Path(__file__).read_bytes()
    audit(src)
    run_checks()
    if sys.argv[1:] == ["--mutate"]:
        mutations(src)
    elif not sys.argv[1:]:
        print("PASS exact witnesses")
    else:
        raise Failure("arguments")


if __name__ == "__main__":
    try:
        main()
    except Failure as exc:
        print("FAIL " + str(exc))
        sys.exit(1)
