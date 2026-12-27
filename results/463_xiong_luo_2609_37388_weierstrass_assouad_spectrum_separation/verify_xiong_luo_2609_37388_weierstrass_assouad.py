"""Finite exact checks of the scale, covering, and sublevel arithmetic; not a proof of the theorems."""
import itertools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction as Q

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def rat(x, y):
    return Q(x, y)


def ceil(x):
    return -((-x.numerator) // x.denominator)


def floor(x):
    return x.numerator // x.denominator


def full_cells(left, right, step, shift):
    first = ceil(rat(left - shift, step))
    last = floor(rat(right - shift, step)) - 1
    return tuple(range(first, last + 1))


def window(amplitude, lip, span):
    c = rat(min(1, span), 16)
    return rat(c * amplitude, 1 + lip)


def width(outer, tail, slope):
    return rat(outer + 2 * tail, slope)


def budget(lo, hi, t):
    return (t - lo, hi - t)


def plateau_children(parent, child, h):
    return rat(h * child, 2 * parent)


def holder(a, theta):
    return rat(2 - a - theta, 1 - theta)


def spectrum():
    a = rat(1, 2)
    th = rat(1, 5)
    eta = rat(1, 100)
    factor = 4
    near_lo = 1 - eta
    near_hi = 1 + eta
    per = rat(1, factor)
    amp = rat(a, factor)
    older = rat(1 - a, factor ** 2)
    drift = per - older
    away_gain = eta * min(a, 1 - a)
    sub_gain = rat(th - near_hi * amp, 2)
    column_gain = 1 - near_hi * per
    margin = near_lo * drift - th
    many = near_lo * per - th
    tail = near_lo * a - th
    gain = min(away_gain, sub_gain, column_gain)
    strict = 1 + rat(1 - a - gain, 1 - th)
    threshold = rat(2 - a, factor)
    return (near_lo, near_hi, per, amp, older, drift, away_gain, sub_gain,
            column_gain, margin, many, tail, gain, strict, threshold)


def quarter(s):
    return rat(2 * s, 1 + s * s)


def geometrical():
    checked = 0
    for step, shift, i, size in itertools.product(range(1, 6), range(-3, 4), range(-5, 6), range(1, 14)):
        l, r = rat(i, 3), rat(i + size, 3)
        got = full_cells(l, r, Q(step), Q(shift))
        ref = tuple(k for k in range(-18, 19) if l <= shift + k * step and shift + (k + 1) * step <= r)
        if got != ref or len(got) < rat(r - l, step) - 2:
            return None
        checked += 1
    for n in range(3, 11):
        for lip in range(1, 15):
            amp, span = rat(1, n), rat(n - 2, 5)
            w = window(amp, Q(lip), span)
            if 16 * w * (1 + lip) != amp * min(1, span):
                return None
            if lip * w + rat(span * amp, 16) + w > rat(span * amp, 2):
                return None
            R, tail, slope = rat(1, n * n), rat(1, n * lip), Q(lip + 2)
            if width(R, tail, slope) * slope - R != 2 * tail:
                return None
            checked += 1
    return checked


def treecheck():
    checked = 0
    for parent, ratio, h, shift in itertools.product((2, 5), (32, 37, 51), (rat(1, 4), rat(1, 3)), range(7)):
        child = parent * ratio
        w = rat(h, parent)
        p = rat(shift, 17 * child)
        cubes = full_cells(Q(0), w, rat(1, child), p)
        product = plateau_children(parent, child, h)
        if product * 2 != ratio * h or len(cubes) < product:
            return None
        checked += 1
    # Distinct nested plateaus, arbitrary displacements, and a final grid not sharing either origin.
    for s, t in itertools.product(range(4), repeat=2):
        intervals = [(Q(0), rat(1, 3))]
        for base, sh, last in ((48, s, False), (2016, t, True)):
            new = []
            for l, r in intervals:
                step, p = rat(1, base), rat(sh, 7 * base)
                for k in full_cells(l, r, step, p):
                    start = p + k * step
                    new.append((start, start + (step if last else rat(step, 3))))
            intervals = new
        if len(intervals) < rat(2016, 36) or len(set(intervals)) != len(intervals):
            return None
        checked += 1
    return checked


def exponentcheck():
    expected = tuple(Q(x, y) for x, y in (
        (99, 100), (101, 100), (1, 4), (1, 8), (1, 32), (7, 32),
        (1, 200), (59, 1600), (299, 400), (53, 3200), (19, 400),
        (59, 200), (1, 200), (259, 160), (3, 8)))
    if spectrum() != expected or holder(rat(1, 2), rat(1, 5)) != rat(13, 8):
        return None
    count = 0
    for n in range(2, 7):
        lo, hi = 4 ** n, 4 ** (n + 1)
        for t in range(lo, hi + 1):
            d, e = budget(lo, hi, t)
            if lo + d != t or hi - e != t:
                return None
            if min(d, e) * 100 >= t:
                if rat(min(d, e), 2) < rat(t, 200):
                    return None
            else:
                center = lo if d <= e else hi
                # Upper and lower spectral bounds at the actual exponent, not the worst endpoint.
                if not 99 * t <= 100 * center <= 101 * t:
                    return None
                if 7 * center * 5 <= 32 * t or center * 5 <= 4 * t:
                    return None
                if 40 * (t * 8 - center * 5) < 16 * t:
                    return None
            count += 1
    return count


def inversecheck():
    # Rational parametrization y=2s/(1+s^2) on the first quadrant.
    # Its difference is >= (t-s)^2/2 on 0<=s<t<=1; angle is bi-Lipschitz in s.
    count = 0
    for i, j in itertools.combinations(range(65), 2):
        s, t = rat(i, 64), rat(j, 64)
        delta = quarter(t) - quarter(s)
        if delta * (1 + s * s) * (1 + t * t) != 2 * (t - s) * (1 - s * t):
            return None
        if 2 * delta < (t - s) ** 2:
            return None
        count += 1
    return count


def check():
    values = tuple(test() for test in (geometrical, treecheck, exponentcheck, inversecheck))
    if None in values:
        print("FAIL: exact mathematical invariant")
        return 19
    print("PASS: grids/windows=%d plateau=%d scale-exponents=%d inverse=%d" % values)
    return 0


# Each pair denotes a replacement in the implementation preceding this table, not in the reference answers.
CHANGES = (
    ("ceil(rat(left - shift, step))", "floor(rat(left - shift, step))"),
    ("rat(right - shift, step)", "rat(right + shift, step)"),
    ("step)) - 1", "step)) + 0"),
    ("range(first, last + 1)", "range(first + 1, last + 1)"),
    ("rat(min(1, span), 16)", "rat(min(1, span), 15)"),
    ("rat(c * amplitude, 1 + lip)", "rat(c * amplitude, 2 + lip)"),
    ("outer + 2 * tail", "outer + tail"),
    ("t - lo, hi - t", "t - lo, hi + t"),
    ("h * child, 2 * parent", "h * child, 3 * parent"),
    ("2 - a - theta", "2 - a + theta"),
    ("1 - theta)", "1 + theta)"),
    ("a = rat(1, 2)", "a = rat(1, 3)"),
    ("th = rat(1, 5)", "th = rat(1, 6)"),
    ("eta = rat(1, 100)", "eta = rat(1, 99)"),
    ("factor = 4", "factor = 5"),
    ("near_lo = 1 - eta", "near_lo = 1 + eta"),
    ("near_hi = 1 + eta", "near_hi = 1 - eta"),
    ("per = rat(1, factor)", "per = rat(2, factor)"),
    ("amp = rat(a, factor)", "amp = rat(a, factor + 1)"),
    ("factor ** 2)", "factor ** 3)"),
    ("drift = per - older", "drift = per + older"),
    ("eta * min(a, 1 - a)", "2 * eta * min(a, 1 - a)"),
    ("th - near_hi * amp, 2", "th - near_hi * amp, 3"),
    ("1 - near_hi * per", "1 - near_lo * per"),
    ("near_lo * drift - th", "near_hi * drift - th"),
    ("near_lo * per - th", "near_hi * per - th"),
    ("near_lo * a - th", "near_hi * a - th"),
    ("min(away_gain, sub_gain, column_gain)", "min(sub_gain, column_gain)"),
    ("1 - a - gain", "1 - a + gain"),
    ("rat(2 - a, factor)", "rat(2 + a, factor)"),
    ("rat(2 * s, 1 + s * s)", "rat(s, 1 + s * s)"),
)


def mutations():
    source = pathlib.Path(__file__).read_text(encoding="ascii")
    head, sep, tail = source.partition("# Each pair denotes")
    if not sep:
        return 25
    for index, (before, after) in enumerate(CHANGES):
        if head.count(before) != 1:
            print("Ambiguous replacement %d" % index)
            return 23
        with tempfile.TemporaryDirectory() as tmp:
            p = pathlib.Path(tmp, "candidate.py")
            p.write_bytes((head.replace(before, after, 1) + sep + tail).encode("ascii"))
            flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            out = subprocess.run([sys.executable] + flags + [str(p)], capture_output=True, cwd=tmp)
            if (out.returncode, out.stderr, out.stdout) != (19, b"", b"FAIL: exact mathematical invariant\n"):
                print("Unexpected outcome %d: status %d" % (index, out.returncode))
                return 24
    print("PASS: %d isolated source mutations rejected mathematically" % len(CHANGES))
    return 0


def main(args):
    if args not in ([], ["--mutations"]):
        return 2
    rc = check()
    return mutations() if args and not rc else rc


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
