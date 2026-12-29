"""Independent exact finite witnesses. Invoke with CPython 3.9, -B -S, optional -O and --mutate."""
import ast
from fractions import Fraction as F
from itertools import product
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Fault(Exception):
    pass


def check(value, label):
    if not value:
        raise Fault(label)


def ratio(x, y):
    return F(x, y)


def mult(z, w):
    a, b = z
    c, d = w
    return (a * c - b * d, a * d + b * c)  #@ phase-product


def bar(z):
    return (z[0], -z[1])  #@ phase-conjugate


def scale(v, z):
    return (v * z[0], v * z[1])  #@ dilation


def phase_test():
    u = [(F(3, 5), F(4, 5)), (0, -1), (-1, 0), (F(-5, 13), F(12, 13)), (1, 0)]
    phase = lambda j: u[j % len(u)]
    mod = lambda j: F(2 + j % 7, 5)
    d = {0: (1, 0)}
    for j in range(1, 7):
        d[j] = mult(d[j - 1], bar(phase(j)))  #@ gauge-right
    for j in range(0, -6, -1):
        d[j - 1] = mult(d[j], phase(j))  #@ gauge-left
    for j in range(-6, 6):
        a, b = d[j]
        check(a * a + b * b == 1, "phase")
        # Check Bw D = D Bv on a non-real probe without using mult for the right side.
        y = (F(7, 3), F(-11, 5))
        weight = scale(mod(j + 1), phase(j + 1))
        image = mult(weight, mult(d[j + 1], y))
        expected = (mod(j + 1) * (a * y[0] - b * y[1]), mod(j + 1) * (a * y[1] + b * y[0]))
        check(image == expected, "phase")


def prod(w, a, b):
    z = F(1)
    for i in range(a, b + 1):
        z *= w(i)
    return z


def masses(q, k, l, m):
    a = sum(q(j) for j in range(l, m + 1))  #@ right-bound
    b = sum(q(j) for j in range(k - 1, l))  #@ left-bound
    return a, b


def excursion(q, k, l, m):
    a, b = masses(q, k, l, m)
    u = min(a, b)  #@ bottleneck
    v = F(0)
    peak = None
    for j in range(m, k - 2, -1):
        e = ratio(u, a) if j >= l else -ratio(u, b)  #@ control
        v = v * ratio(q(j + 1), q(j)) + e  #@ transport
        check(abs(e) <= 1, "window")
        if j == l:
            peak = v
    check(v == 0 and peak == ratio(u, q(l)), "window")
    return peak


def corrected(w, k, l, m, t):
    # Normalize delta to one; compare the two REAL signed residuals against one.
    a = ratio(t, prod(w, l + 1, m))  #@ head-right
    a -= sum(ratio(1, prod(w, j + 1, m)) for j in range(l, m))  #@ terms-right
    b = t * prod(w, k, l)  #@ head-left
    b -= sum(prod(w, k, j) for j in range(k, l))  #@ terms-left
    return a, b


def printed(w, k, l, m, t):
    a = ratio(t, prod(w, l + 1, m))
    a -= sum(ratio(1, prod(w, m - i, m)) for i in range(m - l))
    b = t * prod(w, k, l)
    b -= sum(prod(w, k - i, k) for i in range(2 + k - l))  #@ old-index
    return abs(a), abs(b)  #@ old-modulus


def check_windows():
    # Independent dynamic reachable intervals going inward from either zero, ordinary coordinates.
    for weights in product((F(1, 2), F(1), F(3, 2)), repeat=3):
        w = lambda n: weights[n % 3]
        q = {0: F(1)}
        for j in range(1, 5):
            q[j] = q[j - 1] * w(j)
        for j in range(0, -4, -1):
            q[j - 1] = ratio(q[j], w(j))
        for k in range(-2, 2):
            for l in range(k, 3):
                for m in range(l, 4):
                    f = F(0)
                    for j in range(m, l - 1, -1):
                        f = w(j + 1) * f + 1
                    g = F(0)
                    for j in range(k, l + 1):
                        g = ratio(g + 1, w(j))
                    z = excursion(q.__getitem__, k, l, m)
                    check(z == min(f, g), "window")
                    for t in (z, z + F(1, 3), z * F(2, 3)):
                        a, b = corrected(w, k, l, m, t)
                        check((max(a, b) >= 1) == (t >= z), "window")
                        check(a == 1 + ratio(t - f, prod(w, l + 1, m)), "window")
                        check(b == 1 + (t - g) * prod(w, k, l), "window")


def examples():
    one = lambda j: F(1)
    minus = lambda j: F(-1)
    hev = lambda j: F(1, 2) if j >= 0 else F(1)
    q = lambda j: F(2) if j < 0 else F(2) ** (-j)
    for l in range(-4, 5):
        for k in range(l - 5, l + 1):
            for m in range(l, l + 6):
                # Exact printed component on unit weights: 2,1,0 summands by gap 0,1,>=2.
                a, b = printed(one, k, l, m, 3)
                check((a, b) == (abs(3 - (m - l)), 3 - max(0, 2 - (l - k))), "printed")
                check(max(printed(hev, k, l, m, 3)) >= 1, "printed")
                check(max(printed(minus, k, l, m, 3)) >= 1, "printed")
                check(min(map(abs, corrected(minus, k, l, m, 3))) >= 1, "printed")
    for n in (1, 2, 5, 11, 23):
        k, l, m = -2 * n, -n - 1, -2
        check(excursion(q, k, l, m) == n, "example-loop")
    check(corrected(one, -5, 0, 5, 3) == (-2, -2), "abs-local")
    check(corrected(one, -3, 0, 3, 3) == (0, 0), "abs-local")
    check(sum(q(j) for j in range(1, 17)) == 1 - F(1, 2**16), "cr-tail")
    # Both sides first-cross a positive rational budget, including immediate first term or equality.
    for t in (F(1, 4), F(1), F(3), F(17, 4)):
        for w in (one, lambda j: F(2) ** (1 if j % 2 == 0 else -1)):
            right = F(0)
            m = -1
            while right <= t:
                m += 1
                right += prod(w, 1, m)
            left = F(0)
            k = 1
            while left <= t:
                k -= 1
                left += ratio(1, prod(w, k, 0))
            a, b = corrected(w, k, 0, m, t)
            check(0 <= min(a, b) <= max(a, b) < 1, "first-cross")


def cross_space():
    q = lambda j: 1 + abs(j)
    x = lambda j: ratio(1, q(j))  #@ periodic-vector
    for d in (1, 2, 5, 7):
        for j in range(-18, 19):
            check(ratio(q(j + d), q(j)) * x(j + d) == x(j), "cross")
        for n in (4, 8, 16, 32):
            # Positive tail in *each* residue: shell n<=a<2n, j=a*d+r.
            for r0 in range(d):
                s = sum(x(d * a + r0) for a in range(n, 2 * n))
                check(s >= F(1, 2 * d), "cross")
            sq = sum(x(a)**2 for a in range(n, 2 * n))
            check(sq <= ratio(1, n) and x(n) <= ratio(1, n), "cross")
    for n in (4, 8, 16, 32):
        check(excursion(q, 1 - n, 0, n - 1) == n * (n + 1) // 2, "cross")
        check(ratio(q(n), q(2 * n)) > F(1, 2), "cross")
        slow = lambda j: F(1, (1 + abs(j))**2)
        check(sum(ratio(slow(j), slow(n)) for j in range(n, 2 * n + 1)) >= F(n + 1, 4), "slow")
        check(sum(slow(j) for j in range(n, 2 * n + 1)) < sum(slow(j) for j in range(0, n)), "slow")
    # Adjacent decreasing/increasing binary ramps have a valley of mass 1 between height 2**n peaks.
    for n in range(2, 9):
        ramp = lambda j: F(2) ** abs(j)
        a, b = masses(ramp, 1 - n, 0, n)
        check(min(a, b) == 2**(n + 1) - 2, "ramps")


def tail_sums(j, c):
    # Infinite profile 2**(-abs(j-c)), total mass 3.
    h = j - c
    l = F(2)**h if h <= 0 else 3 - F(2)**(1 - h)  #@ mass-cdf
    return l, 3 - l  #@ complementary


def matrix(q, inds, h, keep, on_input):
    def coefficient(j, k):
        accepted = keep(k) if on_input else keep(j)  #@ projector
        if k != j + h or not accepted:  #@ row-column
            return F(0)
        return ratio(q(k), q(j))  #@ entry
    return [[coefficient(j, k) for k in inds] for j in inds]


def opnorms(mat):
    ct = list(zip(*mat))
    n1 = max(sum(map(abs, row)) for row in ct)  #@ one-norm
    ni = max(sum(map(abs, row)) for row in mat)  #@ infinity-norm
    gram = [[sum(x * y for x, y in zip(c, d)) for c in ct] for d in ct]
    check(all(not gram[i][j] for i in range(len(ct)) for j in range(i)), "off-diagonal")
    n2sq = max(gram[i][i] for i in range(len(ct)))  #@ hilbert-norm
    return n1, n2sq, ni


def geometric():
    inds = list(range(-5, 6))
    for c in (-2, 0, 3):
        q = lambda j: F(2)**(-abs(j - c))
        for j in range(-9, 10):
            l, r = tail_sums(j, c)
            # Coincident cut sites are not assumed; the infinite endpoints are included exactly.
            left = sum(q(i) for i in range(-10, j)) + q(-10)
            right = sum(q(i) for i in range(j, 11)) + q(10)
            check((l, r) == (left, right) and (l <= r) == (j <= c), "mass")
            check(min(l, r) <= 2 * q(j), "mass")
            for h in range(6):
                dst = j - h if j <= c else j + h
                check(ratio(q(dst), q(j)) == F(1, 2)**h, "mass")
                check(q(dst) <= 4 * F(3, 4)**h * q(j), "mass")
        for inward in (False, True):
            z = (lambda j: ratio(1, q(j))) if inward else q
            for leftward in (False, True):
                side = (lambda j: j <= c) if leftward else (lambda j: j > c)
                for lag in (0, 1, 2, 3):
                    h = lag if leftward == inward else -lag
                    mat = matrix(z, inds, h, side, inward)
                    # Independent application: push each unit vector one step at a time.
                    top = F(0)
                    for col, k in enumerate(inds):
                        if inward and not side(k):
                            amp = F(0)
                        else:
                            amp = F(1)
                        site = k
                        for step in range(abs(h)):
                            other = site - 1 if h > 0 else site + 1
                            amp *= ratio(z(site), z(other))
                            site = other
                        if not inward and not side(site):
                            amp = F(0)
                        reference = [amp if j == site else 0 for j in inds]
                        check([row[col] for row in mat] == reference, "matrix")
                        top = max(top, *map(abs, reference))
                    check(opnorms(mat) == (top, top * top, top), "matrix")
                    check(top <= F(1, 2)**lag, "matrix")
    # Nonmonotone bounded perturbations obey the general estimate, not exact coefficient equality.
    for s in (-1, 1):
        q = lambda j: F(2)**(s * abs(j)) * (3 if j % 3 == 0 else 1)
        for j in range(-7, 8):
            for h in range(6):
                other = j - h if j <= 0 else j + h
                a = ratio(q(other), q(j)) if s < 0 else ratio(q(j), q(other))
                check(a <= 3 * F(1, 2)**h, "perturbed")
    for slope in (-1, 1):
        q = lambda j: F(2)**(slope * j)
        for j in inds:
            for h in range(5):
                check(ratio(q(j - slope * h), q(j)) == F(1, 2)**h, "one-side")


def reflection():
    w = lambda j: F(3 * j + 31, 17)
    v = lambda j: w(-j)  #@ reflected-weight
    y = lambda j: F(j * j - 7 * j + 3, 5)
    for j in range(-5, 6):
        rf = w(-j - 1) * y(-j - 1)  #@ forward-action
        br = v(j + 1) * y(-j - 1)
        check(rf == br, "reflection")


def green():
    # Finite time forcing with support {-2,-1,0,1,2}; compare exact difference to input.
    q = lambda j: F(2)**abs(j)
    e = lambda t, j: F((j + 2) * (t * t + j - 1), 7) if abs(t) <= 2 and abs(j) <= 3 else F(0)
    def u(t, j):
        past = F(0)
        future = F(0)
        for i in range(12):
            if j + i <= 0:  #@ green-old
                past += ratio(q(j + i), q(j)) * e(t - i, j + i)
            if i and j - i > 0:  #@ green-new
                future += ratio(q(j - i), q(j)) * e(t + i, j - i)
        return past - future  #@ green-sign
    for j in range(-4, 5):
        for t in range(-4, 5):
            check(u(t, j) - ratio(q(j + 1), q(j)) * u(t - 1, j + 1) == e(t, j), "green")



def telescope():
    # Check both finite identities, including their boundary terms, on overlapping spatial packets.
    q = lambda j: F(2)**(-abs(j))
    def x(t, j):
        return F((t % 3 - 1) * (j + 5) + (t % 5 - 2) * j, 11) if abs(j) <= 5 else F(0)
    def e(t, j):
        return x(t, j) - ratio(q(j + 1), q(j)) * x(t - 1, j + 1)
    for j in range(-6, 7):
        for t in range(-4, 5):
            for h in (0, 1, 3, 5):
                if j > 0:
                    trace = ratio(q(j + h), q(j)) * x(t - h, j + h)  #@ past-boundary
                    for i in range(h):
                        trace += ratio(q(j + i), q(j)) * e(t - i, j + i)  #@ past-error
                else:
                    trace = ratio(q(j - h), q(j)) * x(t + h, j - h)  #@ future-boundary
                    for i in range(1, h + 1):
                        trace -= ratio(q(j - i), q(j)) * e(t + i, j - i)  #@ future-error
                check(trace == x(t, j), "telescoping")
    # Symmetry about -1/2 produces an exact tie at 0, not a site-by-site directional choice.
    twin = lambda j: F(2)**(-min(abs(j), abs(j + 1)))
    for j in range(-5, 6):
        l = sum(twin(i) for i in range(-6, j)) + twin(-6)
        r = sum(twin(i) for i in range(j, 7)) + twin(6)
        check(l + r == 4 and (l == r) == (j == 0) and (l <= r) == (j <= 0), "tie")


def run():
    phase_test()
    examples()
    cross_space()
    geometric()
    reflection()
    green()
    telescope()
    check_windows()


CHANGES = {
    "past-boundary": ("x(t - h", "x(t + h", "telescoping"),
    "future-boundary": ("x(t + h", "x(t - h", "telescoping"),
    "past-error": ("e(t - i", "e(t + i", "telescoping"),
    "future-error": ("trace -=", "trace +=", "telescoping"),
    "phase-product": ("a * c - b * d", "a * c + b * d", "phase"),
    "phase-conjugate": ("-z[1]", "z[1]", "phase"),
    "dilation": ("v * z[0]", "z[0]", "phase"),
    "gauge-right": ("bar(phase(j))", "phase(j)", "phase"),
    "gauge-left": ("phase(j))", "bar(phase(j)))", "phase"),
    "right-bound": ("range(l, m + 1)", "range(l, m + 2)", "window"),
    "left-bound": ("range(k - 1, l)", "range(k - 1, l + 1)", "window"),
    "bottleneck": ("min(a, b)", "max(a, b)", "window"),
    "control": ("-ratio(u, b)", "ratio(u, b)", "window"),
    "transport": ("q(j + 1), q(j)", "q(j), q(j + 1)", "window"),
    "head-right": ("l + 1, m", "l, m", "first-cross"),
    "terms-right": ("range(l, m)", "range(l + 1, m)", "abs-local"),
    "head-left": ("k, l)", "k + 1, l)", "first-cross"),
    "terms-left": ("range(k, l)", "range(k + 1, l)", "abs-local"),
    "old-index": ("2 + k - l", "1 + k - l", "printed"),
    "old-modulus": ("abs(a), abs(b)", "a, b", "printed"),
    "periodic-vector": ("ratio(1, q(j))", "ratio(1, q(j) + 1)", "cross"),
    "mass-cdf": ("1 - h", "-h", "mass"),
    "complementary": ("3 - l", "2 - l", "mass"),
    "projector": ("if on_input", "if not on_input", "matrix"),
    "row-column": ("j + h", "j - h", "matrix"),
    "entry": ("q(k), q(j)", "q(j), q(k)", "matrix"),
    "one-norm": ("max(", "min(", "matrix"),
    "infinity-norm": ("max(", "min(", "matrix"),
    "hilbert-norm": ("max(", "min(", "matrix"),
    "reflected-weight": ("w(-j)", "w(j)", "reflection"),
    "forward-action": ("w(-j - 1)", "w(-j)", "reflection"),
    "green-old": ("<= 0", "< 0", "green"),
    "green-new": ("> 0", ">= 0", "green"),
    "green-sign": ("past - future", "past + future", "green"),
}


def flags():
    return "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mutate():
    original = Path(__file__).read_bytes()
    lines = original.decode("ascii").splitlines(keepends=True)
    args = [sys.executable, "-B", "-S"] + ["-O"] * sys.flags.optimize
    with TemporaryDirectory() as tmp:
        for name, (old, new, reason) in CHANGES.items():
            marks = [i for i, s in enumerate(lines) if s.rstrip().endswith("  #@ " + name)]
            check(len(marks) == 1, "bad mutation address " + name)
            i = marks[0]
            check(lines[i].count(old) == 1, "bad target " + name)
            trial = lines[:]
            trial[i] = trial[i].replace(old, new, 1)
            check(sum(a != b for a, b in zip(lines, trial)) == 1, "change count")
            root = Path(tmp, name)
            root.mkdir()
            script = root.joinpath("trial.py")
            script.write_bytes("".join(trial).encode("ascii"))
            child = subprocess.run(args + [str(script), "--child"], capture_output=True, cwd=str(root), timeout=90)
            receipt = ("MATH " + flags() + " " + reason + "\n").encode("ascii")
            check(child.returncode == 17 and child.stdout == receipt and not child.stderr,
                  "%s got %s %r %r" % (name, child.returncode, child.stdout, child.stderr))


def main():
    if flags() not in ("1,1,0", "1,1,1"):
        raise SystemExit("use -B -S and optional -O")
    if sys.argv[1:] == ["--child"]:
        try:
            run()
        except Fault as exc:
            print("MATH " + flags() + " " + str(exc))
            return 17
        return 0
    source = Path(__file__).read_bytes()
    check(all(b < 128 for b in source) and b"\r" not in source and source.endswith(b"\n"), "format")
    check(max(map(len, source.splitlines())) <= 115, "width")
    tree = ast.parse(source)
    check(not any(isinstance(n, (ast.Assert, ast.Div)) for n in ast.walk(tree)), "syntax gates")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "literal")
    check(sys.argv[1:] in ([], ["--mutate"]), "arguments")
    run()
    if sys.argv[1:]:
        mutate()
    print("PASS: exact shift audit; mutation catalogue = %d" % len(CHANGES))
    return 0


if __name__ == "__main__":
    sys.exit(main())
