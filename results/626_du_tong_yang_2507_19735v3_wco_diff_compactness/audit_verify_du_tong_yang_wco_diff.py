"""Finite exact cross-checks, not a proof of any infinite-dimensional implication."""
import ast
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as R
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Discrepancy(Exception):
    pass


def ck(value, tag):
    if not value:
        raise Discrepancy(tag)


class G(tuple):
    """Gaussian rationals."""

    def __new__(cls, r=0, i=0):
        if isinstance(r, G):
            return r
        return tuple.__new__(cls, (R(r), R(i)))

    def __add__(a, b):
        c, d = G(b)
        return G(a[0] + c, a[1] + d)

    __radd__ = __add__

    def __neg__(a):
        return G(-a[0], -a[1])

    def __sub__(a, b):
        return a + (-G(b))

    def __rsub__(a, b):
        return G(b) + (-a)

    def __mul__(a, b):
        c, d = G(b)
        return G(a[0] * c - a[1] * d, a[1] * c + a[0] * d)

    __rmul__ = __mul__

    def conj(a):
        return G(a[0], -a[1])

    def sq(a):
        return a[0] ** 2 + a[1] ** 2

    def inv(a):
        return a.conj() * R(1, a.sq())


def algebra():
    pairs = [(G(), G()), (G(R(3, 5)), G(R(3, 5))), (G(R(-2, 5), R(1, 7)), G(R(2, 3), R(1, 8)))]
    for z, (p, q), (u, v) in itertools.product(
            [G(), G(R(1, 3), R(-2, 7))], pairs, [(G(2, 3), G(-1, 4)), (G(0, 1), G(0, -1))]):
        a = 1 - z.conj() * p
        e = 1 - z.conj() * q
        b = 1 - z.sq()
        ai, ei = a.inv(), e.inv()
        # X divided by sqrt(b), Y,U,V divided by b^(3/2).
        x = u * ai - v * ei  # M01
        y = u * p * ai * ai - v * q * ei * ei  # M02
        j = y - q * ei * x  # M03
        k = y - p * ai * x  # M04
        ck(j * a * a * e == u * (p - q), "eliminate-u")
        ck(k * a * e * e == v * (p - q), "eliminate-v")
        diff = ai * x - z.conj() * j  # M05
        ck(diff * a * e == u - v, "phase elimination")
        pt = b ** 3 * (j.sq() + k.sq())  # M06
        rhs = (p - q).sq() * R(b ** 3, a.sq() * e.sq())
        ck(pt == rhs * (R(u.sq(), a.sq()) + R(v.sq(), e.sq())), "P-square")
        ck(b ** 2 <= 4 * min(a.sq(), e.sq()), "bounded multipliers")
    p = q = G(R(2, 3))
    u, v = G(0, 1), G(0, -1)
    x = u * (1 + p) - v * (1 + q)  # M07
    ck(x.sq() == R(100, 9) and (u - v).sq() == 4, "anti-phase at identical symbols")
    r = G(R(1, 2), R(-1, 3))
    ck((u * r - u * r).sq() == 0 and (u * r).sq() > 0, "equal weights require cancellation")
    for j in range(6):
        # Difference-operator decomposition on synthetic complex averages.
        i, k, h = G(j, -2), G(2, j + 1), G(1 - j, 3)
        split = u * (i - h) - v * (k - h) + (u - v) * h  # M08
        ck(split == u * i - v * k, "anchoring")
    for r in (R(0), R(1, 4), R(3, 4)):
        # Full norm of ell from exact partial sum plus shifted geometric moment tail.
        t = 7
        partial = sum((n + 1) ** 2 * r ** n for n in range(t))
        s0, s1, s2 = R(1, 1 - r), R(r, (1 - r) ** 2), R(r * (1 + r), (1 - r) ** 3)
        tail = r ** t * ((t + 1) ** 2 * s0 + 2 * (t + 1) * s1 + s2)  # M09
        ck((partial + tail) * (1 - r) ** 3 == 1 + r, "kernel derivative norm")
        ck((sum(r ** n for n in range(t)) + r ** t * s0) * (1 - r) == 1, "kernel norm")


def grids():
    for k in range(1, 13):
        m = 2 ** k
        offsets = [(u * m) % 3 for u in (0, 1, 2)]  # M10
        # Units of h/3, including wrap gap from last boundary to first.
        allb = sorted((3 * n + s) % (3 * m) for s in offsets for n in range(m))
        nexts = allb[1:] + [allb[0] + 3 * m]  # M11
        ck(all(y - x == 1 for x, y in zip(allb, nexts)), "all shifted edges")
        # Units of h/12: all starts modulo one period, both ends closed.
        for start in range(12):
            counts = [any(t % 12 == 4 * s for t in range(start, start + 4)) for s in offsets]
            ck(sum(counts) <= 1, "two usable grids including boundary ties")
    for h in [R(1, 2 ** j) for j in range(9)]:
        for depth in (h, R(15, 16) * h, R(1, 2) * h):
            q = 1 - depth
            for offset in (R(-1, 4), R(0), R(1, 4)):
                x = q + offset * depth  # M12
                ck(1 - abs(x) >= R(3, 8) * h and 1 - abs(x) <= R(5, 4) * h, "interior Whitney")
                for sign in (-1, 1):
                    y = x + sign * R(h, 16)  # M13
                    ck(R(5, 16) * h <= 1 - abs(y) <= R(21, 16) * h, "expanded Whitney")
        b = 1 - (1 - h) ** 2  # M14
        ck(b == h * (2 - h) and h <= b <= 2 * h, "root and fine b")
    dirs = [G(1), G(-1), G(0, 1), G(R(3, 5), R(4, 5)), G(R(24, 25), R(7, 25))]
    counts = [0, 0]
    for r, s in itertools.product([R(0), R(1, 2), R(31, 32), R(255, 256)], repeat=2):
        for a, e in itertools.product(dirs, repeat=2):
            p, q = a * r, e * s
            d2 = (p - q).sq()
            den = (1 - p.conj() * q).sq()  # M15
            ck(den - d2 == (1 - r ** 2) * (1 - s ** 2), "Schwarz identity")
            if 256 * d2 < den:
                counts[0] += 1
                ck(225 * d2 <= 4 * min((1 - r) ** 2, (1 - s) ** 2), "near from either endpoint")
            else:
                counts[1] += 1
                ck(max((1 - r) ** 2, (1 - s) ** 2) <= 256 * d2, "separated depths")
                ck((a - e).sq() <= 33 ** 2 * d2, "direction chord even at zero")
    ck(min(counts) > 0, "branches covered")
    # Aligned positive radii give rational d, rho, exact control on a genuinely close separated pair.
    for n in (4, 16, 128):
        h = R(1, 2 ** n)
        p, q = 1 - h, 1 - h * R(3, 2)
        d = abs(p - q)
        den = 1 - p * q
        ck(16 * d >= den and 4 * h <= 66 * d, "near boundary Euclidean-separated stress")
        q = 1 - h * R(31, 32)
        d = abs(p - q)
        ck(16 * d < 1 - p * q and 15 * d <= 2 * (1 - q), "genuinely distinct near pair")
        z = 1 - h
        a, e, b = 1 - z * p, 1 - z * q, 1 - z * z
        pv = R(b ** 3 * d ** 2, a ** 2 * e ** 4)  # M16
        ck(pv * a ** 2 * e ** 4 == b ** 3 * (p - q) ** 2, "v exponent")
        ck(pv * h ** 3 * 6 ** 6 >= d ** 2, "near scale")
        qq = R(b ** 3, a ** 2 * e ** 2)  # M17
        ck(qq * h * 6 ** 4 >= 1 and qq * (a * e) ** 2 == b ** 3, "Q window")


def fourier():
    # Explicit beta integrals with s=r^2, including constant and off-diagonal angular cancellation.
    for n in range(1, 34):
        moment = n ** 2 * (R(1, n) - R(1, n + 1))  # M18
        ck(moment == R(n, n + 1), "radial derivative moment")
        for j in range(8):
            h = R(1, 2 ** j)
            lo, hi = (1 - h) ** 2, (1 - R(h, 2)) ** 2
            shell = n * (hi ** n - lo ** n) - R(n ** 2, n + 1) * (hi ** (n + 1) - lo ** (n + 1))
            # Direct integration after expanding (1-s) via the binomial theorem in depth 1-s.
            from math import comb
            aa, bb = 1 - hi, 1 - lo
            check = sum((-1) ** k * comb(n - 1, k) * R(bb ** (k + 2) - aa ** (k + 2), k + 2)
                        for k in range(n))  # M19
            ck(shell == n ** 2 * check, "exact Whitney annulus integral")
    # Exact midpoint DFT energy via rational cyclotomic coefficients: X^m=-1, X=e^(pi i/m).
    # A sampled Fourier coefficient at the midpoint with index j contributes X^((2j+1)n).
    for m in (1, 2, 4, 8):
        for n0 in (1, 2, 4, 8, 16):
            ns = range(n0, 2 * n0)
            for mode in range(2):
                c = [((-1) ** n if mode else (n * n + 2 * n) % 7 - 3) for n in ns]
                if not any(c):
                    continue
                row = [0] * m
                for j in range(m):
                    for n, cn in zip(ns, c):
                        for t, ct in zip(ns, c):
                            e = (2 * j + 1) * (n - t)  # M20
                            row[e % m] += cn * ct * (-1 if (e // m) % 2 else 1)
                alias = [0] * m
                for n, cn in zip(ns, c):
                    alias[n % m] += cn * (-1 if (n // m) % 2 else 1)  # M21
                exact = sum(v * v for v in alias)  # M22
                ck(row == [m * exact] + [0] * (m - 1), "midpoint DFT Parseval inc. centering")
                ck(exact <= (1 + R(n0, m)) * sum(v * v for v in c), "residue counting")
    # Split the midpoint symbol at h=1/2 into rational + rational/pi coefficients (both complex).
    ii = [G(1), G(0, 1), G(-1), G(0, -1)]
    for j in range(2):
        for n in range(1, 20):
            phase = ii[((2 * j + 1) * n) % 4]
            ends = ii[(2 * (j + 1) * n) % 4] - ii[(2 * j * n) % 4]
            avg = ends * G(0, R(-1, n))  # M23
            sinc = R(2, n) * ii[n % 4][1]  # M24
            ck(avg == phase * sinc, "integral vs midpoint sinc symbol")
            value = phase * R(3, 4) ** n  # M25
            repeated = G(1)
            for _ in range(n):
                repeated = repeated * ii[(2 * j + 1) % 4] * R(3, 4)
            ck(value == repeated, "radial midpoint powers")


def ancestors(i):
    while i:
        yield i
        i //= 2


def mass(i):
    return R(1, 1 << (i.bit_length() - 1))


def tree():
    eta = R(1, 4)
    hist = [0] * 5
    samples = list(itertools.product((-1, 0, 2), repeat=4))
    samples += [(3, 5, 4, 4), (15, 17, 20, 12, 14, 16, 17, 17), tuple(range(-8, 8))]
    for data in samples:
        m = len(data)
        a = {m + k: R(v) for k, v in enumerate(data)}
        for i in range(m - 1, 0, -1):
            a[i] = R(a[2 * i] + a[2 * i + 1], 2)  # M26
        for i in a:
            ids = [l for l in range(m, 2 * m) if i in ancestors(l)]
            ck(a[i] == R(sum(data[l - m] for l in ids), len(ids)), "conditional mean")
        last, parent, jump = {1: 1}, {}, {}
        for i in range(2, 2 * m):
            above = last[i // 2]
            delta = a[i] - a[above]
            if abs(delta) > eta * abs(a[above]):  # M27
                last[i], parent[i], jump[i] = i, above, delta
            else:
                last[i] = above
        stops = set(jump) | {1}
        # Independent ancestor descent for every endpoint, explicitly testing strict equality at threshold.
        for i in a:
            h = 1
            for k in reversed(list(ancestors(i))[:-1]):
                if (a[k] - a[h]) ** 2 > eta ** 2 * a[h] ** 2:
                    h = k
            ck(h == last[i], "first passage, strict threshold")
        energy = sum(mass(i) * t ** 2 for i, t in jump.items())  # M28
        residual = sum(mass(i) * (a[i] - a[last[i]]) ** 2 for i in range(m, 2 * m))  # M29
        leaf_energy = R(sum(v ** 2 for v in data), m)
        ck(a[1] ** 2 + energy + residual == leaf_energy, "stopped orthogonal-energy equality")
        for i in a:
            for j in ancestors(i):
                chain = list(itertools.takewhile(lambda g: g != j, ancestors(i)))
                active = [g for g in chain if g in stops]
                if last[i] == last[j]:
                    ck(not active, "no jump on open chain")
                    if a[i] != a[j]:
                        hist[0] += 1
                    ck((1 - eta) * abs(a[i] - a[j]) <= 2 * eta * abs(a[i]), "same stop")
                else:
                    first, final = active[-1], active[0]  # M30
                    ck(last[j] == parent[first] and last[i] == final, "endpoints of charged chain")
                    ck(first in ancestors(i) and j in ancestors(final), "charge enclosure")
                    ck(eta * abs(a[j]) <= (1 + eta) * abs(jump[first]), "first-stop endpoint")
                    ck(eta * abs(a[i]) <= (1 + eta) ** 2 * abs(jump[final]), "last-stop endpoint")
                    hist[1 + int(first == final)] += 1
                    hist[3] += int(a[parent[first]] == 0)
                    hist[4] += int(j == 1)
    ck(min(hist) > 0, "all stop cases exercised")
    return hist


def windows():
    # Disjoint roots R_j of mass 2^-j; give each descendant at 1..j levels mass |I|/j.
    # At j increasing, local box ratios vanish but a whole S_Rj retains mass |Rj|.
    for j in range(2, 12):
        r = R(1, 2 ** j)
        box = [R(r, 2 ** k * j) for k in range(1, j + 1)]  # M31
        full = sum(2 ** k * w for k, w in enumerate(box, 1))  # M32
        ck(full == r, "complete window not little-o")
        ck(all(w * (2 ** k) == R(r, j) for k, w in enumerate(box, 1)), "per-box mass")
        # All ancestor crossings to the root see mass r (not just the endpoint box mass).
        starts = sum(2 ** k for k in range(1, j + 1))
        ck(starts == 2 ** (j + 1) - 2 and R(full, r) == 1, "truncated vs local")
    # Carleson preconstant 4 for a concrete finite array checked directly and on fine restrictions.
    v = [3, -2, 0, 4, -1, 0, 2, -3]
    m = len(v)
    weights = {i: mass(i) ** 2 for i in range(1, 2 * m)}
    for level in range(4):
        restrict = {i: w for i, w in weights.items() if i >= 2 ** level}
        c = max(sum(w for i, w in restrict.items() if k in ancestors(i)) * R(1, mass(k))
                for k in weights)
        form = R(0)
        for i, w in restrict.items():
            vs = [x for k, x in enumerate(v, m) if i in ancestors(k)]
            form += w * R(sum(vs), len(vs)) ** 2  # M33
        ck(form <= 4 * c * R(sum(x * x for x in v), m), "Carleson embedding")
        leaf = sum(w for i, w in restrict.items() if i == 1) * R(sum(v), m) ** 2
        for i in restrict:
            if i != 1:
                avg = sum(x * R(mass(k), mass(i)) for k, x in enumerate(v, m) if i in ancestors(k))
                leaf += restrict[i] * avg ** 2
        ck(leaf == form, "weighted average energies")


# Source-level fault operators, one unique code token replacement per marked line.
edits = [
    (" - v", " + v"), ("p * ai * ai", "q * ai * ai"), ("q * ei", "p * ei"),
    ("p * ai", "q * ai"), (" - z.conj()", " + z.conj()"), ("b ** 3", "b ** 2"),
    (" - v *", " + v *"), ("(u - v) * h", "(u + v) * h"), ("t + 1", "t + 2"),
    ("(0, 1, 2)", "(0, 1, 3)"), ("3 * m", "2 * m"), ("offset * depth", "2 * offset * depth"),
    ("R(h, 16)", "R(h, 4)"), ("** 2", "** 3"), ("p.conj()", "p"), ("e ** 4", "e ** 2"),
    ("b ** 3", "b ** 2"), ("n ** 2", "n"), ("range(n)", "range(n - 1)"),
    ("(2 * j + 1)", "(2 * j)"), ("(n // m) % 2", "(n // m) % 1"), ("v * v", "v * v * v"),
    ("R(-1, n)", "R(1, n)"), ("R(2, n)", "R(1, n)"), ("R(3, 4)", "R(1, 2)"),
    ("], 2)", "], 3)"), ("> eta", ">= eta"), ("t ** 2", "t ** 3"),
    ("(a[i] - a[last[i]])", "(a[i] + a[last[i]])"), ("active[-1], active[0]", "active[0], active[-1]"),
    ("2 ** k * j", "2 ** k * (j + 1)"), ("enumerate(box, 1)", "enumerate(box, 0)"), ("** 2", "** 3"),
]


def verify():
    algebra()
    grids()
    fourier()
    hist = tree()
    windows()
    print("Exact Gaussian elimination and closed-form kernel tails: PASS")
    print("All 12 shifted levels, root/fine Whitney, disk and endpoint geometry: PASS")
    print("Polynomial two-sided alias, radial moments, true midpoint averages: PASS")
    print("Stopped tree case counts (same unequal, multi, single, zero parent, root):", *hist)
    print("Full vs Whitney windows, finite dyadic Carleson forms, phase cancellation: PASS")


def mutate():
    raw = Path(__file__).read_bytes()
    src = raw.decode("ascii")
    rows = src.splitlines(keepends=True)
    ck(raw.endswith(b"\n") and b"\r" not in raw, "LF")
    ck(max(len(t.rstrip("\n")) for t in rows) <= 115, "line length")
    nodes = list(ast.walk(ast.parse(src)))
    ck(not any(isinstance(t, (ast.Div, ast.Assert)) for t in nodes), "source operators")
    ck(not any(isinstance(t, ast.Constant) and type(t.value).__name__ == "float" for t in nodes), "numeric AST")
    ck(not any(isinstance(t, ast.Attribute) and t.attr in ("bit_" + "count", "write_text") for t in nodes), "API")
    with tempfile.TemporaryDirectory() as tmp:
        f = Path(tmp).joinpath("case.py")
        for i, (old, new) in enumerate(edits, 1):
            tag = "# M%02d" % i
            idx = [n for n, line in enumerate(rows) if line.rstrip().endswith(tag)]
            ck(len(idx) == 1, "target " + tag)
            n = idx[0]
            ck(old in rows[n], "no source match " + tag)
            patch = rows.copy()
            patch[n] = rows[n].replace(old, new, 1)
            ck(sum(x != y for x, y in zip(rows, patch)) == 1, "not a one-line mutation")
            image = "".join(patch)
            compile(image, str(f), "exec")
            f.write_bytes(image.encode("ascii"))
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(f)]
            r = subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=60)
            if r.returncode != 2 or not r.stderr.startswith(b"CHECK FAILED: ") or b"Traceback" in r.stderr:
                raise Discrepancy("mutant %d not killed mathematically: %r" % (i, r.stderr[:180]))
    print("Physical single-line mathematical mutants killed: %d/%d (no syntax or crash kills)"
          % (len(edits), len(edits)))


if __name__ == "__main__":
    try:
        if sys.argv[1:] == ["--mutate"]:
            mutate()
        elif not sys.argv[1:]:
            verify()
        else:
            raise SystemExit("usage: script [--mutate]")
    except Discrepancy as exc:
        print("CHECK FAILED:", exc, file=sys.stderr)
        raise SystemExit(2)
