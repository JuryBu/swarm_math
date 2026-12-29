"""Finite exact audit of the Cantor graph construction. No network or author code."""
import argparse
import itertools
import os
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from pathlib import Path


def check(ok, tag):
    if not ok:
        print("FAIL:" + tag)
        sys.exit(19)


def ratio(x, y):
    return Q(x) * Q(Q(y).denominator, Q(y).numerator)


def dimensions(h, j):
    b = 2 ** h  # @01
    m = b // 2  # @02
    p = 1 + Q(h - 1, 2 * h)  # @03
    big = 4 * h * j  # @04
    outer = int(big * p)
    mesh = m ** (2 * j)  # @05
    avail = m ** (3 * j)  # @06
    return b, m, p, big, outer, mesh, avail


def offset(h, length, rank):
    # Read base-m digits least significant first, insert the allowed base-b digits.
    b, m = 2 ** h, 2 ** (h - 1)
    v, place = 0, 1
    for _ in range(length):
        rank, digit = divmod(rank, m)
        v += 2 * digit * place  # @07
        place *= b  # @08
    check(rank == 0, "rank-range")
    return Q(v, place)


def counts(h, big, outer, fine):
    depth = (fine - big) // h  # @09
    count = min(2 ** ((h - 1) * depth), 2 ** (fine - outer))  # @10
    return depth, count


def choose(t, mesh):
    w = (t - 1) * mesh
    idx = max(1, -(-w.numerator // w.denominator))  # @11
    return idx, 1 + Q(idx, mesh)  # @12


def height(sigma, xoff, i, r):
    return sigma * xoff + i * r  # @13


def extension(x, points):
    return min(y + 3 * abs(x - u) for u, y in points)  # @14


def exponent(h, t):
    s = Q(h - 1, h)
    p = 1 + ratio(s, 2)
    top = min(s * (ratio(p, t) - 1), p * (ratio(1, t) - 1))  # @15
    bottom = p * (ratio(1, t) - 1)  # @16
    return ratio(top, bottom)


def scale_debit(p, theta, q):
    return p * (ratio(1, q) - ratio(1, theta))  # @17


def grid_step(R, inverse):
    return 2 * (2 * R) ** inverse  # @18


def norm_square(t):
    return ratio(1, 1 + t * t)  # @19


def algebra():
    cells = 0
    exps = 0
    for h in range(2, 11):
        for j in range(1, 6):
            b, m, p, big, outer, mesh, avail = dimensions(h, j)
            check(b == 1 << h and m ** h == b ** (h - 1), "radix")
            check(2 * h * p == 3 * h - 1, "power")
            check(big == 4 * h * j and outer == (6 * h - 2) * j, "scale")
            check(mesh == 1 << (outer - big), "mesh-cardinality")
            check(avail == (b // 2) ** (4 * j - j) and mesh <= avail, "availability")
            for fine in range(outer + 1, 4 * outer, 2):
                dep, num = counts(h, big, outer, fine)
                span = 1 << (fine - big)
                check(b ** dep <= span < b ** (dep + 1), "floor-depth")
                check(num == min(m ** dep, (1 << fine) // (1 << outer)), "rank-count")
                cells += 1
        for n in range(2, 18):
            for a in range(1, n):
                theta = Q(a, n)
                s = Q(h - 1, h)
                p = 1 + ratio(s, 2)
                ans = min(Q(1), ratio(s * (p - theta), p * (1 - theta)))
                check(s < exponent(h, theta) == ans <= 1, "exponent")
                exps += 1
    check(exponent(5, Q(1, 2)) == 1, "saturation")
    check(exponent(2, Q(1, 2)) == Q(3, 5), "unsaturated")
    return cells, exps


def checking_points():
    # Direct lexicographic enumeration as an oracle independent of rank conversion.
    words = 0
    for h, levels in ((2, 5), (3, 3), (4, 2)):
        b = 2 ** h
        for dep in range(1, levels + 1):
            last = None
            for i, digits in enumerate(itertools.product(range(0, b, 2), repeat=dep)):
                pos = sum(Q(d, b ** k) for k, d in enumerate(digits, 1))
                check(offset(h, dep, i) == pos, "lex-value")
                if last is not None:
                    check(pos - last >= Q(2, b ** dep), "horizontal-gap")
                words += 1
                last = pos
    # Full finite blocks, not random pairs. Include both active alternatives for M.
    linecount = 0
    blocks = []
    for h, j, fine in ((2, 1, 14), (2, 2, 22), (2, 3, 33), (3, 1, 18)):
        b, m, p, big, outer, mesh, avail = dimensions(h, j)
        dep, num = counts(h, big, outer, fine)
        L, R, r = (Q(1, 2 ** e) for e in (big, outer, fine))
        for a in range(1, mesh + 1):
            t = 1 + Q(2 * a - 1, 2 * mesh)
            idx, sigma = choose(t, mesh)
            check(idx == a and 0 <= sigma - t <= ratio(R, L), "mesh-round")
            origin = Q(2, b ** j) + Q(1, b ** j) * offset(h, 3 * j, a - 1)
            points = []
            image = []
            for i in range(num):
                x = L * offset(h, dep, i)
                y = height(sigma, x, i, r)
                check(y - sigma * x == i * r and 0 <= y < 3 * L, "height-rank")
                points.append((origin + x, y))
                image.append(y - t * x)
            for first, second in zip(points, points[1:]):
                dx, dy = (b1 - a1 for a1, b1 in zip(first, second))
                check(dx >= r and 0 <= dy <= 3 * dx, "within")
                for u in (Q(-1, 7), Q(0), Q(1, 7)):
                    check((1 - 3 * abs(u)) * dx <= dx + u * dy <= (1 + 3 * abs(u)) * dx, "good")
            for v, w in zip(image, image[1:]):
                check(w - v >= r, "bad-separation")
            scale = norm_square(t)
            check(scale * (1 + t * t) == 1, "normalization")
            check((image[-1] - image[0]) ** 2 * scale < (2 * R) ** 2, "ball")
            linecount += num
            if h == 2:
                blocks.append((origin, L, points))
        for t in (Q(1), Q(2)):
            idx, sigma = choose(t, mesh)
            check(1 <= idx <= mesh and 0 <= sigma - t <= Q(1, mesh), "mesh-edges")
    mixed = 0
    for (a, al, ap), (b, bl, bp) in itertools.combinations(blocks, 2):
        gap = max(b - a - al, a - b - bl)
        check(gap >= max(al, bl), "cross-cylinder")
        for x, y in (ap[0], ap[-1]):
            for v, w in (bp[0], bp[-1]):
                check(abs(y - w) <= 3 * abs(x - v), "cross-stage")
        mixed += 1
    witness = [z for _, _, group in blocks[:4] for z in group]
    for x, y in witness:
        check(extension(x, witness) == y, "interpolation")
    far = Q(0)
    check(extension(far, witness) == min(y + 3 * x for x, y in witness), "extension-envelope")
    return words, linecount, mixed


def rescaling():
    tests = 0
    for p in (Q(5, 4), Q(7, 5)):
        for theta in (Q(1, 3), Q(1, 2), Q(2, 3)):
            for n in range(4, 24):
                for sign in (-1, 1):
                    q = theta + Q(sign, 2 ** n)
                    d = scale_debit(p, theta, q)
                    check(d * q * theta == p * (theta - q), "log-debit")
                    check(abs(d) <= ratio(2 * p, theta ** 2 * 2 ** n), "log-decay")
                    tests += 1
    for inv in (2, 3, 4):
        R = Q(1, 32)
        rho = (2 * R) ** inv
        step = grid_step(R, inv)
        check(step == 2 * rho and step > rho, "slice-grid")
        for i in range(1 + int(ratio(R, step))):
            check((i * step) ** 2 + R ** 2 < (2 * R) ** 2, "product-ball")
    return tests


def lift():
    # Exact coordinates: a 2-plane of directions E, horizontal axes F, one unused axis.
    # n=(3*v+4*w)/5; h=(4*f1+3*vperp)/5, where v,vperp are an orthonormal pair in E.
    tests = 0
    for axes in (1, 2, 3):
        for a, b in ((Q(1), Q(0)), (Q(-4, 5), Q(3, 5))):
            for x, y in itertools.product((Q(-1, 9), Q(1, 9)), repeat=2):
                vertical = Q(3, 5) * (a * x + b * y)
                shift = Q(3, 5) * (-b * x + a * y)
                check(shift ** 2 + vertical ** 2 <= x * x + y * y < Q(1, 16), "small-translation")
                for target in itertools.product((Q(-1, 4), Q(0), Q(1, 4)), repeat=axes):
                    if sum(i * i for i in target) > Q(1, 16):
                        continue
                    u = ratio(target[0] - shift, Q(4, 5))
                    check(abs(u) <= 1 and shift + Q(4, 5) * u == target[0], "inner-section")
                    tests += 1
                for corner in itertools.product((-1, 1), repeat=axes):
                    rad2 = (shift + Q(4, 5) * corner[0]) ** 2 + sum(i * i for i in corner[1:])
                    check(rad2 < axes + 1, "outer-section")
                    tests += 1
    return tests


def occupancy():
    cases = 0
    for h, j, fine in ((2, 1, 20), (2, 2, 29), (3, 1, 24)):
        b, m, p, big, outer, mesh, _ = dimensions(h, j)
        dep, num = counts(h, big, outer, fine)
        L, R, r = (Q(1, 2 ** e) for e in (big, outer, fine))
        for idx in (1, mesh // 2, mesh):
            t = 1 + Q(2 * idx - 1, 2 * mesh)
            _, slope = choose(t, mesh)
            vals = [(slope - t) * L * offset(h, dep, i) + i * r for i in range(num)]
            for inverse in (2, 3):
                delta = (2 * R) ** inverse
                squared = norm_square(t)
                end = 0
                for start, v in enumerate(vals):
                    end = max(start, end)
                    while end + 1 < num and squared * (vals[end + 1] - v) ** 2 <= delta ** 2:
                        end += 1
                    # Squared equivalent of n-1 <= delta/(c*r) without approximating c.
                    check((end - start) ** 2 * squared * r ** 2 <= delta ** 2, "occupancy")
                    cases += 1
    return cases


def run():
    cells, exps = algebra()
    words, points, mixed = checking_points()
    tests = rescaling()
    print("finite_lift=%d occupancy_windows=%d" % (lift(), occupancy()))
    print("PASS scale_cells=%d exponents=%d words=%d points=%d cylinder_pairs=%d debit=%d"
          % (cells, exps, words, points, mixed, tests))


# A replacement is applied only to its tagged mathematical source line, never to an oracle.
REPLACEMENTS = [
    ("2 ** h", "2 ** (h + 1)"), ("b // 2", "b // 2 - 1"), ("2 * h", "3 * h"),
    ("4 * h * j", "3 * h * j"), ("(2 * j)", "(2 * j + 1)"), ("(3 * j)", "(2 * j)"),
    ("2 * digit", "digit"), ("*= b", "*= m"), ("(fine - big)", "(fine - big + h)"),
    ("min(", "max("), ("-(-w.numerator // w.denominator)", "w.numerator // w.denominator"),
    ("1 + Q", "2 + Q"), ("+ i * r", "- i * r"), ("+ 3 * abs", "+ 2 * abs"),
    ("s * (ratio(p, t) - 1)", "s * (ratio(p, t) + 1)"),
    ("p * (ratio(1, t) - 1)", "p * (ratio(1, t) + 1)"),
    ("ratio(1, q) - ratio(1, theta)", "ratio(1, theta) - ratio(1, q)"),
    ("2 * (2 * R)", "(2 * R)"), ("1 + t * t", "1 + t"),
]


def mutate():
    source = Path(__file__).read_bytes().decode("ascii")
    parts = source.splitlines(True)
    flags = []
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags.extend(["-O"] * sys.flags.optimize)
    expected = "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
    env = dict(os.environ)
    env["VERIFY_CHILD_FLAGS"] = expected
    with tempfile.TemporaryDirectory(prefix="a2208_") as home:
        for n, (old, new) in enumerate(REPLACEMENTS, 1):
            chosen = [i for i, s in enumerate(parts) if s.rstrip().endswith("# @%02d" % n)]
            check(len(chosen) == 1, "unique-mutation-line")
            i = chosen[0]
            check(parts[i].count(old) == 1, "unique-expression")
            edited = parts[:]
            edited[i] = parts[i].replace(old, new)
            child = Path(home, "mutant_%02d.py" % n)
            child.write_bytes("".join(edited).encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(child)], env=env, capture_output=True)
            check(res.returncode == 19 and res.stdout.startswith(b"FAIL:") and not res.stderr, "kill-%02d" % n)
            print("M%02d %s" % (n, res.stdout.decode("ascii").strip()))
    print("KILLED=%d/%d" % (len(REPLACEMENTS), len(REPLACEMENTS)))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if "VERIFY_CHILD_FLAGS" in os.environ:
        got = "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if got != os.environ["VERIFY_CHILD_FLAGS"]:
            sys.exit(71)
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    run()
    if args.mutate:
        mutate()


if __name__ == "__main__":
    main()
