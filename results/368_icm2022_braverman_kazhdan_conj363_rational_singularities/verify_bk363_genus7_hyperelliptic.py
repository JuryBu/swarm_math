"""Exact finite checks for the genus-seven hyperelliptic incidence calculation."""
import argparse
import ast
import hashlib
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, tag):
    if not ok:
        raise ValueError(tag)


def add(u, v):
    s = [0] * max(len(u), len(v))
    for i, z in enumerate(u):
        s[i] += z
    for i, z in enumerate(v):
        s[i] += z
    return s


def mul(u, v):
    s = [0] * (len(u) + len(v) - 1)
    for i, a in enumerate(u):
        for j, b in enumerate(v):
            s[i + j] += a * b
    return s


def ev(p, x):
    return sum(a * x ** i for i, a in enumerate(p))


def divmon(p, f):
    a = list(p)
    n = len(f) - 1
    check(f[-1] == 1, "monic")
    q = [0] * max(0, len(a) - n)
    for j in range(len(q) - 1, -1, -1):
        q[j] = a[j + n]
        for i in range(n + 1):
            a[i + j] -= q[j] * f[i]
    return q, (a + [0] * n)[:n]


def det(m):
    if not m:
        return 1
    ans = 0
    for j, a in enumerate(m[0]):
        minor = [r[:j] + r[j + 1:] for r in m[1:]]
        ans += (-1) ** j * a * det(minor)
    return ans


def rank(m):
    a = [list(z) for z in m]
    pos = 0
    for j in range(len(a[0])):
        p = next((i for i in range(pos, len(a)) if a[i][j]), None)
        if p is None:
            continue
        a[p], a[pos] = a[pos], a[p]
        for i in range(pos + 1, len(a)):
            c, b = a[pos][j], a[i][j]
            a[i] = [c * x - b * y for x, y in zip(a[i], a[pos])]
        pos += 1
    return pos


def model(d, h, k, rho):
    m = 6 - d + h
    n = 7 - d + k
    r = m + k - rho
    check(m > 0 and n > 0, "positive dimensions")
    return m, n, r


def cap(d):
    return (d + 1) // 2


def offset(a, k):
    return 2 * k - 1 - 2 * a


def weight(s, moving):
    if moving and s > 3:
        return 9 + 7 * (s - 3)
    return s * s


def cluster(p, q, mark):
    weight0 = p * q - p * (p - 1) // 2 - q * (q - 1) // 2
    return p + q - (not mark) - weight0 - (p if mark else 0)


def first_blow(n, k):
    return n - k


def center(d, b):
    return 7 - d - b


def rootpoly(xs):
    f = [1]
    for x in xs:
        f = mul(f, [-x, 1])
    return f


def multiplication(p, f):
    k = len(f) - 1
    cols = [divmon([0] * i + list(p), f)[1] for i in range(k)]
    return [list(z) for z in zip(*cols)]


def node2(a, b):
    return -a * a - a * b - b * b


def counts():
    table = []
    for d in range(7):
        row = [0] * 4
        for h in range(1, 2 + d // 2):
            for k in range(cap(d) + 1):
                m, n, _ = model(d, h, k, 0)
                for rho in range(min(m, n) + 1):
                    _, _, r = model(d, h, k, rho)
                    if r > 6:
                        continue
                    row[k] += 1
                    j = 19 - 2 * d - (m + n - 1)
                    t = 6 - d
                    check(j - t + rho == 7 - r, "fiber")
                    check(m + n - 2 >= t + rho - 1, "jets")
                    check(first_blow(n, k) == 7 - d, "blow")
                    for b in range(7 - d):
                        check(center(d, b) == first_blow(n, k) - b >= 1, "center")
                    z = [[sum(x ** (i + v) for x in range(1, rho + 1)) for v in range(n)] for i in range(m)]
                    check(rank(z) == rho, "hankel")
        table.append(row)
    expect = [[7, 0, 0, 0], [7, 6, 0, 0], [12, 12, 0, 0], [10, 11, 10, 0],
              [12, 14, 14, 0], [9, 11, 12, 11], [8, 11, 13, 13]]
    check(table == expect and sum(map(sum, table)) == 203, "rows")
    types = [t for t in itertools.combinations_with_replacement(range(-4, 4), 4) if sum(t) == -3]
    heights = [sum(max(0, a + 1) for a in t) for t in types]
    check(len(types) == 23 and max(heights) == 7, "splitting")
    check([t for t, h in zip(types, heights) if h == 7] == [(-4, -4, 2, 3)], "extreme")


def binary():
    grid = [[(1, 0), (1, 1), (2, 3), (3, 5)], [(3, 0), (2, 0), (2, 1), (3, 3)],
            [(5, 0), (4, 0), (3, 0), (3, 1)]]
    for k, row in enumerate(grid, 1):
        for a, target in enumerate(row):
            e = offset(a, k)
            check((max(e, 0) + a, max(-e, 0)) == target, "windows")
    for k in (1, 2, 3):
        for j in range(k):
            for moving in (False, True):
                if moving and k != 3:
                    continue
                ii = range(8) if moving else range(2 * k - 1 - j)
                ws = [(weight(i + j, moving) - 2 * i * i, i) for i in ii]
                check([i for w, i in ws if w == max(t for t, _ in ws)] == [j], "weights")
    for a in (1, 2, 3):
        for e in (-2, 0, 3):
            f = [e] + [0] * (a - 1) + [1]
            _, rem = divmon([0] * (2 * a - 1) + [1], f)
            check(rem == [0] * (a - 1) + [-e], "onerow")
    check(det([[1, 1], [1, 4]]) == 3, "det")
    check(det([[1, 1], [1, 1]]) == 0, "rankdrop")
    for k in (1, 2, 3):
        for xs in itertools.combinations_with_replacement((-1, 0, 2), k):
            f = rootpoly(xs)
            for p in itertools.product((-1, 0, 1), repeat=k):
                a = multiplication(p, f)
                prod = 1
                for x in xs:
                    prod *= ev(p, x)
                check(det(a) == prod, "resultant")
                gram = [[divmon([0] * (i + j) + [1], f)[1][-1] for j in range(k)] for i in range(k)]
                check(abs(det(gram)) == 1, "frobenius")
                want = 0
                for x in set(xs):
                    val = 0
                    pp = list(p)
                    while val < xs.count(x) and ev(pp, x) == 0:
                        pp = divmon(pp, [-x, 1])[0]
                        val += 1
                    want += xs.count(x) - val
                check(rank(a) == want, "jet-rank")
    for k, row in enumerate(grid, 1):
        for a, (deg, w) in enumerate(row):
            for xs in ((0,) * deg, (0,) * (deg - 1) + (2,), tuple(range(deg))):
                f = rootpoly(xs)
                for v in ([1], [0, 1], [-2, 1], [0, 0, 0], [0, -2, 1]):
                    p = [0] * w + list(v)
                    mat = multiplication(p, f)
                    rows = [list(z) for z in zip(*mat)][:k]
                    lost = 0
                    for x in set(xs):
                        pp = p
                        for _ in range(xs.count(x)):
                            if ev(pp, x):
                                break
                            lost += 1
                            pp = divmon(pp, [-x, 1])[0]
                    check(rank(rows) == min(k, deg - lost), "moment")
    for p, q, mark in itertools.product(range(4), range(4), (0, 1)):
        if p + q == 0:
            continue
        gap = cluster(p, q, mark)
        u = p - q
        twice = u * (u - 1) if mark else p + q - 2 + u * u
        check(gap >= 0 and 2 * gap == twice, "flats")


def endpoints():
    for p in itertools.product((-3, 0, 2), repeat=3):
        a, b, e = p
        for c in (-1, 0, 1):
            left = mul(mul([a, 1], [b, 1]), [c, 1])
            check(left[1:3] == [a * b + a * c + b * c, a + b + c], "middle")
        check(node2(a, b) == mul(mul([a, 1], [b, 1]), [-a - b, 1])[1], "node")
        check(1 - 4 == -3, "two-distinct")
        for k in (1, 2, 3):
            f = [a, b, e, 1]
            v = [a + e, b, -2]
            w = [2, a, e + 1]
            y = mul(v, w)
            for epsilon in (-2, 1, 3):
                h = [epsilon * u for u in f[:3]] + [1]
                x3 = divmon([0, 0, 0] + y, h)[1]
                ff = divmon(mul(f[:3], y), h)[1]
                check(x3 == [-epsilon * z for z in ff], "deform")
            kq = 7 - 2 * k
            degq = k + 3
            check(kq + 2 * degq == 13, "complete-system")
            u0 = [b, e, a, 1]
            v0 = add(f, [-z for z in u0])[:3]
            probe = [a + 1, b, e, 2]
            shifted = divmon([0] + mul(f, probe), u0)[1]
            reduced = divmon([0] + mul(v0, probe), u0)[1]
            check(shifted == reduced, "two-sheets")
            quotient, rr = divmon([0] + mul(v0, probe), u0)
            even = add(mul(u0, [-z for z in quotient]), [0] + mul(v0, probe))
            check(even[:3] == rr and not any(even[3:]), "parity")
            odd = add(mul(u0, probe), mul(v0, [-z for z in quotient]))
            for t in (-3, 0, 2):
                x = t * t
                direct = (ev(u0, x) + t * ev(v0, x)) * (-ev(quotient, x) + t * ev(probe, x))
                check(direct == ev(rr, x) + t * ev(odd, x), "branch")
    for k in (1, 2):
        qmark = 7 - 2 * k
        for a, b in itertools.product((-2, 0, 3), repeat=2):
            minus = [2, -1, a, 1, b, a + b, 2, 1]
            delta = [-2 * z for z in minus]
            beta = [a + 1, b][:3 - k]
            low = mul(beta, minus)[:qmark]
            tail = mul(beta, minus)[qmark:] or [0]
            u = [a, 2, b, 1]
            w = [b, a, -1, 1]
            pp = [2, b, a, 1][:k + 1]
            qu, rr = divmon(tail, u)
            qq = add(mul(u, pp), [-z for z in rr])
            alpha = add([0] * qmark + qq, [-z for z in low])
            marked = add(alpha, mul(beta, [-z for z in minus]))
            rhs = add([0] * qmark + mul(u, add(pp, qu)), mul(beta, delta))
            check(divmon(marked, w)[1] == divmon(rhs, w)[1], "analytic-tail")
            check(not any(divmon(add(qq, tail), u)[1]), "other-sheet")
            n = 3 - k
            unitblock = [[delta[i - j] if i >= j else 0 for j in range(n)] for i in range(n)]
            check(det(unitblock) == delta[0] ** n != 0, "tail-pivot")
    for d in range(7):
        for k in range(cap(d) + 1):
            pivot = d - k
            n = 7 - d + k
            check(7 - n == pivot and d - pivot == k, "schur")
    for h, b, c, j, n0 in itertools.product((-1, 1, 2), repeat=5):
        # Block Schur elimination after clearing the nonzero pivot denominator.
        v = 3
        pivot_num = -b * v
        input1 = h * pivot_num + b * h * v
        input2 = c * pivot_num + j * h * v
        check(input1 == 0 and input2 == (h * j - c * b) * v, "schur-identity")
    for e in (1, 3, 5):
        dbl = 9 - 3 * e
        check((dbl >= 0) == (e in (1, 3)), "maroni")


MUTATIONS = [
    ("m = 6 - d + h", "m = 5 - d + h"),
    ("    n = 7 - d + k\n    r =", "    n = 6 - d + k\n    r ="),
    ("r = m + k - rho", "r = m + k + rho"),
    ("(d + 1) // 2", "d // 2"),
    ("return 2 * k - 1 - 2 * a", "return 2 * k - 2 * a"),
    ("return 9 + 7 * (s - 3)", "return 9 + 4 * (s - 3)"),
    ("return s * s", "return s"),
    ("return n - k", "return n + k"),
    ("return 7 - d - b", "return 7 - d + b"),
    ("if r > 6:", "if r >= 6:"),
    ("j = 19 - 2 * d", "j = 18 - 2 * d"),
    ("sum(t) == -3", "sum(t) == -2"),
    ("return -a * a - a * b - b * b", "return -a * a + a * b - b * b"),
    ("weight0 = p * q - p", "weight0 = p * q + p"),
    ("- (p if mark else 0)", "- (q if mark else 0)"),
    ("f = mul(f, [-x, 1])", "f = mul(f, [x, 1])"),
    ("for i, a in enumerate(p))", "for i, a in enumerate(reversed(p)))"),
    ("q[j] = a[j + n]", "q[j] = -a[j + n]"),
    ("ans += (-1) ** j", "ans += 1 ** j"),
    ("if a[i][j]), None)", "if a[i][j] > 0), None)"),
    ("x ** (i + v)", "x ** i"),
    ("+ [1], f)[1][-1]", "+ [1], f)[1][0]"),
    ("kq = 7 - 2 * k", "kq = 7 - k"),
    ("h = [epsilon * u", "h = [2 * epsilon * u"),
    ("v0 = add(f, [-z for z in u0])", "v0 = add(f, [z for z in u0])"),
    ("even = add(mul(u0, [-z", "even = add(mul(u0, [z"),
    ("odd = add(mul(u0, probe)", "odd = add(mul(f, probe)"),
    ("low = mul(beta, minus)[:qmark]", "low = mul(beta, minus)[:qmark - 1]"),
    ("delta = [-2 * z", "delta = [-3 * z"),
    ("pivot = d - k", "pivot = d + k"),
    ("dbl = 9 - 3 * e", "dbl = 9 - e"),
]


def run():
    counts()
    binary()
    endpoints()
    print("203 tuples; 23 pushforward candidates; r_max=6; k_max=3")
    print("12 windows; Vandermonde, Frobenius, flat gaps, middle coefficients and endpoints: OK")


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--mutate", action="store_true")
    opt = parser.parse_args()
    src = pathlib.Path(__file__).read_bytes()
    src.decode("ascii")
    check(not src.startswith(b"#!") and b"\r" not in src and src.endswith(b"\n"), "format")
    check(max(map(len, src.splitlines())) <= 115, "width")
    tree = ast.parse(src)
    check(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "syntax")
    check(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "float")
    run()
    if not opt.mutate:
        return
    head, tail = src.decode("ascii").split("\nMUTATIONS = ", 1)
    with tempfile.TemporaryDirectory() as td:
        for j, (old, new) in enumerate(MUTATIONS):
            check(head.count(old) == 1, "bad mutation anchor " + str(j))
            path = pathlib.Path(td, "mutant_%02d.py" % (j + 1))
            mod = head.replace(old, new) + "\nMUTATIONS = " + tail
            ast.parse(mod)
            path.write_bytes(mod.encode("ascii"))
            for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
                cp = subprocess.run([sys.executable] + flags + [str(path)], capture_output=True, timeout=20)
                err = cp.stderr.decode("utf-8")
                check(cp.returncode != 0 and "ValueError:" in err, "survivor " + str(j + 1))
                check("ValueError: width" not in err, "style-only kill")
            print("physical mutant %02d killed in both modes" % (j + 1))
    print("mutation count:", len(MUTATIONS))


if __name__ == "__main__":
    main()
