"""Independent exact verifier for Piontkovski-Zitan 2612.40168v1 Q9.2 plenary train idempotents."""
from fractions import Fraction
import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(cond, tag):
    if not cond:
        raise ValueError("FAIL:" + tag)


def fdiv(a, b):
    return Fraction(a.numerator * b.denominator, a.denominator * b.numerator)


def scalar(x, p):
    if not p:
        return Fraction(x)
    fx = Fraction(x)
    return (fx.numerator * pow(fx.denominator % p, -1, p)) % p


def norm(vec, p):
    return tuple(scalar(z, p) for z in vec)


def conv(a, b):
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y
    return c


def poly(forms):
    a = [1]
    for root, mult in forms:
        for _ in range(mult):
            a = conv(a, [-root, 1])
    return a


def hasse(a, x, j):
    return sum(c * math.comb(i, j) * pow(x, i - j) for i, c in enumerate(a) if i >= j)


def crt(bpoly, root, mult, p):
    dvals = [scalar(hasse(bpoly, root, j), p) for j in range(mult)]
    inv = scalar(fdiv(Fraction(1, 1), Fraction(dvals[0])), p)
    svals = []
    for k in range(mult):
        rhs = (1 if k == 0 else 0) - sum(dvals[j] * svals[k - j] for j in range(1, k + 1))
        svals.append(scalar(inv * rhs, p))
    hit = [0] * mult
    for j, u in enumerate(svals):
        for i in range(j + 1):
            hit[i] += u * math.comb(j, i) * pow(-root, j - i)
    return norm(conv(bpoly, hit), p)


def act(coeffs, seq, k, p):
    return norm((sum(c * seq[k + i][t] for i, c in enumerate(coeffs)) for t in range(len(seq[0]))), p)


HALF = Fraction(1, 2)
QTR = Fraction(1, 4)
TABLE = {
    "W": (6, [(0, 0, 0, 1), (0, 1, 1, HALF), (0, 2, 2, HALF), (1, 1, 2, 1),
              (0, 3, 3, 1), (0, 4, 4, QTR), (0, 5, 5, 3 * HALF), (3, 4, 5, 1)]),
    "R": (4, [(0, 0, 0, 1), (0, 0, 1, 1), (0, 0, 2, 1), (0, 1, 1, 1),
              (0, 2, 2, QTR), (0, 3, 3, HALF), (1, 2, 3, 1)]),
    "M": (5, [(0, 0, 0, 1), (0, 1, 1, 1), (0, 2, 2, 1), (0, 2, 1, HALF),
              (0, 3, 3, QTR), (0, 4, 4, HALF), (1, 3, 4, 1)]),
    "D": (4, [(0, 0, 0, 1), (0, 1, 1, 1), (0, 2, 2, QTR), (0, 3, 3, HALF), (1, 2, 3, 1)]),
    "A": (2, [(0, 0, 0, 1), (0, 0, 1, 1), (0, 1, 1, HALF)]),
    "B": (3, [(0, 0, 0, 1), (0, 1, 1, HALF), (0, 2, 2, HALF), (1, 1, 2, 1)]),
    "Z": (4, [(0, 0, 0, 1), (0, 0, 1, 1), (0, 0, 2, 1), (0, 0, 3, 1),
              (0, 1, 1, 1), (0, 2, 2, QTR), (0, 3, 3, 3 * HALF), (1, 2, 3, 1)]),
}
ROWS = {
    "W": [(1, 2), (2, 1), (HALF, 1), (3, 1)],
    "R": [(1, 2), (2, 1), (HALF, 1)],
    "M": [(1, 3), (2, 2), (HALF, 1)],
}
PROJ_PI = {
    "W": [Fraction(-9, 2), Fraction(57, 4), Fraction(-25, 2), Fraction(17, 4), -HALF],
    "R": [-4, 12, -9, 2],
    "M": [-16, 72, -120, 98, -39, 6],
}


def mul(alg, v, w, p):
    dim, tab = TABLE[alg]
    y = [0] * dim
    for i, j, t, c in tab:
        a = v[i] * w[j]
        if i != j:
            a += v[j] * w[i]
        y[t] += a * c
    return norm(y, p)


def orbit(alg, x, n, p):
    s = [norm(x, p)]
    for _ in range(n - 1):
        s.append(mul(alg, s[-1], s[-1], p))
    return s


def modes(alg, p):
    r = {}
    for val, m in ROWS[alg]:
        t = scalar(val, p)
        r[t] = max(r.get(t, 0), m)
    return r


def closed(alg, x, k):
    if alg == "W":
        _, a, b, u, v, z = x
        zz = (z + u * v) * pow(3, k) - u * v
        base = [1, a, b + a * a * k, 0, 0, -u * v]
        full = [1, a, b + a * a * k, u * pow(2, k), v * pow(HALF, k), zz]
        defect = [0, 0, 0, 0, 0, 2 * u * v]
    elif alg == "R":
        _, u, v, z = x
        aa, bb = u + 1, v - 2
        drift = 2 * (aa * bb - 2)
        hval = z - 4 * aa - 4 * bb + drift * k
        base = [1, -1, 2, hval]
        full = [1, aa * pow(2, k) - 1, bb * pow(HALF, k) + 2, hval + 4 * aa * pow(2, k) + 4 * bb * pow(HALF, k)]
        defect = [0, 0, 0, 2 * aa * bb]
    else:
        _, a, b, v, z = x
        dval = 2 * a * v + b * v * k
        hval = z + 2 * a * v * k + b * v * math.comb(k, 2)
        base = [1, 0, 0, 0, hval]
        full = [1, (a + HALF * b * k) * pow(2, k), b * pow(2, k), v * pow(HALF, k), hval]
        defect = [0, 0, 0, 0, dval]
    return full, base, defect


def getparts(alg, p):
    ms = modes(alg, p)
    return {t: crt(poly([(u, h) for u, h in ms.items() if u != t]), t, m, p) for t, m in ms.items()}


def resonance(alg, comp, p):
    ans = [0] * TABLE[alg][0]
    for a in comp:
        for b in comp:
            if a != 1 and b != 1 and scalar(a * b, p) == 1:
                z = mul(alg, comp[a], comp[b], p)
                ans = [j + h for j, h in zip(ans, z)]
    return norm(ans, p)


def sample_pts(alg):
    n = TABLE[alg][0] - 1
    yield (1,) + tuple(range(1, n + 1))
    yield (1,) + (0,) * n
    for i in range(n):
        yield (1,) + tuple(1 if i == j else 0 for j in range(n))
    for i in range(n):
        for j in range(i + 1, n):
            yield (1,) + tuple(1 if t in (i, j) else 0 for t in range(n))


def check_alg(alg, p, mini=False):
    ms = modes(alg, p)
    pi = getparts(alg, p)
    min_poly = poly(ms.items())
    lower = [poly([(t, m - (1 if r == t else 0)) for t, m in ms.items()]) for r in ms]
    witness = [False] * len(lower)
    dim = TABLE[alg][0]
    zero = norm([0] * dim, p)
    for jj, x in enumerate(sample_pts(alg)):
        seq = orbit(alg, x, 12, p)
        for k in range(4):
            y, base, defect = closed(alg, x, k)
            require(seq[k] == norm(y, p), "orbit_" + alg)
            ds = {t: act(v, seq, k, p) for t, v in pi.items()}
            require(ds[1] == norm(base, p), "proj_" + alg)
            require(act(PROJ_PI[alg], seq, k, p) == ds[1], "printed_proj_" + alg)
            require(norm(map(sum, zip(*ds.values())), p) == seq[k], "partition_" + alg)
            pval = resonance(alg, ds, p)
            require(pval == norm(defect, p), "resonance_" + alg)
            cb = mul(alg, ds[1], ds[1], p)
            later = act(pi[1], seq, k + 1, p)
            require(pval == norm((yi - zi for yi, zi in zip(later, cb)), p), "shift_" + alg)
            require(act(min_poly, seq, k, p) == zero, "annih_" + alg)
            for idx, bpoly in enumerate(lower):
                if act(bpoly, seq, k, p) != zero:
                    witness[idx] = True
        if mini and jj == 1:
            break
    if not mini:
        require(all(witness), "factor_del_" + alg)


def check_special():
    xw = (1, 0, 0, 1, 0, 0)
    sw = orbit("W", xw, 8, 0)
    cc = act(PROJ_PI["W"], sw, 0, 0)
    require(cc != xw and cc == (1, 0, 0, 0, 0, 0) and sw[0] != sw[1], "image_vs_zero")
    xm = (1, 0, 1, 1, 0)
    sm = orbit("M", xm, 10, 0)
    cm = [act(PROJ_PI["M"], sm, k, 0) for k in range(3)]
    require(cm[0] == cm[1] and cm[2][-1] - cm[1][-1] == 1, "one_step_sep")
    ez = (1, -1, 2, Fraction(3, 2))
    require(mul("Z", ez, ez, 0) == ez and mul("Z", (1, 0, 0, 0), (1, 0, 0, 0), 0) != (1, 0, 0, 0), "ex75_unique")
    pi_r0 = getparts("R", 0)
    for a, b in itertools.product(range(-1, 2), repeat=2):
        sd = orbit("D", (1, a, b, 5), 9, 0)
        ds = {u: act(pol, sd, 0, 0) for u, pol in pi_r0.items()}
        require(ds[1] == (1, 0, 0, 5) and resonance("D", ds, 0) == (0, 0, 0, 2 * a * b), "fifth_regime")
        require((act(pi_r0[1], sd, 1, 0) == ds[1]) == (a * b == 0), "fifth_locus")
    for alg in TABLE:
        dim = TABLE[alg][0]
        basis = [tuple(1 if j == i else 0 for j in range(dim)) for i in range(dim)]
        for v, w in itertools.product(basis, repeat=2):
            require(mul(alg, v, w, 0)[0] == v[0] * w[0], "weight_" + alg)
    for p in (3, 5, 7):
        stats = [0, 0, 0]
        pi_rp = getparts("R", p)
        for a, b, h in itertools.product(range(p), repeat=3):
            x = (1, a, b, h)
            sr = orbit("R", x, 8, p)
            ds = {u: act(pol, sr, 0, p) for u, pol in pi_rp.items()}
            in_l = ds[1] == act(pi_rp[1], sr, 1, p)
            in_z = not any(resonance("R", ds, p))
            is_id = sr[0] == sr[1]
            stats[0] += 1 if in_l else 0
            stats[1] += 1 if in_z else 0
            stats[2] += 1 if is_id else 0
            require(in_l == (((a + 1) * (b - 2)) % p == 2 % p), "r_l_eq")
            require(in_z == (((a + 1) * (b - 2)) % p == 0) and not (in_l and in_z), "r_z_eq")
        require(stats == [p * (p - 1), p * (2 * p - 1), 0], "r_counts")
    for a, b in itertools.product(range(3), repeat=2):
        require(orbit("A", (1, a), 3, 3)[1] != (1, a), "ex76a")
        sb = orbit("B", (1, a, b), 3, 3)
        require((sb[1] == sb[0]) == (a == 0) and (sb[2][2] - 2 * sb[1][2] + sb[0][2]) % 3 == 0, "ex76b")
    for alg, exp_deg in (("W", (4, 4)), ("R", (3, 4)), ("M", (5, 6))):
        require(tuple(sum(modes(alg, p).values()) for p in (3, 5)) == exp_deg, "small_deg_" + alg)


def fdiff(v, p):
    return [(v[i + 1] - v[i]) % p for i in range(len(v) - 1)]


def check_shifts():
    for p in (2, 3, 5):
        for j in (0, 1, p, p + 1):
            v = [math.comb(k, j) % p for k in range(3 * p + 6)]
            orig = list(v)
            init = []
            for _ in range(j + 1):
                init.append(v[0])
                v = fdiff(v, p)
            require(not any(v), "newton_annih")
            rebuilt = [sum(math.comb(k, i) * a for i, a in enumerate(init)) % p for k in range(len(orig))]
            require(rebuilt == orig, "newton_rebuilt")
            if j == p:
                require(orig[0] != orig[p], "small_char_nonpoly")
    for v0 in (0, 1):
        tr = [v0]
        for _ in range(5):
            tr.append((1 + tr[-1] * tr[-1]) % 2)
        require(fdiff(tr, 2) == [1] * 5 and not any(fdiff(fdiff(tr, 2), 2)), "char2_cycle")
    bpoly = [1]
    for _ in range(3):
        bpoly = conv(bpoly, [1, 0, 1])
    qpoly = crt(bpoly, 1, 5, 3)
    require([hasse(qpoly, 1, j) % 3 for j in range(5)] == [1, 0, 0, 0, 0], "bezout_hasse")
    rem = list(qpoly)
    for i in range(len(rem) - 1, len(bpoly) - 2, -1):
        u = rem[i]
        for j, bv in enumerate(bpoly):
            rem[i - len(bpoly) + 1 + j] = (rem[i - len(bpoly) + 1 + j] - bv * u) % 3
    require(not any(rem), "nonsplit_div")
    for p in (2, 3, 5):
        for a, b in itertools.product(range(p), repeat=2):
            u = [(math.comb(k, 2) * pow(a, k, p) if a else (1 if k == 2 else 0)) % p for k in range(14)]
            v = [(k * pow(b, k, p) if b else (1 if k == 1 else 0)) % p for k in range(14)]

            def dshift(seq, r):
                return [(y - r * x) % p for x, y in zip(seq, seq[1:])]

            h = [(x * y) % p for x, y in zip(u, v)]
            rhs = [(x * vv + a * uu * y) % p for x, vv, uu, y in zip(dshift(u, a), v[1:], u, dshift(v, b))]
            require(dshift(h, (a * b) % p) == rhs, "leibniz_step")
            for _ in range(4):
                h = dshift(h, (a * b) % p)
            require(not any(h), "leibniz_mult")


def check_core(mode="all"):
    if mode == "N":
        check_shifts()
        return ("N",)
    if mode == "S":
        check_special()
        return ("S",)
    if mode in ("W", "R", "M"):
        for p in (0, 3, 5):
            check_alg(mode, p, mini=True)
        return (mode,)
    check_shifts()
    check_special()
    for p in (0, 3, 5, 7, 11):
        for alg in ("W", "R", "M"):
            check_alg(alg, p, mini=False)
    return (len(TABLE), 5, 495)


MUTANTS = [
    ("W", "(1, 1, 2, 1),", "(1, 1, 2, 2),"),
    ("W", "(0, 5, 5, 3 * HALF)", "(0, 5, 5, HALF)"),
    ("W", "(3, 4, 5, 1)", "(3, 4, 5, 2)"),
    ("R", "(0, 0, 1, 1), (0, 0, 2, 1), (0, 1, 1, 1),", "(0, 0, 1, 2), (0, 0, 2, 1), (0, 1, 1, 1),"),
    ("R", "              (0, 2, 2, QTR), (0, 3, 3, HALF), (1, 2, 3, 1)",
     "              (0, 2, 2, QTR), (0, 3, 3, HALF), (1, 2, 3, 2)"),
    ("M", "(0, 2, 1, HALF),", "(0, 2, 1, 1),"),
    ("M", "(1, 3, 4, 1)", "(1, 3, 4, 2)"),
    ("W", "Fraction(-25, 2), Fraction(17, 4)", "Fraction(-23, 2), Fraction(17, 4)"),
    ("R", "[-4, 12, -9, 2]", "[-3, 12, -9, 2]"),
    ("M", "98, -39, 6]", "98, -39, 5]"),
    ("W", "scalar(a * b, p) == 1:", "scalar(a * b, p) == 0:"),
    ("M", "dval = 2 * a * v + b * v * k", "dval = 2 * a * v - b * v * k"),
    ("R", "hval = z - 4 * aa - 4 * bb + drift * k", "hval = z - 4 * aa + 4 * bb + drift * k"),
    ("M", "b * v * math.comb(k, 2)", "b * v * k"),
    ("S", "r[t] = max(r.get(t, 0), m)", "r[t] = r.get(t, 0) + m"),
    ("N", "svals.append(scalar(inv * rhs, p))", "svals.append(scalar(inv * rhs + 1, p))"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 3 and sys.argv[1] == "--probe":
        try:
            check_core(sys.argv[2])
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core("all")
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (group, old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            fp = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            fp.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run(
                    [sys.executable, "-B", "-S"] + fl + [os.fspath(fp), "--probe", group],
                    capture_output=True,
                    timeout=90,
                )
                require(
                    (r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                    "survivor_" + str(idx),
                )
            killed += 1
    print("Piontkovski-Zitan 2612.40168v1 Q9.2 idempotents OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
