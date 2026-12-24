"""Independent exact verification of the complete degree-4 polynomial binomid classification."""
from fractions import Fraction as F
from hashlib import sha256
from itertools import combinations_with_replacement as cr
from math import factorial, gcd, lcm, prod
from operator import floordiv as quo
from pathlib import Path
from subprocess import PIPE, run
from tempfile import TemporaryDirectory
import sys

X = (1, 0)


def factors(deg):
    n = factorial(deg)
    return sorted(
        (a, c - a)
        for c in range(-n, n + 1)
        if c and n % abs(c) == 0
        for a in range(1, deg + 1)
        if gcd(a, c) == 1 and not (a == 1 and c < 1) and not (a == deg and c > a)
    )


def domain(d):
    n = factorial(d)
    return [
        tuple(sorted((X,) + t))
        for t in cr(factors(d), d - 1)
        if n % abs(prod(a + b for a, b in t)) == 0
    ]


def vec(t, m):
    h = sorted(((-b * pow(a, -1, m) - 1) % m) + 1 for a, b in t if gcd(a, m) == 1)
    n = len(h)
    ext = h + [i + m for i in h]
    return [h[i] + h[j] - ext[i + j + 1] for i in range(n) for j in range(i, n)]


def certify(t):
    mod_lcm = lcm(*(a for a, b in t))
    bound = max(2, 3 * max(abs(b) * quo(mod_lcm, a) for a, b in t), mod_lcm)
    for m in range(2, bound + 1):
        if min(vec(t, m)) < 0:
            return False
    for m in range(bound + 1, bound + mod_lcm + 1):
        v, w = vec(t, m), vec(t, m + mod_lcm)
        if any(x < 0 or y < x for x, y in zip(v, w)):
            return False
    return True


def need(cond, tag):
    if not cond:
        raise ValueError(tag)


def first(t):
    vals = [1]
    n = 0
    while True:
        n += 1
        vals.append(vals[-1] * prod(a * n + b for a, b in t))
        for i in range(1, quo(n, 2) + 1):
            den = vals[i] * vals[n - i]
            if vals[n] % den:
                return (i, n - i, quo(abs(den), gcd(vals[n], den)))


def entry(t, i, j):
    bot = prod(prod(a * k + b for a, b in t) for k in range(1, i + 1))
    top = prod(prod(a * (k + j) + b for a, b in t) for k in range(1, i + 1))
    return F(top, bot)


def enc(t):
    return ";".join(str(a) + "," + str(b) for a, b in t)


def sig(ss):
    return sha256(("".join(s + chr(10) for s in ss)).encode("ascii")).hexdigest()


def classify(listing=False):
    need(vec((X,), 5) == [0] and certify((X,)), "one factor hits")
    goods = {}
    ledger = []
    for d, fc, dc, gc in [(1, 1, 1, 1), (2, 4, 4, 4), (3, 12, 59, 9), (4, 24, 1134, 24)]:
        need(len(factors(d)) == fc, "factor domain")
        dom = domain(d)
        need(len(dom) == len(set(dom)) == dc, "candidate domain")
        goods[d] = []
        for t in dom:
            if certify(t):
                goods[d].append(t)
            else:
                i, j, den = first(t)
                if d == 4:
                    ledger.append(enc(t) + "|" + ",".join(map(str, (i, j, den))))
                need(entry(t, i, j).denominator == den > 1, "failure")
                for n in range(2, i + j + 1):
                    for k in range(1, quo(n, 2) + 1):
                        if (n, k) < (i + j, i):
                            need(entry(t, k, n - k).denominator == 1, "earliest")
        need(len(goods[d]) == gc, "degree list")
    g = goods[4]
    need(sig(map(enc, g)) == "04a06cdb6ba97ad4c3163fb4d72fa61860415f7ae70cc806c275abb857ea8352", "quartic list")
    need(
        len(ledger) == 1110
        and sig(ledger) == "81a642db88722a530588f0b2494d00d018bfad87a5590b6494934c21face787b",
        "ledger",
    )
    prods = {tuple(sorted(t + u)) for d in (1, 2) for t in goods[d] for u in goods[4 - d]}
    need(prods <= set(g) and len(prods) == 15, "decomposition")
    atoms = set(g) - prods
    need(len(atoms) == 9 and sum(t.count(X) == 2 for t in atoms) == 4, "atoms")

    def positive(t):
        stop = max(1, 1 + max(quo(-b, a) for a, b in t))
        return all(prod((a * n + b) * (a + b) for a, b in t) > 0 for n in range(1, stop + 1))

    need(sum(map(positive, g)) == 16, "signs")
    sym = [t for t in g if tuple(sorted((a, a - b) for a, b in t)) == t]
    need(sym == [(X, X, (1, 1), (1, 1))], "reflection")
    t0 = (X, (1, 1), (3, -5), (3, -4))
    need(first(t0) == (6, 6, 7) and entry(t0, 7, 23).denominator == 2, "late")
    need(first((X, (1, 1), (2, -1), (2, 1))) == (2, 5, 3), "second")
    if listing:
        print("ACCEPTED")
        for t in g:
            print(enc(t), "positive" if positive(t) else "signed", "atom" if t in atoms else "product")
        print("REJECTED FACTORS|FIRST i,j,denominator")
        print(chr(10).join(ledger))
    return True


def alterations():
    return [
        ("range(1, deg + 1)", "range(1, deg)"),
        ("gcd(a, c) == 1", "gcd(a, c) != 1"),
        ("and c < 1", "and c < 2"),
        ("and c > a", "and c >= a"),
        ("cr(factors(d), d - 1)", "cr(factors(d), d)"),
        ("abs(prod(a + b for a, b in t))", "abs(2 * prod(a + b for a, b in t))"),
        ("pow(a, -1, m) - 1", "pow(a, -1, m) + 1"),
        ("h[i] + h[j] - ext[i + j + 1]", "h[i] + h[j] - ext[i + j]"),
        ("if min(vec(t, m)) < 0:", "if min(vec(t, m)) <= 0:"),
        ("if any(x < 0 or y < x", "if any(x <= 0 or y < x"),
        ("if vals[n] % den:", "if vals[n] % den or n == 4:"),
        ("quo(abs(den), gcd(vals[n], den))", "abs(den)"),
        ("(a, a - b) for a, b in t", "(a, b - a) for a, b in t"),
        ("for d in (1, 2) for t", "for d in (1,) for t"),
        ("t.count(X) == 2 for t in atoms", "t.count(X) == 1 for t in atoms"),
        ("(a * n + b) * (a + b)", "(a * n + b) * (a * n + b)"),
    ]


def controls():
    src = Path(__file__).read_bytes().decode("ascii")
    body, tail = src.split(chr(10) + "def alterations():", 1)
    tests = alterations()
    with TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(tests):
            need(body.count(old) == 1, "anchor " + str(idx))
            p = Path(tmp).joinpath("m" + str(idx) + ".py")
            alt = body.replace(old, new) + chr(10) + "def alterations():" + tail
            p.write_bytes(alt.encode("ascii"))
            args = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                args += ["-O"]
            res = run(args + [str(p), "core"], stdout=PIPE, stderr=PIPE, timeout=60)
            need(
                res.returncode != 0 and b"ValueError:" in res.stderr and b"Traceback" in res.stderr,
                "live or nonsemantic " + str(idx),
            )
    return len(tests)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    opt = sys.argv[1] if len(sys.argv) > 1 else "all"
    if opt == "all":
        classify(False)
        killed = controls()
        print(
            "PASS: VOLOSHYN_2612_32680 QUARTICS=1134 ACCEPTED=24 ATOMS=9 DOUBLE_ZERO=4 "
            "REJECTED=1110 MUTATIONS=" + str(killed) + "_KILLED"
        )
    elif opt == "ledger":
        classify(True)
    elif opt == "core":
        classify(False)
    else:
        raise ValueError("unknown mode")


if __name__ == "__main__":
    main()
