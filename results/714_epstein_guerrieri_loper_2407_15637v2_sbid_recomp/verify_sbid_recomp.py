"""Finite exact arithmetic checks for triangular detection and the intersection argument."""
import itertools
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def need(ok, name):
    if not ok:
        raise Mismatch(name)


def norm(a, p):
    b = [v % p for v in a]  # M01
    while b and b[-1] == 0:
        b.pop()
    return tuple(b)


def add(a, b, p):
    n = max(len(a), len(b))  # M02
    c = list(a) + [0] * (n - len(a))
    for j, v in enumerate(b[:n]):
        c[j] += v  # M03
    return norm(c, p)


def neg(a, p):
    return norm((-v for v in a), p)  # M04


def mul(a, b, p):
    if not a or not b:
        return ()
    c = [0] * (len(a) + len(b) - 1)
    for i, x in enumerate(a):
        for j, y in enumerate(b):
            c[i + j] += x * y  # M05
    return norm(c, p)


def mon(j, c=1):
    return (0,) * j + (c,)  # M06


def shift(e, w, u, p):
    out = ()
    for j in range(e + 1):  # M07
        c = math.comb(e, j) * pow(u, e - j, p)  # M08
        out = add(out, mon(w * j, c), p)  # M09
    return out


def val_at(a, x, p):
    v = 0
    for c in reversed(a):
        v = (v * x + c) % p  # M10
    return v


def weights(e, b):
    return sum(v * b ** i for i, v in enumerate(e))  # M11


def shear(f, b, us, p):
    tot = ()
    for es, coeff in f.items():
        term = mon(es[0], coeff)
        for i, e in enumerate(es[1:], start=1):
            term = mul(term, shift(e, b ** i, us[i - 1], p), p)  # M12
        tot = add(tot, term, p)  # M13
    return tot


def qr(h, g, p):
    q = ()
    r = h
    while r and len(r) >= len(g):
        k = len(r) - len(g)
        c = r[-1] * pow(g[-1], -1, p) % p  # M14
        d = mon(k, c)
        q = add(q, d, p)  # M15
        old = len(r)
        r = add(r, neg(mul(g, d, p), p), p)
        need(len(r) < old, "Euclidean degree descent")
    return q, r


def egypt(g, h, p):
    if not g:
        return []
    if len(g) == 1:
        return [(g[0], h)]  # M16
    q, r = qr(h, g, p)
    need(bool(q), "nonzero Euclidean quotient")
    return [(1, q)] + [(-s, d) for s, d in egypt(r, mul(q, h, p), p)]  # M17


def check_sum(g, h, terms, p):
    num, den = (), (1,)
    for s, d in terms:
        need(bool(d), "nonzero summand denominator")
        num = add(mul(num, d, p), mul((s,), den, p), p)  # M18
        den = mul(den, d, p)
    need(mul(g, den, p) == mul(num, h, p), "Egyptian expansion")


def vquot(num, den):
    need(bool(num) and bool(den), "nonzero fraction")
    return len(den) - len(num)  # M19


def deepest(vs):
    return max(range(len(vs)), key=vs.__getitem__)  # M20


def local_unit_step(zs, p):
    h = (1 + sum(zs)) % p  # M21
    if not h:
        return 0
    ps = [1]
    for x in zs:
        ps.append(ps[-1] * x % p)  # M22
    f = pow(h, -1, p)
    for j in range(len(zs), 0, -1):
        lhs = (h - zs[j - 1]) * ps[j - 1] * f  # M23
        rhs = ps[j - 1] - ps[j] * f  # M24
        need((lhs - rhs) % p == 0, "unit descent identity")
    xs = [pow(z, -1, p) for z in zs]
    den = math.prod(xs) + sum(math.prod(xs[:i] + xs[i + 1:]) for i in range(len(xs)))  # M25
    need(den * ps[-1] % p == h, "unit descent starting polynomial")
    return 1


def check_core():
    p = 5
    need(norm([6, 0, -5], p) == (1,), "coefficient reduction")
    need(add((4,), (3, 1), p) == (2, 1), "unequal sums")
    need(neg((2, 1), p) == (3, 4), "negation")
    need(mul((1, 2), (3, 4), p) == (3, 0, 3), "convolution")
    need(mon(2, 4) == (0, 0, 4), "pure power")
    need(shift(3, 2, 2, p) == (3, 0, 2, 0, 1, 0, 1), "binomial expansion")
    need(val_at((3, 1, 2), 2, p) == 3, "evaluation")
    need(weights((1, 2, 3), 4) == 57, "base encoding")
    need(vquot((1,), (0, 0, 1)) == 2, "valuation sign")
    need(deepest((1, 5, 0)) == 1, "intersection uses maximum")
    need(qr((1, 4, 2), (3, 2), p) == ((3, 1), (2,)), "quotient and remainder")
    need(egypt((3,), (1, 1), p) == [(3, (1, 1))], "constant numerator")
    check_sum((1, 1), (2, 1, 1), egypt((1, 1), (2, 1, 1), p), p)
    need(local_unit_step([1, 2], 7) == 1, "valid identity")
    need(local_unit_step([1, 3], 5) == 0, "skip singular scalar specialization")


def check_shears():
    rows = 0
    for p, b, n in itertools.product((2, 3, 5), (2, 3), (2, 3, 4)):
        es = list(itertools.product(range(b), repeat=n))
        need(sorted(weights(e, b) for e in es) == list(range(b ** n)), "distinct weights")
        for j in range(1, len(es)):
            f = {es[j]: 1, es[j - 1]: p - 1, es[0]: 1}
            us = tuple((j + i) % p for i in range(n - 1))
            a = shear(f, b, us, p)
            high = max(f, key=lambda e: weights(e, b))
            need(len(a) - 1 == weights(high, b) and a[-1] == f[high], "unique leading term")
            need(len(a) > 1, "detected nonconstant")
            for t in range(p):
                xs = (t,) + tuple((u + pow(t, b ** i, p)) % p for i, u in enumerate(us, 1))
                direct = sum(c * math.prod(pow(x, k, p) for x, k in zip(xs, e)) for e, c in f.items())
                need(val_at(a, t, p) == direct % p, "independent pointwise shear")
            rows += 1
    for b in (2, 3, 4, 5):
        f = {(0, 1): 1, (b, 0): -1}
        need(shear(f, b, (1,), 5) == (1,), "unsafe digit-bound collision")
    return rows


def check_univariate():
    rows = 0
    for p in (2, 3, 5):
        for a, b, c in itertools.product(range(p), repeat=3):
            for h in [(a, b, c, 1), (a, b, 1)]:
                for g in [(1,), (c, 1), (a, b, 1)]:
                    check_sum(g, h, egypt(g, h, p), p)
                    rows += 1
    return rows


def check_witnesses():
    rows = 0
    # R contains every displayed reciprocal. Values are degrees at infinity, not point samples.
    # For Y=U+t^b the identity Y-U=t^b gives t*(1/(U*Y))=(1/U-1/Y)/t^(b-1).
    for p, b in itertools.product((2, 3, 5, 7), range(2, 12)):
        u = (p - 1,)
        x = (0, 1)
        y = add(u, mon(b), p)
        wden = mul(u, y, p)
        need(add(y, neg(u, p), p) == mul(x, mon(b - 1), p), "cleared witness membership")
        vals = [vquot((1,), x), vquot((1,), y)]
        k = deepest(vals)
        need(vquot((1,), wden) == vals[k] == b, "witness value")
        for d in range(1, 7):
            cden = mul(mul(x, y, p), mon(d - 1), p)
            need(vquot((1,), cden) > vquot((1,), wden), "strict separation")
            rows += 1
    return rows


def check_triples():
    # Clear the rational certificate for the three principals 1/t,1/Y,1/Z.
    # In coordinates (t,U,W), put Y=U+t^b, Z=W+t^(b*b), witness c=1/(U*W*Z).
    # t*c=(1/W-1/Z)/(U*t^(b*b-1)).
    # Y*c=1/(W*Z)+(1/W-1/Z)/(U*t^(b*b-b)); Z*c=1/(U*W).
    # The checks are identities in F_p[t] at several constant coefficient specializations.
    count = 0
    for p, b in itertools.product((2, 3, 5, 7), (2, 3, 4)):
        for u, w in itertools.product(range(1, p), repeat=2):
            z = add((w,), mon(b * b), p)
            y = add((u,), mon(b), p)
            delta = add(z, (-w,), p)
            need(mul(mon(1), mon(b * b - 1), p) == delta, "triple first cleared identity")
            left = mul(y, mon(b * b - b), p)
            right = add(mul((u,), mon(b * b - b), p), delta, p)
            need(left == right, "triple second cleared identity")
            wc = vquot((1,), mul((u * w,), z, p))
            need(wc == b * b, "triple witness value")
            cj = vquot((1,), mul(mon(1), mul(y, z, p), p))
            need(cj - wc == b + 1, "triple candidate separation")
            count += 1
    return count


def checks():
    check_core()
    a, b, c = check_shears(), check_univariate(), check_witnesses()
    d = sum(local_unit_step(z, p) for p in (2, 3, 5, 7) for k in range(1, 5)
            for z in itertools.product(range(1, p), repeat=k))
    return a, b, c, d, check_triples()


EDITS = (
    ("v % p", "v"), ("max(", "min("), ("+= v", "-= v"), ("-v for", "v for"),
    ("x * y", "x + y"), ("(0,) * j", "(0,) * (j + 1)"), ("range(e + 1)", "range(e)"),
    ("pow(u, e - j, p)", "1"), ("w * j", "j"), ("v * x", "v + x"),
    ("b ** i", "b ** (i + 1)"), ("us[i - 1]", "us[i - 1] + 1"), ("add(tot, term", "add(tot, neg(term, p)"),
    ("pow(g[-1], -1, p)", "g[-1]"), ("add(q, d, p)", "add(q, neg(d, p), p)"),
    ("(g[0], h)", "(1, h)"), ("(-s, d)", "(s, d)"), ("mul((s,), den, p)", "(s,)"),
    ("len(den) - len(num)", "len(num) - len(den)"), ("max(", "min("),
    ("(1 + sum(zs))", "(2 + sum(zs))"), ("ps[-1] * x", "ps[-1] + x"),
    ("h - zs", "h + zs"), ("ps[j - 1] - ps[j]", "ps[j - 1] + ps[j]"),
    ("math.prod(xs) + sum", "math.prod(xs) - sum"),
)


def active_flags():
    return (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)


def mutations():
    src = Path(__file__).read_bytes()
    need(src.isascii() and b"\r" not in src and src.endswith(b"\n"), "source encoding")
    lines = src.decode("ascii").splitlines()
    need(max(map(len, lines)) <= 115, "source width")
    B, S, O = active_flags()
    flags = (["-B"] if B else []) + (["-S"] if S else []) + (["-" + "O" * O] if O else [])
    sig = ",".join(str(int(x)) for x in active_flags())
    with tempfile.TemporaryDirectory(prefix="sbid-mut-") as tmp:
        for i, (old, new) in enumerate(EDITS, 1):
            suffix = "# M%02d" % i
            where = [j for j, line in enumerate(lines) if line.endswith(suffix)]
            need(len(where) == 1, "unique marker")
            j = where[0]
            need(lines[j].count(old) == 1, "single substitution")
            draft = lines[:]
            draft[j] = draft[j].replace(old, new)
            path = os.path.join(tmp, "physical_%02d.py" % i)
            Path(path).write_bytes(("\n".join(draft) + "\n").encode("ascii"))
            need(sum(x != y for x, y in zip(draft, lines)) == 1, "one changed line")
            r = subprocess.run([sys.executable] + flags + [path, "--child", sig],
                               capture_output=True, timeout=30, check=False)
            need(r.returncode == 3 and r.stderr == b"" and r.stdout.startswith(b"KILLED:"), "mutant %02d" % i)
    return len(EDITS)


def main():
    try:
        if len(sys.argv) > 1 and sys.argv[1] == "--child":
            sig = ",".join(str(int(x)) for x in active_flags())
            if sys.argv[2:] != [sig]:
                return 8
            checks()
            return 0
        rows = checks()
        fmt = "Exact finite checks: shears=%d univariate=%d witness_inequalities=%d unit_rows=%d triple_rows=%d"
        print(fmt % rows)
        if sys.argv[1:] == ["--mutate"]:
            print("Physical arithmetic mutants killed: %d" % mutations())
        elif sys.argv[1:]:
            return 2
        return 0
    except Mismatch as exc:
        print("KILLED:" + str(exc))
        return 3


if __name__ == "__main__":
    sys.exit(main())
