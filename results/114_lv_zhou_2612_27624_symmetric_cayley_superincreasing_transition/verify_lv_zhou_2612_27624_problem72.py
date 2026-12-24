import sys
import subprocess
from pathlib import Path
from tempfile import TemporaryDirectory
from itertools import product
from math import factorial, comb

def ck(ok, tag):
    if not ok:
        raise ValueError(tag)

def q(c):
    return c**3 - 6*c*c + 8*c - 1

def param(n):
    a = n*(n-5)
    t = 2
    while 2*factorial(t) <= a:
        t += 1
    return a, t, a - 2*factorial(t-1)

def der(n):
    ds = [1]
    for k in range(1, n+1):
        ds.append(k*ds[-1] + (-1)**k)
    return ds

def R(a, c):
    return a*(c-1) - q(c)

def T(a, c):
    return a - c*c + 3*c - 1

def weight(n, c, d):
    k = n - c
    return comb(n, c)*(R(n*(n-5), c)*d[k] - (-1)**k*(k-1)*(5*c - 2*n - 1))

def characters(n, c, d):
    k = n - c
    tr = (comb(c, 3) - comb(c, 2))*d[k]
    tr += (c-1)*comb(k, 2)*d[k-2]
    if k >= 3:
        tr += 2*comb(k, 3)*d[k-3]
    return comb(n, c)*(n*(n-5)*(c-1)*d[k] - 6*tr)

def ceiling(w, t):
    balance = w[1] + w[t]
    m = len(w) - t - 1
    if balance >= 0:
        return 0, balance
    last = 0
    for x in w[t+1:]:
        last *= 2
        if balance + x < 0:
            last += 1
            balance += x
    if last + 1 == 2**m:
        return None, None
    v = last + 1
    s = w[1] + w[t] + sum(x for i, x in enumerate(reversed(w[t+1:])) if (v >> i) & 1)
    return v, s

def classify(a, c, x):
    if x == T(a, c) or x == R(a, c):
        return "boundary"
    if x < T(a, c):
        return "zero"
    if x > R(a, c):
        return "one"
    return "gap"

def signcertificate(n, t, v):
    fac = factorial(n)
    a = n*(n-5)
    cset = [1, t] + [c for c in range(t+1, n-1) if v & (1 << (n-2-c))]
    p = sum(R(a, c)*divmod(fac, factorial(c))[0] for c in cset)
    err = sum(comb(n, c)*(abs(R(a, c)) + abs((n-c-1)*(5*c - 2*n - 1))) for c in cset)
    return 1 if p > 3*err else -1 if p < -3*err else 0

def symbolic(n):
    a, t, k = param(n)
    u = 2*factorial(t) - R(a, t)
    v = 0
    for c in range(t+1, n-1):
        x = c*u
        mode = classify(a, c, x)
        if mode == "boundary":
            return "boundary", c, v
        if mode == "zero":
            u = x
            v *= 2
        elif mode == "one":
            u = x - R(a, c)
            v = 2*v + 1
        else:
            return "gap", c, (2*v + 1) << (n - 2 - c)
    return "end", n - 2, v

def spectrum(full):
    ck(classify(400, 7, T(400, 7)) == "boundary" and classify(400, 7, R(400, 7)) == "boundary", "synthetic endpoints")
    d = der(400)
    crit, ties, disagree, bt, bmarks, checked = [], [], [], [], [], 0
    orders = range(6, 401) if full else list(range(6, 24)) + [41, 42, 43, 104, 108, 303]
    for n in orders:
        a, t, k = param(n)
        ck(2*factorial(t-1) <= a < 2*factorial(t), "factorial endpoints")
        gs = n*(n-1)*(n-5)
        w = [0] + [weight(n, c, d) for c in range(1, n-1)]
        for c in range(1, n-1):
            ck(w[c] == characters(n, c, d) and w[c] % gs == 0, "character trace")
            ck(R(a, c) + T(a, c) == c*T(a, c-1), "telescope")
        tail = 0
        for c in range(n-2, t-1, -1):
            ck(w[c] > tail, "strict dominance")
            tail += w[c]
            checked += 1
        v, delta = ceiling(w, t)
        if delta == 0:
            ties.append(n)
        if n <= 15:
            previous = None
            first = None
            for v0, word in enumerate(product((0, 1), repeat=n-2-t)):
                value = w[1] + w[t] + sum(x*b for x, b in zip(w[t+1:], word))
                ck(previous is None or previous < value, "lex order")
                if value >= 0 and first is None:
                    first = (v0, value)
                previous = value
            ck((v, delta) == (first if first is not None else (None, None)), "brute ceiling")
        if t*t - 5*t + 5 < k and (t-1)*k < 2*factorial(t-1) + q(t):
            crit.append(n)
            kind, c, v0 = symbolic(n)
            if kind == "boundary":
                bt.append((n, c))
            if kind != "gap" or v != v0:
                disagree.append(n)
            if n in (41, 42, 43, 104, 108, 303):
                ck(signcertificate(n, t, v) == 1 and signcertificate(n, t, v-1) == -1, "factorial-only certificate")
                p = format(v, "0" + str(n - 2 - t) + "b")
                bmarks.append((n, c, p[:c-t]))
    ck(ties == [6, 7] and disagree == [7] and not bt, "finite ties")
    ck(bmarks == [(41, 9, "11"), (42, 8, "1"), (43, 8, "1"), (104, 9, "1"), (108, 9, "1"), (303, 11, "01")], "benchmark words")
    if full:
        ck(len(crit) == 28, "critical interval")
        return checked, len(crit), ties, disagree, bmarks

def controls():
    return [
        ("6*c*c + 8*c", "6*c*c + 7*c"),
        ("2*factorial(t) <= a", "2*factorial(t) <= a + 8"),
        ("a - 2*factorial(t-1)", "a - 2*factorial(t-1) + 13"),
        ("k*ds[-1] + (-1)**k", "k*ds[-1] - (-1)**k"),
        ("a*(c-1) - q(c)", "a*(c-2) - q(c)"),
        ("a - c*c + 3*c - 1", "a - c*c + 3*c + 1"),
        ("comb(n, c)*(R(n*(n-5), c)", "comb(n, c-1)*(R(n*(n-5), c)"),
        ("d[k] - (-1)**k", "d[k] + (-1)**k"),
        ("(k-1)*(5*c - 2*n - 1))", "(k-1)*(5*c - 2*n + 1))"),
        ("(c-1)*comb(k, 2)", "(c+1)*comb(k, 2)"),
        ("2*comb(k, 3)*d[k-3]", "3*comb(k, 3)*d[k-3]"),
        ("d[k] - 6*tr", "d[k] - 3*tr"),
        ("if balance >= 0:", "if balance >= -999999:"),
        ("if balance + x < 0:", "if balance + x < -999999:"),
        ("if x == T(a, c) or x == R(a, c):", "if x == T(a, c) and x == R(a, c):"),
        ("return 1 if p > 3*err", "return 0 if p > 3*err"),
        ("u = 2*factorial(t) - R(a, t)", "u = 2*factorial(t) + R(a, t)"),
        ("v = 2*v + 1", "v = 2*v"),
        ("(2*v + 1) << (n - 2 - c)", "(2*v + 1) << (n - 1 - c)"),
    ]

def mutation_suite():
    src = Path(__file__).read_bytes()
    ck(src.isascii() and 47 not in src and 92 not in src and 13 not in src, "source format")
    pre, post = src.decode("ascii").split("def controls():", 1)
    opts = ["-B", "-S"]
    if sys.flags.optimize:
        opts.append("-O")
    cases = controls()
    with TemporaryDirectory() as td:
        for i, (a, b) in enumerate(cases):
            ck(pre.count(a) == 1, "ambiguous mutation " + str(i))
            m = pre.replace(a, b) + "def controls():" + post
            dest = Path(td).joinpath("physical" + str(i) + ".py")
            dest.write_bytes(m.encode("ascii"))
            ck(dest.read_bytes() != src, "missing physical mutation")
            sub = subprocess.run([sys.executable] + opts + [str(dest), "probe"], capture_output=True, timeout=35)
            ck(sub.returncode == 1 and b"ValueError:" in sub.stderr and not sub.stdout, "surviving mutation " + str(i))
    return len(cases)

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "probe":
        spectrum(False)
        return
    ck(len(sys.argv) == 1, "arguments")
    res = spectrum(True)
    muts = mutation_suite()
    print("LV_ZHOU_2612_27624_PASS", res, "mutations", muts)

if __name__ == "__main__":
    main()
