import sys
import os
from collections import Counter
from functools import lru_cache
from math import comb, factorial, gcd, prod
from itertools import product, permutations
from hashlib import sha256
from pathlib import Path
from tempfile import TemporaryDirectory
from subprocess import run

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
cache = lru_cache(None)


def check(value, message):
    if not value:
        raise ValueError(message)


@cache
def parts(n, cap):
    if n == 0:
        return ((),)
    return tuple((k,) + rest for k in range(min(cap, n), 0, -1) for rest in parts(n - k, k))


def z(b):
    return prod(k ** v * factorial(v) for k, v in Counter(b).items())


@cache
def chi(lam, b):
    if not b:
        return int(not lam)
    k = b[0]
    m = len(lam)
    beads = [v + m - i - 1 for i, v in enumerate(lam)]
    total = 0
    for i, t in enumerate(beads):
        h = t - k
        if h < 0 or h in beads:
            continue
        new = sorted(beads[:i] + [h] + beads[i + 1:], reverse=True)
        shape = tuple(x for j, w in enumerate(new) if (x := w - m + j + 1))
        sign = (-1) ** sum(h < w < t for w in beads)
        total += sign * chi(shape, b[1:])
    return total


@cache
def content(lam):
    q = [1]
    for i, row in enumerate(lam):
        for j in range(row):
            q = [v + (j - i) * w for v, w in zip([0] + q, q + [0])]
    return tuple(q)


@cache
def all_maps(a, b):
    n = sum(a)
    acc = [0] * (n + 1)
    for lam in parts(n, n):
        mul = chi(lam, a) * chi(lam, b)
        if mul:
            for k, v in enumerate(content(lam)):
                acc[k] += mul * v
    d = z(b)
    check(all(not (v % d) for v in acc), "nonintegral class sum")
    return tuple(v // d for v in acc)


@cache
def splits(a):
    ct = sorted(Counter(a).items(), reverse=True)
    out = []
    for take in product(*(range(m + 1) for _, m in ct)):
        left = tuple(k for (k, m), t in zip(ct, take) for _ in range(t))
        right = tuple(k for (k, m), t in zip(ct, take) for _ in range(m - t))
        ways = prod(comb(m, t) for (_, m), t in zip(ct, take))
        out.append((left, right, ways))
    return out


@cache
def con(a, b):
    n = sum(a)
    if len(a) + len(b) > n + 1:
        return (0,) * (n + 1)
    acc = list(all_maps(a, b))
    for aa, ar, ways in splits(a[1:]):
        if not ar:
            continue
        al = (a[0],) + aa
        for bl, br, _ in splits(b):
            if sum(bl) != sum(al):
                continue
            for i, u in enumerate(con(al, bl)):
                if u:
                    for j, v in enumerate(all_maps(ar, br)):
                        acc[i + j] -= ways * u * v
    check(min(acc) >= 0, "negative connected count")
    return tuple(acc)


def trim(f):
    f = list(f)
    while f and not f[-1]:
        f.pop()
    return f


def primitive(f):
    f = trim(f)
    d = 0
    for k in f:
        d = gcd(d, k)
    return [k // d for k in f]


def rem(f, g):
    f = list(f)
    while len(f) >= len(g):
        m = len(f) - len(g)
        a, b = f[-1], g[-1]
        s = 1 if b > 0 else -1
        f = primitive([abs(b) * u - (s * a * g[i - m] if i >= m else 0) for i, u in enumerate(f)])
    return f


def variations(s):
    return sum(a != b for a, b in zip(s, s[1:]))


def real(f):
    f = primitive(f)
    if len(f) <= 1:
        return True
    g = primitive([i * c for i, c in enumerate(f) if i])
    chain = [f, g]
    while True:
        r = [-v for v in rem(chain[-2], chain[-1])]
        if not r:
            break
        chain.append(r)
    p = [t[-1] > 0 for t in chain]
    m = [(t[-1] * (-1) ** (len(t) - 1)) > 0 for t in chain]
    return variations(m) - variations(p) == len(f) - len(chain[-1]) and real(chain[-1])


def judge(p):
    nz = [i for i, c in enumerate(p) if c]
    if not nz:
        return (True, True)
    check(all((i - nz[0]) % 2 == 0 for i in nz), "cycle parity")
    q = p[nz[0]:nz[-1] + 1:2]
    nonzero = [t for t in q if t]
    lc = all(v * v >= u * w for u, v, w in zip(nonzero, nonzero[1:], nonzero[2:]))
    return (real(q), lc)


@cache
def wick(d):
    if not d:
        return (1,)
    if d[-1] == 0:
        return (0,) + wick(d[:-1])
    i = d[-1]
    r = d[:-1]
    acc = [0] * (sum(d) // 2 + len(d) + 1)
    def add(seq, c):
        for j, v in enumerate(wick(tuple(sorted(seq, reverse=True)))):
            acc[j] += c * v
    for j, count in Counter(r).items():
        t = list(r)
        t.remove(j)
        add(t + [i + j - 2], count * j)
    for k in range(i - 1):
        add(r + (k, i - 2 - k), 1)
    return tuple(trim(acc))


def pruned(d, b):
    # Denominator-free hook reduction with the one-cycle distribution.
    # Store the shift-symbol numerator then divide by 1-t.
    n = sum(b)
    acc = [0] * (d + 1)
    for sub in product(*(range(1, min(i, d) + 1) for i in b)):
        if sum(sub) != d:
            continue
        w = prod(comb(i, s) for i, s in zip(b, sub))
        p = [w]
        for s in sub:
            p = [u - v for u, v in zip(p + [0] * s, [0] * s + p)]
        for i, u in enumerate(p):
            acc[i] += u
    shifts = []
    tot = 0
    for c in acc[:-1]:
        tot += c
        shifts.append(tot)
    p = [0] * (d + 1)
    for i, c in enumerate(shifts):
        t = [1]
        for j in range(d):
            t = [v + (j - i) * w for v, w in zip([0] + t, t + [0])]
        for j, v in enumerate(t):
            p[j] += c * v
    den = factorial(d) * comb(n, d) * z(b)
    return tuple(v * factorial(n) // den for v in p) + (0,) * (n - d)


def quick():
    a = (3, 3, 2)
    check(all_maps(a, a) == (0, 0, 660, 0, 424, 0, 35, 0, 1), "class")
    check(con(a, a) == (0, 0, 648, 0, 360, 0, 0, 0, 0), "orbit")
    check(con((1, 1), (1, 1)) == (0, 0, 0), "empty")
    p = (3610454400, 19185227248, 10124616600, 1327259241, 57771725, 936999, 5775, 12)
    q = (130015872, 690582792, 364558648, 47760755, 2074425, 33125, 175)
    for a, b, want in [((9, 9), (6, 6, 6), p), ((6, 6, 6), (5, 5, 4, 4), q)]:
        raw = con(a, b)
        check(primitive([v for v in raw if v]) == list(want), "counterexample coefficients")
        check(judge(raw) == (False, True), "counterexample Sturm")
        check(sum(raw) * z(b) == factorial(sum(a)), "automatic transitivity")
    fam = (1479780, 2565299, 873400, 92532, 3520, 44)
    check(wick((2,)) == (0, 0, 1), "one loop")
    raw = wick((13, 11))
    check(primitive([v for v in raw if v]) == list(fam), "pairing coefficients")
    check(judge(raw) == (False, True), "family Sturm")
    check(sum(raw) == prod(range(1, 24, 2)), "all pairings")
    check(primitive([2, -4]) == [1, -2], "signed content")
    check(real((1, 4, 6, 4, 1)) and not real((1, 0, 1)), "repetitions")
    check(not real((1, 0, 2, 0, 1)), "repeated nonreal pair")
    check(rem([1, 0, 1], [0, -1]) == [1], "negative leading coefficient")
    check(variations((True, True, False, True)) == 2, "sign changes")
    for n in range(1, 10):
        for b in parts(n, n):
            for d in range(1, n + 1):
                check(pruned(d, b) == con((d,) + (1,) * (n - d), b), "hook")
    check(judge((0, 4, 0, 1, 0, 4)) == (False, False), "concavity")


def full(limit):
    for n in range(1, 21):
        ps = parts(n, n)
        tape = sha256()
        count = 0
        bad = []
        for i, a in enumerate(ps):
            for b in ps[i:]:
                near = len(a) == len(b) and sum(abs(u - v) for u, v in zip(a, b)) <= 2
                if n > limit and not (near and 3 <= len(a) <= 6 and min(a + b) >= 2):
                    continue
                p = con(a, b)
                tape.update((repr((a, b, p)) + "\n").encode())
                count += 1
                rr, lc = judge(p)
                if not rr:
                    bad.append((a, b))
                check(lc, "finite log-concavity test")
        if n <= limit or n >= 19:
            check(tape.hexdigest() == DIGEST[n - 1], "all-pair or selected-pair digest")
        if n <= 18 and n <= limit:
            want = [((9, 9), (6, 6, 6)), ((6, 6, 6), (5, 5, 4, 4))] if n == 18 else []
            check(bad == want, "minimality")
    extra = [((7, 6, 6), (5, 5, 5, 4)), ((10, 9), (7, 6, 6)), ((5, 5, 5, 5), (7, 7, 6)),
             ((7, 7, 6), (11, 9)), ((10, 10), (7, 7, 6))]
    for a, b in extra:
        check(judge(con(a, b)) == (False, True), "additional counterexample")


DIGEST = (
    "33c0328a1bfb9f672cd7c60ee54ddcd48c6a3079c070ce4a233fd57ef00c43f3",
    "9c08dc5234f237d268a3b663e852205b06985fe6176b53be4147ff154dd9695b",
    "957c91f4bffb00435c63c678dc933b5575e5690bfff7c132d2502490d8ec1d37",
    "bf3601090782bfaa37c0420017f486ea8c25c93916f8f0638dc5fa0a42a90b54",
    "0857080f9c3e57133fc57f73ddc242436dc648bc255b5c469eddaa38f0ceaffb",
    "8715052f6ea481c2eef9c6b3b1a6e231d06e3215642b31ec24daa547053c854a",
    "610a7ec3578eac32d31697a757986026a213f61bb6a550cc59af398df5f36ca1",
    "7e5f0190a31eab2736d36726f8749d5006cd3b6c76da4d0faf85381fa09d7706",
    "c91f5fe776e8b6d72b9c405bb59fbfdf3f32955355b1f4ff01d7724d7bb5ca36",
    "48534e34b5eaa35e57d73e3b91c5b4cb49bc319b4b7ae283a5ae313f93f8f666",
    "deaf1c17ea9d1bdb52bcd4a11149b49373199a064b44bbac9b494dc0529a335d",
    "e8e852d105e7a6c493fd64aa7713eed117f7fbe6d648b1fe9415332501be08cd",
    "ff135fb14a7dc738b57df38aa1b9258d004b9ec9274de40cd972d4b7502ac59e",
    "6ea9daf0d8a9edbf6b811be1cf5c9d6dc4c2b1b9b86dd1c155d6a5ceece77212",
    "eaf895a34e0f1caa7a6d6a9100b8ab63707e6e543d97d1fed18d92295a12bacb",
    "d3288c96962cbe3c5c01b8e780e69077960af82a7ccbcd2ab76e70492fac9869",
    "f3dbce77526e5e2028a26d158b6efc0cae35bb83167e09538d995cf4b6efa0dd",
    "95d9565c355981108fd679cdcdb9137d20759e46141f4fa8d9fbb8101cc21eac",
    "62740182992dec11f28346ee7470f795dabf72f7277b27f4c8cca85af39ddac3",
    "0340e11c969499944d4117d0400cc9e263212347569a0fe0f86d4469946a805b",
)


CHANGES = (
    ("return int(not lam)", "return 2 * int(not lam)"),
    ("total += sign * chi", "total -= sign * chi"),
    ("v + m - i - 1 for i", "v + m - i for i"),
    ("h < w < t for w", "h <= w <= t for w"),
    ("k ** v * factorial(v)", "k ** v + factorial(v)"),
    ("q = [v + (j - i) * w", "q = [v + (j + i) * w"),
    ("acc[k] += mul * v", "acc[k] -= mul * v"),
    ("v // d for v in acc", "v // d + 1 for v in acc"),
    ("range(min(cap, n), 0, -1)", "range(min(cap, n), 1, -1)"),
    ("comb(m, t) for (_, m)", "1 for (_, m)"),
    ("acc[i + j] -= ways * u * v", "acc[i + j] += ways * u * v"),
    ("sum(bl) != sum(al)", "sum(bl) == sum(al)"),
    ("ways * u * v", "ways * u * (v + 1)"),
    ("len(a) + len(b) > n + 1", "len(a) + len(b) >= n + 1"),
    ("[k // d for k in f]", "[abs(k) // d for k in f]"),
    ("a != b for a, b", "a == b for a, b"),
    ("variations(m) - variations(p)", "variations(m) + variations(p)"),
    ("v * v >= u * w", "v * v <= u * w"),
    ("real(q), lc", "not real(q), lc"),
    ("i * c for i, c in enumerate(f)", "c for i, c in enumerate(f)"),
    ("if d[-1] == 0:", "if d[-1] <= 1:"),
    ("(0,) + wick(d[:-1])", "(1,) + wick(d[:-1])"),
    ("count * j)", "count * (j + 1))"),
    ("i - 2 - k), 1", "i - 2 - k), 2"),
    ("range(i - 1):", "range(i - 2):"),
    ("acc[j] += c * v", "acc[j] -= c * v"),
    ("w = prod(comb(i, s)", "w = 2 * prod(comb(i, s)"),
    ("p = [u - v for u, v", "p = [u + v for u, v"),
    ("tot += c", "tot -= c"),
    ("shifts.append(tot)", "shifts.append(tot + 1)"),
    ("factorial(d) * comb(n, d)", "factorial(d) + comb(n, d)"),
    ("p[j] += c * v", "p[j] -= c * v"),
)


def mutate():
    original = Path(__file__).read_bytes()
    head, tail = original.split(b"\nCHANGES = ", 1)
    with TemporaryDirectory() as target:
        path = Path(target).joinpath("test.py")
        for index, (old, new) in enumerate(CHANGES):
            old, new = old.encode(), new.encode()
            lines = head.splitlines(keepends=True)
            hits = [i for i, line in enumerate(lines) if old in line]
            check(len(hits) == 1, "anchor " + str(index))
            idx = hits[0]
            lines[idx] = lines[idx].replace(old, new, 1)
            altered = b"".join(lines) + b"\nCHANGES = " + tail
            check(sum(a != b for a, b in zip(original.splitlines(), altered.splitlines())) == 1, "one line")
            path.write_bytes(altered)
            opts = ["-O"] if sys.flags.optimize else []
            args = [sys.executable, "-B", "-S"] + opts + [str(path), "--probe"]
            proc = run(args, capture_output=True, timeout=10)
            ok_out = proc.stdout.startswith(b"REJECT: ") and proc.stdout.count(b"\n") == 1
            check(proc.returncode == 7 and ok_out and not proc.stderr, "survivor " + str(index))
    print("mathematical substitutions rejected:", len(CHANGES))


if __name__ == "__main__":
    try:
        args = sys.argv[1:]
        if args == ["--mutate"]:
            mutate()
        elif args == ["--probe"]:
            quick()
        elif args in ([], ["--full"], ["--exhaustive"]):
            quick()
            lim = 18 if args else 12
            full(lim)
            print("Exact characters, component counts, Sturm, hook and subdivision base: passed.")
            print("All unordered pairs through n =", lim, "; selected pairs through 20.")
        else:
            sys.exit(2)
    except ValueError as err:
        print("REJECT:", type(err).__name__, err)
        sys.exit(7)

