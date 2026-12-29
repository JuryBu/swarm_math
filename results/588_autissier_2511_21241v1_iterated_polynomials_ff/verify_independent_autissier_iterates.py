"""Independent finite checks of compositional powers. Tuples are low coefficient first."""
import collections
import itertools
import math
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
X = (0, 1)


class Bad(Exception):
    pass


def same(a, b, label):
    if a != b:
        raise Bad(label)


def binary_rem(a, b):
    while a and a.bit_length() >= b.bit_length():
        a ^= b << (a.bit_length() - b.bit_length())
    return a


def binary_mul(a, b):
    v = 0
    while b:
        if b & 1:
            v ^= a
        a <<= 1
        b >>= 1
    return v


def norm(v):
    v = list(v)
    while v and v[-1] == 0:
        v.pop()
    return tuple(v)


class Ring:
    def __init__(self, q):
        self.q = q
        self.p = 2 if q == 4 else q
        self.a = [[(i ^ j) if q == 4 else (i + j) % q for j in range(q)] for i in range(q)]
        self.m = [[binary_rem(binary_mul(i, j), 7) if q == 4 else i * j % q for j in range(q)] for i in range(q)]
        self.neg = [next(j for j in range(q) if self.a[i][j] == 0) for i in range(q)]
        self.inv = [None] + [next(j for j in range(1, q) if self.m[i][j] == 1) for i in range(1, q)]

    def plus(self, a, b):
        return norm(self.a[i][j] for i, j in itertools.zip_longest(a, b, fillvalue=0))

    def scale(self, c, a):
        return norm(self.m[c][i] for i in a)

    def times(self, a, b):
        if not a or not b:
            return ()
        v = [0] * (len(a) + len(b) - 1)
        for i, x in enumerate(a):
            if x:
                for j, y in enumerate(b):
                    v[i+j] = self.a[v[i+j]][self.m[x][y]]
        return norm(v)

    def comp(self, a, b):
        v = ()
        for c in reversed(a):
            v = self.plus(self.times(v, b), (c,))
        return v

    def iterate(self, a, r):
        v = X
        for j in range(r):
            v = self.comp(a, v)
        return v

    def rem(self, a, monic):
        v = list(a)
        for j in range(len(a) - len(monic), -1, -1):
            c = self.neg[v[j + len(monic) - 1]]
            for i, x in enumerate(monic):
                v[j+i] = self.a[v[j+i]][self.m[c][x]]
        return norm(v[:len(monic)-1])

    def powc(self, a, i):
        v = 1
        for j in range(i):
            v = self.m[v][a]
        return v

    def polys(self, n):
        for c in itertools.product(range(self.q), repeat=n):
            for a in range(1, self.q):
                yield c + (a,)


def hist(fibers):
    return collections.Counter(len(f) for f in fibers.values())


def sseries(n, r):
    return sum(n**j for j in range(r))  # M01


def mobius(a):
    v = 1
    for i in range(2, a+1):
        if a % i == 0:
            a //= i
            if a % i == 0:
                return 0  # M02
            v = -v  # M03
    return v


def mob_hist(q, n, r):
    cap = math.gcd(q-1, sseries(n, r))  # M04
    divs = [i for i in range(1, cap+1) if cap % i == 0]
    counts = {1: (q-1)*q**n}  # M05
    for m in divs[1:]:
        counts[m] = q*(q-1)*q**(n//m)  # M06
    h = {}
    for s in divs:
        w = sum(mobius(m//s)*counts[m] for m in divs if m % s == 0)
        same(w % s, 0, "Mobius divisibility")
        if w:
            h[s] = w//s  # M07
    return h


def tame_roots(R, f, r):
    n = len(f)-1
    inv = R.inv[R.m[n % R.p][f[n]]]
    b = R.m[R.neg[f[n-1]]][inv]  # M08
    g = R.plus(R.comp(f, (b, 1)), (R.neg[b],))  # M09
    same(g[n-1], 0, "centering")
    roots = set()
    for u in range(1, R.q):
        if R.powc(u, sseries(n, r)) != 1:
            continue
        if any(c and R.powc(u, n-i) != 1 for i, c in enumerate(g)):  # M10
            continue
        v = R.m[b][R.a[1][R.neg[u]]]  # M11
        roots.add(R.plus(R.scale(u, f), (v,)))
    return roots


def right(R, target, h, powers):
    n = len(h)-1
    work = target
    quot = [0]*(1+(len(work)-1)//n) if work else [0]
    while len(work) > 1:
        j, rem = divmod(len(work)-1, n)
        if rem:
            return None
        while len(powers) <= j:
            powers.append(R.times(powers[-1], h))
        c = R.m[work[-1]][R.inv[powers[j][-1]]]  # M12
        quot[j] = c  # M13
        z = R.plus(work, R.scale(R.neg[c], powers[j]))
        if len(z) >= len(work):
            raise Bad("triangular descent")
        work = z
    quot[0] = work[0] if work else 0  # M14
    return norm(quot)


def enumerate_right(R, target, n, r, cached):
    shifted = (0,) + target[1:]  # M15
    out = set()
    for mid in itertools.product(range(R.q), repeat=n-1):
        b = (0,) + mid + (1,)
        if R.rem(shifted, b):
            continue
        for a in range(1, R.q):
            for c in range(R.q):
                h = R.plus(R.scale(a, b), (c,))
                u = target
                powers = cached.setdefault(h, [(1,)])
                for j in range(r):  # M16
                    u = right(R, u, h, powers)
                    if u is None:
                        break
                if u == X:  # M17
                    out.add(h)
    return out


def affine_roots(R, t, r):
    roots = set()
    for a in range(1, R.q):
        if R.powc(a, r) != t[1]:
            continue
        s = 0
        for i in range(r):
            s = R.a[s][R.powc(a, i)]  # M18
        for b in range(R.q):
            if R.m[s][b] == t[0]:
                roots.add((b, a))
    return roots


def polynomial_audit(q, r, top, show):
    R = Ring(q)
    total = collections.Counter({1: q})
    same({R.iterate(norm([c]), r) for c in range(q)}, {norm([c]) for c in range(q)}, "constants")
    for n in range(1, top+1):
        F = collections.defaultdict(set)
        for f in R.polys(n):
            target = R.iterate(f, r)
            same(len(target)-1, n**r, "formal degree")
            F[target].add(f)
        h = hist(F)
        same(sum(k*v for k, v in h.items()), (q-1)*q**n, "inputs")
        cached = {}
        for t, fs in F.items():
            if n == 1:
                oracle = affine_roots(R, t, r)
            elif n % R.p == 0:
                oracle = enumerate_right(R, t, n, r, cached)
            else:
                oracle = tame_roots(R, next(iter(sorted(fs))), r)
            same(oracle, fs, "fiber q=%s n=%s r=%s" % (q, n, r))
        if n >= 2 and n % R.p:
            same(h, mob_hist(q, n, r), "exact-degree Mobius")
        total.update(h)
        size = sum(total.values())
        if r % R.p == 0:
            loss = (R.p-1)*q**(n//R.p+1)//R.p  # M19
            same(q**(n+1)-size >= loss, True, "translation loss")
        if show:
            print("q=%d d=%d r=%d images=%d fibers=%s" % (q, n, r, size, sorted(total.items())))
    return total


def binhasse(a, j):
    return sum(1 << (i-j) for i in range(j, a.bit_length()) if (a >> i) & 1 and (i & j) == j)  # M20


def bincomp(a, b):
    v = 0
    for i in range(a.bit_length()-1, -1, -1):
        v = binary_mul(v, b) ^ ((a >> i) & 1)
    return v


def jets():
    total = 0
    for d in (2, 3, 4):
        hs = [h for h in range(1 << d, 2 << d) if all(binary_rem(h, b) for b in range(2, 2 << (d//2)))]
        same(len(hs), {2: 1, 3: 2, 4: 3}[d], "irreducibles")
        for h in hs:
            seen = set()
            for a in range(1 << (3*d)):
                x = tuple(binary_rem(binhasse(a, j), h) for j in range(3))  # M21
                seen.add(x)
            same(len(seen), 1 << (3*d), "injective jet")
            cube = binary_mul(binary_mul(h, h), h)  # M22
            same([binary_rem(binhasse(cube, i), h) for i in range(3)], [0]*3, "jet factors")
            total += len(seen)
    return total


def wild_examples():
    R = Ring(4)
    target = (0, 1, 0, 0, 1)  # M23
    expect = {(0, 1, a) for a in (1, 2, 3)}  # M24
    same({f for f in R.polys(2) if R.iterate(f, 2) == target}, expect, "F4 squares")
    same(enumerate_right(R, target, 2, 2, {}), expect, "F4 right")
    for f in expect:
        twists = {R.plus(R.scale(a, f), (b,)) for a in range(1, 4) for b in range(4)}
        same(expect & twists, {f}, "no affine twist")
    f = 0b110001010  # M25
    h = 0b1011  # M26
    same([binary_rem(h, b) for b in (2, 3)], [1, 1], "irreducible cubic")
    same(binhasse(f, 1), binary_mul(h, h), "derivative")
    same(binary_rem(f, h), 2, "critical image")
    same(binary_rem(binhasse(f, 2), h), 5, "Hasse residue")
    same((bincomp(f, 3) ^ f).bit_length()-1, 6, "translation nonconstant")
    t = 2
    orbit = []
    for i in range(3):
        orbit.append(t)
        t = binary_rem(binary_mul(t, t), h)
    same((len(set(orbit)), t), (3, 2), "three conjugates")
    for t in orbit:
        same(binary_rem(bincomp(f, t), h), t, "critical fixed")
        d2 = binary_rem(bincomp(binhasse(f, 2), t), h)
        same((d2, d2 != 0), (binary_rem(binary_mul(t, t), h) ^ 1, True), "critical index")
    for e, d in [(2, 4), (4, 2)]:
        for b in range(1 << e, 2 << e):
            for a in range(1 << d, 2 << d):
                same(bincomp(a, b) == f, False, "no decomposition")
    square = bincomp(f, f)
    same([a for a in range(256, 512) if bincomp(a, a) == square], [f], "wild singleton square")


def translation(q, n, r, v):
    R = Ring(q)
    p = R.p
    z = (0, R.neg[R.powc(v, p-1)]) + (0,)*(p-2) + (1,)  # M27
    orbitmap = {}
    for c in itertools.product(range(q), repeat=n//p+1):
        f = R.plus(X, R.comp(c, z))  # M28
        tr = (v, 1)
        same(R.comp(f, tr), R.comp(tr, f), "commutation")
        orbitmap[f] = R.iterate(f, r)
    size = q**(n//p+1)
    same(len(orbitmap), size, "translation family")
    for f, val in orbitmap.items():
        orbit = {R.plus(f, (R.m[i][v],)) for i in range(p)}
        same(len(orbit), p, "free orbit")
        same({orbitmap[x] for x in orbit}, {val}, "common iterate")
    same(size-len(set(orbitmap.values())) >= size*(p-1)//p, True, "family deficit")



def fifth_characteristic():
    # Additional wild probes beyond the exhaustive grid. x^(5^r) admits only x^5 as normalized divisor.
    R = Ring(5)
    for r in (2, 3, 4):
        t = (0,)*(5**r) + (1,)
        got = enumerate_right(R, t, 5, r, {})
        expect = {(b, 0, 0, 0, 0, a) for b, a in affine_roots(R, X, r)}
        same(got, expect, "fifth-characteristic wild right quotients")


def bridge():
    # n=6, e=1, p=2, r=2,3; direct decomposition search and both rational affine maps.
    decomposed = set()
    for e, d in ((2, 3), (3, 2)):
        for b in range(1 << e, 2 << e):
            for a in range(1 << d, 2 << d):
                decomposed.add(bincomp(a, b))
    for r in (2, 3):
        classes = collections.defaultdict(set)
        for f in range(64, 128):
            v = 2
            for j in range(r):
                v = bincomp(f, v)
            classes[v].add(f)
        checked = 0
        for roots in classes.values():
            for f in roots - decomposed:
                predictions = set()
                for q in (f, f ^ 1):
                    L = 2
                    for j in range(r):
                        u = bincomp(q, L)
                        if u not in (f, f ^ 1):
                            break
                        L = 2 ^ u ^ f
                    else:
                        if L == 2:
                            predictions.add(q)
                same(predictions, roots, "BWZ affine chain bridge")
                checked += 1
        print("BWZ: q=2 n=6 r=%d indecomposables=%d" % (r, checked))

def fast():
    same([mobius(i) for i in (1, 2, 4, 6, 12)], [1, -1, 0, 1, 0], "Mobius unit")
    same(sseries(3, 4), 40, "geometric exponent")
    same(mob_hist(5, 3, 2), {1: 400, 2: 40, 4: 5}, "ternary-degree Mobius")
    wild_examples()
    same(jets(), 13376, "all binary jets")
    translation(3, 3, 3, 1)
    translation(4, 2, 2, 2)
    polynomial_audit(5, 2, 3, False)
    polynomial_audit(4, 2, 2, False)


MUT = {
    1: ("range(r)", "range(1, r)"),
    2: ("return 0", "return 1"),
    3: ("-v", "v"),
    4: ("q-1", "q"),
    5: ("q**n", "q**(n-1)"),
    6: ("n//m", "(n+1)//m"),
    7: ("w//s", "w"),
    8: ("R.neg[f[n-1]]", "f[n-1]"),
    9: ("R.neg[b]", "b"),
    10: ("n-i", "n+i"),
    11: ("R.neg[u]", "u"),
    12: ("R.inv[powers[j][-1]]", "powers[j][-1]"),
    13: ("= c", "= 0"),
    14: ("work[0]", "0"),
    15: ("(0,)", "(1,)"),
    16: ("range(r)", "range(r-1)"),
    17: ("== X", "== (1,)"),
    18: ("a, i", "a, i+1"),
    19: ("n//R.p+1", "n//R.p+2"),
    20: ("(i & j) == j", "(i & j) == 0"),
    21: ("range(3)", "range(2)"),
    22: ("binary_mul(binary_mul(h, h), h)", "binary_mul(h, h)"),
    23: ("0, 1, 0, 0, 1", "0, 0, 0, 0, 1"),
    24: ("(1, 2, 3)", "(1, 2)"),
    25: ("0b110001010", "0b110001000"),
    26: ("0b1011", "0b1101"),
    27: ("p-1", "p"),
    28: ("R.plus(X,", "R.plus((),"),
}


def mutate():
    original = Path(__file__).read_text(encoding="ascii")
    lines = original.splitlines(True)
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    flags += ["-O"] * sys.flags.optimize
    expected_mode = "%s,%s,%s" % (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
    killed = 0
    with tempfile.TemporaryDirectory() as folder:
        for key, (old, new) in MUT.items():
            tag = "# M%02d\n" % key
            hits = [i for i, line in enumerate(lines) if line.endswith(tag)]
            same(len(hits), 1, "mutation site")
            index = hits[0]
            same(lines[index].count(old), 1, "mutation operand")
            phys = lines[:]
            phys[index] = phys[index].replace(old, new)
            path = Path(folder).joinpath("changed_%02d.py" % key)
            path.write_bytes("".join(phys).encode("ascii"))
            proc = subprocess.run([sys.executable] + flags + [str(path), "--child", expected_mode],
                                  stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=90)
            if proc.returncode != 13 or not proc.stdout.startswith(b"FAIL: ") or proc.stderr:
                raise Bad("mutation %d survived or crashed: %s %r %r" %
                          (key, proc.returncode, proc.stdout[:90], proc.stderr[:160]))
            killed += 1
    print("physical mutations killed=%d total=%d child_status=13" % (killed, len(MUT)))


def main():
    if len(sys.argv) > 1 and sys.argv[1] == "--child":
        mode = "%s,%s,%s" % (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)
        if mode != sys.argv[2]:
            return 17
        fast()
        return 0
    fast()
    for q in (2, 3, 4, 5):
        for r in (2, 3, 4):
            polynomial_audit(q, r, 4 if q == 2 else 3, True)
    fifth_characteristic()
    bridge()
    translation(2, 6, 4, 1)
    translation(5, 5, 5, 2)
    print("independent formal fibers, translations, singleton, and 13376 jets: PASS")
    if sys.argv[1:] == ["--mutate"]:
        mutate()
    elif sys.argv[1:]:
        raise Bad("unexpected argument")
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Bad as exc:
        print("FAIL:", exc)
        sys.exit(13)
