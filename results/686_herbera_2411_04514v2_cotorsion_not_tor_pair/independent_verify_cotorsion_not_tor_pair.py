"""Finite models over F_2. Polynomial and sequence windows have different endpoints."""
import itertools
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


def weight(x):
    return bin(x).count("1")


def bit(x, i):
    return (x >> i) & 1


def join(xs):
    y = 0
    for x in xs:
        y |= x
    return y


def badd(a, b):
    return a ^ b


def bmul(a, b):
    return a & b


def refine(a, n):
    return sum(3 << (2 * i) for i in range(n) if bit(a, i))


def baer(n):
    for top in range(1 << n):
        ideal = [a for a in range(1 << n) if (a & top) == a]
        for coeff in ideal:
            fs = [a & coeff for a in ideal]
            ext = join(fs)
            need(all((ext & a) == v for a, v in zip(ideal, fs)), "baer")


def regular():
    # Opens are upward closed subsets of a finite binary prefix tree.
    desc = [127, 26, 100, 8, 16, 32, 64]
    def interior(x):
        return sum(1 << i for i, d in enumerate(desc) if (x & d) == d)
    def closure(x):
        return sum(1 << i for i, d in enumerate(desc) if x & d)
    def ro(x):
        return interior(closure(x))
    opens = [x for x in range(128) if interior(x) == x]
    regs = [x for x in opens if ro(x) == x]
    need(len(opens) == 26 and len(regs) == 16, "tree")
    leaves = 120
    for a, b in itertools.product(regs, repeat=2):
        meet = a & b
        sup = ro(a | b)
        comp = interior(127 ^ a)
        need(meet in regs and sup in regs and comp in regs, "ro")
        need((sup & leaves) == ((a | b) & leaves), "ro")
        need((comp & a) == 0 and ro(comp | a) == 127, "ro")
        need((meet & leaves) == ((a & leaves) & (b & leaves)), "ro")
    # All families on an induced two-leaf tree, plus all triples on the larger tree.
    small = [a for a in regs if bit(a, 3) == bit(a, 4) and bit(a, 5) == bit(a, 6)]
    families = [xs for k in range(5) for xs in itertools.combinations(small, k)]
    for xs in families + list(itertools.combinations(regs, 3)):
        for a in regs:
            lhs = a & ro(join(xs))
            rhs = ro(join(a & x for x in xs))
            need(lhs == rhs, "family")
    return len(regs), len(families)


def boolean():
    for n in (1, 2, 3, 4):
        baer(n)
        for a in range(1 << n):
            diag = tuple(bit(a, i) for i in range(n))
            need(a == sum(x << i for i, x in enumerate(diag)), "diagonal")
            r = refine(a, n)
            need(weight(r) == 2 * weight(a), "refine")
            if a:
                left = r & -r
                need(0 < left < r and ((left & r) == left), "split")
            for b in range(1 << n):
                add, mul = badd(a, b), bmul(a, b)
                need(all(bit(add, i) == (bit(a, i) + bit(b, i)) % 2 for i in range(n)), "sum")
                need(all(bit(mul, i) == bit(a, i) * bit(b, i) for i in range(n)), "product")
                need(refine(add, n) == (r ^ refine(b, n)), "refine")


def coeffs(x, n, m):
    return tuple((x >> (j * n)) & ((1 << n) - 1) for j in range(m))


def rmul(a, b, n, m):
    aa, bb = coeffs(a, n, m), coeffs(b, n, m)
    out = [0] * m
    for i in range(m):
        for j in range(m - i):
            out[i + j] ^= aa[i] & bb[j]
    return sum(v << (k * n) for k, v in enumerate(out))


def fiber(a, n, m, i):
    return sum(bit(a, k * n + i) << k for k in range(m))


def pmul(a, b, m):
    p = 0
    for j in range(m):
        if bit(a, j):
            p ^= b << j
    return p % (1 << m)


def rings():
    pairs = 0
    for n, m in ((2, 3), (3, 2), (1, 4)):
        for a, b in itertools.product(range(1 << (n * m)), repeat=2):
            p = rmul(a, b, n, m)
            for i in range(n):
                x, y = (fiber(v, n, m, i) for v in (a, b))
                need(fiber(p, n, m, i) == pmul(x, y, m), "truncation")
            pairs += 1
    return pairs


def apply(cols, v):
    w = 0
    for i, c in enumerate(cols):
        if bit(v, i):
            w ^= c
    return w


def rank(cols):
    pivots = {}
    for col in cols:
        y = col
        while y:
            h = y.bit_length() - 1
            if h not in pivots:
                pivots[h] = y
                break
            y ^= pivots[h]
    return len(pivots)


def transpose(cols, m):
    return [sum(bit(c, i) << j for j, c in enumerate(cols)) for i in range(m)]


def shifts():
    for n, m in itertools.product((1, 2, 3), (1, 2, 3, 4)):
        mask = (1 << (n * m)) - 1
        coeff = (1 << n) - 1
        left = lambda w: w >> n
        right = lambda w: w << n
        ker = {w for w in range(1 << (n * (m + 1))) if left(w) == 0}
        need(ker == set(range(1 << n)), "kernel")
        for w in range(mask + 1):
            lift = right(w)
            need(left(lift) == w and (lift & coeff) == 0, "shift")
            need(coeffs(lift, n, m + 1) == (0,) + coeffs(w, n, m), "polynomial")
            product = rmul(1 << n, w, n, m + 1) if n == 1 else rmul(coeff << n, w, n, m + 1)
            need(lift == product, "polynomial")
        top = coeff << (n * (m - 1))
        need(rmul(coeff << n, top, n, m) == 0 and right(top) != 0, "endpoint")


def blocks(a, f):
    # Finite fiber F_2^d with arbitrary t=T, plus a genuinely polynomial-free summand.
    # For the free part, t: polys(deg<f) -> polys(deg<f+1) is rectangular.
    d = len(a)
    return list(a) + [1 << (d + i + 1) for i in range(f)]


def kernels(cols):
    return {x for x in range(1 << len(cols)) if not apply(cols, x)}


def independent(vectors):
    b = []
    for v in sorted(vectors):
        if rank(b + [v]) != len(b):
            b.append(v)
    return b


def mixed(a, f):
    t = blocks(a, f)
    d, n = len(a), len(t)
    cod = n + (1 if f else 0)
    k = kernels(t)
    kt = independent(k)
    need(len(k) == (1 << len(kt)) and all(v < 1 << d for v in k), "mixed")
    dual = transpose(t, cod)
    image = {apply(dual, u) for u in range(1 << cod)}
    ann = {v for v in range(1 << n) if not any(weight(v & w) % 2 for w in k)}
    need(image == ann, "annihilator")
    res = transpose(kt, n)
    restriction = {apply(res, v) for v in range(1 << n)}
    need(len(restriction) == (1 << len(kt)) and kernels(res) == image, "restriction")
    ext = n - rank(dual)
    # Independent free presentation: polynomial relations (t*Id-T) on finite generators,
    # no relations on the free generator. After Hom(-,F_2), t becomes zero.
    eval_relation = transpose(list(a), d) + ([0] if f else [])
    direct = d - rank(eval_relation)
    need(ext == direct and direct == len(kt), "ext")
    return len(kt)


def tor_fibers(tables, mults):
    # Tensor over the split Boolean ring: raw U (x over F_2) Y, then balance
    # by primitive idempotents, eliminating cross-fiber pairs.
    d = sum(map(len, tables))
    uids = [i for i, m in enumerate(mults) for _ in range(m)]
    yids = [i for i, mat in enumerate(tables) for _ in mat]
    raw = [(u, y) for u in range(len(uids)) for y in range(d)]
    ix = {p: k for k, p in enumerate(raw)}
    rel = [1 << ix[u, y] for u, y in raw if uids[u] != yids[y]]
    offs, pos = [], 0
    for mat in tables:
        offs.append(pos)
        pos += len(mat)
    boundary = []
    for u, y in raw:
        i = yids[y]
        j = y - offs[i]
        v = tables[i][j]
        w = sum(1 << ix[u, offs[i] + k] for k in range(len(tables[i])) if bit(v, k))
        boundary.append(w)
    tor = len(raw) - rank(rel + boundary)
    flat = sum(m * (len(T) - rank(T)) for m, T in zip(mults, tables))
    need(tor == flat, "tor")
    return tor


def paired_ext(a, b):
    # S=F_2 x F_2, E=S. Include polynomial-free fibers on BOTH sides with
    # different window sizes and a direct kernel computation on the combined object.
    t, v = blocks(a, 2), blocks(b, 1)
    cod = len(t) + 1
    combined = t + [x << cod for x in v]
    k = kernels(combined)
    # An S-map to E is a pair of independent dual-fiber maps, never cross terms.
    image_dim = rank(transpose(t, cod)) + rank(transpose(v, len(v) + 1))
    quotient_dim = len(t) + len(v) - image_dim
    present_dim = len(a) + len(b) - rank(transpose(a, len(a))) - rank(transpose(b, len(b)))
    need((1 << quotient_dim) == len(k) == (1 << present_dim), "split-ext")


def naturality(mats):
    maps = 0
    for a, b, f in itertools.product(mats, repeat=3):
        if any(apply(f, x) != apply(b, y) for x, y in zip(a, f)):
            continue
        maps += 1
        tf = transpose(f, 2)
        for v in range(4):
            pulled = apply(tf, v)
            for k in kernels(a):
                fk = apply(f, k)
                need(not apply(b, fk), "map-kernel")
                need(weight(pulled & k) % 2 == weight(v & fk) % 2, "natural")
    return maps


def modules():
    mats = list(itertools.product(range(4), repeat=2))
    mats += [(0, 1, 2), (1, 2, 4), (1,), (0,)]
    for a, f in itertools.product(mats, (0, 1, 3)):
        dim = mixed(a, f)
        cnt = sum(not apply(a, v) for v in range(1 << len(a)))
        need(cnt == 1 << dim, "local")
    total = 0
    for a, b in itertools.product(mats[:16], repeat=2):
        paired_ext(a, b)
        tabs = [a, b]
        fibres = [tor_fibers(tabs, (1, 0)), tor_fibers(tabs, (0, 1))]
        allu = tor_fibers(tabs, (1, 1))
        heavy = tor_fibers(tabs, (2, 1))
        need(allu == sum(fibres) and heavy == 2 * fibres[0] + fibres[1], "residue")
        if not any(fibres):
            need(all(len(kernels(T)) == 1 for T in tabs) and allu == 0, "detect")
        total += 1
    return len(mats) * 3, total, naturality(mats[:16])


def checks():
    tree, families = regular()
    boolean()
    pairs = rings()
    shifts()
    ext, tor, maps = modules()
    template = "PASS ro=%d families=%d ring_pairs=%d mixed=%d fiber_pairs=%d natural_maps=%d"
    return template % (tree, families, pairs, ext, tor, maps)


# Each replacement changes exactly one complete mathematical source line.
MUTATIONS = (
    ("y |= x", "y &= x", "baer"),
    ("return a ^ b", "return a | b", "sum"),
    ("return a & b", "return a ^ b", "product"),
    ("return sum(3 << (2 * i) for i in range(n) if bit(a, i))",
     "return sum(1 << (2 * i) for i in range(n) if bit(a, i))", "refine"),
    ("ext = join(fs)", "ext = 0", "baer"),
    ("return interior(closure(x))", "return interior(x)", "tree"),
    ("meet = a & b", "meet = a | b", "ro"),
    ("sup = ro(a | b)", "sup = a & b", "ro"),
    ("comp = interior(127 ^ a)", "comp = a", "ro"),
    ("lhs = a & ro(join(xs))", "lhs = a | ro(join(xs))", "family"),
    ("rhs = ro(join(a & x for x in xs))", "rhs = ro(join(a | x for x in xs))", "family"),
    ("diag = tuple(bit(a, i) for i in range(n))", "diag = tuple(bit(a, 0) for i in range(n))", "diagonal"),
    ("left = r & -r", "left = r", "split"),
    ("out[i + j] ^= aa[i] & bb[j]", "out[i + j] |= aa[i] & bb[j]", "truncation"),
    ("return p % (1 << m)", "return p", "truncation"),
    ("p ^= b << j", "p ^= b >> j", "truncation"),
    ("left = lambda w: w >> n", "left = lambda w: w >> (n + 1)", "kernel"),
    ("right = lambda w: w << n", "right = lambda w: w << (n + 1)", "shift"),
    ("top = coeff << (n * (m - 1))", "top = 0", "endpoint"),
    ("return list(a) + [1 << (d + i + 1) for i in range(f)]",
     "return list(a) + [0 for i in range(f)]", "mixed"),
    ("dual = transpose(t, cod)", "dual = [0] * cod", "annihilator"),
    ("res = transpose(kt, n)", "res = [0] * n", "restriction"),
    ("ext = n - rank(dual)", "ext = rank(dual)", "ext"),
    ("direct = d - rank(eval_relation)", "direct = d + rank(eval_relation)", "ext"),
    ("tor = len(raw) - rank(rel + boundary)", "tor = len(raw) - rank(boundary)", "tor"),
    ("flat = sum(m * (len(T) - rank(T)) for m, T in zip(mults, tables))",
     "flat = sum(m * rank(T) for m, T in zip(mults, tables))", "tor"),
    ("boundary.append(w)", "boundary.append(0)", "tor"),
    ("rel = [1 << ix[u, y] for u, y in raw if uids[u] != yids[y]]",
     "rel = [1 << ix[u, y] for u, y in raw if uids[u] == yids[y]]", "tor"),
)


def mode():
    return (int(sys.dont_write_bytecode), sys.flags.no_site, sys.flags.optimize)


def mutate():
    b, s, o = mode()
    flags = ["-B"] * b + ["-S"] * s + ["-O"] * o
    original = Path(__file__).read_bytes().decode("ascii").splitlines()
    if not (b and s):
        raise Mismatch("run mutation tests with -B -S")
    with tempfile.TemporaryDirectory(prefix="orthogonal-") as tmp:
        src = Path(tmp).joinpath("mutant.py")
        for old, new, reason in MUTATIONS:
            lines = list(original)
            ids = [i for i, line in enumerate(lines) if line.strip() == old]
            need(len(ids) == 1, "pattern " + old)
            i = ids[0]
            lines[i] = lines[i].replace(old, new)
            src.write_bytes(("\n".join(lines) + "\n").encode("ascii"))
            arg = ",".join(map(str, mode()))
            run = subprocess.run([sys.executable] + flags + [str(src), "--child", arg], capture_output=True)
            wanted = ("FAIL " + reason + "\n").encode("ascii")
            if (run.returncode, run.stdout, run.stderr) != (23, wanted, b""):
                raise Mismatch("mutant " + old + " got " + repr((run.returncode, run.stdout, run.stderr)))
    print("PASS mutations=%d matched-math-failures=%d child-mode=%s" % (
        len(MUTATIONS), len(MUTATIONS), ",".join(map(str, mode()))))


def main():
    args = sys.argv[1:]
    if args == ["--mutate"]:
        mutate()
    elif not args:
        print(checks())
    elif len(args) == 2 and args[0] == "--child":
        if args[1] != ",".join(map(str, mode())):
            return 24
        print(checks())
    else:
        return 2
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Mismatch as exc:
        print("FAIL", str(exc))
        sys.exit(23)
