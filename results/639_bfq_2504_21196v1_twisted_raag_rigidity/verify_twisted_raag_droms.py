"""Finite checks for the proofs of satellite-free rigidity. All arithmetic is exact."""
import ast
import itertools as it
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def test(v, label):
    if not v:
        raise Failure(label)


def bits(x, n):
    return [i for i in range(n) if (x >> i) & 1]


def pairlist(n):
    return list(it.combinations(range(n), 2))


def decode(n, code):
    near = [0] * n
    inc = [0] * n
    for j, (a, b) in enumerate(pairlist(n)):
        e = (code >> (2 * j)) & 3
        if e:
            near[a] |= 1 << b
            near[b] |= 1 << a
        if e == 2:
            inc[b] |= 1 << a
        if e == 3:
            inc[a] |= 1 << b
    return near, inc


def signs(near, inc):
    return [s for s in range(1 << len(near))
            if all(not near[i] or bool(s & (1 << i)) == bool(t) for i, t in enumerate(inc))] if all(
        not t or t == near[i] for i, t in enumerate(inc)) else []


def fox(near, inc, s):
    n = len(near)
    rows = []
    for a, b in pairlist(n):
        if not near[a] & (1 << b):
            continue
        if inc[a] & (1 << b):
            a, b = b, a
        u = -1 if s & (1 << a) else 1
        v = -1 if s & (1 << b) else 1
        ent = 1 + u * v if inc[b] & (1 << a) else 1 - v
        rows.append((ent, u - 1))
    return all(x == 0 and y == 0 for x, y in rows)


def satellites(near, inc):
    return {(v, w) for w, heads in enumerate(inc) if heads for v, nb in enumerate(near)
            if v != w and nb and not (nb & (1 << w)) and (nb & ~near[w]) == 0}


def sat_slow(near, inc):
    n = len(near)
    result = set()
    for w in range(n):
        for v in range(n):
            nv = set(bits(near[v], n))
            nw = set(bits(near[w], n))
            if inc[w] and v != w and w not in nv and nv.intersection(nw) and nv.issubset(nw):
                result.add((v, w))
    return result


def tails(inc):
    t = 0
    for incoming in inc:
        t |= incoming
    return t


def cup(near, inc, x, y):
    z = 0
    for h, (a, b) in enumerate(pairlist(len(near))):
        if not near[a] & (1 << b):
            continue
        ax, bx = (x >> a) & 1, (x >> b) & 1
        ay, by = (y >> a) & 1, (y >> b) & 1
        val = (ax & by) ^ (ay & bx)
        if inc[b] & (1 << a):
            val ^= ax & ay
        if inc[a] & (1 << b):
            val ^= bx & by
        z |= val << h
    return z


def cup_words(near, inc, x, y):
    # Evaluate in upper triangular unipotent 3 x 3 matrices over F_2,
    # using the central obstruction to lifting the two characters.
    ans = 0
    for h, (a, b) in enumerate(pairlist(len(near))):
        if not near[a] & (1 << b):
            continue
        if inc[a] & (1 << b):
            a, b = b, a
        letters = ((a, 1), (b, 1), (a, 1 if inc[b] & (1 << a) else -1), (b, -1))
        p = q = r = 0
        for k, sign in letters:
            i, j = (x >> k) & 1, (y >> k) & 1
            r ^= (p & j) ^ (i & j if sign < 0 else 0)
            p ^= i
            q ^= j
        test((p, q) == (0, 0), "relator exponent")
        ans |= r << h
    return ans


def dominates(near, i, j):
    return (near[i] & ~(near[j] | (1 << j))) == 0


def alt(near, x, y):
    z = 0
    for h, (i, j) in enumerate(pairlist(len(near))):
        if near[i] & (1 << j):
            a = ((x >> i) & (y >> j)) ^ ((x >> j) & (y >> i))
            z |= (a & 1) << h
    return z


def change(x, cols):
    v = 0
    for i in bits(x, len(cols)):
        v ^= cols[i]
    return v


def rank(cols):
    piv = {}
    for x in cols:
        while x:
            k = x.bit_length() - 1
            if k not in piv:
                piv[k] = x
                break
            x ^= piv[k]
    return len(piv)


def permgraph(near, perm):
    out = [0] * len(near)
    for i, j in enumerate(perm):
        for k in bits(near[i], len(near)):
            out[j] |= 1 << perm[k]
    return out


def preserves(near, target, cols):
    return all(alt(target, cols[i], cols[j]) == 0 for i, j in pairlist(len(cols))
               if not near[i] & (1 << j))


def block_key(near, t, i):
    return tuple(j for j in range(len(near)) if not (((t >> i) ^ (t >> j)) & 1)
                 and dominates(near, i, j) and dominates(near, j, i))


def projectors(near, target, t, tt, cols):
    n = len(cols)
    invmap = {change(x, cols): x for x in range(1 << n)}
    blocks = sorted(set(block_key(target, tt, j) for j in range(n)))
    used = {b: 0 for b in blocks}
    perm = []
    for i in range(n):
        diag = []
        for b in blocks:
            # A E_ii A^{-1} on this diagonal block.
            mask = sum(1 << k for k in b)
            blockcols = [cols[i] & mask if invmap[1 << j] & (1 << i) else 0 for j in b]
            if rank(blockcols):
                diag.append(b)
        test(len(diag) == 1, "unique projector block")
        b = diag[0]
        j = b[used[b]]
        used[b] += 1
        perm.append(j)
        test(not (((t >> i) ^ (tt >> j)) & 1), "colored permutation")
        test(all(dominates(target, k, j) for k in bits(cols[i], n)), "factor support")
    test(permgraph(near, perm) == target, "factor permutation")


def cases():
    n, d = decode(3, 2 + 4 * 3 + 16)
    test(n == [6, 5, 3] and d == [4, 1, 0], "edge decode")
    test(signs(n, d) == [], "negative nonsink")
    n, d = decode(3, 2 + 4 * 2)
    test(signs(n, d) == [6], "special sign")
    test([s for s in range(8) if fox(n, d, s)] == [6], "fox star")
    test(satellites(n, d) == {(1, 2), (2, 1)}, "satellite twins")
    test(tails(d) == 1, "single origin")
    test(cup(n, d, 1, 1) == 3 and cup(n, d, 2, 2) == 0, "klein square")
    test(cup(n, d, 1, 2) == 1 and cup(n, d, 2, 1) == 1, "edge cup")
    test(cup(n, d, 2, 4) == 0, "nonedge cup")
    test(alt(n, 1, 1) == 0 and alt(n, 1, 4) == 2, "alternating layers")
    test(change(5, [3, 2, 5]) == 6, "linear image")
    test(rank([1, 2, 3, 4, 6]) == 3, "linear rank")
    # Order of pair slots: xy, xz, yz. 2 means low->high; 3 means high->low.
    forbidden = set()
    for xy, xz, yz in [(3, 2, 3), (3, 3, 3), (3, 1, 3), (1, 3, 1),
                       (1, 3, 3), (1, 3, 0), (2, 3, 0)]:
        near, inc = decode(3, xy + 4 * xz + 16 * yz)
        for perm in it.permutations(range(3)):
            forbidden.add((tuple(permgraph(near, perm)), tuple(permgraph(inc, perm))))
    for code in range(64):
        n, d = decode(3, code)
        test((not signs(n, d)) == ((tuple(n), tuple(d)) in forbidden), "seven forbidden configurations")
        test(signs(n, d) == [s for s in range(8) if fox(n, d, s)], "fox rows")
        for x, y in it.product(range(8), repeat=2):
            test(cup(n, d, x, y) == cup_words(n, d, x, y), "independent cup")
        for i, j in it.permutations(range(3), 2):
            cols = [1, 2, 4]
            cols[j] ^= 1 << i
            test(dominates(n, i, j) == preserves(n, n, cols), "nonedge derivation")
        if signs(n, d):
            test(satellites(n, d) == sat_slow(n, d), "satellite definition")
            t = tails(d)
            for x in range(8):
                test((cup(n, d, x, x) == 0) == (x & t == 0), "square kernel")
    test(permgraph([2, 5, 2], (2, 0, 1)) == [6, 1, 1], "relabel")
    projectors([0, 4, 2], [4, 0, 1], 0, 0, [2, 3, 5])


def matrices():
    count = 0
    for n in (2, 3):
        pairs = pairlist(n)
        gs = [decode(n, sum(1 << (2 * i) for i in bits(g, len(pairs))))[0] for g in range(1 << len(pairs))]
        mats = [a for a in it.product(range(1, 1 << n), repeat=n) if rank(a) == n]
        for near in gs:
            for target in gs:
                if sum(bin(x).count("1") for x in near) != sum(
                    bin(x).count("1") for x in target):
                    continue
                for cols in mats:
                    if not preserves(near, target, cols):
                        continue
                    for t in range(1 << n):
                        tt = 0
                        for j in bits(t, n):
                            tt |= cols[j]
                        if any((c & tt) != (c if t & (1 << j) else 0) for j, c in enumerate(cols)):
                            continue
                        projectors(near, target, t, tt, cols)
                        count += 1
    return count


def check_mark(near, inc, mask):
    n = len(near)
    src = tails(inc)
    sat = satellites(near, inc)
    test(sat == sat_slow(near, inc), "exact stars")
    iso = sum(1 << i for i, v in enumerate(near) if not v)
    for j in bits(mask, n):
        for i in range(n):
            if i == j or src & (1 << i) or iso & (1 << i):
                continue
            allowed = dominates(near, i, j)
            test(allowed == ((i, j) in sat), "satellite and shear")
    if not sat:
        for i, j in it.permutations(range(n), 2):
            if (src >> i ^ src >> j) & 1 or not dominates(near, i, j):
                continue
            new = mask ^ (1 << i) if mask & (1 << j) else mask
            test((new ^ mask) & ~iso == 0, "unmarked shear outside isolates")
    return not sat


def enumerate_marks(near):
    n = len(near)
    isolates = sum(1 << i for i, v in enumerate(near) if not v)
    for s in range(1 << n):
        if s & isolates or any(near[i] & s for i in bits(s, n)):
            continue
        yield s, [nb if s & (1 << i) else 0 for i, nb in enumerate(near)]


def samples():
    table = []
    for n in range(4, 11):
        pairs = pairlist(n)
        if n <= 5:
            grids = range(1 << len(pairs))
        else:
            grids = [sum(1 << i for i, (a, b) in enumerate(pairs) if pred(a, b))
                     for pred in (lambda a, b: b == a + 1,
                                  lambda a, b: b == a + 1 or (a == 0 and b == n - 1),
                                  lambda a, b: a < n // 2 <= b,
                                  lambda a, b: b - a in (1, 3),
                                  lambda a, b: a == 0 or b == a + 1)]
        total = free = 0
        for g in grids:
            near = decode(n, sum(1 << (2 * i) for i in bits(g, len(pairs))))[0]
            for mask, inc in enumerate_marks(near):
                total += 1
                free += int(check_mark(near, inc, mask))
        table.append((n, total, free))
    return table


def image_word(near, inc, word):
    # Signed RAAG trace with prefix sign changes; negative letters are encoded as -i-1.
    out = []
    twist = 0
    for l in word:
        i = abs(l) - 1
        sign = (l < 0) ^ bool(twist & (1 << i))
        t = ~i if sign else i + 1
        for j in range(len(out) - 1, -1, -1):
            b = abs(out[j]) - 1
            if i == b:
                if out[j] == -t:
                    out.pop(j)
                    break
                out.append(t)
                break
            if not near[i] & (1 << b):
                out.append(t)
                break
        else:
            out.append(t)
        twist ^= inc[i]
    return not out and not twist


def subst(word, imgs):
    out = []
    for a in word:
        t = imgs[abs(a) - 1]
        out.extend(t if a > 0 else [-i for i in reversed(t)])
    return out


def hom(near, inc, dest, imgs):
    for i, j in pairlist(len(near)):
        if not near[i] & (1 << j):
            continue
        if inc[i] & (1 << j):
            i, j = j, i
        a, b = i + 1, j + 1
        third = a if inc[j] & (1 << i) else -a
        if not image_word(near, dest, subst([a, b, third, -b], imgs)):
            return False
    return True


def nielsen():
    hits = checks = 0
    for g in range(64):
        near = decode(4, sum(1 << (2 * i) for i in bits(g, 6)))[0]
        masks = list(enumerate_marks(near))
        for s, d in masks:
            for z, e in masks:
                if s == z or tails(d) != tails(e):
                    continue
                for a, b in it.permutations(range(4), 2):
                    for sign, left in it.product((-1, 1), (False, True)):
                        f = [[i + 1] for i in range(4)]
                        h = [col[:] for col in f]
                        f[a].insert(0 if left else 1, sign * (b + 1))
                        h[a].insert(0 if left else 1, -sign * (b + 1))
                        checks += 1
                        if hom(near, d, e, f) and hom(near, e, d, h):
                            hits += 1
                            test(bool(satellites(near, d)), "no satellite-free Nielsen collision")
    return checks, hits


def ring_sample():
    # One P4; compare two nonisomorphic markings of equal abelianization.
    near = [2, 5, 10, 4]
    pairs = pairlist(4)
    def mark(s):
        return [v if s & (1 << i) else 0 for i, v in enumerate(near)]
    def is_distinct(s, z):
        return not any(permgraph(near, p) == near and sum(1 << p[i] for i in bits(s, 4)) == z
                       for p in it.permutations(range(4)))
    def valid(d, e, col):
        cross = {(i, j): cup(near, e, col[i], col[j]) for i, j in pairs}
        edge = {(i, j): v for (i, j), v in cross.items() if near[i] & (1 << j)}
        if rank(list(edge.values())) != len(edge):
            return False
        if any(v for ij, v in cross.items() if ij not in edge):
            return False
        for i in range(4):
            square = 0
            for j in range(4):
                if d[j] & (1 << i):
                    square ^= edge[min(i, j), max(i, j)]
            if square != cup(near, e, col[i], col[i]):
                return False
        return True
    # P4 with heads at vertex 1 or at endpoints {0,3} (zero-based):
    # two tails in each but mark cardinality differs. Both are special.
    s, z = 2, 9
    d, e = mark(s), mark(z)
    test(bin(tails(d)).count("1") == bin(tails(e)).count("1") and is_distinct(s, z), "P4 candidate")
    totals = [0, 0, 0]
    for col in it.product(range(1, 16), repeat=4):
        if rank(col) < 4:
            continue
        totals[0] += 1
        if valid(d, e, col):
            totals[1] += 1
            if change(s, col) == z:
                totals[2] += 1
    return tuple(totals)


def grade_audit():
    tests = inversions = 0
    for n in (3, 4):
        pairs = pairlist(n)
        for g in range(1 << len(pairs)):
            near = decode(n, sum(1 << (2 * i) for i in bits(g, len(pairs))))[0]
            for mask, inc in enumerate_marks(near):
                t = tails(inc)
                for i in range(n):
                    f = [[k + 1] for k in range(n)]
                    f[i][0] = -(i + 1)
                    test(hom(near, inc, inc, f), "inversion endomorphism")
                    test(subst(f[i], f) == [i + 1], "inverse endomorphism")
                    inversions += 1
                    for j in range(i, n):
                        k = ((t >> i) & 1) + ((t >> j) & 1)
                        allowed = sum(1 << h for h, (a, b) in enumerate(pairs)
                                      if ((t >> a) & 1) + ((t >> b) & 1) == k)
                        x, y = 1 << i, 1 << j
                        original = cup(near, inc, x, y)
                        test(original == cup_words(near, inc, x, y), "cup lift")
                        test((original & allowed) == alt(near, x, y), "graded tensor")
                        tests += 1
    return tests, inversions


def baseline():
    cases()
    for code in range(4096):
        n, d = decode(4, code)
        test(signs(n, d) == [s for s in range(16) if fox(n, d, s)], "4-vertex signs")
    audit = grade_audit()
    test(audit == (4174, 1687), "graded audit workload")
    print("graded basis checks and inversions: %s" % (audit,))
    p4 = ring_sample()
    test(p4 == (20160, 0, 0), "P4 ring orbit")
    print("P4 GL4/low-ring/sign-marked isomorphisms: %s" % (p4,))
    m = matrices()
    test(m == 2288, "projector workload")
    print("mixed4=4096; colored projector tests=%d" % m)
    batch = samples()
    expected = [(4, 400, 204), (5, 10289, 4624), (6, 84, 42), (7, 133, 67),
                (8, 205, 103), (9, 325, 159), (10, 505, 251)]
    test(batch == expected, "sampling totals")
    print("special/satellite-free by order: %s" % batch)
    x = nielsen()
    test(x == (19584, 1152), "Nielsen controls")
    print("two-sided signed left/right Nielsen: %s" % (x,))


# Mutation specifications are excluded from the modified source prefix.
MUT = [
    ("(code >> (2 * j)) & 3", "(code >> j) & 3"),
    ("near[a] |= 1 << b", "near[a] |= 1 << a"),
    ("near[b] |= 1 << a", "near[b] |= 1 << b"),
    ("if e == 2:", "if e == 1:"),
    ("if e == 3:", "if e == 1:"),
    ("not t or t == near[i]", "not t or t != near[i]"),
    ("== bool(t) for i, t", "!= bool(t) for i, t"),
    ("1 + u * v if inc", "1 - u * v if inc"),
    ("else 1 - v", "else 1 + v"),
    ("(ent, u - 1)", "(ent, u + 1)"),
    ("x == 0 and y == 0", "x == 0 or y == 0"),
    ("if heads for v, nb", "if not heads for v, nb"),
    ("if v != w and nb", "if v == w and nb"),
    ("(nb & ~near[w]) == 0", "(nb & near[w]) == 0"),
    ("t |= incoming", "t ^= incoming"),
    ("val = (ax & by) ^ (ay & bx)", "val = ax & by"),
    ("val ^= ax & ay", "val ^= bx & by"),
    ("val ^= bx & by", "val ^= ax & ay"),
    ("z |= val << h", "z |= val"),
    ("(p & j) ^ (i & j if sign < 0 else 0)", "(q & j) ^ (i & j if sign < 0 else 0)"),
    ("p ^= i", "p ^= j"),
    ("r ^= (p & j)", "r |= (p & j)"),
    ("(near[i] & ~(near[j] | (1 << j)))", "(near[j] & ~(near[i] | (1 << i)))"),
    ("z |= (a & 1) << h", "z |= (a & 1)"),
    ("v ^= cols[i]", "v |= cols[i]"),
    ("return len(piv)", "return len(piv) - 1"),
    ("out[j] |= 1 << perm[k]", "out[j] |= 1 << k"),
    ("rank(blockcols)", "not rank(blockcols)"),
]


def burn():
    path = Path(__file__)
    code = path.read_text(encoding="ascii")
    head, tail = code.split("# Mutation specifications", 1)
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (a, b) in enumerate(MUT):
            test(head.count(a) == 1, "nonunique mutation %d" % idx)
            p = Path(tmp).joinpath("mutated.py")
            p.write_bytes((head.replace(a, b, 1) + "# Mutation specifications" + tail).encode("ascii"))
            flags = []
            if sys.flags.dont_write_bytecode:
                flags.append("-B")
            if sys.flags.no_site:
                flags.append("-S")
            flags.extend(["-O"] * sys.flags.optimize)
            mode = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
            r = subprocess.run([sys.executable] + flags + [str(p), "--child", mode],
                               capture_output=True, timeout=12)
            test(r.returncode == 9 and r.stdout.startswith(b"math-rejection:") and not r.stderr,
                 "survivor or nonscientific rejection %d: %s" % (idx + 1, r.stdout))
    print("physical mathematical mutants rejected: %d" % len(MUT))


def run():
    if sys.argv[1:2] == ["--child"]:
        mode = "%d,%d,%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if mode != sys.argv[2]:
            return 8
        try:
            cases()
        except Failure as exc:
            print("math-rejection:" + str(exc))
            return 9
        return 0
    raw = Path(__file__).read_bytes()
    test(raw.isascii() and b"\r" not in raw and max(map(len, raw.splitlines())) <= 115, "file profile")
    test(not raw.startswith(b"#!") and raw.endswith(b"\n"), "file layout")
    for node in ast.walk(ast.parse(raw)):
        test(not isinstance(node, (ast.Assert, ast.Div)), "syntax profile")
        test(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "numeric profile")
    baseline()
    if sys.argv[1:] == ["--mutate"]:
        burn()
    print("PASS")
    return 0


if __name__ == "__main__":
    sys.exit(run())
