"""Independent exact Hanoihedral audit. Run with -B -S [ -O ], optionally --mutate."""
import sys
import tempfile
import subprocess
from itertools import combinations, product
from pathlib import Path

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


class Failed(Exception):
    pass


def need(test, name):
    if not test:
        raise Failed(name)


def red(w):
    stack = []
    for t in w:
        if stack and stack[-1] == t:
            stack.pop()
        else:
            stack.append(t)
    return tuple(stack)


def comm(a, b):
    return red(a[::-1] + b[::-1] + a + b)


def portrait(w, d=5):
    perm, sections = [], []
    for start in range(d):
        pos, out = start, []
        for letter in w:
            if pos == letter:
                out.append(letter)
            pos = (2 * letter - pos) % d
        perm.append(pos)
        sections.append(red(out))
    return tuple(perm), tuple(sections)


def sig(w):
    p, b = 0, 0
    for j in w:
        for i in range(j + 1, 5):
            if (p >> i) & 1:
                b ^= 1 << (i * (i - 1) // 2 + j)
        p ^= 1 << j
    return p, b


def basis(rows):
    piv, keep = {}, []
    for t, vec in enumerate(rows):
        dep = 1 << t
        while vec:
            k = vec.bit_length() - 1
            if k not in piv:
                piv[k] = (vec, dep)
                keep.append(t)
                break
            value, mask = piv[k]
            vec ^= value
            dep ^= mask
    return piv, keep


def express(vec, piv):
    dep = 0
    while vec:
        k = vec.bit_length() - 1
        if k not in piv:
            return None
        a, b = piv[k]
        vec ^= a
        dep ^= b
    return dep


def pack(values, width):
    return sum(x << (width * t) for t, x in enumerate(values))


def offspine(d, expected):
    # Voltage sum of fundamental triangles in the star at 0.
    def edge(x, y):
        hits = [j for j in range(d) if j != x and (2 * j - x) % d == y]
        need(len(hits) == 1, "edge")
        return 1 << hits[0]
    star = [0] + [edge(0, z) for z in range(1, d)]
    cycles = [star[x] ^ star[y] ^ edge(x, y) for x, y in combinations(range(1, d), 2)]
    piv, _ = basis(cycles)
    need(len(piv) == expected, "loop rank")
    # Independent dual check: enumerate candidate sign assignments modulo overall sign.
    good = []
    for bits in range(0, 1 << d, 2):
        c = {}
        for x, y in combinations(range(d), 2):
            mid = (x + y) * ((d + 1) // 2) % d
            value = ((bits >> x) ^ (bits >> y)) & 1
            if c.setdefault(mid, value) != value:
                break
        else:
            good.append(pack([c[j] for j in range(d)], 1))
    need(len(set(good)) == 1 << (d - expected), "dual count")
    need(all(not (bin(v & c).count("1") % 2) for c in good for v in cycles), "dual vectors")
    if d == 3:
        need(set(cycles) == {7}, "three-peg control")
    # Test each transferred involution and its named failing diagonal, in both signs.
    for j in range(d):
        for p, q in combinations(range(d), 2):
            subs = {p: 1 << j, q: 1 << j}
            for s in (-1, 1):
                failed = [r for r in range(d) if sum((v >> ((r + s*x) % d)) & 1 for x, v in subs.items()) % 2]
                need(set(failed) == {(j-s*p) % d, (j-s*q) % d}, "transfer parity")
    return len(piv)


TABLE = """
05 05 02 00 00 02
0f 01 08 04 00 02
1b 01 00 10 08 02
12 01 00 00 01 12
0f 01 02 00 04 08
11 11 00 04 04 00
0c 01 01 00 0c 00
17 01 00 02 04 10
1b 01 02 08 10 00
0c 01 00 0c 00 01
03 03 00 08 08 00
1d 01 04 08 00 10
12 01 12 01 00 00
17 01 10 04 02 00
1d 01 10 00 08 04
09 09 10 00 00 10
""".strip().splitlines()
MINOR = [0, 1, 2, 3, 5, 6, 7, 9, 10, 11, 12, 15, 16, 17, 19, 20, 21, 24, 25, 26, 29, 30, 31, 35, 36, 37,
         40, 41, 42, 45, 49, 50, 51, 54, 55, 58, 59, 62, 63, 67, 68, 73, 74, 78, 79, 85, 90, 95, 96, 100,
         104, 111, 112, 119, 125, 126]
ID = tuple(range(5))


def roots():
    perms = [portrait((j,))[0] for j in ID]
    seen = {ID}
    nxt = [ID]
    edges = []
    for a in nxt:
        for j, p in enumerate(perms):
            b = tuple(p[i] for i in a)
            edges.append((a, j, b))
            if b not in seen:
                nxt.append(b)
                seen.add(b)
    need(len(seen) == 10, "root group")
    und = {tuple(sorted((a, b))) for a, _, b in edges}
    star = {e for e in und if ID in e or perms[0] in e}
    need(len(und) == 25 and len(star) == 9, "double star")
    words, chords = [], []
    for i, j in product(range(1, 5), repeat=2):
        a = perms[0]
        b = tuple(perms[i][k] for k in a)
        c = perms[j]
        link = next(k for row, k, end in edges if row == b and end == c)
        chords.append(tuple(sorted((b, c))))
        w = (0, i, link, j)
        need(link == (i + j) % 5 and portrait(w)[0] == ID, "fundamental cycle")
        words.append(w)
    need(set(chords) == und-star, "all chords")
    return words


def level_two(words):
    # All 25 vertices; direct word action compared with wreath recursion.
    def move(z, a):
        x, y = divmod(z, 5)
        if x == a:
            y = (2*a-y) % 5
        return 5*((2*a-x) % 5) + y
    seen, wave = {0}, [0]
    for z in wave:
        for a in ID:
            t = move(z, a)
            if t not in seen:
                seen.add(t)
                wave.append(t)
    need(len(seen) == 25, "level two orbit")
    gens = []
    for w in words:
        _, child = portrait(w)
        for z in range(25):
            t = z
            for a in w:
                t = move(t, a)
            x, y = divmod(z, 5)
            need(t == 5*x + portrait(child[x])[0][y], "two actions")
        gens.append(tuple(((-1)**len(h), portrait(h)[0][0]) for h in child))
    # Image of the root stabilizer in D10^5: enumerate its sign quotient,
    # then use Reidemeister-Schreier for its pure-translation kernel over F5.
    def mul(a, b):
        return tuple((s*t, (v*t+w) % 5) for (s, v), (t, w) in zip(a, b))
    def inv(a):
        return tuple((s, (-v*s) % 5) for s, v in a)
    unit = tuple((1, 0) for _ in ID)
    reps = {0: unit}
    queue = [0]
    trans = []
    for f in queue:
        for gen in gens:
            g = mul(reps[f], gen)
            signs = sum(1 << i for i, (s, _) in enumerate(g) if s == -1)
            if signs not in reps:
                reps[signs] = g
                queue.append(signs)
            h = mul(g, inv(reps[signs]))
            need(all(s == 1 for s, _ in h), "translation kernel")
            trans.append([v for _, v in h])
    piv = {}
    for row in trans:
        for j in ID:
            if row[j]:
                if j not in piv:
                    piv[j] = [v*pow(row[j], -1, 5) % 5 for v in row]
                    break
                row = [(v-row[j]*w) % 5 for v, w in zip(row, piv[j])]
    need(len(reps) == 16 and len(piv) == 5, "level two order")
    return 10 * len(reps) * 5**len(piv)


def single(x, h):
    return tuple(h if y == x else () for y in ID)


def trip(x, y):
    return () if x == y else ((3*(x+y)) % 5,)


def slot_letter(x, j):
    p = trip(x, j)
    return p + (j,) + p[::-1]


def single_comm(x, u, v):
    m = (3*(u+v)) % 5
    p = trip(x, u)
    word = (u, m, v, m)*2
    return red(p + word + p[::-1])


def check_lifts():
    for x, j in product(ID, repeat=2):
        perm, ch = portrait(slot_letter(x, j))
        need(perm[x] == x and ch[x] == (j,), "section surjection")
    for x, u, v in product(ID, repeat=3):
        if u == v:
            continue
        l = single_comm(x, u, v)
        h = comm((u,), (v,))
        need(sig(l)[0] == 0 and portrait(l) == (ID, single(x, h)), "single commutator")
        for j in ID:
            c = comm(l, slot_letter(x, j))
            need(sig(c) == (0, 0) and portrait(c) == (ID, single(x, comm(h, (j,)))), "triple lift")


def lift_even(x, h):
    # Sort a child's even-parity word. Each inversion swap contributes
    # prefix [i,j] prefix^-1 to old * new^-1, lifted rigidly at x.
    work = list(h)
    lift = []
    for end in reversed(range(1, len(work))):
        for k in range(end):
            i, j = work[k:k+2]
            if i <= j:
                continue
            p = tuple(a for t in work[:k] for a in slot_letter(x, t))
            lift.extend(p + single_comm(x, i, j) + p[::-1])
            work[k:k+2] = [j, i]
    need(not red(work), "even parity sorting")
    out = red(lift)
    need(portrait(out) == (ID, single(x, h)), "exact section lift")
    return out


def certificate(words):
    ps = []
    for n, w in enumerate(words):
        row = [sig(k)[0] for k in (w,) + portrait(w)[1]]
        need(row == list(bytes.fromhex(TABLE[n])), "published table " + str(n))
        ps.append(pack(row, 5))
    need(len(basis(ps)[0]) == 16, "six parities")
    rels = [w*2 for w in words] + [comm(a, b) for a, b in combinations(words, 2)]
    rows = []
    for w in rels:
        root, children = portrait(w)
        qb = [sig(t) for t in (w,) + children]
        need(root == ID and all(p == 0 for p, _ in qb), "six zero parities")
        rows.append(pack([b for _, b in qb], 10))
    need(len(rows) == 136, "candidate count")
    need([rows[i] for i in (0, 1, 3, 16)] == [0x802, 0x3f, 0x200000000000080, 0x100082d], "sentinels")
    piv, keep = basis(rows)
    need(keep == MINOR and set(piv) == set(range(4, 60)), "minor order")
    need(len(basis([rows[i] >> 4 for i in MINOR])[0]) == 56, "minor projection")
    # Solve annihilator from pivots, not by seeding with four known masks.
    null = []
    for i in range(4):
        z = 1 << i
        for k in sorted(piv):
            if bin(z & piv[k][0]).count("1") % 2:
                z |= 1 << k
        null.append(z)
    masks = [v & 1023 for v in null]
    need(masks == [0x3e1, 0x3d2, 0x314, 0x168], "orthogonal masks")
    need(all(z == pack([m]*6, 10) for m, z in zip(masks, null)), "repeated masks")
    annih = {x for x in range(1024) if all(bin(x & h).count("1") % 2 == 0 for h in masks)}
    need(annih == {x for x in range(1024) if express(x, piv) is not None}, "single block")
    ub, _ = basis(sorted(annih))
    need(len(ub) == 6 and len(annih) == 64, "U dimension")
    # Produce genuine free-word tree relators, not congruence quotients.
    out = []
    for b, _ in sorted(ub.values()):
        coeff = express(b, piv)
        w = red(a for n, r in enumerate(rels) if (coeff >> n) & 1 for a in r)
        root, child = portrait(w)
        need(root == ID and sig(w) == (0, b) and all(sig(q) == (0, 0) for q in child), "witness area")
        for x, h in enumerate(child):
            correction = lift_even(x, h[::-1])
            need(sig(correction) == (0, 0), "correction in gamma3")
            w = red(w + correction)
        need(portrait(w) == (ID, ((),)*5) and sig(w) == (0, b), "full relator")
        out.append((hex(b), len(w)))
    need([n for _, n in out] == [86, 78, 32, 40, 48, 28], "witness lengths")
    return masks, out


def audit():
    ranks = [offspine(d, r) for d, r in ((3, 1), (5, 5), (7, 7), (9, 9), (11, 11))]
    words = roots()
    order = level_two(words)
    check_lifts()
    masks, relators = certificate(words)
    print("off-spine ranks:", ranks)
    print("D5 level orders:", 10, order, "orbits:", 5, 25)
    print("16 cycles; area rank 56; dual", [hex(h) for h in masks])
    print("six true relators (area, reduced length):", relators)
    print("PASS")


def mutations():
    # Distinct physical programs, not monkeypatches. First 16 corrupt the supplied
    # certificate; the rest attack computations and independent acceptance oracles.
    src = Path(__file__).read_bytes()
    split = src.index(b"\ndef mutations():")
    front, tail = src[:split].decode("ascii"), src[split:]
    edits = [(row, "ff " + row[3:]) for row in TABLE]
    edits += [
        ("(2 * letter - pos)", "(2 * letter + pos)"),
        ("out.append(letter)", "out.append((letter+1) % d)"),
        ("p ^= 1 << j", "p |= 1 << j"),
        ("range(j + 1, 5)", "range(j + 2, 5)"),
        ("(width * t)", "(width * (t+1))"),
        ("1 << hits[0]", "1 << 0"),
        ("star[x] ^ star[y] ^ edge(x, y)", "star[x] ^ star[y]"),
        ("range(0, 1 << d, 2)", "range(0, 1 << d, 4)"),
        ("{7},", "{3},"),
        ("q: 1 << j", "q: 1 << ((j+1) % d)"),
        ("or perms[0] in e", "or perms[1] in e"),
        ("(2*a-y) % 5", "(2*a+y) % 5"),
        ("if x == a:", "if x != a:"),
        ("len(reps) == 16", "len(reps) == 8"),
        ("len(piv) == 5,", "len(piv) == 4,"),
        ("(3*(x+y)) % 5", "(2*(x+y)) % 5"),
        ("(3*(u+v)) % 5", "(2*(u+v)) % 5"),
        ("(u, m, v, m)*2", "(u, m, v, m)"),
        ("p + (j,) + p[::-1]", "p + (j,)"),
        ("comm(l, slot_letter(x, j))", "comm(l, (j,))"),
        ("b[::-1] + a + b", "b[::-1] + b + a"),
        ("rows[i] >> 4", "rows[i] >> 5"),
        ("len(rows) == 136", "len(rows) == 120"),
        ("range(4, 60)", "range(3, 59)"),
        ("0x200000000000080", "0x200000000000081"),
        ("0x100082d", "0x100082c"),
        ("[0x3e1, 0x3d2", "[0x3e0, 0x3d2"),
        ("0x314, 0x168", "0x314, 0x169"),
        ("pack([m]*6", "pack([m]*5"),
        ("len(annih) == 64", "len(annih) == 32"),
        ("enumerate(child):", "enumerate(child[1:]):"),
        ("lift_even(x, h[::-1])", "lift_even(x, h)"),
        ("p + single_comm(x, i, j) + p[::-1]", "single_comm(x, i, j)"),
        ("[86, 78, 32, 40, 48, 28]", "[86, 78, 32, 40, 48, 26]"),
    ]
    # tempfile follows TMPDIR, useful on hosts with a small default tmp volume.
    with tempfile.TemporaryDirectory(prefix="hanoi-audit-") as folder:
        for j, (before, after) in enumerate(edits):
            need(front.count(before) == 1, "mutation selector " + str(j))
            altered = front.replace(before, after).encode("ascii") + tail
            need(sum(x != y for x, y in zip(src.splitlines(), altered.splitlines())) == 1, "one line")
            target = Path(folder).joinpath("fault_%02d.py" % j)
            target.write_bytes(altered)
            need(target.read_bytes() == altered, "physical mutation")
            opts = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                opts.append("-O")
            proc = subprocess.run(opts + [str(target)], capture_output=True, timeout=60)
            need(proc.returncode == 1 and proc.stderr == b"" and proc.stdout.startswith(b"REFUSED:"),
                 "mutation not cleanly rejected %d: %r %r" % (j, proc.stdout[:120], proc.stderr[:120]))
    print("physical single-line faults rejected:", len(edits))


if __name__ == "__main__":
    try:
        need(sys.argv[1:] in ([], ["--mutate"]), "usage: [--mutate]")
        audit()
        if sys.argv[1:]:
            mutations()
    except Failed as exc:
        print("REFUSED:", exc)
        sys.exit(1)
