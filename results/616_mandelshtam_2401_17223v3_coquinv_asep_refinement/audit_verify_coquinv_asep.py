"""Independent finite cross-check, exact after specialization; run without site packages."""
import ast
import itertools as it
import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from fractions import Fraction as R
from functools import lru_cache
from math import prod
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
Q, T = R(2, 7), R(3, 5)
Z = R(0)
ONE = R(1)


def eq(a, b, name):
    if a != b:
        raise ValueError("MISMATCH " + name)


def arc(v, c, y):
    return v < c < y or c < y < v or y < v < c  # M-circle:c < y < v=>y < c < v


@lru_cache(None)
def kernel(S, v, y, z, t):
    if v in S:
        return int(v == y)  # M-circle:v == y=>v != y
    s = sum(arc(v, c, y) for c in S)  # M-circle:for c in S=>for c in []
    C = R(1 - t, 1 - z * t ** len(S))  # M-circle:1 - t,=>1 + t,
    return C * z ** (y < v) * t ** s  # M-circle:y < v=>y > v


def circle(maxn):
    num = Counter()
    for n in range(2, maxn + 1):
        U = tuple(range(n))
        for m in range(2, n + 1):
            for svc in it.combinations(U, m):
                S = frozenset(svc)
                for u, v in it.permutations(U, 2):
                    for z, t in [(R(4, 7), R(2, 3)), (R(7, 3), R(5, 2))]:
                        for c, d in it.combinations(svc, 2):
                            def run(a, b):
                                p = kernel(S, a, c, z, t) * kernel(S - {c}, b, d, z, t)
                                p += kernel(S, a, d, z, t) * kernel(S - {d}, b, c, z, t)
                                return p
                            eq(run(u, v), run(v, u), "pair")
                            num["pair"] += 1
                            if u not in S and v not in S:
                                def W(a, b):
                                    # Independent circular enumeration of sites, including seam.
                                    seq = [(a + j) % n for j in range(1, n + 1)]
                                    return z ** (b < a) * t ** sum(i in S for i in seq[:seq.index(b)])
                                x = (c - u) % n < (d - u) % n
                                y = (c - v) % n < (d - v) % n
                                A, B = W(v, c) * W(u, d), W(v, d) * W(u, c)
                                if x == y:
                                    eq(A, B, "same scan")
                                num["equal" if x == y else "different"] += 1
                        if u not in S or v in S:
                            continue
                        for y in S - {u}:
                            alt = kernel(S, v, u, z, t) * kernel(S - {u}, u, y, z, t)
                            eq(kernel(S - {u}, v, y, z, t), kernel(S, v, y, z, t) + alt, "delayed")
                            num["inside" if arc(v, u, y) else "outside"] += 1
    if maxn >= 4:
        eq(set(num), {"pair", "equal", "different", "inside", "outside"}, "branches")
    return tuple(sorted(num.items()))


def words(alpha):
    hs = tuple(sorted((x for x in alpha if x), reverse=True))
    return [p for p in it.permutations([i for i, x in enumerate(alpha) if x])
            if tuple(alpha[i] for i in p) == hs]


def table(alpha):
    n = len(alpha)
    heights = sorted((x for x in alpha if x), reverse=True)
    poly = defaultdict(R)
    count = 0

    @lru_cache(None)
    def coeff(a, b, e, f, skip):
        des = int(a > b)  # M-small:a > b=>a < b
        nom = Q ** (e * des) * T ** skip * (1 - T)  # M-small:T ** skip=>T ** (skip + 1)
        return R(nom, 1 - Q ** e * T ** f)  # M-small:Q ** e * T ** f=>Q ** f * T ** e

    def extend(r, below, allsites, wt):
        nonlocal count
        width = sum(h >= r for h in heights)
        if not width:
            poly[tuple(allsites.count(i) for i in range(n))] += wt
            count += 1
            return
        for row in it.permutations(range(n), width):
            w = wt
            for j, a in enumerate(row):
                b = below[j]
                if heights[j] == r and j and heights[j - 1] == r and row[j - 1] > a:
                    break
                if a in below[j + 1:]:  # M-small:j + 1:=>j:
                    break
                if a == b:
                    continue
                # Complement of M's three queue-inversion cases (not a circular scanner).
                s = sum(not (a <= b < c or c < a <= b or b < c < a) for c in below[j + 1:])
                e = heights[j] - r + 1  # M-small:r + 1=>r + 2
                f = len(below) - j  # M-small:- j=>+ j
                w *= coeff(a, b, e, f, s)
            else:
                extend(r + 1, row, allsites + row, w)
    for bot in words(alpha):
        if any(heights[j - 1] == heights[j] == 1 and bot[j - 1] > bot[j] for j in range(1, len(bot))):
            continue
        extend(2, bot, bot, ONE)
    return dict(poly), count


def cmw(alpha):
    """Enumerate ball placements downward. Labels, not column identities, carried between levels."""
    n = len(alpha)
    H = max(alpha, default=0)
    if not H:
        return {(0,) * n: ONE}, 1
    bottom = tuple(i for i, label in enumerate(alpha) if label)
    sizes = [sum(x >= j for x in alpha) for j in range(1, H + 1)]
    choices = [[bottom]] + [list(it.combinations(range(n), k)) for k in sizes[1:]]
    poly, count = defaultdict(R), 0

    @lru_cache(None)
    def factor(e, f, idx, wraps):
        base = R((1 - T) * T ** idx, 1 - Q ** e * T ** f)  # M-small:T ** idx=>T ** (idx + 1)
        return base * (Q ** e if wraps else 1)  # M-small:if wraps else 1=>if not wraps else 1

    for rows in it.product(*choices):
        mon = tuple(sum(i in row for row in rows) for i in range(n))

        def layer(r, labels, wt):
            nonlocal count
            if r == 1:
                if tuple(labels.get(i, 0) for i in range(n)) == alpha:
                    poly[mon] += wt
                    count += 1
                return
            low = rows[r - 2]
            classes = sorted(set(labels.values()), reverse=True)

            def group(g, occupied, w):
                if g == len(classes):
                    out = {i: occupied.get(i, r - 1) for i in low}  # M-small:r - 1)=>r)
                    layer(r - 1, out, w)
                    return
                h = classes[g]
                arrivals = {i for i, k in labels.items() if k == h}
                free = set(low) - occupied.keys()
                vertical = arrivals & free  # M-small:arrivals & free=>set()
                curr = dict(occupied)
                curr.update((i, h) for i in vertical)
                loose = sorted(arrivals - vertical, reverse=True)
                e = h - r + 1  # M-small:h - r + 1=>h - r + 2

                def dispatch(j, used, subtotal):
                    if j == len(loose):
                        group(g + 1, used, subtotal)
                        return
                    a = loose[j]
                    service = sorted(set(low) - used.keys(), key=lambda i: (i - a) % n)
                    for idx, b in enumerate(service):
                        if r == 2 and alpha[b] != h:  # M-small:!= h=>== h
                            continue
                        take = dict(used)
                        take[b] = h  # M-small:= h=>= r - 1
                        p = factor(e, len(service), idx, b < a)  # M-small:len(service)=>len(service) + 1
                        dispatch(j + 1, take, subtotal * p)
                dispatch(0, curr, w)
            group(0, {}, wt)
        layer(H, dict.fromkeys(rows[-1], H), ONE)
    return dict(poly), count


def swap(seq, i):
    a = list(seq)
    j = (i + 1) % len(seq)
    a[i], a[j] = a[j], a[i]
    return tuple(a)



def groupcheck(alpha, ex=False):
    n = len(alpha)
    src = [alpha] if ex else sorted(set(it.permutations(alpha)))
    dest = set(src)
    for a in src:
        dest.add(a[-1:] + a[:-1])
        dest.update(swap(a, i) for i in range(n - 1) if a[i] >= a[i + 1])
    tab, ct, cq = {}, 0, 0
    for a in sorted(dest):
        p, k = table(a)
        other, l = cmw(a)
        eq(p, other, "table-queue coefficient")
        eq(bool(p), True, "positive support")
        tab[a] = p
        ct += k
        cq += l
        if a == tuple(sorted(a, reverse=True)):
            eq(p.get(a, 0), 1, "partition monic")
    rel = 0
    for a in src:
        # Equality of homogeneous polynomials via exact coefficient identities.
        p = tab[a]
        rot = tab[a[-1:] + a[:-1]]
        Rpoly = {m[1:] + m[:1]: c * Q ** m[0] for m, c in rot.items()}
        eq(Rpoly, {m: c * Q ** a[-1] for m, c in p.items()}, "rotation")  # M-small:Q ** a[-1]=>Q ** a[0]
        rel += 1
        for i in range(n - 1):
            if a[i] < a[i + 1]:
                continue
            target = tab[swap(a, i)]
            scale = T if a[i] == a[i + 1] else 1  # M-small:else 1=>else 2
            # Multiply the Hecke equation by x_i-x_{i+1}; compare coefficient dictionaries.
            residue = defaultdict(R)
            for m in set(p) | set(target) | {swap(k, i) for k in p}:
                g, sg = p.get(m, 0), p.get(swap(m, i), 0)
                base = T * g - scale * target.get(m, 0)  # M-small:T * g=>g
                l, r = list(m), list(m)
                l[i] += 1  # M-small:+= 1=>+= 2
                r[i + 1] += 1
                residue[tuple(l)] += base - T * (g - sg)  # M-small:base - T=>base + T
                residue[tuple(r)] += -base + g - sg  # M-small:-base + g - sg=>-base - g + sg
            eq(any(residue.values()), False, "Hecke")
            rel += 1
    return len(dest), ct, cq, rel


def formal_pairs(nmax):
    # In Z[z,t]: multiply each step by 1-z*t^m even if it is vertical. Polynomial as signed terms.
    @lru_cache(None)
    def numer(s, a, b, n):
        if a in s:
            return ((0, 0, 1), (1, len(s), -1)) if a == b else ()
        d = (b - a) % n
        skipped = sum(0 < (c - a) % n < d for c in s)
        wrap = int(a + d >= n)
        return ((wrap, skipped, 1), (wrap, skipped + 1, -1))

    checks = 0
    for n in range(2, nmax + 1):
        U = tuple(range(n))
        for m in range(2, n + 1):
            for ss in it.combinations(U, m):
                S = frozenset(ss)
                for a, b in it.combinations(U, 2):
                    for c, d in it.combinations(ss, 2):
                        res = Counter()
                        for u, v, sign in ((a, b, 1), (b, a, -1)):
                            for x, y in ((c, d), (d, c)):
                                for i, j, h in numer(S, u, x, n):
                                    for k, l, g in numer(S - {x}, v, y, n):
                                        res[i + k, j + l] += sign * h * g
                        eq(any(res.values()), False, "formal pair polynomial")
                        checks += 1
    return checks


def jack_example():
    # Check the nontrivial published integral Jack coefficient, M Example 6.2.
    # Shape (3,1); entries b,c in row 1, a in row 2, d in row 3. Fix content x_1^2*x_2*x_3.
    for k in (R(1, 3), R(5, 2), R(2)):
        H = Z
        for b, c, a, d in set(it.permutations((0, 0, 1, 2))):
            if b == c or a == c:
                continue
            w = ONE if a == b else R(1, 2 * k + 2)
            H += w * (ONE if a == d else R(1, k + 1))
        C = (2 * k + 2) * (k + 1)
        eq(C * H, 10 + 6 * k, "M Example 6.2")
    return 3

def jack():
    # Shape (2,1,0); independent closed forms for all three-state prefixes and leaves.
    x = (2, 3, 7)
    kappa = R(5, 3)
    X = sum(x)
    mass, edges = {(): ONE}, defaultdict(dict)
    leaves = {}
    H, proposals = Counter(), Counter()
    for k in range(3):
        for p in it.product(range(3), repeat=k):
            if p not in mass:
                continue
            for a in range(3):
                if k and a == p[-1]:  # M-jack:a == p[-1]=>a != p[-1]
                    continue
                nxt = p + (a,)
                nonvertical = k == 2 and a != p[0]
                retain = R(1, kappa + 2) if nonvertical else ONE  # M-jack:kappa + 2=>kappa + 3
                skip = int(nonvertical and arc(a, p[1], p[0]))
                w = x[a] * retain  # M-jack:x[a]=>x[(a + 1) % 3]
                forward = R(w, 1 + skip)  # M-jack:1 + skip=>2 + skip
                reverse = R(1, 1 + skip)  # M-jack:1 + skip=>1 + 2 * skip
                edges[p][nxt] = forward
                edges[nxt][p] = reverse
                m = prod(x[i] for i in nxt)
                if len(nxt) == 3 and nxt[0] != nxt[2]:
                    m = R(m * 3, 11)
                mass[nxt] = m
                eq(mass[p] * forward, m * reverse, "tree")
                if k == 2:
                    b, c = p
                    beta = tuple(2 if i == b else int(i == c) for i in range(3))
                    H[beta] += m
                    leaves[nxt] = m
    # Sum over all independent proposals, including rejected triples.
    for b, c, a in it.product(range(3), repeat=3):
        if b == c or a == c:  # M-jack:a == c=>a == b
            continue
        beta = tuple((b == i) * 2 + (c == i) for i in range(3))
        draw = R(x[b] * x[c] * x[a], X ** 3)  # M-jack:X ** 3=>X ** 2
        okay = ONE if a == b else R(1, kappa + 2)  # M-jack:a == b=>a != b
        eq(0 <= okay <= 1, True, "retention")
        proposals[beta] += draw * okay
    eq(set(H), set(it.permutations((2, 1, 0))), "ring irreducible support")
    num = 0
    for a in H:
        eq(proposals[a], R(H[a], X ** 3), "proposal marginal")
        for i in range(3):
            b = swap(a, i)
            rate = proposals[b]  # M-jack:proposals[b]=>proposals[a]
            eq(H[a] * rate, H[b] * proposals[a], "bond")
            num += 1
    # Schur complement of the exact generator, eliminating all nonterminal holding time.
    for p in sorted(set(mass) - set(leaves), key=lambda k: (-len(k), k)):
        out = edges.pop(p)
        lam = sum(out.values())
        for y in out:
            incoming = edges[y].pop(p)
            for z, v in out.items():
                if y != z:
                    adjust = R(incoming * v, lam)  # M-jack:incoming * v=>v * v
                    edges[y][z] = edges[y].get(z, 0) + adjust
    for a in leaves:
        eq(set(edges[a]), set(leaves) - {a}, "trace positive")
        for b, r in edges[a].items():
            eq(leaves[a] * r, leaves[b] * edges[b][a], "trace flux")
    # In the exact forward process w/(1+s) divided by 1/(1+s) equals w, not a jump-count law.
    eq(sum(H.values()), sum(leaves.values()), "trace mass")
    return len(mass), len(leaves), num, sum(H.values())


SHAPES = ((0, 0), (2, 1, 0), (2, 2, 0), (2, 1, 1, 0), (2, 2, 1, 0), (3, 1, 1, 0), (3, 3, 1, 0))
EXAMPLE = (0, 2, 3, 1, 0, 2, 1)


def example():
    got = {tuple(i + 1 for i in w) for w in words(EXAMPLE)}
    eq(got, {(3, 2, 6, 4, 7), (3, 6, 2, 4, 7), (3, 2, 6, 7, 4), (3, 6, 2, 7, 4)}, "Example 5.7 words")
    return groupcheck(EXAMPLE, True)


def testset(kind):
    if kind == "circle":
        circle(4)
    elif kind == "small":
        for shape in SHAPES[1:]:
            groupcheck(shape)
    elif kind == "jack":
        jack()
    else:
        raise RuntimeError("unknown test")


def mutations(data):
    killed = 0
    lines = data.decode("ascii").splitlines()
    for idx, line in enumerate(lines):
        marker = "  # " + "M-"
        if marker not in line:
            continue
        code, action = line.split(marker)
        kind, rep = action.split(":", 1)
        old, new = rep.split("=>")
        eq(code.count(old), 1, "unique change")
        change = list(lines)
        change[idx] = code.replace(old, new)
        mutated = ("\n".join(change) + "\n").encode("ascii")
        eq(sum(a != b for a, b in zip(lines, mutated.decode("ascii").splitlines())), 1, "single line")
        with tempfile.TemporaryDirectory() as tmp:
            dest = Path(tmp, "candidate.py")
            dest.write_bytes(mutated)
            args = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            cp = subprocess.run(args + [str(dest), "--witness", kind], capture_output=True)
            if cp.returncode != 1 or b"ValueError: MISMATCH " not in cp.stderr:
                raise RuntimeError("survivor or invalid kill: %d %s %s" % (idx + 1, kind, cp.stderr[-180:]))
            killed += 1
    eq(killed >= 30, True, "mutation coverage")
    print("physical single-line mathematical mutants killed:", killed)


def main():
    if len(sys.argv) == 3 and sys.argv[1] == "--witness":
        testset(sys.argv[2])
        return
    data = Path(__file__).read_bytes()
    eq(data.endswith(b"\n") and b"\r" not in data and data.isascii(), True, "ASCII LF")
    eq(max(map(len, data.splitlines())) <= 115 and not data.startswith(b"#!"), True, "source shape")
    forbidden = {"Div", "Assert"}
    eq(any(type(node).__name__ in forbidden for node in ast.walk(ast.parse(data))), False, "source grammar")
    if sys.argv[1:] == ["--mutate"]:
        mutations(data)
        return
    eq(sys.argv[1:], [], "arguments")
    print("two-arrival", circle(6), "formal identities", formal_pairs(6))
    for shape in SHAPES:
        print("shape", shape, "components/tableaux/CMW/qKZ", groupcheck(shape))
    print("Example 5.7 and qKZ neighbors", example(), "central counts", table(EXAMPLE)[1], cmw(EXAMPLE)[1])
    print("Jack prefixes/leaves/bonds/total", jack(), "M Example 6.2 specializations", jack_example())


if __name__ == "__main__":
    main()
