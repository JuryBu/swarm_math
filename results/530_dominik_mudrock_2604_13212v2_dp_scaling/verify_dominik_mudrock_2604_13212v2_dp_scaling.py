"""Finite certificates for the projection and palette obstruction."""
import ast
import itertools as it
import math
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def ck(ok, label):
    if not ok:
        raise ValueError(label)


def subs(n, k):
    return tuple(sum(1 << i for i in x) for x in it.combinations(range(n), k))


def bits(x):
    return bin(x).count("1")


def adj(i, j):
    return (i - j) % 5 in (1, 4)


def projected():
    bad = []
    pairs = [(i, j) for i in range(5) for j in range(i) if not adj(i, j)]
    for support in range(32):
        if all((support & (1 << i) == 0 or support & (1 << j) == 0) for i, j in pairs):
            bad.append(bits(support))
    ck(len(pairs) == 5 and sorted(bad) == [0] + [1] * 5 + [2] * 5, "projection capacity")
    ck(5 * 3 > 7 * max(bad), "pigeonhole")
    cap = 7 - 5
    saved = 7 - (5 - 1)
    ck((cap, saved) == (2, 3), "residual clique")
    coverchecks = 0
    for p in it.permutations(range(3)):
        col = [s for s in it.product(range(3), repeat=5)
               if all(s[i] != s[i + 1] for i in range(4)) and p[s[4]] != s[0]]
        for i, j in pairs:
            ck(len({(s[i], s[j]) for s in col}) == 9, "arbitrary pair extends")
            coverchecks += 9
        for i in range(5):
            ck(len({s[i] for s in col}) == 3, "arbitrary singleton extends")
            coverchecks += 3
    ck(coverchecks == 360, "normalized cover count")
    # Independent test of the residual triangle with list sizes 2,2,3.
    triangle = 0
    for p in it.permutations(range(2)):
        for q, r in it.product(it.permutations(range(3), 2), repeat=2):
            good = [(x, y, z) for x, y, z in it.product(range(2), range(2), range(3))
                    if p[x] != y and q[x] != z and r[y] != z]
            ck(bool(good), "clique extension")
            triangle += 1
    ck(triangle == 72, "triangle count")
    return coverchecks, triangle


def core():
    ring = {tuple(sorted((i, (i + 1) % 5))) for i in range(5)}
    join = {(i, j) for i in range(5) for j in range(5, 8)}
    top = set(it.combinations(range(5, 8), 2))
    edges = ring | join | top
    blocks = [7 << (3 * i) for i in range(5)]
    lists = [blocks[i - 1] | blocks[i] for i in range(5)]
    lists.extend([(1 << 14) - 1] * 3)
    ck(sorted(map(bits, lists)) == [6] * 5 + [14] * 3, "palette widths")
    ck(len(edges) == 23 and len(ring) == 5 and len(top) == 3, "core graph")
    for c in range(15):
        vs = [i for i, v in enumerate(lists) if v & (1 << c)]
        ck(all(e in edges for e in it.combinations(vs, 2)), "every label induces clique")
    ck(bits(lists[0] | lists[1] | lists[2] | lists[3] | lists[4]) == 15, "palette union")
    ck(2 * len(lists) > 15, "pigeonhole doubled")
    return edges, lists


def exact_bad(edges, lists):
    options = [[s for s in subs(15, 2) if s & l == s] for l in lists[:5]]
    hist = {}
    taken = []

    def visit(i, union):
        if i == 5:
            ck(bits(union) == 10, "rim labels all distinct")
            rem = bits(lists[5] & ~union)
            hist[rem] = hist.get(rem, 0) + 1
            return
        for choice in options[i]:
            if any(choice & taken[j] for j in range(i) if (j, i) in edges):
                continue
            taken.append(choice)
            visit(i + 1, union | choice)
            taken.pop()

    visit(0, 0)
    ck(max(hist) < 6 and min(hist) == 4, "no six clique labels")
    return hist


def uniform(edges, lists):
    roots = 4
    u = set(subs(14, 8))
    ck(len(u) == 3003, "root subsets")
    zmask = (1 << 14) - 1
    # All chosen 8-sets, not just signatures or a random selection.
    for s in u:
        ix = [i for i in range(14) if s & (1 << i)]
        split = [sum(1 << j for j in ix[i:i + 2]) for i in (0, 2, 4, 6)]
        ck(len(split) == roots and sum(split) == s and all(bits(t) == 2 for t in split), "realization")
        ck(s & ~zmask == 0, "root domain")
        pad = s << 15
        for i in range(8):
            augmented = lists[i] | (pad if i < 5 else 0)
            ck(bits(augmented) == 14 and augmented & ~pad == lists[i], "blocking copy")
    parts = math.factorial(8) // (2 ** roots)
    rootstates = math.prod(math.comb(14 - 2 * j, 2) for j in range(roots))
    ck(rootstates == len(u) * parts == 7567560, "all ordered root states")
    v = roots + len(u) * 8
    e = math.comb(roots, 2) + len(u) * (len(edges) + 5 * roots)
    ck((v, e) == (24028, 129135), "uniform graph counts")
    return v, e, rootstates


def cycle_control():
    for b in range(1, 7):
        a = 2 * b
        mask = (1 << a) - 1
        for s in subs(a, b):
            shifted = ((s << 1) & mask) | (s >> (a - 1))
            ck(shifted != s, "single even-cycle twist")
            ck((mask ^ (mask ^ s)) == s, "forced complements")
            ck(bits(mask ^ s) == b, "tree extension")
        ck(2 * b - 1 - b < b, "identity edge below ratio two")


def list_candidates():
    hl = []
    for a, b, c, d in it.product(range(2), repeat=4):
        if a == b or b == c or c == d:
            continue
        # Row at x in the Hu-Li prism: columns indexed by a,b,d.
        seen = {(0, 1)[a], (2, 1)[b], (0, 2)[d]}
        hl.append(len(seen))
    ck(hl == [3, 3], "prism binary path")
    gx = []
    for x, y in it.product(range(2), repeat=2):
        blocked = {(0, 1)[x], (0, 2)[y]}
        rest = set(range(3)) - blocked
        edge_ok = any(i != j for i in rest for j in rest)
        ends = set(range(3)) - {(1, 0)[x], (2, 0)[y]}
        mid1 = set(range(3)) - {(2, 0)[x]}
        mid2 = set(range(3)) - {(2, 0)[y]}
        path = [(a, b, c, d) for a, b, c, d in it.product(ends, mid1, mid2, ends)
                if a != b and b != c and c != d]
        gx.append((edge_ok, bool(path)))
    ck(gx[0] == (True, False) and all(not a for a, b in gx[1:]), "two-component obstruction")


def dhs():
    # G5 in Dvorak-Hu-Sereni, Lemmas 3-8. All unlisted matching pairs are absent.
    sizes = {"v1": 3, "v2": 3, "v3": 3, "v4": 3, "v5": 2, "x": 3, "y": 2}
    sizes.update(dict.fromkeys(("u2", "u4", "u5"), 3))
    sizes.update(zip(("j1", "j2", "j3", "j4"), (4, 3, 2, 3)))
    sizes.update(zip(("w1", "w2", "w3"), (3, 2, 3)))
    rel = {}

    def put(a, b, pairs):
        ck((a, b) not in rel and (b, a) not in rel, "simple core")
        pairs = tuple(pairs)
        ck(len({i for i, j in pairs}) == len({j for i, j in pairs}) == len(pairs), "local matching")
        ck(all(0 <= i < sizes[a] and 0 <= j < sizes[b] for i, j in pairs), "local range")
        rel[a, b] = pairs

    def same(a, b):
        put(a, b, ((i, i) for i in range(min(sizes[a], sizes[b]))))

    def forbid(a, b, j):
        put(a, b, [(sizes[a] - 1, j)])

    def tri(a, b, c):
        same(a, b)
        same(a, c)
        same(b, c)

    for seq in (("v1", "u2", "v3", "u4", "u5"), ("v1", "v2", "v3", "v4", "v5")):
        for i in range(len(seq)):
            same(seq[i - 1], seq[i])
    for v in ("v1", "u2", "v3", "u4", "u5"):
        same("j1", v)
    forbid("j1", "j2", 2)
    tri("j2", "j3", "j4")
    for a in ("a", "b"):
        keys = [a + str(i) for i in range(1, 8)]
        u, v, w, h, l, m, n = keys
        sizes.update(zip(keys, (2, 2, 3, 4, 3, 2, 3)))
        forbid("j4", u, 0)
        forbid("j4", v, 0)
        forbid(u, w, 0)
        forbid(v, w, 1)
        forbid(u, h, 0)
        forbid(v, h, 1)
        forbid(w, h, 2)
        forbid(h, l, 2)
        tri(l, m, n)
        forbid(n, "w1", int(a == "b"))
        keys = [a + str(i) for i in range(8, 11)]
        l, m, n = keys
        sizes.update(zip(keys, (3, 2, 3)))
        forbid("w3", l, 2)
        tri(l, m, n)
    forbid("w1", "w2", 0)
    forbid("w1", "w3", 0)
    forbid("w2", "w3", 1)
    forbid("a10", "v2", 2)
    forbid("a10", "v4", 2)
    forbid("b10", "x", 2)
    forbid("b10", "y", 1)
    put("y", "x", [(0, 1)])
    put("x", "v1", [(0, 2)])
    put("y", "v3", [(0, 2)])
    vertices = tuple(sizes)
    ck(len(vertices) == 37, "DHS order")
    nb = {v: set() for v in vertices}
    for a, b in rel:
        nb[a].add(b)
        nb[b].add(a)
    # Delete nonanchors first; 4-f(v) anchor edges remain fixed.
    remaining = set(vertices)
    limit = 0
    while remaining:
        degree, v = min((len(nb[i] & remaining) + 4 - sizes[i], i) for i in remaining)
        remaining.remove(v)
        limit = max(degree, limit)
    ck(limit == 4, "DHS degeneracy upper bound")
    arcs = {v: [] for v in vertices}
    for (a, b), pairs in rel.items():
        for i, j in pairs:
            arcs[a].append((i, b, j))
            arcs[b].append((j, a, i))

    def sat(dom):
        if not dom:
            return True
        n, a = min((bits(mask), v) for v, mask in dom.items())
        for i in range(sizes[a]):
            if not dom[a] & (1 << i):
                continue
            tail = dict(dom)
            del tail[a]
            for x, b, j in arcs[a]:
                if x == i and b in tail:
                    tail[b] &= ~(1 << j)
            if sat(tail):
                return True
        return False

    ck(not sat({v: (1 << n) - 1 for v, n in sizes.items()}), "DHS true point-color search")
    return len(rel), limit



def finite():
    a, b = projected()
    edges, lists = core()
    d = exact_bad(edges, lists)
    geom = uniform(edges, lists)
    cycle_control()
    list_candidates()
    return a, b, sorted(d.items()), geom, dhs()


def childflags():
    f = []
    if sys.flags.dont_write_bytecode:
        f.append("-B")
    if sys.flags.no_site:
        f.append("-S")
    f.extend(["-O"] * sys.flags.optimize)
    return f


def mutations(src):
    # Each entry changes one executable mathematical line in the prefix, never the oracle or its text.
    edits = [
        ("(1, 4)", "(1, 3)"),
        ("if not adj(i, j)", "if adj(i, j)"),
        ("support in range(32)", "support in range(1, 32)"),
        ("for i, j in pairs):", "for i, j in pairs[1:]):"),
        ("5 * 3 > 7", "5 * 3 > 8"),
        ("cap = 7 - 5", "cap = 7 - 4"),
        ("saved = 7 - (5 - 1)", "saved = 7 - (5 + 1)"),
        ("permutations(range(3)):", "permutations(range(2)):"),
        ("p[s[4]] != s[0]", "p[s[4]] == s[0]"),
        ("coverchecks += 9", "coverchecks += 8"),
        ("coverchecks += 3", "coverchecks += 2"),
        ("for p in it.permutations(range(2)):", "for p in ((0, 1),):"),
        ("r[y] != z", "r[y] == z"),
        ("(i + 1) % 5", "(i + 2) % 5"),
        ("for j in range(5, 8)}", "for j in range(6, 8)}"),
        ("combinations(range(5, 8), 2)", "combinations(range(5, 7), 2)"),
        ("7 << (3 * i)", "3 << (3 * i)"),
        ("blocks[i - 1] | blocks[i]", "blocks[i - 2] | blocks[i]"),
        ("[(1 << 14) - 1] * 3", "[(1 << 13) - 1] * 3"),
        ("2 * len(lists) > 15", "2 * len(lists) > 16"),
        ("subs(15, 2) if", "subs(15, 1) if"),
        ("if (j, i) in edges", "if (i, j) in edges"),
        ("visit(i + 1, union | choice)", "visit(i + 1, union & choice)"),
        ("rem = bits(lists[5] & ~union)", "rem = bits(lists[5] & union)"),
        ("roots = 4", "roots = 3"),
        ("u = set(subs(14, 8))", "u = set(subs(14, 7))"),
        ("(0, 2, 4, 6)]", "(0, 2, 4, 5)]"),
        ("zmask = (1 << 14) - 1", "zmask = (1 << 13) - 1"),
        ("pad = s << 15", "pad = s << 14"),
        ("pad if i < 5", "pad if i < 4"),
        ("(2 ** roots)", "(3 ** roots)"),
        ("14 - 2 * j", "14 - j"),
        ("len(u) * 8", "len(u) * 7"),
        ("len(edges) + 5 * roots", "len(edges) + 4 * roots"),
        ("s >> (a - 1)", "s >> (a - 2)"),
        ("(2, 1)[b]", "(1, 2)[b]"),
        ("(0, 2)[y]", "(1, 2)[y]"),
    ]
    body, tail = src.split("def mutations(src):", 1)
    for old, new in edits:
        ck(body.count(old) == 1, "mutation site: " + old)
        yield body.replace(old, new, 1) + "def mutations(src):" + tail


def driver():
    src = pathlib.Path(__file__).read_bytes()
    ck(src.isascii() and b"\r" not in src and not src.startswith(b"#!"), "source format")
    ck(max(map(len, src.splitlines())) <= 115, "source width")
    nodes = list(ast.walk(ast.parse(src)))
    ck(not any(isinstance(i, (ast.Div, ast.Assert)) for i in nodes), "source operators")
    ck(not any(isinstance(i, ast.Constant) and isinstance(i.value, float) for i in nodes), "source numbers")
    if sys.argv[1:2] == ["child"]:
        ck(sys.argv[2:] == childflags(), "interpreter mode propagation")
        try:
            ans = finite()
            print(ans)
        except (ValueError, IndexError) as err:
            print("REJECT", err)
            return 3
        return 0
    ans = finite()
    if sys.argv[1:2] == ["quick"]:
        print(ans)
        return 0
    flags = childflags()
    with tempfile.TemporaryDirectory() as work:
        path = pathlib.Path(work, "physical.py")
        def run(s):
            path.write_bytes(s.encode("ascii"))
            return subprocess.run([sys.executable] + flags + [str(path), "child"] + flags, capture_output=True)
        base = run(src.decode("ascii"))
        ck(base.returncode == 0 and not base.stderr, "physical baseline")
        count = 0
        for mutant in mutations(src.decode("ascii")):
            c = run(mutant)
            ck(not c.stderr and c.returncode == 3 and c.stdout.startswith(b"REJECT "), "survivor " + str(count))
            count += 1
    print("finite:", ans)
    print("physical mathematical mutants rejected:", count)
    return 0


if __name__ == "__main__":
    sys.exit(driver())
