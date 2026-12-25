import subprocess
import sys
import tempfile
from collections import Counter, defaultdict
from itertools import combinations, permutations
from pathlib import Path


class Refuted(Exception):
    pass


def ck(flag, label):
    if not flag:
        raise Refuted(label)


def popcount(x):
    return bin(x).count("1")


def topbits(m):
    return tuple(i for i in range(m.bit_length()) if (m >> i) & 1)


def smith(matrix):
    a = [list(row) for row in matrix]
    out = []
    while a and a[0]:
        nz = [(abs(x), i, j) for i, row in enumerate(a) for j, x in enumerate(row) if x]
        if not nz:
            break
        _, i, j = min(nz)
        a[0], a[i] = a[i], a[0]
        for row in a:
            row[0], row[j] = row[j], row[0]
        if a[0][0] < 0:
            a[0] = [-x for x in a[0]]
        v = a[0][0]
        again = False
        for i in range(1, len(a)):
            q, r = divmod(a[i][0], v)
            a[i] = [x - q * y for x, y in zip(a[i], a[0])]
            again |= bool(r)
        if again:
            continue
        for j in range(1, len(a[0])):
            q, r = divmod(a[0][j], v)
            for row in a:
                row[j] -= q * row[0]
            again |= bool(r)
        if again:
            continue
        i = next((i for i, row in enumerate(a[1:], 1) if any(x % v for x in row[1:])), None)
        if i is not None:
            a[0] = [x + y for x, y in zip(a[0], a[i])]
            continue
        out.append(v)
        a = [row[1:] for row in a[1:]]
    return out


def boundary(n, edges, b):
    active = topbits(b)
    loc = {v: i for i, v in enumerate(active)}
    ans = {}
    for h, (u, v) in enumerate(edges):
        e = n + h
        if u not in loc or v not in loc or e in loc:
            continue
        sign = loc[u] + loc[v] - 1 + sum(z < e for z in active) - 2
        target = b ^ (1 << u) ^ (1 << v) ^ (1 << e)
        ans[target] = -1 if sign % 2 else 1
    return ans


def direct_boundary(n, edges, b):
    vertices = list(topbits(b))
    out = {}
    for i, j in combinations(range(len(vertices)), 2):
        pair = vertices[i], vertices[j]
        if pair not in edges:
            continue
        z = n + edges.index(pair)
        if z in vertices:
            continue
        rest = [z] + [v for k, v in enumerate(vertices) if k not in (i, j)]
        inv = sum(u > v for k, u in enumerate(rest) for v in rest[k + 1:])
        out[sum(1 << u for u in rest)] = -1 if (i + j - 1 + inv) % 2 else 1
    return out


def graph_homology(n, edges, only=None):
    blocks = defaultdict(lambda: defaultdict(list))
    bounds = {}
    for b in range(1 << (n + len(edges))):
        w = [(b >> i) & 1 for i in range(n)]
        for j, (u, v) in enumerate(edges):
            if (b >> (n + j)) & 1:
                w[u] += 1
                w[v] += 1
        w = tuple(w)
        if only is not None and w != only:
            continue
        blocks[w][popcount(b)].append(b)
        bounds[b] = boundary(n, edges, b)
    answer = {}
    for w, degrees in blocks.items():
        data = {}
        for k, cols in tuple(degrees.items()):
            rows = degrees.get(k - 1, [])
            ri = {b: i for i, b in enumerate(rows)}
            a = [[0] * len(cols) for _ in rows]
            for j, b in enumerate(cols):
                sq = Counter()
                for v, s in bounds[b].items():
                    ck(v in ri, "weight")
                    a[ri[v]][j] = s
                    for z, t in bounds[v].items():
                        sq[z] += s * t
                ck(not any(sq.values()), "square")
            data[k] = smith(a)
        hs = []
        for k in sorted(degrees):
            upper = data.get(k + 1, [])
            rank = len(degrees[k]) - len(data[k]) - len(upper)
            tors = tuple(i for i in upper if i > 1)
            ck(rank >= 0, "rank")
            if rank or tors:
                hs.append((k, rank, tors))
        answer[w] = hs
    return answer


def reps(n):
    edges = list(combinations(range(n), 2))
    used = set()
    for mask in range(1 << len(edges)):
        if mask in used:
            continue
        ee = [e for i, e in enumerate(edges) if mask & (1 << i)]
        for p in permutations(range(n)):
            used.add(sum(1 << edges.index(tuple(sorted((p[i], p[j])))) for i, j in ee))
        yield mask, ee


def graph_survey(n):
    rows = []
    for mask, e in reps(n):
        tab = graph_homology(n, e)
        bad = [(w, h) for w, h in tab.items() if sum(bool(r) for k, r, t in h) >= 2]
        tors = Counter(t for h in tab.values() for k, r, ts in h for t in ts)
        rows.append((mask, len(tab), sum(r for h in tab.values() for k, r, t in h), len(bad), dict(tors)))
    return rows


def quick_checks():
    ck(topbits(0) == () and topbits(21) == (0, 2, 4), "mask")
    ck(smith([[1, 1, 0], [1, 0, 1], [0, 1, 1]]) == [1, 1, 2], "det2")
    ck(smith([[2, 0], [0, 3]]) == [1, 6], "coprime")
    ck(smith([[-3, 1], [0, 2], [0, 4]]) == [1, 6], "rectangular")
    edges = list(combinations(range(4), 2))
    for b in range(1 << 10):
        ck(boundary(4, edges, b) == direct_boundary(4, edges, b), "bracket_sign")
    ck(graph_homology(4, edges, (1, 2, 2, 2)).get((1, 2, 2, 2)) == [(4, 1, (3,))], "k4_1222")
    ck(graph_homology(4, edges, (3, 2, 2, 2)).get((3, 2, 2, 2)) == [(5, 0, (3,)), (6, 1, ())], "k4_3222")
    claw = [(0, 1), (0, 2), (0, 3)]
    ck(graph_homology(4, claw, (2, 1, 1, 1)).get((2, 1, 1, 1)) == [(3, 0, (2,))], "claw_torsion")
    ck(len(list(reps(3))) == 4 and len(list(reps(4))) == 11, "orbits")


def full_checks():
    for m in range(3, 6):
        cyc = [(i, i + 1) for i in range(m - 1)] + [(0, m - 1)]
        for n, ee in ((m, cyc), (m + 1, cyc + [(0, m)])):
            h = graph_homology(n, sorted(ee))
            ck(all(len(v) <= 1 for v in h.values()), "tadpole_integral_degree")
            ck(all(not ts or (not r and ts == (2,)) for v in h.values() for k, r, ts in v), "tadpole_property_u")
    for a, b, w in [(3, 3, (3, 1, 1, 1, 1)), (3, 4, (3, 1, 1, 2, 1, 2)), (4, 4, (2, 2, 1, 1, 2, 1, 1))]:
        circles = [list(range(a)), [0] + list(range(a, a + b - 1))]
        e = sorted(tuple(sorted(z)) for c in circles for z in zip(c, c[1:] + c[:1]))
        ck(len(graph_homology(a + b - 1, e, w)[w]) == 2, "bouquet_non_granular")
    rows4 = graph_survey(4)
    ck(len(rows4) == 11 and not any(r[3] for r in rows4), "order4_all_rational")
    ck([(r[0], r[4]) for r in rows4 if r[4]] == [(7, {2: 1}), (31, {3: 2}), (63, {3: 8})], "order4_torsion")
    rows5 = graph_survey(5)
    bad5 = [r[0] for r in rows5 if r[3]]
    ck(len(rows5) == 34 and bad5 == [126, 127, 207, 254, 255, 495, 511, 1023], "order5_eight_obstructions")


def mutations():
    return [
        ("topbits", "if (m >> i) & 1", "if not ((m >> i) & 1)"),
        ("topbits", "range(m.bit_length())", "range(max(0, m.bit_length() - 1))"),
        ("smith", "out.append(v)", "out.append(1)"),
        ("boundary", "loc[u] + loc[v] - 1", "loc[u] + loc[v]"),
        ("boundary", "if sign % 2", "if False"),
        ("boundary", "z < e", "z > e"),
        ("boundary", "or e in loc", "or e in loc or h == 0"),
        ("graph_homology", "w[u] += 1", "w[u] += 0"),
        ("graph_homology", "w[v] += 1", "w[v] += 0"),
        ("graph_homology", "len(degrees[k]) -", "1 + len(degrees[k]) -"),
        ("graph_homology", "if i > 1", "if i > 3"),
        ("graph_homology", "if rank or tors:", "if rank:"),
        ("reps", "range(1 << len(edges))", "range((1 << len(edges)) - 1)"),
    ]


def mutant_runs():
    src = Path(__file__).read_text(encoding="ascii")
    sep = chr(10)
    orig = src.split(sep + "def mutations():", 1)[0]
    with tempfile.TemporaryDirectory() as td:
        for j, (func, old, new) in enumerate(mutations()):
            i = orig.index("def " + func + "(")
            k = orig.find(sep + "def ", i + 1)
            if k < 0:
                k = len(orig)
            piece = orig[i:k]
            ck(old in piece, "missing_" + str(j))
            altered = src[:i] + piece.replace(old, new, 1) + src[k:]
            dest = Path(td).joinpath("mut" + str(j) + ".py")
            dest.write_bytes(altered.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else []) + [str(dest), "--probe"]
            res = subprocess.run(cmd, capture_output=True, timeout=20)
            ck(res.returncode == 1 and res.stdout.startswith(b"REJECT ") and not res.stderr, "survived_" + str(j))
    return len(mutations())


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    quick_checks()
    if "--probe" in sys.argv:
        print("PASS probe")
        return
    full_checks()
    killed = mutant_runs()
    print("HANLON-MOON-PARK 2612.37901v1: order-4 (11 classes), order-5 (34 classes, 8 obstructions), Property U verified")
    print("Physical mathematical mutants rejected:", killed)


if __name__ == "__main__":
    try:
        main()
    except Refuted as exc:
        print("REJECT", exc)
        raise SystemExit(1)
