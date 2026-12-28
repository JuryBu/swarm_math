"""Finite checks for degree two, trace decoding, face profiles, and quantifier order."""

import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def insist(ok):
    if not ok:
        raise ValueError("finite certificate rejected")


def bit(mask, index):
    return (mask >> index) & 1


def enc(flag, zero, one):
    return (zero, zero if flag else one)


def dec(pair):
    return pair[0] == pair[1]


def edge_table(n, graph):
    rows = [[False] * n for _ in range(n)]
    for j, (u, v) in enumerate(itertools.combinations(range(n), 2)):
        rows[u][v] = bool(bit(graph, j))
        rows[v][u] = rows[u][v]
    return rows


def target(edges, u, v, b):
    return edges[u][v] and edges[u][b]


def cell(edges, u, v, b, global_code, side_code):
    anchor_ok = edges[u][v] == dec(global_code)
    side_ok = edges[u][b] == dec(side_code)
    return anchor_ok and side_ok


def trace_code(table, column, phi, n):
    return any(table[x][column] and phi[x][column] for x in range(n))


def honest(table, row, phi, n):
    return all(table[row][b] and all(not table[x][b] or phi[x][b] == phi[row][b]
                                     for x in range(n)) for b in range(n))


def profiles(face_a, face_x, active):
    return all(not bit(active, j) or bit(face_a, j) == bit(face_x, j) for j in range(2))


def hitmask(rows, n):
    return sum((1 << j) for j in range(n) if rows[j])


def growth_n(t):
    return 1 << (2 * t + 2)


def unit():
    for i in range(8):
        for s in range(256):
            insist(bit(s, i) == int(i in [j for j in range(8) if s & (2 ** j)]))
    for u, v in [(0, 1), (2, 0), (4, 7)]:
        insist(enc(True, u, v) == (u, u))
        insist(enc(False, u, v) == (u, v))
        insist(dec((u, u)) and not dec((u, v)))
    for n in (2, 3, 4):
        pairs = list(itertools.combinations(range(n), 2))
        for j, pair in enumerate(pairs):
            e = edge_table(n, 1 << j)
            seen = {(u, v) for u in range(n) for v in range(n) if e[u][v]}
            insist(seen == {pair, pair[::-1]})
    for b1, b2, g, s in itertools.product((False, True), repeat=4):
        e = [[False, b1, b2], [b1, False, False], [b2, False, False]]
        insist(target(e, 0, 1, 2) == ((b1, b2) == (True, True)))
        insist(cell(e, 0, 1, 2, enc(g, 4, 7), enc(s, 4, 7)) == ((b1, b2) == (g, s)))
    for m in range(16):
        row = [bool(bit(m, j)) for j in range(4)]
        insist(hitmask(row, 4) == m)
    for t in range(16):
        n = growth_n(t)
        insist(n == 4 ** (t + 1))
        insist(n > t * (2 * t + 2))
        insist((1 << n.bit_length()) > n)


def graph_checks():
    counts = [0, 0, 0, 0]
    for n in (2, 3, 4):
        pairs = list(itertools.product(range(n), repeat=2))
        edge_slots = n * (n - 1) // 2
        for graph in range(1 << edge_slots):
            e = edge_table(n, graph)
            counts[0] += 1
            for bm in range(1 << n):
                B = [u for u in range(n) if bit(bm, u)]
                if len(B) < 2:
                    continue
                counts[1] += 1
                for au, av in pairs:
                    gcode = enc(e[au][av], B[0], B[1])
                    for b in B:
                        scodes = [enc(s, B[0], B[1]) for s in (False, True)]
                        usable = [s for s in scodes if cell(e, au, av, b, gcode, s)]
                        insist(len(usable) == 1)
                        counts[2] += 1
                        color = target(e, au, av, b)
                        for u, v in pairs:
                            if cell(e, u, v, b, gcode, usable[0]):
                                counts[3] += 1
                                insist(target(e, u, v, b) == color)
    return tuple(counts)


def table_checks():
    good = 0
    totals = 0
    n = 2
    tables = [[[bool(bit(m, 2 * i + j)) for j in range(n)] for i in range(n)] for m in range(16)]
    for phi, table, a in itertools.product(tables, tables, range(n)):
        actual = [set(phi[x][b] for x in range(n) if table[x][b]) for b in range(n)]
        eligible = all(table[a][b] and actual[b] == {phi[a][b]} for b in range(n))
        insist(honest(table, a, phi, n) == eligible)
        decoded = [trace_code(table, b, phi, n) for b in range(n)]
        insist(decoded == [True in col for col in actual])
        totals += 1
        if eligible:
            good += 1
            insist(decoded == phi[a])
    return totals, good


def profile_checks():
    families = 0
    anchors = 0
    admitted = 0
    for h, hx, f, fx, g, gx in itertools.product(range(4), repeat=6):
        active = h
        globally_ok = (hx & active) == active
        f_ok = profiles(f, fx, active)
        g_ok = profiles(g, gx, active)
        exact_f = (f & active) == (fx & active)
        exact_g = (g & active) == (gx & active)
        insist((f_ok, g_ok) == (exact_f, exact_g))
        families += 1
        matches = h & f & g
        if not matches:
            continue
        anchors += 1
        if globally_ok and f_ok and g_ok:
            admitted += 1
            insist(((hx & fx & gx) & matches) == matches)
    return families, anchors, admitted


def mixing():
    shared = 0
    split = 0
    for f, g in itertools.product(range(4), repeat=2):
        shared += int(bool(f & g))
        split += int(bool(f) and bool(g))
    insist((1 & 2) == 0 and bool(1) and bool(2))
    return shared, split


def cubes():
    rows_seen = 0
    entries = 0
    for n in range(2, 11):
        traces = set()
        B = list(range(n))
        for subset in range(1 << n):
            neighbors = {b for b in B if subset & (1 << b)}
            row = [b in neighbors for b in B]
            traces.add(hitmask(row, n))
            entries += n
        insist(traces == set(range(1 << n)))
        rows_seen += len(traces)
    return rows_seen, entries


def tournaments():
    n = 7
    points = tuple(range(n))
    wins = [{v for v in points if (v - u) % n in (0, 1, 2, 4)} for u in points]
    for u, v in itertools.combinations(points, 2):
        insist((v in wins[u]) != (u in wins[v]))
    dom = []
    for r in range(1, n + 1):
        dom.append(sum(set.union(*(wins[u] for u in S)) == set(points)
                       for S in itertools.combinations(points, r)))
    insist(dom[:2] == [0, 0] and dom[2] > 0)
    tested = 0
    for m in range(1, 1 << n):
        B = {v for v in points if bit(m, v)}
        for l in range(1, 1 << n):
            S = {v for v in points if bit(l, v)}
            if not S <= B:
                continue
            common = any(S <= wins[v] for v in B)
            outside = all(any(v in wins[s] for s in S) for v in B)
            insist(common or outside)
            tested += 1
    return tuple(dom), tested


def checks():
    unit()
    tables = table_checks()
    profiles_found = profile_checks()
    mix = mixing()
    cube = cubes()
    graphs = graph_checks()
    records = (tables, profiles_found, mix, cube, graphs, tournaments())
    print("finite records:", records)
    return records


MUTANTS = (
    ("return (mask >> index) & 1", "return (mask << index) & 1"),
    ("return (mask >> index) & 1", "return (mask >> index) & 0"),
    ("return (mask >> index) & 1", "return (mask >> (index + 1)) & 1"),
    ("return (zero, zero if flag else one)", "return (one, zero if flag else one)"),
    ("return (zero, zero if flag else one)", "return (zero, one if flag else zero)"),
    ("return (zero, zero if flag else one)", "return (zero, zero)"),
    ("return pair[0] == pair[1]", "return pair[0] != pair[1]"),
    ("return pair[0] == pair[1]", "return pair[0] == pair[0]"),
    ("rows[u][v] = bool(bit(graph, j))", "rows[u][v] = not bit(graph, j)"),
    ("rows[u][v] = bool(bit(graph, j))", "rows[u][v] = bool(bit(graph, j + 1))"),
    ("rows[v][u] = rows[u][v]", "rows[v][u] = False"),
    ("rows[v][u] = rows[u][v]", "rows[v][v] = rows[u][v]"),
    ("return edges[u][v] and edges[u][b]", "return edges[u][v] or edges[u][b]"),
    ("return edges[u][v] and edges[u][b]", "return edges[v][b] and edges[u][b]"),
    ("return edges[u][v] and edges[u][b]", "return edges[u][v] != edges[u][b]"),
    ("anchor_ok = edges[u][v] == dec(global_code)", "anchor_ok = edges[u][b] == dec(global_code)"),
    ("anchor_ok = edges[u][v] == dec(global_code)", "anchor_ok = edges[u][v] != dec(global_code)"),
    ("side_ok = edges[u][b] == dec(side_code)", "side_ok = edges[u][b] == dec(global_code)"),
    ("side_ok = edges[u][b] == dec(side_code)", "side_ok = edges[v][b] == dec(side_code)"),
    ("return anchor_ok and side_ok", "return anchor_ok or side_ok"),
    ("return anchor_ok and side_ok", "return anchor_ok == side_ok"),
    ("return anchor_ok and side_ok", "return side_ok"),
    ("any(table[x][column] and phi[x][column]", "all(table[x][column] and phi[x][column]"),
    ("any(table[x][column] and phi[x][column]", "any(table[x][column] or phi[x][column]"),
    ("any(table[x][column] and phi[x][column]", "any(table[x][column] and not phi[x][column]"),
    ("return all(table[row][b] and all(not", "return any(table[row][b] and all(not"),
    ("return all(table[row][b] and all(not", "return all(table[row][b] or all(not"),
    ("return all(table[row][b] and all(not", "return all(table[row][b] and any(not"),
    ("phi[x][b] == phi[row][b]", "phi[x][b] != phi[row][b]"),
    ("all(not bit(active, j) or bit(face_a, j)", "all(bit(active, j) or bit(face_a, j)"),
    ("all(not bit(active, j) or bit(face_a, j)", "any(not bit(active, j) or bit(face_a, j)"),
    ("== bit(face_x, j) for j in range(2)", "!= bit(face_x, j) for j in range(2)"),
    ("== bit(face_x, j) for j in range(2)", "== bit(face_x, j) for j in range(1)"),
    ("return sum((1 << j)", "return sum((2 << j)"),
    ("return sum((1 << j)", "return sum((1 >> j)"),
    ("if rows[j])", "if not rows[j])"),
    ("return 1 << (2 * t + 2)", "return 1 << (2 * t + 1)"),
    ("return 1 << (2 * t + 2)", "return 1 << (t + 2)"),
    ("matches = h & f & g", "matches = h | f | g"),
    ("globally_ok = (hx & active) == active", "globally_ok = (hx & active) == hx"),
    ("shared += int(bool(f & g))", "shared += int(bool(f | g))"),
    ("split += int(bool(f) and bool(g))", "split += int(bool(f) or bool(g))"),
    ("edge_slots = n * (n - 1) // 2", "edge_slots = n * (n - 1) // 3"),
    ("if len(B) < 2:", "if len(B) < 3:"),
    ("if subset & (1 << b)", "if subset & (1 >> b)"),
    ("entries += n", "entries += n - 1"),
)


def mutation_run():
    lines = pathlib.Path(__file__).read_text(encoding="ascii").splitlines()
    boundary = lines.index("MUTANTS = (")
    with tempfile.TemporaryDirectory() as t:
        for number, (old, new) in enumerate(MUTANTS):
            locations = [i for i in range(boundary) if old in lines[i]]
            insist(len(locations) == 1)
            i = locations[0]
            variant = list(lines)
            variant[i] = variant[i].replace(old, new)
            insist(sum(a != b for a, b in zip(lines, variant)) == 1)
            path = pathlib.Path(t, "case_%02d.py" % number)
            source = "\n".join(variant) + "\n"
            compile(source, str(path), "exec")
            path.write_bytes(source.encode("ascii"))
            argv = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                argv.append("-O")
            p = subprocess.run(argv + [os.fspath(path)], capture_output=True, timeout=90)
            if p.returncode != 1 or p.stderr or not p.stdout.endswith(b"REJECT\n"):
                print("undetected or invalid mutant:", number + 1)
                insist(False)
    print("physical one-line mutants rejected: %d/%d" % (len(MUTANTS), len(MUTANTS)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    try:
        insist(sys.argv[1:] in ([], ["--mutations"]))
        records = checks()
        insist(records == EXPECTED)
        if sys.argv[1:]:
            mutation_run()
        print("PASS")
    except ValueError:
        print("REJECT")
        return 1
    return 0


EXPECTED = ((512, 72), (4096, 960, 71), (7, 9), (2044, 18432), (74, 738, 29336, 179216),
            ((0, 0, 28, 35, 21, 7, 1), 2059))


if __name__ == "__main__":
    sys.exit(main())
