"""Exact checks for balanced sphere bundles. No packages or network required."""
import ast
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile

for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", newline="\n")


def need(truth, why):
    if not truth:
        raise ValueError(why)


def sequences(n, a, b):
    need(len(a) == len(b) == n, "block dimension")
    return itertools.product(*[(x, y) for x, y in zip(a, b)])


def necklace(n, mode):
    x, y, z = ((j,) * n for j in range(3))
    cap = x if mode != "flip" else x[:-1] + (3,)
    if mode == "bare":
        first = list(sequences(n, x, y))
    else:
        edges = ((3, 3), (0, 3), (0, 0), (1, 0), (1, 1), (3, 1))
        first = [t + h for t in itertools.product((0, 1), repeat=n-2) for h in edges]
    parts = ((first, cap, y), (sequences(n, y, z), y, z), (sequences(n, z, cap), z, cap))
    out = []
    for faces, a, b in parts:
        fs = list(faces)
        need(a in fs and b in fs and a != b, "boundary facets")
        out.extend(f for f in fs if f not in (a, b))
    need(len(set(out)) == len(out), "repeated facet")
    return out


def paired_dual(fs):
    n = len(fs[0])
    adj = [[-1] * n for _ in fs]
    for i in range(n):
        ridge = {}
        for v, f in enumerate(fs):
            ridge.setdefault(f[:i] + f[i+1:], []).append(v)
        for ends in ridge.values():
            need(len(ends) == 2, "ridge degree")
            v, w = ends
            adj[v][i], adj[w][i] = w, v
    for v, row in enumerate(adj):
        need(len(set(row)) == n and v not in row and -1 not in row, "simple dual")
        need(all(adj[w][i] == v for i, w in enumerate(row)), "color involutions")
    return adj


def orientation(adj):
    signs = {0: 0}
    todo = [0]
    good = True
    while todo:
        v = todo.pop()
        for w in adj[v]:
            if w not in signs:
                signs[w] = 1 - signs[v]
                todo.append(w)
            elif signs[v] == signs[w]:
                good = False
    need(len(signs) == len(adj), "dual not connected")
    return good


def cycle_sizes(adj, i, j):
    left = set(range(len(adj)))
    out = []
    while left:
        start = min(left)
        v, c, length = start, i, 0
        while v in left:
            left.remove(v)
            v = adj[v][c]
            c = j if c == i else i
            length += 1
        need((v, c) == (start, i) and length >= 4 and length % 2 == 0, "bad bicolored cycle")
        out.append(length)
    return out


def target(n):
    return 4 + 3 * (n - 4) * (1 << (n - 3))


def enumerate_model(n, mode):
    fs = necklace(n, mode)
    d, p = n-1, len(fs)
    extra = int(mode != "bare")
    need(p == 3 * ((1 << n) - 2) + extra * (1 << (n-1)), "facet tally")
    need(sum(len(set(f[i] for f in fs)) for i in range(n)) == 3*n + 2*extra, "vertex tally")
    adj = paired_dual(fs)
    orient = orientation(adj)
    need(orient == bool((n % 2) ^ (mode == "flip")), "bundle orientation")
    count = {}
    for i, j in itertools.combinations(range(n), 2):
        lens = cycle_sizes(adj, i, j)
        faces = {tuple(f[c] for c in range(n) if c not in (i, j)) for f in fs}
        need(len(lens) == len(faces) and sum(lens) == p, "primal versus dual")
        more = extra * int((i, j) != (n-2, n-1))
        pred = 3 * ((1 << (n-2)) - 1) + more * (1 << (n-3))
        need(len(lens) == pred, "flag increment")
        count[i, j] = count[j, i] = len(lens)
    values = set()
    orders = 0
    for tail in itertools.permutations(range(1, n)):
        if tail[0] >= tail[-1]:
            continue
        order = (0,) + tail
        face_count = sum(count[order[i-1], order[i]] for i in range(n))
        chi = face_count - (n-2)*p//2
        need((2-chi) % 2 == 0, "integral genus")
        values.add((2-chi)//2)
        orders += 1
    low = target(n) + extra*(n-4)*(1 << (n-4))
    high = low + extra*(1 << (n-4))
    need(values == {low, high}, "all cyclic orders")
    return d, mode, orient, p, orders, sorted(values)


def inequalities():
    for n in range(6, 101):
        a = (1 << n) - 2
        v = 3*n + 2
        numer = (n-4)*(a*v - 3*n*(1 << n))
        need(numer > 24*n, "strict excess")
        need(3*((1 << (n-1))-2) + 4 - (1 << (n-1)) == a, "link induction")
    p5 = ((62*20 + 11)//12)*2
    need(p5 == 208 and 1 + p5//4 == 53 and target(6) == 52, "first counterexample")


def run():
    inequalities()
    for n in range(4, 9):
        for mode in ("bare", "hex", "flip"):
            d, name, orient, p, orders, values = enumerate_model(n, mode)
            print("d=%d model=%s orientable=%s p=%d orders=%d genus=%s" % (d, name, orient, p, orders, values))
    print("counterexample: 53 <= G(S^4 x S^1) <= 60, predicted 52")


def mutants():
    return [
        ("x[:-1] + (3,)", "x[:-1] + (1,)"),
        ("(1, 1), (3, 1)", "(1, 1), (0, 1)"),
        ("if f not in (a, b)", "if f != a"),
        ("row in enumerate(adj)", "row in enumerate(adj[1:])"),
        ("signs[w] = 1 - signs[v]", "signs[w] = signs[v]"),
        ("c = j if c == i else i", "c = i if c == i else j"),
        ("return 4 + 3 *", "return 5 + 3 *"),
        ("p == 3 *", "p == 2 *"),
        ("== 3*n + 2*extra", "== 3*n + extra"),
        ("(n % 2) ^", "(n % 2) |"),
        ("if c not in (i, j)", "if c not in (i,)"),
        ("int((i, j) != (n-2, n-1))", "int((i, j) == (n-2, n-1))"),
        ("- (n-2)*p//2", "- (n-1)*p//2"),
        ("extra*(n-4)*(1 <<", "extra*(n-3)*(1 <<"),
        ("low + extra*(1 <<", "low + 2*extra*(1 <<"),
        ("v = 3*n + 2", "v = 3*n + 1"),
        ("p5 == 208", "p5 == 206"),
        ("target(6) == 52", "target(6) == 53"),
    ]


def physical(path):
    source, anchor = path.read_text(encoding="ascii").split("def mutants():", 1)
    reference = path.read_bytes()
    count = 0
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(mutants()):
            need(source.count(old) == 1 and old != new, "ambiguous mutant")
            changed = source.replace(old, new) + "def mutants():" + anchor
            filename = Path(tmp).joinpath("case%d.py" % i)
            filename.write_bytes(changed.encode("ascii"))
            changes = sum(a != b for a, b in zip(reference.splitlines(), filename.read_bytes().splitlines()))
            need(changes == 1, "mutation not one line")
            flags = ["-B", "-S"] + (["-O"] if not __debug__ else [])
            proc = subprocess.run([sys.executable] + flags + [str(filename)], capture_output=True, timeout=60)
            need(proc.returncode != 0 and b"ValueError:" in proc.stderr, "mutant survived or nonsemantic failure")
            need(b"ValueError: line width" not in proc.stderr, "cosmetic kill")
            count += 1
    print("physical single-line mutations killed: %d/%d" % (count, count))


def main():
    path = Path(os.path.abspath(__file__))
    raw = path.read_bytes()
    raw.decode("ascii")
    need(b"\r" not in raw and raw.endswith(b"\n") and not raw.startswith(b"#!"), "file format")
    need(max(len(line) for line in raw.splitlines()) <= 115, "line width")
    tree = ast.parse(raw)
    need(not any(isinstance(node, (ast.Assert, ast.Div)) for node in ast.walk(tree)), "forbidden syntax")
    need(not any(isinstance(n, ast.Constant) and isinstance(n.value, float) for n in ast.walk(tree)), "float")
    run()
    if sys.argv[1:] == ["--mutate"]:
        physical(path)
    else:
        need(not sys.argv[1:], "usage: [--mutate]")


if __name__ == "__main__":
    main()
