import ast
import itertools
import json
import sys
from pathlib import Path


class CheckError(RuntimeError):
    pass


# BEGIN CORE
def grouped(raw):
    table = {}
    for key, value in raw:
        table[key] = (table.get(key, 0) + value) % 5
    return {key: c for key, c in table.items() if c != 0}


def product(p, q):
    stream = [((i + r, j + s, k + t), a * b) for (i, j, k), a in p.items() for (r, s, t), b in q.items()]
    return grouped(stream)


def project(p, a, b):
    return {(i // 5, j // 5, k): c for (i, j, k), c in p.items() if i % 5 == a and j % 5 == b}


def join(blocks):
    return {(5 * i + a, 5 * j + b, t): c for (a, b), block in blocks.items() for (i, j, t), c in block.items()}


def twist(f):
    return {(i, j, 5 * t): pow(c, 5, 5) for (i, j, t), c in f.items()}


def lead(p, w):
    return max(((w[0] * i + w[1] * j, i, j, k) for (i, j, k), c in p.items() if c % 5), default=None)


def chart(i, j):
    return -2 * i - 3 * j, i + j


def inverse(u, v):
    return u + 3 * v, -u - 2 * v
# END CORE


def need(ok, msg):
    if not ok:
        raise CheckError(msg)


def exercise(ns):
    g, mul, part, merge = [ns[n] for n in ("grouped", "product", "project", "join")]
    fr, top, fwd, back = [ns[n] for n in ("twist", "lead", "chart", "inverse")]
    terms = [((1, 2, 3), 2), ((1, 2, 3), 3), ((1, 2, 4), 3), ((1, 2, 4), 4)]
    need(g(terms) == {(1, 2, 4): 2}, "canonical cancellation and addition")
    need(mul({(2, 1, 3): 2}, {(4, 2, 5): 4}) == {(6, 3, 8): 3}, "convolution")
    residues = list(itertools.product(range(5), repeat=2))
    dense = {(5 * i + a, 5 * j + b, a + b): 1 + (a + 2 * b + i + j) % 4 for a, b in residues for i in range(3) for j in range(2)}
    blocks = {(a, b): part(dense, a, b) for a, b in residues}
    for a, b in residues:
        want = {(i, j, a + b): 1 + (a + 2 * b + i + j) % 4 for i in range(3) for j in range(2)}
        need(blocks[a, b] == want, "all residue columns")
    need(merge(blocks) == dense, "scatter back into original coordinates")
    p = {(2, 3, 1): 1, (10, 6, 0): 1, (10, 6, 2): 1}
    f = {(0, 0, 1): 1, (1, 0, 0): 2, (0, 1, 0): 3}
    need(fr(f) == {(0, 0, 5): 1, (1, 0, 0): 2, (0, 1, 0): 3}, "coefficient Frobenius")
    fifth = {(0, 0, 0): 1}
    for _ in range(5):
        fifth = mul(fifth, f)
    pf = mul(p, fifth)
    for a, b in residues:
        need(part(pf, a, b) == mul(part(p, a, b), fr(f)), "root-free module law")
    need(part(pf, 2, 3) == {(0, 0, 6): 1, (1, 0, 1): 2, (0, 1, 1): 3}, "nonconstant coefficient")
    need(top({}, (2, 3)) is None, "zero has no leading term")
    need(top({(3, 0, 0): 2, (0, 2, 1): 3}, (2, 3)) == (6, 3, 0, 0), "weights and lexicographic ties")
    need(top(p, (1, 2)) == (22, 10, 6, 2), "live peak")
    need(top({(1, 0, 0): 1, (0, 2, 1): 1}, (1, 1))[0] + 2 == 4, "ring shear before")
    need(top({(1, 0, 0): 1}, (1, 1))[0] + 2 == 3, "ring shear after")
    for i, j in itertools.product(range(-7, 8), repeat=2):
        u, v = fwd(i, j)
        need(u == -2 * i - 3 * j and v == i + j, "chart")
        need(back(u, v) == (i, j) and fwd(*back(i, j)) == (i, j), "two inverse directions")
    return len(dense), len(residues)


MUTATIONS = {
    "grouped": [("table.get(key, 0) + value", "table.get(key, 0) - value"), ("if c != 0", "if c == 0")],
    "product": [("j + s, k + t", "j + s + 1, k + t"), ("a * b) for", "a + b) for")],
    "project": [("i // 5, j // 5", "i // 5, j % 5"), ("j % 5 == b", "j % 5 == a")],
    "join": [("5 * i + a", "4 * i + a"), ("5 * j + b", "5 * j + a")],
    "twist": [("i, j, 5 * t", "i, j, t"), ("pow(c, 5, 5)", "pow(c, 2, 5)")],
    "lead": [("w[1] * j", "w[0] * j"), ("i, j, k) for", "j, i, k) for")],
    "chart": [("-2 * i - 3 * j", "-2 * i - 2 * j"), ("j, i + j", "j, i - j")],
    "inverse": [("u + 3 * v", "u + 2 * v"), ("-u - 2 * v", "-u + 2 * v")],
}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    source = Path(__file__).read_bytes().decode("utf-8")
    core = source.split("# BEGIN " + "CORE\n")[1].split("# END " + "CORE\n")[0]
    nodes = ast.parse(core, feature_version=(3, 9)).body
    need(all(isinstance(n, ast.FunctionDef) for n in nodes), "unexpected core member")
    need(set(MUTATIONS) == {n.name for n in nodes}, "uncovered function")
    ns = {}
    exec(compile(core, "<actual>", "exec"), ns)
    dense, blocks = exercise(ns)
    kills = 0
    for node in nodes:
        body = ast.get_source_segment(core, node)
        controls = MUTATIONS[node.name]
        need(len(set(controls)) >= 2, "mutation floor")
        for before, after in controls:
            need(core.count(before) == 1 and body.count(before) == 1, "anchor: " + before)
            mutant = {}
            exec(compile(core.replace(before, after), "<mutant>", "exec"), mutant)
            try:
                exercise(mutant)
            except CheckError:
                kills += 1
            else:
                raise CheckError("surviving production mutant: " + before)
    print(json.dumps(dict(blocks=blocks, dense=dense, functions=len(nodes), mutants=kills, ring_shear=[4, 3], toric_pairs=225), sort_keys=True))


if __name__ == "__main__":
    main()
