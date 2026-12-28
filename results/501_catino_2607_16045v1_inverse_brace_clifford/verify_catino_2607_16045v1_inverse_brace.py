"""Exact finite diagnostics for the Clifford additive reduct theorem."""

import itertools
import os
import re
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(b, name):
    if not b:
        raise Failure(name)


TABLES = {
    "B2": [
        "00000",  # cayley 0:0
        "01200",  # cayley 0:1
        "00012",  # cayley 0:2
        "03400",  # cayley 0:3
        "00034",  # cayley 0:4
    ],
    "B2+1": [
        "000000",  # cayley 1:0
        "012001",  # cayley 1:1
        "000122",  # cayley 1:2
        "034003",  # cayley 1:3
        "000344",  # cayley 1:4
        "012345",  # cayley 1:5
    ],
    "I2": [
        "0000000",  # cayley 2:0
        "0103013",  # cayley 2:1
        "0204024",  # cayley 2:2
        "0010331",  # cayley 2:3
        "0020442",  # cayley 2:4
        "0123456",  # cayley 2:5
        "0214365",  # cayley 2:6
    ],
    "I2+1": [
        "00000000",  # cayley 3:0
        "01030131",  # cayley 3:1
        "02040242",  # cayley 3:2
        "00103313",  # cayley 3:3
        "00204424",  # cayley 3:4
        "01234565",  # cayley 3:5
        "02143656",  # cayley 3:6
        "01234567",  # cayley 3:7
    ],
    "B2(C2)": [
        "000000000",  # cayley 4:0
        "012340000",  # cayley 4:1
        "021430000",  # cayley 4:2
        "000001234",  # cayley 4:3
        "000002143",  # cayley 4:4
        "056780000",  # cayley 4:5
        "065870000",  # cayley 4:6
        "000005678",  # cayley 4:7
        "000006587",  # cayley 4:8
    ],
    "B3": [
        "0000000000",  # cayley 5:0
        "0123000000",  # cayley 5:1
        "0000123000",  # cayley 5:2
        "0000000123",  # cayley 5:3
        "0456000000",  # cayley 5:4
        "0000456000",  # cayley 5:5
        "0000000456",  # cayley 5:6
        "0789000000",  # cayley 5:7
        "0000789000",  # cayley 5:8
        "0000000789",  # cayley 5:9
    ],
}


def tab(n, op):
    return tuple(tuple(op(i, j) for j in range(n)) for i in range(n))


def raw(name):
    return tuple(tuple(int(x) for x in row) for row in TABLES[name])


def inverses(t):
    n = len(t)
    a = range(n)
    if any(len(row) != n or any(x not in a for x in row) for row in t):
        return None
    if any(t[t[i][j]][k] != t[i][t[j][k]] for i in a for j in a for k in a):
        return None
    v = []
    for i in a:
        u = [j for j in a if t[t[i][j]][i] == i and t[t[j][i]][j] == j]
        if len(u) != 1:
            return None
        v.append(u[0])
    return tuple(v)


def distributive(t, m, v):
    a = range(len(t))
    return all(m[i][t[j][k]] == t[t[m[i][j]][v[i]]][m[i][k]] for i in a for j in a for k in a)


def structure(t, m, v, w):
    a = range(len(t))
    r = [t[x][v[x]] for x in a]
    d = [t[v[x]][x] for x in a]
    em = {x for x in a if m[x][x] == x}
    ea = {x for x in a if t[x][x] == x}
    need(ea <= em, "idem inclusion")
    weak = all(m[x][w[x]] == d[x] for x in a)
    need(weak == (em == ea), "weak criterion")
    for x in a:
        p, q = r[x], d[x]
        e = m[x][w[x]]
        need(r[e] == p and d[e] == q, "right supports")
        lam = [t[v[x]][m[x][y]] for y in a]
        for y in a:
            z = m[x][y]
            need(t[r[z]][p] == r[z] and t[d[z]][q] == d[z], "corner")
            need(t[t[x][v[m[x][v[y]]]]][x] == z, "double inverse")
            need(t[x][lam[y]] == z and lam[v[y]] == v[lam[y]], "lambda inverse")
            for k in a:
                need(lam[t[y][k]] == t[lam[y]][lam[k]], "endomorphism")
        if x in em:
            need(lam[x] == q and lam[p] == q and lam[q] == q, "support collapse")
            need(m[p][x] == x and m[q][x] == x, "support commutation")
        need(p == q and all(t[x][h] == t[h][x] for h in ea), "Clifford")
    return weak


def brand(k, g):
    el = [None] + [(i, j, z) for i in range(k) for j in range(k) for z in range(g)]

    def op(i, j):
        a, b = el[i], el[j]
        if not a or not b or a[1] != b[0]:
            return 0
        return el.index((a[0], b[1], (a[2] + b[2]) % g))

    return tab(len(el), op)


def addunit(t):
    n = len(t)
    return tab(n + 1, lambda i, j: j if i == n else i if j == n else t[i][j])


def partial2():
    fs = [(-1, -1), (0, -1), (1, -1), (-1, 0), (-1, 1), (0, 1), (1, 0)]
    return tab(7, lambda i, j: fs.index(tuple(-1 if x < 0 else fs[i][x] for x in fs[j])))


def fixture():
    for name in TABLES:
        need(inverses(raw(name)) is not None, "fixture not inverse")


def modelcheck():
    b, s = brand(2, 1), partial2()
    seeds = [b, addunit(b), s, addunit(s), brand(2, 2), brand(3, 1)]
    need(all(t == raw(name) for t, name in zip(seeds, TABLES)), "construction")


def rowcsp(t, v, e, witness=None):
    # Necessary three-row sub-CSP. Never insert the conclusion r(e)=d(e)
    # or any prescribed corner/domain inequality into the row constraints.
    n = len(t)
    a = range(n)
    p = t[e][v[e]]
    q = t[v[e]][e]
    idem = [e, p, q]
    rows = tuple(dict.fromkeys(idem if witness is None else idem + [witness]))
    cells = [(h, i) for h in rows for i in a]
    ds = {k: set(a) for k in cells}
    for h in idem:
        ds[h, h] = {h}
    if witness is not None:
        ds[e, witness] &= {witness}
    triples = [(h, i, j, t[i][j]) for h in rows for i in a for j in a]
    pairs = [((e, h), (h, e)) for h in [p, q]]
    nodes = [0]

    def search(ds):
        nodes[0] += 1
        while True:
            changed = False
            if witness is not None:
                pos = [(witness, i) for i in a if e in ds[witness, i]]
                if not pos:
                    return False
                if len(pos) == 1 and ds[pos[0]] != {e}:
                    changed = True
                    ds[pos[0]] = {e}
            for x, y in pairs:
                z = ds[x] & ds[y]
                if not z:
                    return False
                changed |= z != ds[x] or z != ds[y]
                ds[x] = ds[y] = z
            for h, i, j, k in triples:
                x, y, z = (h, i), (h, j), (h, k)
                legal = []
                for u in ds[x]:
                    for w in ds[y]:
                        c = t[t[u][v[h]]][w]
                        if c not in ds[z] or (x == y and u != w):
                            continue
                        if (x == z and u != c) or (y == z and w != c):
                            continue
                        legal.append((u, w, c))
                if not legal:
                    return False
                for key, vals in zip((x, y, z), zip(*legal)):
                    new = set(vals)
                    changed |= ds[key] != new
                    ds[key] = new
            if not changed:
                break
        free = [k for k in cells if len(ds[k]) > 1]
        if not free:
            return True
        x = min(free, key=lambda k: len(ds[k]))
        for u in sorted(ds[x]):
            sub = ds.copy()
            sub[x] = {u}
            if search(sub):
                return True
        return False

    return search(ds), nodes[0]


def finite():
    modelcheck()
    for name in TABLES:
        t = raw(name)
        n = len(t)
        a = range(n)
        v = inverses(t)
        r = [t[x][v[x]] for x in a]
        d = [t[v[x]][x] for x in a]
        witnesses = [x for x in a if r[x] != d[x]]
        need(bool(witnesses), "non-Clifford witness")
        candidates = {e for x in witnesses for e in a if r[x] == r[e] and d[x] == d[e]}
        nodes = 0
        for e in sorted(candidates):
            sat, count = rowcsp(t, v, e)
            need(not sat, "row relaxation has model")
            nodes += count
        # Second independent projection: do not equate additive supports across right multiples.
        other_nodes = 0
        for e in a:
            sat, count = rowcsp(t, v, e, witnesses[0])
            need(not sat, "direct R-witness relaxation has model")
            other_nodes += count
        ops = [t, tab(n, lambda i, j: t[j][i]), tab(n, lambda i, j: t[r[i]][j]),
               tab(n, min), tab(n, lambda i, j: 0)]
        rejected = []
        for m in ops:
            im = inverses(m)
            ok = distributive(t, m, v)
            need(im is None or not ok, "candidate brace")
            rejected.append("A" if im is None else "D")
        print("%s n=%d bad=%d support-projection=%d/%d all-e-projection=%d/%d rejected=%s" %
              (name, n, len(witnesses), len(candidates), nodes, n, other_nodes, "".join(rejected)))


def controls():
    for n in (1, 2, 3):
        tables = []
        for cells in itertools.product(range(n), repeat=n*n):
            t = tuple(cells[i:i+n] for i in range(0, n*n, n))
            v = inverses(t)
            if v is not None:
                tables.append((t, v))
        nn = nw = 0
        for t, v in tables:
            for m, w in tables:
                if distributive(t, m, v):
                    nw += int(structure(t, m, v, w))
                    nn += 1
        print("labelled n=%d inverse=%d braces=%d weak=%d" % (n, len(tables), nn, nw))
    t, m = tab(2, lambda x, y: x ^ y), tab(2, max)
    need(distributive(t, m, inverses(t)) and not structure(t, m, inverses(t), inverses(m)), "strict example")
    v, w = inverses(t), inverses(m)
    need(t[v[1]][m[1][w[1]]] != v[1], "weak-only lambda trap")
    need(m[1][t[v[1]][1]] != t[1][v[1]], "false companion trap")
    fs = list(itertools.permutations(range(3)))
    s = tab(6, lambda i, j: fs.index(tuple(fs[i][k] for k in fs[j])))
    for m in (s, tab(6, lambda i, j: s[j][i])):
        need(distributive(s, m, inverses(s)) and structure(s, m, inverses(s), inverses(m)), "skew example")
    ok, nodes = rowcsp(t, inverses(t), 1)
    need(ok and nodes > 0, "row CSP positive control")
    need(rowcsp(t, inverses(t), 1, 1)[0], "R-witness positive control")


def mutants():
    # Mutate source on disk, execute the actual interpreter, reject on algebra only.
    # No source digest, expected table comparison or syntax-error shortcut in child.
    with open(__file__, "rb") as f:
        lines = f.read().decode("ascii").splitlines(True)
    count = 0
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "altered.py")
        for k, line in enumerate(lines):
            m = re.match(r'        "([0-9]+)",  # cayley ([0-9]+):([0-9]+)', line)
            if not m:
                continue
            row, i = m[1], int(m[3])
            n = len(row)
            pos = (2 * i + 1) % n
            new = row[:pos] + str((int(row[pos]) + 1) % n) + row[pos+1:]
            altered = lines[:]
            altered[k] = line.replace('"' + row + '"', '"' + new + '"', 1)
            with open(path, "wb") as f:
                f.write("".join(altered).encode("ascii"))
            child = subprocess.run([sys.executable] + flags + [path, "--fixture"], capture_output=True)
            need((child.returncode, child.stdout, child.stderr) == (3, b"fixture not inverse\n", b""),
                 "physical mutation survived %s:%s" % (m[2], m[3]))
            count += 1
    need(count == 45, "mutation count")
    print("45 physical one-cell Cayley row mutations rejected by inverse-semigroup axioms")
    # Additional mutants alter algebraic operations, predicates and proof-side checks.
    edits = [
        ("return el.index", "b[1]", "b[0]"),
        ("return tab(7", "fs[i][x] for x in fs[j]", "fs[j][x] for x in fs[i]"),
        ("u = [j for j in a", " and t[t[j][i]][j] == j", ""),
        ("lam = [t[v[x]]", "t[v[x]][m[x][y]]", "t[m[x][y]][v[x]]"),
        ("return all(m[i][t[j][k]]", "[v[i]]", "[v[j]]"),
        ("weak = all", "== d[x]", "== x"),
        ("need(p == q and all", "for h in ea", "for h in a"),
        ("if x in em:", "x in em", "x not in em"),
        ("need(t[t[x][v[m[x]", "][x] == z", "][v[x]] == z"),
    ]
    with tempfile.TemporaryDirectory() as tmp:
        path = os.path.join(tmp, "logic.py")
        for prefix, old, new in edits:
            idx = [j for j, s in enumerate(lines) if s.lstrip().startswith(prefix) and old in s]
            need(len(idx) == 1, "mutation locator " + prefix)
            changed = lines[:]
            k = idx[0]
            changed[k] = changed[k].replace(old, new, 1)
            with open(path, "wb") as f:
                f.write("".join(changed).encode("ascii"))
            child = subprocess.run([sys.executable] + flags + [path, "--semantic"], capture_output=True)
            need(child.returncode == 3 and not child.stderr, "semantic mutation survived " + prefix)
    print("9 additional one-line operator, inverse and proof-predicate mutations rejected")


def main():
    fixture()
    if sys.argv[1:] == ["--fixture"]:
        return
    controls()
    finite()
    if sys.argv[1:] == ["--semantic"]:
        return
    mutants()
    print("PASS: finite diagnostics; universal conclusion uses the algebraic proof")


if __name__ == "__main__":
    try:
        main()
    except Failure as err:
        print(str(err))
        sys.exit(3)
