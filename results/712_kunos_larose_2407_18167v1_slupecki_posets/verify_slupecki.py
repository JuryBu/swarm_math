"""Offline finite certificates for a minimum height-one counterexample."""
import ast
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
TABLE = (
    (0, 1, 2, 4, 4, 4),  # row 0
    (1, 1, 1, 1, 1, 1),  # row 1
    (1, 1, 1, 1, 1, 1),  # row 2
    (1, 1, 1, 3, 4, 5),  # row 3
    (4, 4, 4, 4, 4, 4),  # row 4
    (4, 4, 4, 4, 4, 4),  # row 5
)


def need(test, tag):
    if not test:
        raise ValueError(tag)


def edges(a, b, missing):
    return {(i, j) for i in range(a) for j in range(a, a + b) if (i, j) not in missing}


def formula(a, b, s, t, u, v):
    def entry(x, y):
        if x == s:
            return y if y < a else v
        if x == t:
            return u if y < a else y
        return u if x < a else v
    return tuple(tuple(entry(x, y) for y in range(a + b)) for x in range(a + b))


def comparability(n, e):
    return set(e) | {(i, i) for i in range(n)}


def validate(n, e, tab):
    le = comparability(n, e)
    for (i, k), (j, l) in itertools.product(le, repeat=2):
        need((tab[i][j], tab[k][l]) in le, "ORDER")
    need(set(itertools.chain.from_iterable(tab)) == set(range(n)), "ONTO")
    need(any(len(set(row)) > 1 for row in tab), "NEED_SECOND")
    need(any(len(set(col)) > 1 for col in zip(*tab)), "NEED_FIRST")
    need(len({tab[i][i] for i in range(n)}) < n, "DIAGONAL")
    return len(le) ** 2


def base():
    e = edges(3, 3, {(0, 3)})
    n = 6
    need(validate(n, e, TABLE) == 196, "BASE_COUNT")
    need(TABLE == formula(3, 3, 0, 3, 1, 4), "FORMULA")
    need(sorted(sum(i in p for p in e) for i in range(n)) == [2, 2, 3, 3, 3, 3], "DEGREES")
    try:
        validate(n, e | {(0, 3)}, TABLE)
    except ValueError as ex:
        need(str(ex) == "ORDER", "RESTORED_REASON")
    else:
        raise ValueError("RESTORED_EDGE")


def idempotents(k):
    a, n = 3, 6
    e = edges(a, a, {(0, 3)})
    le = comparability(n, e)
    tuples = list(itertools.product(range(n), repeat=k))
    index = {t: i for i, t in enumerate(tuples)}
    incoming = [[] for _ in tuples]
    outgoing = [[] for _ in tuples]
    for i, t in enumerate(tuples):
        for d in range(k):
            for u, v in e:
                if u == t[d]:
                    j = index[t[:d] + (v,) + t[d + 1:]]
                    outgoing[i].append(j)
                    incoming[j].append(i)
    sup = [sum(1 << y for y in range(n) if (x, y) in le) for x in range(n)]
    inf = [sum(1 << y for y in range(n) if (y, x) in le) for x in range(n)]
    full = (1 << n) - 1

    def closure(reach):
        masks = [0] * (full + 1)
        for mask in range(1, full + 1):
            bit = mask & -mask
            masks[mask] = masks[mask - bit] | reach[bit.bit_length() - 1]
        return masks
    above, below = closure(sup), closure(inf)
    sols = []

    def visit(dom, queue):
        while queue:
            i = queue.pop()
            for neighbors, allowed in ((outgoing[i], above), (incoming[i], below)):
                bound = allowed[dom[i]]
                for j in neighbors:
                    narrower = dom[j] & bound
                    if not narrower:
                        return
                    if dom[j] != narrower:
                        dom[j] = narrower
                        queue.append(j)
        choices = [(bin(mask).count("1"), i) for i, mask in enumerate(dom) if mask & (mask - 1)]
        if not choices:
            sols.append(tuple(mask.bit_length() - 1 for mask in dom))
            return
        i = min(choices)[1]
        for v in range(n):
            if dom[i] >> v & 1:
                nxt = dom[:]
                nxt[i] = 1 << v
                visit(nxt, [i])
    dom = [full] * len(tuples)
    fixed = [index[(i,) * k] for i in range(n)]
    for i, x in enumerate(fixed):
        dom[x] = 1 << i
    visit(dom, fixed[:])
    need(set(sols) == {tuple(t[j] for t in tuples) for j in range(k)}, "IDEMPOTENT")
    return len(sols)


def small():
    totals = []
    for n in range(4, 7):
        found = 0
        admissible = 0
        for a in range(2, n - 1):
            b = n - a
            complete = sorted(edges(a, b, set()))
            for mask in range(1 << len(complete)):
                e = {t for j, t in enumerate(complete) if mask >> j & 1}
                if min(sum(i in p for p in e) for i in range(n)) < 2:
                    continue
                seen = {0}
                for _ in range(n):
                    seen |= {j for i, j in e if i in seen} | {i for i, j in e if j in seen}
                if len(seen) < n:
                    continue
                admissible += 1
                holes = sorted(set(complete) - e)
                if not holes:
                    continue
                if len(holes) == 3 and a == b == 3:
                    need(max(sum(i in p for p in e) for i in range(n)) == 2, "CROWN")
                    continue
                u = next(i for i in range(a) if all((i, j) in e for j in range(a, n)))
                v = next(j for j in range(a, n) if all((i, j) in e for i in range(a)))
                s, t = holes[0]
                validate(n, e, formula(a, b, s, t, u, v))
                found += 1
        totals.append((admissible, found))
    need(totals == [(1, 0), (2, 0), (36, 27)], "SMALL")
    return totals


def mutations():
    src = Path(__file__).read_bytes()
    need(src.isascii() and b"\r" not in src and max(map(len, src.splitlines())) <= 115, "STYLE")
    need(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(ast.parse(src))), "AST")
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        f = Path(td, "altered.py")
        for i in range(6):
            for j in range(6):
                old = TABLE[i]
                alt = list(old)
                for c in range(6):
                    alt[j] = c
                    changed = tuple(tuple(alt) if x == i else r for x, r in enumerate(TABLE))
                    try:
                        validate(6, edges(3, 3, {(0, 3)}), changed)
                    except ValueError as ex:
                        if str(ex) == "ORDER":
                            break
                else:
                    continue
                def line(row):
                    return ("    " + repr(tuple(row)) + ",  # row " + str(i)).encode("ascii")
                need(src.count(line(old)) == 1, "UNIQUE")
                new = src.replace(line(old), line(alt))
                need(sum(x != y for x, y in zip(src.splitlines(), new.splitlines())) == 1, "ONE_LINE")
                f.write_bytes(new)
                cmd = [sys.executable, "-B", "-S"] + (["-O"] if sys.flags.optimize else [])
                proc = subprocess.run(cmd + [str(f), "--base"], capture_output=True, env=os.environ.copy())
                need((proc.returncode, proc.stdout, proc.stderr) == (3, b"REJECT ORDER\n", b""), "ESCAPE")
                killed += 1
    need(killed >= 24, "MUTATION_COUNT")
    print("physical single-cell mutants rejected by order:", killed)


def main():
    base()
    if sys.argv[1:] == ["--base"]:
        return
    if sys.argv[1:] == ["--mutate"]:
        mutations()
        return
    need(not sys.argv[1:], "ARGS")
    totals = small()
    print("minimum: 6; product comparisons: 196; labelled census:", totals)
    print("idempotent projections at arities 2 and 3:", idempotents(2), idempotents(3))


if __name__ == "__main__":
    try:
        main()
    except ValueError as err:
        print("REJECT", err)
        sys.exit(3)
