import itertools
import subprocess
import sys
from collections import deque
from pathlib import Path
from tempfile import TemporaryDirectory


def need(truth, tag):
    if not truth:
        print("FAIL " + tag)
        raise SystemExit(41)


def odd(n):
    return divmod(n, n & -n)[0]


def moves(n):
    return odd(3 * n - 1), odd(3 * n + 1)


def form(n):
    e = 1 if n % 4 == 1 else -1
    m = (n - e) >> 2
    steps = 0
    while m and m % 9 == 0:
        m = 8 * divmod(m, 9)[0]
        steps += 1
    return 4 * m + e, steps


def val(kids):
    return -min(kids)


def fits(m, h):
    goal = pow(3, h)
    s = goal.bit_length() - 1
    lo = pow(3 * m - 1, h)
    hi = pow(3 * m + 1, h)
    scale = pow(m, h)
    return any(lo <= scale << k <= hi for k in (s, s + 1))


def bound(h):
    m = 3
    while fits(m, h):
        m += 2
    return m - 2


def finite_ranks(cap):
    labels = {1: -1}
    ranks = {1: 0}
    parents = {}
    waiting = {}
    for n in range(3, cap + 1, 2):
        kids = set(moves(n))
        waiting[n] = len(kids)
        for t in kids:
            if t <= cap:
                parents.setdefault(t, []).append(n)
    todo = deque([1])
    while todo:
        t = todo.popleft()
        for n in parents.get(t, ()):
            if n in labels:
                continue
            if labels[t] < 0:
                labels[n] = 1
            else:
                waiting[n] -= 1
                if waiting[n]:
                    continue
                labels[n] = -1
            ranks[n] = ranks[t] + 1
            todo.append(n)
    for n, v in labels.items():
        if n == 1:
            continue
        better = [labels.get(t) == -v and ranks.get(t, 0) < ranks[n] for t in moves(n)]
        need((any(better) if v == 1 else all(better)), "rank-tree")
    return labels


def exits(seen, labels):
    return {t for s in seen for t in moves(s) if t not in seen and labels.get(t) == -1}


def cycles(hmax, labels):
    bounds = [bound(h) for h in range(1, hmax + 1)]
    bylen = [0] * hmax
    escaped = 0
    biggest = 0
    terminal_only = []
    for m in range(3, max(bounds) + 1, 2):
        allowed = {h for h, b in enumerate(bounds, 1) if m <= b}
        limit = max(allowed)
        seen = {m}
        def visit(x, depth):
            nonlocal escaped, biggest
            for y in set(moves(x)):
                if y == m and depth in allowed:
                    bylen[depth - 1] += 1
                    escape = exits(seen, labels)
                    if escape == {1}:
                        terminal_only.append(tuple(sorted(seen)))
                    if escape:
                        escaped += 1
                    biggest = max(biggest, max(seen))
                elif y > m and y not in seen and depth < limit:
                    seen.add(y)
                    visit(y, depth + 1)
                    seen.remove(y)
        visit(m, 1)
    return bylen, escaped, biggest, terminal_only


B20 = [1, 5, 5, 5, 31, 5, 35, 11, 15, 31, 11, 295, 15, 35, 31, 21, 145, 17, 79, 31]
C24 = [0, 1, 0, 0, 6, 0, 4, 0, 0, 2, 0, 634, 0, 0, 0, 0, 1641, 0, 178, 0, 0, 1221, 0, 59754]


def test(group):
    if group == "moves":
        need(moves(3) == (1, 5) and moves(5) == (7, 1) and moves(31) == (23, 47), group)
    elif group == "reduction":
        for a in range(1, 91):
            for s in (-1, 1):
                n, A, B, C = [k * a + s for k in (32, 18, 36, 72)]
                u, w = sorted(moves(n))
                need(set(moves(u)) == {A, B} and set(moves(w)) == {B, C}, group)
                need(set(moves(B)) <= set(moves(A) + moves(C)), group)
        for x, y, z, w in itertools.product(range(-1, 2), repeat=4):
            A, B, C = val([x, y]), val([x, z]), val([z, w])
            need(val([val([A, B]), val([B, C])]) == B and val([-1, 1]) == 1, group)
        for j in range(12):
            for e in (-1, 1):
                need(form(4 * pow(9, j) + e) == (4 * pow(8, j) + e, j), group)
    elif group == "rows":
        for q in range(1, 52, 2):
            for e in (-1, 1):
                for k in range(2, 10):
                    row = [(q << i) + e for i in (k - 1, k, k + 1)]
                    if row[0] > 1:
                        need(set(moves(row[1])) <= set(moves(row[0]) + moves(row[2])), group)
                    if k >= 3:
                        need(set(moves(row[1])) == {(3 * q << i) + e for i in (k - 2, k - 1)}, group)
                if q % 3:
                    for h in range(3, 14):
                        target = (q << h) + e
                        if target % 3 == 0:
                            pred = divmod(target, 3)[0]
                            need(set(moves(pred)) == {q, (q << (h - 1)) + e}, group)
    elif group == "bound":
        need([bound(i) for i in range(1, 21)] == B20, group)
    elif group == "escape":
        vals = finite_ranks(801)
        need(vals.get(3) == vals.get(5) == 1 and vals.get(7) == -1, group)
        need(exits({5, 7}, vals) == {1}, group)
        c, ok, big, term = cycles(7, vals)
        need(c == C24[:7] and ok == sum(c), group)
    elif group == "allcycles":
        c, ok, big, term = cycles(24, finite_ranks(40001))
        need(c == C24 and ok == sum(c) == 63441 and big == 27307, group)
        need(len(term) == 3 and (5, 7) in term, group)
    else:
        raise ValueError(group)


MUTANTS = [
    ("moves", "divmod(n, n & -n)[0]", "n >> 1"),
    ("moves", "odd(3 * n - 1)", "odd(3 * n + 1)"),
    ("reduction", "return -min(kids)", "return -max(kids)"),
    ("reduction", "8 * divmod(m, 9)[0]", "7 * divmod(m, 9)[0]"),
    ("reduction", "if n % 4 == 1 else", "if n % 4 == 3 else"),
    ("bound", "k in (s, s + 1)", "k in (s,)"),
    ("bound", "pow(3 * m + 1, h)", "pow(3 * m, h)"),
    ("bound", "return m - 2", "return m - 4"),
    ("escape", "if t not in seen and", "if t in seen and"),
    ("escape", "depth in allowed", "depth + 1 in allowed"),
    ("escape", "bylen[depth - 1] += 1", "bylen[depth - 1] += 2"),
]

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) > 1:
        test(sys.argv[1])
        return
    source = Path(__file__).read_bytes()
    need(all(x < 128 for x in source) and 13 not in source, "ascii-lf")
    need(all(len(line) <= 115 for line in source.splitlines()), "width")
    need(not any(bytes([x]) in source for x in (47, 92)), "slash")
    need(bytes([42, 42]) not in source, "power")
    for group in sorted({m[0] for m in MUTANTS} | {"allcycles", "rows"}):
        test(group)
    header, sep, tail = source.decode("ascii").partition("MUTANTS =")
    with TemporaryDirectory() as tmp:
        for idx, (group, old, new) in enumerate(MUTANTS, 1):
            need(header.count(old) == 1, "mutation-anchor-" + str(idx))
            file = Path(tmp).joinpath("mutant_" + str(idx) + ".py")
            file.write_bytes((header.replace(old, new) + sep + tail).encode("ascii"))
            runs = []
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(file), group]
                out = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
                runs.append((out.returncode, out.stdout, out.stderr))
            want = (41, ("FAIL " + group + chr(10)).encode("ascii"), b"")
            need(runs == [want, want], "mutation-result-" + str(idx))
            print("KILL", idx, group, 41)
    print("ALTHOFER_CYCLES24_VERIFIED", len(MUTANTS))


if __name__ == "__main__":
    main()
