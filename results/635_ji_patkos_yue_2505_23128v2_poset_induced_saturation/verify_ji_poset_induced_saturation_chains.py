"""Finite certificates for induced saturation by chain unions. No external dependencies."""
import subprocess
import sys
import tempfile
from functools import lru_cache
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(ok, why):
    if not ok:
        raise Failure(why)


# The families use decimal incidence masks, with the most significant place denoting the bulk.
ROWS = (
    ((2, 1), 2, "0 1 2 3"),
    ((3, 2), 3, "0 1 2 3 4 5 6 7"),
    ((3, 1, 1), 4, "0 2 3 4 6 9 11 12 13 15"),
    ((2, 2, 1), 4, "0 3 4 5 6 9 10 11 12 15"),
    ((3, 3, 2), 5, "0 1 4 5 6 7 8 10 12 18 19 21 25 26 27 29 30 31"),
    ((2, 2, 2, 1), 5, "0 1 2 3 4 5 6 11 13 14 19 21 22 27 29 30 31"),
    ((2, 2, 1, 1), 5, "0 4 5 6 8 11 19 20 23 25 26 28 31"),
    ((3, 3, 2, 2), 6, "0 1 2 3 4 6 8 9 10 14 15 17 18 21 24 27 30 31 "
     "32 33 37 38 41 43 46 47 49 52 54 55 57 61 62 63"),
    ((3, 3, 3, 1), 6, "0 4 6 7 8 10 12 13 14 16 19 20 21 22 23 25 27 28 31 32 35 37 "
     "38 40 41 43 44 45 46 49 50 51 52 53 54 55 56 57 58 60 61 63"),
)


def lt(x, y):
    return x != y and x & y == x


def cross(x, y):
    return x & y not in (x, y)


def check_copy(chains, p, board):
    if tuple(map(len, chains)) != p:
        return False
    flat = [x for c in chains for x in c]
    if len(set(flat)) != sum(p) or not set(flat) <= set(board):
        return False
    for i, c in enumerate(chains):
        for j, x in enumerate(c):
            for k, e in enumerate(chains):
                for t, y in enumerate(e):
                    if lt(x, y) != (i == k and j < t):
                        return False
    return True


def witness(board, p):
    vals = sorted(set(board))
    pos = {x: i for i, x in enumerate(vals)}
    opts = {s: [] for s in set(p)}
    for x in vals:
        paths = {x: (x,)}
        for size in range(1, max(p) + 1):
            if size in opts:
                for y, path in paths.items():
                    allow = sum(1 << pos[z] for z in vals if cross(z, x) and cross(z, y))
                    ends = (1 << pos[x]) | (1 << pos[y])
                    opts[size].append((ends, allow, path))
            paths = {z: path + (z,) for y, path in paths.items() for z in vals if lt(y, z)}

    @lru_cache(None)
    def choose(i, live):
        if i == len(p):
            return ()
        for ends, allow, path in opts[p[i]]:
            if ends & live == ends:
                more = choose(i + 1, live & allow)
                if more is not None:
                    return (path,) + more
        return None

    return choose(0, (1 << len(vals)) - 1)


def lift(x, h, t):
    q = 1 << h
    bulk = ((1 << t) - 1) << h
    return (x & (q - 1)) | (bulk if x & q else 0)


def project(x, h, t):
    q = 1 << h
    bulk = x >> h
    state = 0 if not bulk else 3 if bulk == (1 << t) - 1 else 1
    return (x & (q - 1)) | (state << h)


def templates():
    count = 0
    raw = 0
    summary = []
    for p, d, text in ROWS:
        base = tuple(map(int, text.split()))
        h = d - 1
        src = {lift(y, h, 2) for y in base}
        need(len(src) == len(base), "collapsed family")
        need(witness(src, p) is None, "internal copy")
        cases = {}
        for qstate in (0, 1, 3):
            for z in range(1 << h):
                x = z | (qstate << h)
                if x in src:
                    continue
                w = witness(src | {x}, p)
                need(w is not None and check_copy(w, p, src | {x}), "finite outsider")
                need(any(x in c for c in w), "unused outsider")
                cases[x] = w
        need(len(cases) + len(base) == 3 << h, "type coverage")
        raw += len(cases)
        for t in (1, 2, 3, 4):
            maps = {lift(y, h, 2): lift(y, h, t) for y in base}
            board = set(maps.values())
            need(witness(board, p) is None, "lift freed a forbidden copy")
            for x in range(1 << (h + t)):
                if x in board:
                    continue
                key = project(x, h, t)
                w = tuple(tuple(x if y == key else maps[y] for y in c) for c in cases[key])
                need(check_copy(w, p, board | {x}), "concrete outsider")
                count += 1
        summary.append((p, len(base), len(cases)))
    return summary, raw, count


def linear_choices(n, p):
    m, k = len(p), min(p)
    h = max(0, k - 3)
    r = m - 1
    start = h + r
    top = (1 << n) - 1
    aux = (1 << h) - 1
    tail = list(range(start, n))
    need(len(tail) >= 3, "short test board")
    prefix = [0]
    for a in tail:
        prefix.append(prefix[-1] | (1 << a))
    seed = {s | (1 << j) for j in range(h, start) for s in prefix}
    if k == 2:
        seed.update(1 << a for a in tail)
    if k >= 3:
        for a in tail:
            for z in range(1 << h):
                seed.add(z | (1 << a))
                seed.add(z | ((top ^ aux) ^ (1 << a)))
    successes, exceptional = 0, 0
    for x in range(1 << n):
        present = [a for a in tail if x & (1 << a)]
        absent = [a for a in tail if not x & (1 << a)]
        if not present or not absent or max(present) - min(absent) < max(p):
            exceptional += 1
            continue
        if x in seed:
            continue
        a, b = min(absent), max(present)
        chains = []
        for s, size in enumerate(p[:-1]):
            first = a - start + 1
            chains.append(tuple((1 << (h + s)) | prefix[first + j] for j in range(size)))
        if k == 1:
            last = [x]
        elif k == 2:
            last = [1 << b, x]
        else:
            val = 0
            last = [1 << b]
            for j in range(h):
                if x & (1 << j):
                    val |= 1 << j
                    last.append(val | (1 << b))
            last.append(x)
            cap = (top ^ aux) ^ (1 << a)
            last.append(val | cap)
            for j in range(h):
                if not x & (1 << j):
                    val |= 1 << j
                    last.append(val | cap)
        chains.append(tuple(last))
        need(check_copy(chains, p, seed | {x}), "prefix-strip construction")
        successes += 1
    bound = (1 << start) * (1 + len(tail) * (1 << (max(p) - 1)))
    need(exceptional <= bound, "exception count")
    return seed, successes, exceptional


def quick():
    need(lt(1, 3) and not lt(3, 3) and not lt(3, 1), "order convention")
    need(cross(3, 5) and not cross(1, 3) and not cross(2, 2), "incomparability")
    controls = [
        ({1, 3, 4}, (2, 1), True),
        ({1, 3, 7}, (2, 1), False),
        ({1, 3, 7, 8}, (3, 1), True),
        ({1, 3, 5, 7}, (3, 1), False),
        ({1, 3, 7, 8, 24, 56, 64, 192}, (3, 3, 2), True),
    ]
    for board, p, yes in controls:
        w = witness(board, p)
        need((w is not None) == yes, "tiny positive/negative")
        if yes:
            need(check_copy(w, p, board), "tiny witness")
    for h in range(1, 5):
        for t in range(1, 5):
            for x in range(1 << (h + 1)):
                wanted = x % (1 << h)
                if x >= (1 << h):
                    wanted += sum(2 ** j for j in range(h, h + t))
                need(lift(x, h, t) == wanted, "tail expansion")
            for x in range(1 << (h + t)):
                digits = [bool(x & (1 << j)) for j in range(h, h + t)]
                code = 3 if all(digits) else 1 if any(digits) else 0
                need(project(x, h, t) == x % (1 << h) + code * (1 << h), "tail projection")
    need(not check_copy(((1, 3), (7,)), (2, 1), {1, 3, 7}), "cross edge accepted")
    need(not check_copy(((3, 1), (4,)), (2, 1), {1, 3, 4}), "reversal accepted")
    need(not check_copy(((1, 3), (4,)), (2, 1), {1, 4}), "external vertex accepted")
    need(not check_copy(((1, 3), (4,)), (2, 2), {1, 3, 4}), "wrong cardinality")
    lin = []
    for n, p in [(7, (3, 2, 1)), (7, (3, 2)), (8, (3, 3, 3)), (10, (5, 4)), (11, (5, 5))]:
        seed, hits, exc = linear_choices(n, p)
        need(witness(seed, p) is None, "linear seed internal copy")
        need(hits > 0, "empty linear test")
        lin.append((len(seed), hits, exc))
    expected = [(12, 64, 64), (13, 85, 40), (26, 170, 80), (40, 692, 320), (72, 1384, 640)]
    need(lin == expected, "prefix-strip counts")
    return lin


def reduction_tests():
    for p in [(2, 1), (3, 2), (3, 1, 1), (2, 2, 1)]:
        n = 6
        f, _, _ = linear_choices(n, p)
        universe = set(range(1 << n))
        for x in sorted(universe - f):
            if witness(f | {x}, p) is None:
                f.add(x)
        need(witness(f, p) is None, "completed seed not free")
        for x in sorted(universe - f):
            w = witness(f | {x}, p)
            need(w is not None and check_copy(w, p, f | {x}), "completed seed not saturated")


CHANGES = (
    ("return x != y and x & y == x",
     "return x & y == x"),
    ("return x & y not in (x, y)",
     "return x != y"),
    ("if tuple(map(len, chains)) != p:",
     "if tuple(map(len, chains)) == p:"),
    ("if len(set(flat)) != sum(p) or not set(flat) <= set(board):",
     "if len(set(flat)) != sum(p):"),
    ("if lt(x, y) != (i == k and j < t):",
     "if lt(x, y) != (i == k and j > t):"),
    ("paths = {x: (x,)}",
     "paths = {}"),
    ("for size in range(1, max(p) + 1):",
     "for size in range(1, max(p)):"),
    ("allow = sum(1 << pos[z] for z in vals if cross(z, x) and cross(z, y))",
     "allow = 0"),
    ("paths = {z: path + (z,) for y, path in paths.items() for z in vals if lt(y, z)}",
     "paths = {z: path + (z,) for y, path in paths.items() for z in vals if lt(z, y)}"),
    ("if ends & live == ends:",
     "if ends & live == 0:"),
    ("more = choose(i + 1, live & allow)",
     "more = choose(i + 1, live | allow)"),
    ("return choose(0, (1 << len(vals)) - 1)",
     "return choose(0, 0)"),
    ("bulk = ((1 << t) - 1) << h",
     "bulk = (1 << t) << h"),
    ("return (x & (q - 1)) | (bulk if x & q else 0)",
     "return (x & (q - 1)) | (bulk if not x & q else 0)"),
    ("bulk = x >> h",
     "bulk = x >> (h + 1)"),
    ("state = 0 if not bulk else 3 if bulk == (1 << t) - 1 else 1",
     "state = 0 if not bulk else 1 if bulk == (1 << t) - 1 else 3"),
    ("return (x & (q - 1)) | (state << h)",
     "return (x & (q - 1)) | state"),
    ("h = max(0, k - 3)",
     "h = max(0, k - 2)"),
    ("r = m - 1",
     "r = m"),
    ("start = h + r",
     "start = h + r + 1"),
    ("top = (1 << n) - 1",
     "top = (1 << n) - 2"),
    ("aux = (1 << h) - 1",
     "aux = 1 << h"),
    ("prefix.append(prefix[-1] | (1 << a))",
     "prefix.append(1 << a)"),
    ("seed = {s | (1 << j) for j in range(h, start) for s in prefix}",
     "seed = {s for j in range(h, start) for s in prefix}"),
    ("seed.update(1 << a for a in tail)",
     "seed.update(1 << tail[0] for a in tail)"),
    ("seed.add(z | (1 << a))",
     "seed.add(z)"),
    ("seed.add(z | ((top ^ aux) ^ (1 << a)))",
     "seed.add(z | (top ^ aux))"),
    ("if not present or not absent or max(present) - min(absent) < max(p):",
     "if not present or not absent or max(present) - min(absent) <= max(p):"),
    ("first = a - start + 1",
     "first = a - start"),
    ("chains.append(tuple((1 << (h + s)) | prefix[first + j] for j in range(size)))",
     "chains.append(tuple((1 << (h + s)) | prefix[first + j] for j in range(size - 1)))"),
    ("last = [x]",
     "last = [0]"),
    ("last = [1 << b, x]",
     "last = [1 << a, x]"),
    ("last = [1 << b]",
     "last = [1 << a]"),
    ("last.append(val | (1 << b))",
     "last.append(val | (1 << a))"),
    ("cap = (top ^ aux) ^ (1 << a)",
     "cap = (top ^ aux) ^ (1 << b)"),
    ("if not x & (1 << j):",
     "if x & (1 << j):"),
)


def mutants():
    src = Path(__file__).read_bytes().decode("ascii")
    lines = src.splitlines()
    total = 0
    for j, (old, new) in enumerate(CHANGES):
        at = [i for i, row in enumerate(lines) if row.strip() == old]
        need(len(at) == 1, "ambiguous edit " + str(j + 1))
        i = at[0]
        out = lines[:]
        out[i] = lines[i][:len(lines[i]) - len(lines[i].lstrip())] + new
        with tempfile.TemporaryDirectory() as tmp:
            child = Path(os.path.join(tmp, "changed.py"))
            child.write_bytes(("\n".join(out) + "\n").encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            proc = subprocess.run(cmd + [str(child), "--case"], capture_output=True, timeout=90)
            need(proc.returncode == 11 and proc.stdout == b"REJECT\n" and not proc.stderr,
                 "mutation survived or crashed: " + str(j + 1))
        total += 1
    return total


def main():
    if sys.argv[1:] == ["--case"]:
        try:
            quick()
        except Failure:
            print("REJECT")
            return 11
        print("ACCEPT")
        return 0
    if sys.argv[1:] == ["--mutate"]:
        quick()
        print("Physical one-line mathematical mutations rejected:", mutants())
        return 0
    need(not sys.argv[1:], "unknown option")
    print("Linear seeds (size, constructed witnesses, exceptional words):", quick())
    rows, types, hits = templates()
    for p, size, outsiders in rows:
        print("Lengths", p, "size", size, "external types", outsiders)
    print("External types:", types, "exact lifted outsiders:", hits)
    reduction_tests()
    print("Four greedy completions are free and saturated.")
    return 0


if __name__ == "__main__":
    sys.exit(main())
