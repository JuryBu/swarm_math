"""Independent finite falsification tests for the shift absorption manuscript.

The tests neither construct the infinite quotient nor decide elementary equivalence.
Run with --mutate to create and execute independent, edited source copies.
"""

import functools
import itertools
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Broken(Exception):
    pass


def check(value, label):
    if not value:
        raise Broken(label)


def okcell(a, b, q):
    return a == b or min(a, b) >= (1 << q)


def reply(a, b, taken, q):
    if a == b:
        return taken
    half = 1 << (q - 1)
    if taken < half:
        return taken
    if a - taken < half:
        return b - (a - taken)
    return half


@functools.lru_cache(None)
def pure(a, b, q):
    # Exact full game on one cell; choices modulo permutations of indistinguishable atoms.
    if not q:
        return bool(a) == bool(b)
    for m, n in ((a, b), (b, a)):
        for x in range(m + 1):
            if not any(pure(x, y, q - 1) and pure(m - x, n - y, q - 1) for y in range(n + 1)):
                return False
    return True


def maskclasses(sizes):
    acc = 0
    cells = []
    for size in sizes:
        cells.append(((1 << size) - 1) << acc)
        acc += size
    return tuple(cells)


def splitcells(cells, mask):
    return tuple(z for c in cells for z in (c & mask, c & ~mask))


@functools.lru_cache(None)
def labelled(left, right, q):
    if not q:
        return all(bool(x) == bool(y) for x, y in zip(left, right))
    # Full minimax over actual subsets of all three named colours; no threshold inside the oracle.
    for a, b in ((left, right), (right, left)):
        for x in range(1 + sum(a)):
            child = splitcells(a, x)
            if not any(labelled(child, splitcells(b, y), q - 1) for y in range(1 + sum(b))):
                return False
    return True


def ef():
    count = 0
    for q in range(5):
        for m in range(19):
            for n in range(19):
                check(pure(m, n, q) == okcell(m, n, q), "EF-exact")
                if q and okcell(m, n, q):
                    for x in range(m + 1):
                        y = reply(m, n, x, q)
                        check(0 <= y <= n and okcell(x, y, q - 1) and okcell(m - x, n - y, q - 1), "EF-response")
                        count += 1
    games = 0
    for q, u, w, v in itertools.product(range(3), range(4), range(4), range(2)):
        a, b = maskclasses((1, u, v)), maskclasses((1, w, v))
        check(labelled(a, b, q) == okcell(u, w, q), "EF-colours")
        games += 1
        labelled.cache_clear()
    return count, games


def cut_image(i, t, k):
    if i >= k:
        return (i, t + 1)
    if t >= 0:
        return (i, t + 1)
    j = -t - 1
    if j == 0:
        return None
    j2 = j - 1
    return (i, -j2 - 1)


def cuts():
    tests = 0
    for k, radius in ((1, 3), (2, 2), (3, 1)):
        pts = [(i, t) for i in range(k + 1) for t in range(-radius, radius)]
        # No clipping of either image at the observation window: right endpoints survive.
        pieces = [cut_image(i, t, k) for i, t in pts]
        for mask in range(1 << len(pts)):
            chosen = [j for j in range(len(pts)) if mask >> j & 1]
            whole = {(pts[j][0], pts[j][1] + 1) for j in chosen}
            parts = {pieces[j] for j in chosen} - {None}
            seam = {(i, 0) for j in chosen for i, t in [pts[j]] if i < k and t == -1}
            check(whole - parts == seam and not (parts - whole), "cut-seam")
            tests += 1
    # Count holes in a symmetric observation window by testing global partial inverse/forward maps.
    # Bilateral, forward, backward: the finite endpoint deficit at the left is the actual invariant.
    for radius in range(2, 11):
        bilateral = list(range(-radius, radius + 1))
        ray = list(range(radius))
        for sign in (-1, 1):
            dom = sum(j + sign < 0 for j in ray)
            ran = sum(j - sign < 0 for j in ray)
            hole = dom - ran
            check(hole == -sign, "index")
        check(all(t + 1 - 1 == t for t in bilateral), "line")
    return tests


def rotate(bits, n):
    mask = (1 << n) - 1
    return ((bits << 1) & mask) | (bits >> (n - 1))


def local(n, x, y):
    return (int(y == 0) | (int(y == x) << 1) | (int(rotate(y, n) == x) << 2))


def fv():
    params = queries = 0
    for dims in ((1,), (1, 1), (1, 2), (2, 1, 2), (1, 1, 1)):
        domains = [range(1 << n) for n in dims]
        full = (1 << len(dims)) - 1
        for xs in itertools.product(*domains):
            params += 1
            direct = set()
            for ys in itertools.product(*domains):
                triples = [local(n, x, y) for n, x, y in zip(dims, xs, ys)]
                # Independent product semantics: each equality must hold at EVERY coordinate.
                direct.add(sum((1 << j) for j in range(3) if all(v >> j & 1 for v in triples)))
            supports = [0] * 8
            for i, (n, x) in enumerate(zip(dims, xs)):
                for y in domains[i]:
                    supports[local(n, x, y)] |= 1 << i
            compiled = set()
            # Enumerate all assignments of index atoms to realizable types. Unused types give empty cells.
            cells = [[e for e in range(8) if supports[e] >> i & 1] for i in range(len(dims))]
            for partition in itertools.product(*cells):
                truth = [sum(1 << i for i, e in enumerate(partition) if e >> j & 1) for j in range(3)]
                compiled.add(sum(1 << j for j, support in enumerate(truth) if support == full))
            for table in range(256):
                expect = any(table >> pat & 1 for pat in direct)
                found = any(table >> pat & 1 for pat in compiled)
                check(found == expect, "FV-partition")
                queries += 1
    return params, queries


def edge(i, j, n):
    return (j == i + 1) or (i == n - 1 and j == 0)


def rotation():
    atoms = pairs = instances = 0
    for n in range(1, 9):
        for i, j in itertools.product(range(n), repeat=2):
            check(edge(i, j, n) == (rotate(1 << i, n) == 1 << j), "cycle-atom")
            pairs += 1
        for bits in range(1 << n):
            mso = sum(1 << j for j in range(n) if any((bits >> i & 1) and edge(i, j, n) for i in range(n)))
            check(mso == rotate(bits, n), "cycle-image")
            atoms += n
        for d in (2, 3):
            full = (1 << n) - 1
            # Algebra: exists X whose d translates form a disjoint cover and T^d X = X.
            alg = False
            for bits in range(1 << n):
                v, cover, disjoint = bits, 0, True
                for _ in range(d):
                    disjoint = disjoint and not (v & cover)
                    cover |= v
                    v = rotate(v, n)
                alg |= disjoint and cover == full and v == bits
            # MSO: one colour per point, the successor adds one modulo d (including closing edge).
            mso = any(all(col[(i + 1) % n] == (col[i] + 1) % d for i in range(n))
                      for col in itertools.product(range(d), repeat=n))
            # Projected unary automaton: guess first colour, track expected next colour; accept upon return.
            states = {(c, c) for c in range(d)}
            for _ in range(n):
                states = {(s, (t + 1) % d) for s, t in states}
            accepted = any(s == t for s, t in states)
            check(alg == mso == accepted == (n % d == 0), "cycle-projection")
            instances += 1
    return atoms, pairs, instances


def orbit(step):
    state, seen, hist = 0, {}, []
    while state not in seen:
        seen[state] = len(hist)
        hist.append(state)
        state = step[state]
    lead = seen[state]
    return hist, lead, len(hist) - lead


def dfa():
    count = 0
    for size in range(1, 5):
        for step in itertools.product(range(size), repeat=size):
            seq, lead, period = orbit(step)
            check(0 <= lead < size and 0 < period <= size and lead + period <= size, "DFA-orbit")
            for accept in range(1 << size):
                state = 0
                for n in range(4 * size + 3):
                    slot = n if n < lead else lead + (n - lead) % period
                    check(bool(accept >> state & 1) == bool(accept >> seq[slot] & 1), "DFA-prediction")
                    state = step[state]
                count += 1
    return count


def run():
    a, g = ef()
    c = cuts()
    params, tests = fv()
    atoms, pairs, instances = rotation()
    d = dfa()
    return "EF_moves=%d named_games=%d cut_masks=%d FV_params=%d FV_queries=%d " % (a, g, c, params, tests) + (
        "membership_checks=%d point_pairs=%d colour_instances=%d unary_DFAs=%d" % (atoms, pairs, instances, d)
    )


def mutants():
    return (
        ("EF-exact", "min(a, b) >= (1 << q)", "min(a, b) > (1 << q)"),
        ("EF-exact", "a == b or min", "False or min"),
        ("EF-response", "return b - (a - taken)", "return taken"),
        ("EF-response", "    return half\n", "    return half - 1\n"),
        ("EF-colours", "bool(x) == bool(y) for x, y in zip(left, right)", "True for x, y in zip(left, right)"),
        ("cut-seam", "j = -t - 1", "j = -t"),
        ("cut-seam", "j2 = j - 1", "j2 = j + 1"),
        ("cut-seam", "if i >= k:", "if i > k:"),
        ("index", "hole = dom - ran", "hole = ran - dom"),
        ("FV-partition", "if support == full", "if support != 0"),
        ("FV-partition", "supports[local(n, x, y)] |= 1 << i", "supports[local(n, x, y)] |= 1"),
        ("FV-partition", "if supports[e] >> i & 1", "if True"),
        ("cycle-atom", "i == n - 1 and j == 0", "i == n - 1 and j == 0 and n > 1"),
        ("cycle-atom", "(bits >> (n - 1))", "(bits >> n)"),
        ("cycle-image", "if any((bits >> i & 1)", "if all((bits >> i & 1)"),
        ("cycle-projection", "any(s == t for s, t in states)", "any(s != t for s, t in states)"),
        ("DFA-orbit", "len(hist) - lead", "len(hist) - lead - 1"),
        ("DFA-prediction", "lead + (n - lead) % period", "lead + n % period"),
    )


def mutation_test():
    raw = pathlib.Path(__file__).read_text(encoding="ascii")
    body, catalog = raw.split("\ndef mutants():", 1)
    with tempfile.TemporaryDirectory() as path:
        target = pathlib.Path(path, "edited.py")
        for label, old, new in mutants():
            check(body.count(old) == 1, "mutation-anchor:" + label)
            edited = body.replace(old, new) + "\ndef mutants():" + catalog
            target.write_bytes(edited.encode("ascii"))
            check(target.read_bytes() != raw.encode("ascii"), "mutation-identity")
            options = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
            p = subprocess.run([sys.executable] + options + [str(target)], capture_output=True, timeout=90)
            check(p.returncode == 7 and p.stdout == b"" and p.stderr == ("FAIL " + label + "\n").encode("ascii"),
                  "mutation-survived:" + label + ":" + old)
    return len(mutants())


def main():
    if sys.argv[1:] not in ([], ["--mutate"]):
        raise SystemExit("usage: independent_verify_shift_absorption.py [--mutate]")
    line = run()
    if sys.argv[1:]:
        line += " physical_mutants_killed=%d" % mutation_test()
    print(line)


if __name__ == "__main__":
    try:
        main()
    except Broken as err:
        print("FAIL", err, file=sys.stderr)
        sys.exit(7)
