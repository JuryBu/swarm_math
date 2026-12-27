from __future__ import annotations

import argparse
import itertools
import pathlib
import subprocess
import sys
import tempfile


def check(condition, label):
    if not condition:
        raise ValueError(label)


def bit(i):
    return 1 << i


def has(mask, i):
    return bool(mask & bit(i))


def universe(n):
    return bit(n) - 1


def hull(n, edges):
    row = [bit(i) for i in range(n)]
    for a, b in edges:
        row[a] |= bit(b)
    for k in range(n):
        for i in range(n):
            if has(row[i], k):
                row[i] |= row[k]
    return tuple(row)


def independent(n, edges):
    reached = {(i, i) for i in range(n)} | set(edges)
    while True:
        more = {(a, d) for a, b in reached for c, d in reached if b == c}
        if more <= reached:
            return reached
        reached.update(more)


def cone(row, v):
    return sum(bit(i) for i in range(len(row)) if has(row[i], v))


def selected(row, proposals, bound):
    eligible = sorted((p, i, j) for p, i, j in proposals
                      if max(p, i, j) <= bound and not has(row[i], j))
    return eligible[0] if eligible else None


def outputs(n, locked_cone, negative):
    if locked_cone is None:
        return 0
    if negative:
        return universe(n) ^ locked_cone
    return locked_cone


def holds(n, listed, negative):
    return universe(n) ^ listed if negative else listed


def step(n, events, proposals, bound, lock):
    if lock is not None:
        return lock
    edges = [(a, b) for a, b in events if max(a, b) <= bound]
    row = hull(n, edges)
    hit = selected(row, proposals, bound)
    if hit is None:
        return None
    p, i, j = hit
    return (bound, p, i, j, cone(row, j))


def imp(x, y):
    return (not x) or y


def diamond(frame, mask):
    return sum(bit(w) for w, after in enumerate(frame) if after & mask)


def frame_ok(frame):
    return all(not has(row, i) and all(not has(row, j) or (frame[j] | row) == row
                                       for j in range(len(frame))) for i, row in enumerate(frame))


def theta(c, u):
    return c and not u


def hard_edge(a, b, k):
    return a == b or (a % 2 == 0 and b == a + 1 and has(k, a // 2))


def edges_from(seq, mask):
    return [pair for j, pair in enumerate(seq) if has(mask, j)]


def snapshot_tests():
    graphs = preorders = nonedges = 0
    for n in range(1, 5):
        pairs = list(itertools.product(range(n), repeat=2))
        off = [p for p in pairs if p[0] != p[1]]
        found = set()
        for key in range(bit(len(off))):
            edges = edges_from(off, key)
            row = hull(n, edges)
            reached = independent(n, edges)
            check({(i, j) for i, j in pairs if has(row[i], j)} == reached, 'path closure')
            graphs += 1
            if row in found:
                continue
            found.add(row)
            for v in range(n):
                mask = cone(row, v)
                truth = {x for x in range(n) if (x, v) in reached}
                check({x for x in range(n) if has(mask, x)} == truth, 'cone orientation')
                for negative in (False, True):
                    actual = outputs(n, mask, negative)
                    expected = {x for x in range(n) if (x in truth) != negative}
                    check({x for x in range(n) if has(actual, x)} == expected, 'sign branch')
                    facts = holds(n, actual, negative)
                    check(facts == mask, 'frozen truth for both signs')
                    for i, j in reached:
                        check(imp(has(facts, j), has(facts, i)), 'positive edge')
                for i in range(n):
                    if (i, v) not in reached:
                        check(has(mask, v) and not has(mask, i), 'separation')
                        nonedges += 1
        check(len(found) == (1, 4, 29, 355)[n - 1], 'labelled preorder count')
        preorders += len(found)
    return graphs, preorders, nonedges


def reference_step(n, edges, proposals, s, prior):
    if prior:
        return prior
    reach = independent(n, [(a, b) for a, b in edges if a <= s and b <= s])
    for p, i, j in sorted(proposals):
        if p <= s and i <= s and j <= s and (i, j) not in reach:
            c = sum(2 ** x for x in range(n) if (x, j) in reach)
            return s, p, i, j, c
    return None


def stream_tests():
    n = 3
    es = [None, (0, 1), (1, 2), (2, 0), (1, 0), (0, 2)]
    ps = [None, (1, 0, 1), (2, 0, 2), (0, 2, 0), (0, 1, 0)]
    events = list(itertools.product(es, ps))
    total = locked = 0
    for stream in itertools.product(events, repeat=3):
        edges = []
        proposals = []
        lock = reference = None
        for s, (edge, proof) in enumerate(stream):
            if edge is not None:
                edges.append(edge)
            if proof is not None:
                proposals.append(proof)
            lock = step(n, edges, proposals, s, lock)
            reference = reference_step(n, edges, proposals, s, reference)
            check(lock == reference, 'persistent bounded stage trace')
        if lock is not None:
            locked += 1
        total += 1
    return total, locked


def frames_test():
    count = valu = monotone = splits = 0
    for n in range(1, 5):
        pairs = list(itertools.combinations(range(n), 2))
        for e in range(bit(len(pairs))):
            rel = set(edges_from(pairs, e))
            frame = tuple(sum(bit(j) for i, j in rel if i == k) for k in range(n))
            ok = all((a, d) in rel for a, b in rel for c, d in rel if b == c)
            check(frame_ok(frame) == ok, 'transitive frame')
            if not ok:
                continue
            count += 1
            top = universe(n)
            dtop = diamond(frame, top)
            for x in range(top + 1):
                dx = diamond(frame, x)
                want = {i for i, j in rel if has(x, j)}
                check({i for i in range(n) if has(dx, i)} == want, 'existential accessibility')
                for y in range(top + 1):
                    valu += 1
                    if x & ~y == 0:
                        check(dx & ~diamond(frame, y) == 0, 'modal monotonicity')
                        monotone += 1
            for i in range(n):
                if frame[i]:
                    for neg in (False, True):
                        q = holds(n, 0 if neg else top, neg)
                        p = holds(n, top if neg else 0, neg)
                        check(has(dtop, i) and has(diamond(frame, q), i), 'conditional top')
                        check(not has(diamond(frame, p), i), 'conditional bottom')
                        check(not imp(has(diamond(frame, q), i), has(diamond(frame, p), i)), 'refuted arrow')
                        splits += 1
    return count, valu, monotone, splits


def special_tests():
    check(imp(True, False) is False and imp(False, True), 'material direction')
    check(universe(3) == 7 and bit(4) == 16, 'bits')
    check(frame_ok((2, 0)) and not frame_ok((1,)) and not frame_ok((2, 4, 0)), 'strict frames')
    check(diamond((6, 4, 0), 4) == 3 and diamond((6, 4, 0), 0) == 0, 'diamond sample')
    check(outputs(3, None, False) == outputs(3, None, True) == 0, 'silence is not a freeze')
    check(holds(3, 1, False) == 1 and holds(3, 1, True) == 6, 'raw signed observation')
    g = [(0, 1), (1, 2)]
    check(hull(4, g) == (7, 6, 4, 8), 'saturated chain')
    check(cone((7, 6, 4, 8), 2) == 7, 'proper direction')
    a = step(3, [(0, 2)], [(0, 0, 1)], 1, None)
    check(a == (1, 0, 0, 1, 2), 'trigger record')
    check(step(3, g, [(1, 2, 0)], 2, a) == a, 'irreversible freeze')
    check(step(3, [(0, 1)], [(1, 0, 1)], 1, None) is None, 'edge before complaint')
    check(step(3, [(2, 1)], [(1, 2, 0)], 1, None) is None, 'endpoint cutoff')
    check(step(3, [(2, 1)], [(0, 0, 1)], 1, None)[-1] == 2, 'filter edges before closure')
    check(step(3, [], [(2, 0, 1)], 1, None) is None, 'proof cutoff')
    check(step(3, [], [(1, 0, 2), (0, 0, 1)], 2, None) == (2, 0, 0, 1, 2), 'tie order')
    check(outputs(4, 2, True) == 13 and outputs(4, 2, False) == 2, 'complement beyond stored bound')
    check(not has(a[-1], 0) and has(cone(hull(3, [(0, 1)]), 1), 0), 'late-edge failure without lock')
    for c, x, y in itertools.product((False, True), repeat=3):
        check(theta(c, x) == (c and not x), 'conditional inconsistency')
        check(imp(theta(c, y), theta(c, x)) == imp(c, imp(x, y)), 'deduction with base shift')
    for k in range(16):
        rel = {(x, y) for x in range(8) for y in range(8) if hard_edge(x, y, k)}
        wanted = {(x, x) for x in range(8)} | {(2 * j, 2 * j + 1) for j in range(4) if k & (2 ** j)}
        check(rel == wanted and independent(8, rel) == rel, 'independent hardness pairs')


def verify():
    special_tests()
    print('graphs, labelled preorders, pointed nonedges:', *snapshot_tests())
    print('three-stage streams, streams with locks:', *stream_tests())
    print('strict frames, valuations, inclusions, signed splits:', *frames_test())
    print('Finite semantic and program invariants only; not an arithmetic proof checker.')


# Split target literals at runtime so physical replacements cannot change the mutation table itself.
def mutations():
    return [
        ('return 1 ', '<< i', '>> i'),
        ('return bool(mask ', '& bit(i)', '| bit(i)'),
        ('return bit(n) ', '- 1', '+ 1'),
        ('row = [', 'bit(i) for i in range(n)]', '0 for i in range(n)]'),
        ('row[a] ', '|= bit(b)', '|= bit(a)'),
        ('for k in ', 'range(n):', 'range(1):'),
        ('if has(row[i], ', 'k):', 'i):'),
        ('row[i] ', '|= row[k]', '&= row[k]'),
        ('if has(row[i], ', 'v))', 'i))'),
        ('if max(p, i, j) ', '<= bound', '< bound'),
        ('and not has(row[i], ', 'j))', 'i))'),
        ('return eligible[', '0] if eligible', '-1] if eligible'),
        ('if locked_cone is None:\n        ', 'return 0', 'return 1'),
        ('if negative:\n        return universe(n) ', '^ locked_cone', '| locked_cone'),
        ('    return ', 'locked_cone\n', '0\n'),
        ('return universe(n) ^ listed ', 'if negative else listed', 'if not negative else listed'),
        ('if lock is ', 'not None:\n        return lock', 'None:\n        return lock'),
        ('if max(a, b) ', '<= bound]', '>= 0]'),
        ('if hit is None:\n        ', 'return None', 'return (bound,)'),
        ('return (bound, p, i, j, ', 'cone(row, j))', 'cone(row, i))'),
        ('return (not x) ', 'or y', 'and y'),
        ('in enumerate(frame) if after ', '& mask)', '| mask)'),
        ('return all(not has(row, ', 'i) and all', 'i) or all'),
        ('or (frame[j] | row) ', '== row', '!= row'),
        ('return c and ', 'not u', 'u'),
        ('return a == b or (a % 2 ', '== 0', '== 1'),
        ('and b == a ', '+ 1 and has', '+ 2 and has'),
        ('and has(k, a ', '// 2))', '// 3))'),
    ]


def physical_tests():
    original = pathlib.Path(__file__).read_text(encoding='ascii')
    body, table = original.split('# Split target literals', 1)
    count = 0
    with tempfile.TemporaryDirectory() as tmp:
        for j, (anchor, old, new) in enumerate(mutations()):
            needle = anchor + old
            check(body.count(needle) == 1, 'ambiguous mutation ' + str(j + 1))
            mutant = body.replace(needle, anchor + new, 1) + '# Split target literals' + table
            fname = pathlib.Path(tmp, 'variant_' + str(j + 1) + '.py')
            fname.write_bytes(mutant.encode('ascii'))
            compile(mutant, str(fname), 'exec')
            for flag in ([], ['-O']):
                proc = subprocess.run([sys.executable, '-B', '-S'] + flag + [str(fname), '--child'],
                                      stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False, timeout=60)
                check(proc.returncode == 2 and b'REJECT: ' in proc.stderr, 'uncaught or surviving ' + str(j + 1))
            count += 1
    print('physical one-site variants killed in both modes:', count, '; survivors: 0')


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser()
    parser.add_argument('--mutate', action='store_true')
    parser.add_argument('--child', action='store_true', help=argparse.SUPPRESS)
    args = parser.parse_args()
    try:
        verify()
        if args.mutate and not args.child:
            physical_tests()
    except ValueError as exc:
        print('REJECT:', exc, file=sys.stderr)
        return 2
    return 0


if __name__ == '__main__':
    sys.exit(main())
