from __future__ import annotations

import argparse
import ast
import collections
import functools
import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile


class Check(Exception):
    pass


def ck(test, name):
    if not test:
        raise Check(name)


def alt(w):
    return all(a != b for a, b in zip(w, w[1:])) and all(
        (b - a) * (c - b) < 0 for a, b, c in zip(w, w[1:], w[2:]))


def reduce_word(w):
    v = tuple(k for k, _ in itertools.groupby(w))
    if len(v) < 2:
        return v
    return (v[0],) + tuple(b for a, b, c in zip(v, v[1:], v[2:]) if (b - a) * (c - b) < 0) + (v[-1],)


def padding_path(w):
    core = reduce_word(w)
    v = w
    path = [v]
    while len(v) > len(core):
        j = next(i for i in range(len(v)) if reduce_word(v[:i]+v[i+1:]) == core)
        v = v[:j]+v[j+1:]
        path.append(v + (v[-1],)*(len(w)-len(v)))
    return path


def lower(w):
    n = len(w)
    roots = list(range(n))
    seen = set()
    birth = list(w)
    out = []

    def find(i):
        while roots[i] != i:
            i = roots[i]
        return i

    for i in sorted(range(n), key=lambda j: (w[j], j)):
        x = w[i]
        seen.add(i)
        for j in (i - 1, i + 1):
            if j not in seen:
                continue
            a, b = sorted((find(i), find(j)), key=lambda t: (birth[t], t))
            if a != b:
                if birth[b] < x:
                    out.append((birth[b], x))
                roots[b] = a
    return tuple(sorted(out))


def diagram(w):
    neg = tuple(-x for x in w)
    return lower(w), tuple(sorted((-a, -b) for a, b in lower(neg))), (min(w), max(w))


def active(a, b, c, d, e):
    return (max(b, d) < c < min(a, e)) or (min(b, d) > c > max(a, e))


def local(w):
    for j in range(2, len(w) - 2):
        if active(*w[j-2:j+3]):
            yield w[:j-1] + (w[j+1], w[j], w[j-1]) + w[j+2:]


def orbit(w):
    seen = {w}
    todo = [w]
    while todo:
        v = todo.pop()
        for u in itertools.chain((v[::-1],), local(v)):
            if u not in seen:
                seen.add(u)
                todo.append(u)
    return seen


def cuts(w):
    s = sorted(set(w))
    a = [s[0] - 1] + s
    return tuple((x, y) for x in a for y in a if x <= y)


def colors(x, a, b):
    return 1 if x <= a else (2 if x > b else 0)


def single(x, levels):
    return tuple(colors(x, a, b) for a, b in levels)


def first(k):
    return 1 + (k % 2 == 0)


def runs(k):
    return (k + 1) // 2


def last(k):
    return first(k) if runs(k) % 2 else 3 - first(k)


def merge(a, b):
    if not a or not b:
        return a or b
    return a + 2 * (runs(b) - int(last(a) == first(b)))


def product(s, t):
    return tuple(merge(a, b) for a, b in zip(s, t))


def sig(w, levels):
    z = (0,) * len(levels)
    for x in w:
        z = product(z, single(x, levels))
    return z


def counts(s):
    return tuple(((runs(k) + (first(k) == 1)) // 2, (runs(k) + (first(k) == 2)) // 2) for k in s)


def from_diagram(d, levels):
    lo, up, (m, M) = d
    return tuple((int(m <= a) + sum(x <= a and y > b for x, y in lo),
                  int(M > b) + sum(x > b and y <= a for x, y in up)) for a, b in levels)


def independent(w, levels):
    out = []
    for a, b in levels:
        seq = (colors(x, a, b) for x in w)
        changes = tuple(k for k, _ in itertools.groupby(k for k in seq if k))
        out.append((changes.count(1), changes.count(2)))
    return tuple(out)


def splits(bag):
    n = len(bag) // 2
    for a in sorted(set(itertools.combinations(bag, n))):
        b = list(bag)
        for x in a:
            b.remove(x)
        yield a, tuple(b)


class Grammar:
    def __init__(self, bag):
        self.levels = cuts(bag)

    @functools.lru_cache(None)
    def table(self, bag):
        if len(bag) == 1:
            return {single(bag[0], self.levels): (1, bag, ())}
        out = {}
        for a, b in splits(bag):
            for s, (ns, v, _) in self.table(a).items():
                for t, (nt, w, _) in self.table(b).items():
                    z = product(s, t)
                    total, least, choices = out.get(z, (0, v+w, []))
                    choices.append((v+w, a, s, b, t))
                    out[z] = (total + ns*nt, min(least, v+w), choices)
        return out

    @functools.lru_cache(None)
    def byrank(self, bag):
        out = collections.defaultdict(list)
        for z, (_, _, c) in self.table(bag).items():
            out[counts(z)].extend(c)
        for c in out.values():
            c.sort()
        return out

    def path(self, w, root=False):
        if len(w) < 2:
            return [w]
        bag = tuple(sorted(w))
        z = sig(w, self.levels)
        T = self.table(bag)
        choices = sorted(T[z][2])
        if root:
            choices = self.byrank(bag)[counts(z)]
        i = len(w) // 2
        u, v = w[:i], w[i:]
        A, B = self.path(u), self.path(v)
        path = [a+v for a in A] + [A[-1]+b for b in B[1:]]
        k = next(k for k, p in enumerate(choices) if p[0] == path[-1])
        path.extend(p[0] for p in reversed(choices[:k]))
        return path


def rewrules(alphabet, n):
    rules = {}
    for w in itertools.product(alphabet, repeat=5):
        for v in local(w):
            if w > v:
                rules[w] = v

    def nf(w):
        while True:
            prev = w
            for i in range(len(w)):
                for k in range(5, len(w)-i+1):
                    v = rules.get(w[i:i+k])
                    if v is not None:
                        w = w[:i]+v+w[i+k:]
                        break
                else:
                    continue
                break
            if w == prev:
                return w

    # All host words through n; equivalent finite-degree completion, including overlaps and inclusions.
    for k in range(5, n+1):
        again = True
        while again:
            again = False
            for w in itertools.product(alphabet, repeat=k):
                a = nf(w)
                for v in local(w):
                    b = nf(v)
                    if a != b:
                        rules[max(a, b)] = min(a, b)
                        again = True
                        a = nf(a)
    return nf


F = (1, 4, 3, 6, 5, 7, 2)
H = (1, 6, 5, 7, 3, 4, 2)
U = (1, 4, 2, 3, 2)
V = (1, 3, 2, 4, 2)
DG = (((2, 7), (3, 4), (5, 6)), ((4, 3), (6, 5)), (1, 7))


def extend(w, t):
    s = 2*t+6
    tail = tuple(3*s-j if j % 2 else 2*s+j for j in range(1, t+1))
    return tuple(x*s for x in w) + tail


def small():
    ck(alt(F) and not alt((1, 2, 3)) and not alt((1, 1)), 'alt')
    ck(reduce_word((1, 1, 2, 4, 4, 3, 2)) == (1, 4, 2), 'core')
    ck(reduce_word((1, 1)) == (1,), 'flat')
    ck(diagram(F) == DG and diagram(H) == DG, 'threshold seven')
    ck(orbit(F).isdisjoint(orbit(H)) and len(orbit(F)) == len(orbit(H)) == 4, 'orbits')
    ck(diagram(U) == diagram(V) and len(orbit(U)) == 2 and V not in orbit(U), 'tie')
    ck(diagram((2, 3, 4, 1)) == diagram((2, 4, 3, 1)), 'fixed samples')
    ck(diagram((0, 1, 4)) == diagram((0, 2, 4)), 'raw')
    ck(diagram((1, 2, 3, 4, 5)) != diagram((1, 4, 3, 2, 5)), 'vacuous swap')
    ck(list(local(F)) == [(1, 4, 3, 7, 5, 6, 2)], 'guard parity')
    ck(active(7, 2, 6, 4, 8) and not active(6, 2, 6, 4, 8), 'strict maximum')
    ck(active(1, 6, 3, 5, 2) and not active(1, 6, 2, 5, 2), 'strict minimum')
    for w in (F, H, U, V, (1,), (4, 3), (3, 3), (2, 4, 1, 1, 4, 2), (3, 3, 2, 1)):
        L = cuts(w)
        ck(counts(sig(w, L)) == from_diagram(diagram(w), L) == independent(w, L), 'two sweeps')
        ck(sig(w, L) == product(sig(w[:1], L), sig(w[1:], L)), 'ports')
    G = Grammar(tuple(sorted(F)))
    T = G.table(tuple(sorted(F)))
    target = from_diagram(DG, G.levels)
    ck(sum(n for s, (n, _, _) in T.items() if counts(s) == target) == 8, 'fiber coefficient')
    p, q = G.path(F, True), G.path(H, True)
    ck(p[-1] == q[-1] == min(orbit(F) | orbit(H)), 'repair target')
    ck(all(diagram(w) == DG for w in p+q), 'repair safety')
    for a, b in (((0, 1, 4), (0, 2, 4)), ((2, 3, 4, 1), (2, 4, 3, 1)), ((5,)*6, (5,)*6)):
        u, v = padding_path(a), padding_path(b)
        ck(u[-1] == v[-1] and all(diagram(z) == diagram(a) and len(z) == len(a) for z in u+v), 'padding')
    ck(len(q) > 1 and len(q) == len(set(q)), 'root pivot')
    for a, b in ((F, H), (U, V)):
        for t in (0, 1, 2, 3, 7, 19, 64):
            f, h = extend(a, t), extend(b, t)
            ck(alt(f) and alt(h) and len(f) == len(a)+t, 'nested')
            ck(diagram(f) == diagram(h) and h not in orbit(f), 'sealed extension')
    return True


def exhaustive():
    result = []
    for n in range(1, 8):
        L = cuts(tuple(range(1, n+1)))
        groups = collections.defaultdict(set)
        G = Grammar(tuple(range(1, n+1)))
        gram = collections.Counter()
        for s, (k, _, _) in G.table(tuple(range(1, n+1))).items():
            gram[counts(s)] += k
        for w in itertools.permutations(range(1, n+1)):
            D = diagram(w)
            target = from_diagram(D, L)
            ck(target == counts(sig(w, L)) == independent(w, L), 'integer rank invariant')
            ck(diagram(reduce_word(w)) == D, 'reduce')
            gram[target] -= 1
            if alt(w):
                groups[D].add(w)
        ck(not any(gram.values()), 'all grammar counts')
        bad = 0
        for D, group in groups.items():
            rest = set(group)
            num = 0
            while rest:
                o = orbit(min(rest))
                ck(o <= rest, 'old moves sound')
                rest -= o
                num += 1
            bad += int(num > 1)
            rep = min(group)
            for w in group:
                path = G.path(w, True)
                ck(path[-1] == rep and all(v in group for v in path), 'all grammar paths')
        result.append((len(groups), bad))
        G.table.cache_clear()
        G.byrank.cache_clear()
    ck(result == [(1, 0), (1, 0), (2, 0), (5, 0), (14, 0), (43, 0), (142, 6)], 'threshold census')
    tie = []
    for n in range(2, 6):
        groups = collections.defaultdict(set)
        for k in range(2, n+1):
            for w in itertools.product(range(1, k+1), repeat=n):
                if len(set(w)) == k and alt(w):
                    groups[diagram(w)].add(w)
        tie.append((len(groups), sum(orbit(min(g)) != g for g in groups.values())))
    ck(tie == [(1, 0), (4, 0), (11, 0), (50, 2)], 'tied threshold')
    nf = rewrules((1, 2, 3, 4), 7)
    for w in itertools.product((1, 2, 3, 4), repeat=7):
        if alt(w):
            o = orbit(w)
            ck(min(nf(w), nf(w[::-1])) == min(o), 'component normal form')
    return result, tie


MUTATIONS = (
    ('a != b for a, b', 'a == b for a, b'),
    ('if (b - a) * (c - b) < 0)', 'if (b - a) * (c - b) > 0)'),
    ('return (v[0],)', 'return (v[-1],)'),
    ('for j in (i - 1, i + 1):', 'for j in (i - 1, i - 1):'),
    ('if birth[b] < x:', 'if birth[b] <= x:'),
    ('out.append((birth[b], x))', 'out.append((birth[a], x))'),
    ('roots[b] = a', 'roots[a] = b'),
    ('neg = tuple(-x for x in w)', 'neg = tuple(x for x in w)'),
    ('(-a, -b) for a, b', '(-b, -a) for a, b'),
    ('(min(w), max(w))', '(max(w), min(w))'),
    ('max(b, d) < c < min(a, e)', 'max(b, d) < c <= min(a, e)'),
    ('min(b, d) > c > max(a, e)', 'min(b, d) > c >= max(a, e)'),
    ('range(2, len(w) - 2)', 'range(2, len(w) - 3)'),
    ('(w[j+1], w[j], w[j-1])', '(w[j-1], w[j], w[j+1])'),
    ('chain((v[::-1],), local(v))', 'chain((v,), local(v))'),
    ('1 if x <= a else', '1 if x < a else'),
    ('(2 if x > b else 0)', '(2 if x >= b else 0)'),
    ('1 + (k % 2 == 0)', '1 + (k % 2 == 1)'),
    ('(k + 1) // 2', 'k // 2'),
    ('if runs(k) % 2 else', 'if not runs(k) % 2 else'),
    ('return a or b', 'return 0'),
    ('last(a) == first(b)', 'last(a) != first(b)'),
    ('int(m <= a)', 'int(m < a)'),
    ('x <= a and y > b', 'x < a and y > b'),
    ('int(M > b)', 'int(M >= b)'),
    ('x > b and y <= a', 'x > b and y < a'),
    ('total + ns*nt', 'total + ns+nt'),
    ('out[z] = (total', 'out[z] = (1 + total'),
    ('p in reversed(choices[:k])', 'p in reversed(choices[:0])'),
    ('v + (v[-1],)*(len(w)-len(v))', 'v + (v[0],)*(len(w)-len(v))'),
    ('range(1, t+1)', 'range(1, t)'),
    ('3*s-j if j % 2', '2*s+j if j % 2'),
)


def mutate():
    src = Path(__file__).read_text(encoding='ascii')
    impl = src.split('MUTATIONS = (')[0]
    suffix = src[len(impl):]
    with tempfile.TemporaryDirectory() as tmp:
        for i, (a, b) in enumerate(MUTATIONS, 1):
            ck(impl.count(a) == 1, 'mutation locator '+str(i))
            mutant = impl.replace(a, b) + suffix
            compile(mutant, 'mutation', 'exec')
            fn = Path(tmp).joinpath('m'+str(i)+'.py')
            fn.write_bytes(mutant.encode('ascii'))
            cmd = [sys.executable, '-B', '-S'] + ['-O'] * sys.flags.optimize + [str(fn), '--child']
            r = subprocess.run(cmd, capture_output=True, env=dict(os.environ))
            ck(r.returncode == 7 and r.stdout.startswith(b'KILL ') and not r.stderr, 'survivor/crash '+str(i))
            print(str(i).zfill(2), r.stdout.decode('ascii').strip())
    print('physical semantic mutants killed:', len(MUTATIONS), 'survivors: 0 crashes: 0')


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    parser = argparse.ArgumentParser()
    parser.add_argument('--mutate', action='store_true')
    parser.add_argument('--child', action='store_true', help=argparse.SUPPRESS)
    args = parser.parse_args()
    if args.child:
        try:
            small()
        except Check as exc:
            print('KILL', exc)
            return 7
        return 0
    raw = Path(__file__).read_bytes()
    ck(raw.isascii() and b'\r' not in raw and max(map(len, raw.splitlines())) <= 115, 'source bytes')
    tree = ast.parse(raw.decode('ascii'))
    ck(not any(isinstance(v, (ast.Assert, ast.Div)) for v in ast.walk(tree)), 'source AST')
    ck(not any(isinstance(v, ast.Constant) and type(v.value).__name__ == 'float'
               for v in ast.walk(tree)), 'floats')
    if args.mutate:
        mutate()
    else:
        small()
        generic, tied = exhaustive()
        print('generic n=1..7 (fibers,disconnected):', generic)
        print('packed tied-inclusive n=2..5:', tied)
        print('ordinary/relative/essential, dual projected runs, grammar counts, tree pivots, normal forms: PASS')
        print('sealed tails t=0,1,2,3,7,19,64; small-n census is finite, not the proof of the all-length theorem')
    return 0


if __name__ == '__main__':
    sys.exit(main())
