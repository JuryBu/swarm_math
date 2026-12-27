from __future__ import annotations

import ast
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path


class CheckFailure(Exception):
    pass


def need(condition, label):
    if not condition:
        raise CheckFailure(label)


# PRODUCTION-BEGIN
def factors(word, width):
    return {word[j:j + width] for j in range(len(word) - width + 1)}


def cyclic(word, width):
    return {''.join(word[(j + k) % len(word)] for k in range(width)) for j in range(len(word))}


def derivative(before, after):
    return len(after) - len(before)


def degree_right(u, layer):
    return {v[-1] for v in layer if v[:-1] == u}


def degree_left(u, layer):
    return {v[0] for v in layer if v[1:] == u}


def edges(u, layer):
    return {(v[0], v[-1]) for v in layer if v[1:-1] == u}


def multiplicity(u, nxt, nxt2):
    return len(edges(u, nxt2)) - len(degree_left(u, nxt)) - len(degree_right(u, nxt)) + 1


def second(a, b, c):
    return len(c) - 2 * len(b) + len(a)


def prolonging(layer, d):
    fibers = {}
    for v in layer:
        u = v[:-d]
        fibers.setdefault(u, set()).add(v[-d:])
    return sum(len(ext) >= 2 for ext in fibers.values())


def widths(k):
    if k <= 5:
        return 1 << (k - 1)
    x = 1 << (1 << (k - 2))
    return (x + k * k - 1) // (k * k)


def cardinal(k):
    return 1 << (1 << (k - 1))


def join_blocks(blocks, gap):
    return {a + '0' * gap + b for a in blocks for b in blocks}


def endpoint_pairs(blocks):
    return {v[:-1] for v in blocks if v[-1] == '1' and v[:-1] + '2' in blocks}


def padded_layers(blocks, width):
    words = set()
    for block in blocks:
        padded = '0' * width + block + '0' * width
        words.update(factors(padded, width))
    return words


def placements(blocks, slack):
    return {'0' * i + b + '0' * (slack - i) for b in blocks for i in range(slack + 1)}


def prefix_sum(blocks):
    n = len(next(iter(blocks)))
    return sum(len({b[:j] for b in blocks}) for j in range(n + 1))


def ratio_flag(delta, denom, numerator, denominator):
    return delta * denominator > denom * numerator


def derived_budget(base, d):
    return base ** d


def cube_slack(k, t):
    return 3 * (t + 1) * (k ** 4) * t * t



def peak_indices(p, n):
    h = n // 2
    a = min(range(h, n), key=lambda i: p[i + 1] - p[i])
    b = 1 + min(range(n, 2 * n), key=lambda i: p[i + 1] - p[i])
    return a, b


def relative_budget(n, p, q):
    return 24 * p * q + 6 * q * n + 2 * n * n


def binary_code(w, alphabet):
    width = max(1, (len(alphabet) - 1).bit_length())
    return ''.join(format(alphabet.index(c), '0%db' % width) for c in w)


def fused(blocks, spine, guest, m):
    n = len(spine)
    center = m // 2
    filler = spine * (center - 1) + guest + spine * (m - center - 2)
    return {a + filler + b for a in blocks for b in blocks}, spine + filler + spine


def tiled_subwords(w, n):
    return [w[j:j + n] for j in range(0, len(w), n)]


def fusion_width(k, old, s):
    target = (k + 1) ** 2 * old
    return old * max(8, (s + target - 1) // target)

# PRODUCTION-END


def literal_linear(w, n):
    spans = (w[a:b] for a in range(len(w) + 1) for b in range(a, len(w) + 1))
    return {s for s in spans if len(s) == n}


def literal_periodic(w, n):
    tape = w * (n + 2)
    return {tape[i:i + n] for i in range(len(w))}


def check_word(w, is_cycle, top):
    layer = cyclic if is_cycle else factors
    oracle = literal_periodic if is_cycle else literal_linear
    levels = [layer(w, m) for m in range(top + 3)]
    for m, a in enumerate(levels):
        need(a == oracle(w, m), 'periodic-oracle' if is_cycle else 'finite-oracle')
    for n in range(top + 1):
        a, b, c = levels[n:n + 3]
        forward = len(b) - len(a)
        need(derivative(a, b) == forward, 'forward-difference')
        L = {}
        R = {}
        E = {}
        letters = set(w)
        for u in a:
            L[u] = {letter for letter in letters if letter + u in b}
            R[u] = {letter for letter in letters if u + letter in b}
            E[u] = {(x, y) for x in letters for y in letters if x + u + y in c}
            need(degree_left(u, b) == L[u], 'left-degree')
            need(degree_right(u, b) == R[u], 'right-degree')
            need(edges(u, c) == E[u], 'actual-pairs')
            expected = len(E[u]) + 1 - (len(L[u]) + len(R[u]))
            need(multiplicity(u, b, c) == expected, 'bilateral-order')
            if is_cycle and (len(L[u]) < 2 or len(R[u]) < 2):
                need(expected == 0, 'ordinary-no-contribution')
        need(sum(len(R[u]) - 1 for u in a) == forward, 'edge-fiber-sum')
        need(second(a, b, c) == derivative(b, c) - forward, 'second-difference')
        need(sum(multiplicity(u, b, c) for u in a) == second(a, b, c), 'bispecial-identity')
        if is_cycle:
            for d in (1, 2):
                full = levels[n + d]
                counts = [sum(v.startswith(u) for v in full) for u in a]
                r = sum(c >= 2 for c in counts)
                need(max(counts, default=0) <= derived_budget(len(letters), d), 'extension-capacity')
                need(prolonging(full, d) == r, 'multiple-extensions')
                need(len(full) - len(a) == sum(c - 1 for c in counts), 'long-degree-sum')
                need(len(full) - len(a) >= r, 'lemma-lower-bound')


def check_exact_scales():
    ns = [widths(i) for i in range(1, 12)]
    need(ns[:7] == [1, 2, 4, 8, 16, 1821, 87652394], 'width-anchor')
    for k, n in enumerate(ns, 1):
        s = cardinal(k)
        need(s == pow(2, pow(2, k - 1)), 'block-count')
        if k > 1:
            need(s == cardinal(k - 1) ** 2, 'ordered-pair-count')
        if k < 6:
            continue
        prev = ns[k - 2]
        need((n - 1) * k * k < cardinal(k - 1) <= n * k * k, 'integer-ceiling')
        need(n >= 3 * prev and s <= k ** 4 * n * n, 'scale-bounds')
        for t in (n, 2 * n + 1):
            need(3 * (t + 1) * s <= cube_slack(k, t), 'cubic-majorant')
            need(cube_slack(k, t) == 3 * (t + 1) * (k * k * t) ** 2, 'cubic-coefficients')


def check_blocks():
    blocks = {'1', '2'}
    for gap in (0, 2, 8):
        old = blocks
        old_n = len(next(iter(old)))
        blocks = join_blocks(old, gap)
        enumerated = {''.join(z) for z in itertools.product(old, ['0' * gap], old)}
        need(blocks == enumerated, 'full-cartesian-gluing')
        n = len(next(iter(blocks)))
        need(n == 2 * old_n + gap and len(blocks) == len(old) ** 2, 'block-count-and-width')
        roots = {v[:-1] for v in blocks}
        need(endpoint_pairs(blocks) == roots and 2 * len(roots) == len(blocks), 'endpoint-pairing')
        p = padded_layers(blocks, n)
        m = padded_layers(blocks, n - 1)
        direct = set()
        for b in blocks:
            direct |= literal_linear('0' * n + b + '0' * n, n)
        need(p == direct, 'padded-window-oracle')
        need(len(p) - len(m) >= len(roots), 'endpoint-derivative')
        need(len(p) <= 2 * prefix_sum(blocks), 'symmetric-boundary-budget')
        for slack in (1, n):
            slide = placements(blocks, slack)
            need(len(slide) == (slack + 1) * len(blocks), 'translation-count')
            need(slide <= padded_layers(blocks, n + slack), 'translate-membership')
        need(prefix_sum(blocks) == sum(len({b[:j] for b in blocks}) for j in range(n, -1, -1)),
             'prefix-count-oracle')
    need(endpoint_pairs({'11', '12', '21'}) == {'1'}, 'unpaired-terminal-excluded')


def check_thresholds():
    for jump, base, num, den, answer in [(1, 2, 1, 2, False), (2, 7, 1, 4, True), (1, 7, 1, 4, False)]:
        need(ratio_flag(jump, base, num, den) == answer, 'strict-ratio')
    p = [1, 2, 2, 3, 6, 6, 7, 14]
    for n in range(1, len(p)):
        h = sum(ratio_flag(p[i] - p[i - 1], p[i - 1], 1, 2) for i in range(1, n + 1))
        need(p[n] * 2 ** h >= 3 ** h * p[0], 'telescoping-budget')
    need([derived_budget(3, d) for d in (0, 1, 2, 4)] == [1, 3, 9, 81], 'continuation-capacity')



def check_peak(p, n):
    a, b = peak_indices(p, n)
    h = n // 2
    ds = [v - u for u, v in zip(p, p[1:])]
    need(h <= a < n < b <= 2 * n, 'valley-range')
    x, y = ds[a], ds[b - 1]
    need(x == min(ds[h:n]) and y == min(ds[n:2 * n]), 'valley-minima')
    if ds[n]:
        need(x >= 1, 'positive-left-valley')
        maximum = max(ds[a:b])
        need(2 * x * x * (p[b] - p[a]) >= a * (maximum - x * (1 + x + y)), 'peak-lemma')
        need(2 * p[n] >= n * x and p[2 * n] >= n * y and 3 * a >= n, 'local-valley-budgets')
    rhs = relative_budget(n, p[n], p[2 * n])
    need(ds[n] * n ** 3 <= p[n] * rhs, 'normalized-peak-bound')
    need(rhs == 2 * n ** 2 + (6 * n + 24 * p[n]) * p[2 * n], 'relative-budget-identity')


def check_codes(w):
    alphabet = ''.join(sorted(set(w)))
    if len(alphabet) < 2:
        return
    z = binary_code(w, alphabet)
    d = (len(alphabet) - 1).bit_length()
    codes = [binary_code(c, alphabet) for c in alphabet]
    need(all(len(c) == d for c in codes) and len(set(codes)) == len(alphabet), 'injective-uniform-code')
    need(''.join(alphabet[int(z[i:i + d], 2)] for i in range(0, len(z), d)) == w, 'code-order')
    for n in range(1, 6):
        orig, nxt = cyclic(w, n), cyclic(w, n + 1)
        rows = [cyclic(z, d * n + j) for j in range(d + 1)]
        need(len(nxt) - len(orig) <= len(rows[-1]) - len(rows[0]), 'coded-branch-transfer')
        for j in range(d):
            m = d * n + j
            upper = d * len(cyclic(w, (m + d - 1) // d + 1))
            need(len(rows[j]) <= upper, 'coded-window-cover')
        for u in orig:
            tails = [binary_code(c, alphabet) for c in degree_right(u, nxt)]
            branches = {t[:j] for t in tails for j in range(d)
                        if {v[j] for v in tails if v[:j] == t[:j]} == {'0', '1'}}
            need(len(branches) + 1 == len(tails), 'prefix-tree-surplus')
            for prefix in branches:
                r = binary_code(u, alphabet) + prefix
                need(all(r + c in rows[len(prefix) + 1] for c in '01'), 'coded-branch-witness')


def check_spines():
    sizes = (8, 9, 8)
    stages = [({'0', '1'}, '0')]
    for m in sizes:
        blocks, spine = stages[-1]
        guest = max(blocks)
        n = len(spine)
        new, anchor = fused(blocks, spine, guest, m)
        need(len(new) == len(blocks) ** 2 and all(len(b) == m * n for b in new), 'fusion-cardinality')
        need(all(b[n * (m // 2):n * (1 + m // 2)] == guest for b in new), 'shared-guest')
        need(anchor.startswith(spine) and anchor.endswith(spine), 'anchor-ends')
        need(anchor in new and sum(anchor != b for b in new) + 1 == len(new), 'anchor-member')
        for ell in (1, 2, 4):
            v = ('0101' * 2)[:ell]
            counts = [sum(w.startswith(v, j) for j in range(len(w) - ell + 1)) for w in new]
            need(max(counts) - min(counts) <= 2 * (n + ell - 1), 'frequency-spread')
        for b in new:
            need(b[n:-n] == anchor[n:-n], 'common-interior')
            slots = tiled_subwords(b, n)
            need(len(slots) == m and set(slots) <= blocks, 'integral-tiling')
            need(all(spine in pair for pair in zip(slots, slots[1:])), 'adjacent-spine')
            for lo, c in stages:
                tiles = tiled_subwords(b, len(c))
                need(set(tiles) <= lo and all(c in pair for pair in zip(tiles, tiles[1:])), 'inherited-adjacency')
        need(2 * len({v[:-1] for v in new}) == len(new), 'fusion-endpoint-branch')
        stages.append((new, anchor))
    for i in range(2):
        blocks, spine = stages[i]
        new, anchor = stages[i + 1]
        n = len(spine)
        N = len(anchor)
        pairs = {anchor + v for v in new} | {v + anchor for v in new}
        for t in range(n, N // 4 + 1):
            all_windows = set().union(*(factors(w, t) for w in pairs))
            need(len(all_windows) <= n + (t + n - 1) * len(blocks), 'isolated-defect-bound')
            one = {spine * (N + 1) + v + spine * (N + 1) for v in blocks}
            cover = set().union(*(factors(w, t) for w in one))
            need(all_windows <= cover, 'single-tile-cover')
        at_scale = set().union(*(factors(w, n) for w in pairs))
        prefix = prefix_sum(blocks)
        suffix = sum(len({v[len(v) - j:] for v in blocks}) for j in range(n + 1))
        need(len(at_scale) <= prefix + suffix, 'boundary-profile-bound')
    s, n = 256, 8
    for k in range(1, 11):
        N = fusion_width(k, n, s)
        need(N % n == 0 and N >= 8 * n and N <= s, 'fusion-scale-interval')
        need(N * (k + 1) ** 2 >= s and (N - n) * (k + 1) ** 2 < s + 8 * n * (k + 1) ** 2,
             'fusion-scale-ceiling')
        if N > 8 * n:
            need((N - n) * (k + 1) ** 2 < s, 'fusion-tight-rounding')
        s, n = s * s, N


def check_math():
    for w in ('00001', '0010111', '00100101101', '0000100110101111', '0' * 29 + '1' * 12 + '01101'):
        p = [len(cyclic(w, n)) for n in range(35)]
        for n in range(2, 18):
            check_peak(p, n)
    for w in ('20102210', 'abccdababd', 'ABCDEEDCCDABAEF', '10101'):
        check_codes(w)
    check_spines()

def run_suite():
    cases = 0
    for size in range(1, 6):
        for v in itertools.product('01', repeat=size):
            w = ''.join(v)
            check_word(w, False, size)
            check_word(w, True, size + 1)
            cases += 2
    for w in ('01210', '120102200', '211021012120'):
        check_word(w, False, len(w))
        check_word(w, True, len(w) + 1)
        cases += 2
    check_math()
    check_blocks()
    check_exact_scales()
    check_thresholds()
    return cases

# Mutation locations are restricted to the production section, never the oracle.
MUTATIONS = [
    ('open-right-window', 'range(len(word) - width + 1)', 'range(len(word) - width)'),
    ('overlength-window', 'word[j:j + width]', 'word[j:j + width + 1]'),
    ('lost-cyclic-origin', 'for j in range(len(word))}', 'for j in range(1, len(word))}'),
    ('reversed-periodic-reading', '(j + k) % len(word)', '(j - k) % len(word)'),
    ('backward-sign', 'len(after) - len(before)', 'len(before) - len(after)'),
    ('right-symbol', '{v[-1] for v in layer', '{v[0] for v in layer'),
    ('left-symbol', '{v[0] for v in layer', '{v[-1] for v in layer'),
    ('left-incidence', 'if v[1:] == u', 'if v[:-1] == u'),
    ('right-incidence', 'if v[:-1] == u', 'if v[1:] == u'),
    ('transposed-ext-graph', '{(v[0], v[-1])', '{(v[-1], v[0])'),
    ('interior-cut', 'if v[1:-1] == u', 'if v[2:] == u'),
    ('missing-empty-edge', 'len(degree_right(u, nxt)) + 1', 'len(degree_right(u, nxt))'),
    ('one-sided-valence', '- len(degree_left(u, nxt))', '+ len(degree_left(u, nxt))'),
    ('flat-second-difference', '- 2 * len(b)', '- len(b)'),
    ('context-key', 'u = v[:-d]', 'u = v[d:]'),
    ('lost-depths', 'add(v[-d:])', 'add(v[-1:])'),
    ('strict-bifurcation', 'sum(len(ext) >= 2', 'sum(len(ext) > 2'),
    ('initial-dyadic-offset', 'return 1 << (k - 1)', 'return 1 << k'),
    ('round-down-scale', '(x + k * k - 1) //', 'x //'),
    ('cardinality-exponent', 'return 1 << (1 << (k - 1))', 'return 1 << (1 << k)'),
    ('linked-blocks', "gap + b for a in blocks", "gap + a for a in blocks"),
    ('short-spacer', "'0' * gap + b", "'0' * (gap + 1) + b"),
    ('fake-family', "and v[:-1] + '2' in blocks", "or v[:-1] + '2' in blocks"),
    ('wrong-paired-end', "if v[-1] == '1'", "if v[0] == '1'"),
    ('loss-of-left-collar', "padded = '0' * width + block + '0' * width", "padded = block + '0' * width"),
    ('missing-last-translate', 'for i in range(slack + 1)', 'for i in range(slack)'),
    ('prefix-omits-full-layer', 'for j in range(n + 1)', 'for j in range(n)'),
    ('threshold-at-equality', 'denominator > denom', 'denominator >= denom'),
    ('reciprocal-threshold', 'delta * denominator > denom * numerator', 'delta * numerator > denom * denominator'),
    ('max-branching-linear', 'return base ** d', 'return base * d'),
    ('nonminimal-valley', 'a = min(range(h, n)', 'a = max(range(h, n)'),
    ('lost-right-scale', 'b = 1 + min(range(n, 2 * n)', 'b = min(range(n, 2 * n)'),
    ('missing-local-factor', '24 * p * q + 6', '24 * q + 6'),
    ('noninjective-code', 'format(alphabet.index(c)', 'format(0'),
    ('spine-instead-of-guest', ' + guest + spine * (m - center - 2)', ' + spine + spine * (m - center - 2)'),
    ('off-center-guest', 'center = m // 2', 'center = m // 2 - 1'),
    ('wrong-right-anchor', 'spine + filler + spine', 'spine + filler + guest'),
    ('misaligned-tiles', 'range(0, len(w), n)', 'range(1, len(w), n)'),
    ('nonintegral-fusion', 'return old * max(8', 'return 1 + old * max(8'),
    ('cubic-coefficient', '(k ** 4) * t * t', '(k ** 3) * t * t'),
]


def get_source():
    return Path(__file__).read_bytes()


def lint(raw):
    need(raw.isascii() and b'\r' not in raw and raw.endswith(b'\n'), 'source-bytes')
    rows = raw.splitlines()
    need(rows[0] == b'from __future__ import annotations', 'future-first')
    need(max(map(len, rows)) <= 115, 'source-width')
    tree = ast.parse(raw)
    need(not any(isinstance(x, (ast.Assert, ast.Div)) for x in ast.walk(tree)), 'source-operations')
    need(not any(isinstance(x, ast.Constant) and type(x.value) is float for x in ast.walk(tree)), 'exact-only')


def run_mutations(raw):
    text = raw.decode('ascii')
    head, mid = text.split('# PRODUCTION-' + 'BEGIN\n', 1)
    production, tail = mid.split('# PRODUCTION-' + 'END\n', 1)
    labels = set()
    with tempfile.TemporaryDirectory() as folder:
        for name, old, new in MUTATIONS:
            need(name not in labels and production.count(old) == 1, 'mutation-site-' + name)
            labels.add(name)
            changed = production.replace(old, new)
            src = head + '# PRODUCTION-BEGIN\n' + changed + '# PRODUCTION-END\n' + tail
            ast.parse(src)
            target = Path(folder, name + '.py')
            target.write_bytes(src.encode('ascii'))
            cmd = [sys.executable, '-B', '-S']
            if sys.flags.optimize:
                cmd.append('-O')
            proc = subprocess.run(cmd + [os.fspath(target), '--worker'], capture_output=True, timeout=90)
            msg = proc.stderr.decode('utf-8').strip()
            need(proc.returncode == 7 and msg.startswith('CHECK:') and '\n' not in msg, 'survivor-' + name)
            print('KILL', name, msg)
    return len(labels)


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding='utf-8', newline='\n')
    if sys.argv[1:] == ['--worker']:
        run_suite()
        return 0
    if sys.argv[1:] not in ([], ['--mutate']):
        print('Usage: python -B -S verifier.py [--mutate]', file=sys.stderr)
        return 2
    raw = get_source()
    lint(raw)
    cases = run_suite()
    killed = run_mutations(raw)
    print('PASS cases=%d mutants=%d' % (cases, killed))
    return 0


if __name__ == '__main__':
    try:
        sys.exit(main())
    except CheckFailure as exc:
        print('CHECK:' + str(exc), file=sys.stderr)
        sys.exit(7)
