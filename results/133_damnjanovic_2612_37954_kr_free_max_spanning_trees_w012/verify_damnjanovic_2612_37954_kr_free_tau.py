import itertools
import os
from pathlib import Path
import subprocess
import sys
import tempfile


class MathFault(Exception):
    pass


def ck(test, label):
    if not test:
        raise MathFault(label)


def exact_div(num, den):
    q, r = divmod(num, den)
    if r != 0:
        raise MathFault('inexact-div')
    return q


def popcnt(x):
    c = 0
    while x:
        x &= x - 1
        c += 1
    return c


def bareiss_det(mat):
    n = len(mat)
    if n == 0:
        return 1
    a = [row[:] for row in mat]
    sign = 1
    prev = 1
    for k in range(n - 1):
        if a[k][k] == 0:
            swap_r = -1
            for r in range(k + 1, n):
                if a[r][k] != 0:
                    swap_r = r
                    break
            if swap_r == -1:
                return 0
            a[k], a[swap_r] = a[swap_r], a[k]
            sign = -sign
        piv = a[k][k]
        for i in range(k + 1, n):
            for j in range(k + 1, n):
                num = a[i][j] * piv - a[i][k] * a[k][j]  # M01
                a[i][j] = exact_div(num, prev)
            a[i][k] = 0
        prev = piv
    return sign * a[n - 1][n - 1]


def kirchhoff_trees(n, adj):
    if n <= 1:
        return 1
    m = n - 1
    lap = [[0] * m for _ in range(m)]
    for i in range(m):
        lap[i][i] = popcnt(adj[i])  # M02
        for j in range(m):
            if i != j and ((adj[i] >> j) & 1):
                lap[i][j] = -1  # M03
    return bareiss_det(lap)


def graph_diameter(n, adj):
    full = (1 << n) - 1
    diam = 0
    for s in range(n):
        vis = 1 << s
        cur = 1 << s
        dist = 0
        while cur:
            nxt = 0
            tmp = cur
            while tmp:
                b = tmp & (-tmp)
                u = b.bit_length() - 1
                nxt |= adj[u]
                tmp ^= b
            nxt &= (~vis)
            if nxt:
                dist += 1  # M04
                vis |= nxt
            cur = nxt
        if vis != full:
            return -1
        if dist > diam:
            diam = dist
    return diam


def has_clique_r(n, adj, r):
    for sub in itertools.combinations(range(n), r):
        ok = True
        for i in range(r):
            for j in range(i + 1, r):
                if not ((adj[sub[i]] >> sub[j]) & 1):
                    ok = False
                    break
            if not ok:
                break
        if ok:
            return True
    return False


def canon_graph(n, adj):
    best = None
    for perm in itertools.permutations(range(n)):
        bits = 0
        pos = 0
        for i in range(n):
            u = perm[i]
            for j in range(i + 1, n):
                if (adj[u] >> perm[j]) & 1:
                    bits |= (1 << pos)
                pos += 1
        if best is None or bits < best:
            best = bits
    return best


def layered_clique_chain(sizes):
    n = sum(sizes)
    adj = [0] * n
    layers = []
    pos = 0
    for sz in sizes:
        layers.append(list(range(pos, pos + sz)))
        pos += sz
    for idx, lay in enumerate(layers):
        for u in lay:
            for v in lay:
                if u != v:
                    adj[u] |= (1 << v)
        if idx + 1 < len(layers):
            for u in lay:
                for v in layers[idx + 1]:
                    adj[u] |= (1 << v)
                    adj[v] |= (1 << u)
    return n, adj, layers


def verify_all(slow):
    for d in range(3, 7):
        n0, adj0, _ = layered_clique_chain([1] * (d + 1))
        ck(graph_diameter(n0, adj0) == d and kirchhoff_trees(n0, adj0) == 1, 'w0')
        for k in range(1, d):
            sz1 = [1] * k + [2] + [1] * (d - k)
            n1, adj1, _ = layered_clique_chain(sz1)
            ck(
                graph_diameter(n1, adj1) == d
                and not has_clique_r(n1, adj1, 4)
                and kirchhoff_trees(n1, adj1) == 8,  # M05
                'w1',
            )
        for k in range(1, d - 1):
            sz2 = [1] * k + [2, 2] + [1] * (d - 1 - k)
            n2, adj2, _ = layered_clique_chain(sz2)
            ck(
                graph_diameter(n2, adj2) == d
                and not has_clique_r(n2, adj2, 5)
                and kirchhoff_trees(n2, adj2) == 100,  # M06
                'w2-r5',
            )

    _, adj_end, _ = layered_clique_chain([2, 2, 1, 1])
    _, adj_mid3, _ = layered_clique_chain([1, 3, 1, 1])
    ck(kirchhoff_trees(6, adj_end) == 40, 'end-40')
    ck(kirchhoff_trees(6, adj_mid3) == 75, 'mid3-75')

    _, adj_k1221, lays = layered_clique_chain([1, 2, 2, 1])
    adj_intra = adj_k1221[:]
    u_in, v_in = lays[1][0], lays[1][1]
    adj_intra[u_in] ^= (1 << v_in)
    adj_intra[v_in] ^= (1 << u_in)
    ck(
        graph_diameter(6, adj_intra) == 3
        and not has_clique_r(6, adj_intra, 4)
        and kirchhoff_trees(6, adj_intra) == 60,  # M07
        'intra-60',
    )

    adj_cross = adj_k1221[:]
    u_cr, v_cr = lays[1][0], lays[2][0]
    adj_cross[u_cr] ^= (1 << v_cr)
    adj_cross[v_cr] ^= (1 << u_cr)
    ck(
        graph_diameter(6, adj_cross) == 3
        and not has_clique_r(6, adj_cross, 4)
        and kirchhoff_trees(6, adj_cross) == 55,  # M08
        'cross-55',
    )

    _, adj_sep, _ = layered_clique_chain([1, 2, 1, 2, 1])
    ck(
        graph_diameter(7, adj_sep) == 4
        and not has_clique_r(7, adj_sep, 4)
        and kirchhoff_trees(7, adj_sep) == 64,  # M09
        'sep-64',
    )

    if not slow:
        return

    max_g4 = 0
    best_g4 = set()
    max_g5 = 0
    best_g5 = set()
    rem_verts = [1, 2, 3, 4]
    for assign in itertools.product([1, 2, 3], repeat=4):
        if 1 not in assign or 2 not in assign or list(assign) != sorted(assign):
            continue
        lay_map = {0: 0, 5: 3}
        for idx, lv in enumerate(assign):
            lay_map[rem_verts[idx]] = lv
        allowed = []
        for u in range(6):
            for v in range(u + 1, 6):
                if abs(lay_map[u] - lay_map[v]) <= 1:
                    allowed.append((u, v))
        m_all = len(allowed)
        for mask in range(1 << m_all):
            adj = [0] * 6
            for b_idx in range(m_all):
                if (mask >> b_idx) & 1:
                    u, v = allowed[b_idx]
                    adj[u] |= (1 << v)
                    adj[v] |= (1 << u)
            ok_bfs = True
            for u in range(1, 6):
                prev_l = lay_map[u] - 1
                if not any(((adj[u] >> w) & 1) and lay_map[w] == prev_l for w in range(6)):
                    ok_bfs = False
                    break
            if not ok_bfs or graph_diameter(6, adj) != 3:
                continue
            if not has_clique_r(6, adj, 5):
                t_val = kirchhoff_trees(6, adj)
                if t_val > max_g5:
                    max_g5 = t_val
                    best_g5 = {canon_graph(6, adj)}
                elif t_val == max_g5:
                    best_g5.add(canon_graph(6, adj))
                if not has_clique_r(6, adj, 4):
                    if t_val > max_g4:
                        max_g4 = t_val
                        best_g4 = {canon_graph(6, adj)}
                    elif t_val == max_g4:
                        best_g4.add(canon_graph(6, adj))

    ck(max_g5 == 100 and len(best_g5) == 1, 'exh-g5')
    ck(max_g4 == 60 and len(best_g4) == 1, 'exh-g4')
    ck(canon_graph(6, adj_intra) in best_g4, 'exh-g4-match')  # M10


MUTATIONS = [
    ('a[i][j] * piv - a[i][k] * a[k][j]', 'a[i][j] * piv + a[i][k] * a[k][j]'),
    ('popcnt(adj[i])', 'popcnt(adj[i]) + 1'),
    ('lap[i][j] = -1', 'lap[i][j] = 1'),
    ('dist += 1', 'dist += 2'),
    ('== 8,', '== 9,'),
    ('== 100,', '== 75,'),
    ('== 60,', '== 64,'),
    ('== 55,', '== 60,'),
    ('== 64,', '== 60,'),
    ('canon_graph(6, adj_intra)', 'canon_graph(6, adj_cross)'),
]


def run_mutations():
    source = Path(__file__).read_bytes().decode('ascii')
    with tempfile.TemporaryDirectory(prefix='dir133_') as tmp:
        for i, (old, new) in enumerate(MUTATIONS, 1):
            mark = '# M%02d' % i
            lines = source.splitlines()
            ids = [j for j, line in enumerate(lines) if line.endswith(mark)]
            if len(ids) != 1 or lines[ids[0]].count(old) != 1:
                raise ValueError(('mutation-target', i))
            lines[ids[0]] = lines[ids[0]].replace(old, new)
            fn = Path(tmp).joinpath('mut%02d.py' % i)
            fn.write_bytes((chr(10).join(lines) + chr(10)).encode('ascii'))
            flags = ['-B', '-S'] + (['-O'] if sys.flags.optimize else [])
            env = dict(os.environ, PYTHONUTF8='0')
            probe_args = [] if i == 10 else ['--probe']
            cp = subprocess.run(
                [sys.executable] + flags + [str(fn)] + probe_args,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.PIPE,
            )
            if cp.returncode != 73 or not cp.stdout.startswith(b'MATH_FAIL:') or cp.stderr:
                raise ValueError(('mutation-escape', i, cp.returncode, cp.stdout, cp.stderr))
    print('Physical arithmetic mutants rejected:', len(MUTATIONS))


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline=chr(10))
    sys.stderr.reconfigure(encoding='utf-8', newline=chr(10))
    if sys.argv[1:2] == ['--probe']:
        verify_all(False)
        return
    verify_all(True)
    print('DAMNJANOVIC_2612_37954_OK: w=0->1, w=1->8, w=2(r>=5)->100, G4(6,3)->60(intra vs 55 cross), d>=4->64')
    run_mutations()


if __name__ == '__main__':
    try:
        main()
    except MathFault as err:
        print('MATH_FAIL:' + str(err))
        sys.exit(73)
