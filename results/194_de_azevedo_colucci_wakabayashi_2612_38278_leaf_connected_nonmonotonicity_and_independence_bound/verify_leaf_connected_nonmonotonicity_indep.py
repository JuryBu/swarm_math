import ast
import itertools
import subprocess
import sys
import tempfile
from pathlib import Path


def need(ok, code):
    if not ok:
        print("FAIL:" + code)
        raise SystemExit(3)


def static(blob):
    need(blob.isascii() and blob.endswith(bytes([10])), "ASCII")
    need(13 not in blob and 0 not in blob, "LF")
    need(all(len(x) <= 115 for x in blob.splitlines()), "width")
    need(all(t not in blob for t in (bytes([47]), bytes([92]), bytes([42, 42]))), "bytes")
    tree = ast.parse(blob)
    forbidden = (ast.Assert, ast.Div, ast.FloorDiv, ast.Pow)
    need(not any(isinstance(n, forbidden) for n in ast.walk(tree)), "syntax")
    nums = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant)]
    need(not any(type(x) in (float, complex) for x in nums), "real")


def popcount(mask):
    c = 0
    while mask:
        mask &= mask - 1
        c += 1
    return c


def reachable_leaf_masks(n, adj):
    # DP over (used_mask, leaf_mask) building every spanning tree by leaf addition
    full = (1 << n) - 1
    states = set()
    for u in range(n):
        for v in range(u + 1, n):
            if (adj[u] >> v) & 1:
                m = (1 << u) | (1 << v)
                states.add((m, m))  # m01
    for _ in range(2, n):
        nxt = set()
        for used, leaves in states:
            rem = full ^ used
            x = rem
            while x:
                lsb = x & -x
                v = lsb.bit_length() - 1
                x ^= lsb
                nbrs = adj[v] & used
                y = nbrs
                while y:
                    ul = y & -y
                    new_leaves = (leaves & ~ul) | lsb  # m02
                    nxt.add((used | lsb, new_leaves))
                    y ^= ul
        states = nxt
    return {leaves for _, leaves in states}


def has_pk(n, leaf_sets, k):
    for sub in itertools.combinations(range(n), k):
        m = sum(1 << i for i in sub)
        if m not in leaf_sets:  # m03
            return False
    return True


def has_wk(n, leaf_sets, k):
    k_sets = [m for m in leaf_sets if popcount(m) == k]  # m04
    for sub in itertools.combinations(range(n), k - 1):
        m = sum(1 << i for i in sub)
        if not any((lm & m) == m for lm in k_sets):  # m05
            return False
    return True


def join_cycle(k, m):
    u = k - 2
    n = u + m
    adj = [0] * n
    for i in range(u):
        for j in range(n):
            if i != j:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    for i in range(m):
        a = u + i
        b = u + ((i + 1) % m)  # m06
        adj[a] |= 1 << b
        adj[b] |= 1 << a
    return n, adj


def join_two_cliques(k, m):
    u = k + 1  # m07
    n = u + 2 * m
    adj = [0] * n
    for i in range(u):
        for j in range(n):
            if i != j:
                adj[i] |= 1 << j
                adj[j] |= 1 << i
    for base in (u, u + m):
        for i in range(m):
            for j in range(i + 1, m):
                adj[base + i] |= 1 << (base + j)
                adj[base + j] |= 1 << (base + i)
    return n, adj


def split_graph(u, v):
    n = u + v
    adj = [0] * n
    for i in range(u):
        for j in range(n):
            if i != j:
                adj[i] |= 1 << j  # m08
    for j in range(u, n):
        for i in range(u):
            adj[j] |= 1 << i
    return n, adj


def max_indep(n, adj):
    best = 0
    for mask in range(1, 1 << n):
        ok = True
        for i in range(n):
            if ((mask >> i) & 1) and (adj[i] & mask):
                ok = False
                break
        if ok:
            c = popcount(mask)
            if c > best:
                best = c
    return best


def tests():
    # (a) G_{k,m} = K_{k-2} join C_m in W(k) minus W(k+1)
    for k, m in ((2, 4), (2, 5), (3, 4), (3, 5), (4, 5)):
        n, adj = join_cycle(k, m)
        ls = reachable_leaf_masks(n, adj)
        need(has_wk(n, ls, k) and not has_wk(n, ls, k + 1), "wk_nonmono")
    # (b) H_{k,m} = K_{k+1} join (K_m + K_m) in P(k) minus P(k+1) and minus W(k+2)
    for k, m in ((2, 1), (2, 2), (3, 1), (3, 2)):
        n, adj = join_two_cliques(k, m)
        ls = reachable_leaf_masks(n, adj)
        need(has_pk(n, ls, k) and not has_pk(n, ls, k + 1), "pk_nonmono")
        if n >= k + 3:
            need(not has_wk(n, ls, k + 2), "pk_nonmono")
    # (c) Split graph characterization K_u join empty_v has P(k) iff u >= k+1 and v <= u-1 (for v >= 2)
    for k in (2, 3):
        for u in range(2, 6):
            for v in range(2, 6):
                if u + v > 8 or u + v <= k + 1:
                    continue
                n, adj = split_graph(u, v)
                ls = reachable_leaf_masks(n, adj)
                expect = (u >= k + 1) and (v <= u - 1)  # m09
                need(has_pk(n, ls, k) == expect, "split")
    # (d) Exhaustive check over all 1024 labeled simple graphs on n=5 for 2 * alpha(G) <= n - 1
    edges = [(i, j) for i in range(5) for j in range(i + 1, 5)]
    for gmask in range(1 << len(edges)):
        adj = [0] * 5
        ec = 0
        for idx, (u, v) in enumerate(edges):
            if (gmask >> idx) & 1:
                adj[u] |= 1 << v
                adj[v] |= 1 << u
                ec += 1
        if ec == 10:
            continue
        ls = reachable_leaf_masks(5, adj)
        if not ls:
            continue
        for k in (2, 3):
            if has_pk(5, ls, k):
                need(2 * max_indep(5, adj) <= 4, "indep")  # m10


EDITS = [
    ('states.add((m, m))', 'states.add((m, 0))', 'split'),
    ('(leaves & ~ul) | lsb', 'leaves | lsb', 'wk_nonmono'),
    ('m not in leaf_sets', 'm in leaf_sets', 'pk_nonmono'),
    ('popcount(m) == k', 'popcount(m) == k + 1', 'wk_nonmono'),
    ('(lm & m) == m', '(lm & m) != 0', 'wk_nonmono'),
    ('(i + 1) % m', '(i + 2) % m', 'wk_nonmono'),
    ('u = k + 1', 'u = k', 'pk_nonmono'),
    ('adj[i] |= 1 << j', 'adj[i] |= 0', 'split'),
    ('v <= u - 1', 'v <= u', 'split'),
    ('2 * max_indep(5, adj) <= 4', '2 * max_indep(5, adj) <= 3', 'indep'),
]


def mutate(source):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("neg.py")
        for k, (old, new, code) in enumerate(EDITS, 1):
            suffix = "  # " + "m" + str(k).zfill(2)
            lines = [x for x in source.splitlines() if x.endswith(suffix)]
            need(len(lines) == 1 and lines[0].count(old) == 1, "anchor" + str(k))
            line = lines[0]
            mutant = source.replace(line, line.replace(old, new))
            path.write_bytes(mutant.encode("ascii"))
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(path), "leaf"]
                got = subprocess.run(cmd, capture_output=True)
                wanted = ("FAIL:" + code).encode("ascii") + bytes([10])
                need(got.returncode == 3 and got.stdout == wanted and not got.stderr, "escape" + str(k))


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="strict", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", errors="strict", newline=chr(10))
    src = Path(__file__).read_bytes()
    static(src)
    tests()
    if len(sys.argv) == 1:
        mutate(src.decode("ascii"))
        print("LEAF_CONNECTED_NONMONOTONICITY_INDEP_VERIFIED mutations=10")


if __name__ == "__main__":
    main()
