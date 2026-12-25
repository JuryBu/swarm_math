"""Independent exact verifier for ICM 2026 Montgomery 2607.26049v1 Conj 8.1 dihedral rainbow cycles."""
import collections
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def popcount(n):
    c = 0
    while n > 0:
        n &= n - 1
        c += 1
    return c


def v2(n):
    require(n > 0, "v2_pos")
    c = 0
    while (n & 1) == 0:
        n >>= 1
        c += 1
    return c


def floor_log2(n):
    require(n > 0, "log2_pos")
    return n.bit_length() - 1


def dih_mul(g1, g2, m):
    a, e1 = g1
    b, e2 = g2
    if e1 == 0:
        return ((a + b) % m, e2)
    return ((a - b) % m, 1 ^ e2)


def powers_distinct_mod_m(k, m):
    seen = set()
    p = 1 % m
    for _ in range(k):
        if p in seen:
            return False
        seen.add(p)
        p = (p * 2) % m
    return True


def build_cayley_graph(k, m):
    gens = [(pow(2, i, m), 1) for i in range(k)]
    for g in gens:
        require(dih_mul(g, g, m) == (0, 0), "involution")
    adj = {}
    for a in range(m):
        for e in (0, 1):
            v = (a, e)
            nbrs = {}
            for col, g in enumerate(gens):
                u = dih_mul(v, g, m)
                require(u != v and u not in nbrs, "simple_proper")
                nbrs[u] = col
            require(len(nbrs) == k, "k_reg")
            adj[v] = [(u, col) for u, col in nbrs.items()]
    edge_set = set()
    for v, edges in adj.items():
        for u, col in edges:
            require((v, col) in adj[u], "undirected")
            edge_set.add(((v, u) if v < u else (u, v), col))
    require(len(edge_set) == m * k, "edge_count")
    vis = {(0, 0)}
    dq = collections.deque([(0, 0)])
    while dq:
        cur = dq.popleft()
        for nxt, _ in adj[cur]:
            if nxt not in vis:
                vis.add(nxt)
                dq.append(nxt)
    require(len(vis) == 2 * m, "connected")
    return adj


def find_rainbow_cycle_dfs(adj):
    start = (0, 0)
    visited = {start}
    path_v = [start]
    path_c = []
    used = [0]

    def dfs(u):
        for v, col in adj[u]:
            bit = 1 << col
            if used[0] & bit:
                continue
            if v == start:
                if len(path_v) >= 3:
                    return list(path_v), list(path_c) + [col]
                continue
            if v in visited:
                continue
            visited.add(v)
            path_v.append(v)
            path_c.append(col)
            used[0] |= bit
            res = dfs(v)
            if res is not None:
                return res
            used[0] ^= bit
            path_c.pop()
            path_v.pop()
            visited.remove(v)
        return None

    res = dfs(start)
    if res is not None:
        verts, cols = res
        ln = len(verts)
        require(ln >= 3 and len(cols) == ln and len(set(verts)) == ln and len(set(cols)) == ln, "simple_rainbow")
        for i in range(ln):
            require((verts[(i + 1) % ln], cols[i]) in adj[verts[i]], "valid_edge")
    return res


def brute_weight_collision(k, m):
    d_max = (1 << k) - 1
    seen = {}
    for x in range(d_max + 1):
        key = (popcount(x), x % m)
        if key in seen:
            return seen[key], x
        seen[key] = x
    return None


def digital_criterion(k, m):
    d_max = (1 << k) - 1
    d = m
    while d <= d_max:
        s_val = d_max - d
        hi = floor_log2(s_val + 1)
        lo = v2(s_val + 1)
        ws = popcount(s_val)
        if ws <= k <= ws + hi - lo:
            return d
        d += m
    return None


def check_core():
    # 1) Exhaustive no-gaps binary carry interval theorem for 0 <= S <= 1024
    for s_val in range(1025):
        got = set()
        for a in range(divmod(s_val, 2)[0] + 1):
            got.add(popcount(a) + popcount(s_val - a))
        ws = popcount(s_val)
        hi = floor_log2(s_val + 1)
        lo = v2(s_val + 1)
        require(got == set(range(ws, ws + hi - lo + 1)), "carry_no_gaps")

    # 2) Three-way agreement: True Simple Rainbow Cycle DFS vs Weight Collision vs Digital Criterion
    dfs_spec = (
        (2, range(2, 24)),
        (3, range(2, 24)),
        (4, range(2, 30)),
        (5, range(2, 48)),
        (6, range(2, 85)),
        (7, (16, 17, 25, 31, 32, 33, 45, 63, 64, 65, 93, 94, 95, 120, 127, 128)),
    )
    tri_cnt = 0
    for k, m_iter in dfs_spec:
        for m in m_iter:
            if not powers_distinct_mod_m(k, m):
                continue
            adj = build_cayley_graph(k, m)
            b1 = find_rainbow_cycle_dfs(adj) is not None
            b2 = brute_weight_collision(k, m) is not None
            b3 = digital_criterion(k, m) is not None
            require(b1 == b2 == b3, "three_way_eq")
            if not b1:
                require(m >= math.comb(k, divmod(k, 2)[0]) and (k + 1) * m >= (1 << k), "pigeonhole_lb")
            tri_cnt += 1
    require(tri_cnt >= 160, "tri_count")

    # 3) Larger k in {7, 8, 9, 10} two-way check (collision vs digital criterion)
    big_cnt = 0
    for k in (7, 8, 9, 10):
        d_max = (1 << k) - 1
        ms = set(range(2, 60))
        ms.update((1 << (k - 1), (1 << (k - 1)) - 1, (1 << (k - 1)) + 1,
                   3 * (1 << (k - 2)) - 3, 3 * (1 << (k - 2)) - 2, d_max - 1, d_max, d_max + 1))
        for m in sorted(ms):
            if m < 2 or not powers_distinct_mod_m(k, m):
                continue
            c_hit = brute_weight_collision(k, m) is not None
            d_hit = digital_criterion(k, m) is not None
            require(c_hit == d_hit, "big_2way")
            big_cnt += 1

    # 4) Unbounded acyclic family (m = 2^(k-1)), cyclic family (m = 3*2^(k-2) - 3), and negative control (3, 3)
    for k in range(2, 13):
        m_ac = 1 << (k - 1)
        require(powers_distinct_mod_m(k, m_ac) and digital_criterion(k, m_ac) is None, "acyclic_family")
        if k >= 3:
            # Verify g_0 g_1 has order m_ac (2-color cycle length 2*m_ac > 4, not hypercube)
            step = dih_mul((1, 1), (2, 1), m_ac)
            require(step == (m_ac - 1, 0) and 2 * m_ac > 4, "non_hypercube")
    for k in range(4, 13):
        m_cy = 3 * (1 << (k - 2)) - 3
        require(powers_distinct_mod_m(k, m_cy) and digital_criterion(k, m_cy) is not None, "cyclic_family")
        cols = (k - 1, 0, k - 2, 1)
        verts = [(0, 0)]
        cur = (0, 0)
        for c in cols:
            cur = dih_mul(cur, (pow(2, c, m_cy), 1), m_cy)
            verts.append(cur)
        require(verts[-1] == (0, 0) and len(set(verts[:-1])) == 4, "explicit_4cycle")

    # Negative control: non-distinct powers (k=3, m=3) fails precondition
    require((not powers_distinct_mod_m(3, 3)) and digital_criterion(3, 3) is not None, "neg_ctrl_non_distinct")

    # 5) Pigeonhole O(N log N) helper (k+1)^2 <= 2^k for k = 6..100
    for k in range(6, 101):
        require((k + 1) * (k + 1) <= (1 << k), "k_sq_le_2k")
    return tri_cnt, big_cnt


MUTANTS = [
    ("ws <= k <= ws + hi - lo", "ws <= k < ws + hi - lo"),
    ("return ((a - b) % m, 1 ^ e2)", "return ((a + b) % m, 1 ^ e2)"),
    ("m_ac = 1 << (k - 1)", "m_ac = (1 << (k - 1)) - 1"),
    ("cols = (k - 1, 0, k - 2, 1)", "cols = (k - 1, k - 2, 0, 1)"),
    ("key = (popcount(x), x % m)", "key = (0, x % m)"),
    ("require((not powers_distinct_mod_m(3, 3))", "require(powers_distinct_mod_m(3, 3)"),
]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--probe":
        try:
            check_core()
        except ValueError:
            print("SEMANTIC_REJECT")
            return 19
        return 0
    res = check_core()
    src = pathlib.Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split(chr(10) + "MUTANTS = [", 1)
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS):
            require(head.count(old) == 1 and old != new, "anchor_" + str(idx))
            mut = head.replace(old, new) + chr(10) + "MUTANTS = [" + tail
            f = pathlib.Path(tmp).joinpath("m" + str(idx) + ".py")
            f.write_bytes(mut.encode("ascii"))
            for fl in ([], ["-O"]):
                r = subprocess.run([sys.executable, "-B", "-S"] + fl + [os.fspath(f), "--probe"],
                                   capture_output=True, timeout=60)
                require((r.returncode, r.stdout, r.stderr) == (19, b"SEMANTIC_REJECT" + bytes([10]), b""),
                        "survivor_" + str(idx))
            killed += 1
    print("ICM 2026 Montgomery Conj 8.1 dihedral rainbow cycles OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
