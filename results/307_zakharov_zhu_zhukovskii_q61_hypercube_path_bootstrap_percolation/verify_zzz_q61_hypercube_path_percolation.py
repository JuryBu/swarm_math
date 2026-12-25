"""Independent exact verifier for Zakharov-Zhu-Zhukovskii Q6.1 hypercube path bootstrap percolation."""
import math
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def cube_edges(n):
    return sorted((v, v ^ (1 << i)) for v in range(1 << n) for i in range(n) if not (v & (1 << i)))


def ekey(a, b):
    return (a, b) if a < b else (b, a)


def enum_paths(n, m):
    out = []

    def dfs(vs, ds):
        if len(ds) == m:
            if vs[0] < vs[-1]:
                out.append((vs, ds))
            return
        for i in range(n):
            w = vs[-1] ^ (1 << i)
            if w not in vs:
                dfs(vs + (w,), ds + (i,))

    for v in range(1 << n):
        dfs((v,), ())
    return out


def close_graph(active, masks):
    while True:
        added = 0
        for z in masks:
            w = z & ~active
            if w and not (w & (w - 1)):
                added |= w
        if not (added & ~active):
            return active
        active |= added


def main_seed_formula(n, m):
    return (m - 2) * (1 << (n - 1)) * math.prod(range(n - m + 1, n + 1))


def verify_b1_constructive(n, m):
    # Explicitly replay deterministic B1 proof on Q_n (n = 2m - 1) for every internal cut k in 1..m-2
    # Geodesic path flips coordinates 0, 1, ..., m - 1 starting at 0 -> v_m = (1<<m) - 1
    p_verts = [0]
    for i in range(m):
        p_verts.append(p_verts[-1] ^ (1 << i))
    p_edges = [ekey(p_verts[i], p_verts[i + 1]) for i in range(m)]
    total_edges = n * (1 << (n - 1))

    def activate_via_path(active, seq):
        # Verify seq is a simple m-edge path in Q_n with exactly 1 missing edge, then activate it
        require(len(seq) == m + 1 and len(set(seq)) == m + 1, "b1_simple")
        missing = []
        for a, b in zip(seq, seq[1:]):
            diff = a ^ b
            require(diff > 0 and (diff & (diff - 1)) == 0, "b1_cube_edge")
            e = ekey(a, b)
            if e not in active:
                missing.append(e)
        require(len(missing) == 1, "b1_unique_missing")
        active.add(missing[0])

    for cut in range(1, m - 1):
        active = set(p_edges)
        active.remove(p_edges[cut])
        # Step 0: heal cut
        activate_via_path(active, p_verts)
        # Step 1: grow full subcube C on free coordinates m..n-1 with fixed prefix p_verts[m]
        free_coords = list(range(m, n))
        base = p_verts[m]
        for wt in range(1, len(free_coords) + 1):
            for mask in range(1 << len(free_coords)):
                bits = [free_coords[j] for j in range(len(free_coords)) if (mask >> j) & 1]
                if len(bits) != wt:
                    continue
                for last_b in bits:
                    prev_bits = [b for b in bits if b != last_b]
                    walk = list(p_verts)
                    cur = base
                    for b in prev_bits:
                        cur ^= (1 << b)
                        walk.append(cur)
                    cur ^= (1 << last_b)
                    walk.append(cur)
                    seg = walk[-(m + 1):]
                    if ekey(seg[-2], seg[-1]) not in active:
                        activate_via_path(active, seg)
        # Step 2: translate dimension by dimension over coordinates 0..m-1
        cur_dims = list(free_coords)
        for new_d in range(m):
            # All vertices in current subcube C_k (coords new_d..m-1 are still fixed to 1 as in p_verts[m])
            fixed_mask = 0
            for d_rem in range(new_d, m):
                fixed_mask |= (1 << d_rem)
            sub_verts = []
            for mask in range(1 << len(cur_dims)):
                v = fixed_mask
                for j, c in enumerate(cur_dims):
                    if (mask >> j) & 1:
                        v |= (1 << c)
                sub_verts.append(v)
            # 2a) Activate every parallel bridge z -> z^(1<<new_d) using (m-1)-edge path in C_k
            for z in sub_verts:
                path_in = [z]
                for step_c in cur_dims[:m - 1]:
                    path_in.append(path_in[-1] ^ (1 << step_c))
                path_in.reverse()
                seq = path_in + [z ^ (1 << new_d)]
                if ekey(seq[-2], seq[-1]) not in active:
                    activate_via_path(active, seq)
            # 2b) Activate every translated face edge y^j -> x^j using (m-2)-edge path in C_k ending at y
            for y in sub_verts:
                for edge_c in cur_dims:
                    x = y ^ (1 << edge_c)
                    if y < x:
                        # Build (m-2)-edge path in C_k ending at y
                        path_in = [y]
                        for step_c in cur_dims[:m - 2]:
                            path_in.append(path_in[-1] ^ (1 << step_c))
                        path_in.reverse()
                        seq = path_in + [y ^ (1 << new_d), x ^ (1 << new_d)]
                        if ekey(seq[-2], seq[-1]) not in active:
                            activate_via_path(active, seq)
            cur_dims.append(new_d)
        require(len(active) == total_edges, "b1_full_cube")
    return total_edges


def check_core():
    # 1) Exhaustive path and primary vs non-primary seed verification on (3,3), (4,3), (4,4), (5,3), (5,4)
    summary = []
    for n, m in ((3, 3), (4, 3), (4, 4), (5, 3), (5, 4)):
        eds = cube_edges(n)
        idx = {e: i for i, e in enumerate(eds)}
        require(len(eds) == n * (1 << (n - 1)), "cube_edge_cnt")
        masks = set()
        prim = {}
        other = set()
        for vs, ds in enum_paths(n, m):
            bits = [1 << idx[ekey(a, b)] for a, b in zip(vs, vs[1:])]
            mask = sum(bits)
            masks.add(mask)
            is_geo = len(set(ds)) == m
            for j in range(m):
                seed = mask - bits[j]
                if is_geo and 0 < j < m - 1:
                    require(seed not in prim, "unique_bridge")
                    prim[seed] = bits[j]
                else:
                    other.add(seed)
        require(len(prim) == main_seed_formula(n, m), "main_count")
        require(not (prim.keys() & other), "disjoint_seeds")
        full = (1 << len(eds)) - 1
        for s_mask, miss in list(prim.items())[:4]:
            require((s_mask | miss) in masks and close_graph(s_mask, masks) == full, "seed_percolates")
        if n == 3 and m == 3:
            w_all = set(prim) | other
            perc = 0
            for state in range(1 << len(eds)):
                has_w = any((state & y) == y for y in w_all)
                ok = close_graph(state, masks) == full
                require(ok == has_w, "q3_exact_first_step")
                perc += int(ok)
            require(perc == 4077, "q3_4077")
        summary.append((n, m, len(prim), len(other)))

    # 2) Explicit edge-by-edge B1 constructive proof replay on Q_5 (m=3) and Q_7 (m=4)
    e5 = verify_b1_constructive(5, 3)
    e7 = verify_b1_constructive(7, 4)
    require(e5 == 80 and e7 == 448, "b1_sizes")
    return summary, (e5, e7)


MUTANTS = [
    ("(m - 2) * (1 << (n - 1))", "(m - 1) * (1 << (n - 1))"),
    ("if is_geo and 0 < j < m - 1:", "if is_geo and 0 <= j < m - 1:"),
    ("w = z & ~active", "w = z & active"),
    ("if w and not (w & (w - 1)):", "if w and not (w & (w + 1)):"),
    ("perc == 4077", "perc == 4076"),
    ("e5 == 80 and e7 == 448", "e5 == 80 and e7 == 440"),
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
    print("ZZZ Q6.1 hypercube path bootstrap percolation OK:", res[1], "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
