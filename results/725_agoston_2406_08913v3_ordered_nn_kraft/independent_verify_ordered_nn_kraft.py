"""Independent zero-shared-code verifier for the ordered nearest-neighbor Kraft inequality.
Uses exact subset last-arrival dynamic programming (no clique recursion), exact Fraction
dyadic masses, exhaustive enumeration of all 1,158 labeled 4-point weak edge orders
(allowing equal distances on disjoint pairs), ternary-digit {0,1} line equality witnesses,
non-metric triangle-violating controls, multiple-closest-pair branching, and physical
single-line mutation testing. Python 3.9+ standard library only.
"""
import argparse
from fractions import Fraction
import itertools
from pathlib import Path
import random
import subprocess
import sys
import tempfile


def require(cond, msg):
    if not cond:
        raise ValueError(msg)


def has_strict_incident_order(dist):
    """Check symmetric positive off-diagonal table with no isosceles triple (disjoint ties OK)."""
    n = len(dist)
    if n < 1:
        return False
    for i in range(n):
        if len(dist[i]) != n or dist[i][i] != 0:
            return False
        seen = set()
        for j in range(n):
            if dist[i][j] != dist[j][i]:
                return False
            if i != j:
                if dist[i][j] <= 0 or dist[i][j] in seen:
                    return False
                seen.add(dist[i][j])
    return True


def is_metric(dist):
    if not has_strict_incident_order(dist):
        return False
    n = len(dist)
    for i, j, k in itertools.combinations(range(n), 3):
        a, b, c = dist[i][j], dist[j][k], dist[i][k]
        if a + b < c or a + c < b or b + c < a:
            return False
    return True


def subset_dp_indegrees(dist):
    """Compute exact max indegree d_T(v) for EVERY nonempty subset T via last-arrival DP.
    For each subset mask of size >= 2 and each last-arriving vertex x in mask:
    x connects uniquely to its nearest predecessor y in mask \\ {x}, so for each v in mask \\ {x},
    d_mask(v) >= d_{mask\\{x}}(v) + [v == y], and d_mask(x) >= 0.
    """
    n = len(dist)
    size = 1 << n
    dp = [None] * size
    for v in range(n):
        dp[1 << v] = {v: 0}
    masks_by_sz = [[] for _ in range(n + 1)]
    for mask in range(1, size):
        cnt = bin(mask).count("1")
        masks_by_sz[cnt].append(mask)
    for sz in range(2, n + 1):
        for mask in masks_by_sz[sz]:
            verts = [v for v in range(n) if (mask >> v) & 1]
            best = {v: 0 for v in verts}
            for x in verts:
                prev_mask = mask ^ (1 << x)
                prev_verts = [v for v in verts if v != x]
                # Find unique nearest predecessor y of x in prev_verts
                min_d = min(dist[x][v] for v in prev_verts)
                cands = [v for v in prev_verts if dist[x][v] == min_d]
                require(len(cands) == 1, "incident distance tie encountered")
                y = cands[0]
                prev_dp = dp[prev_mask]
                for v in prev_verts:
                    cand_deg = prev_dp[v] + (1 if v == y else 0)
                    if cand_deg > best[v]:
                        best[v] = cand_deg
            dp[mask] = best
    return dp


def literal_perm_indegrees(dist):
    n = len(dist)
    best = [0] * n
    for perm in itertools.permutations(range(n)):
        indeg = [0] * n
        for idx in range(1, n):
            cur = perm[idx]
            nearest = min(perm[:idx], key=lambda u: dist[cur][u])
            indeg[nearest] += 1
        for v in range(n):
            if indeg[v] > best[v]:
                best[v] = indeg[v]
    return {v: best[v] for v in range(n)}


def kraft_mass(deg_map):
    total = Fraction(0, 1)
    for d in deg_map.values():
        total += Fraction(1, 1 << d)
    return total


def verify_space_all_subsets(dist, check_perms=False):
    require(has_strict_incident_order(dist), "invalid strict incident table")
    n = len(dist)
    dp = subset_dp_indegrees(dist)
    full_mask = (1 << n) - 1
    if check_perms:
        require(dp[full_mask] == literal_perm_indegrees(dist), "DP vs literal perm mismatch")
    # Verify deletion monotonicity, ALL global closest-pair branches, and K(T) <= 1
    tied_min_count = 0
    for mask in range(1, 1 << n):
        verts = [v for v in range(n) if (mask >> v) & 1]
        k_full = kraft_mass(dp[mask])
        require(k_full <= Fraction(1, 1), "Kraft mass exceeded 1")
        if len(verts) == 1:
            require(k_full == Fraction(1, 1), "singleton mass != 1")
            continue
        # Monotonicity for every single deletion
        for x in verts:
            sub_dp = dp[mask ^ (1 << x)]
            for v in verts:
                if v != x:
                    require(dp[mask][v] >= sub_dp[v], "deletion monotonicity failed")
        # Find ALL globally closest pairs in this subset
        all_pairs = [(a, b) for a, b in itertools.combinations(verts, 2)]
        min_d = min(dist[a][b] for a, b in all_pairs)
        min_pairs = [(a, b) for a, b in all_pairs if dist[a][b] == min_d]
        if len(min_pairs) > 1:
            tied_min_count += 1
        for a, b in min_pairs:
            dp_no_b = dp[mask ^ (1 << b)]
            dp_no_a = dp[mask ^ (1 << a)]
            require(dp[mask][a] >= 1 + dp_no_b[a], "closest-pair gain on a failed")
            require(dp[mask][b] >= 1 + dp_no_a[b], "closest-pair gain on b failed")
            avg_k = (kraft_mass(dp_no_a) + kraft_mass(dp_no_b)) * Fraction(1, 2)
            require(k_full <= avg_k, "closest-pair averaging inequality failed")
        # Verify Corollary lower bound: max_v d_T(v) >= ceil(log2(|T|))
        max_d = max(dp[mask].values())
        require((1 << max_d) >= len(verts), "ceil(log2 n) corollary failed")
    return kraft_mass(dp[full_mask]), tied_min_count


def enumerate_weak_orders_into_matchings(n):
    """Exhaust all labeled weak edge orders on K_n where every tie class is a matching."""
    edges = list(itertools.combinations(range(n), 2))
    # Precompute all nonempty matchings as bitmasks over edges
    matchings = []
    m_cnt = len(edges)
    for mask in range(1, 1 << m_cnt):
        used_v = 0
        ok = True
        for idx in range(m_cnt):
            if (mask >> idx) & 1:
                u, v = edges[idx]
                bit_u, bit_v = 1 << u, 1 << v
                if (used_v & bit_u) or (used_v & bit_v):
                    ok = False
                    break
                used_v |= bit_u | bit_v
        if ok:
            matchings.append(mask)

    results = []
    full = (1 << m_cnt) - 1

    def backtrack(rem, blocks):
        if rem == 0:
            results.append(tuple(blocks))
            return
        for mm in matchings:
            if (mm & rem) == mm:
                backtrack(rem ^ mm, blocks + [mm])

    backtrack(full, [])
    return edges, results


def weak_order_to_metric(n, edges, blocks):
    base = 100
    dist = [[0] * n for _ in range(n)]
    for rank, blk in enumerate(blocks):
        w = base + rank
        for idx, (u, v) in enumerate(edges):
            if (blk >> idx) & 1:
                dist[u][v] = dist[v][u] = w
    return dist


def ternary_01_points(k):
    """2^k integers whose base-3 digits lie in {0, 1}: no 3-term AP, sharp d(v) = k."""
    pts = []
    for mask in range(1 << k):
        val = 0
        pow3 = 1
        for bit in range(k):
            if (mask >> bit) & 1:
                val += pow3
            pow3 *= 3
        pts.append(val)
    return pts


def check_ternary_sharpness():
    # For k=0..3 (n=1,2,4,8), check exact DP gives every vertex d(v) == k and K(S) == 1.
    for k in range(4):
        pts = ternary_01_points(k)
        n = len(pts)
        require(max(pts) == (3 ** k - 1) // 2, "ternary upper bound mismatch")
        dist = [[abs(pts[i] - pts[j]) for j in range(n)] for i in range(n)]
        require(is_metric(dist), "ternary line not metric in general position")
        dp = subset_dp_indegrees(dist)
        full = (1 << n) - 1
        require(all(deg == k for deg in dp[full].values()), "ternary sharpness degree failed")
        k_val, _ = verify_space_all_subsets(dist, check_perms=(n <= 4))
        require(k_val == Fraction(1, 1), "ternary mass != 1")
    # For k=4 (n=16), verify general position and exact no-3-AP property
    pts16 = ternary_01_points(4)
    dist16 = [[abs(pts16[i] - pts16[j]) for j in range(16)] for i in range(16)]
    require(is_metric(dist16), "ternary 16-point line failed general position")


def check_nonmetric_and_tied_controls():
    # Explicit negative controls on invalid distance tables
    require(not has_strict_incident_order([[1, 2], [2, 0]]), "nonzero diagonal accepted")
    require(not has_strict_incident_order([[0, 1], [2, 0]]), "asymmetric table accepted")
    require(not has_strict_incident_order([[0, 0], [0, 0]]), "zero off-diagonal accepted")
    # Non-metric symmetric table violating triangle inequality (1 + 2 < 10) still obeys K <= 1
    nonmet = [
        [0, 1, 2, 20],
        [1, 0, 10, 3],
        [2, 10, 0, 4],
        [20, 3, 4, 0],
    ]
    require(has_strict_incident_order(nonmet), "nonmetric strict check failed")
    require(not is_metric(nonmet), "nonmetric unexpectedly satisfied triangle inequality")
    k_nm, _ = verify_space_all_subsets(nonmet, check_perms=True)
    require(k_nm <= Fraction(1, 1), "nonmetric violated Kraft bound")

    # 6-point metric with 3 disjoint pairs tied at the global minimum distance 100
    tied6 = [
        [0, 100, 101, 102, 103, 104],
        [100, 0, 105, 106, 107, 108],
        [101, 105, 0, 100, 109, 110],
        [102, 106, 100, 0, 111, 112],
        [103, 107, 109, 111, 0, 100],
        [104, 108, 110, 112, 100, 0],
    ]
    require(is_metric(tied6), "tied6 not valid metric")
    k_t6, ties = verify_space_all_subsets(tied6, check_perms=True)
    require(ties >= 1 and k_t6 <= Fraction(1, 1), "tied6 check failed")


def check_weak_order_census():
    counts = []
    eq_n4 = 0
    lt_n4 = 0
    for n in (1, 2, 3, 4):
        edges, orders = enumerate_weak_orders_into_matchings(n)
        counts.append(len(orders))
        for blk in orders:
            dist = weak_order_to_metric(n, edges, blk)
            require(is_metric(dist), "weak order realization not metric")
            k_val, _ = verify_space_all_subsets(dist, check_perms=(n <= 3))
            if n == 4:
                if k_val == Fraction(1, 1):
                    eq_n4 += 1
                else:
                    lt_n4 += 1
    require(counts == [1, 1, 6, 1158], "weak order counts mismatch")
    require(eq_n4 == 582 and lt_n4 == 576, "n=4 weak order equality split mismatch")
    return counts, eq_n4, lt_n4


def check_random_spaces():
    rng = random.Random(20261230)
    tested = 0
    for n in (5, 6, 7):
        for _ in range(10):
            # Random 2D Euclidean squared-distance general-position space
            while True:
                pts = [(rng.randrange(500), rng.randrange(500)) for _ in range(n)]
                dist = [
                    [
                        (pts[i][0] - pts[j][0]) ** 2 + (pts[i][1] - pts[j][1]) ** 2
                        for j in range(n)
                    ]
                    for i in range(n)
                ]
                if has_strict_incident_order(dist):
                    break
            verify_space_all_subsets(dist, check_perms=(n == 5))
            tested += 1
    return tested


def run_all(quick=False):
    check_ternary_sharpness()
    check_nonmetric_and_tied_controls()
    tested = check_random_spaces()
    if quick:
        return [1, 1, 6, -1], -1, -1, tested
    counts, eq4, lt4 = check_weak_order_census()
    return counts, eq4, lt4, tested


MUTANTS = [
    ("if len(dist[i]) != n or dist[i][i] != 0:", "if len(dist[i]) != n:"),
    ("if dist[i][j] != dist[j][i]:", "if dist[i][j] != dist[i][j]:"),
    ("if dist[i][j] <= 0 or dist[i][j] in seen:", "if dist[i][j] < 0 or dist[i][j] in seen:"),
    ("if a + b < c or a + c < b or b + c < a:", "if a + b < c and a + c < b and b + c < a:"),
    ("dp[1 << v] = {v: 0}", "dp[1 << v] = {v: 1}"),
    ("min_d = min(dist[x][v] for v in prev_verts)",
     "min_d = max(dist[x][v] for v in prev_verts)"),
    ("cand_deg = prev_dp[v] + (1 if v == y else 0)",
     "cand_deg = prev_dp[v] + (2 if v == y else 0)"),
    ("cand_deg = prev_dp[v] + (1 if v == y else 0)", "cand_deg = prev_dp[v]"),
    ("if cand_deg > best[v]:", "if cand_deg < best[v]:"),
    ("nearest = min(perm[:idx], key=lambda u: dist[cur][u])",
     "nearest = max(perm[:idx], key=lambda u: dist[cur][u])"),
    ("indeg[nearest] += 1", "indeg[cur] += 1"),
    ("total += Fraction(1, 1 << d)", "total += Fraction(1, 1 << (d + 1))"),
    ("require(k_full <= Fraction(1, 1), \"Kraft mass exceeded 1\")",
     "require(k_full < Fraction(1, 1), \"Kraft mass exceeded 1\")"),
    ("require(dp[mask][v] >= sub_dp[v], \"deletion monotonicity failed\")",
     "require(dp[mask][v] > sub_dp[v], \"deletion monotonicity failed\")"),
    ("min_d = min(dist[a][b] for a, b in all_pairs)",
     "min_d = max(dist[a][b] for a, b in all_pairs)"),
    ("require(dp[mask][a] >= 1 + dp_no_b[a], \"closest-pair gain on a failed\")",
     "require(dp[mask][a] >= 2 + dp_no_b[a], \"closest-pair gain on a failed\")"),
    ("avg_k = (kraft_mass(dp_no_a) + kraft_mass(dp_no_b)) * Fraction(1, 2)",
     "avg_k = (kraft_mass(dp_no_a) + kraft_mass(dp_no_b)) * Fraction(1, 3)"),
    ("require((1 << max_d) >= len(verts), \"ceil(log2 n) corollary failed\")",
     "require((1 << max_d) > len(verts), \"ceil(log2 n) corollary failed\")"),
    ("pow3 *= 3", "pow3 *= 2"),
    ("val += pow3", "val += 2 * pow3"),
    ("[0, 1, 2, 20],", "[0, 1, 2, 3],"),
    ("[1, 0, 10, 3],", "[1, 0, 2, 3],"),
    ("[103, 107, 109, 111, 0, 100],", "[103, 107, 109, 111, 0, 101],"),
    ("require(ties >= 1 and k_t6 <= Fraction(1, 1), \"tied6 check failed\")",
     "require(ties >= 100 and k_t6 <= Fraction(1, 1), \"tied6 check failed\")"),
]


def run_mutate():
    src = Path(__file__).read_bytes().decode("ascii")
    head, tail = src.split("\nMUTANTS = ", 1)
    flags = ["-B", "-S"] + ([] if __debug__ else ["-O"])
    base = subprocess.run([sys.executable] + flags + [__file__, "--quick"], capture_output=True)
    require(base.returncode == 0, "baseline quick run failed")
    killed = 0
    with tempfile.TemporaryDirectory() as tmp:
        for idx, (old, new) in enumerate(MUTANTS, 1):
            require(head.count(old) == 1, "non-unique anchor " + str(idx))
            m_src = head.replace(old, new) + "\nMUTANTS = " + tail
            m_path = Path(tmp, "mut_%02d.py" % idx)
            m_path.write_bytes(m_src.encode("ascii"))
            res = subprocess.run(
                [sys.executable] + flags + [str(m_path), "--quick"],
                capture_output=True,
            )
            require(res.returncode == 3, "mutant survived or wrong rc: " + str(idx))
            killed += 1
    print("INDEPENDENT_MUTANTS_KILLED %d/%d" % (killed, len(MUTANTS)))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    parser = argparse.ArgumentParser()
    parser.add_argument("--quick", action="store_true")
    parser.add_argument("--mutate", action="store_true")
    args = parser.parse_args()
    if args.mutate:
        run_mutate()
        return
    try:
        counts, eq4, lt4, tested = run_all(quick=args.quick)
    except ValueError as exc:
        sys.stderr.write("VERIFY_FAIL: " + str(exc) + "\n")
        sys.exit(3)
    print(
        "INDEPENDENT_PASS weak_counts=%s n4_eq=%d n4_lt=%d rand_spaces=%d"
        % (counts, eq4, lt4, tested)
    )


if __name__ == "__main__":
    main()
