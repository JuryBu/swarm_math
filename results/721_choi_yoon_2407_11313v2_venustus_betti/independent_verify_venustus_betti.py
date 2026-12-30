"""Independent zero-shared-code frozenset and row-echelon chordal Betti verifier."""
from functools import reduce
import math
import os
from pathlib import Path
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(cond, msg):
    if not cond:
        raise ValueError(msg)


def mask_to_fset(mask, n):
    return frozenset(i + 1 for i in range(n) if (mask >> i) & 1)


def fset_to_mask(fs):
    out = 0
    for x in fs:
        out |= 1 << (x - 1)
    return out


def verify_building_axioms(blocks, n):
    ground = frozenset(range(1, n + 1))
    check(ground in blocks, "not connected")
    for i in range(1, n + 1):
        check(frozenset([i]) in blocks, "missing singleton")
    for blk in blocks:
        check(len(blk) >= 1 and blk.issubset(ground), "bad block")
    blk_list = list(blocks)
    for idx, a in enumerate(blk_list):
        for b in blk_list[idx + 1:]:
            if a & b:
                check((a | b) in blocks, "not union-closed")
    # Chordal in 1 < 2 < ... < n: every nonempty terminal segment belongs to blocks.
    for blk in blk_list:
        s = sorted(blk)
        for pos in range(1, len(s)):
            tail = frozenset(s[pos:])
            check(tail in blocks, "not chordal tail")


def build_inner_d():
    # Generate from 7 singletons + {1,3,4} (13), {5,6} (48), {1..7} (127).
    cur = {frozenset([i]) for i in range(1, 8)}
    cur.add(frozenset([1, 3, 4]))
    cur.add(frozenset([5, 6]))
    cur.add(frozenset(range(1, 8)))
    while True:
        nxt = set(cur)
        lst = list(cur)
        for a in lst:
            s = sorted(a)
            for pos in range(1, len(s)):
                nxt.add(frozenset(s[pos:]))
            for b in lst:
                if a & b:
                    nxt.add(a | b)
        if nxt == cur:
            break
        cur = nxt
    check(len(cur) == 17, "inner block count != 17")
    verify_building_axioms(cur, 7)
    return cur


def build_inflated_l(inner_d, u_size):
    # Order U = {1..u_size} before V = {u_size+1 .. u_size+7}.
    v_full = frozenset(range(u_size + 1, u_size + 8))
    blocks = set()
    for blk in inner_d:
        blocks.add(frozenset(x + u_size for x in blk))
    # All nonempty subsets of U and V union S for nonempty S subseteq U.
    for m in range(1, 1 << u_size):
        s = mask_to_fset(m, u_size)
        blocks.add(s)
        blocks.add(s | v_full)
    verify_building_axioms(blocks, u_size + 7)
    # Verify non-graphicality when u_size >= 1: no 2-block crosses U and V.
    if u_size >= 1:
        u_full = frozenset(range(1, u_size + 1))
        for blk in blocks:
            if len(blk) == 2:
                check(not ((blk & u_full) and (blk & v_full)), "unexpected crossing edge")
    return blocks


def prepend_stabilize(blocks, n):
    # Shift elements +1, add new first atom {1} and full ground {1..n+1}.
    shifted = {frozenset(x + 1 for x in blk) for blk in blocks}
    shifted.add(frozenset([1]))
    shifted.add(frozenset(range(1, n + 2)))
    verify_building_axioms(shifted, n + 1)
    return shifted


def mobius_all_subsets(blocks, n):
    # Compute signed chordal values directly over all 2^n subsets by inclusion DP.
    masks = sorted((fset_to_mask(b) for b in blocks), key=lambda m: bin(m).count("1"), reverse=True)
    # Group masks by popcount for fast maximal-component scan.
    by_size = [[] for _ in range(n + 1)]
    for m in masks:
        by_size[bin(m).count("1")].append(m)
    mu = {0: 1}
    admissible_list = [0]
    for w in range(1, 1 << n):
        # Find inclusion-maximal blocks inside w.
        covered = 0
        all_even = True
        for sz in range(n, 0, -1):
            for b in by_size[sz]:
                if (b & w) == b and not (b & covered):
                    if sz % 2:
                        all_even = False
                        break
                    covered |= b
                    if covered == w:
                        break
            if not all_even or covered == w:
                break
        if not all_even:
            continue
        # Sum mu over all proper admissible subsets of w.
        sub_sum = 0
        sub = (w - 1) & w
        while True:
            if sub in mu:
                sub_sum += mu[sub]
            if sub == 0:
                break
            sub = (sub - 1) & w
        mu[w] = -sub_sum
        admissible_list.append(w)
    return mu, admissible_list


def poly_from_mu(mu, n):
    deg = n // 2
    betti = [0] * (deg + 1)
    signed_sum = 0
    for w, val in mu.items():
        if val != 0:
            sz = bin(w).count("1")
            check(sz % 2 == 0, "odd admissible mask")
            k = sz // 2
            expected_sgn = -1 if (k % 2) else 1
            check(val * expected_sgn > 0, "chordal sign violation")
            betti[k] += abs(val)
            signed_sum += val
    return tuple(betti), signed_sum


def gcd_list(vals):
    return reduce(math.gcd, vals)


def sparse_row_rank(rows):
    # Independent exact integer sparse ROW-echelon elimination (pivot on smallest column).
    pivots = {}
    for row in rows:
        cur = dict(row)
        while cur:
            col = min(cur)
            if col not in pivots:
                g = gcd_list([abs(v) for v in cur.values()])
                if g > 1:
                    cur = {c: v // g for c, v in cur.items()}
                if cur[col] < 0:
                    cur = {c: -v for c, v in cur.items()}
                pivots[col] = cur
                break
            prow = pivots[col]
            pv = prow[col]
            cv = cur[col]
            g = math.gcd(abs(pv), abs(cv))
            m_cur = pv // g
            m_piv = cv // g
            nxt = {}
            for c in cur.keys() | prow.keys():
                val = m_cur * cur.get(c, 0) - m_piv * prow.get(c, 0)
                if val != 0:
                    nxt[c] = val
            if nxt:
                gn = gcd_list([abs(v) for v in nxt.values()])
                if gn > 1:
                    nxt = {c: v // gn for c, v in nxt.items()}
            cur = nxt
    return len(pivots)


def build_nested_simplices_literal(blocks, n):
    ground = frozenset(range(1, n + 1))
    verts = sorted((fset_to_mask(b) for b in blocks if b != ground))
    block_masks = {fset_to_mask(b) for b in blocks}
    # Verify literal disjoint-union nesting rule for every simplex.
    simplices = [()]

    def extend(face, start_idx):
        for idx in range(start_idx, len(verts)):
            v = verts[idx]
            ok = True
            disj = []
            for u in face:
                inter = u & v
                if inter == 0:
                    disj.append(u)
                elif inter != u and inter != v:
                    ok = False
                    break
            if not ok:
                continue
            # Check all nonempty pairwise-disjoint subsets of disj union {v} are not in blocks.
            # Enumerate antichain subsets of disj.
            bad = False
            k_d = len(disj)
            for m in range(1, 1 << k_d):
                sub = [disj[i] for i in range(k_d) if (m >> i) & 1]
                # Check sub is pairwise disjoint.
                u_mask = v
                pw_disj = True
                for x in sub:
                    if u_mask & x:
                        pw_disj = False
                        break
                    u_mask |= x
                if pw_disj and u_mask in block_masks:
                    bad = True
                    break
            if bad:
                continue
            nf = face + (v,)
            simplices.append(nf)
            extend(nf, idx + 1)

    extend((), 0)
    return simplices


def homology_via_rows(simplices, char_mask):
    by_k = {}
    for s in simplices:
        good = True
        for v in s:
            if (bin(v & char_mask).count("1") % 2) == 0:
                good = False
                break
        if good:
            by_k.setdefault(len(s), []).append(s)
    max_k = max(by_k)
    c_vec = [len(by_k.get(k, ())) for k in range(max_k + 1)]
    r_vec = [0] * (max_k + 2)
    for k in range(1, max_k + 1):
        lower = by_k.get(k - 1, ())
        upper = by_k.get(k, ())
        if not lower or not upper:
            r_vec[k] = 0
            continue
        col_idx = {f: idx for idx, f in enumerate(upper)}
        # Build ROWS of boundary map d_k: C_k -> C_{k-1}.
        row_map = {f: {} for f in lower}
        for f in upper:
            cid = col_idx[f]
            for pos in range(k):
                face = f[:pos] + f[pos + 1:]
                row_map[face][cid] = -1 if (pos % 2) else 1
        rows = [row_map[f] for f in lower if row_map[f]]
        r_vec[k] = sparse_row_rank(rows)
    h_map = {}
    for k in range(max_k + 1):
        hk = c_vec[k] - r_vec[k] - r_vec[k + 1]
        check(hk >= 0, "negative homology rank")
        if hk > 0:
            h_map[k] = hk
    return tuple(c_vec), tuple(r_vec[:max_k + 1]), h_map


def complete_chains_7():
    # Strict inclusion chains of nonempty proper subsets of a 7-element set.
    out = [()]

    def rec(cur_mask, chain):
        for nxt in range(1, 127):
            if nxt != cur_mask and (nxt & cur_mask) == cur_mask:
                nc = chain + (nxt,)
                out.append(nc)
                rec(nxt, nc)

    rec(0, ())
    return out


def run_all():
    # 1. Inner 7-element 17-block building set D and Mobius table.
    inner_d = build_inner_d()
    mu_d, _ = mobius_all_subsets(inner_d, 7)
    exp_mu_d = {0: 1, 12: -1, 48: -1, 96: -1, 60: 1, 108: 1, 120: 1, 125: -1, 126: -1}
    check(mu_d == exp_mu_d, "inner Mobius mismatch")
    poly_d, b_sum = poly_from_mu(mu_d, 7)
    check(poly_d == (1, 3, 3, 2) and b_sum == -1, "A(t) or b mismatch")

    # 2. Check Boolean inflations for u = 0..5 are all unimodal, including u=5 vector.
    u_polys = []
    for u in range(6):
        lu = build_inflated_l(inner_d, u)
        mu_u, _ = mobius_all_subsets(lu, u + 7)
        pu, _ = poly_from_mu(mu_u, u + 7)
        # Check unimodality: never increases after a decrease.
        dec = False
        for i in range(len(pu) - 1):
            if pu[i + 1] < pu[i]:
                dec = True
            elif pu[i + 1] > pu[i]:
                check(not dec, "unexpected dip for u<6")
        u_polys.append(pu)
    check(u_polys[5] == (1, 13, 58, 107, 100, 100, 61), "u=5 polynomial mismatch")

    # 3. 13-element 143-block counterexample L and exact 8192-subset Mobius calculation.
    big_l = build_inflated_l(inner_d, 6)
    check(len(big_l) == 143, "L block count != 143")
    mu_l, adm_l = mobius_all_subsets(big_l, 13)
    check(len(adm_l) == 320, "L admissible count != 320")
    poly_l, s_l = poly_from_mu(mu_l, 13)
    check(poly_l == (1, 18, 123, 333, 444, 433, 488), "L Betti vector mismatch")
    check(poly_l[4] == 444 and poly_l[5] == 433 and poly_l[6] == 488, "valley anchor mismatch")
    check(s_l == 272, "L signed sum != 272")

    # 4. Exact 14-element (16384-subset) stabilization + 15/16-element extension axioms & edge case.
    l14 = prepend_stabilize(big_l, 13)
    check(len(l14) == 145, "L14 block count != 145")
    mu_14, _ = mobius_all_subsets(l14, 14)
    poly_14, s_14 = poly_from_mu(mu_14, 14)
    check(poly_14 == (1, 18, 123, 333, 444, 433, 488, 272), "L14 Betti mismatch")
    check(s_14 == 0, "L14 signed sum != 0")
    l15 = prepend_stabilize(l14, 14)
    l16 = prepend_stabilize(l15, 15)
    check(len(l15) == 147 and len(l16) == 149, "L15/L16 block counts")
    # At size 16, top is admissible with mu(top) = -(s_14) = 0; verify direct chordal closure.
    check(frozenset(range(1, 17)) in l16, "L16 top missing")

    # 5. Direct independent rational homology via sparse row-echelon elimination (zero chordal thm).
    inner_simp = build_nested_simplices_literal(inner_d, 7)
    inner_fvec = tuple(sum(1 for s in inner_simp if len(s) == k) for k in range(7))
    check(inner_fvec == (1, 16, 100, 313, 519, 435, 145), "inner f-vector mismatch")

    inner_h = {}
    nonzero_inner = []
    for mask in range(128):
        c_v, r_v, h_m = homology_via_rows(inner_simp, mask)
        inner_h[mask] = h_m
        if h_m:
            nonzero_inner.append(mask)
        if mask == 127:
            check(c_v == (1, 10, 37, 63, 51, 20, 3), "mask 127 C mismatch")
            check(r_v == (0, 1, 9, 28, 34, 17, 3), "mask 127 R mismatch")
            check(h_m == {3: 1}, "mask 127 H mismatch")
    check(len(nonzero_inner) == 10, "nonzero inner mask count != 10")

    outer_simp = complete_chains_7()
    check(len(outer_simp) == 47293, "outer chain count != 47293")
    outer_exp = {
        0: ((1,), (0,), {0: 1}),
        2: ((1, 64, 422, 1140, 1500, 960, 240), (0, 1, 62, 360, 780, 720, 240), {1: 1}),
        4: ((1, 64, 476, 1032, 912, 288), (0, 1, 63, 408, 624, 288), {2: 5}),
        6: ((1, 64, 482, 1020, 540), (0, 1, 63, 419, 540), {3: 61}),
    }
    outer_h = {}
    for k, (ec, er, eh) in outer_exp.items():
        c_v, r_v, h_m = homology_via_rows(outer_simp, (1 << k) - 1)
        check(c_v == ec and r_v == er and h_m == eh, "outer rank table mismatch for k=" + str(k))
        outer_h[k] = h_m

    # Verify all 4096 even joint characters directly via join tensor product.
    betti_chain = [0] * 7
    nz_chars = [0] * 7
    even_count = 0
    for j_mask in range(128):
        jw = bin(j_mask).count("1")
        for s_mask in range(64):
            sw = bin(s_mask).count("1")
            tot = jw + sw
            if tot % 2:
                continue
            even_count += 1
            out_sz = sw + (jw % 2)
            check(out_sz in outer_h, "invalid outer size")
            # Tensor product of shifted homologies.
            joined = {}
            for d1, r1 in inner_h[j_mask].items():
                for d2, r2 in outer_h[out_sz].items():
                    joined[d1 + d2] = joined.get(d1 + d2, 0) + r1 * r2
            for deg, rk in joined.items():
                check(2 * deg == tot, "venustus concentration failed")
            deg_k = tot // 2
            rk_k = joined.get(deg_k, 0)
            if rk_k > 0:
                nz_chars[deg_k] += 1
                betti_chain[deg_k] += rk_k
            # Cross-check exact equality against full 13-element Mobius value.
            full_mask = (j_mask << 6) | s_mask
            check(rk_k == abs(mu_l.get(full_mask, 0)), "chain vs Mobius mismatch")

    check(even_count == 4096, "even character count != 4096")
    check(tuple(nz_chars) == (1, 18, 63, 93, 84, 53, 8), "nonzero char distribution mismatch")
    check(tuple(betti_chain) == (1, 18, 123, 333, 444, 433, 488), "chain Betti mismatch")
    print("INNER_BLOCKS: 17 FVEC:", inner_fvec)
    print("L13_BLOCKS: 143 BETTI:", tuple(betti_chain), "NZ_CHARS:", tuple(nz_chars))
    print("L14_BETTI:", poly_14, "SIGNED_SUMS: 272 ->", s_14)
    print("INDEPENDENT_VERIFY_PASS")


def run_mutations():
    changes = [
        ("cur.add(frozenset([1, 3, 4]))", "cur.add(frozenset([1, 2, 4]))"),
        ("cur.add(frozenset([5, 6]))", "cur.add(frozenset([4, 6]))"),
        ("check(len(cur) == 17,", "check(len(cur) == 16,"),
        ("exp_mu_d = {0: 1, 12: -1, 48: -1, 96: -1, 60: 1, 108: 1, 120: 1, 125: -1, 126: -1}",
         "exp_mu_d = {0: 1, 12: -1, 48: -1, 96: -1, 60: 1, 108: 1, 120: 1, 125: 1, 126: -1}"),
        ("check(poly_d == (1, 3, 3, 2) and b_sum == -1,",
         "check(poly_d == (1, 3, 3, 2) and b_sum == 1,"),
        ("check(u_polys[5] == (1, 13, 58, 107, 100, 100, 61),",
         "check(u_polys[5] == (1, 13, 58, 107, 101, 100, 61),"),
        ("check(len(big_l) == 143,", "check(len(big_l) == 142,"),
        ("check(len(adm_l) == 320,", "check(len(adm_l) == 319,"),
        ("check(poly_l == (1, 18, 123, 333, 444, 433, 488),",
         "check(poly_l == (1, 18, 123, 333, 444, 444, 488),"),
        ("check(s_l == 272,", "check(s_l == 270,"),
        ("check(poly_14 == (1, 18, 123, 333, 444, 433, 488, 272),",
         "check(poly_14 == (1, 18, 123, 333, 444, 433, 488, 270),"),
        ("check(s_14 == 0,", "check(s_14 == 272,"),
        ("check(len(l15) == 147 and len(l16) == 149,",
         "check(len(l15) == 147 and len(l16) == 150,"),
        ("check(inner_fvec == (1, 16, 100, 313, 519, 435, 145),",
         "check(inner_fvec == (1, 16, 100, 313, 519, 435, 144),"),
        ("check(c_v == (1, 10, 37, 63, 51, 20, 3),",
         "check(c_v == (1, 10, 37, 63, 51, 20, 4),"),
        ("check(r_v == (0, 1, 9, 28, 34, 17, 3),",
         "check(r_v == (0, 1, 9, 28, 34, 17, 2),"),
        ("check(len(nonzero_inner) == 10,", "check(len(nonzero_inner) == 9,"),
        ("check(len(outer_simp) == 47293,", "check(len(outer_simp) == 47292,"),
        ("2: ((1, 64, 422, 1140, 1500, 960, 240), (0, 1, 62, 360, 780, 720, 240), {1: 1}),",
         "2: ((1, 64, 422, 1140, 1500, 960, 240), (0, 1, 62, 360, 780, 720, 240), {1: 2}),"),
        ("4: ((1, 64, 476, 1032, 912, 288), (0, 1, 63, 408, 624, 288), {2: 5}),",
         "4: ((1, 64, 476, 1032, 912, 288), (0, 1, 63, 408, 624, 288), {2: 6}),"),
        ("6: ((1, 64, 482, 1020, 540), (0, 1, 63, 419, 540), {3: 61}),",
         "6: ((1, 64, 482, 1020, 540), (0, 1, 63, 419, 540), {3: 60}),"),
        ("out_sz = sw + (jw % 2)", "out_sz = sw"),
        ("row_map[face][cid] = -1 if (pos % 2) else 1", "row_map[face][cid] = 1"),
        ("check(tuple(nz_chars) == (1, 18, 63, 93, 84, 53, 8),",
         "check(tuple(nz_chars) == (1, 18, 63, 93, 84, 53, 7),"),
    ]
    src = Path(__file__).read_bytes().decode("ascii")
    body, tail = src.split("def run_mutations():", 1)
    flags = []
    if sys.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    env = dict(os.environ)
    env["IND_VENUSTUS_CHILD"] = "1"
    with tempfile.TemporaryDirectory(prefix="ind-ven-") as tmp:
        for idx, (old, new) in enumerate(changes):
            check(body.count(old) == 1, "bad anchor: " + old)
            mod = body.replace(old, new) + "def run_mutations():" + tail
            fp = Path(tmp, "mut_" + str(idx) + ".py")
            fp.write_bytes(mod.encode("ascii"))
            res = subprocess.run([sys.executable] + flags + [str(fp)], env=env, capture_output=True, timeout=60)
            check(res.returncode == 3 and res.stderr.startswith(b"MUT_REJECT:"), "survived: " + old)
    print("INDEPENDENT_MUTANTS_KILLED:", len(changes))


if __name__ == "__main__":
    is_child = os.environ.get("IND_VENUSTUS_CHILD") == "1"
    try:
        run_all()
    except ValueError as exc:
        if not is_child:
            raise
        print("MUT_REJECT:", exc, file=sys.stderr)
        sys.exit(3)
    if sys.argv[1:] == ["--mutate"]:
        run_mutations()
    else:
        check(len(sys.argv) == 1, "unexpected cli args")
