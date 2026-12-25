import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(cond, label):
    if not cond:
        raise RuntimeError("CHECK_FAILED:" + label)


def turan_edges(n, r):
    parts = r - 1
    q, rem = divmod(n, parts)
    sizes = [q + 1] * rem + [q] * (parts - rem)
    total = (n * (n - 1)) >> 1
    inside = sum((s * (s - 1)) >> 1 for s in sizes)
    return total - inside


def build_block_host(block_sizes):
    n = sum(block_sizes)
    block_of = []
    for b_idx, sz in enumerate(block_sizes):
        block_of.extend([b_idx] * sz)
    adj = [0] * n
    arcs = 0
    for u in range(n):
        for v in range(n):
            if u == v:
                continue
            if block_of[u] != block_of[v] or u < v:
                adj[u] |= 1 << v
                arcs = arcs + 1
    return n, adj, arcs


def core_checks():
    n16, adj16, arcs16 = build_block_host([6, 5, 5])
    require(n16 == 16, "n16_eq_16")
    require(arcs16 == 205, "h16_arcs_205")
    turan_2 = 2 * turan_edges(16, 6)
    require(turan_2 == 204, "twice_turan_16_6_204")
    require(arcs16 > turan_2, "h16_beats_twice_turan")

    c3_list = []
    for a in range(n16):
        for b in range(a + 1, n16):
            for c in range(a + 1, n16):
                if b == c:
                    continue
                if ((adj16[a] >> b) & 1) and ((adj16[b] >> c) & 1) and ((adj16[c] >> a) & 1):
                    c3_list.append((a, b, c))
    require(len(c3_list) > 0, "h16_has_c3")
    join_hits = 0
    for i in range(len(c3_list)):
        t1 = c3_list[i]
        s1 = set(t1)
        for j in range(i + 1, len(c3_list)):
            t2 = c3_list[j]
            if s1.intersection(t2):
                continue
            ok = True
            for u in t1:
                for v in t2:
                    if not (((adj16[u] >> v) & 1) and ((adj16[v] >> u) & 1)):
                        ok = False
                        break
                if not ok:
                    break
            if ok:
                join_hits = join_hits + 1
    require(join_hits == 0, "h16_zero_c3_join_c3")

    q7 = [0] * 7
    for u in range(7):
        for diff in (1, 2, 4):
            q7[u] |= 1 << ((u + diff) % 7)
    t4_in_q7 = 0
    for p in itertools.permutations(range(7), 4):
        u0, u1, u2, u3 = p
        if (
            ((q7[u0] >> u1) & 1)
            and ((q7[u0] >> u2) & 1)
            and ((q7[u0] >> u3) & 1)
            and ((q7[u1] >> u2) & 1)
            and ((q7[u1] >> u3) & 1)
            and ((q7[u2] >> u3) & 1)
        ):
            t4_in_q7 = t4_in_q7 + 1
    require(t4_in_q7 == 0, "q7_no_t4")

    arcs240 = 240 * 239 - 8 * ((30 * 29) >> 1)
    turan240_2 = 2 * turan_edges(240, 16)
    require(arcs240 == 53880, "h240_arcs_53880")
    require(turan240_2 == 53760, "twice_turan_240_16_53760")
    require(arcs240 > turan240_2, "h240_beats_twice_turan")

    for k in range(2, 51):
        t = (k - 2) >> 1
        min_verts = 3 * k + 4 * t
        r_val = 4 * k + 2 * t - 2
        s_val = 2 * k + t
        require(min_verts <= r_val, "order_budget_" + str(k))
        require(r_val == 2 * s_val - 2, "r_equals_2s_minus_2_" + str(k))
        lb = r_val + 1
        if k >= 4:
            require(lb > 4 * k - 1, "beats_4k_minus_1_" + str(k))


# MUTATION_HARNESS_BEGIN

MUTATIONS = [
    ("arcs16 == 205", "arcs16 == 204"),
    ("turan_2 == 204", "turan_2 == 206"),
    ("join_hits == 0", "join_hits == 1"),
    ("t4_in_q7 == 0", "t4_in_q7 == 1"),
    ("arcs240 == 53880", "arcs240 == 53760"),
    ("turan240_2 == 53760", "turan240_2 == 53880"),
    ("lb > 4 * k - 1", "lb > 4 * k + 10"),
]


def run_mutations():
    src = pathlib.Path(__file__).read_text(encoding="utf-8")
    head, marker, tail = src.partition("# MUTATION_HARNESS_BEGIN")
    require(marker != "", "mutation_marker")
    killed = 0
    tmp = pathlib.Path(tempfile.mkdtemp(prefix="mut_lin_"))
    try:
        for idx, (old, new) in enumerate(MUTATIONS):
            require(head.count(old) == 1, "unique_anchor_" + str(idx))
            mut_src = head.replace(old, new, 1) + marker + tail
            mfile = pathlib.Path(os.path.join(str(tmp), "m_" + str(idx) + ".py"))
            mfile.write_bytes(mut_src.encode("utf-8"))
            p = subprocess.run(
                [sys.executable, "-B", "-S", str(mfile), "--probe"],
                capture_output=True,
                timeout=30,
            )
            require(p.returncode != 0, "mutant_must_fail_" + str(idx))
            err_txt = p.stderr.decode("utf-8", "replace")
            require("CHECK_FAILED:" in err_txt, "mutant_semantic_" + str(idx))
            killed = killed + 1
    finally:
        for child in tmp.iterdir():
            child.unlink()
        tmp.rmdir()
    return killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    core_checks()
    if "--probe" in sys.argv[1:]:
        print("PROBE_OK")
        return
    killed = run_mutations()
    require(killed == len(MUTATIONS), "all_mutants_killed")
    print("LIN_2603_10766V1_VERIFIED mutations=" + str(killed))


if __name__ == "__main__":
    main()
