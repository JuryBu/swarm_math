"""Independent exact verifier for ICM 2026 Snowden Sec 7.5(b) 4*2^n integer measures via sentinel pullback."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def mark_weights(z, a):
    after = []
    before = []
    for r in z:
        k = r.index(a)
        after.append(r[k + 1] if k + 1 < len(r) else -1)
        before.append(k == 0)
    f_val = int(after[0] >= 0 and len(set(after)) == 1)
    l_val = int(all(before))
    h_val = int(max(after) < 0)
    # Return (u, w, v, z_new) = (-F, L-F-H, L-F, -F-H)
    return (-f_val, l_val - f_val - h_val, l_val - f_val, -f_val - h_val)


def omit_pt(z, a):
    return tuple(tuple(i for i in r if i != a) for r in z)


def flip_orders(z, signs):
    return tuple(r if s == 1 else tuple(reversed(r)) for r, s in zip(z, signs))


def check_core():
    # 1) Exhaustive Q, L, and top-sentinel pullback verification across (1,4), (2,4), (3,3)
    pair_cnt = 0
    for dim, size in ((1, 4), (2, 4), (3, 3)):
        perms = list(itertools.permutations(range(size)))
        forms = ((perms[0],) + t for t in itertools.product(perms, repeat=dim - 1))
        for z in forms:
            for a, b in itertools.permutations(range(size), 2):
                aa = mark_weights(z, a)
                bb = mark_weights(z, b)
                ab = mark_weights(omit_pt(z, b), a)
                ba = mark_weights(omit_pt(z, a), b)
                require(all(aa[k] * ba[k] == bb[k] * ab[k] for k in range(4)), "q_rel")
                # Sentinel pullback: adjoining permanent common maximum turns u->z_new and v->w
                z_sent = tuple(r + (size,) for r in z)
                ms = mark_weights(z_sent, a)
                require(ms[0] == aa[3] and ms[2] == aa[1], "sentinel_pullback")
                # Linear amalgamation relation L
                opts = []
                for r in z:
                    ia, ib = r.index(a), r.index(b)
                    sw = list(r)
                    sw[ia], sw[ib] = sw[ib], sw[ia]
                    opts.append([r, tuple(sw)] if abs(ia - ib) == 1 else [r])
                diag = int(all(len(o) == 2 for o in opts))
                rhs = [diag] * 4
                for form in itertools.product(*opts):
                    for k, val in enumerate(mark_weights(form, a)):
                        rhs[k] += val
                require(tuple(rhs) == ab, "l_rel")
                pair_cnt += 1
    require(pair_cnt == 516, "pair_cnt_516")

    # 2) Exact 10-variable x 12-row alignment with Snowden 2404.08775v1 Fig. 1 & App. C
    marked = [
        ("1", 1), ("12", 1), ("12", 2), ("21", 1), ("21", 2),
        ("132", 2), ("132", 3), ("231", 2), ("231", 3), ("21354", 3),
    ]
    basis = [(tuple(range(1, len(s) + 1)), tuple(int(c) for c in s)) for s, _ in marked]
    rows = {
        1: "000-0-0000", 2: "0000--0000", 3: "000-00-000", 4: "0000-0-000",
        5: "0-00000-00", 6: "00-0000-00", 7: "0-000000-0", 8: "00-00000-0",
        21: "+0000-0000", 22: "+00000-000", 23: "+000000-00", 24: "+0000000-0",
    }
    row_groups = [(1, 2, 21), (4, 3, 22), (5, 6, 23), (8, 7, 24)]
    sign_list = [(1, -1), (-1, 1), (1, 1), (-1, -1)]
    enc = {0: "0", 1: "+", -1: "-"}
    for sgn, rids in zip(sign_list, row_groups):
        for k in range(3):
            got = "".join(enc[mark_weights(flip_orders(z, sgn), a)[k]] for z, (_, a) in zip(basis, marked))
            require(got == rows[rids[k]], "table_align")

    # 3) Pairwise distinctness of all 4 * 2^n integer measures for n = 2, 3, 4
    counts = []
    for n in (2, 3, 4):
        signs = list(itertools.product((1, -1), repeat=n))
        probes = [((0,),) * n]
        mid = ((2, 1, 0),) + ((1, 0, 2),) * (n - 1)
        probes.extend(flip_orders(mid, s) for s in signs)
        probes.extend(flip_orders(((1, 0),) * n, s) for s in signs)
        sigs = {
            tuple(mark_weights(flip_orders(z, s), 1 if len(z[0]) > 1 else 0)[k] for z in probes)
            for s in signs for k in range(4)
        }
        require(len(sigs) == 4 * (1 << n), "distinct_4x2n")
        counts.append(len(sigs))
    return pair_cnt, tuple(counts)


MUTANTS = [
    ("l_val - f_val - h_val", "l_val - f_val + h_val"),
    ("after[0] >= 0 and len(set(after)) == 1", "after[0] < 0 and len(set(after)) == 1"),
    ("ms[0] == aa[3] and ms[2] == aa[1]", "ms[0] == aa[2] and ms[2] == aa[1]"),
    ("diag = int(all(len(o) == 2 for o in opts))", "diag = int(any(len(o) == 2 for o in opts))"),
    ("4 * (1 << n)", "3 * (1 << n)"),
    ('1: "000-0-0000"', '1: "000+0-0000"'),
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
    print("ICM2026 Snowden 4x2n integer measures OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
