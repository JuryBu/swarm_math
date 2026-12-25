"""Independent exact verifier for He-Chen 2612.38333v1 Sec IV-E non-entropic quotient face interior."""
import hashlib
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile


def require(ok, msg="witness"):
    if not ok:
        raise ValueError(msg)


def popcnt(x):
    return bin(x).count("1")


K_MASK = 15
L_MASK = 255
R_MASK = 3855
HL = (240, 51, 60, 195, 204)
HR = (15, 771, 3075, 780, 3084)


def side_rank(s, exc):
    return min(popcnt(s), 4) - (1 if s in exc else 0)


def matroid_ranks(s):
    u = s & L_MASK
    v = s & R_MASK
    r1 = min(5, side_rank(u, HL) + popcnt(s >> 8))
    r2 = min(side_rank(v, HR) + popcnt(s & 240), side_rank(v | K_MASK, HR))
    return r1, r2


def check_face_and_zy():
    f_list = []
    g_list = []
    for s in range(4096):
        r1, r2 = matroid_ranks(s)
        f_list.append(r1)
        g_list.append(r2)
    require((f_list[0], g_list[0], f_list[4095], g_list[4095]) == (0, 0, 5, 4), "endpoints")

    # Basis exchange for all 716 M1 bases and 421 M2 bases
    counts = []
    for h_arr, rk in ((f_list, 5), (g_list, 4)):
        b_cnt = 0
        for base in range(4096):
            if popcnt(base) != rk or h_arr[base] != rk:
                continue
            b_cnt += 1
            for j in range(12):
                bit = 1 << j
                if not (base & bit):
                    continue
                cand = 0
                for k in range(12):
                    kb = 1 << k
                    if not (base & kb) and h_arr[(base ^ bit) | kb] == rk:
                        cand |= kb
                require(h_arr[4095 ^ (cand | bit)] < rk, "basis_exchange")
        counts.append(b_cnt)
    require(counts == [716, 421], "basis_counts")

    # Sparse Gaussian elimination mod 101 for jointly tight Shannon equalities
    pivots = {}

    def add_eq(row):
        cur = {k: v % 101 for k, v in row.items() if k and (v % 101)}
        while cur:
            j = max(cur)
            if j not in pivots:
                inv = pow(cur[j], -1, 101)
                pivots[j] = {k: (v * inv) % 101 for k, v in cur.items()}
                return
            c = cur[j]
            for k, v in pivots[j].items():
                w = (cur.get(k, 0) - c * v) % 101
                if w:
                    cur[k] = w
                elif k in cur:
                    del cur[k]

    for s in range(4096):
        if not (s & (~L_MASK)):
            require((f_list[s], g_list[s]) == (side_rank(s, HL), min(3, popcnt(s))), "rest_L")
        if not (s & (~R_MASK)):
            require((f_list[s], g_list[s]) == (min(5, popcnt(s)), side_rank(s, HR)), "rest_R")
        if 0 < s < 4095:
            require(f_list[s] + f_list[4095 ^ s] > 5 and g_list[s] + g_list[4095 ^ s] > 4, "conn")
        if popcnt(s) == 1:
            require(f_list[s] == 1 and g_list[s] == 1, "no_loops")
        require(f_list[s] - g_list[s] in (0, 1), "quot_delta")
        absent = [1 << i for i in range(12) if not (s & (1 << i))]
        for bit in absent:
            a = s | bit
            u = f_list[a] - f_list[s]
            v = g_list[a] - g_list[s]
            require(0 <= v <= u <= 1, "unit_quot")
            if u == 0 and v == 0:
                add_eq({s: -1, a: 1})
        for b1, b2 in itertools.combinations(absent, 2):
            a = s | b1
            b = s | b2
            c = a | b2
            u = f_list[a] + f_list[b] - f_list[s] - f_list[c]
            v = g_list[a] + g_list[b] - g_list[s] - g_list[c]
            require(u >= 0 and v >= 0, "submod")
            if u == 0 and v == 0:
                add_eq({a: 1, b: 1, s: -1, c: -1})
    require(len(pivots) == 4093, "face_rank_4093")

    def zy_val(arr, a, b, c, d):
        def mi(x, y, z=0):
            return arr[x | z] + arr[y | z] - arr[z] - arr[x | y | z]
        return mi(c, d) + mi(c, a | b) + 3 * mi(a, b, c) + mi(a, b, d) - 2 * mi(a, b)

    zy_res = [(zy_val(h, 48, 192, 3, 12), zy_val(h, 3, 12, 768, 3072)) for h in (f_list, g_list)]
    require(zy_res == [(-1, 5), (5, -1)], "zy_pinch")
    return counts, len(pivots), zy_res


# Exact F_49 = F_7[T] mod (T^2 + 1) tables; x = a + 7*b via divmod(x, 7)
def build_f49():
    add_t = [[0] * 49 for _ in range(49)]
    mul_t = [[0] * 49 for _ in range(49)]
    neg_t = [0] * 49
    for x in range(49):
        bx, ax = divmod(x, 7)
        neg_t[x] = ((-ax) % 7) + 7 * ((-bx) % 7)
        for y in range(49):
            by, ay = divmod(y, 7)
            add_t[x][y] = ((ax + ay) % 7) + 7 * ((bx + by) % 7)
            mul_t[x][y] = ((ax * ay - bx * by) % 7) + 7 * ((ax * by + bx * ay) % 7)
    inv_t = [0] * 49
    for x in range(1, 49):
        for y in range(1, 49):
            if mul_t[x][y] == 1:
                inv_t[x] = y
                break
    return add_t, mul_t, neg_t, inv_t


F_ADD, F_MUL, F_NEG, F_INV = build_f49()


def vec_ax(v, k, w):
    return [F_ADD[x][F_MUL[k][y]] for x, y in zip(v, w)]


def vec_scale(v, k):
    return [F_MUL[x][k] for x in v]


def rref_f49(rows):
    basis = {}
    for row in rows:
        v = list(row)
        for j in sorted(basis):
            if v[j]:
                v = vec_ax(v, F_NEG[v[j]], basis[j])
        j = next((i for i, e in enumerate(v) if e), None)
        if j is None:
            continue
        v = vec_scale(v, F_INV[v[j]])
        for h in basis:
            if basis[h][j]:
                basis[h] = vec_ax(basis[h], F_NEG[basis[h][j]], v)
        basis[j] = v
    return basis


def unit_vec(dim, idx):
    return [1 if i == idx else 0 for i in range(dim)]


def eval_vec(s, offset, z_val=0):
    v = [0] * 7
    if s is None:
        v[offset + 2] = 1
    else:
        v[offset] = 1
        v[offset + 1] = s % 7
        v[offset + 2] = (s * s) % 7
    v[6] = z_val
    return v


def build_f49_blocks(gam):
    h_rows = [
        eval_vec(0, 0), eval_vec(3, 3, 1), eval_vec(None, 0), eval_vec(-3, 3, 1),
        eval_vec(3, 0, 1), eval_vec(0, 3), eval_vec(-3, 0, 1), eval_vec(None, 3),
    ]
    for s in (1, -1, 2, -2):
        h_rows.append(eval_vec(s, 0))
        h_rows.append(eval_vec(s, 3))
    z_bas = rref_f49(zip(*h_rows))
    free = [i for i in range(16) if i not in z_bas]
    q_mat = []
    for j in free:
        w = unit_vec(16, j)
        for k, row in z_bas.items():
            w[k] = F_NEG[row[j]]
        q_mat.append(w)
    right = [list(col) for col in zip(*q_mat)]
    v_left = [
        vec_ax(vec_scale(h_rows[0], 5), 6, h_rows[1]),
        vec_ax(vec_scale(h_rows[2], 3), 6, h_rows[3]),
        vec_ax(h_rows[4], 2, h_rows[5]),
        vec_ax(h_rows[6], 4, h_rows[7]),
    ]
    w_left = [h_rows[i] for i in (0, 2, 5, 7)]
    v_right = [right[i] for i in (1, 3, 4, 6)]
    w_right = [right[i] for i in (0, 2, 5, 7)]

    # Verify unique linear relation v1 + v2 + v3 + v4 = 0 and dim = 3 (guarantees minor degree <= 3)
    for vs in (v_left, v_right):
        acc = [0] * len(vs[0])
        for row in vs:
            acc = vec_ax(acc, 1, row)
        require(not any(acc) and len(rref_f49(vs)) == 3, "dim3_relation")

    src = v_left[:3] + w_left
    dst = v_right[:3] + [vec_ax(w_right[j], gam[j], v_right[j]) for j in range(4)]
    form = rref_f49([a + b for a, b in zip(src, dst)])
    require(sorted(form) == list(range(7)), "glue_7")

    # Verify corrected projection coordinates (3.5): g(s) has (2s, -4s, 1, s^2) mod 7
    chg = rref_f49([row + unit_vec(7, i) for i, row in enumerate(src)])

    def proj4(row):
        out = [0, 0, 0, 0]
        for i, x in enumerate(row):
            out = vec_ax(out, x, chg[i][10:14])
        return out

    for j, s in enumerate((1, -1, 2, -2)):
        require(proj4(h_rows[8 + 2 * j]) == [a % 7 for a in (1, s * s, 2 * s, 3 * s)], "proj_f")
        require(proj4(h_rows[9 + 2 * j]) == [a % 7 for a in (2 * s, -4 * s, 1, s * s)], "proj_g")

    mid = []
    for row in h_rows[8:]:
        vv = [0] * 9
        for i, c in enumerate(row):
            vv = vec_ax(vv, c, form[i][7:])
        mid.append(vv)
    cols = right[:8] + mid + right[8:]
    return [cols[2 * i:2 * i + 2] for i in range(12)]


GAMMA = (12, 24, 46, 34)


def check_f49_realization():
    blocks = build_f49_blocks(GAMMA)

    def walk(idx, mask, bas):
        if idx == 12:
            r1, r2 = matroid_ranks(mask)
            require(len(bas) == r1 + r2, "rank_mismatch_" + str(mask))
            return
        walk(idx + 1, mask, bas)
        nxt = rref_f49(list(bas.values()) + blocks[idx])
        walk(idx + 1, mask | (1 << idx), nxt)

    walk(0, 0, {})
    raw = bytes(val for blk in blocks for row in blk for val in row)
    digest = hashlib.sha256(raw).hexdigest()
    require(digest == "a04841f7d209f75caa360ad128cb9eb1cbdb226fe8f35bb8f723e6c7afe01060", "sha256_216")
    return digest


def check_core():
    r_face = check_face_and_zy()
    digest = check_f49_realization()
    return r_face, digest[:16]


MUTANTS = [
    ("HL = (240, 51, 60, 195, 204)", "HL = (15, 51, 60, 195, 204)"),
    ("require(len(pivots) == 4093", "require(len(pivots) == 4092"),
    ("3 * mi(a, b, c) + mi(a, b, d)", "2 * mi(a, b, c) + mi(a, b, d)"),
    ("GAMMA = (12, 24, 46, 34)", "GAMMA = (0, 24, 46, 34)"),
    ("w_right = [right[i] for i in (0, 2, 5, 7)]", "w_right = [right[i] for i in (0, 2, 5, 6)]"),
    ("require(proj4(h_rows[9 + 2 * j]) == [a % 7 for a in (2 * s, -4 * s, 1, s * s)]",
     "require(proj4(h_rows[9 + 2 * j]) == [a % 7 for a in (-2 * s, 4 * s, 1, s * s)]"),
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
    print("He-Chen 2612.38333v1 Sec IV-E entropic face OK:", res, "mutants:", killed)
    return 0


if __name__ == "__main__":
    sys.exit(main())
