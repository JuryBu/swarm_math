import ast
import collections
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def ck(ok, label):
    if not ok:
        raise ValueError("CERT:" + label)


def check_gem(n, gens):
    ck(len(gens) == 4, "four-colors")
    for g in gens:
        ck(len(g) == n, "len")
        for i in range(n):
            j = g[i]
            ck(0 <= j < n and j != i and g[j] == i, "fpf-inv")
    pair_cycles = []
    for a in range(4):
        for b in range(a + 1, 4):
            seen = [False] * n
            cyc = 0
            for i in range(n):
                if not seen[i]:
                    cyc += 1
                    x = i
                    while not seen[x]:
                        seen[x] = True
                        y = gens[a][x]
                        seen[y] = True
                        x = gens[b][y]
            pair_cycles.append(cyc)
    idx_map = {(0, 1): 0, (0, 2): 1, (0, 3): 2, (1, 2): 3, (1, 3): 4, (2, 3): 5}
    for skip in range(4):
        cols = [c for c in range(4) if c != skip]
        seen = [False] * n
        q = collections.deque([0])
        seen[0] = True
        cnt = 0
        while q:
            u = q.popleft()
            cnt += 1
            for c in cols:
                v = gens[c][u]
                if not seen[v]:
                    seen[v] = True
                    q.append(v)
        ck(cnt == n, "residue-conn")
        csum = (
            pair_cycles[idx_map[(cols[0], cols[1])]]
            + pair_cycles[idx_map[(cols[0], cols[2])]]
            + pair_cycles[idx_map[(cols[1], cols[2])]]
        )
        ck(2 * csum == n + 4, "residue-sphere")
    return tuple(pair_cycles)


def comp(a, b):
    return tuple(a[x] for x in b)


def inv_perm(p):
    out = [0] * len(p)
    for i, v in enumerate(p):
        out[v] = i
    return tuple(out)


def group_order_bfs(n, gens):
    ident = tuple(range(n))
    seen = {ident}
    q = collections.deque([ident])
    while q:
        cur = q.popleft()
        for g in gens:
            nxt = comp(g, cur)
            if nxt not in seen:
                seen.add(nxt)
                q.append(nxt)
    return len(seen)


def group_order_schreier(n, gens):
    cur = [tuple(g) for g in gens]
    order = 1
    orbits = []
    for base in range(n):
        ident = tuple(range(n))
        trans = {base: ident}
        q = collections.deque([base])
        while q:
            y = q.popleft()
            ty = trans[y]
            for g in cur:
                z = g[y]
                if z not in trans:
                    trans[z] = comp(g, ty)
                    q.append(z)
        if len(trans) > 1:
            orbits.append(len(trans))
            order *= len(trans)
        nxt = set()
        for y, ty in trans.items():
            for g in cur:
                z = g[y]
                s = comp(inv_perm(trans[z]), comp(g, ty))
                if s != ident:
                    nxt.add(s)
        cur = sorted(nxt)
        if not cur:
            break
    return order, tuple(orbits)


def make_16_gem():
    c0 = [1, 0, 3, 2, 5, 4, 7, 6, 9, 8, 11, 10, 13, 12, 15, 14]
    c1 = [5, 2, 1, 4, 3, 0, 9, 8, 7, 6, 15, 12, 11, 14, 13, 10]
    pairs2 = [(4, 9), (7, 15), (3, 6), (2, 14), (1, 13), (0, 12), (8, 10), (5, 11)]
    pairs3 = [(4, 7), (9, 15), (5, 6), (8, 14), (0, 10), (1, 11), (2, 12), (3, 13)]
    c2 = [0] * 16
    c3 = [0] * 16
    for u, v in pairs2:
        c2[u], c2[v] = v, u
    for u, v in pairs3:
        c3[u], c3[v] = v, u
    return [tuple(c0), tuple(c1), tuple(c2), tuple(c3)]


def make_standard_lens(p, q):
    m = 2 * p
    n = 2 * m
    idx = lambda i, j: i * m + (j % m)
    g0, g1, g2, g3 = [0] * n, [0] * n, [0] * n, [0] * n
    for i in range(2):
        for j in range(m):
            u = idx(i, j)
            step = 1 if (j % 2 == 0) else -1
            g0[u] = idx(1 - i, 1 - j + 2 * q)
            g1[u] = idx(i, j - step)
            g2[u] = idx(i, j + step)
            g3[u] = idx(1 - i, 1 - j)
    return [tuple(g0), tuple(g1), tuple(g2), tuple(g3)]


def all_matchings(n):
    out = []
    used = [False] * n
    cur = [0] * n

    def rec(first):
        while first < n and used[first]:
            first += 1
        if first == n:
            out.append(tuple(cur))
            return
        used[first] = True
        for partner in range(first + 1, n):
            if not used[partner]:
                used[partner] = True
                cur[first] = partner
                cur[partner] = first
                rec(first + 1)
                used[partner] = False
        used[first] = False

    rec(0)
    return out


def small_max_order(n):
    c0 = tuple(i + 1 if i % 2 == 0 else i - 1 for i in range(n))
    k = divmod(n, 2)[0]
    aut = []

    def gen_aut(idx, chosen, perm):
        if idx == k:
            aut.append(tuple(perm))
            return
        for blk in range(k):
            if not chosen[blk]:
                chosen[blk] = True
                a, b = 2 * blk, 2 * blk + 1
                gen_aut(idx + 1, chosen, perm + [a, b])
                gen_aut(idx + 1, chosen, perm + [b, a])
                chosen[blk] = False

    gen_aut(0, [False] * k, [])
    mats = all_matchings(n)

    def conj(g, p):
        res = [0] * n
        for i in range(n):
            res[p[i]] = p[g[i]]
        return tuple(res)

    def reps_and_stabs(stab_list):
        seen = set()
        out = []
        for m in mats:
            if m in seen:
                continue
            orb = set()
            for p in stab_list:
                orb.add(conj(m, p))
            rep = min(orb)
            seen.update(orb)
            sub = [p for p in stab_list if conj(rep, p) == rep]
            out.append((rep, sub))
        return out

    best = 0
    for c1, st1 in reps_and_stabs(aut):
        for c2, st2 in reps_and_stabs(st1):
            for c3, _ in reps_and_stabs(st2):
                gens = [c0, c1, c2, c3]
                try:
                    check_gem(n, gens)
                except ValueError:
                    continue
                ord_g, _ = group_order_schreier(n, gens)
                if ord_g > best:
                    best = ord_g
    return best


def verify_all():
    g16 = make_16_gem()
    cyc16 = check_gem(16, g16)
    ck(cyc16 == (3, 3, 4, 4, 3, 3), "cyc16")
    o16_bfs = group_order_bfs(16, g16)
    o16_sch, orb16 = group_order_schreier(16, g16)
    ck(o16_bfs == 12288 and o16_sch == 12288, "ord16")
    ck(orb16 == (16, 8, 6, 2, 2, 2, 2), "orb16")

    g20 = make_standard_lens(5, 2)
    cyc20 = check_gem(20, g20)
    ck(cyc20 == (5, 5, 2, 2, 5, 5), "cyc20")
    o20_bfs = group_order_bfs(20, g20)
    o20_sch, _ = group_order_schreier(20, g20)
    ck(o20_bfs == 100 and o20_sch == 100 and o20_bfs < o16_bfs, "ord20")

    for p, q in ((3, 1), (5, 2), (7, 2), (7, 3)):
        ck(math.gcd(p, q) == 1, "coprime")
        gp = make_standard_lens(p, q)
        check_gem(4 * p, gp)
        op, _ = group_order_schreier(4 * p, gp)
        ck(op == 4 * p * p, "formula-4p2")

    smax = tuple(small_max_order(n) for n in (2, 4, 6, 8))
    ck(smax == (2, 4, 36, 576), "small-max")
    return o16_bfs, o20_bfs, smax


def anchors():
    return [
        ("ck(2 * csum ==", ' n + 4, "residue-sphere")', 'ck(2 * csum == n + 6, "residue-sphere")'),
        ("pairs2 = [(4, 9),", " (7, 15),", "pairs2 = [(4, 15), (7, 9),"),
        ("pairs3 = [(4, 7),", " (9, 15),", "pairs3 = [(4, 15), (9, 7),"),
        ("g0[u] = idx(1 - i,", " 1 - j + 2 * q)", "g0[u] = idx(1 - i, 1 - j + q)"),
        ("g1[u] = idx(i,", " j - step)", "g1[u] = idx(i, j + step)"),
        ("ck(o16_bfs == 12288", " and o16_sch == 12288,", "ck(o16_bfs == 6144 and o16_sch == 6144,"),
        ("ck(o20_bfs == 100", " and o20_sch == 100", "ck(o20_bfs == 200 and o20_sch == 200"),
        ("ck(op == 4 * p * p,", ' "formula-4p2")', 'ck(op == 2 * p * p, "formula-4p2")'),
        ("ck(smax == (2, 4,", ' 36, 576), "small-max")', 'ck(smax == (2, 4, 36, 192), "small-max")'),
        ("ck(cyc16 == (3, 3, 4,", ' 4, 3, 3), "cyc16")', 'ck(cyc16 == (3, 3, 4, 4, 3, 4), "cyc16")'),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["probe"]:
        o16, o20, smax = verify_all()
        print("L52_COLOR_GROUP min16=" + str(o16) + " std20=" + str(o20) + " small_max=" + str(smax))
        return
    ck(not sys.argv[1:], "args")
    src = Path(__file__).read_bytes()
    ck(src.isascii() and not any(c in src for c in (13, 47, 92)) and bytes([42, 42]) not in src, "ascii")
    code = src.decode("ascii")
    ck(max(map(len, code.splitlines())) <= 115 and src.endswith(bytes([10])), "lines")
    ck(not any(isinstance(n, ast.Assert) for n in ast.walk(ast.parse(code))), "ast")
    cand = anchors()
    seen = set()
    base = []
    with tempfile.TemporaryDirectory() as wd:
        child = Path(wd).joinpath("spec.py")
        child.write_bytes(src)
        for opt in ([], ["-O"]):
            p = subprocess.run([sys.executable] + opt + [os.fspath(child), "probe"], capture_output=True)
            ck(p.returncode == 0 and not p.stderr, "baseline")
            base.append(p.stdout)
        ck(base[0] == base[1], "modes")
        for a, b, rep in cand:
            old = a + b
            ck(code.count(old) == 1 and old not in seen, "anchor")
            seen.add(old)
            changed = code.replace(old, rep, 1)
            ast.parse(changed)
            child.write_bytes(changed.encode("ascii"))
            for opt in ([], ["-O"]):
                p = subprocess.run([sys.executable] + opt + [os.fspath(child), "probe"], capture_output=True)
                ck(p.returncode != 0 and b"ValueError: CERT:" in p.stderr and not p.stdout, "survived")
    print(base[0].decode("ascii").strip())
    print("L52_MUTANTS=" + str(len(seen)) + " BOTH_MODES=PASS")


if __name__ == "__main__":
    main()
