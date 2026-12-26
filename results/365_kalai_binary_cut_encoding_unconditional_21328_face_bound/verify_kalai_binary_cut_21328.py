"""Exact integer and rational verifier for recursive binary cut-chain encoding,
concave full-prefix entropy optimization, and the unconditional centrally
symmetric polytope face-count lower bound 2.13284283 <= B_6 < 2.13284284.

Offline Python 3.9+ standard-library script (zero floats, zero ast.Div, zero
bare assert, pure 7-bit ASCII, pure LF). Run with --mutate for 47 physical
single-site source mutation tests in both normal and -O modes.
"""
import ast
import itertools as it
import math
import operator
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from functools import lru_cache, reduce
from pathlib import Path


def req(cond, tag):
    if not cond:
        raise ValueError("FAIL " + tag)


def within(x, y):
    return (x & y) == x


def popcnt(v):
    return bin(v).count("1")


def mask(indices):
    return sum(1 << i for i in indices)


def face_closure(facets, top):
    faces = {top, 0}
    for facet in facets:
        faces.update(x & facet for x in tuple(faces))
    return faces


class Lattice:
    def __init__(self, faces):
        req(within(1, 3) and not within(3, 1), "within-order")
        self.f = sorted(faces)
        self.top = self.f[-1]
        self.rk = {0: 0}
        for y in self.f[1:]:
            self.rk[y] = 1 + max(
                self.rk[x] for x in self.f if x != y and within(x, y)
            )
        self.r = self.rk[self.top]
        self.lev = [
            tuple(x for x in self.f if self.rk[x] == k)
            for k in range(self.r + 1)
        ]
        self.up = {
            x: [
                y for y in self.f
                if within(x, y) and self.rk[y] == self.rk[x] + 1
            ]
            for x in self.f
        }
        self.join = {}
        for x, y in it.product(self.f, repeat=2):
            req((x & y) in faces, "not-intersection-closed")
            z = reduce(
                operator.and_, (w for w in self.f if within(x | y, w))
            )
            self.join[x, y] = z
        for x in self.f:
            for y in self.f:
                if within(x, y) and x != y:
                    req(
                        any(within(v, y) for v in self.up[x]),
                        "ungraded-interval",
                    )

    @lru_cache(None)
    def flags(self, x, y):
        if x == y:
            return ((x,),)
        return tuple(
            (x,) + c
            for v in self.up[x]
            if within(v, y)
            for c in self.flags(v, y)
        )

    @lru_cache(None)
    def lift(self, x, b, d):
        if b == d:
            return x
        n = next(c for c in self.up[b] if within(c, d))
        y = next(
            c for c in self.up[x] if within(c, n) and not within(c, b)
        )
        return self.lift(y, n, d)


def dual_faces(lat):
    facets = lat.lev[lat.r - 1]
    return {
        sum(1 << i for i, b in enumerate(facets) if within(x, b))
        for x in lat.f
    }


def simplex_product_faces(m, n):
    rows = range(m)
    cols = range(n)
    top = (1 << (m * n)) - 1
    facets = [top ^ mask(i * n + j for j in cols) for i in rows]
    facets += [top ^ mask(i * n + j for i in rows) for j in cols]
    return face_closure(facets, top)


def build_models():
    pent = [mask((i, (i + 1) % 5)) for i in range(5)]
    cube = [
        mask(i for i in range(8) if (i >> j) % 2 == s)
        for j in range(3)
        for s in (0, 1)
    ]
    octa = [
        mask(2 * j + i for j, i in enumerate(signs))
        for signs in it.product((0, 1), repeat=3)
    ]
    pyramid = [15] + [16 | mask((j, (j + 1) % 4)) for j in range(4)]
    cyclic = []
    for subset in it.combinations(range(6), 4):
        vals = [
            math.prod(i - j for j in subset)
            for i in range(6)
            if i not in subset
        ]
        if min(vals) > 0 or max(vals) < 0:
            cyclic.append(mask(subset))
    rings = [mask((k + i, k + (i + 1) % 3)) for k in (0, 3) for i in range(3)]
    return [
        ("tetra", set(range(16)), (1, 4, 6, 4, 1), 24),
        ("cube", face_closure(cube, 255), (1, 8, 12, 6, 1), 48),
        ("octa", face_closure(octa, 63), (1, 6, 12, 8, 1), 48),
        ("prism", simplex_product_faces(2, 3), (1, 6, 9, 5, 1), 36),
        ("pyramid", face_closure(pyramid, 31), (1, 5, 8, 5, 1), 32),
        ("pentagon", face_closure(pent, 31), (1, 5, 5, 1), 10),
        ("cyclic64", face_closure(cyclic, 63), (1, 6, 15, 18, 9, 1), 216),
        ("tri_x_tri", simplex_product_faces(3, 3), (1, 9, 18, 15, 6, 1), 216),
        ("two_rings", face_closure(rings, 63), (1, 6, 6, 1), 12),
    ]


def has_relative_complement(lat, x, b, d):
    return any(
        within(y, d) and (y & b) == x and lat.join[y, b] == d
        for y in lat.f
    )


def euler_sign(lat, x, d):
    return (-1) ** (lat.rk[d] - lat.rk[x])


def lift_and_mobius_check(lat):
    triples = 0
    for x, d in it.product(lat.f, repeat=2):
        if not within(x, d):
            continue
        interval = [b for b in lat.f if within(x, b) and within(b, d)]
        atoms = [v for v in lat.up[x] if within(v, d)]
        mob = {x: 1}
        for a in interval[1:]:
            mob[a] = -sum(val for y, val in mob.items() if within(y, a))
        req(mob[d] == euler_sign(lat, x, d), "eulerian-interval")
        grouped = 0
        unfiltered = 0
        for k in range(len(atoms) + 1):
            for sub in it.combinations(atoms, k):
                unfiltered += (-1) ** k
                j = reduce(lambda h, v: lat.join[h, v], sub, x)
                if j == d:
                    grouped += (-1) ** k
        req(grouped == mob[d], "join-filtered-mobius")
        req(unfiltered == (1 if x == d else 0), "unfiltered-atom-sum")
        for b in interval:
            y = lat.lift(x, b, d)
            req(
                within(y, d) and (y & b) == x and lat.join[y, b] == d,
                "lift-endpoints",
            )
            req(
                lat.rk[y] == lat.rk[x] + lat.rk[d] - lat.rk[b],
                "lift-rank",
            )
            for n in lat.up[b]:
                if not within(n, d):
                    continue
                choices = [
                    z for z in lat.up[x]
                    if within(z, n) and not within(z, b)
                ]
                req(
                    bool(choices) and all(
                        (z & b) == x and lat.join[z, b] == n for z in choices
                    ),
                    "local-lift-escapes",
                )
            triples += 1
    return triples


def encode_chain(chain, lift_fn):
    if len(chain) == 3:
        return (chain[1],)
    x = chain[1]
    for j in range(2, len(chain) - 1, 2):
        x = lift_fn(x, chain[j], chain[j + 1])
    return (x,) + encode_chain(chain[::2], lift_fn)


def decode_word(word, top, join_fn):
    if len(word) == 1:
        return (0, word[0], top)
    even = decode_word(word[1:], top, join_fn)
    odd = []
    x = word[0]
    for b in reversed(even[1:-1]):
        odd.append(join_fn(x, b))
        x = x & b
    odd.append(x)
    odds = tuple(reversed(odd))
    return tuple(v for pair in zip(even, odds) for v in pair) + (top,)


def rank_vector(lengths):
    out = []
    cur = list(lengths)
    while len(cur) > 1:
        out.append(sum(cur[::2]))
        cur = [x + y for x, y in zip(cur[::2], cur[1::2])]
    return tuple(out)


def choose(n, k):
    return math.comb(n, k) if 0 <= k <= n else 0


@lru_cache(None)
def dp_marks(lens, a, surplus=False):
    ways = {0: 1}
    cut = 0
    for size in lens[:a]:
        nxt = {}
        for count, val in ways.items():
            for j in range(size + 1):
                if count + j <= cut:
                    k = count + j
                    nxt[k] = nxt.get(k, 0) + val * choose(size, j)
        cut += size
        ways = nxt
    tail = sum(lens[a:])
    if not surplus:
        return sum(val * choose(tail, cut - k) for k, val in ways.items())
    return sum(
        val * sum(choose(tail, t) for t in range(cut - k, tail + 1))
        for k, val in ways.items()
    )


def multinomial(lens):
    return math.factorial(sum(lens)) // math.prod(
        math.factorial(k) for k in lens
    )


def D_profile(lens, a, surplus=False):
    return (
        multinomial(lens)
        * dp_marks(lens, a, surplus)
        * dp_marks(lens[::-1], len(lens) - a, surplus)
    )


def compositions(n, b):
    for cuts in it.combinations(range(1, n), b - 1):
        edges = (0,) + cuts + (n,)
        yield tuple(y - x for x, y in zip(edges, edges[1:]))


def check_models(brief=False):
    stats = []
    tot_triples = tot_codes = tot_pos = tot_all = 0
    for name, ff, fv, count in build_models():
        if brief and name not in ("tetra", "cube", "two_rings"):
            continue
        lat = Lattice(ff)
        flags = lat.flags(0, lat.top)
        req(tuple(map(len, lat.lev)) == fv and len(flags) == count, "census")
        req(len(dual_faces(lat)) == len(lat.f), "duality-size")
        triples = lift_and_mobius_check(lat)
        codes = pos_ineq = all_ineq = 0
        n_nonempty = len(lat.f) - 1
        for b in (2, 4):
            for lens in compositions(lat.r, b):
                edges = (0,) + tuple(it.accumulate(lens))
                rv = rank_vector(lens)
                cut_set = {tuple(f[k] for k in edges) for f in flags}
                used = set()
                for c in cut_set:
                    w = encode_chain(c, lat.lift)
                    req(
                        decode_word(w, lat.top, lambda u, v: lat.join[u, v])
                        == c,
                        "decode-roundtrip",
                    )
                    req(
                        tuple(lat.rk[v] for v in w) == rv
                        and within(c[1], reduce(operator.and_, w)),
                        "ranks-and-vertex",
                    )
                    used.add(w)
                req(len(used) == len(cut_set), "encoding-injective")
                codes += len(used)
                j_cnt = sum(
                    1
                    for seq in it.product(*(lat.lev[k] for k in rv))
                    if reduce(operator.and_, seq)
                )
                for a in range(1, b):
                    s = sum(lens[:a])
                    d_fix = D_profile(lens, a, False)
                    d_surp = D_profile(lens, a, True)
                    rhs_fix = j_cnt * len(lat.lev[s]) ** 2
                    rhs_surp = j_cnt * n_nonempty ** 2
                    req(
                        len(flags) * d_fix <= math.factorial(lat.r) * rhs_fix,
                        "finite-fixed-rank",
                    )
                    req(
                        rhs_fix <= n_nonempty ** (len(rv) + 2),
                        "fixed-N-only",
                    )
                    req(
                        len(flags) * d_surp
                        <= math.factorial(lat.r) * rhs_surp,
                        "finite-surplus",
                    )
                    req(
                        rhs_surp <= n_nonempty ** (len(rv) + 2),
                        "surplus-N-only",
                    )
                    pos_ineq += int(d_fix > 0)
                    all_ineq += 1
        tot_triples += triples
        tot_codes += codes
        tot_pos += pos_ineq
        tot_all += all_ineq
        stats.append((name, triples, codes, pos_ineq, all_ineq))
    # 7-element graded globally atomistic counterexample lacking interval
    # atomisticity: {}, {a}, {b}, {c}, {a,b}, {a,c}, {a,b,c}.
    bad = Lattice({0, 1, 2, 4, 3, 5, 7})
    atoms_bad = bad.lev[1]
    for z in bad.f[1:]:
        sub_atoms = [v for v in atoms_bad if within(v, z)]
        req(
            reduce(lambda u, v: bad.join[u, v], sub_atoms) == z,
            "bad-is-globally-atomistic",
        )
    req(not has_relative_complement(bad, 2, 3, 7), "global-atomistic-fails")
    req(has_relative_complement(bad, 1, 3, 7), "bad-positive-control")
    if not brief:
        print(
            "MODELS:", len(stats),
            "triples=" + str(tot_triples),
            "chains=" + str(tot_codes),
            "pos_ineq=" + str(tot_pos) + "/" + str(tot_all),
        )
    return stats


def flip_flag(lat, chain):
    t = list(chain)
    for i in range(len(t) - 2, 0, -1):
        others = [
            v for v in lat.up[t[i - 1]]
            if within(v, t[i + 1]) and v != t[i]
        ]
        req(len(others) == 1, "rank2-diamond")
        t[i] = others[0]
    return tuple(t)


def coatom_weight(atoms, weights, coatom):
    return sum(weights[v] for v in atoms if not within(v, coatom))


def mark_outputs(lat, flag, bits):
    cur = {0}
    for i in range(1, len(flag)):
        if bits & (1 << (i - 1)):
            cur = {
                z for v in cur for z in lat.up[v]
                if within(z, flag[i]) and not within(z, flag[i - 1])
            }
    return cur


def shift_target(bits, r):
    t = 1
    while t <= r and (bits & (1 << (t - 1))):
        t += 1
    nxt = next(
        (j for j in range(t + 1, r + 1) if bits & (1 << (j - 1))), None
    )
    if nxt is None:
        return None
    moved = bits ^ (1 << (nxt - 1)) ^ (1 << (t - 1))
    return t, nxt, moved


def maximal_common_lower_bounds(down, u, v):
    common = down[u] & down[v]
    return {
        x for x in common
        if not any(x != y and x in down[y] for y in common)
    }


def check_precursor(brief=False):
    intervals = shifts = 0
    for name, ff, _, _ in build_models():
        if brief and name not in ("tetra", "pentagon", "two_rings"):
            continue
        lat = Lattice(ff)
        for x, y in it.product(lat.f, repeat=2):
            m = lat.rk[y] - lat.rk[x]
            if not within(x, y) or m < 2:
                continue
            flags = lat.flags(x, y)
            atoms = sorted(v for v in lat.up[x] if within(v, y))
            coatoms = {f[-2] for f in flags}
            flipped = []
            for f in flags:
                t = flip_flag(lat, f)
                req(not within(t[1], f[-2]), "flipped-atom-avoids-coatom")
                flipped.append(t)
            req(set(flipped) == set(flags), "flip-is-bijection")
            weights = {a: i * i + 2 for i, a in enumerate(atoms, 1)}
            z_map = {b: coatom_weight(atoms, weights, b) for b in coatoms}
            c_min = {
                v: min(z_map[b] for b in coatoms if not within(v, b))
                for v in atoms
            }
            for s in range(1, m + 1):
                left = right = 1
                for f in flags:
                    v, h, b = f[1], f[s], f[-2]
                    left *= s * len(lat.flags(v, h)) * z_map[b]
                    right *= weights[v] * len(lat.flags(x, h))
                req(left >= right, "prop-C-weighted")
                for h in {f[s] for f in flags}:
                    charge = sum(
                        Q(weights[v], c_min[v])
                        for v in atoms
                        if within(v, h)
                    )
                    req(charge <= s, "rank-charge")
                intervals += 1
        paths = lat.flags(0, lat.top)
        r = lat.r
        counts = [1] * (1 << r)
        for f in paths:
            seen = set()
            for bits in range(1 << r):
                cur = mark_outputs(lat, f, bits)
                req(
                    bool(cur)
                    and cur.isdisjoint(seen)
                    and all(lat.rk[z] == popcnt(bits) for z in cur),
                    "mark-disjointness",
                )
                for z in cur:
                    for i in range(1, r + 1):
                        step_inc = (z & f[i]) != (z & f[i - 1])
                        req(
                            bool((bits >> (i - 1)) & 1) == step_inc,
                            "mark-recovery",
                        )
                seen.update(cur)
                counts[bits] *= len(cur)
        for bits in range(1 << r):
            res = shift_target(bits, r)
            if res is None:
                continue
            t, nxt, moved = res
            for q in range(t, nxt):
                lprod = counts[bits] * (q - t + 1) ** len(paths)
                rprod = counts[moved]
                for f in paths:
                    lprod *= len(lat.flags(f[t], f[q]))
                    rprod *= len(lat.flags(f[t - 1], f[q]))
                req(lprod >= rprod, "left-shift-ineq")
                shifts += 1
    # Rank-3 non-lattice Eulerian poset (K_{2,2} middle + bottom/top).
    down = [{0}, {0, 1}, {0, 2}, {0, 1, 2, 3}, {0, 1, 2, 4}, set(range(6))]
    rk = (0, 1, 1, 2, 2, 3)
    for y in range(6):
        for x in down[y] - {y}:
            alt = sum((-1) ** rk[v] for v in down[y] if x in down[v])
            req(alt == 0, "k22-eulerian")
    req(maximal_common_lower_bounds(down, 3, 4) == {1, 2}, "k22-no-meet")
    if not brief:
        print("PRECURSOR: propC=" + str(intervals), "shifts=" + str(shifts))


def bool_lift(x, b, d):
    return x | (d & ~b)


def bool_join(a, b):
    return a | b


def bool_covertex_count(r, rv):
    return sum(
        (-1) ** (i + 1)
        * choose(r, i)
        * math.prod(choose(r - i, k - i) for k in rv)
        for i in range(1, min(rv) + 1)
    )


def bool_mark_terminal(perm, bits):
    out = 0
    for idx, elem in enumerate(perm):
        if bits & (1 << idx):
            out |= 1 << elem
    return out


def check_deep(brief=False):
    # Exact check of bool_covertex_count against direct enumeration at r=4.
    b4 = Lattice(set(range(16)))
    for rv4 in ((2, 2), (1, 2)):
        direct_j4 = sum(
            1 for seq in it.product(b4.lev[rv4[0]], b4.lev[rv4[1]])
            if seq[0] & seq[1]
        )
        req(bool_covertex_count(4, rv4) == direct_j4, "bool-covertex-exact")
    # Deep Boolean controls: r=8 (all 40,320 flags) and r=16 (orbit rep).
    counts = []
    for r in (8, 16):
        lens = (1,) * r
        rv = rank_vector(lens)
        top = (1 << r) - 1
        if r == 8:
            ps = (
                it.islice(it.permutations(range(r)), 24)
                if brief
                else it.permutations(range(r))
            )
        else:
            ps = (tuple(range(r)),)
        words = set()
        for perm in ps:
            chain = (0,) + tuple(
                it.accumulate((1 << i for i in perm), operator.or_)
            )
            w = encode_chain(chain, bool_lift)
            req(decode_word(w, top, bool_join) == chain, "deep-decode")
            req(
                tuple(map(popcnt, w)) == rv
                and within(chain[1], reduce(operator.and_, w)),
                "deep-ranks",
            )
            req(w not in words, "deep-injective")
            words.add(w)
        j_val = bool_covertex_count(r, rv)
        req(j_val > 0, "bool-covertex-pos")
        for a in range(1, r):
            req(
                D_profile(lens, a, False) <= j_val * choose(r, a) ** 2,
                "deep-fixed-ineq",
            )
            req(
                D_profile(lens, a, True) <= j_val * ((1 << r) - 1) ** 2,
                "deep-surplus-ineq",
            )
        counts.append((r, len(words), j_val))
    # Rank-5 Boolean surplus fixed-rank counterexample (s=1, l_1=1):
    # 15 valid surplus mark sets on {2,3,4,5} exceed f_[1](B_5) = 5.
    perm5 = (0, 1, 2, 3, 4)
    surp_masks = [
        bits for bits in range(1, 32)
        if not (bits & 1) and popcnt(bits) >= 1
    ]
    terms = {bool_mark_terminal(perm5, bits) for bits in surp_masks}
    req(len(surp_masks) == 15 and len(terms) == 15, "rank5-surplus-count")
    req(
        all(bool_mark_terminal(perm5, bits) == bits for bits in surp_masks),
        "rank5-surplus-identity",
    )
    req(dp_marks((1, 4), 1, True) == 15, "rank5-surplus-dp")
    req(15 > choose(5, 1) and 15 <= (1 << 5) - 1, "rank5-surplus-gap")
    if not brief:
        req(counts[0][1] == 40320 and counts[1][1] == 1, "deep-counts")
        print(
            "DEEP: B8_flags=" + str(counts[0][1]),
            "B16_orbit=" + str(counts[1][1]),
            "rank5_surplus=15>5",
        )


@lru_cache(None)
def direct_marks(lens, a, surplus):
    edges = tuple(it.accumulate(lens))
    s = edges[a - 1]
    legal = set()
    total_r = sum(lens)
    for m_bits in range(1 << total_r):
        cnt = popcnt(m_bits)
        if cnt < s or (not surplus and cnt != s):
            continue
        marks = tuple(i + 1 for i in range(total_r) if m_bits & (1 << i))
        old = 0
        for e in edges[:a]:
            if any(marks[t] <= e for t in range(old, e)):
                break
            old = e
        else:
            legal.add(m_bits)
    return frozenset(legal)


def subdivide_index(a, j):
    return a + int(j < a)


def extreme_W(m, A, B):
    M = 2 * m - 1
    return Q(1 + B, A) + Q((1 + A) * (1 + (M - 1) * (1 + B)), B)


def check_marks_and_extreme(brief=False):
    profiles = refinements = first_side = 0
    max_r = 7 if brief else 9
    for r in range(2, max_r):
        for b in range(2, r + 1):
            for lens in compositions(r, b):
                for a in range(1, b):
                    for extra in (False, True):
                        p_set = direct_marks(lens, a, extra)
                        q_set = direct_marks(lens[::-1], b - a, extra)
                        req(
                            len(p_set) == dp_marks(lens, a, extra)
                            and len(q_set)
                            == dp_marks(lens[::-1], b - a, extra),
                            "mark-dp",
                        )
                        for j in range(b):
                            for k in range(1, lens[j]):
                                new_l = (
                                    lens[:j]
                                    + (k, lens[j] - k)
                                    + lens[j + 1:]
                                )
                                aa = subdivide_index(a, j)
                                req(
                                    p_set <= direct_marks(new_l, aa, extra)
                                    and q_set
                                    <= direct_marks(
                                        new_l[::-1], b + 1 - aa, extra
                                    ),
                                    "subdivision-containment",
                                )
                                req(
                                    D_profile(lens, a, extra)
                                    <= D_profile(new_l, aa, extra),
                                    "subdivision-D",
                                )
                                refinements += 1
                                first_side += int(j == 0 or j == b - 1)
                        profiles += 1
    # Extreme single-segment split a=1 elimination.
    for m in (2, 4, 8):
        M = 2 * m - 1
        for A, B in ((1, 3), (2, 5), (5, 2)):
            total = Q(0)
            for label in range(2 * m):
                for p_bit, q_bit in it.product((0, 1), repeat=2):
                    if (label == 0 and p_bit) or (label == M and q_bit):
                        continue
                    total += Q(A ** p_bit * B ** q_bit, A if label == 0 else B)
            req(extreme_W(m, A, B) == total, "extreme-one-letter")
            for lens in (
                (M,) + (1,) * M,
                (M + 1,) + (2,) + (1,) * (M - 1),
            ):
                for extra in (False, True):
                    val = D_profile(lens, 1, extra)
                    req(0 < val <= total ** sum(lens), "extreme-fixed")
        req(extreme_W(m, 1, 3) == Q(8 * M, 3) + 2, "extreme-spec")
        if m >= 4:
            req(extreme_W(m, 1, 3) < 3 * M and 2 ** 3 > 4, "extreme-sep")
    for m in (2, 4) if brief else (2, 4, 8):
        M = 2 * m - 1
        cells = {}
        for label in range(M + 1):
            for p_bit, q_bit in it.product((0, 1), repeat=2):
                if (label == 0 and p_bit) or (label == M and q_bit):
                    continue
                key = (p_bit - int(label == 0), q_bit - int(label != 0))
                cells[key] = cells.get(key, 0) + 1
        poly = {(0, 0): 1}
        for n in range(1, M + 3):
            nxt = {}
            for (i, j), cnt in poly.items():
                for (h, k), mul in cells.items():
                    pos = (i + h, j + k)
                    nxt[pos] = nxt.get(pos, 0) + cnt * mul
            poly = nxt
            if n >= M + 1:
                for extra in (False, True):
                    marked = sum(
                        D_profile(lens, 1, extra)
                        for lens in compositions(n, M + 1)
                    )
                    cap = sum(
                        v for (i, j), v in poly.items()
                        if (i >= 0 and j >= 0 if extra else i == 0 and j == 0)
                    )
                    req(
                        marked <= cap <= extreme_W(m, 1, 3) ** n,
                        "extreme-laurent",
                    )
    if not brief:
        print(
            "MARKS:",
            "profiles=" + str(profiles),
            "refinements=" + str(refinements),
            "first_side=" + str(first_side),
        )


def atan_recip(q):
    s = sum((Q((-1) ** k, (2 * k + 1) * q ** (2 * k + 1)) for k in range(20)), Q())
    return s, s + Q(1, 41 * q ** 41)


def pi_interval():
    l5, h5 = atan_recip(5)
    l239, h239 = atan_recip(239)
    lo, hi = 16 * l5 - 4 * h239, 16 * h5 - 4 * l239
    req(
        Q(3141592653589793, 10 ** 15) < lo < hi < Q(3141592653589794, 10 ** 15),
        "machin-enclosure",
    )
    return lo, hi


def quartic(m, x):
    return (m - 2) * x ** 4 + x ** 3 - x - (m - 1)


def root_bracket(m):
    lo, hi = Q(1), Q(4, 3)
    req(quartic(m, lo) < 0 < quartic(m, hi), "root-initial-sign")
    for _ in range(72):
        mid = (lo + hi) * Q(1, 2)
        if quartic(m, mid) < 0:
            lo = mid
        else:
            hi = mid
    req(quartic(m, lo) < 0 < quartic(m, hi), "bisection-invariant")
    return lo, hi


def zsum(m, x):
    return m - 1 + 2 * x + (m - 2) * x * x


def C_range(m):
    lo, hi = root_bracket(m)
    return (
        2 * zsum(m, lo) * (1 + Q(1, hi ** 2)),
        2 * zsum(m, hi) * (1 + Q(1, lo ** 2)),
    )


def integer_floor(x):
    return x.numerator // x.denominator


def floor_nth(x, p):
    lo, hi = 0, 1
    while hi ** p <= x:
        hi *= 2
    while hi - lo > 1:
        mid = (lo + hi) // 2
        if mid ** p <= x:
            lo = mid
        else:
            hi = mid
    return lo


def xpoly(x):
    return 5 * x ** 3 - 8 * x * x + 5 * x - 1


def p4_witness():
    return Q(11 ** 22, 2 ** 13 * 3 ** 3 * 7 ** 7)


def check_constants(brief=False):
    pi_lo, pi_hi = pi_interval()
    c_floors = [
        200000000,
        1145806307,
        2783210937,
        5992847844,
        12396665732,
        25198386991,
    ]
    b_floors = [
        146459188,
        205971803,
        212879185,
        213284283,
        212354114,
        211196432,
    ]
    scale = 10 ** 8
    b6_lo = Q(213284283, scale)
    b6_hi = Q(213284284, scale)
    for p in range(3, 9):
        m = 2 ** (p - 3)
        c_lo, c_hi = (Q(2), Q(2)) if m == 1 else C_range(m)
        lc, hc = integer_floor(scale * c_lo), integer_floor(scale * c_hi)
        lb = floor_nth(scale ** p * pi_lo * c_lo * Q(1, 2), p)
        hb = floor_nth(scale ** p * pi_hi * c_hi * Q(1, 2), p)
        req(
            lc == hc == c_floors[p - 3] and lb == hb == b_floors[p - 3],
            "table-certificate",
        )
        if p == 6:
            req(
                b6_lo ** 6 <= pi_lo * c_lo * Q(1, 2)
                and pi_hi * c_hi * Q(1, 2) < b6_hi ** 6,
                "B6-tight-window",
            )
            # Honest d=6 comparison: ceil(B_6^6) = 95 < 127 < 729.
            req(94 < pi_lo * c_lo * Q(1, 2) and pi_hi * c_hi * Q(1, 2) < 95, "d6-95")
        else:
            req(pi_hi * c_hi * Q(1, 2) < b6_lo ** p, "p6-strictly-beats-other")
        if p == 4:
            rat = p4_witness()
            req(
                rat ** 2 > 108 ** 11
                and rat < c_lo ** 11
                and c_lo > extreme_W(2, 1, 3),
                "p4-witness-improves",
            )
            req(
                rat * (pi_lo * Q(1, 2)) ** 11 > Q(20597, 10000) ** 44,
                "p4-witness-base",
            )
    # Infinite tail p >= 8 via simplex upper bound C_p <= 2^p.
    req(2 ** 7 * pi_hi < b6_lo ** 8, "simplex-tail-p8")
    # Conditional sharp Mahler benchmark check: (12*sqrt(3))^(1/4) > 2.135.
    req(Q(2135, 1000) ** 8 < 432, "conditional-mahler-bp-2135")
    # Corrected p=4 algebraic identity: (1+2t)^3 f(t/(1+2t)) = t^3 - t - 1.
    for n in range(1, 10):
        t = Q(n, 7)
        z = 1 + 2 * t
        req(z ** 3 * xpoly(Q(t, z)) == t ** 3 - t - 1, "p4-correct-sub")
    lo4, hi4 = root_bracket(2)
    req(
        Q(1, 1 + 2 * lo4) < Q(1, 3) and xpoly(Q(1, 3)) == Q(-1, 27),
        "p4-wrong-sub-excluded",
    )
    req(xpoly(Q(lo4, 1 + 2 * lo4)) < 0 < xpoly(Q(hi4, 1 + 2 * hi4)), "p4-root")
    if not brief:
        print(
            "CONSTANTS: B6_floor=" + str(b_floors[3]),
            "C6_floor=" + str(c_floors[3]),
            "C4_floor=" + str(c_floors[1]),
            "p6_unique_optimal=True",
        )


def face_poly_A(lat, w):
    return sum(w ** (lat.rk[x] - 1) for x in lat.f if x)


def covertex_poly_J(lat, zs):
    atoms = lat.lev[1]
    ans = Q(0)
    for size in range(1, len(atoms) + 1):
        for ss in it.combinations(atoms, size):
            union = sum(ss)
            ans += (-1) ** (size - 1) * math.prod(
                sum(z ** (lat.rk[x] - 1) for x in lat.f if within(union, x))
                for z in zs
            )
    return ans


def new_bottom_product(base, seg):
    n_seg = max(seg.f).bit_length()
    faces = {0}
    for x in base.f[1:]:
        for y in seg.f[1:]:
            val = sum(
                y << (i * n_seg)
                for i in range(x.bit_length())
                if (x >> i) & 1
            )
            faces.add(val)
    return Lattice(faces)


def mirror_profile(m, t):
    u = [t] + [Q(1)] * (m - 1)
    v = [Q(0), t] + [t * t] * (m - 2)
    return u, v


def mirror_balance(m, t):
    u, v = mirror_profile(m, t)
    return t * t * sum(v) - sum(u)


def cross_polytope_lower(d, ell):
    return 3 ** (d * ell) - (3 ** ell - 2) ** d


def simplex_covertex_formula(d, ell):
    return 2 ** (ell * (d + 1)) - (2 ** ell - 1) ** (d + 1)


def check_tensor(brief=False):
    all_mods = build_models()
    base = Lattice(all_mods[-1][1])
    seg = Lattice(set(range(4)))
    prod = new_bottom_product(base, seg)
    req(len(prod.f) - 1 == (len(base.f) - 1) * (len(seg.f) - 1), "prod-N")
    req(prod.r == base.r + seg.r - 1, "prod-rank")
    lhs_f = (
        len(prod.flags(0, prod.top))
        * math.factorial(base.r - 1)
        * math.factorial(seg.r - 1)
    )
    rhs_f = (
        math.factorial(prod.r - 1)
        * len(base.flags(0, base.top))
        * len(seg.flags(0, seg.top))
    )
    req(lhs_f == rhs_f, "prod-flag-interleave")
    for x, y in it.product(prod.f, repeat=2):
        if x != y and within(x, y):
            alt = sum(
                (-1) ** prod.rk[z]
                for z in prod.f
                if within(x, z) and within(z, y)
            )
            req(alt == 0, "prod-eulerian")
    for w, u, v in (
        (Q(9, 4), Q(1, 4), Q(4)),
        (Q(1), Q(4, 9), Q(9)),
        (Q(1), Q(1), Q(1)),
    ):
        req(
            face_poly_A(prod, w) == face_poly_A(base, w) * face_poly_A(seg, w),
            "A-multiplication",
        )
        req(
            covertex_poly_J(prod, (u, v))
            == covertex_poly_J(base, (u, v)) * covertex_poly_J(seg, (u, v)),
            "J-multiplication",
        )
        direct_j = sum(
            u ** (base.rk[x] - 1) * v ** (base.rk[y] - 1)
            for x, y in it.product(base.f[1:], repeat=2)
            if x & y
        )
        req(covertex_poly_J(base, (u, v)) == direct_j, "J-direct-check")
        for lat in (base, seg, prod):
            d = lat.r - 1
            phi = Q(len(lat.flags(0, lat.top)), math.factorial(d))
            c4_hi = C_range(2)[1]
            req(
                (phi * c4_hi ** d) ** 2 * (u * v * w * w) ** d
                <= (covertex_poly_J(lat, (u, v)) * face_poly_A(lat, w) ** 2)
                ** 2,
                "weighted-tensor-ineq",
            )
    if not brief:
        # Check weighted tensor bound for ell=2,3,4 on polytopes.
        for name, ff, _, nf in all_mods[:6]:
            lat = Lattice(ff)
            d = lat.r - 1
            phi = Q(nf, math.factorial(d))
            for ell in (2, 3, 4):
                c_lo, _ = C_range(1 << (ell - 1))
                for tilt in ((Q(1), Q(1)), (Q(2), Q(1, 2))):
                    zs = tuple(tilt[i % 2] for i in range(ell))
                    w = tilt[-1]
                    j_val = covertex_poly_J(lat, zs)
                    a_val = face_poly_A(lat, w)
                    req(
                        (phi * c_lo ** d) ** 2 * (math.prod(zs) * w * w) ** d
                        <= (j_val * a_val ** 2) ** 2,
                        "polytope-weighted-" + name,
                    )
    # Mirror profile algebra and theta = lambda = 1/2.
    for m in (2, 4, 8, 16, 32):
        for t in (Q(1), Q(6, 5), Q(4, 3)):
            u, v = mirror_profile(m, t)
            req(sum(u) + sum(v) == zsum(m, t), "mirror-norm")
            req(mirror_balance(m, t) == quartic(m, t), "quartic-balance")
            req(
                all(v[i] <= sum(u[:i]) for i in range(m)),
                "mirror-prefix-feasible",
            )
            lens = [a + b for a, b in zip(u, v)]
            req(set(rank_vector(lens + lens[::-1])) == {sum(lens)}, "mirror-half")
    # Cross-polytope full-face coupling barrier (d=1..3, ell=1..3).
    for d in range(1, 4):
        words = list(it.product((0, 1, 2), repeat=d))
        proper = [
            mask(2 * j + c - 1 for j, c in enumerate(w) if c)
            for w in words
            if any(w)
        ]
        nonempty = proper + [(1 << (2 * d)) - 1]
        for ell in range(1, 4):
            j_exact = sum(
                1 for tup in it.product(nonempty, repeat=ell)
                if reduce(operator.and_, tup)
            )
            req(
                cross_polytope_lower(d, ell) <= j_exact <= 3 ** (d * ell),
                "cross-coupling-bound",
            )
    # Extremal benchmark exact formulas: simplex, cube, and cyclic C(6,4).
    tetra = Lattice(all_mods[0][1])
    cube = Lattice(all_mods[1][1])
    cyc = Lattice(all_mods[6][1])
    for ell in (1, 2, 3):
        ones = (Q(1),) * ell
        req(
            covertex_poly_J(tetra, ones) == simplex_covertex_formula(3, ell),
            "simplex-J-formula",
        )
        req(
            covertex_poly_J(cube, ones) == (2 ** (ell + 1) - 1) ** 3,
            "cube-J-formula",
        )
    h_cyc = (1, 2, 3, 2, 1)
    req(
        len(cyc.f) - 1 == sum(2 ** (4 - i) * h_cyc[i] for i in range(5)),
        "cyclic-N-hvec",
    )
    req(
        len(cyc.flags(0, cyc.top)) == math.factorial(4) * sum(h_cyc),
        "cyclic-phi-hvec",
    )
    if not brief:
        print("TENSOR: prod_euler=OK mirror=OK cross_coupling=OK extremal=OK")


def run_all():
    check_precursor(False)
    check_constants(False)
    check_models(False)
    check_deep(False)
    check_marks_and_extreme(False)
    check_tensor(False)


def run_focus(group):
    dispatch = {
        "models": lambda: check_models(True),
        "precursor": lambda: check_precursor(True),
        "deep": lambda: check_deep(True),
        "marks": lambda: check_marks_and_extreme(True),
        "constants": lambda: check_constants(True),
        "tensor": lambda: check_tensor(True),
    }
    try:
        dispatch[group]()
    except ValueError as exc:
        print("KILLED:", str(exc))
        return 27
    return 0


# MUTANT_CATALOG
MUTANTS = (
    ("models", "return (x & y) == x", "return (x & y) == y"),
    ("models", "return self.lift(y, n, d)", "return x"),
    (
        "models",
        "if b == d:\n            return x",
        "if b == d:\n            return b",
    ),
    ("models", "return (chain[1],)", "return (chain[0],)"),
    ("models", "x = chain[1]\n    for j", "x = chain[0]\n    for j"),
    ("models", "x = x & b", "x = x | b"),
    ("models", "odd.append(join_fn(x, b))", "odd.append(x & b)"),
    ("models", "out.append(sum(cur[::2]))", "out.append(sum(cur[1::2]))"),
    (
        "models",
        "if j == d:\n                    grouped",
        "if j != d:\n                    grouped",
    ),
    (
        "models",
        "return (-1) ** (lat.rk[d] - lat.rk[x])",
        "return (-1) ** (lat.rk[d] - lat.rk[x] + 1)",
    ),
    (
        "models",
        "within(y, d) and (y & b) == x and lat.join[y, b] == d\n        for y",
        "within(y, d) and (y & b) == b and lat.join[y, b] == d\n        for y",
    ),
    ("precursor", "t[i] = others[0]", "t[i] = chain[i]"),
    ("precursor", "if not within(v, coatom)", "if within(v, coatom)"),
    ("precursor", "if bits & (1 << (i - 1)):", "if bits & (1 << i):"),
    (
        "precursor",
        "and not within(z, flag[i - 1])",
        "and within(z, flag[i - 1])",
    ),
    (
        "precursor",
        "moved = bits ^ (1 << (nxt - 1)) ^ (1 << (t - 1))",
        "moved = bits ^ (1 << (nxt - 1))",
    ),
    (
        "precursor",
        "common = down[u] & down[v]",
        "common = down[u] | down[v]",
    ),
    ("deep", "return x | (d & ~b)", "return x | (d & b)"),
    ("deep", "return a | b", "return a & b"),
    ("deep", "(-1) ** (i + 1)", "(-1) ** i"),
    ("deep", "choose(r - i, k - i)", "choose(r - i, k)"),
    ("deep", "if bits & (1 << idx):", "if bits & (1 << (idx + 1)):"),
    ("marks", "if count + j <= cut:", "if count + j < cut:"),
    ("marks", "if count + j <= cut:", "if j <= cut:"),
    ("marks", "val * choose(size, j)", "val * choose(size - 1, j)"),
    (
        "marks",
        "val * choose(tail, cut - k)",
        "val * choose(tail, cut - k + 1)",
    ),
    (
        "marks",
        "range(cut - k, tail + 1)",
        "range(cut - k + 1, tail + 1)",
    ),
    ("marks", "return a + int(j < a)", "return a + int(j + 1 < a)"),
    ("marks", "Q(1 + B, A)", "Q(B, A)"),
    (
        "marks",
        "(1 + A) * (1 + (M - 1) * (1 + B))",
        "(1 + A) * (1 + M * (1 + B))",
    ),
    (
        "marks",
        "(1 + A) * (1 + (M - 1) * (1 + B))",
        "(1 + A) * (1 + (M - 1) * B)",
    ),
    ("marks", "M = 2 * m - 1\n    return Q", "M = 2 * m - 2\n    return Q"),
    ("constants", "16 * l5 - 4 * h239", "16 * l5 + 4 * h239"),
    ("constants", "16 * h5 - 4 * l239", "16 * h5 - 5 * l239"),
    (
        "constants",
        "Q((-1) ** k, (2 * k + 1) * q ** (2 * k + 1))",
        "Q((-1) ** k, (2 * k + 2) * q ** (2 * k + 1))",
    ),
    (
        "constants",
        "(m - 2) * x ** 4 + x ** 3 - x - (m - 1)",
        "(m - 2) * x ** 4 + x ** 3 + x - (m - 1)",
    ),
    (
        "constants",
        "m - 1 + 2 * x + (m - 2) * x * x",
        "m - 1 + x + (m - 2) * x * x",
    ),
    (
        "constants",
        "2 * zsum(m, lo) * (1 + Q(1, hi ** 2))",
        "2 * zsum(m, lo) * (1 + Q(1, hi))",
    ),
    (
        "constants",
        "2 * zsum(m, hi) * (1 + Q(1, lo ** 2))",
        "2 * zsum(m, hi) * (1 + Q(1, lo ** 3))",
    ),
    (
        "constants",
        "5 * x ** 3 - 8 * x * x + 5 * x - 1",
        "5 * x ** 3 - 7 * x * x + 5 * x - 1",
    ),
    (
        "constants",
        "Q(11 ** 22, 2 ** 13 * 3 ** 3 * 7 ** 7)",
        "Q(11 ** 22, 2 ** 14 * 3 ** 3 * 7 ** 7)",
    ),
    ("tensor", "w ** (lat.rk[x] - 1)", "w ** lat.rk[x]"),
    ("tensor", "z ** (lat.rk[x] - 1)", "z ** lat.rk[x]"),
    (
        "tensor",
        "v = [Q(0), t] + [t * t] * (m - 2)",
        "v = [Q(0), t] + [t] * (m - 2)",
    ),
    ("tensor", "return t * t * sum(v) - sum(u)", "return t * sum(v) - sum(u)"),
    (
        "tensor",
        "3 ** (d * ell) - (3 ** ell - 2) ** d",
        "3 ** (d * ell) - (3 ** ell - 3) ** d",
    ),
    (
        "tensor",
        "2 ** (ell * (d + 1)) - (2 ** ell - 1) ** (d + 1)",
        "2 ** (ell * (d + 1)) - (2 ** ell - 2) ** (d + 1)",
    ),
)


def run_mutations():
    data = Path(__file__).read_bytes()
    sep = b"# MUTANT_CATALOG"
    head, tail = data.split(sep, 1)
    killed = 0
    with tempfile.TemporaryDirectory() as td:
        p = Path(td).joinpath("mutant.py")
        for idx, (group, before, after) in enumerate(MUTANTS, 1):
            a, b = before.encode("ascii"), after.encode("ascii")
            req(head.count(a) == 1 and a != b, "anchor-" + str(idx))
            blob = head.replace(a, b, 1) + sep + tail
            ast.parse(blob, feature_version=(3, 9))
            p.write_bytes(blob)
            logs = []
            for opt in ([], ["-O"]):
                job = subprocess.run(
                    [sys.executable, "-B", "-S"] + opt + [str(p), "--focus", group],
                    stdout=subprocess.PIPE,
                    stderr=subprocess.PIPE,
                    check=False,
                    timeout=60,
                )
                req(
                    job.returncode == 27
                    and job.stdout.startswith(b"KILLED: FAIL ")
                    and not job.stderr,
                    "survivor-" + str(idx),
                )
                logs.append(job.stdout)
            req(logs[0] == logs[1], "mode-mismatch-" + str(idx))
            killed += 1
    print("Physical semantic source mutations:", str(killed) + "/" + str(len(MUTANTS)), "killed")


def check_self_gates():
    data = Path(__file__).read_bytes()
    req(all(b < 128 and b != 13 for b in data) and data.endswith(b"\n"), "ascii-lf")
    lines = data.decode("ascii").splitlines()
    req(bool(lines) and not lines[0].startswith("#!"), "no-shebang")
    req(all(len(line) <= 115 for line in lines), "line-width")
    tree = ast.parse(data, feature_version=(3, 9))
    for node in ast.walk(tree):
        req(not isinstance(node, (ast.Div, ast.Assert)), "no-div-or-assert")
        if isinstance(node, ast.Constant):
            req(not isinstance(node.value, float), "no-float-literal")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 3 and sys.argv[1] == "--focus":
        return run_focus(sys.argv[2])
    check_self_gates()
    if sys.argv[1:] == ["--mutate"]:
        run_all()
        run_mutations()
    elif not sys.argv[1:]:
        run_all()
        print("ALL_CHECKS_PASS")
    else:
        raise SystemExit("usage: python verify_kalai_binary_cut_21328.py [--mutate]")
    return 0


if __name__ == "__main__":
    sys.exit(main())
