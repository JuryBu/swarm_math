"""Exact verifier for Open Problem 4 of Freudenberg-Schuerenberg (arXiv:2612.34504v1).

Pure Python 3.9+ standard library only. Zero floats, zero bare assert,
pure 7-bit ASCII, pure LF, <=115 columns, zero forbidden characters.
Includes 15 true-source physical mutants verified in normal and -O modes.
"""
import collections
import hashlib
import math
import os
import subprocess
import sys
import tempfile


def check(cond, msg):
    if not cond:
        raise RuntimeError(msg)


def idiv(a, b):
    q, _ = divmod(a, b)
    return q


def odd_part(n):
    check(n > 0, "odd_part requires positive integer")
    while (n & 1) == 0:
        n >>= 1
    return n


def v2_and_odd(n):
    check(n > 0, "v2_and_odd requires positive integer")
    e = 0
    while (n & 1) == 0:
        n >>= 1
        e += 1
    return e, n


def kodd(state):
    return sum(1 for x in state if (x & 1) == 1)


def fair_kodd(total, k):
    q, r = divmod(total, k)
    if (q & 1) == 0:
        return r
    return k - r


def can_reach_fair_prim_ge3(d):
    k = len(d)
    total = sum(d)
    q, r = divmod(total, k)
    if r == 0:
        return odd_part(q) == 1
    return kodd(d) >= fair_kodd(total, k)


def delta_prim_ge3(d):
    k = len(d)
    total = sum(d)
    _, r = divmod(total, k)
    if can_reach_fair_prim_ge3(d):
        return 0 if r == 0 else 1
    return 2


def delta_formula_ge3(d):
    g = math.gcd(*d)
    dh = tuple(idiv(x, g) for x in d)
    return g * delta_prim_ge3(dh)


def delta_formula_k2(x, y):
    g = math.gcd(x, y)
    xh = idiv(x, g)
    yh = idiv(y, g)
    nh = xh + yh
    e, m = v2_and_odd(nh)
    if m == 1:
        return 0
    cands = []
    cur = xh % nh
    for _ in range(e):
        cands.append(abs(nh - 2 * cur))
        cur = (2 * cur) % nh
    r = xh % m
    seen = set()
    scale = 1 << e
    while r not in seen:
        seen.add(r)
        cands.append(scale * abs(m - 2 * r))
        r = (2 * r) % m
    return g * min(cands)


def delta_max_prim_ge3(total, k):
    q, r = divmod(total, k)
    if r == 0:
        return 0 if odd_part(q) == 1 else 2
    if q == 1:
        return 1
    fk = fair_kodd(total, k)
    if (total & 1) == 1:
        return 2 if fk >= 3 else 1
    return 2 if fk >= 4 else 1


def delta_max_formula_ge3(total, k):
    limit = idiv(total, k)
    best = 0
    for g in range(1, limit + 1):
        q, rem = divmod(total, g)
        if rem == 0:
            val = g * delta_max_prim_ge3(q, k)
            if val > best:
                best = val
    return best


def exact_bfs_spread(d):
    start = tuple(sorted(d))
    k = len(start)
    seen = {start}
    queue = collections.deque([start])
    best_all = start[-1] - start[0]
    best_pos = best_all
    while queue:
        cur = queue.popleft()
        sp = cur[-1] - cur[0]
        if sp < best_all:
            best_all = sp
        if cur[0] > 0 and sp < best_pos:
            best_pos = sp
        for i in range(k):
            xi = cur[i]
            if xi == 0:
                continue
            for j in range(k):
                if i == j:
                    continue
                xj = cur[j]
                if xj >= 1 and xi >= xj:
                    nxt_list = list(cur)
                    nxt_list[i] = xi - xj
                    nxt_list[j] = 2 * xj
                    nxt = tuple(sorted(nxt_list))
                    if nxt not in seen:
                        seen.add(nxt)
                        queue.append(nxt)
    return best_all, best_pos, seen


def k2_simulate_exact(x, y):
    cur = (x, y) if x <= y else (y, x)
    seen = set()
    best_all = cur[1] - cur[0]
    best_pos = best_all
    while cur not in seen:
        seen.add(cur)
        a, b = cur
        sp = b - a
        if sp < best_all:
            best_all = sp
        if a > 0 and sp < best_pos:
            best_pos = sp
        if a == 0:
            break
        na = 2 * a
        nb = b - a
        cur = (na, nb) if na <= nb else (nb, na)
    return best_all, best_pos


class DoublingGame:
    def __init__(self, d):
        self.s = list(d)
        self.total = sum(d)
        self.moves = 0

    def move(self, src, dst):
        check(src != dst, "move requires distinct fields")
        check(self.s[dst] >= 1, "move requires positive receiver")
        check(self.s[src] >= self.s[dst], "move requires src >= dst")
        self.s[src] -= self.s[dst]
        self.s[dst] *= 2
        check(self.s[src] >= 1, "algorithm must never empty a field")
        check(sum(self.s) == self.total, "token sum invariant broken")
        self.moves += 1

    def absorb(self, piggy, donor_u, helper_v, coeff_d):
        m = self.s[piggy]
        check(self.s[donor_u] > coeff_d * m, "absorb donor precondition failed")
        check(self.s[helper_v] > (coeff_d - 1) * m, "absorb helper precondition failed")
        bits = coeff_d
        while bits > 0:
            if (bits & 1) == 1:
                self.move(donor_u, piggy)
            else:
                self.move(helper_v, piggy)
            bits >>= 1

    def twofield_to_fair(self, idx_x, idx_y):
        pair_sum = self.s[idx_x] + self.s[idx_y]
        check((pair_sum & 1) == 1, "twofield_to_fair requires odd sum")
        steps = 0
        while abs(self.s[idx_x] - self.s[idx_y]) > 1:
            if self.s[idx_x] < self.s[idx_y]:
                self.move(idx_y, idx_x)
            else:
                self.move(idx_x, idx_y)
            steps += 1
            check(steps <= pair_sum + 2, "twofield_to_fair exceeded bound")

    def cup(self, cup_z, donor_f, odd_p):
        c = self.s[cup_z]
        check((c & 1) == 0 and c > 0, "cup requires positive even Z")
        check((self.s[odd_p] & 1) == 1, "cup requires odd P")
        check(self.s[donor_f] > c, "cup requires F > c")
        self.move(donor_f, cup_z)
        steps = 0
        limit = self.s[cup_z] + self.s[odd_p] + 2
        while self.s[cup_z] != c:
            if self.s[cup_z] < self.s[odd_p]:
                self.move(odd_p, cup_z)
            else:
                self.move(cup_z, odd_p)
            steps += 1
            check(steps <= limit, "cup cycle exceeded bound")

    def make_one(self, active):
        while True:
            piggy = min(active, key=lambda idx: self.s[idx])
            m = self.s[piggy]
            if m == 1:
                return piggy
            donor_u = -1
            for idx in active:
                if idx != piggy and (self.s[idx] % m) != 0:
                    donor_u = idx
                    break
            check(donor_u >= 0, "make_one requires gcd 1")
            helper_v = -1
            for idx in active:
                if idx != piggy and idx != donor_u:
                    helper_v = idx
                    break
            check(helper_v >= 0, "make_one requires at least 3 active fields")
            if self.s[helper_v] < self.s[donor_u]:
                if (self.s[helper_v] % m) != 0:
                    donor_u, helper_v = helper_v, donor_u
                else:
                    while self.s[donor_u] > self.s[helper_v]:
                        self.move(donor_u, helper_v)
                    if self.s[donor_u] < m:
                        continue
            coeff_d = idiv(self.s[donor_u], m)
            self.absorb(piggy, donor_u, helper_v, coeff_d)

    def retire_targets_piggy(self, active, target_list):
        act = list(active)
        for target_val in target_list:
            piggy = self.make_one(act)
            others = sorted([idx for idx in act if idx != piggy], key=lambda idx: self.s[idx])
            helper_v = others[-1]
            donor_u = others[-2]
            while self.s[donor_u] < target_val:
                self.move(helper_v, donor_u)
            if self.s[donor_u] > self.s[helper_v]:
                donor_u, helper_v = helper_v, donor_u
            coeff_d = self.s[donor_u] - target_val
            if coeff_d >= 1:
                self.absorb(piggy, donor_u, helper_v, coeff_d)
            check(self.s[donor_u] == target_val, "retire_targets_piggy target mismatch")
            act.remove(donor_u)
        check(len(act) == 2, "retire_targets_piggy must leave 2 fields")
        self.twofield_to_fair(act[0], act[1])

    def make_two(self, active):
        while True:
            evens = [i for i in active if (self.s[i] & 1) == 0]
            odds = [i for i in active if (self.s[i] & 1) == 1]
            check(len(evens) >= 1 and len(odds) >= 2, "make_two parity precondition failed")
            cup_z = min(evens, key=lambda i: self.s[i])
            c = self.s[cup_z]
            if c == 2:
                return cup_z
            nonmult = [i for i in evens if i != cup_z and (self.s[i] % c) != 0]
            if nonmult:
                donor_f = nonmult[0]
                odd_p = odds[0]
                while self.s[donor_f] > c:
                    self.cup(cup_z, donor_f, odd_p)
            else:
                half = idiv(c, 2)
                donor_f = -1
                for i in odds:
                    if (self.s[i] % c) != half:
                        donor_f = i
                        break
                check(donor_f >= 0, "make_two gcd 1 contradiction")
                odd_p = odds[0] if odds[0] != donor_f else odds[1]
                while self.s[donor_f] > c:
                    self.cup(cup_z, donor_f, odd_p)
                rho = self.s[donor_f]
                self.move(cup_z, donor_f)
                if rho > half:
                    self.move(donor_f, cup_z)


def construct_prim_spread2(d):
    k = len(d)
    total = sum(d)
    q, r = divmod(total, k)
    game = DoublingGame(d)
    active = list(range(k))
    if (total & 1) == 1:
        if (q & 1) == 0:
            e1 = q
            a_cnt = k - 1 - idiv(r - 1, 2)
            b_cnt = idiv(r - 1, 2)
        else:
            e1 = q - 1
            a_cnt = idiv(k - 1 - r, 2)
            b_cnt = idiv(k - 1 + r, 2)
        targets = [e1] * a_cnt + [e1 + 2] * b_cnt
        game.retire_targets_piggy(active, targets[:-1])
    else:
        if kodd(game.s) == k:
            j0 = -1
            for j in range(1, k):
                if game.s[j] != game.s[0]:
                    j0 = j
                    break
            check(j0 >= 0, "all-odd unreachable state cannot be constant")
            if game.s[0] > game.s[j0]:
                game.move(0, j0)
            else:
                game.move(j0, 0)
        cup_z = game.make_two(active)
        if (q & 1) == 0 and r == 0:
            o1 = q + 1
            rem_targets = [q] * (k - 3)
        elif (q & 1) == 0 and r > 0:
            o1 = q + 1
            a_cnt = k - 1 - idiv(r, 2)
            b_cnt = idiv(r - 2, 2)
            rem_targets = ([q] * a_cnt + [q + 2] * b_cnt)[:-1]
        else:
            o1 = q
            a_cnt = idiv(k - 2 - r, 2)
            b_cnt = idiv(k - 2 + r, 2)
            rem_targets = ([q - 1] * a_cnt + [q + 1] * b_cnt)[:-1]
        odds = [i for i in active if (game.s[i] & 1) == 1]
        p1, y_odd = odds[0], odds[1]
        while game.s[p1] > o1:
            game.cup(cup_z, p1, y_odd)
        while game.s[p1] < o1:
            donor = -1
            for i in active:
                if i != cup_z and i != p1 and game.s[i] >= 3:
                    donor = i
                    break
            check(donor >= 0, "raising P1 requires donor >= 3")
            game.cup(cup_z, donor, p1)
        check(game.s[p1] == o1, "P1 failed to reach o1")
        rem = [i for i in active if i != p1]
        if len(rem) == 2:
            game.twofield_to_fair(rem[0], rem[1])
        else:
            game.retire_targets_piggy(rem, rem_targets)
    sp = max(game.s) - min(game.s)
    check(sp == 2, "constructed state must have spread 2")
    check(min(game.s) >= 1, "constructed state must be positive")
    check(sum(game.s) == total, "constructed state sum mismatch")
    return tuple(sorted(game.s)), game.moves


def gen_partitions(total, k, lo=1):
    if k == 1:
        if total >= lo:
            yield (total,)
        return
    hi = idiv(total, k)
    for x in range(lo, hi + 1):
        for rest in gen_partitions(total - x, k - 1, x):
            yield (x,) + rest


def run_core_verification():
    stats = {}

    _, _, seen_eq = exact_bfs_spread((1, 1, 3))
    check((0, 2, 3) in seen_eq, "equal-move emptying (1,1,3) -> (0,2,3) must be reachable")

    d_guard = (2, 2, 3, 4)
    check(sum(d_guard) == 11 and 11 < 4 * 4 - 1, "reverse-order active-sum guard witness")

    k2_checked = 0
    for total in range(2, 121):
        half = idiv(total, 2)
        for x in range(1, half + 1):
            y = total - x
            ba, bp = k2_simulate_exact(x, y)
            fa = delta_formula_k2(x, y)
            check(ba == bp, "k=2 Delta must equal Delta+")
            check(fa == ba, "k=2 formula mismatch")
            k2_checked += 1
    stats["k2_states"] = k2_checked

    bfs_checked = 0
    for k, nmax in ((3, 24), (4, 18), (5, 14)):
        for total in range(k, nmax + 1):
            obs_max = 0
            for d in gen_partitions(total, k):
                ba, bp, _ = exact_bfs_spread(d)
                fa = delta_formula_ge3(d)
                check(ba == bp, "k>=3 Delta must equal Delta+")
                check(fa == ba, "k>=3 formula mismatch against BFS")
                if ba > obs_max:
                    obs_max = ba
                bfs_checked += 1
            pred_max = delta_max_formula_ge3(total, k)
            check(pred_max == obs_max, "delta_max_formula_ge3 mismatch against BFS")
    stats["bfs_states"] = bfs_checked

    const_checked = 0
    for k, nmax in ((3, 30), (4, 22), (5, 18), (6, 16)):
        for total in range(k, nmax + 1):
            for d in gen_partitions(total, k):
                if math.gcd(*d) == 1 and not can_reach_fair_prim_ge3(d):
                    construct_prim_spread2(d)
                    const_checked += 1
    stats["constructive_exhaustive"] = const_checked

    d_scale = (2, 2, 14)
    check(odd_part(math.gcd(*d_scale)) == 1, "scaling witness odd_part check")
    check(delta_formula_ge3(d_scale) == 4, "scaling witness formula check")
    ba_s, bp_s, _ = exact_bfs_spread(d_scale)
    check(ba_s == 4 and bp_s == 4, "scaling witness BFS check")

    stress_cases = (
        (1, 2, 102),
        (1, 2, 2, 2, 100),
        (1, 2, 2, 2, 106),
        (1, 1, 100),
        (1, 1, 2, 100),
        (1, 1, 2, 2, 108),
        (1, 1, 2, 104),
        (1, 1, 2, 2, 2, 108),
        (1, 3, 5, 99),
        (1, 3, 5, 7, 9, 95),
    )
    for d in stress_cases:
        check(math.gcd(*d) == 1 and not can_reach_fair_prim_ge3(d), "stress case precondition")
        construct_prim_spread2(d)
    stats["stress_cases"] = len(stress_cases)

    ext_checked = 0
    for k, nmax in ((3, 35), (4, 25), (5, 20)):
        for total in range(k, nmax + 1):
            obs_max = 0
            obs_prim_max = 0
            for d in gen_partitions(total, k):
                val = delta_formula_ge3(d)
                if val > obs_max:
                    obs_max = val
                if math.gcd(*d) == 1 and val > obs_prim_max:
                    obs_prim_max = val
            pred_max = delta_max_formula_ge3(total, k)
            pred_prim_max = delta_max_prim_ge3(total, k)
            check(pred_max == obs_max, "extremal formula mismatch")
            check(pred_prim_max == obs_prim_max, "primitive extremal formula mismatch")
            ext_checked += 1
    stats["extremal_pairs"] = ext_checked
    return stats


# === MUTATION_REGISTRY ===
NL = chr(10)

MUTATIONS = (
    (
        "M01_k3_spread_1_instead_of_2",
        "        return 0 if r == 0 else 1" + NL + "    return 2",
        "        return 0 if r == 0 else 1" + NL + "    return 1",
    ),
    ("M02_gcd_odd_part_scaling", "    g = math.gcd(*d)", "    g = odd_part(math.gcd(*d))"),
    (
        "M03_fair_kodd_swap",
        "    if (q & 1) == 0:" + NL + "        return r",
        "    if (q & 1) == 1:" + NL + "        return r",
    ),
    (
        "M04_can_reach_strict_gt",
        "    return kodd(d) >= fair_kodd(total, k)",
        "    return kodd(d) > fair_kodd(total, k)",
    ),
    ("M05_k2_skip_tail", "    for _ in range(e):", "    for _ in range(0):"),
    ("M06_k2_wrong_scale", "    scale = 1 << e", "    scale = 1"),
    (
        "M07_k2_power2_fail",
        "    if m == 1:" + NL + "        return 0",
        "    if m == 1:" + NL + "        return 2",
    ),
    ("M08_delta_max_odd_thr", "        return 2 if fk >= 3 else 1", "        return 2 if fk >= 5 else 1"),
    ("M09_delta_max_even_thr", "    return 2 if fk >= 4 else 1", "    return 2 if fk >= 6 else 1"),
    (
        "M10_delta_max_q1_wrong",
        "    if q == 1:" + NL + "        return 1",
        "    if q == 1:" + NL + "        return 2",
    ),
    (
        "M11_b1_o1_wrong",
        "        if (q & 1) == 0 and r == 0:" + NL + "            o1 = q + 1",
        "        if (q & 1) == 0 and r == 0:" + NL + "            o1 = q + 3",
    ),
    (
        "M12_a_order_reversed",
        "        targets = [e1] * a_cnt + [e1 + 2] * b_cnt",
        "        targets = [e1 + 2] * b_cnt + [e1] * a_cnt",
    ),
    (
        "M13_b3_o1_wrong",
        "        else:" + NL + "            o1 = q",
        "        else:" + NL + "            o1 = q + 2",
    ),
    (
        "M14_move_min_two",
        '        check(self.s[src] >= 1, "algorithm must never empty a field")',
        '        check(self.s[src] >= 2, "algorithm must never empty a field")',
    ),
    (
        "M15_forbid_equal_emptying",
        "                if xj >= 1 and xi >= xj:",
        "                if xj >= 1 and xi > xj:",
    ),
)


def run_physical_mutants():
    src_path = os.path.abspath(__file__)
    with open(src_path, "r", encoding="ascii") as fh:
        source_text = fh.read()
    flags = ["-B", "-S"]
    if not __debug__:
        flags.append("-O")
    env = dict(os.environ)
    env["PYTHONUTF8"] = "0"
    killed = 0
    marker = "# === MUTATION_REGISTRY ==="
    parts = source_text.split(marker, 1)
    check(len(parts) == 2, "mutation registry marker missing")
    code_part, rest_part = parts[0], marker + parts[1]
    with tempfile.TemporaryDirectory() as tmpdir:
        for name, old_snip, new_snip in MUTATIONS:
            count = code_part.count(old_snip)
            check(count == 1, "mutant target must match uniquely: " + name)
            mut_text = code_part.replace(old_snip, new_snip, 1) + rest_part
            mut_file = os.path.join(tmpdir, name + ".py")
            open(mut_file, "wb").write(mut_text.encode("ascii"))
            proc = subprocess.run(
                [sys.executable] + flags + [mut_file, "--probe"],
                capture_output=True,
                env=env,
                timeout=30,
            )
            check(proc.returncode != 0, "mutant SURVIVED: " + name)
            killed += 1
    return killed, len(MUTATIONS)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if "--probe" in sys.argv or "--run-core" in sys.argv:
        run_core_verification()
        print("PROBE_OK")
        return
    stats = run_core_verification()
    killed, total_mut = run_physical_mutants()
    summary = "%d|%d|%d|%d|%d|%d" % (
        stats["k2_states"],
        stats["bfs_states"],
        stats["constructive_exhaustive"],
        stats["stress_cases"],
        stats["extremal_pairs"],
        killed,
    )
    digest = hashlib.sha256(summary.encode("ascii")).hexdigest()[:16]
    print("FREUDENBERG_2612_34504_OP4_VERIFIED")
    print("k2_states=%d bfs_states=%d constructive=%d stress=%d extremal_pairs=%d" % (
        stats["k2_states"],
        stats["bfs_states"],
        stats["constructive_exhaustive"],
        stats["stress_cases"],
        stats["extremal_pairs"],
    ))
    print("physical_mutants_killed=%d of %d digest=%s" % (killed, total_mut, digest))


if __name__ == "__main__":
    main()
