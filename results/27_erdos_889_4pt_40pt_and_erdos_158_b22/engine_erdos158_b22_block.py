#!/usr/bin/env python3
"""Finite B2[2] explorer. All objectives and certificates are integral."""
import argparse
from array import array
from collections import Counter
from concurrent.futures import ThreadPoolExecutor
import json
from math import isqrt
import sys


def certify(values):
    vals = sorted(values)
    if len(vals) != len(set(vals)) or any(x < 1 for x in vals):
        raise ValueError("expected distinct positive integers")
    sums = Counter()
    for i, a in enumerate(vals):
        for j in range(i + 1):
            sums[a + vals[j]] += 1
    hist = Counter(sums.values())
    if max(hist, default=0) > 2:
        raise ValueError("third unordered pair at sum %d" % next(s for s in sums if sums[s] > 2))
    return [hist[1], hist[2]]


def density(values, start, end):
    """Minimum A(x)^2/x for integers start..end, attained at end or immediately before a mark."""
    vals = sorted(values)
    events = [(n - 1, i) for i, n in enumerate(vals) if start <= n - 1 <= end]
    events.append((end, sum(n <= end for n in vals)))
    x, a = events[0]
    for y, b in events[1:]:
        if b * b * x < a * a * y:
            x, a = y, b
    return [a * a, x]


def fill_order(order, seed, mode):
    # Same deterministic Fisher-Yates permutation in the Python and nogil paths.
    # This small-state PRNG is for reproducible trial diversification only.
    n = len(order)
    for i in range(n):
        order[i] = i + 1
    if mode == 0:
        return
    state = seed % 2147483646 + 1
    lo = 0
    while lo < n:
        hi = n if mode == 1 else min(n, 2 * lo + 1)
        for j in range(hi - 1, lo, -1):
            state = 48271 * state % 2147483647
            k = lo + state % (j - lo + 1)
            order[j], order[k] = order[k], order[j]
        lo = hi


def order_for(limit, seed, flavor):
    order = array("i", [0]) * limit
    fill_order(order, seed, {"greedy": 0, "shuffle": 1, "block": 2}[flavor])
    return order


def bit_greedy(order):
    # Each candidate appears once. The diagonal 2*v is a distinct new slot.
    mask = seen = full = 0
    vals = []
    for v in order:
        delta = (mask << v) | (1 << (2 * v))
        if delta & full:
            continue
        full |= seen & delta
        seen |= delta
        mask |= 1 << v
        vals.append(v)
    return vals


def array_kernel(order, marks, counts):
    # Reset ALL caller-owned state, safe on pooled/warm buffers.
    counts[:] = 0
    marks[:] = 0
    size = 0
    for v in order:
        if counts[v + v] >= 2:
            continue
        good = True
        for i in range(size):
            if counts[v + marks[i]] >= 2:
                good = False
                break
        if good:
            for i in range(size):
                counts[v + marks[i]] += 1
            counts[v + v] += 1
            marks[size] = v
            size += 1
    return size


def load_kernel():
    try:
        import numpy as np
        from numba import njit
        from numba.core.errors import NumbaError
    except (ImportError, AttributeError, OSError) as err:
        return None, type(err).__name__
    try:
        fn = njit(nogil=True, cache=False)(array_kernel)
        permutation = njit(nogil=True, cache=False)(fill_order)
        order = np.array([1, 2, 3, 4, 5], dtype=np.int32)
        permutation(order, 158, 2)
        if order.tolist() != list(order_for(5, 158, "block")):
            raise RuntimeError("JIT permutation disagrees")
        marks = np.full(len(order), 19, dtype=np.int32)
        slots = np.full(11, 2, dtype=np.uint8)
        k = fn(order, marks, slots)
        if marks[:k].tolist() != bit_greedy(order.tolist()):
            raise RuntimeError("JIT self-check disagrees")
    except (NumbaError, OSError, ImportError) as err:
        return None, type(err).__name__
    return (np, fn, permutation), ""


def jit_greedy(limit, seed, flavor, jit):
    np, fn, permutation = jit
    order = np.empty(limit, dtype=np.int32)
    permutation(order, seed % 2147483646, {"greedy": 0, "shuffle": 1, "block": 2}[flavor])
    marks = np.empty(limit, dtype=np.int32)
    slots = np.empty(2 * limit + 1, dtype=np.uint8)
    k = fn(order, marks, slots)
    return marks[:k].tolist()


def optimum(n, start, floor_num, floor_den):
    """Monotone Boolean branch search: exact cardinality with ALL prefix floor constraints.
    Slots already twice occupied propagate conflicts; incumbent capacity prunes branches."""
    best = None
    nodes = 0

    def dfs(pos, mask, seen, full, held):
        nonlocal best, nodes
        nodes += 1
        if pos > start and held * held * floor_den < (pos - 1) * floor_num:
            return
        if best is not None and held + n - pos + 1 <= best[0]:
            return
        if pos > n:
            best = (held, mask)
            return
        delta = (mask << pos) | (1 << (2 * pos))
        if not (delta & full):
            dfs(pos + 1, mask | (1 << pos), seen | delta, full | (seen & delta), held + 1)
        dfs(pos + 1, mask, seen, full, held)

    dfs(1, 0, 0, 0, 0)
    vals = None if best is None else [x for x in range(1, n + 1) if (best[1] >> x) & 1]
    return vals, nodes


def prime(p):
    return p >= 2 and all(p % d for d in range(2, isqrt(p) + 1))


def grid(q):
    if not prime(q):
        raise ValueError("q must be prime")
    r = q * q
    p = max(3, r)
    while not prime(p):
        p += 1
    s = [2 * p * i + i * i % p for i in range(r)]
    m = 2 * max(s) + 1
    classes = [[] for _ in range(q)]
    for i, a in enumerate(s):
        x, y = divmod(i, q)
        for j, b in enumerate(s):
            slope, cut = divmod(j, q)
            classes[(y - slope * x - cut) % q].append(1 + a + m * b)
    return classes


def collect(vals, limit, start):
    vals = sorted(vals)
    return {"marks": vals, "size": len(vals), "sum_hist_1_2": certify(vals),
            "min_squared_ratio": density(vals, start, limit), "interval": [start, limit]}


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--mode", choices=("greedy", "shuffle", "block", "exact", "grid"), default="block")
    ap.add_argument("--backend", choices=("python", "auto", "numba"), default="auto")
    ap.add_argument("--numba", dest="backend", action="store_const", const="numba", help="alias for --backend numba")
    ap.add_argument("--limit", type=int)
    ap.add_argument("--seed", type=int, default=158)
    ap.add_argument("--trials", type=int, default=1)
    ap.add_argument("--jobs", type=int, default=1)
    ap.add_argument("--memory-mib", type=int, default=512, help="working-set budget heuristic, excludes interpreter/JIT baseline")
    ap.add_argument("--start", type=int, default=1)
    ap.add_argument("--floor-num", type=int, default=0, help="exact: require A(x)^2/x >= num/den")
    ap.add_argument("--floor-den", type=int, default=1)
    ap.add_argument("--q", type=int, default=2)
    ap.add_argument("--smoke", action="store_true")
    args = ap.parse_args()
    if args.smoke:
        vals = bit_greedy(order_for(64, 158, "block"))
        backend = "python"
        if args.backend == "numba":
            jit, note = load_kernel()
            if jit is None:
                ap.error("explicit Numba backend unavailable: " + note)
            if jit_greedy(64, 158, "block", jit) != vals:
                raise RuntimeError("smoke backend divergence")
            backend = "numba"
        proof = collect(vals, 64, 8)
        opt, nodes = optimum(12, 1, 0, 1)
        classes = grid(2)
        if certify(opt) == [0, 0] or any(certify(cl)[1] for cl in classes):
            raise RuntimeError("bad reference")
        out = {"mode": "smoke-" + backend, "block": proof, "exact_12": len(opt), "nodes": nodes,
               "grid_hist": certify(sum(classes, []))}
    elif args.mode == "grid":
        if not 2 <= args.q <= 7 or not prime(args.q):
            ap.error("grid reference certifier supports prime q in [2,7]")
        classes = grid(args.q)
        if any(certify(cl)[1] for cl in classes):
            raise RuntimeError("invalid coloring")
        vals = sum(classes, [])
        out = collect(vals, max(vals), 1)
        out.update(mode="grid", colors=len(classes))
    else:
        lim = args.limit if args.limit is not None else (22 if args.mode == "exact" else 4096)
        if not 1 <= args.start <= lim <= 2000000:
            ap.error("require 1 <= start <= limit <= 2000000")
        if args.mode == "exact":
            if lim > 30 or args.floor_num < 0 or args.floor_den < 1:
                ap.error("exact requires limit <= 30 and a nonnegative rational floor")
            vals, nodes = optimum(lim, args.start, args.floor_num, args.floor_den)
            out = {"mode": "exact", "feasible": vals is not None, "nodes": nodes}
            if vals is not None:
                out.update(collect(vals, lim, args.start))
        else:
            if args.trials < 1 or args.jobs < 1 or args.memory_mib < 1:
                ap.error("jobs, memory and trials must be positive")
            jit, note = (None, "") if args.backend == "python" else load_kernel()
            if args.backend == "numba" and jit is None:
                ap.error("explicit Numba backend unavailable: " + note)
            # Certificate histogram runs only for the best trial, AFTER the working buffers are gone.
            # Packed buffers/order ~10*n per JIT worker; use a conservative 32*n plus a 2 MiB reserve.
            per = 32 * lim + (2 << 20)
            usable = (args.memory_mib << 20) // per
            if usable < 1:
                ap.error("working budget too small for one trial")
            jobs = min(args.jobs, usable, args.trials) if jit else 1

            def run(seed):
                vals = sorted(jit_greedy(lim, seed, args.mode, jit) if jit else bit_greedy(order_for(lim, seed, args.mode)))
                return vals, density(vals, args.start, lim), seed

            best = None
            with ThreadPoolExecutor(max_workers=jobs) as pool:
                # Bounded batches: no all-trials future/result retention.
                for lo in range(0, args.trials, jobs):
                    seeds = range(args.seed + lo, args.seed + min(lo + jobs, args.trials))
                    for rec in pool.map(run, seeds):
                        vals, rat, seed = rec
                        if best is None:
                            best = rec
                            continue
                        lhs = rat[0] * best[1][1]
                        rhs = best[1][0] * rat[1]
                        if lhs > rhs or (lhs == rhs and len(vals) > len(best[0])):
                            best = rec
            # Dense certificate uses O(limit) bytes; no giant Python dict at large limits.
            vals, rat, seed = best
            cp = bytearray(2 * lim + 1)
            for i, a in enumerate(vals):
                for j in range(i + 1):
                    slot = a + vals[j]
                    if cp[slot] >= 2:
                        raise RuntimeError("third representation in winner")
                    cp[slot] += 1
            out = {"mode": args.mode, "backend": "numba" if jit else "python", "fallback": note, "jobs": jobs,
                   "seed": seed, "trials": args.trials, "marks": vals, "size": len(vals), "min_squared_ratio": rat,
                   "sum_hist_1_2": [cp.count(1), cp.count(2)], "interval": [args.start, lim]}
    print(json.dumps(out, sort_keys=True, separators=(",", ":")))


if __name__ == "__main__":
    main()
