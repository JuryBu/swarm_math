"""Exact binary matrix and weighted-digraph checks; standard library, Python 3.9+."""
from __future__ import annotations
import ast
import itertools
import os
import pathlib
import random
import subprocess
import sys
import tempfile
from collections import Counter
from functools import lru_cache


class CheckError(Exception):
    pass


def need(test, label):
    if not test:
        raise CheckError(label)


def pc(x):
    return bin(x).count("1")


def unit(i, j, n):
    return 1 << (n * i + j)


def ident(n):
    return sum(unit(i, i, n) for i in range(n))


def tr(a, n):
    return pc(a & ident(n)) % 2


def mul(a, b, n):
    mask = (1 << n) - 1
    prod = 0
    for i in range(n):
        row = (a >> (n * i)) & mask
        v = 0
        while row:
            bit = row & -row
            j = bit.bit_length() - 1
            v ^= (b >> (n * j)) & mask
            row ^= bit
        prod |= v << (n * i)
    return prod


def br(a, b, n):
    return mul(a, b, n) ^ mul(b, a, n)


def omega(a, b, c, n):
    return tr(mul(a, br(b, c, n), n), n)


def cub(a, n):
    return tr(mul(mul(a, a, n), a, n), n) ^ tr(a, n)


def split_power(a, n):
    b = mul(a, a ^ ident(n), n)
    for unused in range((n - 1).bit_length()):
        b = mul(b, b, n)
    return b == 0


def pmul(a, b):
    out = 0
    while b:
        if b & 1:
            out ^= a
        b >>= 1
        a <<= 1
    return out


def split_polys(n):
    ans = set()
    for j in range(n + 1):
        p = 1 << (n - j)
        for unused in range(j):
            p = pmul(p, 3)
        ans.add(p)
    return ans


@lru_cache(None)
def det_terms(n):
    terms = []
    for k in range(n + 1):
        for ix in itertools.combinations(range(n), k):
            for js in itertools.permutations(ix):
                mask = sum(unit(i, j, n) for i, j in zip(ix, js))
                terms.append((mask, 1 << (n - k)))
    return tuple(terms)


def charpoly(a, n):
    p = 0
    for mask, coeff in det_terms(n):
        if (a & mask) == mask:
            p ^= coeff
    return p


def span(rows):
    vals = [0]
    for r in rows:
        vals.extend([x ^ r for x in vals])
    return vals


def rref(m, k):
    for piv in itertools.combinations(range(m), k):
        slots = [(i, j) for i, p in enumerate(piv) for j in range(p + 1, m) if j not in piv]
        rows = [1 << p for p in piv]
        yield tuple(rows)
        for h in range(1, 1 << len(slots)):
            i, j = slots[(h & -h).bit_length() - 1]
            rows[i] ^= 1 << j
            yield tuple(rows)


def mv(a, x, n):
    return sum((pc((a >> (n * i)) & x) % 2) << i for i in range(n))


def transp(a, n):
    return sum(unit(j, i, n) for i in range(n) for j in range(n) if a & unit(i, j, n))


def lines(rows, n):
    return sum(all(mv(a, x, n) in (0, x) for a in rows) for x in range(1, 1 << n))


def classes(n):
    m = n * n - 1
    src = [split_power(x, n) for x in range(1 << m)]
    cnt = 0
    hist = Counter()
    for b in rref(m, n * (n + 1) // 2 - 1):
        cnt += 1
        if all(src[r] for r in b) and all(src[x] for x in span(b)):
            hist[lines(b, n), lines([transp(r, n) for r in b], n)] += 1
    return cnt, dict(hist)


def weight(i, j):
    return (1 << i) - (1 << j)


def parts(n):
    pairs = list(itertools.combinations(range(n), 2))
    arcs = {}
    for k, (i, j) in enumerate(pairs):
        arcs[i, j] = 1 << (2 * k)
        arcs[j, i] = 2 << (2 * k)
    bad = []
    for i, j, k in itertools.combinations(range(n), 3):
        bad.append(arcs[i, j] | arcs[j, k] | arcs[k, i])
        bad.append(arcs[j, i] | arcs[k, j] | arcs[i, k])
    joint = [(arcs[i, j] | arcs[j, i], i, j) for i, j in pairs]
    return bad, joint


def components(g, joint, n):
    blocks = [1 << i for i in range(n)]
    for mask, i, j in joint:
        if (g & mask) == mask:
            hit = (1 << i) | (1 << j)
            rem = [s for s in blocks if not (s & hit)]
            merged = sum(s for s in blocks if s & hit)
            blocks = rem + [merged]
    return blocks


def digraphs(n):
    bad, joint = parts(n)
    total = best = ties = 0
    for g in range(1 << (2 * len(joint))):
        if any((g & b) == b for b in bad):
            continue
        total += 1
        blocks = components(g, joint, n)
        score = pc(g) + len(blocks)
        bound = n * (n + 1) // 2
        for s in blocks:
            k = pc(s)
            bound -= k - 1 - k // 2
        need(score <= bound, "component inequality")
        if score > best:
            best, ties = score, 0
        if score == best:
            ties += 1
    return total, best, ties


def slowmul(a, b, n):
    out = 0
    for i, j, k in itertools.product(range(n), repeat=3):
        if a & unit(i, k, n) and b & unit(k, j, n):
            out ^= unit(i, j, n)
    return out


def smoke():
    need(unit(1, 0, 3) == 8 and ident(3) == 273, "unit/diagonal")
    need([tr(x, 2) for x in range(16)] == [0, 1, 0, 1, 0, 1, 0, 1, 1, 0, 1, 0, 1, 0, 1, 0], "trace")
    for a, b in itertools.product(range(16), repeat=2):
        need(mul(a, b, 2) == slowmul(a, b, 2), "product")
        need(br(a, b, 2) == slowmul(a, b, 2) ^ slowmul(b, a, 2), "bracket")
    need(pmul(7, 3) == 9 and split_polys(3) == {8, 12, 10, 15}, "binary polynomial")
    need(len(det_terms(3)) == 16, "principal minors")
    for x in range(16):
        a, b, c, d = [(x >> k) & 1 for k in range(4)]
        p = 4 | ((a ^ d) << 1) | ((a & d) ^ (b & c))
        need(charpoly(x, 2) == p and split_power(x, 2) == (p != 7), "degree two")
        need(cub(x, 2) == (p == 7), "trace-cube defect")
        need(transp(x, 2) == a + 2 * c + 4 * b + 8 * d, "transpose")
        need(mv(x, 2, 2) == b + 2 * d, "action")
    need(split_power(unit(0, 1, 3) | unit(1, 2, 3), 3), "nilpotency index three")
    need(omega(2, 4, 1, 2) == 1 and omega(2, 4, 9, 2) == 0, "three form")
    need(span([3, 6]) == [0, 3, 6, 5], "span")
    reps = list(rref(4, 2))
    spaces = {tuple(sorted(span(b))) for b in reps}
    need(len(spaces) == len(reps) == 35, "Grassmannian")
    need(lines([2, 4], 2) == 0 and lines([2], 2) == 1, "invariant lines")
    need(classes(2) == (7, {(1, 1): 3, (0, 0): 1}), "extremal order two")
    need([weight(1, 0), weight(0, 1), weight(3, 2)] == [1, -1, 4], "weights")
    bad, joint = parts(3)
    need(sorted(bad) == [25, 38] and [m for m, i, j in joint] == [3, 12, 48], "cycles")
    need(sorted(components(15, joint, 3)) == [7], "merged components")
    need(sorted(components(32, joint, 3)) == [1, 2, 4], "single edges")
    need(digraphs(2) == (4, 3, 3) and digraphs(3) == (49, 6, 12), "weighted digraphs")
    # Explicit witness checks: W4 = 0xC832 (non-split cub=0), L_aff (n=3 affine slice), K_{2,2}
    w4 = 0xC832
    need(cub(w4, 4) == 0 and not split_power(w4, 4), "W4 non-split cub-zero witness")
    l_aff = [unit(0, 1, 3), unit(0, 2, 3), unit(1, 2, 3), unit(0, 0, 3) ^ unit(1, 1, 3), unit(2, 2, 3)]
    need(all(split_power(x ^ unit(1, 0, 3), 3) for x in span(l_aff)), "L_aff affine split slice")
    bad4, joint4 = parts(4)
    k22 = 0
    for idx, (m, i, j) in enumerate(joint4):
        if (i < 2) != (j < 2):
            k22 |= 3 << (2 * idx)
    need(any((k22 & b) == b for b in bad4) is False, "K_{2,2} triangle-free check")
    need(len(components(k22, joint4, 4)) == 1 and pc(k22) == 8, "K_{2,2} double-edge structure")
    need(graded_checks() == 10, "graded smoke check")


def initial(rows, n):
    coords = sorted(range(n * n), key=lambda k: (weight(k // n, k % n), k))
    masks = {}
    for k in coords:
        h = weight(k // n, k % n)
        masks[h] = masks.get(h, 0) | (1 << k)
    pivot = {}
    for v in rows:
        for k in coords:
            if (v >> k) & 1:
                if k not in pivot:
                    pivot[k] = v
                    break
                v ^= pivot[k]
    return [v & masks[weight(k // n, k % n)] for k, v in pivot.items()]


def graded_checks():
    rng = random.Random(783)
    count = 0
    for n in range(2, 7):
        for use_pair in [False, True]:
            b = [unit(i, j, n) for i in range(n) for j in range(i + 1, n)]
            b.extend(unit(i, i, n) for i in range(2 if use_pair else 0, n))
            if use_pair:
                b += [unit(0, 0, n) ^ unit(1, 1, n), unit(1, 0, n)]
            for unused in range(3 * n):
                i, j = rng.sample(range(n), 2)
                p = ident(n) ^ unit(i, j, n)
                b = [mul(mul(p, x, n), p, n) for x in b]
            z = initial(b, n)
            need(len(z) == len(b) == n * (n + 1) // 2, "filtered dimension")
            need(all(not omega(a, v, c, n) for a, v, c in itertools.combinations(z, 3)), "graded nullspace")
            need(all((x & ident(n)) == x or pc(x) == 1 for x in z), "graded components")
            need(all(charpoly(x, n) in split_polys(n) for x in b), "conjugation")
            for unused in range(20):
                a = 0
                for x in b:
                    if rng.getrandbits(1):
                        a ^= x
                need(split_power(a, n), "joint sample")
            count += 1
    return count


def big():
    smoke()
    scores = []
    nonsplit_cub_zero = []
    for n in range(1, 5):
        targets = split_polys(n)
        ok = 0
        ns_cz = 0
        for a in range(1 << (n * n)):
            yes = charpoly(a, n) in targets
            need(yes == split_power(a, n), "independent split tests")
            if yes:
                need(not cub(a, n), "trace condition")
                ok += 1
            elif not cub(a, n):
                ns_cz += 1
        scores.append(ok)
        nonsplit_cub_zero.append(ns_cz)
    need(scores == [2, 14, 352, 32512], "exact split matrix census")
    need(nonsplit_cub_zero == [0, 0, 0, 4480], "non-split cub-zero census")
    print("split matrices (entire M_n), n=1..4:", scores)
    print("non-split cub=0 matrices, n=1..4:", nonsplit_cub_zero)
    for a, b, c in itertools.product(range(16), repeat=3):
        deriv = 0
        for x in span([a, b, c]):
            deriv ^= cub(x, 2)
        need(deriv == omega(a, b, c, 2), "all 4096 polarizations")
    rng = random.Random(5376)
    for n in [3, 4, 5, 6]:
        w = {weight(i, j) for i in range(n) for j in range(n) if i != j}
        need(len(w) == n * (n - 1) and 0 not in w, "separation")
        for unused in range(96):
            a, b, c, d = [rng.getrandbits(n * n) for j in range(4)]
            deriv = 0
            for x in span([a, b, c]):
                deriv ^= cub(x ^ d, n)
            need(deriv == omega(a, b, c, n), "affine polarization")
            need(split_power(a, n) == (charpoly(a, n) in split_polys(n)), "large-order samples")
    need(classes(3) == (97155, {(1, 1): 21, (1, 0): 7, (0, 1): 7}), "extremal order three")
    print("RREF quotient candidates n=2,3: 7,97155; optimal labelled spaces: 4,35")
    need(graded_checks() == 10, "graded test count")
    graph = [digraphs(n) for n in range(1, 6)]
    want_graph = [(1, 1, 1), (4, 3, 3), (49, 6, 12), (1699, 10, 66), (156532, 15, 450)]
    need(graph == want_graph, "exact graph census")
    print("digraphs n=1..5 (triangle-free,maximum score,multiplicity):", graph)
    print("translated cubic checks n=3..6: 384; all exact tests PASS")


# Physical mutations are applied to the executable prefix only.
MUTATIONS = [
    ("n * i ", "+ j", "n * j + i"),
    ("sum(unit(i, ", "i, n)", "sum(unit(0, i, n)"),
    ("pc(a & ", "ident(n))", "pc(a | ident(n))"),
    ("mask = (1 << ", "n) - 1", "mask = (1 << n) - 2"),
    ("row = (a >> ", "(n * i))", "row = (b >> (n * i))"),
    ("j = bit.bit_length()", " - 1", "j = bit.bit_length()"),
    ("v ^= ", "(b >>", "v |= (b >>"),
    ("prod |= v << ", "(n * i)", "prod |= v << i"),
    ("return mul(a, b, n) ", "^ mul(b, a, n)", "return mul(a, b, n)"),
    ("tr(mul(a, ", "br(b, c, n), n), n)", "tr(br(b, c, n), n)"),
    ("mul(mul(a, ", "a, n), a, n)", "mul(a, a, n)"),
    ("a ^ ", "ident(n), n", "ident(n), n"),
    ("b = mul(", "b, b, n)", "b = b"),
    ("return b ", "== 0", "return b != 0"),
    ("out ^= ", "a", "out |= a"),
    ("p = 1 << ", "(n - j)", "p = 1 << j"),
    ("p = pmul(", "p, 3)", "p = pmul(p, 2)"),
    ("itertools.permutations(", "ix)", "[ix]"),
    ("1 << ", "(n - k)", "1 << k"),
    ("(a & mask) ", "== mask", "(a & mask) == 0"),
    ("p ^= ", "coeff", "p |= coeff"),
    ("x ^ r for ", "x in vals", "x | r for x in vals"),
    ("if j not ", "in piv", "if j in piv"),
    ("rows[i] ^= ", "1 << j", "rows[i] |= 1 << j"),
    ("pc((a >> (n * i)) ", "& x)", "pc((a >> (n * i)) | x)"),
    ("sum(unit(j, i, n) ", "for i", "sum(unit(i, j, n) for i"),
    ("in (0, x) ", "for a in rows", "in (0,) for a in rows"),
    ("cnt += ", "1", "cnt += 2"),
    ("(1 << i) ", "- (1 << j)", "(1 << i) + (1 << j)"),
    ("2 << ", "(2 * k)", "1 << (2 * k)"),
    ("if (g & mask) ", "== mask", "if (g & mask) != 0"),
    ("blocks = rem ", "+ [merged]", "blocks = [merged]"),
    ("score = pc(g) ", "+ len(blocks)", "score = pc(g)"),
    ("if any((g & b) ", "== b for b in bad)", "if any((g & b) != 0 for b in bad)"),
    ("w4 = ", "0xC832", "w4 = 0x0000"),
    ("k22 |= 3 ", "<< (2 * idx)", "k22 |= 1 << (2 * idx)"),
    ("v ^= ", "pivot[k]", "v |= pivot[k]"),
    ("if (v >> k) ", "& 1:", "if ((v >> k) & 1) == 0:"),
    ("unit(0, 0, n) ^ ", "unit(1, 1, n), unit(1, 0, n)", "unit(1, 1, n), unit(0, 1, n)"),
    ("if use_pair:", "\n", "if not use_pair:\n"),
]


def mutate():
    path = pathlib.Path(__file__)
    raw = path.read_bytes()
    src = raw.decode("ascii")
    need(
        not raw.startswith(b"#!")
        and b"\r" not in raw
        and raw.endswith(b"\n")
        and (b"bit_" + b"count") not in raw,
        "ASCII/LF, no shebang",
    )
    need(max(map(len, raw.splitlines())) <= 108, "line width")
    for node in ast.walk(ast.parse(src, feature_version=(3, 9))):
        need(not isinstance(node, (ast.Assert, ast.Div)), "no removable checks or true division")
        if isinstance(node, ast.Constant):
            need(type(node.value).__name__ != "fl" + "oat", "integer arithmetic")
        if isinstance(node, ast.Name):
            need(node.id != "fl" + "oat", "no float name")
    body, tail = src.split("# Physical mutations", 1)
    survived = []
    driver_src = (
        "import importlib.util, sys\n"
        "spec = importlib.util.spec_from_file_location('cand', sys.argv[1])\n"
        "mod = importlib.util.module_from_spec(spec)\n"
        "spec.loader.exec_module(mod)\n"
        "try:\n"
        "    mod.smoke()\n"
        "except mod.CheckError as exc:\n"
        "    print('check failed:', exc, file=sys.stderr)\n"
        "    sys.exit(3)\n"
    )
    with tempfile.TemporaryDirectory() as folder:
        mutant = pathlib.Path(folder).joinpath("candidate.py")
        driver = pathlib.Path(folder).joinpath("run_smoke.py")
        driver.write_bytes(driver_src.encode("ascii"))
        for ix, (left, right, new) in enumerate(MUTATIONS, 1):
            old = left + right
            need(src.count(old) == 1 and body.count(old) == 1, "non-unique mutation %d" % ix)
            edited = body.replace(old, new) + "# Physical mutations" + tail
            mutant.write_bytes(edited.encode("ascii"))
            cmd = [sys.executable, "-B", "-S"]
            if sys.flags.optimize:
                cmd.append("-O")
            cp = subprocess.run(cmd + [str(driver), str(mutant)], capture_output=True, timeout=25)
            if cp.returncode != 3 or not cp.stderr.startswith(b"check failed:"):
                survived.append((ix, cp.returncode, cp.stderr[:100]))
    need(not survived, "mutants without detected check failure: %r" % survived)
    print("physical source mutants=%d survivors=0" % len(MUTATIONS))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    try:
        args = sys.argv[1:]
        if args == ["--mutate"]:
            big()
            mutate()
        elif not args:
            big()
        else:
            raise CheckError("usage: [--mutate]")
    except CheckError as exc:
        print("check failed:", exc, file=sys.stderr)
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
