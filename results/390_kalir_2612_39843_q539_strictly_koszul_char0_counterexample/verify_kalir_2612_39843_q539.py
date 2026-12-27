"""Finite exact audit of the Taylor counterexample to KPW 5.3.9. Python >= 3.9."""
import ast
import hashlib
import itertools
import pathlib
import subprocess
import sys
import tempfile


class CheckFailure(Exception):
    pass


def need(test, label):
    if not test:
        raise CheckFailure(label)


def chars(word, alphabet):
    return tuple(word.count(i) for i in alphabet)


def vertices(mask, n=3):
    return [i for i in range(n) if mask & (1 << i)]


def weight(mask):
    return bin(mask).count("1")


def sign(n):
    return -1 if n % 2 else 1


def add(a, b):
    return tuple(x + y for x, y in zip(a, b))


def sub(a, b):
    return tuple(x - y for x, y in zip(a, b))


def divides(a, b):
    return all(x <= y for x, y in zip(a, b))


def labels(gens):
    size = len(gens[0])
    return [tuple(max([0] + [gens[i][j] for i in vertices(h, len(gens))]) for j in range(size))
            for h in range(1 << len(gens))]


def term(out, key, coeff):
    out[key] = out.get(key, 0) + coeff
    if not out[key]:
        del out[key]


def diff(h, ls):
    out = {}
    for j, i in enumerate(vertices(h, len(ls) - 1)):
        target = h ^ (1 << i)
        exponent = sub(ls[h], ls[target])
        term(out, (target, exponent), sign(j))
    return out


def mul(h, j, ls):
    if h & j:
        return {}
    target = h | j
    exponent = sub(add(ls[h], ls[j]), ls[target])
    inversions = sum(x > y for x in vertices(h, len(ls) - 1) for y in vertices(j, len(ls) - 1))
    return {(target, exponent): sign(inversions)}


def extend(vector, op):
    out = {}
    for (face, mon), coefficient in vector.items():
        for (target, q), v in op(face).items():
            term(out, (target, add(mon, q)), coefficient * v)
    return out


def fibre(h, j, ls):
    return {s: v for (s, q), v in mul(h, j, ls).items() if not any(q)}


def int_rank(rows):
    a = [list(row) for row in rows]
    r = 0
    for col in range(len(a[0]) if a else 0):
        piv = next((j for j in range(r, len(a)) if a[j][col]), None)
        if piv is None:
            continue
        a[r], a[piv] = a[piv], a[r]
        for j in range(r + 1, len(a)):
            a[j] = [a[r][col] * u - a[j][col] * v for u, v in zip(a[j], a[r])]
        r += 1
    return r


def fibre_decomp(ls):
    return {s for h in range(1, len(ls)) for j in range(1, len(ls)) for s in fibre(h, j, ls)}


def minimal_monomials(mons):
    return {m for m in mons if not any(d != m and divides(d, m) for d in mons)}


def connected(mask, edges):
    active = vertices(mask)
    seen = {active[0]}
    while True:
        new = seen | {x for x in active if any(tuple(sorted((x, y))) in edges for y in seen)}
        if new == seen:
            return len(seen) == len(active)
        seen = new


def strands(ls, gens):
    # All three labels are squarefree. Divisibility by them depends only on the variable support.
    for upper in itertools.product(range(2), repeat=5):
        active = {i for i in range(8) if divides(ls[i], upper)}
        allowed = {i for i, m in enumerate(gens) if divides(m, upper)}
        need(active == {i for i in range(8) if set(vertices(i)) <= allowed}, "strand faces")
        blocks = [[h for h in sorted(active) if weight(h) == d] for d in range(4)]
        ranks = [0]
        for d in range(1, 4):
            rows = []
            for h in blocks[d]:
                column = [0] * len(blocks[d - 1])
                for (t, m), c in diff(h, ls).items():
                    need(add(m, ls[t]) == ls[h] and t in active, "homogeneous faces")
                    column[blocks[d - 1].index(t)] = c
                rows.append(column)
            ranks.append(int_rank(rows))
        ranks.append(0)
        homology = [len(blocks[d]) - ranks[d] - ranks[d + 1] for d in range(4)]
        need(homology == [int(not allowed), 0, 0, 0], "strand homology")


def ideals(ls):
    letters = sorted(set(range(1, 8)) - fibre_decomp(ls))
    count = 0
    for mask in range(1 << len(letters)):
        chosen = {g for i, g in enumerate(letters) if mask & (1 << i)}
        ideal = {s for h in range(8) for g in chosen for s in fibre(h, g, ls)}
        for u in set(letters) - chosen:
            ambient = sorted(set(range(8)) - ideal)
            cols = [[fibre(h, u, ls).get(s, 0) for s in ambient] for h in range(8)]
            kernel_basis = {h for h, row in enumerate(cols) if not any(row)}
            need(len(kernel_basis) + int_rank(cols) == 8, "colon coordinate kernel")
            predicted = set(range(1, 8))
            if u in (1, 4) and 5 not in ideal:
                predicted.remove(5 ^ u)
            need(kernel_basis == predicted, "colon formula")
            col_letters = set(letters) & kernel_basis
            generated = {s for h in range(8) for g in col_letters for s in fibre(h, g, ls)}
            need(generated == kernel_basis, "linear colon")
            count += 1
    return count


def graph_checks():
    pairs = list(itertools.combinations(range(3), 2))
    nonstrict = []
    for flag in range(8):
        edges = {edge for j, edge in enumerate(pairs) if flag & (1 << j)}
        gens = [tuple(int(j == i) for j in range(3)) + tuple(int(i in e) for e in sorted(edges))
                for i in range(3)]
        ls = labels(gens)
        indec = set(range(1, 8)) - fibre_decomp(ls)
        need(indec == {h for h in range(1, 8) if connected(h, edges)}, "component dictionary")
        top = list(q for (s, q) in diff(7, ls))
        mu = len(minimal_monomials(top))
        need(mu == 3 and all(any(q) for q in top), "private quotients")
        if 7 in indec and mu > len([h for h in indec if weight(h) == 2]):
            nonstrict.append(flag)
        else:
            # Check unary closure and same-component relations in the Taylor DG model.
            for h in indec:
                need(all(t == 0 or t in indec for t, q in diff(h, ls)), "clique unary")
                for j in indec:
                    prod = mul(h, j, ls)
                    if connected(h | j, edges):
                        need(all(t in indec for t, q in prod), "clique binary")
                    else:
                        need(all(not any(q) for t, q in prod), "cross coprime")
    need(nonstrict == [3, 5, 6], "three-generator classification")


def algebra_checks(ls):
    zero = ls[0]
    for h in range(8):
        need(not extend(diff(h, ls), lambda t: diff(t, ls)), "d squared")
        need(all(any(q) for t, q in diff(h, ls)), "minimality")
        need(mul(h, 0, ls) == {(h, zero): 1} == mul(0, h, ls), "unit")
        for j in range(8):
            v = mul(h, j, ls)
            need(v == {k: sign(weight(h) * weight(j)) * c for k, c in mul(j, h, ls).items()}, "commutativity")
            lhs = extend(v, lambda t: diff(t, ls))
            rhs = extend(diff(h, ls), lambda t: mul(t, j, ls))
            for key, c in extend(diff(j, ls), lambda t: mul(h, t, ls)).items():
                term(rhs, key, sign(weight(h)) * c)
            need(lhs == rhs, "Leibniz")
            for i in range(8):
                left = extend(v, lambda t: mul(t, i, ls))
                right = extend(mul(j, i, ls), lambda t: mul(h, t, ls))
                need(left == right, "associativity")


def verify():
    need(int_rank([[1, 2], [2, 4]]) == 1 and int_rank([[0, 2], [1, 0]]) == 2, "rank controls")
    alphabet = "abcxy"
    gens = [chars(w, alphabet) for w in ("ax", "bxy", "cy")]
    ls = labels(gens)
    expected = ["", "ax", "bxy", "abxy", "cy", "acxy", "bcxy", "abcxy"]
    need(ls == [tuple(w.count(z) for z in "abcxy") for w in expected], "all labels")
    need(vertices(5) == [0, 2] and weight(6) == 2 and sign(0) == 1 and sign(1) == -1, "face controls")
    expected_d = {(6, (1, 0, 0, 0, 0)): 1, (5, (0, 1, 0, 0, 0)): -1, (3, (0, 0, 1, 0, 0)): 1}
    need(diff(7, ls) == expected_d, "signed top differential")
    need(mul(1, 4, ls) == {(5, (0, 0, 0, 0, 0)): 1}, "coprime product")
    need(mul(2, 1, ls) == {(3, (0, 0, 0, 1, 0)): -1} and not mul(1, 1, ls), "noncoprime product")
    algebra_checks(ls)
    strands(ls, gens)
    pos = [(h, j, row) for h in range(1, 8) for j in range(1, 8) for row in fibre(h, j, ls).items()]
    need(pos == [(1, 4, (5, 1)), (4, 1, (5, -1))], "complete fibre table")
    indec = set(range(1, 8)) - fibre_decomp(ls)
    dims = [sum(weight(h) == i for h in indec) for i in (1, 2, 3)]
    need(dims == [3, 2, 1], "indecomposable ranks")
    top = [m for h, m in diff(7, ls)]
    need(len(minimal_monomials(top)) == 3 and int_rank(top) == 3 > dims[1], "order and linear obstruction")
    need(minimal_monomials([(1, 0), (2, 0), (0, 3)]) == {(1, 0), (0, 3)}, "order controls")
    need(ideals(ls) == 192, "all subset-colon sequences")
    graph_checks()
    print("PASS labels=8 simplex_strands=32 products=64 triples=512 colons=192 graphs=8")
    print("positive_decomposable=13 indec=(3,2,1) top_order_mu=3 target_V2=2 strict=NO")


# --- mutation catalog ---
MUTATIONS = [
    ("generator1", '"ax", "bxy", "cy"', '"ay", "bxy", "cy"'),
    ("generator2", '"ax", "bxy", "cy"', '"ax", "by", "cy"'),
    ("generator3", '"ax", "bxy", "cy"', '"ax", "bxy", "cx"'),
    ("lcm", "max([0] +", "min([0] +"),
    ("face-membership", "mask & (1 << i)]", "mask & (2 << i)]"),
    ("cardinality", 'bin(mask).count("1")', 'bin(mask).count("0")'),
    ("orientation", "if n % 2 else", "if not n % 2 else"),
    ("entry-quotient", "x - y for x, y", "y - x for x, y"),
    ("monomial-product", "x + y for x, y", "max(x, y) for x, y"),
    ("divisibility", "all(x <= y", "all(x >= y"),
    ("boundary-face", "h ^ (1 << i)", "h | (1 << i)"),
    ("boundary-sign", "exponent), sign(j)", "exponent), 1"),
    ("diagonal-product", "if h & j:", "if h == j == 0:"),
    ("product-target", "target = h | j", "target = h & j"),
    ("shuffle", "sum(x > y", "sum(x < y"),
    ("straighten", "out.get(key, 0) + coeff", "out.get(key, 0) - coeff"),
    ("chain-scalar", "coefficient * v)", "coefficient * abs(v))"),
    ("linear-fibre", "if not any(q)}", "if sum(q) <= 1}"),
    ("rank-pivot", "if a[j][col]), None", "if not a[j][col]), None"),
    ("rank-update", "u - a[j][col] * v", "u + a[j][col] * v"),
    ("ideal-minimality", "d != m and divides(d, m)", "d == m and divides(d, m)"),
    ("connectivity", "return len(seen) == len(active)", "return len(seen) <= len(active)"),
    ("private-vertex", "int(j == i) for j", "int(j != i) for j"),
    ("edge-variable", "int(i in e) for e", "int(i not in e) for e"),
    ("colon-map", "fibre(h, u, ls).get(s, 0)", "fibre(h, 0, ls).get(s, 0)"),
    ("colon-generators", "set(letters) & kernel_basis", "set(letters) - kernel_basis"),
]


def mutate():
    source = pathlib.Path(__file__).read_bytes()
    need(b"\r" not in source and source.endswith(b"\n"), "LF")
    src = source.decode("ascii")
    need(max(map(len, src.splitlines())) <= 115, "columns")
    forbidden = (ast.Div, ast.Assert)
    for node in ast.walk(ast.parse(src)):
        need(not isinstance(node, forbidden), "banned source construct")
        need(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "float literal")
    head, tail = src.split("# --- mutation catalog ---\n", 1)
    digests = set()
    with tempfile.TemporaryDirectory() as td:
        for n, (name, orig, repl) in enumerate(MUTATIONS):
            need(head.count(orig) == 1 and orig != repl, "unique physical target " + name)
            changed = head.replace(orig, repl) + "# --- mutation catalog ---\n" + tail
            compile(changed, name, "exec")
            p = pathlib.Path(td, "m%02d.py" % n)
            raw = changed.encode("ascii")
            p.write_bytes(raw)
            digest = hashlib.sha256(p.read_bytes()).hexdigest()
            need(digest not in digests, "distinct physical source")
            digests.add(digest)
            results = []
            for flags in (["-B", "-S"], ["-B", "-S", "-O"]):
                run = subprocess.run([sys.executable] + flags + [str(p)], capture_output=True, timeout=25)
                need(run.returncode == 3 and run.stderr.startswith(b"REJECT "), "not a checked rejection: " + name)
                results.append((run.stdout, run.stderr))
            need(results[0] == results[1], "mode divergence " + name)
            print("KILLED", name, digest[:16], results[0][1].decode("ascii").strip())
    need(len(digests) >= 20, "physical mutant quota")
    print("PASS physical_mutants=%d modes=2 identical_rejections" % len(digests))


def main():
    for stream in (sys.stdout, sys.stderr):
        stream.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] not in ([], ["--mutate"]):
        print("usage: python verify_kalir_2612_39843_q539.py [--mutate]", file=sys.stderr)
        return 2
    try:
        verify()
        if sys.argv[1:]:
            mutate()
    except CheckFailure as exc:
        print("REJECT " + str(exc), file=sys.stderr)
        return 3
    return 0


if __name__ == "__main__":
    sys.exit(main())
