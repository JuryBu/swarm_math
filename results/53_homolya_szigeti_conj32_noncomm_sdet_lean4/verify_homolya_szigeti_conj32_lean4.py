"""Independent finite-word coefficient and fibre checks. Not a proof for arbitrary order."""
import ast
from collections import Counter
from itertools import combinations, permutations
from pathlib import Path
import sys


class CheckError(RuntimeError):
    pass


def sign_perm(p):
    count = sum(p[i] > p[j] for i in range(len(p)) for j in range(i + 1, len(p)))
    return -1 if count % 2 else 1


def cycle_sign(p):
    seen = set()
    cycles = 0
    for start in range(len(p)):
        if start not in seen:
            cycles += 1
            j = start
            while j not in seen:
                seen.add(j)
                j = p[j]
    return -1 if (len(p) - cycles) % 2 else 1


def multiplicity(n, k):
    value = 1
    for step in range(k + 1, n + 1):
        value *= step
    return value


def direct(n):
    result = Counter()
    orders = tuple(permutations(range(n)))
    for a in orders:
        for b in orders:
            layer = {(0, ()): sign_perm(a) * sign_perm(b)}
            for i, j in zip(a, b):
                nxt = Counter()
                for (degree, word), coeff in layer.items():
                    letter = n * i + j
                    nxt[degree, word + (letter,)] -= coeff
                    if i == j:
                        nxt[degree + 1, word] += coeff
                layer = nxt
            result.update(layer)
    return {key: val for key, val in result.items() if val}


def principal(n, k):
    result = Counter()
    factor = multiplicity(n, k) * (-1 if k % 2 else 1)
    orders = tuple(permutations(range(k)))
    for s in combinations(range(n), k):
        for rho in orders:
            weight = factor * cycle_sign(rho)
            for tau in orders:
                word = tuple(n * s[r] + s[rho[r]] for r in tau)
                result[word] += weight
    return dict(result)


def split(n, tau, rho, mask):
    slots = tuple(i for i in range(n) if (mask >> i) & 1)
    used = tuple(tau[i] for i in slots)
    source = tuple(sorted(used))
    rest = tuple(i for i in range(n) if i not in source)
    if any(rho[i] != i for i in rest):
        return None
    pos = tuple(tau.index(i) for i in rest)
    order = tuple(source.index(i) for i in used)
    image = tuple(source.index(rho[i]) for i in source)
    return (source, order, image, pos)


def join(n, data):
    source, order, image, pos = data
    rest = tuple(i for i in range(n) if i not in source)
    tau = [-1] * n
    rho = list(range(n))
    for i, slot in zip(rest, pos):
        tau[slot] = i
    slots = [i for i in range(n) if tau[i] == -1]
    for j, slot in enumerate(slots):
        tau[slot] = source[order[j]]
    for j, i in enumerate(source):
        rho[i] = source[image[j]]
    return tuple(tau), tuple(rho), sum(1 << i for i in slots)


def check_fixture():
    if [sign_perm(x) for x in [(0, 1), (1, 0), (2, 0, 1)]] != [1, -1, 1]:
        raise CheckError("inversion parity")
    if [cycle_sign(x) for x in [(), (0,), (1, 0), (1, 2, 0)]] != [1, 1, -1, 1]:
        raise CheckError("cycle parity")
    if [multiplicity(4, k) for k in range(5)] != [24, 24, 12, 4, 1]:
        raise CheckError("multiplicity")
    expected = {(2, ()): 2, (1, (0,)): -2, (1, (3,)): -2,
                (0, (0, 3)): 1, (0, (3, 0)): 1, (0, (1, 2)): -1, (0, (2, 1)): -1}
    if direct(2) != expected or principal(2, 2) != {w: c for (d, w), c in expected.items() if d == 0}:
        raise CheckError("ordered two-by-two words")
    witness = ((0, 2), (1, 0), (1, 0), (1,))
    if split(3, (2, 1, 0), (2, 1, 0), 5) != witness:
        raise CheckError("active compression")
    if split(3, (2, 1, 0), (1, 0, 2), 5) is not None:
        raise CheckError("fixed complement")
    if join(3, witness) != ((2, 1, 0), (2, 1, 0), 5):
        raise CheckError("reconstruction")
    if join(3, ((1, 2), (0, 1), (1, 0), (2,))) != ((1, 2, 0), (0, 2, 1), 3):
        raise CheckError("asymmetric reconstruction")
    if split(3, (1, 2, 0), (0, 2, 1), 3) != ((1, 2), (0, 1), (1, 0), (2,)):
        raise CheckError("asymmetric compression")


def check_all():
    check_fixture()
    summary = []
    for n in range(5):
        poly = direct(n)
        orders = tuple(permutations(range(n)))
        fibres = Counter()
        for tau in orders:
            for rho in orders:
                for mask in range(1 << n):
                    data = split(n, tau, rho, mask)
                    if data is None:
                        continue
                    if join(n, data) != (tau, rho, mask) or sign_perm(rho) != cycle_sign(data[2]):
                        raise CheckError("inverse or parity")
                    fibres[data[:3]] += 1
        sizes = []
        for k in range(n + 1):
            want = principal(n, k)
            got = {w: c for (d, w), c in poly.items() if d == n - k}
            if got != want:
                raise CheckError("free-word coefficients")
            for s in combinations(range(n), k):
                for a in permutations(range(k)):
                    for b in permutations(range(k)):
                        if fibres[s, a, b] != multiplicity(n, k):
                            raise CheckError("missing or duplicate fibre")
            sizes.append(len(got))
        summary.append(tuple(sizes))
    return summary


def check_mutations():
    def cut(a, b):
        return (a, b)
    cases = {
        "sign_perm": [cut('coun' 't % 2', "count % 3"), cut('p[i] ' '> p[j]', "p[i] < p[j]")],
        "cycle_sign": [cut('cycle' 's += 1', "cycles += 2"), cut('(len(p) - ' 'cycles) % 2', "cycles % 2")],
        "multiplicity": [cut('k + 1,' ' n + 1', "k + 2, n + 1"), cut('value ' '*= step', "value += step")],
        "direct": [cut('word + (' 'letter,)', "((letter,) + word if j == 0 else tuple((*word, letter)))"),
                   cut('nxt[degree + 1,' ' word] += coeff', "nxt[degree + 1, word] -= coeff")],
        "principal": [cut('factor * cyc' 'le_sign(rho)', "factor"), cut('s[rho[r]] f' 'or r in tau', "s[r] for r in tau")],
        "split": [cut('retur' 'n None', "return ()"),
                  cut('source.index(i' ') for i in used', "source.index(i) for i in reversed(used)")],
        "join": [cut('source[o' 'rder[j]]', "source[j]"), cut('rho[i] = sou' 'rce[image[j]]', "rho[i] = i")],
    }
    src = Path(__file__).read_bytes().decode("utf-8")
    tree = ast.parse(src)
    production = [node for node in tree.body if isinstance(node, ast.FunctionDef)
                  and not node.name.startswith("check_") and node.name != "main"]
    if set(cases) != {node.name for node in production}:
        raise CheckError("mutation inventory")
    killed = 0
    for node in production:
        body = ast.get_source_segment(src, node)
        for old, new in cases[node.name]:
            if body.count(old) != 1 or src.count(old) != 1:
                raise CheckError("nonunique owner anchor: " + old)
            changed = body.replace(old, new)
            if src.count(body) != 1:
                raise CheckError("nonunique owner")
            scope = {"__name__": "trial", "__file__": __file__}
            exec(compile(src.replace(body, changed), "<trial>", "exec"), scope)
            try:
                scope["check_fixture"]()
            except scope["CheckError"]:
                killed += 1
                continue
            raise CheckError("surviving mutation: " + node.name)
    return len(production), killed


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    sizes = check_all()
    coverage, kills = check_mutations()
    print("free-word support:", sizes)
    print("production functions:", coverage, "semantic mutations:", kills)
    print("FINITE_WORD_AND_FIBRE_CHECKS_PASSED")


if __name__ == "__main__":
    main()
