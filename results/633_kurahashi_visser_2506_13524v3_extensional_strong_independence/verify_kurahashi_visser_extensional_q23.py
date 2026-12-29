"""Finite regressions for synchronized conservative sentences; not a decision procedure for PA."""
import itertools
import os
import pathlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Mismatch(Exception):
    pass


def eq(actual, expected, name):
    if actual != expected:
        raise Mismatch(name)


def included(a, b):
    return (a & b) == a  # M01


def clauses(base, x, y):
    same = x == y  # M02
    cond = base & (x ^ y) == 0  # M03
    con = (base == 0) or same  # M04
    return (cond, con, same)  # M05


def conserving(base, extra, gamma):
    after = base & extra  # M06
    return all(not included(after, p) or included(base, p) for p in gamma)  # M07


def ticket_criterion(base, extra, gamma, full):
    for p in gamma:
        theta = full ^ p  # M08
        possible = bool(base & theta)  # M09
        carried = bool(base & theta & extra)  # M10
        if possible and not carried:  # M11
            return False
    return True


def finite_algebra():
    w = 3
    full = (1 << w) - 1
    universe = range(full + 1)
    sets = [set(i for i in range(w) if (a >> i) & 1) for a in universe]
    counts = [0, 0, 0]
    for a, x, y in itertools.product(universe, repeat=3):
        A, X, Y = sets[a], sets[x], sets[y]
        expected = (A & X == A & Y, not A or X == Y, X == Y)
        eq(clauses(a, x, y), expected, "extensionality")
        for j, holds in enumerate(expected):
            counts[j] += int(holds)
        eq(included(x, y), X <= Y, "order")
    eq(counts, [216, 120, 64], "separation-counts")
    for a, x, g in itertools.product(universe, universe, range(1 << len(universe))):
        gamma = [p for p in universe if g & (1 << p)]
        A, X = sets[a], sets[x]
        truth = all(not (A & X <= sets[p]) or A <= sets[p] for p in gamma)
        eq(conserving(a, x, gamma), truth, "consequence")
        eq(ticket_criterion(a, x, gamma, full), truth, "dual-test")
    return counts


def witness(left, right, strict):
    for i in range(len(left)):
        if not left[i]:  # M12
            continue
        bound = i + int(strict)  # M13
        if not any(right[:bound]):  # M14
            return True
    return False


def compact(word):
    blocks = []
    for letter in word:
        if not blocks or blocks[-1] != letter:  # M15
            blocks.append(letter)  # M16
    return "".join(blocks)


def complexities():
    for n in range(1, 16):
        sigma = ("EA" * n)[:n]
        pi = ("AE" * n)[:n]
        eq(compact("E" + sigma), sigma, "admission-prefix")
        dual = "".join("A" if c == "E" else "E" for c in sigma)  # M17
        eq(dual, pi, "complexity-dual")
        eq(compact("EE" + pi), "E" + pi, "extra-alternation")
    rows = list(itertools.product((False, True), repeat=4))
    for a, b in itertools.product(rows, repeat=2):
        ma = next((i for i in range(4) if a[i]), 4)
        mb = next((i for i in range(4) if b[i]), 4)
        eq(witness(a, b, True), ma < mb, "strict-witness")
        eq(witness(a, b, False), ma < 4 and ma <= mb, "weak-witness")


# One triple per label: an integer mask of members, mask of tickets, and closure flag.
def initial(n):
    return [(1 << i, 0, False) for i in range(n)]  # M18


def step(before, event):
    action, i, j = event
    after = before.copy()
    members, tickets, closed = before[i]
    if closed:  # M19
        return after
    if action == "merge":
        peers, saved, locked = before[j]
        if locked:  # M20
            return after
        members = members | peers  # M21
        tickets = tickets | saved  # M22
    elif action == "seal":
        closed = True  # M23
    elif action == "add":
        tickets |= 1 << j  # M24
    for k in range(len(after)):
        if (members >> k) & 1:  # M25
            after[k] = (members, tickets, closed)  # M26
    return after


# Independent interpretation: keep the raw accepted edges and ticket origins.
# Connected components are recomputed by path reachability, not by copying a block.
def oracle(trace, n):
    edges = []
    ticket_log = []
    seals = set()

    def component(i):
        seen = {i}
        for _ in range(n):
            for x, y in edges:
                if x in seen or y in seen:
                    seen.update((x, y))
        return seen

    for act, i, j in trace:
        C = component(i)
        if C & seals:
            continue
        if act == "merge" and not (component(j) & seals):
            edges.append((i, j))
        if act == "seal":
            seals.add(i)
        if act == "add":
            ticket_log.append((i, j))
    snapshot = []
    for i in range(n):
        C = component(i)
        items = {q for x, q in ticket_log if x in C}
        snapshot.append((sum(2 ** x for x in C), sum(2 ** q for q in items), bool(C & seals)))
    return snapshot


def history_tests():
    n = 3
    alphabet = [("merge", 0, 1), ("merge", 1, 2), ("merge", 2, 0)]
    alphabet += [("add", i, (i + 1) % n) for i in range(n)]
    alphabet += [("seal", i, 0) for i in range(n)]
    visits = 0

    def walk(trace, state, depth):
        nonlocal visits
        eq(state, oracle(trace, n), "graph-oracle")
        visits += 1
        if depth == 4:
            return
        for e in alphabet:
            new = step(state, e)
            for i, (m, t, z) in enumerate(state):
                nm, nt, nz = new[i]
                eq(included(m, nm) and included(t, nt), True, "monotone")
                if z:
                    eq((m, t, z), (nm, nt, nz), "frozen")
            walk(trace + (e,), new, depth + 1)
    walk((), initial(n), 0)
    eq(visits, 7381, "trace-count")
    return visits


def box(x, successors, n):
    out = 0
    for i in range(n):
        if (successors[i] & x) == successors[i]:  # M27
            out |= 1 << i  # M28
    return out


def modal():
    n = 4
    full = 15
    pairs = list(itertools.combinations(range(n), 2))
    count = 0
    for mask in range(1 << len(pairs)):
        edges = {p for j, p in enumerate(pairs) if mask & (1 << j)}
        if any((a, d) not in edges for a, b in edges for c, d in edges if b == c):  # M29
            continue
        count += 1
        successors = [sum(1 << j for j in range(n) if (i, j) in edges) for i in range(n)]  # M30
        for x in range(16):
            b = box(x, successors, n)
            rhs = sum(2 ** v for v in range(n) if all((v, j) not in edges or (x >> j) & 1 for j in range(n)))
            eq(b, rhs, "modal-universal")
            implication = (full ^ b) | x  # M31
            eq(implication, sum(2 ** i for i in range(n) if not (b >> i) & 1 or (x >> i) & 1), "implication")
            premise = box(implication, successors, n)  # M32
            eq(premise, sum(2 ** i for i in range(n) if all((implication >> j) & 1
                       for a, j in edges if a == i)), "lob-premise")
            eq(included(premise, b), True, "lob-axiom")
    eq(count, 40, "transitive-count")
    return count


def run():
    c = finite_algebra()
    complexities()
    h = history_tests()
    f = modal()
    return "extensionality=%s; conservative-tests=16384; event-prefixes=%d; GL-frames=%d" % (c, h, f)


# Mutate the indicated mathematical line. The selector never serves as the rejection test.
REPLACEMENTS = [
    "(a | b) == a", "x != y", "base | (x ^ y) == 0", "(base != 0) or same", "(same, con, cond)",
    "base | extra", "any(not included(after, p) or included(base, p) for p in gamma)", "p",
    "bool(base | theta)", "bool(base & theta | extra)", "if carried and not possible:",
    "if left[i]:", "i + int(not strict)", "if any(right[:bound]):", "if not blocks or blocks[-1] == letter:",
    'blocks.append("A")', '"".join("E" if c == "E" else "A" for c in sigma)',
    "[(1 << i, 1, False) for i in range(n)]", "if not closed:", "if not locked:", "members & peers",
    "tickets & saved", "False", "tickets &= 1 << j", "if (members >> i) & 1:", "(members, tickets, not closed)",
    "if (successors[i] | x) == successors[i]:", "out |= 1",
    "if any((a, d) in edges for a, b in edges for c, d in edges if b == c):",
    "[sum(1 << j for j in range(n) if (j, i) in edges) for i in range(n)]", "(full ^ b) & x",
    "box(full ^ implication, successors, n)",
]


def mode():
    return (int(sys.dont_write_bytecode), int(sys.flags.no_site), sys.flags.optimize)


def mutants():
    original = pathlib.Path(__file__).read_bytes().decode("ascii").splitlines(True)
    flags = ["-B"] * mode()[0] + ["-S"] * mode()[1] + ["-O"] * mode()[2]
    with tempfile.TemporaryDirectory() as tmp:
        for i, replacement in enumerate(REPLACEMENTS, 1):
            tag = "  # M%02d" % i
            positions = [j for j, s in enumerate(original) if s.endswith(tag + "\n")]
            eq(len(positions), 1, "unique-site")
            pos = positions[0]
            code = original[pos].split(tag)[0]
            indent = code[:len(code) - len(code.lstrip())]
            body = code.strip()
            if replacement.startswith(("if ", "out |=", "tickets &=", "blocks.")):
                changed = replacement
            elif body.startswith("return "):
                changed = "return " + replacement
            elif " = " in body:
                changed = body.split(" = ", 1)[0] + " = " + replacement
            else:
                raise RuntimeError("bad edit")
            altered = original.copy()
            altered[pos] = indent + changed + tag + "\n"
            eq(sum(a != b for a, b in zip(altered, original)), 1, "one-line-edit")
            p = pathlib.Path(tmp, "m%02d.py" % i)
            p.write_bytes("".join(altered).encode("ascii"))
            args = [sys.executable] + flags + [str(p), "--child", ",".join(map(str, mode()))]
            r = subprocess.run(args, cwd=tmp, capture_output=True, timeout=30, env=os.environ.copy())
            if r.returncode != 7 or not r.stdout.startswith(b"REJECT ") or r.stderr:
                raise RuntimeError("unclean or surviving mutation %d: %r %r" % (i, r.stdout, r.stderr))
    return len(REPLACEMENTS)


def main():
    args = sys.argv[1:]
    if len(args) == 2 and args[0] == "--child":
        if args[1] != ",".join(map(str, mode())):
            raise RuntimeError("mode mismatch")
        try:
            run()
        except Mismatch as e:
            print("REJECT " + str(e))
            return 7
        return 0
    if args not in ([], ["--mutate"]):
        raise ValueError("unknown mode")
    print(run())
    if args:
        print("physical single-line mathematical mutations rejected: %d" % mutants())
    return 0


if __name__ == "__main__":
    sys.exit(main())
