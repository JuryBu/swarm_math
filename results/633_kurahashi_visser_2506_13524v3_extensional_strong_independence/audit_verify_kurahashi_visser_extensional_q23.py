"""Finite countermodels and transition-induction checks; no theorem prover or external inputs."""
from collections import deque, namedtuple
from itertools import product
from pathlib import Path
import hashlib
import subprocess
import sys
import tempfile

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")

N = 3
Q = 2
Block = namedtuple("Block", "members closed history")
EVENTS = ([("new", i, 0) for i in range(N)]
          + [("ask", i, j) for i in range(N) for j in range(Q)]
          + [("zip", i, j) for i in range(N) for j in range(N)]
          + [("end", i, 0) for i in range(N)] + [("skip", 0, 0)])


class Discrepancy(Exception):
    pass


def check(condition, tag):
    if not condition:
        raise Discrepancy(tag)


def order(blocks):
    return tuple(sorted(blocks))


def step(state, e):
    op, i, j = e
    bi = 1 << i  # M01
    bj = 1 << j  # M02
    a = next((b for b in state if b.members & bi), None)
    if op == "new":
        if a is not None:  # M03
            return state
        return order(state + (Block(bi, False, 0),))  # M04
    if a is None or a.closed or op == "skip":  # M05
        return state
    rest = tuple(b for b in state if b != a)  # M06
    if op == "ask":
        delta = 1 << (Q * i + j)  # M07
        c = Block(a.members, False, a.history | delta)  # M08
    elif op == "end":
        c = Block(a.members, True, a.history)  # M09
    else:
        b = next((block for block in state if block.members & bj), None)
        if b is None or b == a or b.closed:  # M10
            return state
        rest = tuple(block for block in rest if block != b)  # M11
        members = a.members | b.members  # M12
        history = a.history | b.history  # M13
        c = Block(members, False, history)  # M14
    return order(rest + (c,))


# Oracle uses per-reader sets, not the implementation's partition transforms.
def expand(s):
    rows = {}
    for b in s:
        members = frozenset(i for i in range(N) if (b.members >> i) & 1)
        records = frozenset((k, q) for k in range(N) for q in range(Q) if (b.history >> (k * Q + q)) & 1)
        check(bool(members) and not rows.keys() & members, "partition")
        check(all(k in members for k, q in records), "authorship")
        for i in members:
            rows[i] = (members, records, b.closed)
    return rows


def oracle(old, e):
    op, i, j = e
    new = dict(old)
    if op == "new":
        new.setdefault(i, (frozenset([i]), frozenset(), False))
    for k, (peers, data, shut) in old.items():
        if shut:
            continue
        if op == "zip" and i in old and j in old and not old[i][2] and not old[j][2]:
            if i in peers or j in peers:
                new[k] = tuple(old[i][h].union(old[j][h]) for h in (0, 1)) + (False,)
        if i in peers and op == "ask":
            new[k] = (peers, data.union([(i, j)]), False)
        if i in peers and op == "end":
            new[k] = (peers, data, True)
    return new


def transition(s, old, e):
    nxt = step(s, e)
    new = expand(nxt)
    check(new == oracle(old, e), "event")
    for k, (peers, records, shut) in old.items():
        other, more, closed = new[k]
        check(peers <= other and records <= more, "persistence")
        check(not shut or (other == peers and more == records and closed), "frozen")
        for j in peers:
            check(new[j] == new[k], "no-split")
    return nxt


def machine():
    # Fast directed witness before the fixed-point traversal. No depth bound in the traversal.
    s = ()
    word = ([("zip", 0, 2), ("new", 0, 0), ("new", 1, 0), ("ask", 0, 1), ("ask", 1, 0),
             ("zip", 0, 1), ("end", 1, 0), ("ask", 0, 0), ("new", 2, 0), ("ask", 2, 1),
             ("zip", 2, 0), ("zip", 0, 2), ("new", 1, 0)])
    for e in word:
        s = transition(s, expand(s), e)
    seen = {()}
    queue = deque([()])
    edges = 0
    while queue:
        s = queue.popleft()
        old = expand(s)
        for e in EVENTS:
            t = transition(s, old, e)
            edges += 1
            if t not in seen:
                seen.add(t)
                queue.append(t)
    return len(seen), edges


def compress(word):
    return "".join(v for k, v in enumerate(word) if k == 0 or v != word[k - 1])  # M15


def flip(word):
    return "".join("A" if v == "E" else "E" for v in word)  # M16


def normal(n, counts):
    # Moving a leading independent existential side-test and grouping tuple variables.
    pref = "".join(("E" if k % 2 == 0 else "A") * c for k, c in enumerate(counts))  # M17
    last = pref[-1]  # M18
    mat = last  # M19
    truth = compress(pref + mat)  # M20
    stages = "EE"  # M21
    trace = "E"  # M22
    diag = "EE"  # M23
    b = compress(stages + trace + truth)  # M24
    d = compress(diag + b)  # M25
    return truth, b, d, flip(d)


def prefixes():
    tests = 0
    for n in range(1, 13):
        want = ("EA" * n)[:n]
        neg = ("AE" * n)[:n]
        for counts in product((1, 2), repeat=n):
            ts, b, d, r = normal(n, counts)
            check((ts, b, d, r) == (want, want, want, neg), "prefix")
            tests += 1
        check(flip(neg) == want, "dual")
    return tests


def le(a, b):
    return (a & b) == a  # M26


def extensional(allw, a, b, ri, rj):
    same = a == b  # M27
    diff = ri ^ rj  # M28
    cond = not same or (diff & a) == 0  # M29
    cons = not same or not a or not diff  # M30
    free = not same or not diff  # M31
    return cond, cons, free


def conservative(a, d, pi, universe):
    theta = universe ^ pi  # M32
    td = a & d  # M33
    p1 = not le(td, pi) or le(a, pi)  # M34
    p2 = not le(a & theta, universe ^ d) or le(a & theta, 0)  # M35
    pos = (a & (universe ^ d)) != 0  # M36
    return p1, p2, pos


def worlds(w, x):
    return {i for i in range(w) if x & (1 << i)}


def booleans():
    w = 3
    u = (1 << w) - 1
    sets = [worlds(w, x) for x in range(u + 1)]
    masks = range(u + 1)
    strict = set()
    for a, b, x, y in product(masks, repeat=4):
        c, s, f = extensional(u, a, b, x, y)
        same = sets[a] == sets[b]
        restricted = all((i in sets[x]) == (i in sets[y]) for i in sets[a])
        every = sets[x] == sets[y]
        expected = (not same or restricted, not same or not sets[a] or every, not same or every)
        check((c, s, f) == expected, "extensional")
        strict.add((c, s, f))
    check((True, True, False) in strict and (True, False, False) in strict, "strict")
    witnesses = failures = 0
    for a, d in product(masks, repeat=2):
        # Each of 256 arbitrary designated Pi test families (not models of arithmetic).
        bits_passed = 0
        valid = []
        for p in masks:
            c1, c2, pos = conservative(a, d, p, u)
            want = not sets[a].intersection(sets[d]).issubset(sets[p]) or sets[a].issubset(sets[p])
            check(c1 == c2 == want and pos == bool(sets[a] - sets[d]), "polarities")
            if c1:
                bits_passed |= 1 << p
            valid.append(want)
        for family in range(1 << len(masks)):
            by_definition = all(valid[p] for p in masks if family & (1 << p))
            passes = le(family, bits_passed)
            check(passes == by_definition, "consequence-family")
            if family & 1 and a and passes:
                check(bool(sets[a].intersection(sets[d])), "bottom-test")
                if pos:
                    witnesses += 1
            failures += int(not passes)
    return len(masks) ** 4, len(masks) ** 2 * (1 << len(masks)), witnesses, failures


# Each entry replaces exactly one tagged production line; unchanged tests diagnose the mutation.
EDIT = [
    ("1 << i", "1 << ((i + 1) % N)"), ("1 << j", "1 << ((j + 1) % N)"),
    ("is not None", "is None"), ("bi, False, 0", "bi, True, 0"),
    ("or a.closed", "or False"), ("if b != a", "if b == a"),
    ("Q * i + j", "Q * i + (1 - j)"), ("a.history | delta", "delta"),
    ("True, a.history", "True, 0"), ("or b.closed", "or False"),
    ("if block != b", "if block == b"), ("a.members | b.members", "a.members"),
    ("a.history | b.history", "a.history"), ("members, False, history", "members, True, history"),
    ("v != word[k - 1]", "v == word[k - 1]"), ('"A" if v == "E"', '"E" if v == "E"'),
    ("k % 2 == 0", "k % 2 == 1"), ("pref[-1]", "pref[0]"),
    ("mat = last", "mat = flip(last)"), ("pref + mat", "mat + pref"),
    ('"EE"', '"AE"'), ('"E"', '"A"'), ('"EE"', '"AE"'),
    ("stages + trace + truth", "truth + trace + stages"), ("diag + b", "b + diag"),
    ("(a & b) == a", "(a & b) == b"), ("a == b", "a != b"),
    ("ri ^ rj", "ri | rj"), ("diff & a", "diff & (allw ^ a)"), ("or not a", "or bool(a)"),
    ("or not diff", "or not a or not diff"), ("universe ^ pi", "pi"), ("a & d", "a | d"),
    ("or le(a, pi)", "or le(pi, a)"), ("universe ^ d", "d"), ("universe ^ d", "d"),
]


def certificate_models():
    # Two tests, two possible worlds. The closing theory and all origin theories agree.
    w = 3
    cases = 0
    for t, x, y in product(range(4), repeat=3):
        for q in range(4):
            records = tuple(z for i, z in enumerate((x, y)) if q & (1 << i))
            finite = 0
            for z in records:
                finite |= z
            for v in (1, 2):
                check(bool(finite & v) == any(z & v for z in records), "finite-disjunction")
            refutes_all = all(t & z == 0 for z in records)
            closing_proof = (t & (w ^ finite)) == 0
            if closing_proof and refutes_all:
                check(t == 0, "closing-proof")
            for z in records:
                for d in range(4):
                    admission = le(z, d)
                    certificate = le(t & z, w ^ d)
                    if admission and certificate:
                        check(not (t & z), "admitted-test")
            cases += 1
    # A and B have equal axioms as elements, but their distinct codes are not identified by fiat.
    # Nonempty old histories on both sides; max(stage, merge) must retain the old witness.
    for x, y, left, right in product(range(4), repeat=4):
        truth = (x, y)
        def fired(mask):
            return any(mask & (1 << i) and bool(t) for i, t in enumerate(truth))
        joint = left | right
        check(fired(joint) == (fired(left) or fired(right)), "transport")
        cases += 1
    return cases


def child(path):
    flags = f"{sys.flags.dont_write_bytecode:d}:{sys.flags.no_site:d}:{sys.flags.optimize:d}"
    args = [sys.executable]
    if sys.flags.dont_write_bytecode:
        args.append("-B")
    if sys.flags.no_site:
        args.append("-S")
    if sys.flags.optimize:
        args.append("-" + "O" * sys.flags.optimize)
    args.extend([str(path), "--child", flags])
    return subprocess.run(args, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False)


def mutation_run():
    base = Path(__file__).read_bytes()
    check(b"\r" not in base and base.endswith(b"\n"), "source-lines")
    lines = base.decode("ascii").splitlines(True)
    ids = []
    reasons = []
    with tempfile.TemporaryDirectory() as tmp:
        runner = Path(tmp).joinpath("trial.py")
        runner.write_bytes(base)
        control = child(runner)
        check(control.returncode == 0 and control.stdout.startswith(b"PASS ") and not control.stderr, "control")
        for i, (old, new) in enumerate(EDIT, 1):
            tag = "# M%02d" % i
            where = [k for k, line in enumerate(lines) if line.rstrip().endswith(tag)]
            check(len(where) == 1, "site")
            at = where[0]
            check(lines[at].count(old) == 1, "edit")
            clone = lines[:]
            clone[at] = clone[at].replace(old, new, 1)
            payload = "".join(clone).encode("ascii")
            runner.write_bytes(payload)
            ids.append(hashlib.sha256(payload).hexdigest())
            ret = child(runner)
            if not (ret.returncode == 19 and ret.stdout.startswith(b"COUNTEREXAMPLE ") and not ret.stderr):
                raise Discrepancy("mutant-%02d:%d:%r:%r" % (i, ret.returncode, ret.stdout, ret.stderr))
            reasons.append(ret.stdout.decode("ascii").strip().split()[1])
    check(len(set(ids)) == len(EDIT), "unique")
    return len(ids), hashlib.sha256("".join(ids).encode("ascii")).hexdigest(), ",".join(reasons)


def main():
    if sys.argv[1:2] == ["--child"]:
        got = "%d:%d:%d" % (sys.flags.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)
        if len(sys.argv) != 3 or got != sys.argv[2]:
            return 72
    elif sys.argv[1:] not in ([], ["--mutate"]):
        return 64
    try:
        pre = prefixes()
        bl = booleans()
        cert = certificate_models()
        st = machine()
        print("PASS prefixes=%d ext=%d families=%d strong_with_bottom=%d nonconservative=%d"
              " certificates=%d states=%d edges=%d"
              % ((pre,) + bl + (cert,) + st))
        if sys.argv[1:] == ["--mutate"]:
            print("MUTATIONS killed=%d source_set_sha256=%s diagnoses=%s" % mutation_run())
    except Discrepancy as exc:
        print("COUNTEREXAMPLE", str(exc))
        return 19
    return 0


if __name__ == "__main__":
    sys.exit(main())
