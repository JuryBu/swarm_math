"""Independent finite referee experiments. These checks do not model nonstandard well-foundedness."""
import ast
import hashlib
import itertools
from pathlib import Path
import subprocess
import sys
import tempfile


for stream in (sys.stdout, sys.stderr):
    stream.reconfigure(encoding="utf-8", errors="strict", newline="\n")


def need(test, name):
    if not test:
        raise ValueError(name)


# Natural-number masks for finite subsets; -1 is an UNUSED disjunct, not the empty finite set.
def below(p, q):
    return (p & q) == q


def accepts(a, x):
    return any(t >= 0 and below(x, t) for t in a)


def le(a, b):
    return all(t < 0 or accepts(b, t) for t in a)


def meet(p, a):
    return tuple(-1 if q < 0 else p | q for q in a)


def slot(f, p, base, neg, i, tagged):
    # neg is chronological. Base is periodically repeated to model an actual infinite list.
    for n in reversed(neg):
        if i % 2 == 0:
            i //= 2
        else:
            s = i // 2
            if s < len(f) and f[s] == n:
                return p
            return -1 if tagged else base[0]
    return base[i % len(base)]


def side(f, n, i, term):
    if term < 0:
        return "absent"
    if i % 2 and i // 2 < len(f) and f[i // 2] == n:
        return "positive"
    return "base"


def late(f, neg, n):
    return [(m, s) for m in neg for s in range(min(n, len(f))) if f[s] == m]


def carry(s, layers):
    return (2 * s + 1) << layers


def extensions(f, n, neg, trace):
    yield neg + (n,), trace + (0,)
    for s, value in enumerate(f):
        if value == n:
            yield neg, trace + (1, 2 * s + 1)


def decode(trace):
    bits = []
    i = 0
    while i < len(trace):
        if trace[i] == 0:
            bits.append(False)
            i += 1
        else:
            need(trace[i] == 1 and i + 1 < len(trace), "cut edge")
            need(trace[i + 1] % 2 == 1, "left join edge")
            bits.append(True)
            i += 2
    return tuple(bits)


def stage_limit(x, i):
    return x & ((1 << (i + 1)) - 1)


def failed(a, b, x):
    return accepts(a, x) and not accepts(b, x)


def build_round(p, b, t, u, v, j):
    # Encodes one bounded local prooftree. The outside scheduler supplies (i,j).
    if accepts(b[:t], p):
        return "close", (), ()
    if j >= len(u) or u[j] < 0 or not below(p, u[j]):
        return "pad", (((p,), (p,)),), ((1, p),)
    pu, pv = meet(p, u), meet(p, v)
    leaves = (((p,), pu), (pu, pv))
    next_states = tuple((h, r) for h, r in enumerate(pv) if r >= 0)
    return "expand", leaves, next_states


def model(x, relations):
    return all(not accepts(u, x) or accepts(v, x) for u, v in relations)


def route(schedule, t):
    return schedule[t % len(schedule)]


def next_phase(t, cap, period):
    return t + 1 if t + 1 < cap + period else cap


def kernel(b, relations):
    # Exact ultimately periodic finite quotient: after t >= len(b) bounded tests stabilize.
    schedule = tuple((i, j) for i, (u, v) in enumerate(relations) for j in range(max(1, len(u))))
    lim = len(b)
    period = len(schedule)
    graph = {}
    for t in range(lim + period):
        i, j = route(schedule, t)
        u, v = relations[i]
        for p in range(4):
            kind, leaves, nxt = build_round(p, b, t, u, v, j)
            tup = (p,)
            if kind == "close":
                need(any(q >= 0 and (q | p) == p for q in b[:t]), "early close")
            elif kind == "pad":
                need(not any(q >= 0 and (q | p) == p for q in b[:t]), "late close")
                need(j >= len(u) or u[j] < 0 or (u[j] | p) != p, "bad padding")
                need(leaves == ((tup, tup),) and nxt == ((1, p),), "padding ports")
            else:
                need(not any(q >= 0 and (q | p) == p for q in b[:t]), "late expand")
                need(j < len(u) and u[j] >= 0 and (u[j] | p) == p, "bad activation")
                cu, cv = [tuple(-1 if q < 0 else q | p for q in row) for row in (u, v)]
                need(leaves == ((tup, cu), (cu, cv)) and le(tup, cu), "two-leaf context")
                need(nxt == tuple((k, a) for k, a in enumerate(cv) if a != -1), "exact left ports")
                for h, q in nxt:
                    need((q | p) == q and (q | v[h]) == q, "stream step")
            w = next_phase(t, lim, period)
            graph[t, p] = tuple((w, q) for h, q in nxt)
    live = set(graph)
    while True:
        keep = {a for a in live if any(y in live for y in graph[a])}
        if live == keep:
            break
        live = keep
    # Traverse one lasso per surviving start; the analogous argument applies to every cycle.
    for p in range(4):
        want = any((p | x) == x and model(x, relations) and not accepts(b, x) for x in range(4))
        need(((0, p) in live) == want, "semantic counterpoint vs path")
        if want:
            seen, node = set(), (0, p)
            while node not in seen:
                seen.add(node)
                node = min(y for y in graph[node] if y in live)
            x = node[1]
            need(model(x, relations) and not accepts(b, x) and (p | x) == x, "lasso extraction")
    return len(graph)


def empty_open(code):
    return frozenset(x for x in () if accepts(code, x))


def back(code):
    return (0,)


def forward(code):
    return ()


def fresh(p):
    z = 1
    while p & z:
        z <<= 1
    return z


# END CORE
def free_tests():
    ex = [()] + [(a,) for a in range(-1, 4)] + list(itertools.product(range(-1, 4), repeat=2))
    def oracle(code):
        return {x for x in range(4) if any(y != -1 and (y | x) == x for y in code)}
    for a, b in itertools.product(ex, repeat=2):
        ao, bo = oracle(a), oracle(b)
        need(le(a, b) == (ao <= bo), "free order semantics")
        for x in range(4):
            need(failed(a, b, x) == (x in ao - bo), "failed-node truth set")
            if not failed(a, b, x):
                continue
            # Required child labels suffice even when the untagged source allows extra children.
            for mid in ((), (0,), (1, 2), (3, -1)):
                need(failed(a, mid, x) or failed(mid, b, x), "cut failed child")
            need(any(q != -1 and failed((q,), b, x) for q in a), "left join failed child")
            need(all(q == -1 or failed(a, (q,), x) for q in b), "right join failed child")
    return len(ex) ** 2


def range_tests():
    states = 0
    width = 4
    for k in range(width + 1):
        for f in itertools.permutations(range(width), k):
            # Domains beyond this finite injection may be extended into fresh values >= width.
            todo = [(0, (), ())]
            survivors = []
            while todo:
                n, neg, tr = todo.pop()
                states += 1
                ds = decode(tr)
                need(len(ds) == n and len(tr) <= 2 * n, "round decode")
                need(neg == tuple(h for h in range(n) if not ds[h]), "history decode")
                truth = set(f[:n]).intersection(neg)
                found = late(f, neg, n)
                need(set(found) == {(m, f.index(m)) for m in truth}, "closing test")
                # Full finite independent materialization of the D slots we inspect (including remote slots).
                for base, tagged in (((1, 2), False), ((0, 0), False), ((-1, 3), True), ((-1,), True)):
                    p = 0
                    size = 16 << len(neg)
                    row = [base[t % len(base)] for t in range(size)]
                    fill = -1 if tagged else base[0]
                    for m in neg:
                        row = [row[t >> 1] if not t & 1 else
                               (p if t >> 1 < len(f) and f[t >> 1] == m else fill) for t in range(size)]
                    for m, s in found:
                        age = len(neg) - neg.index(m) - 1
                        j = carry(s, age)
                        need(j == (2 * s + 1) * 2 ** age and row[j] == p, "late witness index")
                        need(slot(f, p, base, neg, j, tagged) == p, "late witness survives")
                    for j in range(12):
                        t = slot(f, p, base, neg, j, tagged)
                        need(t == row[j], "materialized history row")
                        d = slot(f, p, base, neg + (n,), j, tagged)
                        h = j >> 1
                        w = (j & 1) and h < len(f) and f[h] == n
                        expected = (p if w else fill) if j & 1 else row[h]
                        need(d == expected, "D live and filler tags")
                        typ = side(f, n, j, d)
                        need(typ == ("absent" if expected < 0 else "positive" if w else "base"), "side tag")
                        if typ == "base":
                            # Filler was in slot zero of b, even after copying.
                            old = h if j % 2 == 0 else 0
                            need(row[old] == d, "side axiom witness")
                if truth:
                    continue
                if n == width:
                    survivors.append(ds)
                else:
                    for new, path in extensions(f, n, neg, tr):
                        # Positive edge must exhibit an actual preimage, not merely a live equal label.
                        if len(path) == len(tr) + 2:
                            h = path[-1] >> 1
                            need(path[-2:] == (1, 2 * h + 1) and h < len(f) and f[h] == n, "positive witness")
                        todo.append((n + 1, new, path))
            need(survivors == [tuple(n in f for n in range(width))], "unique surviving guide")
    return states


def search_tests():
    codes = [(), (-1,), (0,), (1,), (2,), (3,), (-1, 2), (1, 1), (1, 2)]
    n = 0
    for b, u, v in itertools.product(codes, repeat=3):
        n += kernel(b, ((u, v),))
    for b in codes:
        for first in (((0,), (1,)), ((2,), (3,)), ((1, 2), (-1, 3)), ((0,), (1, 2))):
            for second in (((1,), (2,)), ((2,), (1,)), ((2,), ()), ((3,), (0,))):
                n += kernel(b, (first, second))
    # Check the finite schedule oracle independently of path acceptance (starving an identity is unobservable).
    seq = ((2, 3), (4, 7), (1, 8))
    need([route(seq, t) for t in range(10)] == list(seq) * 3 + [seq[0]], "schedule indexing")
    need([next_phase(t, 2, 3) for t in range(5)] == [1, 2, 3, 4, 2], "capped phases")
    for x in range(32):
        for i in range(6):
            z = stage_limit(x, i)
            need(z == sum(1 << j for j in range(i + 1) if x & (1 << j)), "point prefix support")
    # Smallest non-official raw stream: {1} (=mask 2) at stage 0. Horizon repair eventually recovers it.
    need(stage_limit(2, 0) == 0 and stage_limit(2, 1) == 2, "delayed generator")
    return n


def bottom_tests():
    codes = ((), (-1,), (0,), (2, 3), (-1, 0), (1, 1))
    for a in codes:
        need(forward(a) == () and back(a) == (0,), "constant code maps")
        for b in codes:
            need(empty_open(a) == empty_open(b) == frozenset(), "empty subspace inclusion")
            need(empty_open(forward(back(b))) == empty_open(b), "open round trip")
            need(back(forward(a)) in codes, "expression round trip modulo universal relation")
    # In the collapsed source every pair compares, independently of the syntax or operation chosen.
    # O(empty) is computed by restriction, not by asserting equality of raw open codes.
    for a, b in itertools.product(codes, repeat=2):
        disj = a + b
        conj = tuple(x | y for x in a if x >= 0 for y in b if y >= 0)
        need(empty_open(forward(disj)) == empty_open(a) | empty_open(b), "collapsed join")
        need(empty_open(forward(conj)) == empty_open(a) & empty_open(b), "collapsed meet")
        need(empty_open(forward(back(a))) == empty_open(a), "all representatives")
    count = 0
    for k in range(5):
        for a in itertools.product(range(1 << k), repeat=2):
            p = a[0]
            z = fresh(p)
            need(z > 0 and z & (z - 1) == 0 and not (z & p), "fresh generator")
            need(accepts(a, p) and not accepts((z,), p) and not le(a, (z,)), "no bottom after extension")
            need(le(((1 << k) - 1,), a), "finite fixed universe DOES have least")
            count += 1
    # If every positive Borel row must be nonempty, full valuation survives all implications.
    for a, b in itertools.product(range(4), repeat=2):
        need(model(3, (((a,), (b,)),)), "all-generators Borel obstruction")
    need(not any(model(x, (((0,), ()),)) for x in range(4)), "empty row in rank-two code")
    return count


GROUPS = (free_tests, range_tests, search_tests, bottom_tests)


def run(indices):
    return tuple(GROUPS[i]() for i in indices)


def digest(data):
    return hashlib.sha256(data).hexdigest()


def physical():
    path = Path(__file__).resolve()
    data = path.read_bytes()
    code = data.decode("ascii")
    core, rest = code.split("# END CORE\n", 1)
    need(b"\r" not in data and not data.startswith(b"#!") and data.endswith(b"\n"), "source encoding")
    need(max(map(len, data.splitlines())) <= 115, "width")
    tree = ast.parse(code)
    for a in ast.walk(tree):
        need(not isinstance(a, (ast.Assert, ast.Div)), "forbidden syntax")
        need(not isinstance(a, ast.Constant) or not isinstance(a.value, float), "float")
    with tempfile.TemporaryDirectory() as td:
        mfile = Path(td, "mutant.py")
        hashes = set()
        def child(file, opt, extra):
            cmd = [sys.executable, "-B", "-S"] + (["-O"] if opt else []) + [str(file)] + extra
            q = subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, timeout=120)
            need(q.stderr == b"", "child stderr")
            return q.returncode, q.stdout
        gold = child(path, False, [])
        need(gold[0] == 0 and gold == child(path, True, []), "baseline bytes")
        for i, (group, old, new) in enumerate(MUTATIONS):
            need(core.count(old) == 1, "ambiguous mutation site %s" % i)
            rendered = (core.replace(old, new, 1) + "# END CORE\n" + rest).encode("ascii")
            need(digest(rendered) not in hashes and rendered != data, "duplicate physical mutation")
            hashes.add(digest(rendered))
            mfile.write_bytes(rendered)
            flags = ["--probe", str(group)]
            normal = child(mfile, False, flags)
            need(normal[0] == 19 and normal[1].startswith(b"REJECT "), "surviving mutation %s" % i)
            need(normal == child(mfile, True, flags), "mismatched physical rejection")
    return "%d/%d normal+optimized; baseline-sha256=%s" % (len(hashes), len(MUTATIONS), digest(gold[1]))


MUTATIONS = (
    (0, "(p & q) == q", "(p & q) == p"),
    (0, "any(t >= 0 and", "all(t >= 0 and"),
    (0, "t >= 0 and below", "t > 0 and below"),
    (0, "all(t < 0 or", "any(t < 0 or"),
    (0, "or accepts(b, t)", "or accepts(a, t)"),
    (0, "return accepts(a, x) and not", "return accepts(a, x) and"),
    (1, "in reversed(neg)", "in neg"),
    (1, "if i % 2 == 0:", "if i % 2 != 0:"),
    (1, "i //= 2", "i //= 3"),
    (1, "s = i // 2", "s = i"),
    (1, "if s < len(f) and f[s] == n:", "if s < len(f) and f[s] != n:"),
    (1, "if tagged else base[0]", "if tagged else base[-1]"),
    (1, "base[i % len(base)]", "base[0]"),
    (1, "if term < 0:", "if term <= 0:"),
    (1, 'return "positive"', 'return "base"'),
    (1, "range(min(n, len(f)))", "range(min(max(0, n - 1), len(f)))"),
    (1, "(2 * s + 1) << layers", "(2 * s + 1) + layers"),
    (1, "yield neg + (n,),", "yield neg,"),
    (1, "if value == n:", "if value != n:"),
    (1, "trace + (1, 2 * s + 1)", "trace + (1, 2 * s)"),
    (1, "bits.append(False)", "bits.append(True)"),
    (2, "if accepts(b[:t], p):", "if accepts(b, p):"),
    (2, "not below(p, u[j])", "not below(u[j], p)"),
    (2, 'return "pad", (((p,), (p,)),), ((1, p),)', 'return "pad", (((p,), (p,)),), ((0, p),)'),
    (2, "p | q for q in a", "p & q for q in a"),
    (2, "if q < 0 else p | q", "if q <= 0 else p | q"),
    (2, "(pu, pv))", "(pv, pu))"),
    (2, "enumerate(pv) if r >= 0", "enumerate(pv) if r > 0"),
    (2, "schedule[t % len(schedule)]", "schedule[0]"),
    (2, "cap + period else cap", "cap + period else 0"),
    (2, "x & ((1 << (i + 1)) - 1)", "x & ((1 << i) - 1)"),
    (3, "x for x in ()", "x for x in (0,)"),
    (3, "return (0,)", "return (-1,)"),
    (3, "return ()", "return (0,)"),
    (3, "while p & z:", "while p & (z << 1):"),
)


def main(args):
    if args == ["--mutations"]:
        print("physical", physical())
    elif len(args) == 2 and args[0] == "--probe":
        print("probe", run([int(args[1])]))
    elif not args:
        print("free-pairs=%d range-states=%d scheduled-states=%d bottom-pairs=%d" % run(range(4)))
    else:
        raise ValueError("arguments")


if __name__ == "__main__":
    try:
        main(sys.argv[1:])
    except (ValueError, IndexError, TypeError, KeyError) as exc:
        print("REJECT", type(exc).__name__, str(exc))
        sys.exit(19)
