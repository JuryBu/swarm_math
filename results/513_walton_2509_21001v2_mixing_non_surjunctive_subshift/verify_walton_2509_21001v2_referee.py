"""Finite, exact tests of an oriented-progression subshift. Run without arguments.

The default run physically mutates one mathematical line at a time and invokes
this interpreter on the resulting file, both normally and optimized. The core
uses zero-extended finite supports, not periodic wraparound. This is a bounded
regression test, not a proof of mixing, entropy, or theorems about all words.
"""
import ast
import itertools
import math
from pathlib import Path
import subprocess
import sys
import tempfile


def check(condition, label):
    if not condition:
        print("FAIL: " + label)
        raise SystemExit(3)


def translate(s, step):
    return frozenset(a + step for a in s)


def forward(x):
    l, c, r = x
    left = translate(l, 1)
    center = c
    right = translate(r, -1)
    return left, center, right


def inverse(x):
    l, c, r = x
    left = translate(l, -1)
    center = frozenset(c)
    right = translate(r, 1)
    return left, center, right


def at(x, i):
    return sum(1 << k for k in range(3) if i in x[k])


def supports(w, origin=0):
    return tuple(frozenset(origin + j for j, a in enumerate(w) if a & (1 << t)) for t in range(3))


def differences(x):
    l, c, r = x
    return {i - a for i in c for a in l if 2 * i - a in r}


def slow_diff(x):
    return {z - b for a, b, z in itertools.product(*x) if a + z == b + b}


def allowed(x, b):
    return not any(d >= b for d in differences(x))


def test_local():
    count = 0
    for w in itertools.product(range(8), repeat=3):
        x = supports(w, -1)
        d = differences(x)
        check(d == slow_diff(x), "signed equal spacing")
        y = forward(x)
        z = inverse(x)
        check(differences(y) == {t - 1 for t in d}, "one step down")
        check(differences(z) == {t + 1 for t in d}, "one step up")
        check(inverse(y) == x and forward(z) == x, "two inverses")
        shifted = tuple(translate(a, -1) for a in x)
        check(forward(shifted) == tuple(translate(a, -1) for a in y), "shift equivariance")
        for i in range(-3, 4):
            a, m, v = (at(x, j) for j in (i - 1, i, i + 1))
            check(at(y, i) == ((a & 1) | (m & 2) | (v & 4)), "forward local rule")
            check(at(z, i) == ((v & 1) | (m & 2) | (a & 4)), "inverse local rule")
        for b in range(-2, 3):
            good = not any(t >= b for t in slow_diff(x))
            check(allowed(x, b) == good == allowed(y, b - 1), "threshold")
            count += 1
    w = supports((7,))
    check(differences(w) == {0} and allowed(w, 1) and not allowed(w, 0), "strict image")
    return count


def thin_track(s):
    # The shortest window including m consecutive ones spans its extreme sites.
    a = sorted(s)
    for i in range(len(a)):
        for j in range(i, len(a)):
            span = a[j] - a[i] + 1
            number = j - i + 1
            if number * number > span:
                return False
    return True


def thin(x):
    return all(thin_track(s) for s in x)


def scan_thin(x):
    p = frozenset().union(*x)
    if not p:
        return True
    # A bad window can be trimmed to the extreme sites it contains.
    for start in range(min(p), max(p) + 1):
        for end in range(start, max(p) + 1):
            limit = math.isqrt(end + 1 - start)
            if any(sum(start <= i <= end for i in s) > limit for s in x):
                return False
    return True


def test_thin():
    count = 0
    for bits in itertools.product(range(2), repeat=8):
        one = supports(bits)[0]
        check(thin_track(one) == scan_thin((one,)), "window scanner")
        count += 1
    checks = ((0, 2, False), (0, 3, True), (1, 3, False), (-1, 2, True))
    for a, b, ok in checks:
        check(thin_track({a, b}) == ok, "square boundary")
    check(thin(supports((7,))), "separate rather than pooled")
    for w in itertools.product(range(8), repeat=3):
        x = supports(w)
        check(thin(x) == scan_thin(x), "three track window")
        check(thin(x) == thin(forward(x)) == thin(inverse(x)), "translated windows")
    return count


def gap_bound(m, n):
    return max(m, n)


def sparse_bound(m, n):
    return (m + n) ** 2


def joined(u, v, g):
    return u + (0,) * g + v


def test_glue():
    for m, n in itertools.product(range(1, 8), repeat=2):
        g = gap_bound(m, n)
        h = sparse_bound(m, n)
        check(g == max(m, n) and h == (m + n) * (m + n), "stated gap thresholds")
        for gap in (g, g + 1):
            a = set(range(m))
            b = set(range(m + gap, m + gap + n))
            for i, j, k in itertools.combinations(sorted(a | b), 3):
                if i in a and k in b:
                    check(j - i != k - j, "ordered cross-cluster positions")
        check(math.isqrt(h + 2) >= m + n, "window meeting both")
    count = 0
    words = [(i,) for i in range(8)] + list(itertools.product(range(8), repeat=2))
    props = {w: (slow_diff(supports(w)), scan_thin(supports(w))) for w in words}
    for u, v in itertools.product(words, repeat=2):
        g = gap_bound(len(u), len(v))
        w = joined(u, v, g)
        check(w == u + (0,) * max(len(u), len(v)) + v, "zero separator length")
        present = {d for d in differences(supports(w)) if d >= 0}
        within = {d for d in props[u][0] | props[v][0] if d >= 0}
        check(present == within, "no new forward crossings")
        for b in (0, 1):
            if not any(d >= b for d in props[u][0] | props[v][0]):
                check(allowed(supports(w), b), "legal join")
                count += 1
                if props[u][1] and props[v][1]:
                    h = sparse_bound(len(u), len(v))
                    x = supports(joined(u, v, h))
                    check(allowed(x, b) and thin(x), "sparse legal join")
    return count


def marker_word(k, m):
    return (1,) + (0,) * (k - 1) + (2,) + (0,) * (m - 1) + (4,)


def word_bound(n):
    q = math.isqrt(n)
    return sum(math.comb(n, i) for i in range(q + 1)) ** 3


def test_language():
    for k, m in itertools.product(range(1, 20), repeat=2):
        z = supports(marker_word(k, m))
        check(z == (frozenset({0}), frozenset({k}), frozenset({k + m})), "three labelled positions")
        check(thin(z) and allowed(z, 0) == (m != k) == allowed(z, 1), "finite followers")
    for n in range(1, 13):
        tracks = list(itertools.product(range(2), repeat=n))
        q = math.isqrt(n)
        mass = sum(sum(t) <= q for t in tracks)
        check(word_bound(n) == mass ** 3, "three independent word counts")
        check(word_bound(n) <= ((1 + q) * n ** q) ** 3, "subexponential envelope")
    for w in itertools.product((0, 1, 4, 5), repeat=4):
        check(allowed(supports(w), 0), "unrestricted free tracks")
    return 19 * 19


def pattern(z, t, scale):
    if t % scale:
        return -1
    return at(z, t // scale)


def patch(z, t, scale, offsets):
    return tuple(pattern(z, t + a, scale) for a in offsets)


def decoded(z, t, scale):
    middle = pattern(z, t, scale)
    if middle == -1:
        return -1
    a = pattern(z, t + scale, scale)
    b = pattern(z, t - scale, scale)
    return (a & 1) | (middle & 2) | (b & 4)


def test_patterns():
    # Finite phase mesh with offset 0 distinguished from the zero lattice label.
    z = supports((7, 0, 2, 5, 4, 3), -2)
    y = forward(z)
    count = 0
    for scale in (3, 4, 7):
        offsets = range(-2 * scale, 2 * scale + 1)
        for t in range(-3 * scale, 4 * scale):
            check(decoded(y, t, scale) == pattern(z, t, scale), "LD center from source patch")
            for s in range(-2 * scale, 2 * scale):
                if patch(z, t, scale, offsets) == patch(z, s, scale, offsets):
                    check((s - t) % scale == 0, "patch determines phase")
                count += 1
            if t % scale == 0:
                check(pattern(z, t, scale) == at(z, t // scale), "anchored lattice labels")
            if t % scale:
                check(pattern(z, t, scale) == -1, "void is not zero")
    return count


def retract(x):
    blocked = x[0] & x[1] & x[2]
    return tuple(s - blocked for s in x)


def test_retraction():
    count = 0
    for w in itertools.product(range(8), repeat=3):
        x = supports(w)
        h = retract(x)
        if allowed(x, 1):
            check(allowed(h, 0) and allowed(inverse(h), 1), "retraction into proper image")
            check(inverse(retract(forward(x))) == x, "surjective global left inverse")
            count += 1
        if allowed(x, 0):
            check(x == h, "retraction fixes image")
        check(not thin(x) or thin(h), "erasure preserves windows")
    check(retract(supports((7,))) == supports((0,)), "noninjective retraction")
    for d in range(-9, 10):
        x = (frozenset({-d}), frozenset({0}), frozenset({d}))
        check(allowed(x, d + 1) and not allowed(x, d), "strict consecutive levels")
    return count


def core():
    a = test_local()
    b = test_thin()
    c = test_glue()
    d = test_language()
    e = test_patterns()
    f = test_retraction()
    print("PASS thresholds=%d windows=%d joins=%d followers=%d phase_pairs=%d retracts=%d" % (a, b, c, d, e, f))


# Replace an actual implementation line (not an oracle or a recorded result).
# Mutants never change the harness, flags, expected answers or acceptance criteria.
CHANGES = [
    ("return frozenset(a + step for a in s)", "return frozenset(a - step for a in s)"),
    ("left = translate(l, 1)", "left = translate(l, 0)"),
    ("right = translate(r, -1)", "right = translate(r, 1)"),
    ("center = c", "center = translate(c, 1)"),
    ("left = translate(l, -1)", "left = translate(l, 1)"),
    ("center = frozenset(c)", "center = translate(c, -1)"),
    ("right = translate(r, 1)", "right = translate(r, 0)"),
    ("return left, center, right", "return right, center, left", 0),
    ("return left, center, right", "return left, right, center", 1),
    ("return {i - a for i in c for a in l if 2 * i - a in r}",
     "return {a - i for i in c for a in l if 2*i-a in r}"),
    ("return not any(d >= b for d in differences(x))", "return not any(d > b for d in differences(x))"),
    ("span = a[j] - a[i] + 1", "span = a[j] - a[i]"),
    ("number = j - i + 1", "number = j - i"),
    ("if number * number > span:", "if number * number >= span:"),
    ("return all(thin_track(s) for s in x)", "return thin_track(frozenset().union(*x))"),
    ("return all(thin_track(s) for s in x)", "return any(thin_track(s) for s in x)"),
    ("return max(m, n)", "return min(m, n)"),
    ("return (m + n) ** 2", "return m * m + n * n"),
    ("return u + (0,) * g + v", "return u + (0,) * (g-1) + v"),
    ("return u + (0,) * g + v", "return v + (0,) * g + u"),
    ("q = math.isqrt(n)", "q = math.isqrt(n-1)", 0),
    ("return sum(math.comb(n, i) for i in range(q + 1)) ** 3",
     "return sum(math.comb(n,i) for i in range(q)) ** 3"),
    ("return sum(math.comb(n, i) for i in range(q + 1)) ** 3",
     "return sum(math.comb(n,i) for i in range(q+1)) ** 2"),
    ("if t % scale:", "if not t % scale:", 0),
    ("return at(z, t // scale)", "return at(z, (t // scale) + 1)"),
    ("return -1", "return 0", 0),
    ("a = pattern(z, t + scale, scale)", "a = pattern(z, t - scale, scale)"),
    ("b = pattern(z, t - scale, scale)", "b = pattern(z, t + scale, scale)"),
    ("return (a & 1) | (middle & 2) | (b & 4)", "return (a & 4) | (middle & 2) | (b & 1)"),
    ("blocked = x[0] & x[1] & x[2]", "blocked = x[0] | x[1] | x[2]"),
    ("return tuple(s - blocked for s in x)", "return tuple(s | blocked for s in x)"),
    ("return (1,) + (0,) * (k - 1) + (2,) + (0,) * (m - 1) + (4,)",
     "return (1,) + (0,) * k + (2,) + (0,) * (m - 1) + (4,)"),
]


def physical(raw, rule):
    lines = raw.decode("ascii").splitlines()
    old, new = rule[:2]
    locations = [i for i, line in enumerate(lines) if line.strip() == old]
    if len(rule) == 2:
        check(len(locations) == 1, "mutation requires unique mathematical line: " + old)
    i = locations[rule[2] if len(rule) == 3 else 0]
    lines[i] = lines[i][:len(lines[i]) - len(lines[i].lstrip())] + new
    changed = ("\n".join(lines) + "\n").encode("ascii")
    diff = sum(a != b for a, b in zip(raw.splitlines(), changed.splitlines()))
    check(diff == 1 and raw.count(b"\n") == changed.count(b"\n"), "one physical line changed")
    return changed


def run_file(path, opt):
    command = [sys.executable, "-B", "-S"] + (["-O"] if opt else []) + [str(path), "--core"]
    return subprocess.run(command, capture_output=True, check=False)


def run():
    path = Path(__file__).resolve()
    raw = path.read_bytes()
    check(raw.endswith(b"\n") and b"\r" not in raw and max(raw) < 128, "ASCII LF")
    check(not raw.startswith(b"#!") and max(map(len, raw.splitlines())) <= 115, "source format")
    tree = ast.parse(raw)
    forbidden = (ast.Assert, ast.Div)
    check(not any(isinstance(t, forbidden) for t in ast.walk(tree)), "integer-only checks")
    check(not any(isinstance(t, ast.Constant) and isinstance(t.value, float) for t in ast.walk(tree)), "no float")
    first, other = (run_file(path, mode) for mode in (False, True))
    check(first.returncode == other.returncode == 0 and first.stderr == other.stderr == b"", "clean baseline")
    check(first.stdout.startswith(b"PASS ") and first.stdout == other.stdout, "baseline output invariance")
    print(first.stdout.decode("ascii").rstrip())
    with tempfile.TemporaryDirectory(prefix="subshift-check-") as folder:
        fingerprints = set()
        for n, rule in enumerate(CHANGES):
            changed = physical(raw, rule)
            check(changed not in fingerprints, "distinct mutation")
            fingerprints.add(changed)
            mutant = Path(folder).joinpath("variant_%02d.py" % (n+1))
            mutant.write_bytes(changed)
            check(mutant.read_bytes() == changed, "physical readback")
            failures = [run_file(mutant, mode) for mode in (False, True)]
            for res in failures:
                check(res.returncode == 3 and res.stdout.startswith(b"FAIL: ") and not res.stderr,
                      "mathematical mutation not rejected: " + rule[1])
            check(failures[0].stdout == failures[1].stdout, "both modes reject same proposition")
    print("Physical one-line mutants: %d/%d normal; %d/%d optimized." % ((len(CHANGES),) * 4))


if __name__ == "__main__":
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    if sys.argv[1:] == ["--core"]:
        core()
    elif not sys.argv[1:]:
        run()
    else:
        raise SystemExit(2)
