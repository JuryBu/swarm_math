import itertools
import math
import os
import pathlib
import subprocess
import sys
import tempfile


class Disagree(Exception):
    pass


def need(test, name):
    if not test:
        raise Disagree(name)


def word(table, p, w):
    for c in w:
        p = table[c][p]
    return p


def subset(rows, mask):
    value = 0
    while mask:
        bit = mask & -mask
        value |= rows[bit.bit_length() - 1]
        mask -= bit
    return value


def times(a, b):
    return tuple(subset(b, row) for row in a)


def power(a, n):
    out = tuple(1 << i for i in range(len(a)))
    while n:
        if n & 1:
            out = times(out, a)
        a = times(a, a)
        n >>= 1
    return out


def wheel(q):
    a = [1 << ((i + 1) % q) for i in range(q)]
    a[-1] |= 2
    return tuple(a)


def period(m):
    return math.lcm(*range(1, m + 1))


def family(q):
    s = q - 1
    h = s * s
    m = h + 2
    return h, m, period(m)


def members(q):
    h, m, step = family(q)
    a = wheel(q)
    one = (1,) + (0,) * (q - 1)
    vals = []
    for i, j in ((h + step, h + 1), (h, h + 1 + step)):
        vals.append(bool(times(times(power(a, i), one), power(a, j))[0] & 1))
    d = tuple(1 << min(i + 1, m) for i in range(m + 1))
    y = tuple(1 if i == m else 1 << m for i in range(m + 1))
    ends = []
    for i, j in ((h + step, h + 1), (h, h + 1 + step)):
        ends.append(times(times(power(d, i), y), power(d, j))[0])
    return vals, ends


def baserows(num, s):
    return tuple((num >> (j * s)) & ((1 << s) - 1) for j in range(s))


def unary(s):
    h, _, span = family(s + 1)
    count = 0
    for num in range(1 << (s * s)):
        rows = baserows(num, s)
        moves = [0] * (1 << s)
        for mask in range(1, len(moves)):
            bit = mask & -mask
            moves[mask] = moves[mask - bit] | rows[bit.bit_length() - 1]
        for j in range(s):
            track = []
            x = 1 << j
            while x not in track:
                track.append(x)
                x = moves[x]
            a = track.index(x)
            b = len(track) - a
            need(a <= h and period(s) % b == 0, "unary orbit")
            for k in (h, h + 1):
                need(track[a + (k - a) % b] == track[a + (k + span - a) % b], "unary period")
        count += 1
    return count


def funct(m):
    h = m - 2
    n = 0
    for a in itertools.product(range(m), repeat=m):
        vals = tuple(1 << v for v in a)
        pre = power(vals, h)
        post = power(vals, h + 1)
        shift = period(m)
        need(post == power(vals, h + 1 + shift), "suffix cycle")
        need(pre == power(vals, h + shift) or len(set(post)) == 1, "full chain")
        n += 1
    return n


def codes():
    return dict(zip("01#+-", ("00000", "00100", "01010", "01110", "10001")))


def enc(w):
    book = codes()
    return "".join(book[c] for c in w)


def scan_step(t, c, k):
    if t in ("+", "-"):
        return t
    if c in "+-":
        return c if t == k else -1
    if t == -2:
        return -2
    if c == "#":
        return 0 if t in (-1, k) else -2
    if t == -1:
        return -2
    if t == k:
        return k
    if t == k - 1 and c != "1":
        return -2
    return t + 1


def scan(w, k):
    t = -1
    for c in reversed(w):
        t = scan_step(t, c, k)
    return t


def bscan(bits, k, padded):
    data = bits[::-1]
    if padded:
        j = data.find("1")
        if j < 0:
            return None
        data = data[j + 1:]
    dec = {v: c for c, v in codes().items()}
    t = -1
    for i in range(0, len(data), 5):
        c = dec.get(data[i:i + 5])
        if c is None:
            return None
        t = scan_step(t, c, k)
    return t


def frames():
    z = "100101#"
    h = "010101#"
    w = "+" + h + "-" + h
    x = "+" + z + w
    y = "-" + z + w
    return z, h, w, x, y


def transfer():
    z, h, w, x, y = frames()
    u, v = w + y + x, w + x + y
    for t, want in ((u, "+"), (v, "-")):
        need(scan(t, 6) == want, "tag")
        for n in range(17):
            suffix = ("1" + "0" * (n - 1)) if n else ""
            need(bscan(enc(t) + suffix, 6, bool(n)) == want, "padding")
    n = 0
    for maps in itertools.product(itertools.product(range(2), repeat=2), repeat=5):
        tab = dict(zip("01#+-", maps))
        image = {word(tab, i, w) for i in range(2)}
        for p, q in itertools.product(range(2), repeat=2):
            for i in (p, q):
                need(word(tab, i, h) == word(tab, i, z), "joint substitute")
        for test in (w, "+" + h + w, "-" + h + w, x, y):
            need({word(tab, i, test) for i in image} == image, "return")
        need(all(word(tab, i, u) == word(tab, i, v) for i in range(2)), "group equality")
        n += 1
    return n


def depth(q):
    return q - 1


def dag(q):
    length = depth(q)
    words = ["".join(w) for w in itertools.product("01", repeat=length)]
    edges = list(itertools.combinations(range(q), 2))
    line = [edges.index((i, i + 1)) for i in range(length)]
    count = 1 << len(edges)
    proj = [tuple((a >> k) & 1 for k in line) for a in range(count)]
    masks = {}
    for x in set(proj):
        for y in set(proj):
            masks[x, y] = sum(1 << j for j, w in enumerate(words)
                              if all((y if c == "1" else x)[i] for i, c in enumerate(w)))
    occur = set()
    for x in proj:
        for y in proj:
            occur.add(masks[x, y])
    todo = {(i, j) for i in range(len(words)) for j in range(len(words))
            if any((a >> i) & 1 and not ((a >> j) & 1) for a in occur)}
    need(len(todo) == len(words) * (len(words) - 1), "dag support")
    for m in range(1, 5):
        for x, y in itertools.product(itertools.product(range(m), repeat=m), repeat=2):
            tab = dict(zip("01", (x, y)))
            endpoints = [word(tab, 0, w) for w in words]
            todo = {(i, j) for i, j in todo if endpoints[i] == endpoints[j]}
            if not todo:
                return m, count * count
    raise Disagree("dag maximum")


def small():
    need(word({"a": (1, 2, 0)}, 0, "aa") == 2, "word")
    need(subset((3, 4, 1), 3) == 7, "union")
    need(times((4, 2, 1), (2, 1, 4)) == (4, 1, 2), "product")
    need(power((2, 4, 1), 5) == (4, 1, 2), "power")
    need(power((2, 4, 1), 0) == (1, 2, 4), "neutral")
    need(wheel(3) == (2, 4, 3), "wheel")
    need(family(4) == (9, 11, 27720), "parameters")
    need(baserows(14, 2) == (2, 3), "rows")
    need(depth(4) == 3, "depth")
    need(members(2) == ([True, False], [4, 8]), "small family")
    need(scan("+100101#", 6) == "+", "positive")
    need(scan("-100101#", 6) == "-", "negative")
    need(scan("+010101#", 6) == -1, "wrong bit")
    need(scan("+10010#", 6) == -1, "short")
    need(scan("+100101##", 6) == -1, "empty chunk")
    need(scan("+100101", 6) == -1, "end")
    need(scan("+100101#--", 6) == "+", "empty frames")
    need(scan("+100101#-100101#", 6) == "-", "rightmost")
    need(scan("+100101#100101#", 6) == "+", "multi")
    need(scan("+100101#010101#", 6) == -1, "bad multi")
    need(scan("+1100101#", 6) == "+", "extra bit")
    need(scan("+100101#-1#", 6) == "+", "skip short")
    need(enc("01#+-") == "0000000100010100111010001", "spelling")
    need(bscan(enc("+100101#") + "1000", 6, True) == "+", "padded bits")
    need(bscan("000", 6, False) is None, "partial")
    need(frames()[1] == "010101#", "replacement")


def large():
    small()
    n = transfer()
    need(n == 1024, "tables")
    for q in range(2, 10):
        vals, ends = members(q)
        h, m, _ = family(q)
        need(vals == [True, False] and ends == [1 << (h + 1), 1 << m], "family")
    rows = [unary(s) for s in range(1, 5)]
    need(rows == [2, 16, 512, 65536], "relations")
    funcs = [funct(m) for m in range(2, 6)]
    need(funcs == [4, 27, 256, 3125], "functions")
    ds = [dag(q) for q in range(2, 6)]
    need(ds == [(2, 4), (2, 64), (2, 4096), (3, 1048576)], "dag")
    print("tables", n, "family 2..9", "relations", rows, "functions", funcs, "dag", ds)


def changes():
    return [
        ("p = table[c][p]", "p = table[c][0]"),
        ("value |= rows", "value &= rows"),
        ("mask -= bit", "mask = 0"),
        ("subset(b, row) for row in a", "subset(a, row) for row in b"),
        ("1 << i for i in range(len(a))", "1 for i in range(len(a))"),
        ("if n & 1:", "if not n & 1:"),
        ("a = times(a, a)", "a = tuple(a)"),
        ("n >>= 1", "n >>= 2"),
        ("((i + 1) % q)", "((i + 2) % q)"),
        ("a[-1] |= 2", "a[-1] |= 1"),
        ("range(1, m + 1)", "range(1, m)"),
        ("s = q - 1", "s = q"),
        ("h = s * s", "h = s + s"),
        ("m = h + 2", "m = h + 1"),
        ("(j * s)", "(j + s)"),
        ("return q - 1", "return q"),
        ("if i == m else", "if i != m else"),
        ("return c if t == k else -1", "return c if t >= 0 else -1"),
        ("t in (-1, k)", "t in (-1, 0, k)"),
        ("if t == k - 1 and", "if t == k - 2 and"),
        ('and c != "1":', 'and c != "0":'),
        ('return t + 1', 'return t'),
        ('for c in reversed(w):', 'for c in w:'),
        ('data[j + 1:]', 'data[j:]'),
        ('"01110", "10001"', '"10001", "01110"'),
        ('h = "010101#"', 'h = "110101#"'),
    ]


def run(path, opt, action):
    flags = ["-B", "-S"] + (["-O"] if opt else [])
    proc = subprocess.run([sys.executable] + flags + [str(path), action], capture_output=True, timeout=120)
    need(proc.stderr == b"", "stderr")
    return proc.returncode, proc.stdout


def physical():
    path = pathlib.Path(__file__)
    source = path.read_bytes().decode("ascii")
    body, tail = source.split("def changes():", 1)
    a = run(path, False, "all")
    b = run(path, True, "all")
    need(a == b and a[0] == 0, "baseline")
    with tempfile.TemporaryDirectory() as tmp:
        for i, (old, new) in enumerate(changes()):
            need(body.count(old) == 1, "unique " + str(i))
            child = pathlib.Path(tmp).joinpath("change" + str(i) + ".py")
            child.write_bytes((body.replace(old, new) + "def changes():" + tail).encode("ascii"))
            a0 = run(child, False, "small")
            b0 = run(child, True, "small")
            need(a0 == b0 and a0[0] == 7 and a0[1].startswith(b"NO "), "survived " + str(i))
    sys.stdout.buffer.write(a[1])
    print("physical", len(changes()), "both modes; byte match; stderr empty")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    mode = sys.argv[1:] or ["physical"]
    try:
        {"all": large, "small": small, "physical": physical}[mode[0]]()
    except Disagree as e:
        print("NO", str(e))
        return 7
    return 0


if __name__ == "__main__":
    sys.exit(main())
