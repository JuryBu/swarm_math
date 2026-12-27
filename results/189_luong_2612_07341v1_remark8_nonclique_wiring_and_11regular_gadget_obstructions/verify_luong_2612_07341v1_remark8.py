"""Exact bitmask verification for Luong hexagon:2612.07341v1 non-clique wiring and 11-regular obstructions."""
import subprocess
import sys
import tempfile
from itertools import combinations, product
from pathlib import Path


def equal(x, y, label):
    if x != y:
        raise ValueError("FAIL " + label)


def edge(g, u, v):
    g[u] |= 1 << v
    g[v] |= 1 << u


def clique(g, vs):
    for a, b in combinations(vs, 2):
        edge(g, a, b)


def cds(g, pick):
    mask = sum(1 << i for i in pick)
    reach = 1 << pick[0]
    touch = mask
    for i in pick:
        touch |= g[i]
    if touch != (1 << len(g)) - 1:
        return False
    while True:
        old = reach
        for i in pick:
            if reach & (1 << i):
                reach |= g[i] & mask
        if old == reach:
            return reach == mask


def first(g, root, limit):
    for k in range(1, limit + 1):
        for vs in combinations(range(len(g)), k):
            if (root is None or root in vs) and cds(g, vs):
                return k
    return None


def gadget():
    g = [0] * 20
    groups = [range(3), range(3, 8), range(8, 12), range(12, 16), range(16, 20)]
    for group in groups:
        clique(g, group)
    for u in groups[1]:
        edge(g, 1, u)
        edge(g, 2, u)
    for u in groups[2]:
        edge(g, 1, u)
    for u in groups[3]:
        edge(g, 2, u)
    masks = [15, 15, 1, 8, 6] + [1, 2, 4, 8] * 2
    for a, b in combinations(groups[1:4], 2):
        for u, v in product(a, b):
            if masks[u - 3] & masks[v - 3]:
                edge(g, u, v)
    for u in range(3, 16):
        for i in range(4):
            if not (masks[u - 3] & (1 << i)):
                edge(g, u, 16 + i)
    return g


def wired(p, l):
    stride = p + 2
    g = [0] * (l * stride)
    for b in range(l):
        t = b * stride
        for j in range(p):
            edge(g, t + j, t + p)
        edge(g, t + p, t + p + 1)
    if l == 2:
        for j in range(p):
            edge(g, j, stride + j)
    else:
        for b in range(l):
            edge(g, b * stride + 1, ((b + 1) % l) * stride)
    return g


def envelope(w):
    miss = w - 12
    return max(0, miss) * max(0, miss - 2)


def parity(w, p):
    return (11 * (w - 1) + p) % 2


def eg(ds, k):
    v = sorted(ds, reverse=True)
    return k * (k - 1) + sum(min(k, x) for x in v[k:]) - sum(v[:k])


def suite():
    g = gadget()
    equal([bin(x).count("1") for x in g], [2, 11, 11, 14, 14, 11, 11, 12] + [11] * 12, "degrees")
    equal(first(g, 0, 4), None, "no four")
    equal(cds(g, (0, 1, 2, 5, 6)), True, "five")
    for p, l in [(2, 2), (3, 2), (4, 2), (2, 3)]:
        h = wired(p, l)
        equal(h[p + 1], 1 << p, "leaf interior only")
        equal(first(h, None, 3 * l - 2), 3 * l - 2, "wiring")
    equal([envelope(w) for w in range(12, 18)], [0, 0, 0, 3, 8, 15], "cover budget")
    equal(parity(20, 2), 1, "even order")
    equal(parity(20, 3), 0, "third portal")
    equal([eg(v, 2) for v in ((3, 3, 1, 1), (4, 3, 1), (3, 3, 2))], [-2, -4, -2], "EG deletion")
    ds = [11] * 19 + [3]
    equal(min(eg(ds, k) for k in range(1, 21)) >= 0, True, "degree only")


# MUTATION TABLE
def mutations():
    return [
        ("g[v] |= 1 << u", "g[v] |= 1 << v"),
        ("touch |= g[i]", "touch &= g[i]"),
        ("reach |= g[i] & mask", "reach |= g[i] | mask"),
        ("return reach == mask", "return reach != mask"),
        ("15, 15, 1, 8, 6", "15, 15, 1, 8, 5"),
        ("masks[u - 3] & masks[v - 3]", "masks[u - 3] | masks[v - 3]"),
        ("if not (masks", "if (masks"),
        ("edge(g, 2, u)", "edge(g, 1, u)", 2),
        ("edge(g, t + j, t + p)", "edge(g, t, t + p)"),
        ("edge(g, t + p, t + p + 1)", "edge(g, t, t + p + 1)"),
        ("miss = w - 12", "miss = w - 11"),
        ("miss - 2", "miss - 1"),
        ("11 * (w - 1) + p", "11 * w + p"),
        ("sum(min(k, x)", "sum(max(k, x)"),
        ("k * (k - 1) + sum", "k * k + sum"),
    ]


def physical():
    raw = Path(__file__).read_bytes()
    equal(raw.isascii() and chr(13).encode() not in raw and raw.endswith(bytes([10])), True, "ascii-lf")
    source = raw.decode("ascii")
    equal(max(map(len, source.splitlines())) <= 115, True, "line-width")
    for bad in (chr(47), chr(92), chr(42) * 2, ".bit" + "_count(", "as" + "sert "):
        equal(bad not in source, True, "forbidden")
    head, tail = source.split("# MUTATION TABLE", 1)
    mods = mutations()
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as td:
        file = Path(td).joinpath("variant.py")
        for item in mods:
            old, new = item[:2]
            cnt = item[2] if len(item) == 3 else 1
            equal(head.count(old), cnt, "mutation target " + old)
            src = head.replace(old, new, 1) + "# MUTATION TABLE" + tail
            file.write_bytes(src.encode("ascii"))
            p = subprocess.run([sys.executable, *flags, str(file), "child"], capture_output=True, timeout=10)
            equal((p.returncode, p.stdout, p.stderr.startswith(b"FAIL ")), (1, b"", True), "survivor " + old)
    return len(mods)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    try:
        suite()
        if sys.argv[1:] != ["child"]:
            n = physical()
            print("DIR189_LUONG_REMARK8_VERIFIED mutants=" + str(n))
    except ValueError as ex:
        print(ex, file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
