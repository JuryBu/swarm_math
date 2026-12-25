import itertools as it
from pathlib import Path
from subprocess import run
import sys
from tempfile import TemporaryDirectory


def need(flag):
    if not flag:
        raise ValueError("mathematical check")


def build_family(a):
    labels = [-1] + [i for i in range(3) for j in range(a)]
    ans = [set() for z in labels]
    for i, j in it.combinations(range(len(labels)), 2):
        s, t = labels[i], labels[j]
        if s == -1:
            yes = t != 2
        else:
            yes = s == t or t == 2
        if yes:
            ans[i].add(j)
            ans[j].add(i)
    return ans


def connected(adj, removed):
    left = set(range(len(adj))) - set(removed)
    if not left:
        return True
    seen = {min(left)}
    todo = list(seen)
    while todo:
        nxt = (adj[todo.pop()] & left) - seen
        seen.update(nxt)
        todo.extend(nxt)
    return seen == left


def verify_all():
    for a in (2, 6, 14, 18):
        g = build_family(a)
        n = 3 * a + 1
        need(len(g) == n and min(map(len, g)) == 2 * a)
        need(sum(map(len, g)) == 7 * a * a + a)
        need((sum(map(len, g)) - 6 * n) % 12 == 0)
        need(not connected(g, [0] + list(range(2 * a + 1, n))))
        need(connected(g, range(2 * a + 1, n)))
    g2 = build_family(2)
    for size in range(3):
        for cut in it.combinations(range(7), size):
            need(connected(g2, cut))
    dirs = [(1, 0), (0, 1), (2, 1), (2, 0), (0, 2), (1, 2)]
    faces = []
    darts = {(i, j, d) for i, j in it.product(range(3), repeat=2) for d in range(6)}
    while darts:
        start = min(darts)
        i, j, d = start
        length = 0
        while (i, j, d) in darts:
            darts.remove((i, j, d))
            u, v = dirs[d]
            i, j = (i + u) % 3, (j + v) % 3
            d = (d + 4) % 6
            length += 1
        need((i, j, d) == start)
        faces.append(length)
    need(faces == [3] * 18)
    for b in (6, 12, 18, 24):
        r = (b >> 1) - 1
        cross = b * b
        inside = b * r
        need(cross > 2 * inside and (inside + cross) % 6 == 0)


# mutation catalogue
def mutations():
    return [
        ("t != 2", "t == 2"),
        ("s == t or t == 2", "s == t and t == 2"),
        ("ans[j].add(i)", "ans[j].add(j)"),
        (" - set(removed)", " & set(removed)"),
        ("return seen == left", "return seen != left"),
        ("(d + 4) % 6", "(d + 3) % 6"),
        ("(2, 1), (2, 0)", "(1, 1), (2, 0)"),
        ("(b >> 1) - 1", "(b >> 1) + 1"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if len(sys.argv) == 2 and sys.argv[1] == "--child":
        try:
            verify_all()
        except ValueError as exc:
            if str(exc) != "mathematical check":
                raise
            print("REJECT")
            return 23
        return 0
    verify_all()
    src = Path(__file__).read_bytes().decode("ascii")
    head, sep, tail = src.partition("# mutation catalogue")
    need(bool(sep))
    jobs = mutations()
    with TemporaryDirectory() as tmp:
        dst = Path(tmp).joinpath("variant.py")
        for old, new in jobs:
            need(head.count(old) == 1)
            code = head.replace(old, new) + sep + tail
            compile(code, "variant", "exec")
            dst.write_bytes(code.encode("ascii"))
            for opt in ([], ["-O"]):
                args = [sys.executable, "-B", "-S"] + opt + [str(dst), "--child"]
                res = run(args, capture_output=True, timeout=20)
                if res.returncode != 23 or res.stderr or res.stdout != ("REJECT" + chr(10)).encode("ascii"):
                    print("SURVIVED", old, opt, res.returncode)
                    return 1
    print("ULRIGG_METZGER_2612_38167_VERIFIED MUTANTS_KILLED=" + str(len(jobs)))
    return 0


if __name__ == "__main__":
    sys.exit(main())
