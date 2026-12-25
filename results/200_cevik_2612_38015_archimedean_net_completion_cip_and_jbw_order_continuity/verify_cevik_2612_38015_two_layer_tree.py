import ast
import itertools
import os
import subprocess
import sys
import tempfile
from pathlib import Path


def ck(ok, label):
    if not ok:
        raise ValueError("CERT:" + label)


def dist(p, q, a_map, u):
    m1, i1 = p
    m2, i2 = q
    if p == q:
        return 0
    if m1 == m2:
        return m1 * (a_map[i1] + a_map[i2])
    return m1 * a_map[i1] + m2 * a_map[i2] + divmod(u, m1)[0] + divmod(u, m2)[0]


def verify_tree_metric():
    u = 720
    a_vals = {1: 120, 2: 60, 3: 30, 4: 15}
    pts = [(m, i) for m in (1, 2, 3, 4, 5, 6) for i in (1, 2, 3, 4)]
    for p in pts:
        ck(dist(p, p, a_vals, u) == 0, "diag")
    for p, q in itertools.combinations(pts, 2):
        d_pq = dist(p, q, a_vals, u)
        ck(d_pq > 0 and d_pq == dist(q, p, a_vals, u), "sympos")
    for p, q, r in itertools.product(pts[:12], repeat=3):
        ck(dist(p, q, a_vals, u) <= dist(p, r, a_vals, u) + dist(r, q, a_vals, u), "tri")
    for i, j in itertools.combinations(range(1, 9), 2):
        den = i * j
        wi, wj = j, i
        li, lj = i * den, j * den
        cross = li + wi + wj + lj
        ck(cross - (li + wi) == wj + lj and wi * i == den == wj * j, "twolayer")
        ck((li + lj) * i >= i * i * den and min(wi, wj) == i, "layerscale")
    p_minus_w = ((1, -1), (-1, 1))
    w_mat = ((0, 1), (1, -1))
    ck(p_minus_w[0][0] + p_minus_w[1][1] == 2, "peirce-tr")
    ck(p_minus_w[0][0] * p_minus_w[1][1] - p_minus_w[0][1] * p_minus_w[1][0] == 0, "peirce-psd")
    ck(w_mat[0][0] * w_mat[1][1] - w_mat[0][1] * w_mat[1][0] == -1, "peirce-neg")


def anchors():
    return [
        ("m1 * (a_map[i1] +", " a_map[i2])", "m1 * (a_map[i1] - a_map[i2])"),
        ("divmod(u, m1)[0] +", " divmod(u, m2)[0]", "divmod(u, m1)[0] - divmod(u, m2)[0]"),
        ("wi, wj = ", "j, i", "wi, wj = i, j"),
        ("cross = li + wi", " + wj + lj", "cross = li + wi - wj + lj"),
        ("min(wi, wj) ==", " i", "min(wi, wj) == j"),
        ("p_minus_w = ((1, -1),", " (-1, 1))", "p_minus_w = ((1, -1), (-1, 2))"),
        ("w_mat = ((0, 1),", " (1, -1))", "w_mat = ((2, 1), (1, 1))"),
        ("d_pq > 0 and", " d_pq == dist(q, p, a_vals, u)", "d_pq < 0 and d_pq == dist(q, p, a_vals, u)"),
    ]


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", newline=chr(10))
    if sys.argv[1:] == ["probe"]:
        verify_tree_metric()
        print("CEVIK_2612_38015_TWO_LAYER_TREE_AND_PEIRCE_OK")
        return
    ck(not sys.argv[1:], "args")
    src = Path(__file__).read_bytes()
    ck(src.isascii() and not any(c in src for c in (13, 47, 92)) and bytes([42, 42]) not in src, "ascii")
    code = src.decode("ascii")
    ck(max(map(len, code.splitlines())) <= 115 and src.endswith(bytes([10])), "lines")
    ck(not any(isinstance(n, ast.Assert) for n in ast.walk(ast.parse(code))), "ast")
    cand = anchors()
    seen = set()
    base = []
    with tempfile.TemporaryDirectory() as wd:
        child = Path(wd).joinpath("spec.py")
        child.write_bytes(src)
        for opt in ([], ["-O"]):
            p = subprocess.run([sys.executable] + opt + [os.fspath(child), "probe"], capture_output=True)
            ck(p.returncode == 0 and not p.stderr, "baseline")
            base.append(p.stdout)
        ck(base[0] == base[1], "modes")
        for a, b, rep in cand:
            old = a + b
            ck(code.count(old) == 1 and old not in seen, "anchor")
            seen.add(old)
            changed = code.replace(old, rep, 1)
            ast.parse(changed)
            child.write_bytes(changed.encode("ascii"))
            for opt in ([], ["-O"]):
                p = subprocess.run([sys.executable] + opt + [os.fspath(child), "probe"], capture_output=True)
                ck(p.returncode != 0 and b"ValueError: CERT:" in p.stderr and not p.stdout, "survived")
    print(base[0].decode("ascii").strip())
    print("CEVIK_MUTANTS=" + str(len(seen)) + " BOTH_MODES=PASS")


if __name__ == "__main__":
    main()
