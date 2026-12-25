import ast
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as F
from pathlib import Path


def need(ok, code):
    if not ok:
        print("FAIL:" + code)
        raise SystemExit(3)


def static(blob):
    need(blob.isascii() and blob.endswith(bytes([10])), "ASCII")
    need(13 not in blob and 0 not in blob, "LF")
    need(all(len(x) <= 115 for x in blob.splitlines()), "width")
    need(all(t not in blob for t in (bytes([47]), bytes([92]), bytes([42, 42]))), "bytes")
    tree = ast.parse(blob)
    forbidden = (ast.Assert, ast.Div, ast.FloorDiv, ast.Pow)
    need(not any(isinstance(n, forbidden) for n in ast.walk(tree)), "syntax")
    nums = [n.value for n in ast.walk(tree) if isinstance(n, ast.Constant)]
    need(not any(type(x) in (float, complex) for x in nums), "real")


def det_frac(mat):
    n = len(mat)
    if n == 0:
        return F(1)
    total = F(0)
    for j in range(n):
        sub = [row[:j] + row[j + 1:] for row in mat[1:]]
        term = mat[0][j] * det_frac(sub)  # m01
        total += -term if j % 2 else term  # m02
    return total


def mat_mul(a, b):
    n = len(a)
    return [[sum(a[i][k] * b[k][j] for k in range(n)) for j in range(n)] for i in range(n)]


def mat_trans(a):
    n = len(a)
    return [[a[j][i] for j in range(n)] for i in range(n)]


def welded_fox_and_balloon(over_arc, signs, tval):
    n = len(over_arc)
    fox = [[F(0)] * n for _ in range(n)]
    bal = [[F(0)] * n for _ in range(n)]
    for i in range(n):
        j = over_arc[i]
        eps = signs[i]
        z = F(1, tval) if eps == 1 else F(tval)  # m03
        # Fox row: x_{i+1} = y^{-eps} x_i y^{eps} -> z x_i + (1-z) x_j - x_{i+1} = 0
        fox[i][i] += z  # m04
        fox[i][j] += F(1) - z  # m05
        fox[i][(i + 1) % n] -= F(1)
        # Dual balloon matrix at t: B = C(t^{-1})^T up to unit scaling
        zi = F(tval) if eps == 1 else F(1, tval)  # m06
        bal[i][i] += zi
        bal[j][i] += F(1) - zi  # m07
        bal[(i + 1) % n][i] -= F(1)
    return fox, bal


def cyclic_collapse_count(n):
    certified = 0
    for over in itertools.product(range(n), repeat=n):
        parent = list(range(n))
        def find(x):
            while parent[x] != x:
                parent[x] = parent[parent[x]]
                x = parent[x]
            return x
        changed = True
        while changed:
            changed = False
            for i in range(n):
                a, b, c = find(i), find((i + 1) % n), find(over[i])
                if a != b and (c == a or c == b):  # m08
                    parent[b] = a
                    changed = True
        if len({find(i) for i in range(n)}) == 1:
            certified += 1
    return certified * (1 << n)  # m09


def tests():
    # Right-written semidirect product check: (g, A)(h, B) = (gh, h^{-1}.A + B)
    # Four-end conservation U' + O' = U + O and step conjugation check on GL(1,Q) action
    for y_act in (F(2), F(3), F(5)):
        for eps in (1, -1):
            u_in, o_in = F(7), F(11)
            act = F(1, y_act) if eps == 1 else y_act
            u_out = act * u_in
            o_out = o_in + u_in - u_out  # m10
            need(u_out + o_out == u_in + o_in, "conserve")
            # Left conjugation of (y, o_in) by P = (1, -u_in) for eps=+1 gives (y, o_out)
            if eps == 1:
                p_inv_o = o_in + u_in - act * u_in
                need(p_inv_o == o_out, "step")
    # 4-crossing non-palindromic witness: over=(2,0,0,2), signs=(+1,-1,+1,-1)
    # Delta_1(t) = t - 2, Delta_B(t) = 1 - 2t (inversion mandatory)
    over = (2, 0, 0, 2)
    signs = (1, -1, 1, -1)
    for tv in (F(2), F(3), F(5), F(7), F(11)):
        fox, bal = welded_fox_and_balloon(over, signs, tv)
        m_fox = det_frac([row[:3] for row in fox[:3]])
        m_bal = det_frac([row[:3] for row in bal[:3]])
        # At tv=2, Delta_1(2)=0 while Delta_B(2)=1-4=-3 != 0
        if tv == F(2):
            need(m_fox == 0 and m_bal != 0, "nonpal")
        else:
            fox_inv, _ = welded_fox_and_balloon(over, signs, F(1, tv))
            m_fox_inv = det_frac([row[:3] for row in fox_inv[:3]])
            need(m_bal == m_fox_inv, "duality")
    # Cyclic-group Wirtinger collapse counts for n = 1..4 (exact signed codes)
    counts = [cyclic_collapse_count(n) for n in (1, 2, 3, 4)]
    need(counts == [2, 16, 208, 3584], "collapse")  # m11


EDITS = [
    ("mat[0][j] * det_frac", "mat[0][j] + det_frac", "nonpal"),
    ("-term if", "term if", "nonpal"),
    ("eps == 1", "eps == -1", "nonpal"),
    ("fox[i][i] += z", "fox[i][i] += F(1)", "nonpal"),
    ("F(1) - z", "F(1) + z", "nonpal"),
    ("eps == 1", "eps == 0", "duality"),
    ("F(1) - zi", "F(1) + zi", "duality"),
    ("c == a or c == b", "c == a and c == b", "collapse"),
    ("1 << n", "1 << (n - 1)", "collapse"),
    ("o_in + u_in - u_out", "o_in + u_in + u_out", "conserve"),
    ("[2, 16, 208, 3584]", "[2, 16, 208, 3583]", "collapse"),
]


def mutate(source):
    with tempfile.TemporaryDirectory() as tmp:
        path = Path(tmp).joinpath("neg.py")
        for k, (old, new, code) in enumerate(EDITS, 1):
            suffix = "  # " + "m" + str(k).zfill(2)
            lines = [x for x in source.splitlines() if x.endswith(suffix)]
            need(len(lines) == 1 and lines[0].count(old) == 1, "anchor" + str(k))
            line = lines[0]
            mutant = source.replace(line, line.replace(old, new))
            path.write_bytes(mutant.encode("ascii"))
            for flags in ([], ["-O"]):
                cmd = [sys.executable, "-B", "-S"] + flags + [str(path), "leaf"]
                got = subprocess.run(cmd, capture_output=True)
                wanted = ("FAIL:" + code).encode("ascii") + bytes([10])
                need(got.returncode == 3 and got.stdout == wanted and not got.stderr, "escape" + str(k))


def main():
    sys.stdout.reconfigure(encoding="utf-8", errors="strict", newline=chr(10))
    sys.stderr.reconfigure(encoding="utf-8", errors="strict", newline=chr(10))
    src = Path(__file__).read_bytes()
    static(src)
    tests()
    if len(sys.argv) == 1:
        mutate(src.decode("ascii"))
        print("WELDED_HIGHER_LONGITUDE_BLANCHFIELD_VERIFIED mutations=11")


if __name__ == "__main__":
    main()
