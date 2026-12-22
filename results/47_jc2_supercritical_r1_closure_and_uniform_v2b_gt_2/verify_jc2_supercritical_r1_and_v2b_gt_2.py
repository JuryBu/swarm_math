import ast
import hashlib
import json
import sys
from fractions import Fraction as F
from math import isqrt
from pathlib import Path


class CheckError(RuntimeError):
    pass


# BEGIN CORE
def tri(T, end):
    P = [F(-1)]
    for n in range(1, end+1):
        value = 3*int(n == 1) - 3*T[n]
        for i in range(1, n):
            value += (n-1)*P[i]*P[n-i] + 6*T[i]*P[n-i] - 3*T[i]*T[n-i]
        P.append(F(value, 2*n-1))
    return P


def original(P, T, n):
    d = len(P)-1
    total = (P[n]-3*T[n] if n <= d else 0) - 3*int(n == 1)
    for i in range(max(0, n-d), min(n, d)+1):
        j = n-i
        total += (1-n)*P[i]*P[j] - 6*T[i]*P[j] + 3*T[i]*T[j]
    return total


def valuation(x):
    if not x:
        return 1000000
    a, b = abs(x.numerator), x.denominator
    return (a & -a).bit_length() - (b & -b).bit_length()


def pmul(a, b):
    p = 0
    while b:
        if b & 1:
            p ^= a
        a <<= 1
        b >>= 1
    return p


def select(a, r, m):
    return sum(1 << i for i in range(r, a.bit_length(), m) if (a >> i) & 1)


def deep(q, R):
    d = 2*q+1
    S = sum(1 << (1 << k) for k in range(1, d.bit_length()) if (1 << k) < d)
    a = select(R, 1, 4)
    b = select(R, 3, 4)
    cap = (1 << d)-1
    if (a ^ pmul(R, S)) & cap:
        return False
    if (a >> d) != (int(q % 2 == 0)*(R >> d)):
        return False
    return (pmul(a, b) & ~(1 << (4*q))) == 0
# END CORE


def check(ok, msg):
    if not ok:
        raise CheckError(msg)


def check_bitseq(nums):
    check(all(F(x).denominator % 2 for x in nums), "nonintegral residue")
    return sum((F(x).numerator % 2) << i for i, x in enumerate(nums))


def test_all(api):
    solve, orig, val, mul, pick, face = [api[k] for k in ("tri", "original", "valuation", "pmul", "select", "deep")]
    check([val(F(a, b)) for a, b in ((0, 1), (24, 5), (-3, 8), (25, 9))] == [1000000, 3, -3, 0], "valuation")
    for a in range(1, 28):
        for b in range(1, 20):
            p = sum((sum(((a >> j) & 1)*((b >> (i-j)) & 1) for j in range(i+1)) % 2) << i for i in range(10))
            check(mul(a, b) == p, "product")
        for m in (2, 4):
            for r in range(m):
                ref = sum((a & (1 << i)) for i in range(7) if i % m == r)
                check(pick(a, r, m) == ref, "projection")
    for q in range(2, 13):
        d = 2*q+1
        for seed in range(4):
            T = [F(0)]*(d+1)
            for i in range(q, d+1):
                T[i] = F(3*i+seed, 2 if i % 2 else 1)
            T[2*q] = 0
            trap = solve(T, 2*q)
            check(all(orig(trap, T[:2*q+1], n) == 0 for n in range(2*q+1)), "triangular original")
            hroot = isqrt(12*(q+1))
            g = F(1+2*int(q % 2 == 0))
            lam = F(2)
            if hroot*hroot == 12*(q+1):
                g = F(-3+hroot, 2*d-1)
                lam = F(3*(g-1), (2-2*d)*g-3)
                check((1-2*d)*g*g-6*g+3 == 0, "exact top")
            T[2*q] = F(trap[2*q], lam+F(3, 4*q-1))
            P = solve(T, 2*q) + [g*T[d]]
            check(P[2*q] == lam*T[2*q], "subtop")
            R = check_bitseq([2*x for x in P])
            check(R == check_bitseq([2*x for x in T]) and pick(R, 0, 2) == 0, "common odd support")
            G = [1+(i+1)*x if i == 0 else (i+1)*x for i, x in enumerate(P)]
            U = check_bitseq([x-y for x, y in zip(T, P)])
            X = pick(check_bitseq(G), 0, 2)
            a = pick(R, 1, 4)
            S = sum(1 << (1 << k) for k in range(1, d.bit_length()) if (1 << k) < d)
            h = int(q % 4 == 1)*((R >> q) & 1)
            we = 1 ^ S ^ (h << (2*q))
            check(pick(U, 0, 2) == we and (X >> (2*q)) == 0, "response including quadratic")
            low = (1 << d)-1
            check((pick(U, 1, 2) & low) == ((2 ^ mul(R, S)) & low), "odd response")
            check((U >> d) == int(q % 2 == 0)*(R >> d), "top difference")
            check(check_bitseq(G) == (X ^ a), "G derivative")
            residual = check_bitseq([orig(P, T, n) for n in range(2*d+1)])
            odderr = pick(U, 1, 2) ^ 2 ^ mul(R, X)
            evenerr = mul(R, a) ^ mul(mul(R, X), mul(R, X)) ^ mul(S, S) ^ S ^ 4 ^ (h << (2*q)) ^ (h << (4*q))
            check(pick(residual, 1, 2) == odderr, "original odd rows")
            check(pick(residual, 0, 2) == (evenerr ^ mul(odderr, odderr)), "original even rows")
        indices = [i for i in range(q, d+1) if i % 2]
        for mask in range(1, 1 << len(indices)):
            I = tuple(x for k, x in enumerate(indices) if (mask >> k) & 1)
            R = sum(1 << x for x in I)
            expect = I == (d,) if q % 2 else I in ((d,), (d-2,), (d-2, d))
            check(face(q, R) == expect, "deep survivor family")
    # Calibrate all bits in F4, NOT just Frobenius fixed constants.
    for R0, R1, X0, X1 in [(10, 32, 4, 16), (40, 8, 16, 4), (0, 32, 0, 4)]:
        def fp(a, b):
            x, y = a
            z, w = b
            s = mul(y, w)
            return (mul(x, z)^s, mul(x, w)^mul(y, z)^s)
        R, X = (R0, R1), (X0, X1)
        A = (pick(R0, 1, 4), pick(R1, 1, 4))
        B = (R0 ^ A[0], R1 ^ A[1])
        left = fp(R, A)
        right = fp(A, B)
        check(tuple(pick(t, 0, 4) for t in left) == right, "F4 degree zero class")
        rx = fp(R, X)
        sq = fp(rx, rx)
        aa = fp(A, A)
        check(tuple(pick(t, 2, 4) ^ s for t, s in zip(left, sq)) == tuple(t ^ s for t, s in zip(aa, sq)), "F4 degree two class")
    for b in (0, 8, -24):
        N = 66
        T = [F(0)]*(N+1)
        T[1] = F(b)
        C = solve(T, N)
        check(all(orig(C, T, n) == 0 for n in range(N+1)), "nonzero bottom original")
        check(all((val(C[i]) == 0) == (i & (i-1) == 0) for i in range(1, N+1)), "powers in base")
        for k in (4, 8, 16, 32, 64):
            check(val(C[k+2]) == 1 and val(C[k+1]) >= 2, "base leakage")
        for j in (5, 9, 12, 18):
            TT = T[:]
            TT[j] = 1
            P = solve(TT, 2*j)
            for i in range(j+1, 2*j):
                diff = P[i]-C[i]
                check(val(diff) >= 1+(i % 2 == 0), "shift parity")
                check((F(diff, 2).numerator % 2) == (i*C[i-j].numerator % 2), "first shift digit")
            Tm = T[:]
            Tm[j] = -1
            M = solve(Tm, 2*j)
            H = F(P[2*j]+M[2*j]-2*C[2*j], 2)
            check(H == F(-6*(j+1), (2*j-1)*(4*j-1)), "diagonal response")


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = Path(__file__).read_bytes()
    src = raw.decode("utf-8")
    check(raw.endswith(b"\n") and b"\r" not in raw and not raw.startswith(bytes([239, 187, 191])), "source bytes")
    check(max(map(len, raw.splitlines())) <= 240, "line length")
    module = ast.parse(src, feature_version=9)
    for n in ast.walk(module):
        check(not isinstance(n, (ast.Assert, ast.Div)) and type(n).__name__ != "Match", "AST")
        check(not isinstance(n, ast.Constant) or not isinstance(n.value, float), "no float")
        check(not isinstance(n, ast.Attribute) or n.attr != "bit_count", "3.9 API")
        check(not isinstance(n, ast.BinOp) or not isinstance(n.op, ast.Pow) or not isinstance(n.right, ast.UnaryOp), "power")
    muts = {
        "tri": [("3*i" + "nt(n == 1) - 3*T[n]", "3*int(n == 1) + 3*T[n]"), ("P.a" + "ppend(F(value, 2*n-1))", "P.append(F(value, 2*n+1))")],
        "original": [("P[n" + "]-3*T[n] if n <= d", "P[n]+3*T[n] if n <= d"), ("(1-" + "n)*P[i]*P[j]", "(1+n)*P[i]*P[j]")],
        "valuation": [("ret" + "urn 1000000", "return 100"), ("- (" + "b & -b).bit_length()", "+ (b & -b).bit_length()")],
        "pmul": [("if " + "b & 1:", "if b & 2:"), ("a <" + "<= 1", "a <<= 2")],
        "select": [("ran" + "ge(r, a.bit_length(), m)", "range(r+1, a.bit_length(), m)"), ("if " + "(a >> i) & 1)", "if (a >> i) & 2)")],
        "deep": [("if " + "(a ^ pmul(R, S)) & cap:", "if (a ^ pmul(R, S)) & 0:"), ("~(1" + " << (4*q))", "~(1 << (4*q+1))")],
    }
    core = src.split("# BEGIN CORE\n", 1)[1].split("# END CORE\n", 1)[0]
    nodes = ast.parse(core).body
    check({n.name for n in nodes} == set(muts), "core coverage")
    test_all(globals())
    killed = 0
    for node in nodes:
        owner = ast.get_source_segment(core, node)
        for old, new in muts[node.name]:
            check(owner.count(old) == 1 and src.count(old) == 1, "unique owned anchor")
            alt = dict(globals())
            exec(compile(core.replace(old, new), "<mutant>", "exec"), alt)
            try:
                test_all(alt)
            except CheckError:
                killed += 1
            else:
                raise CheckError("survivor: "+node.name+": "+old)
    print(json.dumps({"functions": len(nodes), "mutations": killed, "status": "verified"}, sort_keys=True))


if __name__ == "__main__":
    main()
