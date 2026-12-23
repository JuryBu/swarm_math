"""Independent integer-only, full-row finite oracle (not a Lean premise)."""
import ast
import hashlib
import math
import sys
from pathlib import Path


class CheckError(Exception):
    pass


def check(test, label):
    if not test:
        raise CheckError(label)


def scan():
    points = 0
    tight = (0, 1, 0, 0)
    for n in range(495, 3000):
        denominator = (n - 1) * math.comb(2 * n - 2, n - 1)
        k = n // 2
        x = math.comb(n, k)
        while k:
            val = k * (n - 2*k + 1) * x*x
            if n == 495 and k == 240:
                check(val > denominator, "sharp-495")
            if n >= 496:
                check(val < denominator, "full-row")
                points += 1
                if val * tight[1] > denominator * tight[0]:
                    tight = (val, denominator, n, k)
            x, rem = divmod(x*k, n-k+1)
            check(rem == 0, "exact-step")
            k -= 1
        check(x == 1, "row-end")
    check(tight[2:] == (497, 241), "closest")
    return points


def dp(n, b, c):
    a = [[0]*(n+1) for _ in range(n+1)]
    for x in range(n+1):
        for y in range(n+1):
            if (x, y) != (b, c):
                a[x][y] = (x == 0 and y == 0) + (a[x-1][y] if x else 0) + (a[x][y-1] if y else 0)
    return a


def comb(x, y):
    return math.comb(x+y, x)


def grids():
    tested = 0
    for n in range(1, 15):
        for b in range(n+1):
            c = n-b
            f = dp(n, b, c)
            g = dp(n, n-b, n-c)
            for x in range(n+1):
                for y in range(n+1):
                    total = comb(x, y)*comb(n-x, n-y)
                    loss = 0
                    if b <= x and c <= y:
                        loss = comb(b,c)*comb(x-b,y-c)*comb(n-x,n-y)
                    elif x <= b and y <= c:
                        loss = comb(x,y)*comb(b-x,c-y)*comb(n-b,n-c)
                    check(f[x][y]*g[n-x][n-y] == total-loss, "grid-factors")
                    tested += 1
    return tested


def algebra():
    for n in (400,401):
        m=n//2
        z=math.comb(n,m)*math.comb(n-2,m-1)
        h=math.comb(2*n-2,n-1)
        check(500*(n+3*(n%2))*z*z < 639*h*h,"central")
    low=[]
    for u in range(1,39):
        b=1509*u*u+6378*u+3987
        c=(40*u*u-19)**2
        low.append((441*3000**2-b*3000+c,2646000-b))
    check(min(x for x,y in low)==26982081 and min(y for x,y in low)==220653,"tail-38")
    check(4*639*1024**2<3189*500*41**2,"rational-constant")
    for k in range(12):
        u=39+k
        b=1509*u*u+6378*u+3987
        c=(40*u*u-19)**2
        rhs=33492153600+37187311680*k+2669078196*k*k+65820960*k**3+545319*k**4
        check(1764*c-b*b==rhs,"shifted-tail")
    return len(low)


def main():
    sys.stdout.reconfigure(encoding='utf-8', newline='\n')
    sys.stderr.reconfigure(encoding='utf-8', newline='\n')
    node = ast.parse(Path(__file__).read_text(encoding="ascii"))
    for t in ast.walk(node):
        check(not isinstance(t, (ast.Assert, ast.Div)), "float-or-assert")
        if isinstance(t, ast.Constant):
            check(not isinstance(t.value, (float, complex)), "noninteger")
        if isinstance(t, ast.Raise):
            check(isinstance(t.exc,ast.Call) and isinstance(t.exc.func,ast.Name) and t.exc.func.id=="CheckError","error-type")
    print("center anchors=400,401 quadratic classes="+str(algebra()))
    print("FULL-ROW points=%s closest=(497,241) sharp=(495,240) DP=%s" % (scan(), grids()))


if __name__ == "__main__":
    main()
