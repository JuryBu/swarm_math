"""Independent finite checks; does not certify unbounded congruences."""
import ast
import inspect
import math
import pathlib
import sys


class CheckError(RuntimeError):
    pass


def check(test, label):
    if not test:
        raise CheckError(label)


def euler_quotient(bound):
    v = [1] + [0] * bound
    for j in range(1, bound + 1):
        old = v[:]
        for n in range(j, bound + 1):
            v[n] = old[n] + 3 * old[n-j] - v[n-j]
    return v


def convolution(a, b):
    return [sum(a[i] * b[n-i] for i in range(n + 1)) for n in range(min(len(a), len(b)))]


def logs(bound):
    deriv = [0] * (bound + 1)
    for j in range(1, bound + 1):
        for m in range(1, bound // j + 1):
            deriv[j*m] += j * ((-1) ** (m-1)) * (3 ** m - 1)
    return deriv


def direct_overpartition(n, part, largest, distinct):
    if n == 0:
        return ((-1) ** (largest-distinct)) * (2 ** distinct)
    if part <= 0:
        return 0
    cost = direct_overpartition(n, part-1, largest, distinct)
    for mult in range(1, n // part + 1):
        cost += direct_overpartition(n-mult*part, part-1, max(largest, part), distinct+1)
    return cost


def jacobi_product(m, cap):
    terms = {(0, 0): 1}
    for j in range(1, m + 1):
        for degree, mode, sign in ((j, 0, -1), (j-1, 1, 1), (j, -1, 1)):
            old = terms.copy()
            for (d, z), v in old.items():
                if d + degree <= cap:
                    at = (d+degree, z+mode)
                    terms[at] = terms.get(at, 0) + sign*v
    return terms


def partial_mode(k, d):
    out = 0
    for a in range(-abs(d)-2, abs(d)+3):
        b = k-a
        j = b if b >= 0 else -b-1
        gap = d-a*a-j
        if gap >= 0 and gap % (2*j+1) == 0:
            out += (1 if a % 2 == 0 else -1) * (1 if b >= 0 else -1)
    return out


PRODUCTION = (euler_quotient, convolution, logs, direct_overpartition, jacobi_product, partial_mode)


def suite(ns, quick):
    eq, cv, log, over, jac, ker = [ns[f.__name__] for f in PRODUCTION]
    bound = 24 if quick else 180
    last = 12 if quick else 64
    f = eq(bound)
    check(len(f) == bound+1 and f[:6] == [1, 2, 0, 8, -2, 8], "single-colour prefix")
    for n in range(13):
        check(over(n, n, 0, 0) == f[n], "original signed partition")
    z = log(bound)
    p = [1] + [0]*bound
    checks = 0

    for k in range(1, last+1):
        p = cv(p, f)
        check(len(p) == bound+1, "power length")
        q = [1]
        for n in range(1, bound+1):
            num = k*sum(z[i]*q[n-i] for i in range(1, n+1))
            check(num % n == 0 and num // n == p[n], "logarithmic derivative")
            q.append(num // n)
        for n in range(1, bound//4+1):
            r = n % 8
            if r in (3, 5):
                diff = p[4*n]-p[n]
                if k % 4 == 1:
                    check(diff % 32 == 0, "first congruence")
                    checks += 1
                if k % 4 == 0 and r == 5:
                    check(diff % 128 == 0, "strengthened second congruence")
                    checks += 1
                if n == 5 and k in (1, 12):
                    check(diff == {1: 224, 12: 178416322944}[k], "exact witness")
    for cap in ((3, 8) if quick else (3, 8, 16, 24)):
        region = jac(cap+3, cap)
        for k in range(-cap-4, cap+5):
            for d in range(cap+1):
                check(region.get((d,k), 0) == int(d == k*(k-1)//2), "Jacobi coefficient")
    for k in range(-5 if quick else -10, 7 if quick else 12):
        for d in range(-3, 20 if quick else 72):
            sign = 1 if k % 2 == 0 else -1
            check(ker(k,d) == sign * ker(0,d-k*(k+1)), "bilateral partial fraction")
    cap = 20 if quick else 64
    theta = [1]+[0]*cap
    square = [0]*(cap+1)
    for i in range(1, math.isqrt(cap)+1):
        theta[i*i] = 2*(1 if i%2 == 0 else -1)
        square[i*i] = 1
    euler = [1]+[0]*cap
    for j in range(2, cap+1, 2):
        for t in range(cap,j-1,-1):
            euler[t] -= euler[t-j]
    cube = cv(euler,cv(euler,euler))
    check(cv(theta,[ker(0,t) for t in range(cap+1)]) == cube, "normalized scalar")
    entries = [[], *([d for d in range(1,n+1) if n % d == 0] for n in range(1,cap+1))]
    count = list(map(len, entries))
    sig = list(map(sum, entries))
    odd = [x if n % 2 else 0 for n,x in enumerate(square)]
    odd2 = [0 if n % 2 else odd[n//2] for n in range(cap+1)]
    odd4 = cv(cv(odd,odd),cv(odd,odd))
    psgn = [(-v if n%2 else v) for n,v in enumerate(square)]
    h = [(d-v)//2 for d,v in zip(count,psgn)]
    check(all(2*t == d-v for t,d,v in zip(h,count,psgn)), "integer half-series")
    sh = cv(square,h)
    form = cv(odd,odd2)
    rtwo = cv(square,square)
    rthree = cv(square,rtwo)
    rfour = cv(square,rthree)
    for t in range(1,cap+1):
        if t%8 == 3:
            check(rtwo[t] == 0 and rfour[t]%4 == 0,"binary and quaternary square residues")
        if t%8 == 5:
            check(rthree[t]%6 == 0 and rfour[t]%4 == 0,"ternary and quaternary square orbits")
    for n in range(1,cap//4+1):
        if n % 2:
            check(odd4[4*n] == sig[n], "four odd squares")
        if n % 8 in (3,5):
            check((2*(sh[4*n]-sh[n])-count[n]) % 4 == 0, "unpaired square convolution")
            check(rtwo[n] == sum(1 if i%4 == 1 else -1 for i in entries[n]), "positive two-square count")
        if n % 8 == 3:
            check(2*form[n] == sum(1 if i%8 in (1,3) else -1 for i in entries[n]), "octic form")
    cser = [1]+[0]*cap
    tser = [1]+[0]*cap
    for j in range(1,cap+1):
        local = [1]+[4 if n%j == 0 else 0 for n in range(1,cap+1)]
        cser = cv(cser,local)
        local = [1]+[0]*cap
        for n in range(j,cap+1,j):
            local[n] = 2 if (n//j)%2 == 0 else -2
        tser = cv(tser,local)
    check(tser == theta and cv(tser,cser) == eq(cap), "exact split into theta and correction")
    cp = [1]+[0]*cap
    ll = cv(count,count)
    for k in range(1,13):
        cp = cv(cp,cser)
        mod = 128 if k%4 == 0 else 64
        for n in range(cap+1):
            near = int(n == 0)+12*k*count[n]-8*k*sig[n]+8*k*k*ll[n]
            check((cp[n]-near) % mod == 0,"Newton expansion")
    check(ker(0,0) == 1 and ker(0,1) == 2 and ker(-1,0) == -1, "nonzero seed and reflection")
    return bound, last, checks


def negative_controls(src):
    cases = (
        ("3 * old"+"[n-j]", "2 * old[n-j]"), ("old[n] +"+" 3", "old[n] - 3"),
        ("b[n-"+"i]", "b[i]"), ("range(n "+"+ 1)) for n", "range(n)) for n"),
        ("3 ** m"+" - 1", "3 ** m + 1"), ("(m-1)"+") * (3", "(m)) * (3"),
        ("(largest-"+"distinct)", "(largest+1-distinct)"), ("(2 ** "+"distinct)", "(3 ** distinct)"),
        ("(j-1, 1,"+" 1)", "(j, 1, 1)"), ("(j, -1,"+" 1)", "(j, -1, -1)"),
        ("gap = d-"+"a*a-j", "gap = d-a*a+j"), ("gap % (2*j"+"+1)", "gap % (2*j+3)"),
    )
    all_calls = set()
    def tracer(frame, event, arg):
        if event == "call":
            all_calls.add(frame.f_code)
        return None
    sys.setprofile(tracer)
    try:
        result = suite(globals(), False)
    finally:
        sys.setprofile(None)
    check(all(f.__code__ in all_calls for f in PRODUCTION), "production coverage")
    prod_src = "\n".join(inspect.getsource(f) for f in PRODUCTION)
    for before, after in cases:
        check(src.count(before) == 1 and prod_src.count(before) == 1, "mutation anchor")
        env = {}
        exec(compile(prod_src.replace(before,after), "<negative-control>", "exec"), env)
        try:
            suite(env, True)
        except CheckError:
            continue
        raise CheckError("negative control survived: "+before)
    return result, len(cases)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    raw = pathlib.Path(__file__).read_bytes()
    src = raw.decode("utf-8")
    check(b"\r" not in raw and not raw.startswith(b"\xef\xbb\xbf") and max(map(len,raw.splitlines())) <= 240, "text format")
    for node in ast.walk(ast.parse(src)):
        check(type(node).__name__ not in ("Div", "Assert"), "syntax")
        check(not (isinstance(node, ast.Constant) and type(node.value).__name__ == "fl"+"oat"), "numeric syntax")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            check(not isinstance(node.right, ast.UnaryOp), "power sign")
    (n, k, c), m = negative_controls(src)
    print("FINITE CHECKS: degrees=0..%d powers=1..%d exact=%d primary=%d" % (n,k,(n+1)*k,c))
    print("Jacobi, Lambert, Newton, binary forms and four odd squares checked independently.")
    print("Production coverage=%d/%d; destructive controls=%d/%d." % (len(PRODUCTION),len(PRODUCTION),m,m))
    print("Finite checks do not establish either full conjecture.")


if __name__ == "__main__":
    main()
