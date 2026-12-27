"""Intrinsic cuspidal pullback referee laboratory. All ring operations over Z or Q."""
import ast
import itertools
import pathlib
import subprocess
import sys
import tempfile
from fractions import Fraction

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def need(condition, name):
    if not condition:
        raise Failure(name)


class P(dict):
    """Monomial = sorted tuple of variable indices, including () for 1."""
    def __add__(s, t):
        v = P(s)
        for m, c in pol(t).items():
            # MUT  + c ::  - c
            v[m] = v.get(m, 0) + c
            if not v[m]:
                del v[m]
        return v

    __radd__ = __add__

    def __mul__(s, t):
        v = {}
        for a, i in s.items():
            for b, j in pol(t).items():
                m = tuple(sorted(a + b))
                # MUT i * j :: i + j
                v[m] = v.get(m, 0) + i * j
        return P((m, c) for m, c in v.items() if c)

    __rmul__ = __mul__

    def __neg__(s):
        # MUT * -1 :: * 1
        return s * -1

    def __sub__(s, t):
        # MUT (-pol(t)) :: pol(t)
        return s + (-pol(t))

    def __rsub__(s, t):
        # MUT (-s) :: s
        return pol(t) + (-s)

    def __pow__(s, k):
        v = pol(1)
        for _ in range(k):
            v = v * s
        return v

    def d(s, j):
        v = P()
        for m, c in s.items():
            if j in m:
                a = list(m)
                a.remove(j)
                # MUT m.count(j) :: 1
                v[tuple(a)] = c * m.count(j)
        return v

    def at(s, vec):
        v = P()
        for m, c in s.items():
            h = pol(c)
            for j in m:
                # MUT vec[j] :: vec[(j+1) % len(vec)]
                h *= vec[j]
            v += h
        return v


def pol(c):
    return c if isinstance(c, P) else P({(): c}) if c else P()


def xs(d):
    return [P({(i,): 1}) for i in range(d)]


def mono(m):
    return P({m: 1})


def grad(f, d):
    # MUT f.d(j) :: f.d((j+1) % d)
    return [f.d(j) for j in range(d)]


def wedge(a, b):
    # MUT  -  ::  + 
    return {(i, j): a[i]*b[j] - a[j]*b[i] for i, j in itertools.combinations(range(len(a)), 2)}


def ext(a):
    # MUT  -  ::  + 
    return {(i, j): a[j].d(i) - a[i].d(j) for i, j in itertools.combinations(range(len(a)), 2)}


def frob(a):
    e = ext(a)
    # MUT  + a[k] ::  - a[k]
    return [a[i]*e[j, k] - a[j]*e[i, k] + a[k]*e[i, j]
            for i, j, k in itertools.combinations(range(len(a)), 3)]


def f0(x, y, z):
    # MUT x*x*z :: x*y*z
    return x*x*z + y**3


def pencil(f, l, d):
    # MUT 3*f :: 2*f
    return [l*f.d(i) - 3*f*l.d(i) for i in range(d)]


def plus(a, b):
    return [p+q for p, q in zip(a, b)]


def scale(a, c):
    return [v*c for v in a]


def reduce_f(g):
    v = P()
    for m, c in g.items():
        a = list(m)
        while a.count(0) >= 2 and 2 in a:
            a.remove(0)
            a.remove(0)
            a.remove(2)
            # MUT (1, 1, 1) :: (1, 1)
            a.extend((1, 1, 1))
            # MUT -c :: c
            c = -c
        v += c * mono(tuple(sorted(a)))
    return v


def flat(parts):
    # MUT (i, m) :: (0, m)
    return {(i, m): c for i, g in enumerate(parts) for m, c in g.items()}


def rank(columns):
    piv = {}
    for col in columns:
        v = dict(col)
        while v:
            j = min(v)
            if j not in piv:
                inv = Fraction(1, v[j])
                piv[j] = {k: c * inv for k, c in v.items()}
                break
            b = v[j]
            for k, c in piv[j].items():
                val = v.get(k, 0) - b*c
                if val:
                    v[k] = val
                elif k in v:
                    del v[k]
    return len(piv)


def dot(a, b):
    # MUT zip(a, b) :: zip(a[1:], b[1:])
    return sum((p*q for p, q in zip(a, b)), P())


def oncone(a, f):
    return all(not reduce_f(v) for v in wedge(grad(f, len(a)), a).values())


def baseforms(d):
    x, y, z = xs(d)[:3]
    f = f0(x, y, z)
    h = pencil(f, z, d)
    tail = [P()]*(d-3)
    # MUT -2*y*z :: -y*z
    theta = [-2*y*z, 3*x*z, -x*y] + tail
    # MUT -3*x*y*y :: -2*x*y*y
    b = [x*x*z+3*y**3, -3*x*y*y, -x**3] + tail
    return [h, scale(theta, z), scale(theta, y), scale(theta, x), b], theta


def linear_space(d):
    vv = xs(d)
    f = f0(*vv[:3])
    df = grad(f, d)
    forms, theta = baseforms(d)
    for u in vv[3:]:
        # MUT theta, u :: theta, vv[0]
        forms += [scale(theta, u), pencil(f, u, d)]
    cols = []
    for i in range(d):
        # MUT range(d), 3 :: range(d), 2
        for m in itertools.combinations_with_replacement(range(d), 3):
            coeff = mono(m)
            a = [P()]*d
            a[i] = coeff
            # MUT [vv[i]*coeff] :: [P()]
            vals = [vv[i]*coeff] + [reduce_f(v) for v in wedge(df, a).values()]
            cols.append(flat(vals))
    h = len(cols) - rank(cols)
    # MUT 2*d-1 :: 2*d+1
    need(h == 2*d-1, "invariant Euler nullity")
    need(rank(map(flat, forms)) == h, "explicit invariant space basis")
    need(all(not dot(vv, a) and oncone(a, f) for a in forms), "independent candidate basis")
    return h


def transport(a, coords):
    d = len(coords)
    # MUT q.d(j) :: q.d((j+1) % d)
    return [sum((p.at(coords)*q.d(j) for p, q in zip(a, coords)), P()) for j in range(d)]


def orbit(a):
    d = len(a)
    vv = xs(d)
    cols = []
    for i in range(d):
        for j in range(d):
            tangent = [p.d(i)*vv[j] for p in a]
            # MUT += a[i] :: -= a[i]
            tangent[j] += a[i]
            cols.append(flat(tangent))
    return rank(cols+[flat(a)]) - rank([flat(a)])


def project(a, coords, t):
    """Pullback to a two-parameter section of the homogeneous cone."""
    return [sum((p.at(coords)*l.d(i) for p, l in zip(a, coords)), P()) for i in t]


def ambient(d):
    v = xs(d)
    x, y, z, u = v[:4]
    f = f0(x, y, z)
    forms, theta = baseforms(d)
    h = forms[0]
    # MUT 2*x*z*z :: 3*x*z*z
    explicit = [2*x*z*z, 3*y*y*z, -2*x*x*z-3*y**3] + [P()]*(d-3)
    need(h == explicit, "pencil coefficients")
    need(not dot(h, v) and not any(frob(h)) and oncone(h, f), "standard Euler/Frobenius/invariance")
    a, b, c = h[:3]
    # MUT 9*y**5 :: 6*y**5
    need(not (9*y**5 + 3*y*y*c + 2*x*x*b), "radical y^5 in I")
    # MUT 2*(x*z)**2 :: 4*(x*z)**2
    need(not (2*(x*z)**2 - x*a), "radical (xz)^2 in I")
    for k in (0, 2):
        s = v[:]
        s[k] = s[1] = 0
        need(not any(p.at(s) for p in h), "both linear ideals contain coefficients")
    o = orbit(h)
    # MUT 3*d-2 :: 3*d-1
    need(o == 3*d-2, "projectivized Lie rank")
    tilted = v[:]
    # MUT x+2*u :: x+u
    tilted[0] = x+2*u
    tilted[2] = z-u+sum(v[4:], P())
    g = transport(h, tilted)
    g2 = pencil(f0(*tilted[:3]), tilted[2], d)
    need(g == g2 and not any(frob(g)) and not dot(g, v), "moving center pullback")
    inverse = v[:]
    inverse[0] = x-2*u
    inverse[2] = z+u-sum(v[4:], P())
    need(transport(g, inverse) == h, "inverse projective family member")
    for t in (-2, 0, 3):
        line = z + t*u
        # MUT line), line :: line), z
        family = pencil(f0(x, y, line), line, d)
        # MUT t*family[2] :: (t+1)*family[2]
        need(family[3] == t*family[2] and not any(frob(family)), "family vertical coefficient")
    germ(d, h)
    bad = pencil(f, u, d)
    # MUT -3*f :: -4*f
    need(bad[3] == -3*f and oncone(bad, f) and not any(frob(bad)), "vertical Darboux pencil")
    s = [x**3, -x*x*y, y**3, P()] + v[4:]
    need(not any(p.at(s) for p in bad), "nonlinear singular section")
    # A deliberately nonintegrable form: two singular rulings alone do not justify the Kupka step.
    hbad = plus(bad, scale(theta, -u))
    need(oncone(hbad, f) and not dot(v, hbad) and any(frob(hbad)), "horizontal tangent non-Frobenius")
    # MUT -z, z :: z, z
    at_r = [z, -z, z] + v[3:]
    need(not any(p.at(at_r) for p in hbad), "smooth zero ruling of nonintegrable attempt")
    dz = ext(hbad)
    # MUT 3*f.d(i) :: 2*f.d(i)
    need(all(not (dz[i, 3]+3*f.d(i)).at(at_r) for i in range(3)), "Cartan sign at smooth ruling")
    independent = plus(h, scale(theta, u))
    need(not independent[3] and oncone(independent, f) and any(frob(independent)), "hidden horizontal term")
    scaled = scale(h, u)
    need(not any(frob(scaled)) and not scaled[3] and scaled[0].d(3) == h[0], "nonsaturated fake")
    return o


def germ(d, h):
    x, y = xs(2)
    tail = [x*x-y+i for i in range(d-3)]
    atp = [x, y, pol(1)] + tail
    # MUT x, y :: y, x
    atq = [pol(1), x, y] + tail
    p, q = [project(h, s, range(2)) for s in (atp, atq)]
    # MUT 3*y*y :: 4*y*y
    need(p == [2*x, 3*y*y], "full cusp germ on tilted section")
    # MUT -2*y-3*x**3 :: -2*y+3*x**3
    need(q == [3*x*x*y, -2*y-3*x**3], "full flex germ on tilted section")
    # MUT 9*x**5 :: 6*x**5
    need(not (2*q[0]+3*x*x*q[1]+9*x**5), "flex scheme length five")
    for g in (p, q):
        j = [polynomial.at([0, 0]) for polynomial in g]
        need(not any(j), "singular slice")
        jac = [{r: v.d(i).get((), 0) for r, v in enumerate(g) if v.d(i).get((), 0)} for i in range(2)]
        need(rank(jac) == 1 and not ext(g)[0, 1].get((), 0), "symmetric rank-one first jet")
        coords = [x+y*y, y]
        change = scale(project(g, coords, range(2)), 2+x+y)
        need(not ext(change)[0, 1].get((), 0), "unit and nonlinear chart preserve vanishing at zero")


def plane():
    x, y, r, e, b, c, lam, a = xs(8)
    df = [2*x, 3*y*y]
    eta = [-2*y, 3*x]
    beta = [x*x+3*y**3, -3*x*y*y]
    # MUT b*y+c*x :: b*x+c*y
    w = plus(plus(scale(df, lam), scale(eta, a+b*y+c*x)), scale(beta, e))
    # MUT 6*a*a :: 5*a*a
    need((w[0].d(0)*w[1].d(1)-w[0].d(1)*w[1].d(0)).at([0, 0, r, e, b, c, lam, a]) == 6*a*a,
         "cusp determinant")
    pull = [r**3, -r*r, r, e, b, c, lam, P()]
    on = [p.at(pull) for p in w]
    # MUT -c*r*r :: +c*r*r
    h = e*r**3-c*r*r+b*r-lam
    # MUT -2*r**3 :: -3*r**3
    need(on == [-2*r**3*h, -3*r**4*h], "entire smooth parameterization")
    curl = ext(w)[0, 1]
    # MUT 7*b*y :: 5*b*y
    need(curl == 5*a+7*b*y+8*c*x-12*e*y*y, "universal exterior derivative")
    # MUT 3*e*r*r :: 2*e*r*r
    triple = [r**3, -r*r, r, e, 3*e*r*r, 3*e*r, e*r**3, P()]
    need(not any(p.at(triple) for p in w), "triple root zero")
    # MUT -9*e*r**4 :: -8*e*r**4
    need(curl.at(triple) == -9*e*r**4, "nonzero third-root obstruction")
    # MUT e*(x-r)**3 :: e*(x+r)**3
    need(h.at([x, y, x, e]+triple[4:]) == e*(x-r)**3, "triple root polynomial")
    # A nonzero deformation of the affine model; its additional affine singularity is on the smooth branch.
    ex = plus(df, eta)
    # MUT [-1, -1] :: [1, -1]
    need(not any(p.at([-1, -1]) for p in ex), "split affine singularity")
    return linear_space(3)


def highest_vertical():
    x, y, u, a, b, l, m, k, t, e = xs(10)
    f = x*x+y**3
    th = [-2*y, 3*x]
    df = grad(f, 2)
    beta = [x*x+3*y**3, -3*x*y*y]
    plain = plus(plus(scale(df, l), scale(th, m+k*y+t*x)), scale(beta, e))
    # MUT scale(th, a) :: scale(th, b)
    shape = plus(scale(th, a), scale(df, b))
    omega = plus(plain, scale(shape, u))+[-3*b*f]
    residual = frob(omega)[0]
    # MUT 3*a*b*f :: 2*a*b*f
    need(residual.d(2) == 3*a*b*f, "universal vertical Frobenius obstruction")
    # An invertible shear in two parameters gives an exact family of ambient linear pullbacks.
    coords = xs(5)
    xx, yy, zz, uu, vv = coords
    h = baseforms(5)[0][0]
    tau, sigma = xs(7)[5:]
    coords[1] = yy + tau*uu + sigma*vv
    g = transport(h, coords)
    eq = pencil(f0(*coords[:3]), coords[2], 5)
    # MUT sigma*g[1] :: tau*g[1]
    need(g == eq and g[3] == tau*g[1] and g[4] == sigma*g[1], "two-parameter family")
    need(not any(frob(g)), "relative Frobenius in polynomial family")


def verify():
    # The arithmetic and sparse rank implementation are checked on independent small witnesses.
    x, y, z = xs(3)
    need(1-x == pol(1)+(-x), "left scalar subtraction")
    need((x+y)**2 == x*x+2*x*y+y*y and x**0 == pol(1), "ring")
    # MUT 6*x*y :: 4*x*y
    need((3*x*x*y).d(0) == 6*x*y, "gradient")
    need(rank([{0: 2, 1: 1}, {0: 4, 1: 2}, {1: -3}]) == 2, "exact rank")
    # MUT -(y**6) :: y**6
    need(not reduce_f(x**4*z*z+(-(y**6))), "double cone reduction")
    # MUT -y**3 :: y**3
    need(reduce_f(x*x*z) == -y**3, "single cone reduction")
    highest_vertical()
    need(plane() == 5, "dimension of plane forms")
    results = [(n, linear_space(n+1), ambient(n+1)) for n in (3, 4)]
    return "PASS n,invariant-dimension,orbit-dimension=" + repr(results)


def mutate():
    path = pathlib.Path(__file__)
    data = path.read_bytes()
    text = data.decode("ascii")
    need(not data.startswith(b"#!") and b"\r" not in data and data.endswith(b"\n"), "ASCII LF")
    lines = text.splitlines()
    need(max(map(len, lines)) <= 115, "line length")
    tree = ast.parse(text)
    need(not any(isinstance(n, (ast.Div, ast.Assert)) for n in ast.walk(tree)), "AST operators")
    need(not any(isinstance(n, ast.Constant) and type(n.value) is float for n in ast.walk(tree)), "float")
    plans = []
    for i, s in enumerate(lines):
        if s.lstrip().startswith("# MUT "):
            before, after = s.strip()[6:].split(" :: ")
            need(lines[i+1].count(before) == 1, "unique mutation locus " + before)
            plans.append((i+1, before, after))
    need(len(plans) >= 25, "mutation population")
    with tempfile.TemporaryDirectory() as tmp:
        for k, (i, old, new) in enumerate(plans):
            copy = lines[:]
            copy[i] = copy[i].replace(old, new)
            file = pathlib.Path(tmp, "source_%02d.py" % k)
            file.write_bytes(("\n".join(copy)+"\n").encode("ascii"))
            outputs = []
            for flags in ([], ["-O"]):
                cp = subprocess.run([sys.executable, "-B", "-S"]+flags+[str(file)], capture_output=True)
                check = (cp.returncode == 1 and cp.stdout.startswith(b"FAIL ") and not cp.stderr)
                need(check, "survived/crashed mutant %d: %s" % (k+1, (cp.stdout+cp.stderr)[:160]))
                outputs.append(cp.stdout)
            need(outputs[0] == outputs[1], "optimization altered rejection")
    return "physical source mutants killed in both modes: %d/%d" % (len(plans), len(plans))


if __name__ == "__main__":
    try:
        print(verify())
        if sys.argv[1:] == ["--mutations"]:
            print(mutate())
        elif sys.argv[1:]:
            raise Failure("unknown arguments")
    except Failure as err:
        print("FAIL " + str(err))
        sys.exit(1)
