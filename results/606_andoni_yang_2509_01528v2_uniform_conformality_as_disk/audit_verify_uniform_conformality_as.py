"""Finite exact probes for the disk proof; not a formal proof of the limit assertions."""
import itertools
import subprocess
import sys
import tempfile
from fractions import Fraction as Q
from hashlib import sha256
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class Failure(Exception):
    pass


def require(ok, tag):
    if not ok:
        raise Failure(tag)


def square(x):
    return x*x


def sub(a, b):
    return (a[0]-b[0], a[1]-b[1])


def dot(a, b):
    return a[0]*b[0]+a[1]*b[1]


def norm(a):
    return dot(a, a)


def det(a, b):
    return a[0]*b[1]-a[1]*b[0]  # ALT a[0]*b[1]+a[1]*b[0]


def midpoint(a, b):
    return tuple(Q(x+y, 2) for x, y in zip(a, b))  # ALT tuple(Q(x-y, 2) for x, y in zip(a, b))


def apply(cols, p, bias):
    a, b = cols
    return tuple(t+p[0]*x+p[1]*y for t, x, y in zip(bias, a, b))


def ball(k, a, d, e, b):
    # a = distance to first midpoint, d = slack up to M, e = comparison slack,
    # b = triangle slack (restrict instances to nonnegative realized lengths).
    inner = a+d
    second = k*a-e  # ALT k*a+e
    outer = a+second-b  # ALT a+second+b
    ceiling = (1+k)*inner  # ALT k*inner
    slack = (1+k)*d+e+b  # ALT (1+k)*d+e-b
    require(ceiling-outer == slack and slack >= 0, "outer")
    # m(w,s) exceeds M(p,s)/k by d; supremum on the far ray can have further excess b.
    m = Q(a, k)+d  # ALT Q(a, k)-d
    far = a+m+b  # ALT a-m+b
    contraction = Q(k, k+1)  # ALT Q(1, k+1)
    require(contraction*far-a == contraction*(b+d) and k*m >= a, "inner")
    # If both endpoint distances from F(p) fall short of M(p,2s),
    # the deficits add and the triangle bound may have extra slack.
    center = ceiling-d
    end = ceiling-e
    transfer = 2*ceiling  # ALT 3*ceiling
    require(transfer-(center+end-b) == d+e+b, "transfer")
    return 1


def relative(rho, r):
    # Quotient by rotations: x is on the nonnegative real axis, even at zero.
    y = rho-r  # ALT rho+r
    require(abs(y-rho) == r and -1 < y < 1, "relative")
    return 1


def half(rho, r, x, y):
    gap = 1-(rho+r*x)**2-(r*y)**2
    intercept = Q(1-rho*rho, 2*rho*r)  # ALT Q(1-rho, 2*rho*r)
    curve = Q(r*(x*x+y*y), 2*rho)  # ALT Q(r*(x*x-y*y), 2*rho)
    bound = intercept-curve  # ALT intercept+curve
    require(2*rho*r*(bound-x) == gap and (x < bound) == (gap > 0), "halfplane")
    lam = Q(1-rho, r)
    require(intercept == Q(1+rho, 2*rho)*lam, "intercept")
    return 1


def shield(lam, x, y, h):
    # Hull endpoints (-3,0), (x,y) wholly to left of lambda. 4h-clearance
    # chosen by the caller; supports of Minkowski sums add in the e_1 direction.
    o = -3
    right = max(o, x)
    edge = right+4*h  # ALT right-4*h
    require(lam-edge == min(lam-x, lam-o)-4*h and edge < lam, "hull")
    require(o+1 < lam and o < lam, "anchors")
    local = right+3*h  # ALT right+4*h
    require(edge-local == h and right+2*h < local, "midpoint-neighborhood")
    dist1 = abs(x-o)+abs(y)
    n = max(1, -((-dist1)//h))
    step = (Q(x-o, n), Q(y, n))
    require(norm(step) <= h*h, "steps")
    current = 2
    for i in range(n):
        px = o+i*step[0]
        require(px+2*h < lam and px <= right, "chain shield")
        current *= 6  # ALT current *= 5
    require(current == 2*6**n, "chain growth")
    modulus = Q(2, 3)**4*current  # ALT Q(3, 4)**4*current
    require(modulus*81 == 16*current, "decay")
    return 1


def rigidity(a, b):
    plus = (a[0]+b[0], a[1]+b[1])
    minus = sub(a, b)
    cross = Q(norm(plus)-norm(minus), 4)  # ALT Q(norm(plus)-norm(minus), 2)
    scale = norm(a)
    round_pair = scale == norm(b) and norm(plus) == norm(minus)
    require(cross == dot(a, b) and round_pair == (scale == norm(b) and cross == 0), "gram")
    require(det(a, b)**2 == norm(a)*norm(b)-cross**2, "gram determinant")
    u, v = (Q(-5, 2), Q(1, 3)), (Q(8, 7), Q(-3, 8))
    w = midpoint(u, v)
    require(sub(u, w) == sub(w, v) and 4*norm(sub(w, v)) == norm(sub(u, v)), "midpoint source")
    p, q, m = (apply((a, b), z, (2, -3)) for z in (u, v, w))
    require(sub(p, m) == sub(m, q), "affine equality")
    if round_pair:
        require(norm(sub(p, q)) == scale*norm(sub(u, v)), "similarity")
        require((scale == 0) == (p == m == q), "collapsed")
    return 1


def mid_defect(a, b):
    # Defect zero for the triangle of successive vectors iff they point the
    # same way (allow zeros); if the lengths also agree, their difference vanishes.
    gram = norm(a)*norm(b)-dot(a, b)**2  # ALT norm(a)*norm(b)+dot(a, b)**2
    aligned = gram == 0 and dot(a, b) >= 0  # ALT gram == 0 and dot(a, b) <= 0
    require(gram == det(a, b)**2, "triangle equality")
    require((aligned and norm(a) == norm(b)) == (a == b), "midpoint equality")
    return 1


def locate(centers, obs):
    p, q, r = centers
    a = sub(q, p)
    b = sub(r, p)
    den = 2*det(a, b)  # ALT det(a, b)
    if den == 0:
        return None
    u = norm(q)-norm(p)+obs[0]-obs[1]  # ALT norm(q)-norm(p)-obs[0]+obs[1]
    v = norm(r)-norm(p)+obs[0]-obs[2]  # ALT norm(r)-norm(p)+obs[2]-obs[0]
    x = Q(u*b[1]-v*a[1], den)  # ALT Q(u*b[1]+v*a[1], den)
    y = Q(a[0]*v-b[0]*u, den)  # ALT Q(a[0]*v+b[0]*u, den)
    return (x, y)


def boundary(o, z, scale, sign):
    # Pythagorean radii give exact rational leftward comparison points.
    dx, dy, hyp = o
    c = (z[0]-dx, z[1]-dy)
    w = (c[0]-hyp, c[1])  # ALT (c[0]+hyp, c[1])
    require(w[0] < c[0] < z[0] and norm(sub(w, c)) == norm(sub(z, c)), "left witness")
    a, b = (3*scale, 4*scale), (-4*sign*scale, 3*sign*scale)
    source = [c, (c[0]-2, c[1]+1), (c[0]+1, c[1]+4)]
    aim = apply((a, b), z, (4, -7))
    s = [apply((a, b), v, (4, -7)) for v in source]
    meas = [25*scale**2*norm(sub(z, v)) for v in source]
    require(meas == [norm(sub(aim, v)) for v in s] and locate(s, meas) == aim, "trilateration")
    return 1


def arc(x, y):
    # x=tan(a/2), y=tan(b/2); short central angle is 2(a+b).
    sn = lambda t: Q(2*t, 1+t*t)
    cs = lambda t: Q(1-t*t, 1+t*t)
    sa, ca, sb, cb = sn(x), cs(x), sn(y), cs(y)
    st = sa*cb+ca*sb  # ALT sa*cb-ca*sb
    ct = ca*cb-sa*sb  # ALT ca*cb+sa*sb
    require(st > 0 and ct > 0 and st*st+ct*ct == 1, "angle addition")
    u = (1, 0)
    w = (1-2*sa*sa, 2*sa*ca)
    v = (1-2*st*st, 2*st*ct)
    alpha = Q(sa, st)  # ALT Q(sa, 2*st)
    beta = Q(sb, st)  # ALT Q(sb, 2*st)
    chord2 = norm(sub(v, u))
    require(alpha**2*chord2 == norm(sub(u, w)), "arc first chord")
    require(beta**2*chord2 == norm(sub(w, v)), "arc second chord")
    defect = sa*(1-cb)+sb*(1-ca)  # ALT sa*(1-cb)-sb*(1-ca)
    require(st*(alpha+beta-1) == defect, "broken chord defect")
    require(1 <= alpha+beta <= Q(1, min(ca, cb)), "short arc squeeze")
    return 1



def ellipse(k, s):
    # An actual plane embedding diag(k, +/-1), axes extremize image radii.
    directions = [(1, 0), (-1, 0), (0, 1), (0, -1), (Q(3, 5), Q(4, 5))]
    lengths = [s*s*(k*k*x*x+y*y) for x, y in directions]
    lo, hi = min(lengths), max(lengths)
    require(lo == s*s and hi == (k*s)**2, "actual extrema")
    big = 2*k*s
    require(k*s+s <= big <= (k+1)*k*s, "actual nested estimates")
    for x, y in directions:
        for u, v in directions:
            z = (s*(x+u), s*(y+v))
            inside = norm(z) <= (2*s)**2
            require(inside and (k*z[0])**2+z[1]**2 <= big**2, "neighbor outer ball")
            require((k*s*u)**2+(s*v)**2 <= (2*big)**2, "neighbor transfer")
    return 1


def clipped(n):
    r = Q(1, n)
    rho = 1-r*r
    inside = lambda u, v: (rho+r*u)**2+(r*v)**2 < 1
    for dx, dy, h in [(3, 4, 5), (5, 12, 13), (4, -3, 5)]:
        c = (-dx, dy)
        w = (-dx-h, dy)
        outside = (-dx+h, dy)
        require(inside(0, 0) and inside(*c) and inside(*w) and not inside(*outside), "clipped circle")
        require(norm(c) == norm(sub(w, c)) == norm(sub(outside, c)), "equal clipped radii")
    require(inside(-3, 0) and inside(-3, 1), "finite rescaled anchors")
    return 1


def verify():
    vals = range(-2, 3)
    vec = list(itertools.product(vals, repeat=2))
    f = [Q(1, 3), Q(1, 2), Q(1), Q(5, 2)]
    balls = sum(ball(k, a, d, e, b) for k in (1, 2, Q(5, 3)) for a in (2, Q(7, 3))
                for d, e, b in itertools.product((0, Q(1, 4)), repeat=3))
    ellipses = sum(ellipse(k, s) for k in (1, 2, Q(7, 4), 3) for s in f)
    rr = [Q(i, 19) for i in range(19)]
    rays = sum(relative(rho, radius) for rho in rr for radius in rr[1:])
    halves = sum(half(rho, radius, x, y) for rho in rr[2::4] for radius in f for x, y in vec)
    halves += half(Q(3, 4), Q(1, 8), 2, 0)
    hulls = sum(shield(lam, x, y, h) for lam in (0, Q(1, 4), 1, 4) for y in (-1, Q(1, 3), 2)
                for h in (Q(1, 8), Q(1, 11)) for x in (lam-5*h, -3, -4))
    grams = sum(rigidity(a, b)+mid_defect(a, b) for a in vec for b in vec)
    clips = sum(clipped(n) for n in (64, 128, 256, 500, 4096, 9999))
    goals = [(0, 0), (Q(7, 11), Q(-3, 7)), (2, 4)]
    triples = [(3, 4, 5), (5, -12, 13), (Q(7, 5), Q(24, 5), 5)]
    trils = sum(boundary(o, z, k, eps) for o in triples for z in goals for k in f for eps in (1, -1))
    require(locate([(1, 0), (3, 0), (4, 0)], [1, 9, 16]) is None, "collinear negative control")
    pars = [0]+[Q(1, j) for j in (5, 7, 9, 11, 37, 89, 997)]
    arcs = sum(arc(x, y) for x in pars for y in pars if x+y)
    return (balls, ellipses, rays, halves, clips, hulls, grams, trils, arcs)


def flags():
    return tuple(map(int, (sys.dont_write_bytecode, sys.flags.no_site, sys.flags.optimize)))


def run_child(path):
    b, s, opt = flags()
    cmd = [sys.executable]+["-B"]*b+["-S"]*s+["-O"]*opt+[str(path), "--child", "%d:%d:%d" % flags()]
    return subprocess.run(cmd, stdout=subprocess.PIPE, stderr=subprocess.PIPE, check=False, timeout=45)


def mutate():
    source = Path(__file__).read_bytes()
    mark = "  # "+"ALT "
    lines = source.decode("ascii").splitlines(keepends=True)
    base = run_child(Path(__file__).resolve())
    require(base.returncode == 0 and not base.stderr and base.stdout.startswith(b"verified "), "baseline")
    ids = set()
    with tempfile.TemporaryDirectory() as home:
        for i, line in enumerate(lines):
            if mark not in line:
                continue
            before, replacement = line.rstrip("\n").split(mark)
            indent = before[:len(before)-len(before.lstrip())]
            if before.strip().startswith("return "):
                mutated = indent+"return "+replacement
            elif " = " in before:
                mutated = before.split(" = ")[0]+" = "+replacement
            else:
                mutated = indent+replacement
            code = lines[:i]+[mutated+"\n"]+lines[i+1:]
            changed = sum(x != y for x, y in zip(lines, code))
            require(changed == 1 and len(code) == len(lines), "single changed line")
            content = "".join(code).encode("ascii")
            stamp = sha256(content).hexdigest()
            require(stamp not in ids, "unique physical source")
            ids.add(stamp)
            path = Path(home).joinpath("mutation_%03d.py" % i)
            path.write_bytes(content)
            run = run_child(path)
            require(run.returncode == 23 and not run.stderr and run.stdout.startswith(b"math-fail "),
                    "unclean mutant at line %d: rc=%s stdout=%r stderr=%r"
                    % (i+1, run.returncode, run.stdout, run.stderr))
            print("killed L%d %s %s" % (i+1, stamp, run.stdout.decode("ascii").strip()))
    require(len(ids) >= 30, "mutation minimum")
    print("clean unique one-line mutants:", len(ids))


def main():
    args = sys.argv[1:]
    if args[:1] == ["--child"]:
        if args[1:] != ["%d:%d:%d" % flags()]:
            return 11
    elif args == ["--mutate"]:
        mutate()
        return 0
    elif args:
        return 12
    fmt = "verified ball=%d ellipse=%d relative=%d halfplane=%d clipped=%d hull=%d gram_mid=%d trilat=%d arc=%d"
    print(fmt % verify())
    return 0


if __name__ == "__main__":
    try:
        sys.exit(main())
    except Failure as err:
        print("math-fail "+str(err))
        sys.exit(23)
