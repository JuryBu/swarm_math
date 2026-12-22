"""Independent exact checks over F25 = F5[t]/(t^2-2); not a universal proof."""
from hashlib import sha256
from itertools import permutations, product
import json
import sys

O = (0, 0, 0)
I = {O: 1}
XYZ = tuple({tuple(int(i == j) for j in range(3)): 1} for i in range(3))
P5 = range(5)
P25 = range(25)


def check(test, label):
    if not test:
        raise ValueError(label)


def fa(x, y):
    return (x % 5 + y % 5) % 5 + 5 * ((x // 5 + y // 5) % 5)


def fm(x, y):
    a, b = x % 5, x // 5
    c, d = y % 5, y // 5
    return (a * c + 2 * b * d) % 5 + 5 * ((a * d + b * c) % 5)


def fn(x):
    return fm(4, x)


def lift(k):
    return k % 5


def pn(p, k):
    return {e: d for e, c in p.items() if (d := fm(c, k))}


def pa(p, q):
    r = p.copy()
    for e, c in q.items():
        z = fa(r.get(e, 0), c)
        if z:
            r[e] = z
        else:
            r.pop(e, None)
    return r


def ps(p, q):
    return pa(p, pn(q, 4))


def pm(p, q):
    r = {}
    for (i, j, k), u in p.items():
        for (a, b, c), v in q.items():
            e = (i + a, j + b, k + c)
            z = fa(r.get(e, 0), fm(u, v))
            if z:
                r[e] = z
            else:
                r.pop(e, None)
    return r


def pp(p, n):
    r = I
    while n:
        if n % 2:
            r = pm(r, p)
        n //= 2
        if n:
            p = pm(p, p)
    return r


def ev(p, v):
    r = {}
    for (i, j, k), c in p.items():
        q = pm(pp(v[0], i), pm(pp(v[1], j), pp(v[2], k)))
        r = pa(r, pn(q, c))
    return r


def cp(a, b):
    return tuple(ev(p, b) for p in a)


def invariant(v):
    x, y, z = v
    return pa(pm(x, z), pm(y, y))


def sigma(v, t):
    x, y, z = v
    d = invariant(v)
    r = pn(pm(y, d), fn(fm(2, t)))
    s = pn(pm(z, pp(d, 2)), fn(fm(t, t)))
    return pa(pa(x, r), s), pa(y, pn(pm(z, d), t)), z


def derivative(p, i):
    q = {}
    for e, c in p.items():
        if e[i]:
            a = list(e)
            a[i] -= 1
            z = fm(c, lift(e[i]))
            if z:
                q[tuple(a)] = z
    return q


def orientation(i, j, k):
    return 4 if ((i > j) + (i > k) + (j > k)) % 2 else 1


def jac(triple):
    r = {}
    for i, j, k in permutations(range(3)):
        a = pm(derivative(triple[0], i), pm(derivative(triple[1], j), derivative(triple[2], k)))
        r = pa(r, pn(a, orientation(i, j, k)))
    return r


def minor(p, q, k):
    i, j = ((1, 2), (0, 2), (0, 1))[k]
    return ps(pm(derivative(p, i), derivative(q, j)), pm(derivative(p, j), derivative(q, i)))


def wt(e, w):
    return sum(a * b for a, b in zip(e, w))


def deg(p, w):
    return max((wt(e, w) for e in p), default=None)


def initial(p, w):
    k = deg(p, w)
    return {e: c for e, c in p.items() if wt(e, w) == k}


def wedge(p, q, w):
    return max((wt(e, w) + sum(w) - w[k] for k in range(3) for e in minor(p, q, k)), default=None)


def virtual(p, a, b):
    return deg(p, (a, b, 0))


def exceptional(b, h, w, rho):
    return (b == 2 and 3*h == 10*rho and 3*w <= rho) or (b == 3 and 2*h == 15*rho and 2*w <= rho)


def crossed_bound(b, rho, h, w):
    return (4*b - 4)*rho >= h+w


def derivative_budget(d, l, u, v):
    return l - 5*d + u - v


def scene_case(s):
    x, y, z = XYZ
    f = pa(pp(x, 5), pn(y, s))
    g = pa(pp(x, 2), pn(z, fa(s, 1)))
    h = pa(x, pn(z, 3))
    return f, g, h


def fixture():
    x, y, z = XYZ
    check(minor(y, z, 0) == I and minor(x, z, 1) == I and minor(x, y, 2) == I, "axis wedge orientation")
    check(fm(5, 5) == 2 and fm(5, 1) == 5 and fa(22, 8) == 0, 'basis arithmetic')
    for a in P25:
        check(fa(a, fn(a)) == 0, 'additive inverse')
        if a:
            check(sum(fm(a, b) == 1 for b in P25) == 1, 'field inverse')
    for a, b in product(P5, repeat=2):
        check(fa(a, b) == (a+b) % 5 and fm(a, b) == a*b % 5, 'prime embedding')
    image = sigma(XYZ, 1)
    check(invariant(image) == invariant(XYZ), 'Nagata invariant')
    lead = tuple(initial(p, (5, 3, 2)) for p in image)
    check(lead == ({(2, 0, 3): 4}, {(1, 0, 2): 1}, {(0, 0, 1): 1}), 'lex-like leading data')
    check(tuple(wedge(image[i], image[j], (5, 3, 2)) for i, j in ((0, 1), (0, 2), (1, 2))) == (25, 18, 11), 'wedge degrees')
    data = []
    for s in (0, 1, 2, 5, 8, 23):
        v = sigma(XYZ, s)
        w = sigma(XYZ, fn(s))
        check(cp(v, w) == XYZ and cp(w, v) == XYZ and jac(v) == I, 'extension inverse and Jacobian')
        for t in (0, 1, 5, 8):
            check(cp(v, sigma(XYZ, t)) == sigma(XYZ, fa(s, t)), 'extension composition')
        data.append([sorted(p.items()) for p in v])
    # Actual determinant and two-form chain identities, with genuine nonzero third determinant.
    for s, b in product((1, 2, 5, 8), (2, 3)):
        triple = scene_case(s)
        f, g, h = triple
        p = {(b, 0, 0): 1, (0, 5, 0): 4, (1, 1, 0): s, (0, 2, 0): 2}
        vv = (f, g, {})
        j = jac(triple)
        check(j and virtual(p, 5, b) == 5*b, 'oriented nondegenerate fixture')
        a = ev(p, vv)
        dy = ev(derivative(p, 1), vv)
        check(jac((ps(h, a), f, h)) == pm(dy, j), 'oriented determinant chain')
        gz = ps(h, a)
        for k in range(3):
            check(minor(f, h, k) == pa(minor(f, gz, k), pm(dy, minor(f, g, k))), 'wedge chain')
            check(minor(pa(f, pn(h, s)), h, k) == minor(f, h, k), 'wedge twist')
        data.append([sorted(j.items()), sorted(dy.items())])
    shapes = 0
    for b, r, h, w in product((1, 2, 3, 4), range(1, 19), range(1, 145), range(15)):
        if exceptional(b, h, w, r):
            check(crossed_bound(b, r, h, w), 'oriented arithmetic terminal inequality')
            shapes += 1
    check(shapes == 81, 'oriented shape inventory')
    for d, u, v in product(range(1, 12), range(1, 6), range(1, 13)):
        if v <= 2*d:
            check(derivative_budget(d, 10*d, u, v) == 5*d+u-v, 'exact differential balance')
            check(derivative_budget(d, 10*d+1, u, v) > 3*d, 'weak differential strictness')
    check(pn(pa(x, y), 0) == {} and pn(z, 5) == {(0, 0, 1): 5}, 'scaling zero and extension')
    return data


# MUTATION_START
MUTATIONS = (
    ('x % 5 + y % 5', 'x % 5 - y % 5'),
    ('x // 5 + y // 5', 'x // 5 - y // 5'),
    ('a * c + 2 * b * d', 'a * c + b * d'),
    ('a * d + b * c', 'a * d - b * c'),
    ('return fm(4, x)', 'return fm(1, x)'),
    ('return k % 5', 'return (k+1) % 5'),
    ('(d := fm(c, k))', '(d := fm(c, fa(k, 1)))'),
    ('z = fa(r.get(e, 0), c)', 'z = fa(r.get(e, 0), fn(c))'),
    ('return pa(p, pn(q, 4))', 'return pa(p, pn(q, 1))'),
    ('e = (i + a, j + b, k + c)', 'e = (i + a, j + b, k + c + 1)'),
    ('z = fa(r.get(e, 0), fm(u, v))', 'z = fa(r.get(e, 0), fa(u, v))'),
    ('r = pm(r, p)', 'r = pm(r, pm(p, p))'),
    ('n //= 2', 'n //= 3'),
    ('pp(v[1], j), pp(v[2], k)', 'pp(v[1], k), pp(v[2], j)'),
    ('return tuple(ev(p, b) for p in a)', 'return tuple(ev(p, a) for p in b[::-1])'),
    ('return pa(pm(x, z), pm(y, y))', 'return pa(pm(x, z), pm(y, z))'),
    ('fn(fm(2, t))', 'fm(2, t)'),
    ('fn(fm(t, t))', 'fm(t, t)'),
    ('pn(pm(z, d), t)', 'pn(pm(z, d), fn(t))'),
    ('a[i] -= 1', 'a[i] += 1'),
    ('z = fm(c, lift(e[i]))', 'z = fm(c, lift(e[i]+1))'),
    ('return 4 if ((i > j)', 'return 1 if ((i > j)'),
    ('r = pa(r, pn(a, orientation(i, j, k)))', 'r = pa(r, pn(a, 1))'),
    ('((1, 2), (0, 2), (0, 1))[k]', '((2, 1), (0, 2), (0, 1))[k]'),
    ('return ps(pm(derivative(p, i)', 'return pa(pm(derivative(p, i)'),
    ('return sum(a * b for a, b in zip(e, w))', 'return sum(a+b for a, b in zip(e, w))'),
    ('wt(e, w) == k}', 'wt(e, w) < k}'),
    ('sum(w) - w[k]', 'sum(w) + w[k]'),
    ('return deg(p, (a, b, 0))', 'return deg(p, (a, a, 0))'),
    ('and 3*w <= rho', 'and 3*w < rho'),
    ('and 2*w <= rho', 'and 2*w < rho'),
    ('return (4*b - 4)*rho >= h+w', 'return (4*b - 5)*rho >= h+w'),
    ('return l - 5*d + u - v', 'return l - 5*d + u + v'),
    ('return l - 5*d + u - v', 'return l - 6*d + u - v'),
)


def mutation_checks(reference):
    with open(__file__, encoding='utf-8', errors='replace') as src:
        original = src.read().split('# MUTATION_START\n', 1)[0]
    done = 0
    for old, new in MUTATIONS:
        check(original.count(old) == 1, ('unique mutation', old))
        env = {'__name__': 'mutated_core'}
        exec(compile(original.replace(old, new), '<mutated_core>', 'exec'), env)
        try:
            result = env['fixture']()
        except ValueError:
            done += 1
            continue
        check(result != reference, ('mutation survived', old))
        done += 1
    return done


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    data = fixture()
    count = mutation_checks(data)
    digest = sha256(json.dumps(data, separators=(',', ':')).encode('utf-8')).hexdigest()
    print(json.dumps({'extension': 'F25', 'determinant_cases': 8, 'wedge_cases': 24,
                      'composition_cases': 24, 'mutants_rejected': count, 'data_sha256': digest}, sort_keys=True))


if __name__ == '__main__':
    main()
