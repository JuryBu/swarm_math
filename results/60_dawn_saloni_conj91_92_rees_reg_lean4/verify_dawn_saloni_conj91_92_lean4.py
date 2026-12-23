"""Independent finite evidence; the universal assertion is proved in Lean."""
import ast
import itertools
import sys
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


class CheckError(Exception):
    pass


def need(flag, label):
    if not flag:
        raise CheckError(label)


def step(bits, gens):
    result = 0
    for exponent in gens:
        result |= bits << exponent
    return result


def semigroup(gens, cap):
    mask = (1 << (cap + 1)) - 1
    bits = 1
    for exponent in gens:
        if exponent == 0:
            continue
        shift = exponent
        while shift <= cap:
            bits |= (bits << shift) & mask
            shift *= 2
    return bits


def mirror(bits, width):
    count = (width + 7) // 8
    table = bytes(int(format(i, "08b")[::-1], 2) for i in range(256))
    raw = (bits & ((1 << width) - 1)).to_bytes(count, "little")
    rev = int.from_bytes(raw.translate(table), "big")
    return rev >> (8 * count - width)


def split(a, b, mask):
    walls = a & b
    free = mask ^ walls
    left = a & free
    right = b & free
    lr = ((free + left) ^ free ^ left) & right
    rl = ((free + right) ^ free ^ right) & left
    return bool(lr | rl)


def profile(gens, nmax):
    d = max(gens)
    dual = [d - s for s in gens]
    cap = (nmax + 1) * d
    mask = (1 << (cap + 1)) - 1
    a, b = semigroup(gens, cap), semigroup(dual, cap)
    fs = (a ^ mask).bit_length() - 1
    ft = (b ^ mask).bit_length() - 1
    need(max(fs, ft) + d <= cap, "unproved conductor")
    need(max(0, (fs + ft + 1) // d) <= nmax, "incomplete split search")
    bits, r, f, top, holes = 1, None, None, 0, []
    for n in range(nmax + 1):
        width = n * d + 1
        win = (1 << width) - 1
        first, last = a & win, mirror(b, width)
        difference = (first & last) ^ bits
        if difference:
            holes.append(n)
        nxt = step(bits, gens)
        if r is None and nxt == bits | (bits << d):
            r = n
        if r is not None and f is None and not difference:
            f = n
        if n and split(first, last, win):
            top = n
        bits = nxt
    need(f is not None, "no verified stabilization")
    return fs, ft, r, f, top, max(f, top + 1), tuple(holes)


def family(m):
    p = 2 * m + 6
    q = 2 * p - 1
    L = p - 1
    C = p * q - (m + 3)
    u = (4 * m - 2) * L - 2
    h = 8 * m * m + 18 * m - 17
    d = p * p + h * q
    H = 2 * p + h - 2
    K = 8 * m * m + 23 * m - 8
    na = (q - 1) * p + (h - 1) * q
    nb = (p - 1) * p + (h + p - 1) * q
    x = u * (nb - p) - d
    fs, ft = u * nb - d, (q + h - 3) * d - u * na
    return (0, p * u, q * u, d), (fs, ft, H, H, K, K + 1, ()), (L*d-C*u, x, K*d-x-1)


def suite(ns, long):
    need(ns["step"](5, [0, 3]) == 45, "shift union")
    need(ns["step"](2, [2]) == 8, "missing zero allowed")
    need(ns["semigroup"]([0, 3, 5], 9) == sum(1 << x for x in [0,3,5,6,8,9]), "unlimited sums")
    need(ns["mirror"](0b100100, 6) == 9, "window reversal")
    need(ns["mirror"](0b1010101, 10) == 680, "nonbyte width")
    for states in itertools.product(range(4), repeat=4):
        a = sum(1 << i for i,v in enumerate(states) if v & 1)
        b = sum(1 << i for i,v in enumerate(states) if v & 2)
        expected = any(all(v != 3 for v in states[i:j+1]) and 1 in states[i:j+1] and 2 in states[i:j+1]
                       for i in range(4) for j in range(i,4))
        need(ns["split"](a,b,15) == expected, "closed intervals")
    small = ns["profile"]((0,1,2), 4)
    need(small == (-1,-1,1,1,0,1,()), "zero gap")
    gens, vals, wd = ns["family"](2)
    need((gens,vals,wd) == ((0,520,988,1069),(62891,12863,69,69,70,71,()),(1,62371,12458)), "family boundary")
    if long:
        for s,n,row in [
            ((0,64,88,152,235),19,(2197,1797,17,17,17,18,tuple(range(9,17)))),
            ((0,65,182,227),27,(3387,2419,25,25,25,26,())),
            ((0,128,176,304,395),27,(7029,3288,25,25,25,26,tuple(range(9,25)))),
            (gens,70,vals)]:
            need(ns["profile"](s,n)==row, "independent profile d="+str(s[-1]))
        for m in range(2, 51):
            _, values, window = ns["family"](m)
            need(window[0] == 1 and min(window[1:]) >= 0 and values[5]-values[3]==m, "symbolic sample")


MUT = {
    "step": [("result = 0","result = 1"),("result |= bits << exponent","result |= bits >> exponent")],
    "semigroup": [("bits = 1","bits = 0"),("shift *= 2","shift *= 3")],
    "mirror": [("raw.translate(table)","raw"),("return rev >> (8 * count - width)","return rev")],
    "split": [("return bool(lr | rl)","return bool(lr)"),("left = a & free","left = b & free")],
    "profile": [("r = n","r = n+1"),("top = n","top = n+1")],
    "family": [("h = 8 * m * m + 18 * m - 17","h = 8 * m * m + 18 * m - 16"),
               ("K = 8 * m * m + 23 * m - 8","K = 8 * m * m + 23 * m - 7")]
}


def main():
    source = Path(__file__).read_bytes()
    need(b"\r" not in source, "source line ends")
    tree = ast.parse(source.decode("utf-8"))
    for node in ast.walk(tree):
        need(not isinstance(node, (ast.Assert, ast.Div)), "forbidden syntax")
        need(not isinstance(node, ast.Constant) or not isinstance(node.value, float), "float")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            need(not isinstance(node.right, ast.UnaryOp) or not isinstance(node.right.op, ast.USub), "negative exponent")
    ns = dict((f.__name__,f) for f in [step,semigroup,mirror,split,profile,family])
    suite(ns, True)
    lines = source.decode("utf-8").splitlines(keepends=True)
    killed = 0
    for name, cases in MUT.items():
        fun = next(f for f in tree.body if isinstance(f,ast.FunctionDef) and f.name == name)
        body = "".join(lines[fun.lineno-1:fun.end_lineno])
        for old,new in cases:
            need(body.count(old)==1, "ambiguous mutation anchor: "+old)
            env = {"__name__":"mutant"}
            patched = "".join(lines[:fun.lineno-1])+body.replace(old,new)+"".join(lines[fun.end_lineno:])
            exec(compile(patched, "<mutant>", "exec"), env)
            try:
                suite(env, name=="profile")
            except CheckError:
                killed += 1
            else:
                raise CheckError("mutation survived: "+name+" "+old)
    print("Finite profiles: degree 2 / 227 / 235 / 395 / 1069 checked")
    print("Family arithmetic sampled at m=2..50; this is not the unbounded proof")
    print("Production functions: 6; semantic mutations rejected by CheckError:", killed)
    print("PYTHON_FINITE_CHECKS_OK")


if __name__ == "__main__":
    main()
