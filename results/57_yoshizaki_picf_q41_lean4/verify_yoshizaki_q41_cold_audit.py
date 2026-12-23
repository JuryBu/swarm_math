"""Integer-only checks of signed periodic continued-fraction rewrites."""
import ast
import sys
from math import isqrt
from pathlib import Path


class CheckError(Exception):
    pass


def check(ok, message):
    if not ok:
        raise CheckError(message)


# Begin integer kernel
def word_matrix(word):
    a, b, c, d = 1, 0, 0, 1
    for z in reversed(word):
        a, b, c, d = z*a + c, z*b + d, a, b
    return a, b, c, d


def monodromy(head, period):
    undo = (0,) + tuple(-z for z in reversed(head)) + (0,)
    return word_matrix(head + period + undo)


def root_sign(matrix, m):
    a, b, c, d = matrix
    if a != d or b != m*c or not a*c:
        return 0
    return 1 if a*c > 0 else -1


def phi(x, y):
    if x != 1 and y != -2:
        t = 1
    elif x != -1 and y != 2:
        t = -1
    else:
        return -x, x, -y, 3*x
    return x-t, 2*t, -t, y+2*t


def collapse_at(head, period, at):
    shift = (at-1) % len(period)
    wheel = period[shift:] + period[:shift]
    return head + period[:shift], (wheel[0]+wheel[2],) + wheel[3:]


def convergents(head, period, count):
    newer_p, older_p, newer_q, older_q = 1, 0, 0, 1
    for k in range(count):
        z = head[k] if k < len(head) else period[(k-len(head)) % len(period)]
        newer_p, older_p = z*newer_p + older_p, newer_p
        newer_q, older_q = z*newer_q + older_q, newer_q
        yield newer_p, newer_q


def regular_seed(m):
    floor = isqrt(m)
    offset, den, digit = 0, 1, floor
    digits = []
    for _ in range(8*m):
        offset = digit*den - offset
        den = (m-offset*offset)//den
        digit = (floor+offset)//den
        digits.append(digit)
        if digit == 2*floor:
            return (floor,), tuple(digits)
    raise ValueError("fixture generator exceeded its range")
# End integer kernel


def test_sentinels(env):
    mat, mono = env["word_matrix"], env["monodromy"]
    sig, lift, cut = env["root_sign"], env["phi"], env["collapse_at"]
    conv, seed = env["convergents"], env["regular_seed"]
    check(mat(()) == (1, 0, 0, 1), "empty product")
    check(mat((3,-2,5)) == (-22,-5,-9,-2), "mixed product")
    check(mono((1,), (2,)) == (1,2,1,1), "positive monodromy")
    check(mono((2,3), (4,-1)) == (-113,256,-49,111), "noncommuting head")
    check(sig((1,2,1,1),2) == 1 and sig((-1,-2,-1,-1),2) == 1, "central sign")
    check(sig((1,-2,-1,1),2) == -1 and sig((1,2,1,2),2) == 0, "root sign")
    check(sig((2,4,1,2),3) == 0 and sig((1,0,0,1),2) == 0, "bad shape or scalar")
    for x,y in ((4,3),(1,4),(-3,-2),(1,2),(-1,-2)):
        w = lift(x,y)
        check(len(w) == 4 and all(w) and mat(w) == (-x*y-1,-x,-y,-1), "pair lift")
    check(cut((4,), (0,2,3,5), 0) == ((4,0,2,3),(7,3)), "wrapped cut")
    check(cut((3,), (-2,0,2), 1) == ((3,),(0,)), "cancelling cut")
    check(list(conv((0,0,1), (2,), 6)) == [(0,1),(1,0),(1,1),(3,2),(7,5),(17,12)], "singular prefix recurrence")
    check(seed(7) == ((2,),(1,1,1,4)) and seed(3) == ((1,),(1,2)) and seed(2) == ((1,),(2,)), "regular fixtures")


def test_mutations(raw):
    tree = ast.parse(raw)
    for node in ast.walk(tree):
        check(not isinstance(node, (ast.Div, ast.Assert)), "banned syntax")
        check(not (isinstance(node, ast.Constant) and isinstance(node.value, float)), "float literal")
        if isinstance(node, ast.BinOp) and isinstance(node.op, ast.Pow):
            check(isinstance(node.right, ast.Constant) and type(node.right.value) is int and node.right.value >= 0, "nonliteral or negative power")
    core = raw.split("# Begin integer kernel\n", 1)[1].split("# End integer kernel\n", 1)[0]
    funcs = {n.name: n for n in ast.parse(core).body if isinstance(n, ast.FunctionDef)}
    swaps = {
        "word_matrix": (("in reversed(word)", "in word"), ("z*b + d", "z*b - d")),
        "monodromy": (("in reversed(head)", "in head"), ("tuple(-z", "tuple(z")),
        "root_sign": (("a != d", "a == d"), ("a*c > 0", "a*c < 0")),
        "phi": (("y != -2", "y == -2"), ("y+2*t", "y-2*t"), ("-x, x, -y, 3*x", "x, x, -y, 3*x")),
        "collapse_at": (("(at-1) %", "(at+1) %"), ("wheel[0]+wheel[2]", "wheel[0]-wheel[2]")),
        "convergents": (("z*newer_p + older_p", "z*newer_p - older_p"), ("z*newer_q + older_q", "z*newer_q - older_q")),
        "regular_seed": (("digits.append(digit)", "digits.append(-digit)"), ("digit == 2*floor", "digit >= floor")),
    }
    check(set(swaps) == set(funcs), "unmutated kernel function")
    totals = []
    anchors = set()
    for name, changes in swaps.items():
        function = ast.get_source_segment(core, funcs[name])
        check(len(changes) >= 2, "too few mutants")
        for old, new in changes:
            check(old not in anchors and function.count(old) == core.count(old) == 1, "ambiguous anchor")
            anchors.add(old)
            sandbox = dict(globals())
            exec(compile(core.replace(old, new, 1), "<changed>", "exec"), sandbox)
            try:
                test_sentinels(sandbox)
            except CheckError:
                pass
            else:
                raise CheckError("surviving mutant: " + name + " " + old)
        totals.append(name + ":" + str(len(changes)))
    return " ".join(totals)


def test_pairs():
    classes = [0]*4
    extra = 0
    for x in range(-40, 41):
        for y in range(-40, 41):
            w = phi(x,y)
            check(all(w) and len(w) == 4 and word_matrix(w) == (-x*y-1,-x,-y,-1), "box counterexample")
            if not x or not y:
                extra += 1
                continue
            classes[0 if x != 1 and y != -2 else 1 if x != -1 and y != 2 else 2 if x == 1 else 3] += 1
    check(sum(classes) == 6400 and extra == 161 and all(classes), "branch coverage")
    return classes


def test_stream(m, head, period, expected=None):
    # The independent oracle recovers E from two adjacent recurrence columns;
    # neither generic matrix multiplication nor a matrix inverse is used there.
    n, length = len(head), len(period)
    points = [(1,0)] + list(convergents(head,period,n+24*length))
    for k in range(1, len(points)):
        p,q = points[k]
        r,s = points[k-1]
        check(p*s-r*q == (-1 if k%2 else 1), "adjacent determinant or 0/0")
    a,b = points[n][0],points[n-1][0]
    c,d = points[n][1],points[n-1][1]
    h,j = points[n+length][0],points[n+length-1][0]
    k,t = points[n+length][1],points[n+length-1][1]
    det = a*d-b*c
    E = tuple(det*z for z in (h*d-j*c, j*a-h*b, k*d-t*c, t*a-k*b))
    check(E == monodromy(head,period), "recurrence and word monodromies disagree")
    A,B,C,D = E
    sign = root_sign(E,m)
    if expected is not None:
        check(expected == sign, "wrong target sign")
    trace2 = (A+D)*(A+D)
    parity = -1 if length%2 else 1
    check(A*D-B*C == parity, "period determinant")
    if sign:
        check(C != 0 and (parity*trace2 < 0 or parity*trace2 >= 4), "BEJ clauses i/iii")
        for rot in range(length):
            w = period[rot:] + period[:rot]
            g,_,left,v = word_matrix(w)
            check(left != 0 and g+v == A+D, "cyclic triangular or trace mismatch")
    for idx in range(n,len(points)-length):
        p,q = points[idx]
        check(points[idx+length] == (A*p+B*q,C*p+D*q), "residue drift")
    if sign:
        for p,q in points[-length:]:
            check(q != 0 and sign*p*q > 0, "late infinity or wrong root")
            check(abs(p*p-m*q*q)*100000000 < q*q, "last phase outside exact error bound")
    return sign, len(points)-1, sum(q == 0 for p,q in points[1:])


def test_grid():
    # Five explicit short inputs supplement long regular periods. They are
    # validated through the same recurrence; they are not assumed the shortest.
    extra = {
        46:(7,-5,2,2,6,3,-2,-4,14),
        61:(8,-5,-4,3,3,-4,-5,16),
        76:(9,-4,2,5,4,6,-2,-3,18),
        94:(10,-3,-4,2,6,-10,7,-2,-3,-3,20),
        97:(10,-7,3,-3,2,5,1,19),
    }
    cells, covered, chains, rotations, terms, inf = 0,0,0,0,0,0
    sweeps, not_target, squares = 0,0,0
    pos_lengths, pos_m = set(), set()
    cut_positions = set()
    def run(m,h,w,s=None):
        nonlocal sweeps, terms, inf
        got,k,i = test_stream(m,h,w,s)
        sweeps += 1
        terms += k
        inf += i
        return got
    for m in range(2,101):
        if isqrt(m)*isqrt(m) == m:
            squares += 1
            continue
        hd, reg = regular_seed(m)
        seeds = [(hd,reg)]
        if m in extra:
            seeds.append((extra[m][:1],extra[m][1:]))
        bank = {}
        for h,w in seeds:
            run(m,h,w,1)
            for ncopy in range(1,10//len(w)+1):
                bank.setdefault(len(w)*ncopy,(h,w*ncopy))
        for length in range(1,11):
            cells += 1
            w = (reg*10)[:length]
            s = run(m,hd,w)
            if s == 1:
                bank.setdefault(length,(hd,w))
            else:
                not_target += 1
            if length >= 4 and length-2 in bank:
                h,old = bank[length-2]
                bank.setdefault(length,(h,phi(*old[:2])+old[2:]))
        for length,(head,word) in sorted(bank.items()):
            check(all(word) and len(head) == 1 and length == len(word), "one-head witness")
            covered += 1
            pos_m.add(m); pos_lengths.add(length)
            run(m,head,word,1)
            # Unfold beyond a full period and compare every finite column.
            advance = length+2
            pre = head+(word*3)[:advance]
            right = word[advance%length:]+word[:advance%length]
            check(list(convergents(pre,right,90)) == list(convergents(head,word,90)), "unfolded symbols")
            if length+2 > 10:
                continue
            # Split the first digit, rotate all places, then collapse the zero.
            # The original one-head nonzero word is an explicit shorter witness.
            longer = (3,0,word[0]-3)+word[1:]
            plus = length+2
            for turn in range(plus):
                newhead = head+longer[:turn]
                spun = longer[turn:]+longer[:turn]
                at = (1-turn)%plus
                check(spun[at] == 0, "lost zero")
                run(m,newhead,spun,1)
                shorthead,short = collapse_at(newhead,spun,at)
                run(m,shorthead,short,1)
                check(short == word and monodromy(shorthead,short) == monodromy(head,word), "collapsed index or E")
                rotations += 1
                cut_positions.add((plus,at))
                if length >= 2:
                    padded = phi(*short[:2]) + short[2:]
                    check(all(padded) and monodromy(head,padded) == tuple(-z for z in monodromy(head,word)), "bad signed lift")
                    run(m,shorthead,padded,1)
                    run(m,head,padded,1)
                else:
                    # Length three is the paper's base case, not a pair lift.
                    run(m,head,short*3,1)
            chains += 1
    check(cells == 900 and squares == 9 and len(pos_m) == 90 and pos_lengths == set(range(1,11)), "grid margins")
    check(cut_positions == {(k,i) for k in range(3,11) for i in range(k)}, "missing seam")
    # Nonzero initial period with a zero (allowed) head; both central signs,
    # both root signs; actual infinite finite truncations in finite prefixes.
    run(2,(0,),(2,-1,3),1)
    run(2,(0,),(-2,1,-3),-1)
    run(2,(0,0,1),(2,),1)
    run(2,(1,),(0,0,2),1)
    H,W = collapse_at((1,),(-3,0,3,0,2),1)
    check(W == (0,0,2), "vanishing sum")
    run(2,(1,),(-3,0,3,0,2),1)
    run(2,H,W,1)
    run(2,(1,),(0,),0)
    run(2,(1,),(0,0),0)
    check(list(convergents((1,),(0,0),6)) == [(1,1),(1,0)]*3, "scalar divergence")
    check(inf > 0, "missing infinity")
    return (cells, squares, covered, not_target, chains, rotations, len(cut_positions), sweeps, terms, inf)


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    data = Path(__file__).read_bytes()
    check(b"\r" not in data and data.endswith(b"\n"), "non-LF source")
    raw = data.decode("utf-8")
    test_sentinels(globals())
    mutants = test_mutations(raw)
    box = test_pairs()
    grid = test_grid()
    print("PASS pair box: 6400 nonzero pairs + 161 axis/origin controls; nonzero branch counts:", *box)
    print("PASS grid: nonsquare cells, excluded squares, witness cells, nonwitness probe words:", *grid[:4])
    print("PASS chains: source words, rotated chains, distinct (length,zero-position):", *grid[4:7])
    print("PASS recurrence: streams, evaluated terms, exact infinities:", *grid[7:])
    print("PASS semantic mutants killed by CheckError:", mutants)
    print("Finite witness checks do not classify absent cells or prove the infinite theorem.")


if __name__ == "__main__":
    main()
