"""Independent finite probes for the pure-Init proof; never a substitute for Lean."""
import sys
sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")
import ast
from itertools import product
from pathlib import Path

class CheckError(Exception):
    pass

def need(truth, label):
    if not truth:
        raise CheckError(label)

# Production math: matrix and recurrence routes deliberately use different loops.
def mul(x, y):
    a, b, c, d = x
    e, f, g, h = y
    return (a*e+b*g, a*f+b*h, c*e+d*g, c*f+d*h)

def word(zs):
    M = (1, 0, 0, 1)
    for z in reversed(zs):
        a, b, c, d = M
        M = (z*a+c, z*b+d, a, b)
    return M

def columns(zs):
    p, q, r, s = 1, 0, 0, 1
    for z in zs:
        p, q, r, s = z*p+r, z*q+s, p, q
        yield (p, q, r, s)

def monodromy(b, a):
    B = word(b)
    Inv = word([0]+[-x for x in reversed(b)]+[0])
    return mul(mul(B, word(a)), Inv)

def lift(x, y):
    if x != 1 and y != -2:
        return [x-1, 2, -1, y+2]
    if x != -1 and y != 2:
        return [x+1, -2, 1, y-2]
    if x == 1:
        return [-1, 1, -2, 3]
    return [1, -1, 2, -3]

def collapse(b, a, i):
    rot = (i-1) % len(a)
    r = a[rot:]+a[:rot]
    return b+a[:rot], [r[0]+r[2]]+r[3:]

def cut(m, K, p, q):
    return q != 0 and p*q > 0 and K*abs(p*p-m*q*q) < q*q

MUT = {
    'mul': [('a*e+b*g','a*e-b*g'), ('c*f+d*h','c*f-d*h')],
    'word': [('for z in reversed(zs):','for z in zs:'), ('z*b+d','z*b-d')],
    'columns': [('z*p+r','z*p-r'), ('z*q+s','z*q-s')],
    'monodromy': [('[-x for x in reversed(b)]','[x for x in reversed(b)]'),
                  ('mul(mul(B, word(a)), Inv)','mul(mul(Inv, word(a)), B)')],
    'lift': [('x-1, 2, -1','x+1, 2, -1'), ('-2, 1, y-2','-2, 1, y+2'),
             ('-1, 1, -2, 3','-1, 1, 2, 3'), ('1, -1, 2, -3','1, -1, -2, -3')],
    'collapse': [('(i-1) %','(i+1) %'), ('r[0]+r[2]','r[0]-r[2]')],
    'cut': [('p*q > 0','p*q < 0'), (' < q*q',' <= q*q')]
}

def check_suite(api):
    mm, wm, cs, mono, fl, co, ct = (api[k] for k in MUT)
    need(ct(2, 1, 1, 1) is False and ct(2, 1, 0, 0) is False, 'cut boundary')
    need(ct(2, 4, 3, 2) is False and ct(2, 3, 3, 2) is True and not ct(2, 1, -3, 2), 'cut sign')
    need(mm((2,3,5,7),(-2,4,1,-3)) == (-1,-1,-3,-1), 'matrix product')
    words = 0
    for n in range(5):
        for zs in product(range(-2,3),repeat=n):
            step = (1,0,0,1)
            for j,(p,q,r,s) in enumerate(cs(zs),1):
                need(p*s-q*r == (-1)**j,'adjacent determinant')
                step = (p,r,q,s)
            need(wm(zs) == step,'word vs recurrence')
            words += 1
    lifts = 0
    for x,y in product(range(-10,11),repeat=2):
        a = fl(x,y)
        need(len(a)==4 and all(z != 0 for z in a),'guard nonzero')
        need(wm(a)==tuple(-v for v in wm([x,y])),'four factors')
        lifts += 1
    # All rotation seams, including the first and last index.
    seams = 0
    for n in range(3,12):
        for i in range(n):
            a = [(-1)**j*(j+2) for j in range(n)]
            a[i] = 0
            for b in ([1],[-1,3],[0,2,-3]):
                B, A = co(b,a,i)
                need(len(A)==n-2 and mono(B,A)==mono(b,a),'cyclic collapse')
                seams += 1
    cases = [([1],[2],2),([0],[2,-1,3],2),([1],[-3,0,3,0,2],2),
             ([1],[2,2,2],2),([2],[4],5),([3],[6],10)]
    cases += [(b,fl(a[0],a[1])+a[2:],m) for b,a,m in cases if len(a)>=2 and all(a)]
    phases = 0
    for b,a,m in cases:
        u,t,v,d = mono(b,a)
        need(d==u and t==m*v and u*v>0,'signed Pell')
        stream = list(cs(b+a*22))
        for j in range(len(a)):
            ix = len(b)-1+j
            p,q,_,_ = stream[ix]
            P,Q,_,_ = stream[ix+len(a)]
            need((u*p+t*q,v*p+d*q)==(P,Q),'phase advancement')
            P,Q,_,_ = stream[ix+20*len(a)]
            need(ct(m,1000000,P,Q),'all phase finite cut')
            phases += 1
    return words,lifts,seams,phases

def main():
    path = Path(__file__)
    raw = path.read_bytes()
    need(b'\r' not in raw,'LF')
    src = raw.decode('utf-8')
    tree = ast.parse(src)
    for node in ast.walk(tree):
        need(not isinstance(node,(ast.Assert,ast.Div)), 'syntax')
        need(not (isinstance(node,ast.Constant) and isinstance(node.value,float)), 'float')
        if isinstance(node,ast.BinOp) and isinstance(node.op,ast.Pow):
            need(not (isinstance(node.right,ast.UnaryOp) and isinstance(node.right.op,ast.USub)), 'negative exponent')
    forms = {n.name:ast.get_source_segment(src,n) for n in tree.body if isinstance(n,ast.FunctionDef)}
    base = {k:globals()[k] for k in MUT}
    ws,ls,ss,ps = check_suite(base)
    killed = 0
    for k,edits in MUT.items():
        for old,new in edits:
            function = forms[k]
            need(function.count(old)==1, 'mutation anchor: '+k)
            api = dict(base)
            exec(compile(function.replace(old,new),'<mutant>','exec'),api)
            # Rebind dependent production functions so every selected change is live.
            for name in MUT:
                if name != k:
                    exec(compile(forms[name],'<baseline>','exec'),api)
            try:
                check_suite(api)
            except CheckError:
                killed += 1
                continue
            raise CheckError('surviving mutant '+k+': '+old)
    print('WORDS=%d LIFTS=%d COLLAPSES=%d PHASES=%d' % (ws,ls,ss,ps))
    print('PRODUCTION_FUNCTIONS=%d MUTANTS_KILLED=%d CHECKERROR_ONLY=1' % (len(MUT),killed))

if __name__ == '__main__':
    main()
