"""Independent exact arithmetic model for coupled descent, compound roof and linked Cartier layers."""
import pathlib
import sys

class CheckError(Exception):
    pass

def check(test, name):
    if not test:
        raise CheckError(name)

def elem(a, b=0):
    return a % 5 + 5 * (b % 5)

def add(a, b):
    return elem(a % 5 + b % 5, a // 5 + b // 5)

def neg(a):
    return elem(-(a % 5), -(a // 5))

def mul(a, b):
    x, u = a % 5, a // 5
    y, v = b % 5, b // 5
    return elem(x*y + 2*u*v, x*v + y*u)

def power(c, n):
    v = 1
    for _ in range(n):
        v = mul(v, c)
    return v

def atom(i, x=1):
    return {i: x} if x else {}

def plus(a, b):
    out = dict(a)
    for i, v in b.items():
        z = add(out.get(i, 0), v)
        if z:
            out[i] = z
        else:
            out.pop(i, None)
    return out

def times(a, b):
    out = {}
    for i, c in a.items():
        for j, d in b.items():
            k = tuple(x+y for x, y in zip(i, j))
            out = plus(out, atom(k, mul(c, d)))
    return out

def scale(a, c):
    return {i: mul(v, c) for i, v in a.items() if mul(v, c)}

def pwr(p, n):
    a = atom((0, 0, 0))
    for _ in range(n):
        a = times(a, p)
    return a

def sub(a, b):
    return plus(a, scale(b, 4))

def D(p, axis):
    return {i: mul(c, elem(i[axis])) for i, c in p.items() if i[axis] % 5}

def jac(f, g, h):
    ans = {}
    for i, j, k in ((0,1,2), (1,2,0), (2,0,1)):
        w = sub(times(D(g,j),D(h,k)), times(D(g,k),D(h,j)))
        ans = plus(ans, times(D(f,i),w))
    return ans

X, Y, Z = (atom((1,0,0)), atom((0,1,0)), atom((0,0,1)))
BASE = (X,Y,Z)
def step(f, letter):
    axis,s,src,degree,unit = letter
    g = list(f)
    g[axis] = plus(scale(f[axis],s), scale(pwr(f[src],degree),unit))
    return tuple(g)

def run(f, word):
    for v in word:
        f = step(f,v)
    return f

IN = (0,1,1,2,4)
REV = (0,1,1,2,1)
SHEAR = (1,1,2,3,1)
FLIP = (2,4,0,0,0)
MID = [SHEAR,FLIP]
PATH = [IN,SHEAR,FLIP,SHEAR]

def wedge(a,b,j,k):
    return add(mul(a.get(j,0),b.get(k,0)),neg(mul(b.get(j,0),a.get(k,0))))

def roof(p,a,b,q,ij):
    i,j,k,l = ij
    def term(u,v,w,z):
        return mul(mul(p.get(u,0),q.get(z,0)),wedge(a,b,v,w))
    return add(add(term(i,j,k,l),neg(term(j,i,k,l))),add(neg(term(i,j,l,k)),term(j,i,l,k)))

def grid(i,e):
    return tuple((5**e)*x for x in i)

def defect(p,e,i):
    k,l = grid(i,e),grid(i,e+1)
    return add(p.get(l,0),neg(power(p.get(k,0),5)))

def pulse(k,u):
    p = atom(k,u)
    return plus(p,pwr(p,5))

def ordinary_fifth(p):
    return {grid(i,1):power(c,5) for i,c in p.items()}

def check_all():
    # Elementary tabulation is independent of repeated field multiplication.
    for a in range(25):
        x,u=a%5,a//5
        check(add(a,neg(a))==0 and mul(a,1)==a,"field laws")
        check(power(a,5)==elem(x,-u),"quadratic Frobenius")
    check(mul(5,5)==2 and add(24,6)==0,"extension generator")
    check(power(5,5)==20 and power(5,5)!=5,"not coefficient identity")
    check(times(plus(X,Y),Z)=={(1,0,1):1,(0,1,1):1},"supports")
    check(scale(X,5)=={(1,0,0):5} and scale(X,0)=={},"scaled polynomial")
    check(sub(plus(X,Y),Y)==X,"subtract polynomial")
    check(pwr({},0)=={(0,0,0):1} and pwr(Y,3)=={(0,3,0):1},"polynomial powers")
    check(D(pwr(Y,3),1)=={(0,3,0):3} and D(pwr(Y,5),1)=={},"log derivative")
    check(jac(X,Y,Z)==atom((1,1,1)) and jac(Y,X,Z)==atom((1,1,1),4),"oriented determinant")
    check(jac(plus(X,Y),plus(Y,Z),Z)==atom((1,1,1)),"three-form linearity")
    v=(plus(X,pwr(Y,2)),Y,Z); u=step(v,REV)
    check(step(u,IN)==v,"incoming is invertible")
    z=run(v,MID)
    check(z==(v[0],plus(Y,pwr(Z,3)),scale(Z,4)),"middle exact frame")
    check(step(z,SHEAR)[1]==Y,"terminal cancellation")
    samples=[BASE,v,u,(plus(X,Y),scale(Z,5),plus(X,scale(Y,8)))]
    for f in samples:
        check(run(f,PATH)==run(f,[IN,FLIP]),"nonadjacent inverse excision")
    check([l[0] for l in PATH[1:]]==[1,2,1],"no x exit")
    cols=((0,2,0),(0,0,5),(0,0,7),(0,0,3))
    a,b=pwr(v[2],5),pwr(v[2],7)
    az,bz=pwr(z[2],5),pwr(z[2],7)
    check(a!=az and b!=bz and times(a,b)==times(az,bz),"nonfixed factors")
    check(all(wedge(a,b,i,j)==wedge(az,bz,i,j) for i in cols for j in cols),"second compound invariant")
    check(wedge(a,b,cols[1],cols[2])==1 and wedge(a,b,cols[2],cols[1])==4,"compound orientation")
    c,d=pwr(v[1],2),pwr(z[2],3)
    check(all(sum(i)<3 for i in set(c)|set(v[0])),"common high band blind")
    check(roof(c,a,b,d,cols)==4 and roof(v[0],az,bz,z[1],cols)==1,"split cutoff obstruction")
    for t in ((1,0,2),(0,0,1),(1,1,1)):
        for e in range(3):
            k,l=grid(t,e),grid(t,e+1)
            for c0 in (1,2,5,7,13,24):
                p=plus(atom(k,7),atom(l,11))
                delta=pulse(k,c0); q=plus(p,delta)
                check(delta==plus(atom(k,c0),atom(l,power(c0,5))),"independent linked power")
                check(q.get(k,0)!=p[k] and q.get(l,0)!=p[l],"both layers move")
                check(defect(p,e,t)==defect(q,e,t),"two-layer conservation")
                wrong=plus(p,atom(l,c0))
                check(defect(p,e,t)!=defect(wrong,e,t),"unpaired source not allowed")
    t=(1,1,1)
    for c0 in range(1,25):
        p=jac(scale(X,c0),Y,Z)
        check(defect(p,0,t)==neg(power(c0,5)),"determinant defect")
        check(defect(plus(p,pulse(t,5)),0,t)==defect(p,0,t),"actual three-form coupling")
        q=plus(scale(X,c0),scale(Y,5))
        check(pwr(q,5)==ordinary_fifth(q),"direct mixed Frobenius")
    for i,j,k,l,sign in ((0,1,2,3,1),(1,0,2,3,4),(0,1,3,2,4),(1,0,3,2,1)):
        check(roof(atom(cols[i]),atom(cols[j]),atom(cols[k]),atom(cols[l]),cols)==sign,"four disjoint pivots")
    # Dense coefficients exercise all four independent signs of the exterior determinant.
    vec=[{i: (j+m)%5 for j,i in enumerate(cols)} for m in (0,1,2,3)]
    import itertools
    mat=[[vec[0].get(i,0) if j<2 else 0 for j,i in enumerate(cols)],
         [vec[1].get(i,0) for i in cols], [vec[2].get(i,0) for i in cols],
         [vec[3].get(i,0) if j>=2 else 0 for j,i in enumerate(cols)]]
    det=0
    for perm in itertools.permutations(range(4)):
        parity=sum(perm[i]>perm[j] for i in range(4) for j in range(i+1,4))
        term=1 if parity%2==0 else 4
        for row,col in enumerate(perm):
            term=mul(term,mat[row][col])
        det=add(det,term)
    check(roof(*vec,cols)==det,"independent four-column determinant")

MUTATIONS = (
 ('a % 5 + 5 * (b % 5)','a % 5 + 5 * ((b+1) % 5)'),
 ('a % 5 + b % 5','a % 5 - b % 5'),
 ('a // 5 + b // 5','a // 5 - b // 5'),
 ('-(a // 5)','a // 5'), ('x*y + 2*u*v','x*y + u*v'), ('x*v + y*u','x*v - y*u'),
 ('v = mul(v, c)','v = add(v, c)'), ('if x else {}','if x != 1 else {}'),
 ('dict(a)','{}'), ('add(out.get(i, 0), v)','mul(out.get(i, 0), v)'),
 ('out.pop(i, None)','out[i] = 0'),('tuple(x+y for','tuple(x+2*y for'),
 ('atom(k, mul(c, d))','atom(k, add(c, d))'),('mul(v, c) for i','add(v, c) for i'),
 ('a = atom((0, 0, 0))','a = atom((0, 1, 0))'),('scale(b, 4)','scale(b, 1)'),
 ('elem(i[axis])','elem(i[(axis+1)%3])'), ('if i[axis] % 5','if i[axis] % 5 == 0'),
 ('D(g,k),D(h,j)','D(g,j),D(h,k)'), ('D(f,i),w','D(f,j),w'),
 ('scale(f[axis],s)','scale(f[axis],1)'), ('pwr(f[src],degree)','pwr(f[src],degree+1)'),
 ('for v in word:','for v in reversed(word):'), ('(0,1,1,2,4)','(0,1,1,2,1)'),
 ('(1,1,2,3,1)','(1,1,2,2,1)'), ('(2,4,0,0,0)','(2,2,0,0,0)'),
 ('neg(mul(b.get(j,0),a.get(k,0)))','mul(b.get(j,0),a.get(k,0))'),
 ('(5**e)*x','(5**(e+1))*x'), ('neg(power(p.get(k,0),5))','neg(p.get(k,0))'),
 ('plus(p,pwr(p,5))','plus(p,pwr(p,4))'), ('grid(i,1):power(c,5)','grid(i,1):c'),
 ('neg(term(j,i,k,l))','term(j,i,k,l)'), ('neg(term(i,j,l,k))','term(i,j,l,k)'),
)

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    check(sys.version_info[:2] >= (3, 9), "Python 3.9+ required")
    import tempfile
    check_all()
    # Materialize distinct source edits and execute each from its physical file.
    original=pathlib.Path(__file__).read_text(encoding='utf-8').split('\nMUTATIONS = (',1)[0]
    killed=0
    with tempfile.TemporaryDirectory() as loc:
        for index,(old,new) in enumerate(MUTATIONS,1):
            check(original.count(old)==1,'nonunique control %d'%index)
            p=pathlib.Path(loc,'mutant_%02d.py'%index)
            p.write_text(original.replace(old,new),encoding='utf-8')
            ns={}
            exec(compile(p.read_text(encoding='utf-8'),str(p),'exec'),ns)
            try:
                ns['check_all']()
            except ns['CheckError']:
                killed+=1
            else:
                raise CheckError('control survived: %d'%index)
    print('F5 / F25: exact determinant, split exterior roof, nonadjacent inverse, linked Cartier law')
    print('independent mathematical controls rejected: %d/%d'%(killed,len(MUTATIONS)))

if __name__=='__main__':
    main()
