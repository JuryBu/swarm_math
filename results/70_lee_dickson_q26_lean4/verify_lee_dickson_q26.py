#!/usr/bin/env python3
"""Independent check of the two fixed six-dimensional examples, with the constant coefficient first."""
import sys
import math
from itertools import product
class CheckError(Exception):
    pass
def check(pred, label):
    if not pred:
        raise CheckError(label)
Z = (0,)*6
I = (1,0,0,0,0,0)
G = (0,1,0,0,0,0)
MOD = (3,6,4,5,1,0,1)
E = tuple(tuple(int(i==j) for j in range(6)) for i in range(6))
def add(u,v):
    return tuple((a+b)%7 for a,b in zip(u,v))
def sub(u,v):
    return tuple((a-b)%7 for a,b in zip(u,v))
def scale(k,v):
    return tuple(k*a%7 for a in v)
def mul(u,v):
    a=[0]*11
    for i,x in enumerate(u):
        for j,y in enumerate(v):
            a[i+j]+=x*y
    for n in range(10,5,-1):
        for k in range(6):
            a[n-6+k]-=a[n]*MOD[k]
    return tuple(x%7 for x in a[:6])
def power(u,n):
    ret=I
    while n:
        if n%2: ret=mul(ret,u)
        n//=2
        u=mul(u,u)
    return ret
def rank(cols):
    aa=[list(x) for x in zip(*cols)]
    i=0
    for j in range(6):
        p=next((k for k in range(i,6) if aa[k][j]%7),None)
        if p is None: continue
        aa[i],aa[p]=aa[p],aa[i]
        aa[i]=list(scale(pow(aa[i][j],5,7),aa[i]))
        for k in range(6):
            if k!=i: aa[k]=list(sub(aa[k],scale(aa[k][j],aa[i])))
        i+=1
    return i
def run():
    check(sys.version_info[:2] >= (3, 9),'Python 3.9 or newer required')
    check(power(G,117648)==I and all(power(G,117648//r)!=I for r in (2,3,19,43)), 'primitive-root constant tests')
    check(16*9*19*43==117648,'order factors')
    check(add(power(G,6),add(power(G,4),add(scale(5,power(G,3)),add(scale(4,power(G,2)),add(scale(6,G),scale(3,I))))))==Z,'stated modulus')
    labels=[power(G,19608*j) for j in range(6)]
    check(len(set(labels))==6,'distinct six labels')
    for e,s,t,mu,w in ((26,2,4,2,(0,2,3,4,1,1)),(75073,1,4,1,(0,0,6,5,1,1))):
        b=power(G,e); c=add(I,b)
        check(power(b,19608)==labels[s] and power(c,19608)==labels[t],'actual cosets')
        check([sum(7**a for a in range(j))%6 for j in range(6)]==list(range(6)) and math.gcd(math.gcd(s,t),6)==mu,'index rule and gcd')
        def L(x):
            return sub(sub(mul(c,power(x,7**t)),x),mul(b,power(x,7**s)))
        check(rank([L(x) for x in E])==4,'rank four')
        ker={add(scale(r,I),scale(v,w)) for r,v in product(range(7),repeat=2)}
        check(len(ker)==49 and all(L(x)==Z for x in ker),'nullspace certificate')
        fixed={x for x in ker if power(x,7**mu)==x}
        check(len(fixed)==7**mu,'actual fixed subfield')
        if e==26:
            check(all(power(x,48)==I for x in ker-{Z}),'proper order bound')
            p=[x for x in ker if power(x,48)==I and power(x,24)!=I and power(x,16)!=I]
            check(len(p)==16 and w in p,'order-48 elements')
            check(all({add(scale(r,x),scale(v,power(x,7))) for r,v in product(range(7),repeat=2)}==ker for x in p),'relative normality')
        else:
            check(c==power(G,27850) and L(mul(w,w))!=Z,'example 12 nonclosure')
    return 'FIXED_TWO_EXAMPLES_VERIFIED'
def main():
    sys.stdout.reconfigure(encoding='utf-8',newline='\n')
    sys.stderr.reconfigure(encoding='utf-8',newline='\n')
    print(run())
if __name__=='__main__':
    main()
