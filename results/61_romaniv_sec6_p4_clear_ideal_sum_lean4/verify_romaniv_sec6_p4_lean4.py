#!/usr/bin/env python3
# Finite independent controls only. Nothing here proves the infinite witness.
import sys
import ast
import hashlib
import math
import os
from pathlib import Path
import subprocess
import tempfile

class CheckError(Exception):
    pass

def check(ok, label):
    if not ok:
        raise CheckError(label)

def model_gf(x, y):
    a = (x & 1) * (y & 1)
    b = (x >> 1) * (y >> 1)
    cross = (x & 1) * (y >> 1) ^ (x >> 1) * (y & 1)
    return (a ^ b) | ((cross ^ b) << 1)

def model_add(p, q):
    out = dict(p)
    for key, c in q.items():
        v = out.get(key, 0) ^ c
        if v:
            out[key] = v
        else:
            out.pop(key, None)
    return out

def model_mul(p, q):
    out = {}
    for (i, j), c in p.items():
        for (k, l), d in q.items():
            key = (i + k, j + l)
            v = out.get(key, 0) ^ model_gf(c, d)
            if v:
                out[key] = v
            else:
                out.pop(key, None)
    return out

def model_named(b, c, m, j, k):
    # y exponent m may be negative; named factors j,k must be cleared first.
    p = {(0, m): c}
    x = {(1, 0): 1}
    for _ in range(j):
        p = model_mul(p, x)
    xb = model_add(x, b)
    for _ in range(k):
        p = model_mul(p, xb)
    return p

def model_decode(n):
    d = 0
    while (d + 1) * (d + 2) // 2 <= n:
        d += 1
    m = n - d * (d + 1) // 2
    return d - m, m

def model_dual(a, b):
    # F4[e]/e^2, lower two bits hold the residue.
    lo = model_gf(a & 3, b & 3)
    hi = model_gf(a & 3, b >> 2) ^ model_gf(a >> 2, b & 3)
    return lo | (hi << 2)

def model_pairmul(x, y):
    return model_dual(x[0], y[0]), model_dual(x[1], y[1])

def model_pairsum(x, y):
    return x[0] ^ y[0], x[1] ^ y[1]

def model_synthetic(p, b):
    # For p=c0+c1*X+..., return (p(b), coefficients of its monic quotient).
    carry = 0
    backward = []
    for c in reversed(p):
        backward.append(carry)
        carry = c ^ model_gf(b, carry)
    return carry, tuple(reversed(backward[1:]))

def model_peel(p, b):
    # b distinct from zero. Named-factor orders and remaining polynomial.
    p = tuple(p)
    while p and p[-1] == 0:
        p = p[:-1]
    if not p:
        return None
    orders = [0, 0]
    for i, root in enumerate((0, b)):
        while len(p) > 1:
            r, q = model_synthetic(p, root)
            if r != 0:
                break
            orders[i] += 1
            p = q
    return tuple(orders), p

def check_models():
    table = ((0,0,0,0),(0,1,2,3),(0,2,3,1),(0,3,1,2))
    for i in range(4):
        for j in range(4):
            check(model_gf(i,j) == table[i][j], "field")
    p = {(1,0):2,(0,-1):1}
    q = {(1,0):2,(1,-1):3}
    check(model_add(p,q) == {(0,-1):1,(1,-1):3}, "addition")
    check(model_add(p,{(1,0):1})[(1,0)] == 3, "addition")
    check(model_mul(p,q) == {(2,0):3,(2,-1):1,(1,-1):2,(1,-2):3}, "convolution")
    seed = {(0,0):1,(0,1):1}
    check(model_named(seed,2,-1,1,1) == {(2,-1):2,(1,-1):2,(1,0):2}, "named")
    for d in range(99):
        for m in range(d+1):
            n = d*(d+1)//2 + m
            check(model_decode(n) == (d-m,m) and d-m <= n, "schedule")
    for a in range(16):
        for b in range(16):
            lo = table[a%4][b%4]
            hi = table[a%4][b//4] ^ table[a//4][b%4]
            check(model_dual(a,b) == lo+4*hi,"dual")
    check(model_pairmul((6, 9), (11, 14)) == (table[2][3] | ((table[1][3] ^ table[2][2]) << 2),
          table[1][2] | ((table[2][2] ^ table[1][3]) << 2)), "pair multiplication")
    check(model_pairsum((2, 9), (3, 14)) == (1, 7), "pair addition")
    check(model_freeze({(1,2): 3, (0,1): 1}) == (((0,1),1), ((1,2),3)), "sparse keys")
    for b in (0,1,2,3):
        for p in ((), (2,), (0,3,1), (1,2,3,1), (3,2,0,1,0)):
            r,q = model_synthetic(p,b)
            check(len(q) == max(0, len(p)-1), "synthetic")
            lift = [r] + [0] * len(q)
            for i, e in enumerate(q):
                lift[i] ^= table[e][b]
                lift[i+1] ^= e
            check(tuple(lift) == (p or (0,)), "synthetic")
    check(model_peel((0,0),2) is None, "peeling")
    check(model_peel((0,0,2,1,0),2) == ((2,1),(1,)), "peeling")
    check(model_peel((1,2,1),2) == ((0,0),(1,2,1)), "peeling")
    return table

def model_freeze(p):
    return tuple(sorted(p.items()))

def named_controls():
    B = 2
    lock = {(0,0):1,(0,1):1}
    safe1 = {(0,0):1,(0,2):1}
    safe2 = {(0,0):1,(0,3):1}
    leak = {(0,0):2,(0,1):2}
    boxes = witness = 0
    for b in (safe1,safe2,leak):
        images = {}
        for j in range(-B,B+1):
            for k in range(-B,B+1):
                for m in range(-B,B+1):
                    for c in (1,2,3):
                        vec = model_named(b,c,m,j+B,k+B)
                        key = model_freeze(vec)
                        check(key not in images, "distinct named units in bounded box")
                        images[key] = (c,m,j,k)
        for target in (1,2,3):
            target_poly = model_mul(model_mul(lock,{(0,0):target}),model_named(b,1,0,B,B))
            hits = []
            for key, u in images.items():
                other = images.get(model_freeze(model_add(target_poly,dict(key))))
                if other is not None:
                    hits.append((u,other))
            check(len(hits) >= 2, "old witnesses remain")
            if b != leak:
                check(len(hits)==2 and all(u[0]==target and v[0]==target and u[2:]==(0,0)
                      and v[2:]==(0,0) and {u[1],v[1]}=={0,1} for u,v in hits),"bounded no leak")
            else:
                check(any(u[0] != target for u,v in hits),"associate leak control")
            witness += len(hits)
            boxes += 1
    check(model_named({},1,0,3,0)==model_named({},1,0,0,3),"zero guard")
    for d in range(1,257):
        interior = any(math.comb(d,i) & 1 for i in range(1,d))
        check(interior == bool(d & (d-1)),"binomial parity")
    return boxes,witness

def fiber_control():
    rows = [(a,b) for a in range(16) for b in range(16) if a%4==b%4]
    units = {x for x in rows if any(model_pairmul(x,y)==(1,1) for y in rows)}
    reg = {x for x in rows if any(model_pairmul(model_pairmul(x,u),x)==x for u in units)}
    sums = {model_pairsum(u,v) for u in units for v in units}
    clear = {model_pairsum(r,u) for r in reg for u in units}
    axes = ({x for x in rows if x[0]==0},{x for x in rows if x[1]==0})
    check(len(rows)==64 and len(units)==48,"finite fiber cardinalities")
    check(reg == units | {(0,0)} and clear==sums | units,"connected characterization")
    for axis in axes:
        check(axis <= sums and all(model_pairmul(x,t) in axis for x in axis for t in rows),"axis")
    check(sums==set(rows),"finite positive control, not the counterexample")
    return len(rows),len(units)

def audit_code(src):
    tree = ast.parse(src)
    for node in ast.walk(tree):
        check(not isinstance(node,ast.Assert),"source assert")
        check(not isinstance(node,ast.Constant) or not isinstance(node.value,float),"source float")
        check(not isinstance(node,ast.BinOp) or not isinstance(node.op,ast.Div),"source division")
        if isinstance(node,ast.BinOp) and isinstance(node.op,ast.Pow):
            check(isinstance(node.right,ast.Constant) and type(node.right.value) is int and node.right.value>=0,
                  "source exponent")
    return {n.name for n in tree.body if isinstance(n,ast.FunctionDef) and n.name.startswith("model_")}

# Concatenated anchors ensure each target occurs once in its own function.
MUT = {
 "model_freeze": (("sorted(p.items())","sorted(p.items(), reverse=True)"), ("tuple(sorted","list(sorted")),
 "model_pairmul": (("x[0], y[0]","x[1], y[0]"), ("x[1], y[1]","x[1], y[0]")),
 "model_pairsum": (("x[0] ^ y[0]", "x[0] | y[0]"), ("x[1] ^ y[1]", "x[1] | y[1]")),
 "model_synthetic": (("backward.append(carry)","backward.append(c)"), ("c ^ model_gf","c | model_gf")),
 "model_peel": (("orders[i] += 1","orders[i] += 2"), ("enumerate((0, b))","enumerate((b, 0))")),
 "model_gf": (("return (a ^ b)", "return (a | b)"), ("((cross ^ b) << 1)", "((cross | b) << 1)")),
 "model_add": (("out = dict(p)", "out = {}"), ("out.get(key, 0) ^ c", "out.get(key, 0) | c")),
 "model_mul": (("key = (i + k, j + l)", "key = (i + l, j + k)"),
               ("out.get(key, 0) ^ model_gf(c, d)", "out.get(key, 0) ^ c")),
 "model_named": (("p = {(0, m): c}", "p = {(0, m): 1}"), ("xb = model_add(x, b)", "xb = x")),
 "model_decode": (("return d - m, m", "return m, d - m"), ("// 2 <= n:", "// 2 < n:")),
 "model_dual": (("return lo | (hi << 2)", "return lo | (hi << 1)"),
                 ("model_gf(a >> 2, b & 3)", "model_gf(a >> 2, b >> 2)"))
}
def mutation_suite(src):
    check(audit_code(src)==set(MUT),"mutation inventory")
    tree=ast.parse(src)
    count=0
    with tempfile.TemporaryDirectory(prefix="romaniv-verify-") as td:
        for fn in tree.body:
            if not isinstance(fn,ast.FunctionDef) or fn.name not in MUT:
                continue
            lines=src.splitlines(keepends=True)
            orig="".join(lines[fn.lineno-1:fn.end_lineno])
            for before,after in MUT[fn.name]:
                check(orig.count(before)==1 and before!=after,"physical mutation anchor")
                file=Path(td).joinpath("mutant"+str(count)+".py")
                patch=orig.replace(before,after)
                file.write_bytes(("".join(lines[:fn.lineno-1])+patch+"".join(lines[fn.end_lineno:])).encode("utf-8"))
                env=dict(os.environ,PYTHONUTF8="0")
                proc=subprocess.run([sys.executable,"-B","-S",str(file),"--child"],env=env,capture_output=True,timeout=40)
                expected={"model_gf":"field","model_add":"addition","model_mul":"convolution",
                          "model_named":"named","model_decode":"schedule","model_dual":"dual",
                          "model_freeze":"sparse keys","model_pairmul":"pair multiplication",
                          "model_pairsum":"pair addition","model_synthetic":"synthetic","model_peel":"peeling"}[fn.name]
                check(proc.returncode==1 and not proc.stdout and proc.stderr==("CheckError:"+expected+"\n").encode(),
                      "unexpected mutant outcome: "+fn.name+" "+str(proc.returncode))
                count+=1
    return count

def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src=Path(__file__).read_bytes()
    check(b"\r" not in src,"source LF")
    if sys.argv[1:]==["--child"]:
        check_models()
        return
    check(not sys.argv[1:],"unexpected arguments")
    check_models()
    boxes,witness=named_controls()
    n,u=fiber_control()
    killed=mutation_suite(src.decode("utf-8"))
    print("F4=16 Laurent_signed_boxes=%d ordered_hits=%d binomial_rows=256"%(boxes,witness))
    print("Cantor_positions=4950 dual_fiber=%d units=%d; finite positive control"%(n,u))
    print("Monic reconstruction: 20 rows; distinct-factor peeling and zero controls passed.")
    print("physical_python_mutants=%d/%d; deaths=CheckError only"%(killed,killed))
    print("Finite controls only: no inference of an infinite ring witness.")
if __name__=="__main__":
    try:
        main()
    except CheckError as e:
        sys.stderr.write("CheckError:"+str(e)+"\n")
        sys.exit(1)
