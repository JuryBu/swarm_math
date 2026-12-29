"""Finite rank and circuit certificates. Larger labels are lower in the displayed order."""
import ast
from collections import Counter
from functools import lru_cache
from itertools import combinations
import os
from pathlib import Path
import subprocess
import sys
import tempfile
import zlib
import base64

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def check(ok, name):
    if not ok:
        raise ValueError(name)


def bits(s):
    return [1 << i for i in range(s.bit_length()) if s & (1 << i)]


def size(s):
    return bin(s).count("1")


def subset(s, t):
    return s & t == s


def linemask(word):
    return sum(1 << int(i) for i in word)


LINES = "0167 023 1245 138 048 346 05 357 268 56 27 47 58 78".split()


def rank_three(n, blocks):
    lines = [linemask(b) for b in blocks]
    pairs = [sum(v) for v in combinations(bits((1 << n) - 1), 2)]
    check(all(sum(subset(p, l) for l in lines) == 1 for p in pairs), "pair partition")
    return [min(3, size(s)) if not any(subset(s, l) for l in lines) else min(2, size(s))
            for s in range(1 << n)]


def axiom(r):
    e = len(r) - 1
    check(r[0] == 0, "empty rank")
    check(all(0 <= a <= size(s) for s, a in enumerate(r)), "rank bounds")
    for s, a in enumerate(r):
        for x in bits(e ^ s):
            check(a <= r[s | x] <= a + 1, "monotone unit increments")
        for t, b in enumerate(r):
            check(a + b >= r[s & t] + r[s | t], "rank submodularity")
    ind = [s for s, a in enumerate(r) if size(s) == a]
    check(all(s ^ p in ind for s in ind for p in bits(s)), "hereditary")
    for s in ind:
        for t in ind:
            if size(s) < size(t):
                check(any(s | p in ind for p in bits(t & ~s)), "augmentation")


def lattice(r):
    e = len(r) - 1
    flats = [s for s, a in enumerate(r) if all(r[s | p] > a for p in bits(e ^ s))]
    modular = {s for s in flats if all(r[s] + r[t] == r[s & t] + r[s | t] for t in flats)}
    chains = {0}
    mu = {}
    coeff = [0] * (r[e] + 1)
    for f in flats:
        if f in modular and any(subset(g, f) and r[f] == r[g] + 1 for g in chains):
            chains.add(f)
        mu[f] = -sum(v for g, v in mu.items() if subset(g, f)) if f else 1
        coeff[r[e] - r[f]] += mu[f]
    return e in chains, coeff, flats, modular


def circuits(r):
    return [s for s, a in enumerate(r) if size(s) > a and all(size(s) - 1 == r[s ^ p] for p in bits(s))]


def literal(r, order):
    cs = circuits(r)
    pos = {p: j for j, p in enumerate(order)}
    tr = [c for c in cs if size(c) == 3]
    obligations = 0
    for c in cs:
        if size(c) < 4:
            continue
        low = max(bits(c), key=pos.get)
        for i in bits(c ^ low):
            obligations += 1
            ok = False
            for tri in tr:
                uv = tri & (c ^ i)
                if size(uv) == 2:
                    w = tri ^ uv
                    if pos[w] < max(pos[p] for p in bits(uv)):
                        ok = True
                        break
            if not ok:
                return False, obligations
    return True, obligations


def order_search(r):
    e = len(r) - 1
    large = [c for c in circuits(r) if size(c) >= 4]
    third = {a | b: sum(p for p in bits(e ^ (a | b)) if r[a | b | p] == 2)
             for a, b in combinations(bits(e), 2)}

    def unsupported(s):
        return not any(third[a | b] for a, b in combinations(bits(s), 2))

    if any(sum(unsupported(c ^ i) for i in bits(c)) >= 2 for c in large):
        return None

    def visit(old, broken, seq):
        if old == e:
            return seq
        for p in bits(e ^ old):
            new = old | p
            newbad = broken + tuple(p | q for q in bits(old) if third[p | q] & old)
            if any(not any(subset(b, c ^ i) for b in newbad)
                   for c in large if c & p and subset(c, new) for i in bits(c ^ p)):
                continue
            found = visit(new, newbad, seq + (p,))
            if found is not None:
                return found
        return None
    return visit(0, (), ())


def gf_mul(a, b):
    ans = 0
    while b:
        if b & 1:
            ans ^= a
        b >>= 1
        a <<= 1
        if a & 4:
            a ^= 7
    return ans


def field_model():
    pts = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 0, 1), (0, 1, 1),
           (0, 1, 2), (1, 1, 0), (2, 1, 0), (1, 1, 1)]
    def det(a, b, c):
        value = 0
        for i in range(3):
            for j in range(3):
                if i != j:
                    value ^= gf_mul(a[i], gf_mul(b[j], c[3 - i - j]))
        return value
    bases = [sum(1 << i for i in t) for t in combinations(range(9), 3) if det(*(pts[i] for i in t))]
    return ranks_bases(9, bases)


def ranks_bases(n, bases):
    return [max(size(s & b) for b in bases) for s in range(1 << n)]


def rank_three_census(limit):
    counts, misses = Counter(), Counter()

    def visit(n, lines, clean):
        counts[n] += 1
        if not any(all(k & h for h in lines) for k in lines):
            misses[n] += 1
        if n == limit:
            return
        p = 1 << n
        def add(j, used, chosen):
            leftover = (p - 1) ^ used
            if not any(subset(g, leftover) for g in clean):
                extra = [p | q for q in bits(leftover)]
                changed = [k | p if k in chosen else k for k in lines]
                visit(n + 1, changed + extra, clean + extra)
            for idx in range(j, len(lines)):
                k = lines[idx]
                if not k & used:
                    add(idx + 1, used | k, chosen + (k,))
        add(0, 0, ())

    for m in range(2, limit):
        star = [(1 << m) | p for p in bits((1 << m) - 1)]
        visit(m + 1, [(1 << m) - 1] + star, [3] + star)
    return counts, misses


def core():
    r = rank_three(9, LINES)
    axiom(r)
    check(gf_mul(2, 2) == 3 and gf_mul(2, 3) == 1, "field polynomial")
    check(field_model() == r, "vector realization")
    check(r[7] == 3 and r[13] == 2, "basic ranks")
    ss, chi, fs, ms = lattice(r)
    check(not ss and chi == [-16, 24, -9, 1], "nonmodularity and characteristic polynomial")
    check(len(fs) == 25 and len(ms) == 11, "flat counts")
    check(Counter(size(c) for c in circuits(r)) == {3: 14, 4: 48}, "circuit profile")
    check(literal(r, bits(511)) == (True, 144), "direct MAT deletions")
    check(not literal(r, bits(511)[::-1])[0], "direction sensitivity")
    found = order_search(r)
    check(found is not None and literal(r, found)[0], "order finder")
    # Fano is the restriction deleting 5 and 7 in this labeling.
    fpts = [1 << i for i in (0, 1, 2, 3, 4, 6, 8)]
    f = [r[sum(fpts[i] for i in range(7) if s & (1 << i))] for s in range(128)]
    check(lattice(f)[0] and order_search(f) is not None and len(circuits(f)) == 14, "Fano")
    u = [min(3, size(s)) for s in range(16)]
    check(not lattice(u)[0] and order_search(u) is None, "uniform")
    check(lattice([size(s) for s in range(16)])[:2] == (True, [1, -4, 6, -4, 1]), "Boolean")
    cts, neg = rank_three_census(9)
    check(list(cts[i] for i in range(3, 10)) == [1, 4, 13, 48, 223, 1518, 14353], "ordered census")
    check(dict(neg) == {9: 980}, "ordered counterexamples")


CATALOG = (
    b'c-m#!F>hSQ5y0^yjuKN@Umy;@Kmd1674U<oO7a1&NFg|f<4TQP1TnibLEwA=Ljr=B78GhNq;TOvr6QcEB|rpM(Bj'
    b'ZI2+L%(`|{rI%zqECsvl-{X6NmD_jnRDpUsB$XFi*`9f|6gSW{^##74QMtg%c*RYajFl8xGLQXy7SlV{y1ZwkbM*'
    b'80G@KsLPTYWoJJ3d|DNV-m4IENJX8>mCnD^<|6Q<Af%K9sRS)k)4#0pwJ|&lXfmug;+h8s!S|LL>D0|*2U4;MI>F'
    b'$^p@D$gtYUyUE8RD-gHeBvm-l=rqYy&<u-j&G^IC_+F7DdHJcp{!~T&zro;Z>PgJUWiwRkkM`xx?HWyPM=Bol-g6'
    b'^RbRUsR@3aVW)vovK@Bo>E&UYU|*W#|fMZOUZpb>#N^A+1PEklJ-LB_vIeb&++WBGPrjI?*dCTxC^2Yf~oMCN1?s'
    b'P>+epYc|t4>r_<<335%5ibzGIB2p21MWG_@s31XB;aTTd=PfHtAe@HKS>jIYr7DmOWJ5c@%;{$CW#$f!io{~OTa('
    b'0M-m;O}7<c4M$zr|26LZ9zAg>ZSOWaXFuT0iYWatWLZOUZp^Wyj%IX<gR4y{aUvcAisGt(K_vuTeNdsHPPT^R-R('
    b'zIcn@1nv};n$`!)-i!Ffk;<Cwwth<_%7D5hp>m(9*L{e_rZ#{K$VacvO?CA^<;f&5<2Ufp(&uXDYGsYQzRC9jLtE'
    b'dJnP!&^7dKrR%r_8rD;Rfcd@RWTH($V?hK#l6`$#*wJDR$R77I2$CAmDwF&esu;MMS;w@0c9)UdqT|)2DuETRK-h'
    b'P5LiOQ4pWPQ&@veB|%Q1Jy7j+ontMU#*fvh8y;X+w5H))VtRW)%x|Td>=LJr?Y-p!0&x3py|8yf`CvrZM5vgj18j'
    b'u1GjPyIWNS**eZ;R5oQ|*(zKl7JG~?o~)h0hWR$kx6!GdanGOGcY#rH*ik`Rq3`ylY|6y4Rp=~Lwr)Y~f~=ltmDU'
    b'Oq2vco_9TlWgZJ27qR2!z+Fx7^sHagW)&fqEgK4rJ3?DmvBp3-I1g4m+R&brF}2jizC)jcL{n=&y~FePHCm?E)QW'
    b'1iZoj1m%6WZm=)#pG2&R>(@v7P7@UPd{r-R77GnUuM3{eA%X2GX1i?X__*ztP@OnY|>elbY5m^d*@7->Fa<>hzS)'
    b'!KbwBin0<dV-6J=c9&|ah+~4Ex6(&I!lZ0$lQbl6Z{b+K;rf1g_Oo?owA`*+lgqUcTGWboEV-{CWyeSbIe<&lTa%'
    b'3G9u4fC`)Wtd>CKg-KZ>85ZirQ7O309GqbXmoME(@kwFv~)^$X*lMbZNGqP$@h5cG7>m-PKWkM=wo@m_y61$NMur'
    b'`=*QpT~uvZw<SA0iQl7dCT03n6%<X5tg~3AV*HAa0$QsQ>k|DE>(cnmyh&ImOdxa?Dum9{TSZl<EmUM;+4_a}wrb'
    b'7wuIuMW<%l_pMb<@~U|rvJO+r@aBCNAX*G#%*(lwK=nRGo|4_(&fx@X^;u7<9J0<wLtsO?w&rs@6f?a7(co`_M2S'
    b'Q=KUK*jlvzMOQ)lXJ;aGAayR0Xb8#?D^1T>&`Q=)a6b8v)H#Tn~s}!+An#=M+IUw!IlZOOt59&E&FcScgw!pao@3'
    b'X_Ab@$G^U6IT}(P=T~$J&Dr5_>NNjqen|juvg-X&p)b_n%-z#>zqVpB~uIP6~zpMC;b?;bbdtAlq^tVaB<JzjSN{'
    b'C6DzRDwK%B;(_?wZ=`++`JOXR-CNt9JhF+U~-rxT90m+F5M9GW~1$4*g@&Z~ks)HA;5$SanV8I(LnycKF$F>*{H!'
    b'O4ZlIzIJ&>9-XODxvqLh?Zche?eT1%e;+q_bk<c&e;((X9of$cRWL<ju^@+*rXSBuCsdr!<<quD`*x#x(B;t5bdT'
    b')4?@f1W7yCr1BI?--Q(|38h;`GaR`u9)Ld8io{qce6)0dNu_1RT<Qzn)Ra%f>XVciMq{`AbGdt9|=yeW4%v@o5Jt'
    b'+faCgsF<D5GxV=!t{vjqgF9KYuaU!Lrc^2)Tur&J)+{#1JlE4-R$souT9k?Xu4a|O3lvZyK<^XOz(M<sDy00A61!'
    b'Hy&sdVS$Cbg99mS(ob5K#^P7~2wbN)?n(AqcfA*-gt89Jl@Efc<d_qmRN{Cezl_%zh&?KxIzfd6GRZOnM0-ZzJQS'
    b'8d5pfUCcvJ>+rN7g0Ov!`9sbWOie7AwTckW`si4yazouiIM+MRYT%kgdupu~->)R7{ar6q67OT~q{LwPm+$*-=EH'
    b'ODjrXT?k!dU$)qNyS7oTD|T&0{apSVV(r&ds$LU&9bR>%rWd+y&hs~KzvV%ejY3QUI#+F1mfe10`tg^icczEl?!q'
    b'4TXpehT<;c2>#B@ydxR{p2{?HXnAF;<r4@`60?S@%ynB}I;QtH1Im=f|`f&%iUQ`Vib?$n_p(_b<=Q{Axd&0yJ^W'
    b'L<8alYL%Ht8LXbi`I_vUBPrpOlO&Nq`IK?;yL=tYA@L1;**O}GoG*+Pgs=@tItN$x#`l@-B5co^jJhURj<RTt{WA'
    b'*#3WytE=^CUcv9aRRWYD*6SYs|N!5$+na=VeJnU-g4sVaz6H%4B#Pt3Y%_iNuJ=7DbD#)W}=yTJ1hmO&&Q0x5f!_'
    b'#)oRRNuwesJhM`WV$Nd$)7F3sn)-vu{6j@9<L>#imS5KOa@TD<H2DD#Ul$y7qK7IdoLDXU|$yQJoUgXQN6~dN14W'
    b'@J+c(Ozpmnch2^h+1;x0=o$Ll)b3W*u}beuRY2#a9~`=mK5nx6Q58|UANBtes19~iOhU}|9i{tDUocQK&4;_zSaq'
    b'-?-xbiCrn%U<`S@K5CDZ$Wv|?{#{YC}Uv)`d_nr4@O9Z*8IcljR`cR3eR?y`yl+jmqzZ;<Xgo3q=T-RA5zei<_zb'
    b'p>SoW*?IMFd@3k$?kQrZgzBF8jw5qY4#A^LkB-I?foCIIhPO'
)


def all_rank_census():
    data = zlib.decompress(base64.b85decode(CATALOG))
    bins = Counter()
    for i in range(0, len(data), 10):
        rk = data[i]
        enc = int.from_bytes(data[i + 1:i + 10], "big")
        masks = [s for s in range(256) if size(s) == rk]
        bases = [s for j, s in enumerate(reversed(masks)) if enc & (1 << j)]
        r = [-1] * 256
        for b in bases:
            r[b] = rk
        for s in range(255, -1, -1):
            if r[s] < 0:
                if any(r[s | p] == size(s) + 1 for p in bits(255 ^ s)):
                    r[s] = size(s)
        for s in range(256):
            if r[s] < 0:
                r[s] = max(r[s ^ p] for p in bits(s))
        ss = lattice(r)[0]
        bins[rk, "all"] += 1
        if not ss:
            bins[rk, "tested"] += 1
            check(order_search(r) is None, "eight-point exception")
    return sorted(bins.items())


def extra_examples():
    def fromblocks(n, blocks):
        lines = [linemask(b) for b in blocks]
        for p, q in combinations(bits((1 << n) - 1), 2):
            if not any(subset(p | q, l) for l in lines):
                lines.append(p | q)
        return [min([3, size(s)] + [2 for l in lines if subset(s, l)]) for s in range(1 << n)]
    a = {(x, y): 3 * x + y for x in range(3) for y in range(3)}
    blocks = ["".join(str(a[x, (b + d * x) % 3]) for x in range(3)) for b in range(3) for d in range(3)]
    blocks += ["".join(str(a[x, y]) for y in range(3)) for x in range(3)]
    aff = fromblocks(9, blocks)
    papp = "012 345 046 136 057 237 158 248".split()
    fano = "013 024 056 125 146 236 345".split()
    four = [sum(v) for v in combinations(bits(255), 4)]
    holes = {linemask(s) for s in "0123 0145 0167 2345 2367".split()}
    result = {}
    for k, r in [("AG", aff), ("MacLane", aff[:256]), ("non-Fano", fromblocks(7, fano[:-1])),
                 ("Pappus", fromblocks(9, papp + ["678"])), ("non-Pappus", fromblocks(9, papp)),
                 ("Vamos", ranks_bases(8, [s for s in four if s not in holes]))]:
        o = order_search(r)
        check(o is None or literal(r, o)[0], "example order")
        result[k] = (o is not None, lattice(r)[0])
    return result



def rank_three_order(r):
    e = len(r) - 1
    thirds = {p | q: sum(w for w in bits(e ^ (p | q)) if r[p | q | w] == 2)
              for p, q in combinations(bits(e), 2)}
    def visit(old, edges, seq):
        if old == e:
            return seq
        for p in bits(e ^ old):
            neighbors = sum(q for q in bits(old) if not thirds[p | q] & old)
            if r[old] == 3 and any(subset(pair, neighbors) for pair in edges):
                continue
            out = visit(old | p, edges + tuple(p | q for q in bits(neighbors)), seq + (p,))
            if out is not None:
                return out
        return None
    return visit(0, (), ())


def more_examples():
    def ranks(n, bs):
        pairs = [sum(z) for z in combinations(bits((1 << n) - 1), 2)]
        blocks = [sum(1 << i for i in b) for b in bs]
        blocks += [p for p in pairs if not any(subset(p, l) for l in blocks)]
        check(all(sum(subset(p, q) for q in blocks) == 1 for p in pairs), "benchmark geometry")
        return [min([3, size(s)] + [2 for l in blocks if subset(s, l)]) for s in range(1 << n)]
    blocks = [(1, 3, 10, 9), (2, 4, 10, 6), (3, 5, 6, 7), (4, 1, 7, 8), (5, 2, 8, 9),
              (0, 5, 10), (0, 1, 6), (0, 2, 7), (0, 3, 8), (0, 4, 9)]
    betsy = ranks(11, blocks)
    frame = [(1, 0, 0), (0, 1, 0), (0, 0, 1), (1, 1, 0), (1, -1, 0),
             (1, 0, 1), (1, 0, -1), (0, 1, 1), (0, 1, -1)]
    def det(a, b, c):
        return sum(a[i] * (b[(i+1) % 3] * c[(i+2) % 3] - b[(i+2) % 3] * c[(i+1) % 3]) for i in range(3))
    bases = [sum(1 << i for i in t) for t in combinations(range(9), 3) if det(*(frame[i] for i in t))]
    dow = ranks_bases(9, bases)
    kfour = ranks(6, [(0, 1, 3), (0, 2, 4), (1, 2, 5), (3, 4, 5)])
    free = kfour + [min(3, v + 1) for v in kfour]
    par = ranks(5, [(0, 1, 2), (0, 3, 4)])
    out = {}
    for name, rr in [("Betsy-Ross", betsy), ("Dowling-C2", dow), ("K4", kfour),
                     ("K4-free-extension", free), ("parallel-triangles", par)]:
        o = rank_three_order(rr)
        check(o is None or literal(rr, o)[0], "benchmark witness")
        out[name] = (o is not None, lattice(rr)[0])
    return out


def mutants():
    # Mutations are applied only to the implementation before this boundary.
    return [
        ('return s & t == s', 'return s & t == t'),
        ('return bin(s).count("1")', 'return bin(s).count("0")'),
        ('return sum(1 << int(i) for i in word)', 'return sum(1 << (int(i) % 8) for i in word)'),
        ('else min(2, size(s))', 'else min(1, size(s))'),
        ('min(3, size(s)) if not', 'min(4, size(s)) if not'),
        ('if all(r[s | p] > a', 'if all(r[s | p] >= a'),
        ('r[s & t] + r[s | t] for t in flats', 'r[s | t] + r[s | t] for t in flats'),
        ('chains = {0}', 'chains = set()'),
        ('r[f] == r[g] + 1', 'r[f] == r[g] + 2'),
        ('mu[f] = -sum(', 'mu[f] = sum('),
        ('if subset(g, f)) if f else 1', 'if subset(g, f)) if f else 0'),
        ('coeff[r[e] - r[f]] +=', 'coeff[r[f]] +='),
        ('if size(s) > a and all(', 'if size(s) >= a and all('),
        ('all(size(s) - 1 == r[s ^ p]', 'all(size(s) == r[s ^ p]'),
        ('tr = [c for c in cs if size(c) == 3]', 'tr = [c for c in cs if size(c) == 4]'),
        ('if size(c) < 4:', 'if size(c) < 5:'),
        ('low = max(bits(c), key=pos.get)', 'low = min(bits(c), key=pos.get)'),
        ('uv = tri & (c ^ i)', 'uv = tri & i'),
        ('if size(uv) == 2:', 'if size(uv) == 3:'),
        ('pos[w] < max(pos[p]', 'pos[w] > max(pos[p]'),
        ('if b & 1:', 'if not b & 1:'),
        ('a ^= 7', 'a ^= 5'),
        ('c[3 - i - j]', 'c[(3 - i - j + 1) % 3]'),
        ('max(size(s & b) for b in bases)', 'min(size(s & b) for b in bases)'),
        ('leftover = (p - 1) ^ used', 'leftover = used'),
        ('if not k & used:', 'if k & used:'),
        ('for m in range(2, limit):', 'for m in range(3, limit):'),
        ('if not any(all(k & h for h in lines)', 'if any(all(k & h for h in lines)'),
    ]


def mutate():
    text = Path(__file__).read_bytes().decode("ascii")
    front, mark, back = text.partition("def mutants():")
    flags = []
    if sys.flags.optimize:
        flags.append("-" + "O" * sys.flags.optimize)
    if sys.flags.dont_write_bytecode:
        flags.append("-B")
    if sys.flags.no_site:
        flags.append("-S")
    count = 0
    with tempfile.TemporaryDirectory() as place:
        for j, (a, b) in enumerate(mutants()):
            check(front.count(a) == 1 and a != b, "physical mutation anchor " + str(j))
            path = Path(place).joinpath("altered_" + str(j) + ".py")
            path.write_bytes((front.replace(a, b) + mark + back).encode("ascii"))
            cmd = [sys.executable] + flags + [str(path), "--probe"]
            run = subprocess.run(cmd, capture_output=True, timeout=30)
            check(run.returncode == 7 and run.stdout == b"rejected\n" and not run.stderr, "survivor " + str(j))
            count += 1
    return count


def main():
    if sys.argv[1:] == ["--probe"]:
        try:
            core()
        except (ValueError, KeyError, IndexError, ZeroDivisionError):
            print("rejected")
            return 7
        return 0
    check(sys.argv[1:] in ([], ["--mutate"]), "options")
    raw = Path(__file__).read_bytes()
    check(max(map(len, raw.splitlines())) <= 115 and b"\r" not in raw and raw.isascii(), "source format")
    tree = ast.parse(raw)
    check(not any(isinstance(k, (ast.Assert, ast.Div)) for k in ast.walk(tree)), "syntax")
    check(not any(isinstance(k, ast.Constant) and type(k.value) is float for k in ast.walk(tree)), "constants")
    core()
    scan = all_rank_census()
    check([x for (_, kind), x in scan if kind == "all"] == [68, 617, 217, 40, 6, 1], "catalog rank counts")
    check([x for (_, kind), x in scan if kind == "tested"] == [61, 606, 210, 37, 5], "catalog predicate counts")
    ex = extra_examples()
    check(all(v == (False, False) for v in ex.values()), "examples")
    more = more_examples()
    check({k for k, v in more.items() if v == (True, True)} ==
          {"Dowling-C2", "K4", "parallel-triangles"}, "positive benchmarks")
    check({k for k, v in more.items() if v == (False, False)} ==
          {"Betsy-Ross", "K4-free-extension"}, "negative benchmarks")
    killed = mutate()
    print("RANK=3 ELEMENTS=9 FIELD=GF(4) FLATS=25 MODULAR_LINES=0")
    print("CIRCUITS_3=14 CIRCUITS_4=48 MAT_OBLIGATIONS=144 CHI_ASC=-16,24,-9,1")
    print("ORDERED_RANK_THREE=1,4,13,48,223,1518,14353 FAILURES_AT_NINE=980")
    print("EIGHT_POINT_SIMPLE_RANK_3_UP=949 NONSUPERSOLVABLE_CHECKED=919 COUNTEREXAMPLES=0")
    print("EXAMPLES=" + ",".join(sorted(set(ex) | set(more))))
    print("PHYSICAL_MUTANTS=" + str(killed) + " SURVIVORS=0")
    return 0


if __name__ == "__main__":
    sys.exit(main())
