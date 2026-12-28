"""Hayashi verification: finite regular actions, all class tables and independent unit tests."""
import base64
import hashlib
import itertools
import lzma
import math
import os
import subprocess
import sys
import tempfile
from pathlib import Path

sys.stdout.reconfigure(encoding="utf-8", newline="\n")
sys.stderr.reconfigure(encoding="utf-8", newline="\n")


def need(b, label):
    if not b:
        raise ValueError("CHECK:" + str(label))


def digest(b):
    return hashlib.sha256(b).hexdigest()


def rg(n, gens):
    unit = bytes(range(n))
    tails = [g + bytes(256 - n) for g in gens]
    rows = [None] * n
    rows[0] = unit
    todo = [0]
    for i in todo:
        for g in tails:
            j = g[i]
            v = rows[i].translate(g)
            if rows[j] is None:
                rows[j] = v
                todo.append(j)
            else:
                need(rows[j] == v, "regular closure")
    need(len(todo) == n, "order")
    return rows


def regular_actions(n, gens):
    rows = rg(n, gens)
    def action(x):
        iv = rows[x].index(0)
        left = bytes(row[x] for row in rows)
        return left.translate(rows[iv] + bytes(256 - n))
    return [g[0] for g in gens], action


def perm_sign(g):
    return sum(a > b for i, a in enumerate(g) for b in g[i + 1:]) % 2


def symmetric(n, even):
    els = [bytes(p) for p in itertools.permutations(range(n)) if not even or not perm_sign(p)]
    unit = bytes(range(n))
    idx = {p: i for i, p in enumerate(els)}
    def act(x):
        h = els[x]
        pick = bytes(h.index(i) for i in unit)
        return [idx[pick.translate(z + bytes(256 - n)).translate(h + bytes(256 - n))] for z in els]
    seeds = []
    for i in range(1, n):
        t = list(unit)
        if even and i >= 2:
            t[0], t[1], t[i] = 1, i, 0
        if not even:
            t[0], t[i] = i, 0
        seeds.append(idx[bytes(t)])
    return len(els), seeds, act


def classmap(n, seeds, act):
    maps = [act(x) for x in seeds]
    tags = [-1] * n
    root = []
    for v in range(n):
        if tags[v] >= 0:
            continue
        k = len(root)
        root.append(v)
        orbit = [v]
        tags[v] = k
        for u in orbit:
            for pi in maps:
                w = pi[u]
                if tags[w] == -1:
                    tags[w] = k
                    orbit.append(w)
    return root, tags


def collect(pi, tags, k):
    seen = set()
    cells = [{} for unused in range(k)]
    for z in range(len(pi)):
        if z in seen:
            continue
        w, size = z, 0
        while w not in seen:
            seen.add(w)
            size += 1
            w = pi[w]
        need(w == z and tags[z] == tags[pi[z]], "closed orbit")
        bucket = cells[tags[z]]
        bucket[size] = bucket.get(size, 0) + 1
    return cells


def exps(row):
    return [math.lcm(*ks) for ks in row]


def chain(ds):
    ls = sorted(set(ds))
    return all(v % u == 0 for u, v in zip(ls, ls[1:]))


def verdict(row, anchor):
    ker_indices = exps(row)
    a = ker_indices[anchor]
    inflated = [math.lcm(a, b) for b in ker_indices]
    witness = all(d in row[anchor] or d in c for d, c in zip(inflated, row))
    return witness and chain(inflated)


def literal(row, anchor):
    others = [j for j in range(len(row)) if j != anchor]
    for s in range(len(others) + 1):
        for sub in itertools.combinations(others, s):
            lengths = set(row[anchor])
            for j in sub:
                lengths.update(row[j])
            if math.lcm(*lengths) not in lengths:
                return False
    return True


def numerical(row, anchor):
    ms = [max(c) for c in row]
    if ms[anchor] != math.lcm(*row[anchor]):
        return False
    for i, j in itertools.combinations_with_replacement(range(len(row)), 2):
        t = math.lcm(ms[anchor], ms[i], ms[j])
        if t not in row[anchor] and t not in row[i] and t not in row[j]:
            return False
    return True


def signature(mat):
    h = hashlib.sha256()
    for row in mat:
        for c in row:
            h.update(repr(sorted(c.items())).encode("ascii"))
            h.update(b";")
        h.update(b"\n")
    return h.hexdigest()


def matrix(n, seeds, act):
    root, tags = classmap(n, seeds, act)
    return [collect(act(x), tags, len(root)) for x in root]


def raw(db):
    i = 0
    while i < len(db):
        n, lo, hi, k = db[i:i + 4]
        ident = lo + hi * 256
        i += 4
        gens = [db[i + j * n:i + (j + 1) * n] for j in range(k)]
        i += n * k
        yield n, ident, gens


def mob(n):
    v = 1
    for p in range(2, n + 1):
        if n % p:
            continue
        n //= p
        if n % p == 0:
            return 0
        v = -v
    return v


def marks(row, i):
    d = math.lcm(*exps(row))
    orders = exps(row)
    anchor = orders[i]
    below = [b for b in orders if b % anchor == 0]
    if not chain(below) or any(b % anchor and anchor % b for b in orders):
        return False
    for j, (b, c) in enumerate(zip(orders, row)):
        if j != i and not (b != anchor and b % anchor == 0):
            continue
        fix = lambda t: sum(f * m for f, m in c.items() if t % f == 0)
        score = sum(mob(b // t) * fix(t) for t in range(1, b + 1) if b % t == 0)
        if score == 0:
            return False
        need(score == b * c.get(b, 0) and d % b == 0, "Mobius")
    return True


def census(emit=False):
    total, rowct, cellct = 0, 0, 0
    fails, fake = [], []
    dig = hashlib.sha256()
    counts = [0] * 129
    for n, i, gens in raw(database()):
        counts[n] += 1
        need(i == counts[n], "ID")
        mat = matrix(n, *regular_actions(n, gens))
        if emit:
            print(n, i, mat)
        s = signature(mat)
        dig.update(bytes.fromhex(s))
        val = [verdict(r, j) for j, r in enumerate(mat)]
        if not all(val):
            fails.append((n, i))
            if all(numerical(r, j) for j, r in enumerate(mat)):
                fake.append((n, i))
        total += 1
        rowct += len(mat)
        cellct += len(mat) ** 2
    return total, rowct, cellct, dig.hexdigest(), fails, fake, counts


def large():
    ans = []
    for even in (False, True):
        for n in range(4 if even else 3, 9):
            mat = matrix(*symmetric(n, even))
            need(all(verdict(r, i) for i, r in enumerate(mat)), "S/A")
            ans.append((even, n, len(mat), signature(mat)))
    return ans


def database():
    return lzma.decompress(base64.b85decode(MODELS))
MODELS = (
    b"{Wp48S^xk9=GL@E0stWa8UO$Q%#btb=qA|j|6Kq8-~WJC3XI{|O7@vLJp3M?x4)^^=_yc#hVVqR$N91g{E&MD<6+?(-+!NX6;!9-X"
    b"%F;R?Slpta77soFzmpw@mMYC61z}HwW8dkQpaP|qosZ1nG*}^40gE+k+V9Ii{MFBg2|GM@%(z}P_kGSgIG6;8uFPqCkgiTJ&4$(o+"
    b"Mt0Obraz5+OLp8hKjv(kr7}h1qVWO=H~&f3b@0_e|&UFrQ%VD!5XQ41K-@?V${hZ!E(Y8g+fNR!y`L+P#7OO*x1{b13rbvRu4Qe?o"
    b"f+BE~1mJSV&jg_Mq?+5|)7Yz*uPN@ze422_{PrJLWnxx&EH0AQf3LBj=u%dS1gsi6M$Z4J@j#}%;L2<6TSg%u;h&~1aOJ|%>DH||0"
    b"DvD54P&K00PWe8Vn0yMHwDFykFfTTNbYySRNBYj?s`F6241T<3Dun&P6!LFH_hzlK1cw+U+w?QHRvH<Heo*-nCN~sT*R-JuA)U@_p"
    b"8JTNQw}5;9?c38Vz&3{*ycD&n>~@b^9FasE6gsO%>*mqh5$2BDMGdE>GN4izSfs&*39U9pJO=|4!`>1KcQH10D~fRNo`2mH^P=QjU"
    b"(c(5sAQ?9(pC-`r6{3eC$xB^6&UErobHy^fJqX^_4FSIwIB!o)Qh)@qWH!w`%6m9)S2v+6s!*;#7b^ueVwy>YuB59Z$x21^65^_>6"
    b"95s({~z%kD(rp+*d&*)!pek#}W_WG)xzVU~C7M1~O?J7ge?_?3GAESII;kwM{=RD{iW6kxU1!Vdp3a_dAZJrad^dx9+<*$Lk#XlI;"
    b"Me{Fz4J@{Wg6+S{`G*F&EK0wk*H`~J*Lh38Z}TfXYrP~!gGb#iMAMrDC5@A2L8mC?QEor@ast;gR}ChZ|Ezw)_1a$2e*DkEHIzbtg"
    b"ip-Y=(D#A#oP;WtA;)xqKtr2<7nvVuGB;Eju$Rl%4NXnbcrlX#{_);=qh}JAgJgT-ZG12%hv$mq?ZMNdHZl(hm7B&Ro%YhSEL!tha"
    b"%9!~hCu)8Mv7jrMz5<Gl(23FQFRA-0%%9oe>Zvz1sczd)%GQ+`$qzNZ*8~F;{W`k&sUUg9o6rUER!oii6w<&WV8j0nGcU1F_am%z!"
    b";zIHrqT^QOD?pav!Le@Psn39SOnNPELp`7<Z*X#0&iImo7!s?0@c1+V5^8AL1!)sg$RkQ6=|76)`jOZ;?6sxB7Dfw%U(bZPBzPu5m"
    b"+REenyMkg*Wu=5<#+)dD4+&t&1&?ntpUokN_DX9szQ&X5~I$LQ&gPa4N#+4~iaBzcNY<>TgFuWvNDL2k<S0vj=ys5|}RU*}DrL;$t"
    b"5C5kZiE9Nz=jHo%Jl9*OsMW35illG356ji6P=wrhUhigcHGj!swDm#hRex{mjuO=XRHhzBd0Kn-HGPUnaw#@msM{3o~Eh993s55`A"
    b"vYCRZX(gD&~PgJM_8LkZLAVn_7^TgT%WP#(67@~$z)6Yo!p7P%WfObMUB>pN84?PUk`LUWwtyYI%x~V|Hx13>~Odf^hJXT2SsKd@s"
    b"485zBFR=s<5TS*2*Mu$=)T~iDWLOnu;{m6L7u)vj4@hl##!a0p;N9%0NU?^?@02h{HXAQ%QE|?;m{%x~)BZDV5MGeyC7~;aRAz~Ut"
    b"G3_8cK8AsGDK`3vwsSb+<HF0UBd~Ad_=HRd1Zysv>?LmMA8i`&CV7+!*2=|XTMS#yWa&kz2|Lr|1VBmJ_o&4MeB1uFf*t8xio6Cu5"
    b"5Nq5`-P5Ua4V!jyrq<1JaKdCjJ^@uhxkZTqCT}#zZZdE5_bi7AEnr%0<#mOt|tU;9Z@yP=sCfy|Y@lLivm=AWrlR`1_8o=3h`LNDH"
    b"di-n5bB<!>xI^-qP*93ACfH%jeeP68@Z+@0Mcr;UkT`b08BXzWF#R+HUMXIT!Slg*+?$k8tp!@Vvxs$AzRYel48zb<t*@Ec`zqFU^"
    b"rD^u(E&2KLNzk|Dqg>=`3Kw0f+(m>+cGBTFMz02FT1w~JIGq=cEr`QM|KcO8F0z9g{lqBaTgm3lvKb&dEy?2p>#!V@!0}b`{bdOXG"
    b"3kb`NBJ7X!MA8MA8GW@!Yx};PwPKC(HkMO=1B74PynY<|BuPR}7X`gue<mv*20VFV8IY70(Hq{>0WChuYT=_V1V-TB(#~eAX8y9~d"
    b"rqbg;A9!K8Q~Dr`t#~R5_vIIdQMiNA%6-tha)9VoNQO6UJqfb5lTMUK5DcQKF?joX;v{(5(qye&DJ=S=3%bPK6LBm7QpU&P!#dodD"
    b"wXEJM~GH@uo%uCcz44kdHm6BGI|i_sDA)zV}P?LKq=E_5$;j2!3ONFXf(PKY(B^^z&E&y6pQA?MalWrM))+dV9w`qk%im1RGhOseb"
    b"75Ri>G!&${mTg${T_Vn>@97l^0~*K>BZ4jGu&F^k(p$(##-*6{@qa4{fBw@+b5QGiSGeu+z(SQVG2SzNcEg=8Xx26ymFUDHay7Ze6"
    b"O10(gA-b`%Qlv?X+mVO$ufKS+Hp{bc}9F8S7bg!B(ih4w)nAp?M-Vg5$rsHYpaGI+C=?}hP0%7^y)BhmnJube3_&5ZwPd-j{lEsWN"
    b"i}tjlSz>uaO6a-!0hNEjIjoouH>6fBJmw-9G?l3Yvg}4unAPAaOSAQhxw^wBs<#E#E6Zx(_?l3iO>;IfF(CMuSpQ%&Qr;Kv2dMa1q"
    b"~HR&;Hy`TT?_AE+|{vn4?*oVj2>zJ;tDalAENG4`ukdzo*iKozFoC(ATRQHiVhRzO&#q_7WC={Z#mcoI)ju#*KX=d_jW99K+6vKHB"
    b"IrHNV-S-KJKn;MuFp0i!Toy39<+${0Uk~>2VsxN~W<g0&~|E`Z*C`ClvNn;D>;J)5((3E*ka$Oynv-R*c1lKD#K24Ak43_N~#5?^*"
    b"ZqI^B@%{RHiC($i!UU3|ZBd1iWvD%~&in1U1`M)WNrX33m{dYu0X{&|^;G>->eik|Tlf&X5P+7}r#<!<bFp=j~|rM%sSpR<<?Cj0#"
    b"Ko`bV5#MuU1GXKobd6-1leMr=ydWrbPB~W&aRfAdwTc47`PNIJN;-;mgFPXxEwtLty`5am<^)fP=+aY4G>^}!*T5D%rG_bOvr0Kly"
    b"i;bMW$~B%NkZ5=j|3J6BO|*(^$35K|X9iuBK@2<5spi2i#i|v_%TZaa8WsyQ8RmIatR-TN>Jyb;i!T-%^(VgjmHS&o69e>U+eNymp"
    b"qZ?N5&K_Za+m(U3RbCWt{pRK0KqnbH6u6@``R%sGe%nmYwxPjQw1rMFH2fs{H!7&!vpBeFAJ{J&?nre>Cu^u%f7`+^bjNsI*TljzW"
    b"iuSQ&Dh{Iy4m%q)TaJ$~@7o_&>&TW29&3*%BuQ4ut)*G-WfK-poGRa)tyb)bTTR5geW`deLv(e{b^I6c!>xqjU?hkS7udIEken7Uy"
    b"B*ODsEJg#sVkAg%RI1t`w-4HCnTg;8+~)1@Hvtk~(-XUiI$p9J7`s-T_+qh_mF4@*ubSn{x8m+|X8&n6bfHmBa5KKCkXh4OE!<ZaM"
    b"2g6EpP;x{;QuOA7{#~3uQJWzV&wejq>jMfD=IA|^=U5o)abcyH-^Dt!EG}1t!X4p;sN?lYVpF5k}&aK20Q@2p2jDm7Z96H<hJgn)3"
    b"iW9YB??j=Jik^E2BCQ|Msa?9@wrPjSZ11JJ=WJF>zU%|)$ljWI!DJt*f7Dn);AQ9Xf)ZMPqXeE#^BUOFCr}8leDxt0A4MRp9q^gBT"
    b"#C2paHTDQ$#PVjjE`b;Ix8i{QpHhoS*DDOHTj(IiSu_OAwm0YFAp4uyv8bqJKwqPhEZ<{Oga<;A{@4&jLnfdw%g7+M2z0i%e8p4X<"
    b"3KU+oiX~4_}Kbe}TQVe1DSqP&7DVt8xKHi6_Zzd^gFr?jzd;?R;7__a7xE=`X}YI6mrDgp9fzb~k!xVN=s-;6Uc>0wtIOwIiq4`er"
    b"^XlWxyd?020^vd`Z{dw?C(X{|kWN0{4q8lPwQ(^GxW1Eo0f5VjQ-3c;J^9FUJi@JKVMrP6}k+Wi16T2qG=Sp-!b%<DXPrn+W=T@VX"
    b"wF0r!mIY@CB%do*LU>@=?R>N2`=~~uTOibe^z-{qz#kzLsUOk-9?~?>C%zWa(SWJz<bL5;=8zMwZidxAso)E8UU&!>s8D*lm%(DfE"
    b"eievPl%t3o3WW2)bc$ltqTmB3?C<Y<ja?oW01}lQoBjhf762)AT)u~YwTBaNgy$`nu*O_e33%LyZ<fbky$8Oe`Ud4eUY0YvABeC1x"
    b"7)1xzUbj+^Y+HkzDR~z_7q~oZQJdVV)SDSmO@1M-v7q7n<naH4@WSwTtIr<5ei*Rf$99|Eis~5^}BVwT~#d+x|0h^7{U-Bo`Tn~Pl"
    b"v7-cz6?F=M*H4{|>%uW;Z~aUDng%zLb!L)B4`2B)e#3T$BG#>i<MtxBvmJUp*Y>-HOH)q-Js6^N0xG8+FBau=QRh%}6^M*Q>P?2;^"
    b"fq_I|wgMSCRQhf(a@_TiU)5eEpMM(RV?oSt^FD%Vch7vCOm3VJ`=%GgG<K>c3bcr*5pegJahH|vuFNbnSUI#E)v0&QR!qF#C(LNq@"
    b"84t_Wg$1L}i_#$Q8_^8MIHha>QeSUiA@d#N_r9YOz1gz;(0vZ2X+%;a0W*Kz`F2pFYiELQza{Mj47#m4xky53qaq(1z5Jj(H-5{Wc"
    b"E#NRBWTJ%^TX?w`mOMqg1|+XJEU-NiX_CyS_le>>H!WTaH!>^TgI1cy2C7cQ%lo4QSKc{Qj8_{n7w|=g>{?wnOe%DPj^pk4t($qr#"
    b"RSx+D7Mi&E~)WR1#a^!PEWa#TSBk@ItcO&EvAh=j|3}QPL!Q{OrXFg^XynR-7jEsx_w$0ywQGQ<ZfhT!Z{pn(gejzwWShb_Eri{iA"
    b"F#?Kds_W`LUM6n}S~+Tih!OUGw3?$&DIRFWxBP`7Xz(G>FA?%#RekU>Z=8#i_|sF@#;m!GNsC6va)({N)0rSxK#nwa`)QQ2Q3EOOA"
    b"+Cgh!*==Y(>V?p&R{B~*mtJE{M&gLx|%Cu`F*<$}z!#MQU1@{WGDI#%}edfpgO&X7A00xAgj7y%rnE;HwYjJy}kyg3jRv2|USYTVT"
    b"m6l?Z=l|x=%-Og_@!iOupN=QblHGEYLuTPIcZpI%(l}C<+V~3U=V-_~R9)rk~Pw;tCGMC5mBCF*&10_Y0?y<H$lujIP96Vb9cR?Z1"
    b"Bsz?v>U+>6C==L0|8mKty0`BS6Xmqp+MK>qr8p{{qZYI`t06WKK&*REXiI#yf;X$`f{pb~wq7G^(0;F{nOH_y!~t-y7&J~5+veU!)"
    b"q%=eW9%aLr{X?V=LRT~??>*mOm*H~en?U`J`>7%<xaP*NpsckW3|)UO_1}Q#zj2@&i5F#EvG<@aN$w1L^WK83fm`Wt-g0eH_V;u0n"
    b"}*QflzmP&=(n<hl4ZHz7<bUWGSP@Js`kM*f*DS{78mvh$>B(q8U%xkSZbOYToc%sp?UbD@kVZOcY)9i7^j`->HQh*a5_g$z%n3Igb"
    b"EXzXimkV}+?tN^*L+k@eD5>7Bet7qJab@KIhii4ZGD43`Bjt@s8~xcc@~O6}wdlh<E{kXY3=n0QP~!YG1PiYxGJPTNHvo1&&&-03B"
    b"}%FoByYJn!M$VkRjd$XB8pWU{Cuc6W}uNvZFD`SeP8Zx-~JKlmFH{luhl^z^l=dGr^RPW2kpu)K=#|h&&@dh}GRY}qXH@ibOUW+w="
    b"-Fzq5M~Vf%%EOLiP-Z7uXB;SMmD<9hN~ZfP^`HT}3qV@Sm0>g5tqrQY<UvhwouIDBj2L`3lBU&M|0yTRKNsC_cOAMl)(FJ#RAeOuS"
    b"fpWKb>67ic5j2aUp-0);3<23<=MIj<OreOsVH4jf-ot*a{Ale3?C$1WW3}|Xd69AHQ2T=&b+$svv*g2+gP;@gy$Yju)sB3_XOuIwc"
    b"{NZ{~lqtT&7do?>L6fFlO%SA$53QkrCF9G=q5cA(OSwu#=9Fn32Spj<DT6TT$>#9y<(?Npo9YOj`SfJ~8m8Z4EQV1HTbn67Ca<@tl"
    b"3Q|CTi<lmCZ&y`@L>;iFNNly4o*or}!0)Qh8LBw>{rC0b7=+XcbM)*n~mWYlXh&THykoU@B#LRo`Y$R`t_HfB@dYoArVE3xemSV;A"
    b"`-m8M}>CUl@*IULo3JOtmOt~z*KDr?aqFq6>>=iD@M9{qt{S~B>j<5}p82U}~5^wS|Me!aAC!D-2>F^vu??~b<zhFf{sM=U|2@)KT"
    b"0b_<(>H^$%wc`wFxB3N#yjFIIbLE7lnM(R#W|cI}JW_$3IGWDcSb4APUU?6yEw4H-t;YEKMxnKbMD2n%gf1&=-(_2^0!l4RzI2K?K"
    b"6*F+WZGvXS4K#q(MRv<25A{@IF3XLbNK$fdA=Sx$6+sTXqk%#=|6p<fLYYMvI5w#7xT|G$1hnWSj$;PQ*w3+)<`48nBZ(p<yX|2xq"
    b"xqqGtVQ+_8+4wL+<<CqLNM=_PlU%>6t-c*gcqnEN?TiQxO09LNeuk$%d#^;_HGe(TK4%RL*|wN;Brena~4gw35q~oo1~2Kb_Sn`+9"
    b"0@Q`5^wmL25=cvP`@<fIy>ZNQb-y`7Yf>g&yY=owql%(YUpb+R})Tx91*cV!QM=ZP;P4%&v&&HIb&>>v5>W3eaOe!pdLYbW97t1xe"
    b"5KT-^BMZQG&PJew`qDAqV{En4j3AWWFYqp&amdqNR+b?j$lrW3g%FaiJaNW}xwww|<g^xmP?GtycK^6Bvm$U>VSv&ryTvy!6$O6nW"
    b"1I%X1-xGn`>-DN4FHevA75I9j?&0~pCX6Q~!t-`|H+R@&R_y@D)1|EE-QhW2wp6y$sLq+yZLb8b{WHYnhYO4Zk!299ryls`{`dmr$"
    b"8;8m22l8=rBR_dG|aE!o^--3L!1+OLB2P>5g^x$>`=D-#qcTdI^*Y{hxWj``c+n9M3LshItx-=X|PAUt7h=QgExQG)0ko{zgpMe`|"
    b"J3Jywqk5ZZvVqN)-Bp1-3epwHpHd;UvMEpl!(5S7k=bGID(?_nT|?{~+V;(<v1Q(`!m_Irol5m;}B?r#nd7N6PatF`azU<vUF5HHs"
    b"H0W19GfW(c@8ck#EfW_FTQ1`)$E@V^6R4hsG_EaH_WmhsE7>}ijkB=v{M;^D$&6Pfm`3Xx|=9Mje_Y~dte_#;nWI`D-lZ0X-6?Jpf"
    b"O@-LlK8o?8-Gndd(x;M5J97Q=~`vxDebo2k*C&N-r#V{0VszcClq|I2n=bIXX2VeO&LRIFd(qPfQ$CxDenqJdniJ9~}qqF*TZslXn"
    b"bJ2(WvMh(_+C2^7&B?tvjGWaB>aF9oN0J@z<qhZOU5>h%&!{2aJm{?Q2qZmOuNbsVD>&|V$~lqr1R;agVRZU2RgRtYgNSG9pO9(l2"
    b"~7TtBv1;XwyEx92N%rKMUT1)<LG&Uc8F_Ttz*hw=oN|oi*oZwr{8?UwLCT5gjN``ws8l%Rlkz0J*9w`l+JNQfjWchCAL>EmuKGf?4"
    b"v;tO)Zj(pqa#q?IR7i(+=jz5b+#-3&b_^=akey?-Q<8ITi^=CHn}1<Bfh$@LT|35!iMvfT*)(LXVqz-g`Q$TT}Nl;i~thkRxQ=`a@"
    b"PMNOmga3qGR7@zVw?D5JaEo3?N=gHvbNSdlc22B9LHULMyjxsn3RxZiv@LroEbr64k0lpre?RpA!U^IXOJ(_2}86{QW(0?7!Kp&-P"
    b"v8aHDqgQ|`k7`C+XNT*v&ZfEbJ4ywR7TuRW^ZGW#hP9NWYzXb0t+&8j(1$UHu#w!+NJGZ7On}-?Bl((mrf<$<V&rzB=pA6Iu!QItA"
    b"8P#3m>g17J#$oS}tSNgN;_(3ec<EQC=g@QHwhrU*gl(4d3V!pFCB!J4)K<}_*-<L)_j}A?+*41FM>mwsFKv4UacOgVEieAw2#|h$o"
    b"*&#zeK~G%`lPdyLX=gRF~z-PV(N{*GL5W1x+_*l)cel2o)78->LD9VMJkw!LFVmC3p=oq^N540cN{fwaWWs*Kkd|m+yLT+Bsup6_z"
    b"bhEV2nIso8eZ#un*SFD-QA%n%U={dnWD%1|rzK)3CL!EV3MsL4v8OXFoFYDMne}D50@m!d&}WPJ4Y+aVKoImtOxs7*)gGtU7m|QNH"
    b"tFz_Tw#ayTW@#H@??A6K(U8M0Xu?<EUdeTh0&#*jqMC^5=lyo6%xbGwmtJz)e~+k=V1w^g9<aRKcy#!lp`$j=RR)CvLDWL<dsiK=P"
    b"FdBeN^u283pp8wE-Psx}#a)0v7k=EfeeqP!&aiJB<R7Wm9_|5!9O-L1CqoE(e5T5|z6nXFvZcFPG>q6PSa^XE!R{!)A&pjtCiEw6}"
    b"VL?8D`6i~_;ln~cke}vU>XB2MZH{h-Ww?vqYJ~5vV=!>wv}7e;Q}2QhgbtA|BuqfAw^g~OZc23D$1bv&X>~+<KGJ@VCj}~NT3yaJ8"
    b"}H4<PJNERGjwXR!`27{OiNkc3>jPo1VY=3#9kLQey0`&Xxx|rnv<EciTqM^&%2Q|FXfb`Pa(5@U2fHb{<(<e9|;Wn0h56=((iiRXa"
    b"9Ugl!a#kwM$+3tM-G)QbOsLYLA#Q(C*;YZkFYtLf6V$3V+?)@*MJAR`tJXsUO_)>HA2=)Eqnt{q08yw?uN|hX&`#V4!|u@Qpd<>63"
    b"}_s@8NV8F}JE+44mFuq?MeXs3<FC$XEzzgFj?UKOhd9~rV%729<5n|fXK3~;!o*Jl85!3W(dr{%@QKpwUIp6X?%f=LPFh!{Y`jPk^"
    b"^rM^8PeJ{3d!kF<Vso{Fe;>+Y?02(q{xs8{no5NvV#BWwhrWnG;KqHD;D2_kW@sjjV)hHRTe1?hA^Z5<+EEj}CdHNmTzz0m6U5jG<"
    b"o=rF%VW~Ywi#((|5fscztS5!pC2Nk_x(4s;nMiZC|Ifjr@kb4sjcSlh16?_*)Z%ZpsW70n5`X%<p2`eux*p+g8@Q%xGzC={)-0Ebl"
    b"E&8L1t|Z5W<l5)VOhLCaP+^%yb{`2cihnQHDvhn`0weg3)Y2=75wLNRj>RSih<&(C-@z4ZPk(-dLE=r?FP)x(h(^${|8b*ly4cfqh"
    b"_Ha<WGI;c5BD(%Pl1s5RkvRtG{r{nl6!r`5^;}V@dE_=3eXpopkM(ly2)!QnypmEw_42n>=RyWVMWeqv_C6cay{hhhbJOj`uhzSB#"
    b"+-K4wq&RW>ZN!wwiU6WJGyXm+<Pfnj<L%MEc^gCkyzk4g?Q`sz}&a_;K!UuL#LikTV`XC+exm<CPJN41UWkdDUs7{Ln-I>jKX5e{9"
    b"u$kCK7o8!NmTL1Gp|Eoyd*PfuX>uX@*RqJLjh|eK!TbU=Io+rv4zp%<c+idv_)JI4uzy_io#>5l{VFP<u$rO-)`Vt^ILCvIjWI7F_"
    b"K6|}uaDZ3@n~2n>`Ng-TY=?~~s1il@3h_2;vGuOZ6I#X_UGOT#vZpF8*><6GJxW^MZtyPd*a{P5R1*N<P)aag#RzogQ`?HP3dKE}&"
    b"XiV^D`kNZiA$Jw$}(??)x^4EXCn_RL-v0lg$xQc4<g)Ua-C`sZ8UNkqa=%pdMb;E>!4P8?#Tgui<-+vTkhk$iF;`<lE;V!a3(le27"
    b"pWDCNpfm`pVjjr?rVqH<A4A4dv~}E0Kvl6)*MK-lb;fwgFod!`Hn(`RI2Or;N{|@U;zimXmK;+2}#NoJ1!6$wg<rzEY_182OxlYzq"
    b"Q2_gFoNhlfgBB$ZYZf#>4s!<cGILM4b<C5v>#TuppgZsvzmyaIwTdxJYR9EJDoBSYfk0sYTkajxOFY`q)8NV5U-(+8HoSr(*0SzxG"
    b"~-Y*Zf5MmK`)n%1-(%2FvNBCN}zKEm(-d-z9uheh!iU|oZEJ|4p7lfqRfuvyXCq|k=E?Zc^ke2sfH)D$6DO6ol;>yI)g$={er4(Dw"
    b"t@aI<;JK?1X1><Epn`6+wIv=p1oCx6TSont)$O1^487#eGwSt7cTE`tI<xm7b1%^763~|QV+?=LECyI%Xko<J4ubEH)spjkCr9tTV"
    b"slHM_DbNkH@;~}osBcSfh#3l!BIMOenI(6nki?*n|s1ORt^gH8anCT2wCP%Ue7(~6*c%|@UEfOXUlEhQ}lUy)D7NP8RlT7AKlFc&>"
    b"jXJwyLPjc2~JQvr$WUO_{T$D-;y3-t1{8RQT+da<}Uja5@%23m7fQAiyC=Bg&MI>dY}*fK@2aF^baivcRlTLeG42?H!7#{P{N+dx%"
    b"J*8k=VJvV7FBvh>dJ9hd{KqfX(&(~3<FXFSEHgZN}qr0?#m6c2<xvfww?E*_$>kg3u^S}0^|RP(sIo!zEXM~4n;xb7&Qf~_ThQ1ml"
    b"%5;eQ3I8v+RHE_1%NWt#K1>Tl6IQ=J14-8Kww7dZ0R_#a;pl{1JnkKpM!4;8xJE1Edcs?&954x5RF@~Vgb!H{iej(7)3RWCB{NE2c"
    b"`b6-1Fjh8_03cBeHD(LPdbwU;ycEQFVxWA`a!vb2a$%bL57W$6;L8XQujRI^9_jCc!$waYSK|`R{Vv9wTpI*-=CYsr#ZuKsB_@_bb"
    b"nUc~v5+*>TZ$Hu;dGFUp}``;cNKK1X#sGsSB`V3OGui=({^^opnEq+0!8Jd2KrXp1zWQCeh7%ak?ZGT(q&a7*o(ZVYo13`ZbniH3%"
    b"9`d#X$yUMIo-ZAI-l<2DeKg3b28LkYjx7tk$}@xf)W$dPrEtmHR*oBSLJ;C3aN&<%R8cBAwLCn|v5yD@++c0=1tSN2|Bie_@S{?%V"
    b"P?P7MF#4!Ym6j1T?(mDTL4(UKd&!QqHun1~1B?P^lub)mb?<<dcytslF6O+qk1QArk+f;`de-CvoLd&xbDWo16oee;Mt`esLqE~}5"
    b"_U73(D->|*T8Fua5ZG%ebOP7&;s<yxxr~svCF~@^74NB^F=m^sCRRs;}5t&PDUe$z}$R|8XLuIfi7cA>cVRUUN>y_1G>LKql-Htjy"
    b"!Gq~X^DqboWci!6B)f=<7e_)emf3lUo0kARa;)xdeq5UI*s6&4AgBo)3lGi&Nc-)=Mt>ND*e|Ji`JG<G)jqfRW9pn1fk>CnKK6Oh="
    b"S>ihS#-+atCB1<o+?xYB)A*Fe{S(==P#v(z<y$De-B^&)YPkFGE*>ep(;>81m)Db^~;Obny;EW0PNlytbJf?94dpSdO%wq-yh#V=Z"
    b"Ay+BfjG8cxlQ~uu+Nu`Z`w~OvCxDXIw~x?`L6|+B8g^vnc7(wG+eWjZE{wAFfjk<kI3Zmm@C|9Cs{DJ?@CRUN3Jb*;!_;pNDmw87B"
    b"?I*$6nuFDCwj3Y|HL^h-KyU8U+2zlMiF{&MOv!gXAItMAcpj-R(X#cArL8BT#agsiX+Q<nhJ_v9adJH}HyfXV(MreQX$(0=6iOc!E"
    b"LRkX{9X4^v1zZz3&!{dD*dDbX(TnwYm10UI&Zkr4y%G#o5#ouTeqSWwzzAKWjG1oE1>~7B?9@-}usY055(U&oU`8r$=4JpC(-T=d{"
    b"&JGfki$nMj%-i^~zW^|`RVuE<&2qLrMe5eh6lkdzq>ZD9xU96*T(EBl%98)mIljLKZgTwicwvxwt`DlMaRSNpO}3JFX*sqJ9OquHZ"
    b"E6Ph_j0-tyiQl^+?ZKJX*0<la*Dxrb!$sXL2iT!AFt0b?V$bxGffde3VMlfp1U9|sts5@OY*~tl8+YG?UML8(;dC)BwgB-Z)$;ozE"
    b"i1N)2NH?HS1hV_?9se6Z~}MQwh2dlcf<~AraL%yn$nh&V<;}Dm8}kI@cIF?2qR06!L}N?`sWo)j&T*u%YAi8M!|`48RD?kXlUF+&q"
    b"Gqy?A&wKcAd^atR8NHAiwMtyta_^#LD#FW{hH9VnbNHGstHBwUFOY$^Dr?TY;2yvuBASVI&AUh+2*2~i`(wFeMx%QgfIEN)^LwkpX"
    b"nKh(bymRvdK^3EVD01LR`zl7M9u37$JJxfhMEGUCdSa3;)n&QGRhekw#klr#e8v}`bEV(Yr$&v4ysf;_^N-t;i@)t#IYuAy#Mjv!5"
    b"RgnrAL7!1YZD4N<5(ItXf&(hE02o&Wq=Wp2>qzqP24;M3*TD+$Hs3W4s4X5^;G(VEFLj)1TgxzI#;~O8xDMaYohAgJLAHb}yn!9sk"
    b"L^rQG$(ok#*a}TWz@JROrkLkqERXz)o^0}9^Oy&B&&#Wi}}_Fovx2ZqDtD^Y<H}Iv-)5hu3g1P`Bwt0_n8%<oEONF`z^IhmuAvpKT"
    b"9LxrrtnghkKqkl{Y#Y{>lWfxx&Lv(na$cnGKh(sZR8tWwNG>WPTY;gv7c$!c+Iqj!L@Z!m$Dk145WLc`=Qy(quR?v{-F=^FgSjiVH"
    b"ZIO#a<)Eiy7&xR{I#mHiBcdU4>Mga+zOgyLVj?7Q86e}76k<J5*}utD0bKAGc_Esgj6xA*MmO)i5|$oKP}tsR9&h>W@z6>phMK6xN"
    b"nmc`Y}gClV7RqJQPOQYAL$!J&JB&ZchTRvK^Qind(>wXn$#0{H|>B8?hM}Q6v7o&4ktCu0>=2ZE|oBR37i8T=$Lmz`iCMrj-U|mte"
    b"T&fhwbWL__6*Y02G)SJ+z_y9Hac;lSZN2?oT9jN!+PF@eJqsKnYU0mR+G`acBDp3{>EN(c^roCR#a`AbbF7;tdq+*B&pxNdqbYjD2"
    b"I3Mq6TfP25Y<r#vJU0!FzJ^Jv~gr?^<2Bt3crZ3pU!<SlF=PG!Z%y+j?RaY1S`p)RcozN+bF3Bi0N#Xsj||hi3&9x2vk4;8!V9r`<"
    b"xjEUG!<@CG10txJ)aN6=suo2&ce+VBf%O2BjgbwW(sh-KU1go#P?l_(8p4vk~7juUvB6?YVuEYp27GJTeULQ|~JN`J8~&0FNRO3rQ"
    b"x4%==lqGwlA=<1Mhs!qP_aP}*$0<M5<eUQ+EV@P7)=T8<glGyQsiR1x9!d7MtqvgA$gt?4Q2nPS1kThc#JZ|(E0Tlr<(Z+tmIBQzO"
    b"0Z5Q{if+>i5M5@?~2o2RYIfK3lhkc@oL|?-uzU5t`ql>vp^S<pTtnOd1cq+~;Q`tYW$A<gS=bX^ZoyR0FN4rV%i({Sg4oyT;xXG)H"
    b"`nb9euzgRsI|iFu3gkG|0@|$+mnSMv76&K#Ad#6Owu=y^Q3G0MCdQ+b@{bz-E!QNGiY0Op-Z&i?4TU<w-3l6h`<j<Jx;j1UOZ3)pv"
    b"A$R4FK7<43`bmUndmqbT(FzLl>Z|T=Bi+6LMJYtA3nFl!W2P9#(H*ET$Y0TexNhHu#pk+`--=r@L{EQ(noVz5Gvko*#;Fye=s8%Yt"
    b"gkVn*^VI#JJ_zs_l8Dy*Q2^EhKbBE`*~=(PZDis#gT>Gq~7|A=2vQM(n1)sm0ZB3tf_(!y*GaN)l)Z9kYr$c6=LZ3w$s}NH56KIP&"
    b"XZnP-rr8JE$@amGv(N@+_TJy*cC71gi?`e08}aCa8L=&B*(xI2vBdvw=T{H)mfRP>wKz126wOqc-m`X>c=C<Zx;O3e1Xv-1Q=Gvj~"
    b"DI`;_31P0)B#h%ZHpUE`47dK@Z`IqeBf7uy2gxfcb$t%(kRA!ay8jqVPUPqtuAPopPW^CmwFKx{)gvGDi($|c~d8b5=(MM;B{J=o~"
    b"{jr{M!qc$D1H#4oyi~~GAh$&ILm~Pmkh6`9xAM}qD_088)`^Fyz$soyLwcAkmwGNOtZHt6;w3Jc!Q$!M-=8U;OM(Ad44A0YqAL0rE"
    b"sTTcyGmOMJ199LnDL4E1AG+BcIfW$Dj5rjrM{<IdPcS{L3KR5%n%#R!VxzK{Ia#w?kcL-!7A&0foO+aJdo~A6kjUz9FEY3aeDc42g"
    b"}AI9{w#yeWR<09FT=2%4Y%62UaIV>Ps1Iq>y@HI1(jQL)N0Xy+&F=NG?kKGOf-Vs#S}LkAhS9xmW9RvLtXV%mV3ic0DDnSxQ(eF!z"
    b"JXPd+LMymaMx_|jDhcIG=G3isLobjzyYdJUacFaI*b*zHK$UK~6=%WxiTM~dQd<KKmUe3}-Mi!x&zq{87QUVTo2=sAa!st*q#w;Nz"
    b">)~$zak0v=aa8j0Dzhjw~meeY=f`%fPSkg+()meO#nPW;d%>X2&8y}^iOHBYESnU`O;{eCaN>lk@$-tfyj8b?Q!Cik96`gx9oK0;n"
    b"D<t~CgE|L^(6L}dPpklde9LXRm$h2%D|#dgW8#sEmSXp4l;MC*$jp5s|L%fGm{^o4dRBW22O;O{^({U>lN|c6SN7xY^+vVfPZlX*b"
    b"GU{gpgOzycoBGE`jVNkT&f?HmWF`Op|+SWk1+g~y}4^Z!~HG7G~pi-4}`ZkD}l6siq7r~TP852gKOPbJJ#ZI3E4^*MRO&AqJ4ANet"
    b"(WVqX{khQUSsqpoZO_md`;}G{a8Bwz8S?_M3Hvy0EEK`y?4ZC73KMq5>X8BFo&my!u*wbcH3s8P_O#tqBNn4xYVCWsCFp3p>QypoK"
    b"Sdkd`2N&d6tdv<aRKvsP0#hoDm>tGdf05i-aF1E^E!U35-JfkMPaOm^Wwe+J+LRc3Ju_m;x;4?{858?r_WP0<+H)Mr!zf^_8^->=>"
    b"$C=}pw@iX#(P)!$)#00utR=}tJnva&FEd4O(T~;*+0&}v0-K@Q&P3-=-H$6FA-wNX{W4AwY3vGN+%Czn}xg?|#pr|#cwSqvA3U%^c"
    b"r8`vL0>>I&fqO3A*N?+|0iqsWE`32j=Cg)sf_YEgmMf@kYIHY~eO=9_C8R2iUqvOjByiMFcJMcx&PrWo9Q0t{AgIf>LTnQ;cP>_GQ"
    b"cB&oQx*%!w!SFeQYkTR1=LUE7S%Z$ZI2sXpZjK*ubIb%8Gy)7jB&$|+^6H;-w`Fc2ARCCVX@Bl1sJ)$pXaR-AF|~BE%!`>+p$*Iys"
    b"BFE_n49puTIiMmyG$?8bCRwxJ?5ZWz|h>Mt0DDL@s%NM(<~~+>pB?K%{1!V=-g!-c?TbH0fG+jCgd_pC0LqE@pByVa?!P9Y`>H^Ib"
    b"&Znpk?{=#}d0BAOS24U3~KT?<}E4J{evYXQz_r|W$wF3#09Ld`z>VK^o*lgttqZUCpt*mm)Dn|4l-uJ(P*hCb*oF;#20R39b(gZoX"
    b"lC)__ume2p<OGn%;q%iBf%<LH%Yc#IDgQh%&;y1!*l(-%$F-JkvE(9A!G^d9$_ckS%y;g;g7_DDsi=Q7+rogNv;Wp&HJD#k7kO5f6"
    b"xgK^!vw6`n^)cScH+M&+o}PAB`))ia2DGeUzyL*0CH4J9Tpm+KU?+z`mMP}Edl~pbFoP-JgMZOLf3w0oiin#@Mg=jveis=e3m1q6w"
    b"I2r-eM(MFJ3vdnNX1aS!EKE#+nZ&DQaIn0=jaruqA~Pp_c#pffVy3xK%zQMLxIfnvZdChI?75>Iv!R)FJuyE!A<CHmH;}YGyUI(7@"
    b"Cq@dB(9$X>c`_9`~S<73Agn<uAtszLXBA^>V3^`cmXC_pk9ms9CF1{l+GE)6AyE!X$^E{p#aF52^hHJms%Ak?>S`5ucJ!yP!l?7(T"
    b"w37LdUYsaU+DnRMTrY+KNPQ3a_{;CCl#L19bYY6P*RR~^RyEstEB(CCr694e(NrL(~JMo2!zbBHu%)BMfL?{<+9l?KXhAnZl1x&1O"
    b"B(wTXGuxJtFkJr;1MZxq<mN``EEiv+Lp*s$Mo=aC!A}w`^(4eb5NxD!My3M%l%WFqC7YM*koh?~&*?yMvDw05LLF-swe~a&0W8|tl"
    b"w(@Ed-e6Z{58_BvWy8%@)C|KOT&Pm=R_r=aR-eu@I?h9bJ6T}E0&9_X?$fp;{0MlB9`7kZhxIJTW6BNQNFW5-;emS`K6N=Ul5W$|F"
    b"aPyBPUlNj@@3<8MG0;)3}Tx@XR$SMi8f2uL6MtDq{@bua&+w8yJMAs@uj0$A7OViX4R%KEu8>%xUn^=4c1NSI)y-?UrGrJ_#gt9bg"
    b"|>U=BRE_l=lTH*D02N-hMP|y-k?&tTv@ft3qY>Q>s!^pn<_23|+uNXJ38)H>?Mv27eBg=06a96D@7(nFgYr7tX!0Qjq0L-3Jt!Nce"
    b"?4kJu48?d%yZ*UMvqm|^$5*G4tDG~$n@ubFu7NBkH-1>+EW?LU$1SKtb?Nl5fo#?PZpAm+3-);t&lmyFj2ga9Esp?ObhuP+{I!|%_"
    b"tFVJV=2yTldDu>D8fj~2csUR)Ghfw?TnMioo*(twJ)QijqlrhA6Ii8^<ukhzENZmHm8&Yyy5Gb32^aasPr;A$DDD++FbMB9r5|ke8"
    b"nu|ltwGZ4fB8EbsUunST#4^&rRP!7n%V0zH<>qt(6gWjYU8S5}30t&TZD2$1PW`=PPz&3kJS354s`{G<rMdo`H8V`IWVhd`5h!@9$"
    b"sUwXDB<IWW1uw92oT8_x6ypFBpn6aBCz-8$>4L<)mlj!rwT7lp{>CE_{)R|hB=FDlE~-)vh>Q<6D&FAIPPa_089fPNv?#&<i_o_bb"
    b"?N5a%*C1xTFVRWbN9J8Dx9ngKt_OL>lPe{a~0!+Kx+nsi32`R%kx`&8_>;S8F^Or*e%$)<?n|-j42hb~B6LHBn(^*f53xP>slehfm"
    b"M5yJ7MY1OZS_@N%=c%ah!q%R-1JtoHN?aD~d9mqIbQ-i?2FU0wtRovXkLz+F1o@Ig;?JSw)ug?8%zTac&gId=xpYOeY&T|_$|IaBJ"
    b"~k$l-MY)6%*qB(;CDhBDKj>Xh#)}mGT#Lt9pOp&=P1?w*aQa$Z~?-cm`uj6W>6uCSm(Lb?mo`<ap6&9toN^O8}M;lp;mFXH>xlqhv"
    b"uC}(QZSOt)YUQO1%*C^tinR?WIfU?TswFrPTqnCnf6IJ#PaHm621l}xN3`b*`g<fpX)O23@IFFX7cnfy0hc=@#PzhdU2-5{=3pa?>"
    b"O$+XxIg?P4hU%2o}U((<Z6GB91n~T!QXD_|I9rY+^SJxO?J)mHqdzrujdPd$i483UE!PZQCsauC=rm9{%>Ps{NP+pq-CtXQJNw}wh"
    b"}r<jY|g3sOo+;8*2T663v(g=rUu@FQ9rKK{5x527JJ&a#AcH*Eg!*9Zt@?>%sYf&a_3|lF(|i4h#tj$ma+yWYFAMz39$I?7^LAfX>"
    b"o4(hLOpVxmy9N*gA0Z4h!=&nMjjYTr$&?T;lK{^%^1f6-H)fwh{GxbriZ(i~C_N@-Duw)_COA2x-7s8Q|6zX0w28b5|nwu>Ya=GZk"
    b"Qet;*)t0mX#>5zpyAY>-(Q5&}DS`pp=A200}?;uf=nt{WW2S077F(OYM`Er45f_c03a%HO!KA^{sr#RXa$^o2F;4_qntU9h&o(*1F"
    b"pW9})pg~-Kk*knY;@JIKBvjA5jD7<iy9f@w^XF;N&{RJ4Cf@ZtZBA@DEhY>9qas(fchFU^#`uVmXUgA0>6J806!bzBaFlUjyQy^cJ"
    b"qbTYMD?)IC)~do9~W*XM?Ext@2xAGb!}esUWc8H&d+o>SYuP5qr(mU+#p(F!8%2rha0)DF6vUDjYDor7gP{#O+I3|<r7TkWmj{b%R"
    b"eR@K-$ac^l^C*MXKc0#8B3Xffx9F9HxUf7k-$K&~<GD3t%pK5nvODJTVJc{uou2)|nl*vsN1CJ+c9*dc&}{tPij4GTYG@=g^YxN^a"
    b"qB7Ha3v+34i*JNd>9v|ny+W>pDDm&}6>X#95vv+Y`C7qKuy7@X@4jy<ldq^jsmk$z?+jO-Ug2(Hh26iLWeg{wbuE0}3i4aY<$>lSX"
    b"QdBJ9iL2umppP#sk2Ns3GH+YEv*{f9d{hQED31j^=y5r!YdQ`;3rDMOLS|Jvf>lr2Az8EN>FG_@4ANEodsw#00+BQX2jjZQM6rcK<"
    b"c#mI*X1T=A5h6ABtvDexi+V2?Ydyge#!w6j9jX5!BWTz<i9sgyNDz`q8GL>ttTW6qFdfFrzVQpa6378UolVqtoVA}PbwUV8!hSNV6"
    b"It8?77}-R%Na~fBAPIT=k#x_Cn24>XYQci*P&8_HivWz&-q8nH4Pknt4ol{004cydv_kiyr<uLwU^fRj=99z+O~Q8*gu0|UqY_DE<"
    b"b?-=(NyCNmWF-kt2^JK})Lf0e_B(07qBsk*Q|~5xo+}&p;1rN-n$XM~is|Y>*J5txBlrExmy%n9!bfbh0?6TC3hW?O4H6P-VU#=6P"
    b"Tn*5PjC*;hqZYij$$Cv3VrKr0qIDmq+)-nV|-SR1A^CR7&tBGAku@x~S<5;?S$E|{C-tS8UK@uaa>oA%Exh44l#!L*OlI7jukSxG-"
    b"^7_aCNX4@R4HFa^(MTb+BrZ}Vm)r{yiw^4AdjHgw?n)gU!soCq?T@vlQ+QL{T%)35=cS!i*m0G_XBZJ7}@rZ(A4J40x)uzIv0=G5M"
    b"3RC_HLAAqVPR`Ry;dU|;U~g}t20Nx7T+YO5q*Pl#u&QJ-uyZ$>QjlQChHW4ZkFD&ss)}qAeiZAGVfv`T`eS&7N9+Bcf&Czg6}3M%Q"
    b"S^cnF6lnYKxE!nmpdIaJ%o2S5>a+&4s0<>Bk$$k4sUahr}~vcEr`8C3f&IjKBBu-ZBBp=|F?1{gG{FMutZB=UXF*{%QB<F%ajtvQ{"
    b"ss0fkGop_UpMx-ro;7bMz=qdTiP0yrDpi21eefk~<w(kLEN~&N<MPiNR?|Jvi8v+w!6QUVjlz4<g-Md}R2ydilwHugmOOX5U}xvC}"
    b"Bd@au~@J@6=7o%Jcxc|2^+`W3CUk3Uw3z|f}8Rz0_ZRV1N=28e(tm-1r*JU)k9ws@RmG%O{yOJ0+5POA5E*<q~fnE_{|z|RLKCtWE"
    b"mCHU7;fNc^0d%qwSR8EHS@8Y$izbMy?-OcW^Xdb$_lFZj{TJJ5;+Q>B!LP}b9FgXnI=WYED$C<a1Z|Ao53i|Xwn6MkZN6e*zK@H#5"
    b"z6G94dn!^Jl$03D%pL+8C6I{G3T3;!YJ5g3#4GRzxE*a-HoR>Sgz@$;o8XBs9vfrAg`g{5<v(|?5R&Zm%oVoVy?>!R%QFAli0AJXD"
    b"JF^(v-gzIa+?z!tw($=^;D0{{aYmuZPpkLU$qfyd68HY1323Y9)Hr?SzyUKl3mJ{l-+byZ)3~hb1Sgt6UmE49sh<;#YXgp9bN{*I_"
    b"^J-<Dpm~iS-_wU!V<A@N5qQ+?q#ASoj;2H{SY?weWGwu_gfSe_VNESA+vXoY$%q^D=4qaoMvH0N`R3=-!HnMzhjMqQ>zNnRdE8kUU"
    b"6TbE$nYF`N*^0B_2pA;k%nB<V;9UM9ZsxDmS=nE8kyZr@H$QZhqpMYwm17h#`)?8;R$eWAO)2uyaJ*5bh2+z@3lCqjY!A)D16Ns`^"
    b"nd&eLY*M>)WI4}2!gF52nH1#+LiTp!*=3Z#jpHklp6##c~l7$I&Ts>&2a+|5#*hetXl+8%L9(&~%hHAapc(sW%sB37=JVLCo+B@AG"
    b"SqA*C3cQS09>6EYS0@>auD6Ddv~QZR_=|3C>1Zl}+pd)T?N1*{#$dT@hGN#E9up#${aK{77al*yQKgxidIZ=Ar@sHRI?d#Gf#<pi#"
    b"m8@TI)8r4&(b^m)wDNz{Etk58o3BOS%}T*v|m1E#nOBbC?fHDnpvJ@A_U+tQ+tiJh3JVujUl?p+8+WlqhN#GgI>z^6jyWe@`P8sfg"
    b"@#J^?W_s3($Nr1waDLaQcykR_Ogwl2LozGeHjoBKKOPhwS$2U5?voI(s@rdM_Jq{Hr%adUR{G?F8c?pRw|iOmxVxY7|G(lv|*r0Y|"
    b"5*OuSjzluzkAp|=!%v0)RistehHOk)vj%JlIZwNC{3IsB}p%`Tq;rA~)7pi^WAJ|qX&!mJX3%5@MY{M4_=HZ+n=$_7aJ4PIEND~r2"
    b"RCg>)??b8T66^nA}DgVPM583tDiwDZvhzxUnVk|yoKb&{{#ka?f+6<OTFJ4nAwK_v<hrERZ(&e&nv#Si4;#+&$axlakf28+(%#dmX"
    b"wrjy~PuoJ4+FyxS^f-?Iy(&`J+Ut9Q?O*qa=9HCIxexPc6j?G>pK(YJ*Tf2c@x~2Z;3#~sszLvzQJNvf=FJX8++9Yh(R`(UfKuT58"
    b"n2^k33M(oarQSZI~G;j+CI~b7>~aPddpKtr^)b!C3?#ZX$6z;qB`3hD{LiIZCo*G+Yqa7b{}PS6e_yB+Q8yBv6%Cm(YtHR^!jtOr!"
    b"0r={@_4B=TH`*B6I&Qt#fLK_3k`XzKqcsa>z@qd(65&Z3J)~_!hcG>XH0yODQcS9J}l2Qxc*c@~|*b%w{Gh0(K`ROpWB!)>c6^uz*"
    b"11Btp+MqxxKRIeLF2&H-DEDWw=`0oc&y%w-Ssid~orEiZtm^%KJ_mi*E>{kYIE3xQYL(kPrcX2kG71|YlUjMT1cTdS$PvmRTUIhZ`"
    b"rUp)ib{$D%`Az{ia{$JxLrz8;Kv8>Ith$E<W?bG!<YGV+1cGx>C3O5W$7(});%I-|b!!di&wkt^-o>TxK%}@E%5oqoAd4u)NTllGt"
    b"y<(hFnD7Xe>4NF?Ga)FTkIs?+yDgSRE|jsQVHrfN5>u$1=jXEHC1N9OigAbxkqiq4<6l#bLcEpVh_yXX$R#{m(LISJ_+t`V;w*vNc"
    b"tJqEp9hId>92((sLAKtHboKrDi~0GIGDbDf7lq8uhH)pK4q$Ifb&E7Cf27{@5krnfTj{ndkoVB<Q(2w$*l$Uc7VEsQY%1TEso04k2"
    b"#0A-a>eTu*8IHEnb8%_h{!f?$}rVm4CJqZp#omhM`Q4(oF85ul%4cdS$hLlx(Uz)Tx}khU|=lSu$9<N-gA0fuH#cFuUzSQK@9Cqw?"
    b"ClT<f}ACvBl7(7=EwRR~4&$ebz7COTTteLPB>JufHgZu88D<05}Nu4@4%%jCUQkEHimn+k19KyF6aX|8_}yQ<fs08Lj?d4mQPK6zX"
    b"mG*#O$JuAy-AJq=_LWVga;-(cMn6R=C*-0FP>yK0Q0`R^Ji!2Va<$D-d7h_zA-<R}afoh|=;h7+mBdybFkg0TY5Imlivzw*rh=da7"
    b"7PmbiYFu1>-##9lDn(X~6;P=<#}uh-U@i=IT@SV`mA_4SZjYb>f-@e$L>xQ?!{~|o%8;qTDs6-z;xVvcK=)%yQR%h)uhL8{+Ln7w2"
    b"qS0KE#jIte)6!Eq^cD|>il_jx$3dpu{@AY2GAT~ZE94BbgZx&;{!vxs!Odu%5mA>ckIqyHAA+2AUD_?jhf7%@tnlTT-sbC5aGRCEa"
    b"(_B02bA=lXKLD0s<7LZ1C+veK_#vsAgxrm@JsLqyB+O%<>J>JV1xc>=Be^#lLL`Ol>zn-2J0^V0+&rA`|90KpKweVA?{Ae7Cn_cz="
    b"L0V)*+RpGPMFti1s@=s3VieHy%Rlz6)}c|8GI`<B>gFnHSwtvr(p90TMbagm7B{e9xWY8YL*Gn{;!`GR$(q0(k`nNXs&RQTC<M58>"
    b"~<xOJU<JXj$Dmv{;VR1i0zW$bMBx}ocG^yR`OA4MT9?y&Ck0h*B%32X^P(xz{-*))Dk)~+xgECe7V*{ymcM7GEUN3d7)wcYp`Qskh"
    b"v3MvrIC-Frdr)LN6MiInw^$2CDsg(|j$JIoBK=xs<|1FsWZRb@67>#)GF`w?QTocG!WF-Nm%P}B1i=+-kr09%9k@~Sx_=Tg$ifS=S"
    b"jnsAjX*oCZU#C@+;)i-T-Vi|q{MtoKL6u-jD|~4ja{(hlGyr`JcDk56%quqz46bS_+L^(%z}{a5}XItW@8KW<8z8t^oZJoQgpFdmg"
    b"fbApqEi<90Cr$TqZTG!k}%dzlmBlWIE@T@vQ);^V<90mElD^m98+%3&2b@>*=;+f>geHGEuwaTHkH+e{Ki@5u_X;x*xt7zk(~m1%@"
    b"(u!Q*2}sE7nKN(agEmMu$oEJFcoLF;Msa|`q+y{EA<k$({6=j7!$ZCV%vlD$XC7Wju)1gQ*P@Ih2O>h$nvtslizlNh7pzVASzXi!3"
    b"EV+M0B$NXzeUqhYBwB|@4Bd3CoK4&mhCbT%+e9tA+mv%C*q$?oq_xl#(@?cVLCmS4sWT-u_=1)4f{u^CsH8B+}cBsA{GN{VTEtvK*"
    b"0Y?%A%A+W6Fp1A^^QH|BRxuoH-R<>1bVzekrMu>~p5<~GLY0pp=`e|aY48Mts`5`Y7Jnc|LezailGDVy?0#2CoJX{8oFFmp<bd=Nf"
    b"oR-NJYPR!?ELY-{-K2le5d4C`C+o|D%}=iW4GCY?kZoaLs7Lr-8LZ-f@GC@6FcUCVkriP1yQ|7?Xh(SxtK!T7W-$3MTiH*uV{)3ws"
    b"pJeJiVha>r$>of@cbK%^XUv5rCsl)DUt{bo<rb4{msroqziWB;O5%oV24x3%K)5vNgMaCg?dc4a}7U&PV}(o3#ZUO_7^j2*#&Dlr^"
    b"W5jC@IB4Ov)3!F`kpwW-C?0bQt$n&wa;BB--1dWiApaGeBsl(Q!{nO)zBO7znYCIOMza!Al0F6GLgIFa14TZ-Hqop7Y?cYtfPY}bC"
    b"rm=4xY;KU7z99_RH@|!2o+ye<jRGT|L_CmFOE&~`tEe!QnL$K~!#nNCsrbE$V90_NmOkP5GQ`Xz|f)qmW!34ZGfb0ndjeZMi17|B0"
    b"0jKQ#zYbwhg~QzNlXqZ3J>&-?e8#9Dg={NgQf9~%4o(mFHQn&n2H=p#j7?@hN2j{f7Y&$rIJXbaeH?O;%rnRLa3lq2$#b0vjX4|KT"
    b"%9G%@eT7VjlMs96%)aC6Lo(O;X;+oL5VsaR;%~-cuOI=Zm?Nc2DwK!G{*}W0}tDs&GOWPq89`YGwvno<R=KggcdLz*!mB;Lt!|w3S"
    b"+)iBoa8QTC<WiWbPPb2=GE`YRgUCwHT_j$DO~?s0{-!*^iXz&<!P2sRj8oiZX8uk}@QpPgbaR3}8uASlyj_@DPbAUOIlHr(q;<p@%"
    b"W>#V&H7WNz1Ld;^EG+u6eFc6qEk_TPIJ37PWdm8V(UtNJ6i^B8`f2C`knGKmnai#hDit^dp=jiRej)J2~4q-7Yc?~b!rE^|p$8%0)"
    b";cKwO|8$&H02^Cbqn>l?I{{uk`u%1dGo3GEA^5YxloJ)76c2I=XGF(kQco1%%Oca@rE&_%eVNQEeB;+ZyFS~Y-KGE}+<NLv9mx7y0"
    b"bwTlY06!R6o`~r!M*5bTd4#2C1LxYQE+N{3YdP@y@^My(`$eyM$^=0XOO9>X5bwnz5x2)Ux>quh)*%azH&__?H|(}!Mxws&_H*v>5"
    b"XW)a=}jSS3s?EuOXg=bhWSK0JcebHVLcQT7*DRyNVYY6ucj0-$^aRwUN^K*3;URIJe~#=B8`~Lm1F9lb7d|Kl5{PbnOL5;2Fzcl{F"
    b"1U3YNYpso9-LP>j*hW7~~KjOL<RMMHGt?JNlFh(pX-e`CCj!vj8opO#e&tTWP-NkSG0v)Nx|=q-$cU5>Nrj9lObVp~IVh@-Yn{1Z~"
    b"_b3v53~qaqE{c9Nf@oqR>Ma78g-zl5_2F%$~!Nhlg$(8MS0x+69i2$oX$PLxRMsXBFT@VxIJ?nstNU;UXqA`8%O77!1l3s>BE_d@Q"
    b"n4xz=_|9j&m!hD5kya{WeeI<N)CAK;?AaMeeMOzJ`7hG;$ZfoaCrR$1)fO-~=6rqjc>uM_fNt^$7xiqY?3)oY%Pa@VwK~(>#NgQ5_"
    b"9#s*8<zulO;+il(Q-kC_9=72WL2!j{_p*mVm7gv;K`^WV#AO}+w~ZXdHypjUk@GG`Pk01bL*%oMdV<1I*OHl9J_XxC0eP?^hk~n2%"
    b"?Pn2-U|IOZ`l_9Iw1)-Pv6I<jIi!^1U3%!6$h@=f?A)75hg$;IQst81cgWP0?Q=Z(oQgnuOl4xFT<N;^a^9OE{*OzCzc4Mc#&dtsv"
    b"l~0cG@ao1>%JI=bVS2VDR#|eO?F`JLKo{bDBa2Y{I9_*F0@OhfmcC98Fdz(f0Y|!$D(oZQpY#q+Zqian=;D*5V1l?2Fyuh%@Q-;D5"
    b"|ywdeV`pjZ(o)7^SmM<pi#PkYE+p#2XniGgR?plCO*U{deN;zTRVT<k#I{tpTMP%!?J`5GwTee~Dxm;kw1h7s~g0*1>4=wb*{Eayd"
    b"dd1HTd?ZI?m(2k?d@TKb-35L3bQu^NF7;aqDzCF~_{0~qC%=1GcRF~gkP(ZyFa9qe@7vtYpX`TLOzmX+@GeIPDv{P-lfX>sRx}>cV"
    b"Z4^SU9P10wxC_Z)lL{(!r*pky4E=ceSlNwb>bu1SOtk{*8J{(&+x?gs2UI6ts3CGoh4RFmK4|W=FpDIT?-Y7#Trz39(Mu-H+D$%1y"
    b"Uux*Xrxo|Ts(ZlsfBU-r0f?u!j9Nj7WtnPM}u>`!Nl*u4WRdkr)PWVbIZZl{k82u-9}mG!vLBsMH_n>oU2GLvMm~{^t8SzfMU8y>_"
    b"(8~$Ucwb_ft>piLC{azR!sGGB(w|aVS;G*`e!Ek2(fcwQlIN2SHsqN3zgeg$;WuwkmX`6CU)S_W$ZgpreXz|7r&#!{SgyEr}<wJb^"
    b"GBnZ(u$!=#r%Qjx!YnLrXtr!-7pkJO4ZM?^)YZ)bYx93{S(3_~`0GFz{1)?UlLguC+7#Zi^1Q5l-B;o9#~#g6ue!27k&Y1i@MUbbV"
    b"o@Rnx4(njjGK@QoJHTlbaf7X>`16Za!6MMIl;-g8Z=GlEtRTI$@?=~Ivxwe|!#(B9+R#@RgcjGIEwgdIMBA$mI)3oN5UMV|WBToj*"
    b"UF3cH%3%vz1fxg>&EDh-xw6=5++xH(Q=G--8Xa>XJeO@yH^%%ZqvTHMZ3d3UFJRBO-9@Q#_i~&n7*ZZy1o3>Fnd3d4-yx$Sju8kiO"
    b"c3#og#E&$gqaJ{kZvK9IZR0Mh(<+XV<H$%>K)A6)R=(S_=%kL3kHj2sBA%>;LOOfi(df^e?xRoOA8_PIx2aJAw+({k`xn+^bDs34Y"
    b"fPbklcR`QI1@S&y8Roh7}C_-gjx+83lKseAzpcvR1lAsG&rv^n2pozI%RV#QfT}`R)v_S;LENM5&T=qb$jCdCzU1vnj=ezg4l)Y0G"
    b"hs?1*W(WW7=RSbHK#5|H=GD_B<GHpKtciRjF`JFa!iv)_nhE!G!$sh?w3t7DTnpmA@&bWVy_6lW&F^JDI<l`)fT^55L6S(1jnSY15"
    b"Y`mRm8D`tebHK#|WIx+~H#%;h%FAwn=Y9)s;`%&yt)$`?KE7cAdgL4A2Dm*9OPgJrU^{RVf1m$|ubFph&Wc4b(*YfH-s`Bi)P%qHO"
    b"Aj%h7ZGE7sE_zWBzqa!j^!lt<N#wPL<D>#%;5IUx>vlzZKEn2DeeoNH2eRPjIjt*&=B<zby>A4R4Myj6H8ZE0M+U#jH^u@X#1NUD^"
    b"|*V<RX{0XYu|$AlA0tQ=Dej{*LW&C8XJJXJi>**3iv>C+|3u)_SEw+OK_f;C9Me}sLRn^*-)=TXCNm(p%%<{4@}IL0pP%HfGht&$*"
    b"TeymDrl6o(Ah^MZ6U^8K=O}EL-vi4TAI+9&j8!5Pblar5TA0(Gmbag(aH~gOz8KZFm#r9Qp$=o5JFm%EyT2pQGw^tu846(SOFkq<}"
    b"4H$h+NZRlA7DwX+S_rza$U?4i7H4%L)|`A`~rmX|<IW}xig{!c0<V_xQs$BGCS4RlD!CxKyqCGHb7nBtm(`#1G1#hQq$Sc`I1o%kE"
    b"Px|F=cgRYk9fdgnW5skk$dvQCycQQBo&ozN`x=ccfJJ*ZO@|DLgKHPlxLmw|S2&Xd-d?NNRUV}e_>qWfB*UiZ?hnG$^?DzRZ*^Dx2"
    b"4B4|Xb6=n-tjUi4wJ&-s>`&F$^6(4@*vtFCjS<1cw}@}H2lCmZZPvdPC0@(BwBx;E_9G+2Kc&^v@gybvaUV<f04?x>B`w@<_mEs@g"
    b"-U<zW--8q3#K@H+7aVQBdU5A*(`MU+a9O7Hx=$R`?6H^5e1vLnM}W@34-D6n&(%*-{jhD{}$aLlM9G<?Y(cZAa#+u7{&-uyUrB(*_"
    b")vN)M1UN5HB=L-9S@{hcm6e2c*7TuO3zHYG1yOxvN6AI?BD!8QJDDL&DsmHro}j*23(Va#vmGKfr!#UGo9I<f3}`W`9w%G+D2fi}D"
    b"@4vJprnMgFp@Eqbo7GJ4|SUS1CZ2)*niOH_)sbHT>?OYS6M=&*y(w^LFcgycBS+KKb-komhdlKUcdK{P1n2_|8nVU?5&XP#8^#9^_"
    b"pZ9&~uTkYS5;)C)Jw`Zlh={3XFpX_CB=B4K$6HcoO#Ra?bwQaJda}`k$j}KP~a_bB~UerWgM-#40fiHf3NP&?!r3!adhnSh$^B%CK"
    b"?q2;!zTei#RjYdQt?Oo<6i)-;lz*u_bL4s6bCWkoxDQ6N5$nHftR*J>W=&@JD__!eZCqZg#a(-#L?o7T@A^{j*~z@Te@$~uG$yF?&"
    b"yStBU(5L3ZyPosL~3?s9KEyKs8F)P0(^mb<cp%$E>LAH)1be>=}djN*CD2j^j!))Usu$B#m*#T0aR`!ALp11xo0<ViTn!b)SCQ-d9"
    b"<Yma(}qA@&q`jHVb$O-e@>IGNrBiW@9<4LZI*}Si=XR6a063J$|hgyZZ8oz)VU<J@~2{O1*vlOe3^6tD;^DF8_6BiLzIrg0yKRTz)"
    b"c7>8f(zbW&$6NByi%oOMst2R?ss^*riAu<380HwiO@==t~?X+#cQX+Y{ui#j$GBEWJqX<KiBmwZh82x<{|X^naA$g#z!qJoTNrbG*"
    b"?DXl4rbsyHA_}7`E<e;CkRE83KooAj+#NJ9KI+^DMA^)8W$W{BO8B$eS1O`Uz_>TY_2<s5-7(Dn>9`zk;F6Q3~!dg+Pv8ZpQyO{;~"
    b"n5ws)o40_50+D#6BXQ!is^w6_vEzRT{#YpYNPuhA<P0NwPO;SiGAnrOL;^mP4c7*P`|&+B#EC}*f%KuC>vv4ncp4cRfU8EVM&c-gQ"
    b"i{;;Q)H_kdf96$iB>AR$btP<pft{A&*UB_(+x<V8(|6?i};U@fO|IM#O5@nuPv@P^QFX%RFyw!w8Y`1VVk0gw1@bRi-k&>7NbKAfO"
    b"V0T2>++<L9IaV%>%=3R2)oKQ>I7%u+_$JyvP%r-e-`DPr#J;gk==t7Urdmo04Q}geKw{2Ds|OZ=XO^KMD0&B8@&HLef~2E66SXsj4"
    b"y5mD=n|7GjchbGUo)V-gdA8Sz=*Qe4!O&fP0PQ1Vo-xG9d$X-rzCKc7*1d~Edw&z&z?+}Eh*vK^aFmXbpo$WC1=UnMt<B-H+HNm@~"
    b"By~}(-N;Nn2bK@;y%UI|%dqvk%`hsQNZv5|oCOjJ4;>{N<8Ao~g3iHLcWvV0+W3D5c*jaRXgs(d;F*Ej|u&ah%-s>0&_G+pm2oaej"
    b"A;aM}5B|2p$seU$SyMSFCxZ|k9cWUuYEOG+EFmvM&RUFi#D*X6QCJzqV6x<Bvb5gd@l~*<*2|Ha&(0({pP$1|-eZCa-rGyW|4U57&"
    b"~76mvZA|0$dnyl6Vsp}zNnqJM7N|zN14{(;pbpW(W4=Z)=7)&+89;G<;u|x?<g46yaUa~e>S}f2(#`%Rap>b1KR0S>LB9py*2G~eU"
    b"-=1$H><`lWYJ)QOH~U>T*Ygjn^n*LXx5&P00?t6m$Jz+|AQ0GC0dT+vjzP=$l&Fk@~*1@5h*UB;rBT|55(Iw3A;zwV~)0kMzRLuOi"
    b"zmsnvq&nvwZ8FJU2<CB5U_s)E^vl(k#+<5ZHvuE<Q3i}}DnH}$E@l2c3EiPDI#K%EQPTqIe+#L*_<4$uv>FERmL-w0tu)U-Un{rx<"
    b"7V3tG1%4rwWKr#rCOYOr2zQ5<5T_{1hDFKeSWWS#nsw+zYeyN9(8u!!MhIbZu@_X+uf#?iB#-s;v$@}~<7*^qskR?lU+Y!gBDraUV"
    b"6TXU-nCA(CxYXD7`<0Ma*UOeH`~F*(Y51~%V;BaC>PbCZ5wVazdnb}5vNd7yJ>ApRwa>UjXAvVW43}ghdu|lO{FT@yB&H9!@Yhc<?"
    b"JD-qvs;N7qSa=cFE>ydJk`>&PKhyqO}sspYc1nzl!n9nPpFW<Oue`OH%Dck$Y!RH+bB?NYI=mmOlGzon?zFyI9HI0d9#H>+Oc*5UF"
    b"(r+;}E?N#M*6N6N#fT$mCQOSM4_juds(4*SE|NU0Q{Lyf373Nyzc31E+Y@W78+SXktf>NdBX44^uWTsgwxs6uPjV>Ly%-dK=MK!_O"
    b"#9T6t{U6E~!64TcR#h{G-b8FjMRzV;E*>!KCz89KzGM)+|~#H#J&+AnymBGZNYWEaIZ1}c?0o+}wGSLHnhlDH#ld*Kx=VYB$Ac(nU"
    b"}+bd~4efrHE|0sKw>z=B%fNu=WFlej=!BF5v+jOWs=2#S(hiau7G>r<}et8{*biUE59*a$PL?{~Ne(-AmZE3_Dbj|UJ)ugj;a7hmn"
    b"Zvc5{CABii2>;1ypYZcpXpKh-{FiaCU$54zJej}c3F0#s;UnW2IcO3GZyG-ZzjW}IiewFB>-*^CB_4G5FY_-?z&b!W#`ukaf3)_(D"
    b"{i5ej4rpG6z8vxBX9kbl$?*hIENVcioKzRBdd{DB0L|a0p{rj_x5m^34C&V?iOY`5Vn<tIp!H(dT{zPzHNUMjzFH>R<oc)hv51m4o"
    b"|lJGT;5fx_AWjKppHNBK^haiV;6s?MKIWry;7U!*-ctc-g0FNqAIZ)^w#YKjJY*c4|s0+FS+?ol4#9dWUvE^>IpW9lpBgF5bfFRIr"
    b"Pz#dEE$1OQ2(%oHXPk3i`nZbG<}p6z&Z!nek(VMjnr=QhfdyCZp5Y$tde1V02$85rDa^+QXIGZ$Mp2;m$zFU}jGQjyac*Ipkczo9A"
    b"MC+;0ENP)cu;N__Xy_9Vw)eS`}%cK;g9O0*%ZUc5&uMkG?!C+<+Tqb6Nw|X1}&mX=(v~?TyPXEgq!ASSxlMC@3bsc77%L;?0*Nftb"
    b"oj1``S%&4bFhYg=xQ^yXPl^&stTLULxI`VvVQXj&wI|;%;ZN+Te$%ywZ!#33&kk41F{U<Xb*Z`HD8J1n@2juHFTI-V-1KVC!_|#DT"
    b"nyAJCL;)Y3~vReCCpIr1M|mkpgu-QLS6~i+B&gs&GRY6QCHpZ?Wl<lWX!bon%WrZk7*1@kkzT&p(A?!+@TGJJiQwf35_fHMZZqK^K"
    b"V`Ste@-FXfZ-_9awEa6wet|!99@0VhuPho>;oBWwJulP;8u2rJ^$YF19wED{H6(aHO5hW>NQ%h_ZbRJMp&83jnxeYnWaKJYZB{|1d"
    b"AdF-odQgHG*pg<~=+rh|ag=N2Kw>5N-p`ayIa=W2goJmINZdoo2~q2XWCF%Sw<TXw!t8N*vRvS+$t#^a7I!jmCH!6Qm<KT&0UzhSM"
    b"u0PB>aqELwQcR&_pxBti#?S^B4*>U1q5W)vvhFqH>D}oaYFK`8d*j-f0aJ*(cMquEV-3o<MU7+?7Jkw46o^#y%>H`Bsw(eZrcKQ`w"
    b"Wy$!L#MoVTN3OMC(o`|Tx2chJ9oTBgG%-~az+fxk3EI}+?}RC)VfGh?optz{<#btdBHm7F>HDte!3KWsX}9f_gv~r4&lSew&W9rxR"
    b"KfD*njIbTC}K3%Tt-(-7=p%`Kj^0IOTardZnsu19k;fPdg><hD3If$v+7W&Bt8?UVuSze9>2c$g<c<qY?+?#!TjBv9W8sztWX8led"
    b"t`cjF{hha!C?GQWuSu=8!5M{vJY~>N4`;k|KG-Il{wl->{~bR>h%$h--a%O6$7!l1N<2SVEiFIK`p$0{h#ZrKynx{3!6y4`%G1y_z"
    b"MTw?D^ltOo2w&iRV*oM5}9wzt-6U){4p)?vJ=^TP9b5P4#$_wC(}&FRCXHUIl9!AZ><SK~qBIjj(_V*+{Jm2W`Zb=29^X%4vF(Pld"
    b"dhqrVKr?rtA4<vqE%LqF+tDO@ds8=JcV(9|yxS+J8QkMuoT|7^+`y)GZ{0p)>lH~Xj>2x5qcqD}v+yC;8eD8B>9x;aqd(u%B<<y3O"
    b"7|)(E^b3cBjRfd)2jQ5rd$j8S!>V+q%k>l=ryDEuKrhUId)A3{z7-}Pcu+_mYCKZTjC8*H9IU6g;sENwKTrTLrv34Rcto_y44BnPv"
    b"Op}-4dml;yNmC3;inx9eIAcwf`F?M%Oa1ji=^a)MH5W>Z%=1gohfr%Tj&Ae*xc%<Yj|y!2L6X>E8q9jV^vP#Q&GN`uwkJk)v=z~Wd"
    b"Odi_&bUH!I@kcC9>w(W&GS&F|2}5*204V57ZnD5p_PgD=A#Ir*!C+r*4@ZXrU<kg%Q%s6+UA&$I8k;SH{NkP+b4o5dWphn0W@QIYR"
    b"T1LRq!2Ehz&VmW)#5zunHs2&j7OT$4TX-TE6!X>RGExe@TZ{a!de&A5N%$)dUtn;-hxe@KYQgrs0U`S*jjTdIa_7uV{ACX)sG9jFL"
    b"OoZY6pkWK1C$$6nrz^PTviTbz0Y#ru#eOLa<>&u$m!TF&IyF7q(DEzneWJy4^wxhxW2>l;gF(G)FH$A-8sFlxqvnEi#lXYZV3PH3s"
    b"0_wuB{GCZ60aW$k4UAKUj=Mf^G>4S)6sRPa#nRha&3k+3MBv#J3={mKya|4}G;a?wUm=5lCulQL_mr*#_z{BGxtU1iCT4|>9L-2PF"
    b"-3I&#>*XeOI0A~lNwT7t~+xq64NJQb<Z$DW#x-&c+*1?O%;NJNk%>?C5IFP!D3r_f&wo~=YKVG{sgCOiR<+$dJH~hAk$McD>*#^Z#"
    b"&<vv(X|hsU1R>eRqwSm;It-jQ!_*G!5&8HhwzF>o#CI9tGOEL$CgpkiumI1m(;(QH8M{*M!{=^IXHuSP3b7p>(nB;c^8!3!L3>_T2"
    b"y_g$7=pec7P6<tG2P6KHoSt?z*5VNG)`m)O`I!k2>IM~OSZx-Xlu2>B;&o*5D)GU<g21q2Oe>}wwm*-^-5o}4FdXa$1pQk)ZBFWpI"
    b"vDJ!8VlOBud^=C^HF0TF!h5Wf9dBMp(5(F0AEa@FF&PxFDU@L8QLYpiOPV}htHx{J@&y|6Rl^VmmDKghJe|`9|R~5^dh4ek~!$Xux"
    b"<r9WVgNvXK;}=b8G)f#yGPT0yOUCa#iCtTI#U9X#0%Ib2(k$4_ux$!5zFI<#8v*Wtp2itlXIm{j5)<tM-oPu)mu9!6JW1j4u-Qdm$"
    b";}8*$w5F-s=oXgPF>nJpY9Tq43Uh23DP5-V6WmdeeQs(Rq{woH~OU#K7+FeiscKWLgiQWh#urc8)R@bV-m)D0{qpvgv+OuklVv;XP"
    b"S36PNuA;ZyUBAT$Y|&S&tw6u)$?@YR-f?bYi4hhio{M(lNb}f3nmt&+(vVYWqEkude~`2MD`Er2-Q%{UwpU#jPq2vGN{OTv<|FH<h"
    b"A$vmwd>=hFtQA*6o~r`epCvEb}{n{1T--nBCERs5|Sav$+e4b8Cvv&pgV=3Gs)oz9(qVK%KM4aa)PDOBunE7w@{F@~<#j^}#5yq#5"
    b"%kIC$Ko&Y+&BRIMb?;=3tw;FFU>Tt15McFM8zFTUn_dn&LXyso(ly(CDes!FE%cyxL8UoGEIn_1=!kuIM)>?)a*~6R%9`0oGNXEbJ"
    b"{8x!f`Fv{ZNf{|n2eM(z+5sDFFY<8)sR{{}3PVPZ-Z=ON&o&O%nWW?yHV~=KQKT-AB=|Odm#@Kw%Gp#drcvx?V%Lc#nX%hfI#b#ao"
    b"<7l}gp%3W4$6)0yjEIe16<1^wi1x!S?dW)gH~*m5K=7fZyu1wVf`SXI5(XH=!@{i+ILq0NCu!|Hu3sr1P0p<WX_s@v{klAJcKsso5"
    b"0oL(VctSKmilBe#xx_5YMO?ND+$ARA{Fv#QC3xHT{to-m*o5v4zeEst6h45~nKFS<-plvQ=3hnV6{PZe2-7`|H-9J-e=)K{al0h>&"
    b"0=e4R~Gdz#q3tlWx*_-m){9sYxX;D;s{n~r4HN0au0*J{@YtE6>{B(xnJG<IHa;L@aR4q<<^aC;pJ0BXf%kU?=CFpO!5oDAk!hJ}k"
    b"rC$i@aDv-G&B^hg4Anbo2oL#)FD(C$0x~-NzEJW4DEcRFDk1sk7lH6-zh4c>HRZu8FI``N8K@s3UVzg`=UW01s%pP)EPU-ow+Ip>)"
    b"ZPW@4;CuvYNju7Q#c}%rT#O&J0dS@R6DxnucPylYutv1p=AlUO{0GQJzQ(&6k6M}xb>N8D8C}^`qVKIo0#xGZw44j`6~Qhoefn#b!"
    b"~*lm=$B6hq2n_A+Fj4_O${+;?&zo&FY)il3p~!s_J-Mln=E>R&WETBEuA|rV|u+DE(gzG0OPyy_Ym}_L)aDPe@DkM3A8fU3&fOZYA"
    b"(5uw?g0OOZ&!*cTFAx1pxcyxZ;8Q&`g60D6<A4Ec~YauGn)osYmjk8<CrdXHNp;h!02<UiPLrV2cMX<sFIh{{*fKb3J7qvd8o+(DF"
    b"~mgyM-!&<V-!O6e=RTQa&F*%F^*OsA8`9?E2v2b45+%(9<A^}{P*9ob9P<@2lTi)~>GmY_w1cj&(3jFBA+vL%E>Xi|V-cXJ87v_TP"
    b"xX~N}835RA9{iE#rh>}X?>f@~sm@1{szDsS$Ww%Wp-KCcrR}T{dX~m*bn+b@fNfCyhk84NU?RWs&Qf$&T_`onCoH6epFXXQ%H&F8n"
    b"_vW<CmvJc|@DlQ8TtuT`O5U+{)-MCNb%k2`J)-}5j#>;RAl75MQ?*HPaFoozWgDO#1XBS2@0UDeX5sxE7jtGvpT+V_w`$bK@uy3Z`"
    b"WX1<nqLn2bzR*KNPA{kV2&EEd&TV)e2~*e%`Ql+Jp9;{ra475Yy&#Q99J88uA<B8>s8(NML~Ak)jOr{h{Txg<yG1GVBN3wqqRuHT<"
    b"s+(AVQD2K{Bq@T7fO$n*+BAN=<7LE;Uzt;u~#>f<F_=@#?0|G5G~K^^iHS_II875`t%00&I~#t6*Apm&mjXy=dxt0C^09FT;^kyPy"
    b"J~mEA5BVxnpTLw>N4{;&R6mun+OMrk#lX$|l`7J_}<w?U;k+*f<8>i*I;?5T!dIhqEUfIo61(K%yeLAW6kMDxTvlkC77n)6TDZ1)A"
    b"|vf!sq;Saz8Ouvq#1I!_jUi~Mb&a5N^wp3oIjD?W_KJ#z#L*O!(9nxJ{{};HBbv_JJtA`d7{cf${y&8#W9s$W6M`i0w8I*{%MDW)?"
    b"r;7##ZD@8FDo?N^8@;!IN8>bT`M7kNJ4`uGomF)IbftUCU<8bIui?YWxOUn1{Rnz1S7d&Mt8KFi0gk&_!Z4V^b-kFI7G-@z!k}XRt"
    b"qpzxJ(T1FKYq;O*}{EccsK`yLi5Tt%$DPhI~*~;hGzAaH~|95%e%_AYtuzeD5Kgae--J%`hK~!Y{Z;b)xqj-g9hJbJV=Po5BH-EGB"
    b"XxLj-DQ6F|Ld;XlhqgNuO{Mh-%BWzh|H>qpmUockQT$L_gSH`(rvKftBATa<<XbqEv;)ZTgc^Qx=vd@?LfT>?`j>69?_deWo(y0*f"
    b"2Lk5sMwP=*cWovg3;gbc#?b5w^>fC+ejW2r$oqxJmAvU}d)A5Qg=&}9o|BVUw?v6TXR`MF#f5%fAWZ>i>EyS81#y2#PT(pF(@jHg)"
    b"Kub7)NKxs00Zo$5Fk%rfizN()ium9&Q)v_t`WW3%=4~`0DhA1$u*7S&Vy<b_K#frH6&9T8Ip7_^5%8Zkhs_tJ~^?GE5(>E}mD#0QB"
    b"LQ52YJ;&1M4(&c0C?7O-&jame?id`^ms{B6g*Nvp675>1m2wxsCCFwgdsxzXCPYk1EBJfIb2$@GTnsVPKJ<C;$EY^My$!gq!Q|MLl"
    b"=CpxF(B7|Tpj2)T_u_JLrcD6`?>OEv7ce^XuN~7tM=<a+exC=cAp>;MNmqay!yRSisI@g(GGm!1#IFbJH<zL+2X#uYPxiwCwHtTIo"
    b"#g|`-s3EC{YwM<o4*~I>b|0YpT371P!1ZzZ`)-XN!P_t*~N9Kxz1TK%8Kt*%eN9ZSUs!_p<nNRvGvNnr^)-hCL)%hLm@QyL*TPIvL"
    b"!)P;O>?VaT+p$(^F`{K<bD->#O)?~AmO%tMn%by8(7-{VK2fax`;=~Mo*3@v%aOx-$yo^mJS$<&5WI%7N@^m^bRb-o$p7iudcu|mT"
    b"12^qPh5bXmOU;^=f(J{SN&wF)+mLbZI`H`FAvzpbOIb;GNe(QBO5SRC`ll9r)Z)5pUe{PC&7u{^Fvo%MiE%t>?>Dj$}tM^d{GeTj5"
    b"_gc?evAlfiJxMd|<qfM8%C6qexun!qFl+o4cZ%)Kc2zcq4|{3avqj7z*Jiz1%^cSOp=C&SDazD)zQmDDun*%<A`g~v;WDNlw=R=@l"
    b"XdZ?)lIv%_XysI+XWmos}p$Z|J9QAI?F@ETZi<gz)tQ}H$8{&c5dub0+tTW!)J5tE5K0nQpo5>_6U8OVt*EubY17y+V*m;RM}b>g$"
    b"j5Hv%(!DEIPL80?kO*pWNxnsbH_41HcaPSmJe{?wfvp2^lK|3{ZPtn<NoRT(X*p(nFttSW7Dm_mQnKqk=;H`}_x=h?l0Yv<7~D*je"
    b"0QMjgCzYG!xh<mkQT%V`IXq_xr4#9n7Juq9V<wV!);5OGiTW7O7NJ`wMWu8?XKv_e&_D5T#Kk1u@ayQY23RURM2@_-%iV@3olSgbU"
    b"%3vhim%pywJ*h;SFU=UJd;etCvSx|#z9DHS!Uy@9kZT}#IP|y_B)EiPRnVec`?~Ux8ev#zqM-soaM<LgYmWF>t>;O!~EIiukJIkLb"
    b"j0MXjo5rtl(PJR49Ab2~fdy?TUIyJl5G;cIKi+dg7d}9*k^Xm6FNsS-D$uG*GUjXDG^nUGaWP-1=7x`^$w~!acA^bGmrY>3Q5mLxz"
    b"nNW%i#u<j5?vC(1KlSt<(x>1CMm&<?29#Nx!C8STm9v!nTk6K0Hsh{BLOB{2L-E1=HKtwk{S7TuXTI@$4;q8L6r`a$8Te20NV2i28"
    b"oa87=x-5`?l6cw>ejFP-z~t!sD<}6%^_f`3^yvOTo6UQUs+0^Ytx}Jr`9!V2O?MjY0*ijm#z?Uf?iBD?1UhThBFHj)V?}YTFO+bT)"
    b"~q4nUex5Pq{A&U%XfbLS2{geAl!_Ljto1}NBC@o4e=%u$SxD{us(Vj)*-`fWyKSwx-}P!Z2yMsTaiw&~SE>5jwSxmb=(q$(X*%-?C"
    b"{afHp27xHPf^)5E$t*NPj37+*)y~`_QE4O?^9J;rJ=fC^7DQB35uL`(hZBBsAkRSGWou*0SP$s{ew2N@+BJORaiZ6Kb_;x?UCK_{-"
    b")AQ0F2w={)2MTrdO9I@f!(2%X`v*>jghmrPwtb|e3;Y@fz9b%88OxP3`85KoTQo29eEXh^52a1E7L`vx$07h@FdUBfUiu0J)HZk)o"
    b"+2faB*(Ln6iCEqu|APrE}zjL2N-+9u?N!QBV#G1vs_Xsn@jOug?jTrDLmQEVqL+{dz%mb9hfEDu-gbAn5aeHQp36_-pipa@x1ksux"
    b"KPY1buo`rEL*pj2_!|na=EV`{l!A{qyx#*d<rxZM-Dh>zg=dS%j^K6OhwZ55L+rmx$0YV=R<?f4A<CH1Jcx?QB;qi_F+oHkwTX)j("
    b"auR+YnxQ}7JUHzny#ceJB6yNU#M6dXB~iXg_#d!KDLvvcz6u+x~~k-E4Fv8u#mE*ZS6&q>7is`awPSW*sQ*O&0k|4;j)749sH-|Q;"
    b"7;ZY17Ixj}^Zyu3M?7&yj`66b+OX}`b$*9fP5M7`EL~a>LEdIb!Y6j{6M<`i6kqnl89#vhH8idU58g|!JZ15Pt{fKKE<<M4pmd5A|"
    b"!}OyY^5L+|C{a6kP;R58&OeI(@)g<3ATu*18DCx3UVIGPd^%vPKE8j-f*#~EO+`vff{bne)I`;3I)i2~Fpy2V(|8>V&1AG=A^3ArM"
    b"s8%XZuvu&-Lw{w|A5HZ?xUBxIj*30;gCCc1Yh5B6z2{{-3JfswHm)#-a;jv-wg{;YxI{uHo`<i*=1Sx<u=g_?mvBPGx5k5w&q$3HY"
    b"m4Knb43GQ9x>7x_2qQ`>u^)E=A0QRLdyCG<01ufV92xn+-8uNpe&32<k>r{7|&wwejhXhd1gGSP8_7;Ofe>AUA5tdZLcshOKx$M3I"
    b"^9>4{MKxK+(IT5{6WgSmxEAl_ymvoLVNW>hxIC67Jb1klB>e*KX*g$AmC(JpyFP6;=(Z1LNpO<oK9;P!U)5+6XDy>c3<UmmSX66F("
    b"r*I{6t=Ha+g9Sdi<ya)}9(v`6<v}~RCCxYWn&@?n1vf|ABY$;;1O&e-^UoH^nf_WXQb)=UJcMNW?{qoUtR39nHWdSmJXR4PHbnHo7"
    b"2cpmh-)V4(Rv9^Q_WUjPxuu8;wQ`{*K{Su_P^W|Qz)Ke2{O*39q}Q9}EpjfMh6mj&@Zrd-)gPcX8d%+#%MOo-#WDV0qqYiMn2%!TH"
    b"VecRxGy4aQ?N*xWer#uq%>qfO(i>xx|$n;s|sI<VsJ$8o4th|P}hrhJN%!)R)hgw?M3pAO*O2S_{gp{qulrz<pgMncN+1@tL1J#13"
    b"!-ypdYO#9cW?970?LD{hnky*3|V;B5MuDGpXzAOoVIuT*v(O8IZy$&Ix!-#c%fupj-?c2cQ5yQG3ySIrY72E$JY9U0y}MjkDED6HQ"
    b"?T0B|GT?i-!L=+AN^%pEj6taWD>%PAT<W?dz*@_N8wU`IW#9L!(E8LMiyFBSX2Y;xRJIc!UiJMIOeV^DZME|q}Q_dQc)XVuBAU1q+"
    b"4h1x-FJkvSW5~|ze>*y9pdg{iwFg7KmK?_}j)!~cjiK?|rEio9OcS_mOPwCke7YwL{3v_Yhx9bEJgxK8qJ7u^LVd-!GTMeqcLeH7F"
    b"M+ebK^{@dqpx*^0cl+HPZ^;StK!_zoQaqDIbM;o#Z73?>%3w49LQLbdI2|^@20UkgqvXO^VmS5Sg>FRyny*bqu8*p$R6|nGW`s1B@"
    b"esioYn`L8Use(m=9&zczoK5tvYMzVozjA-c9fm?WW{#Xz|0|VcczNMQHt~~e$;^?o!6t&6y*!#`PQS&$tD(gk#spg%Nx|M<013U#O"
    b"_pNm8r~}wTxR&x#NU_(t%i&(S&~Wli0RX2Ko}cj)iOPK`?45>p__@7kryDGFxCA575QX^`|n<njgU{=xDDhc**lw7d#&vD&%BR`C*"
    b"-{`D!Wfsnl{46_~<1K+vM&iDuH4Gt0!wxNtc~1_I#`nJQxOX%#YIS4xaDkTs<8TcHE0u`oX*uz|<Au%^_H|CZ5h?3RE-|01nfbuon"
    b"}Ih-#X#Oo$mEG;ZcNS3KN-bFa@^BYrTvi;PiUoxs3&9xQrN`Eim;Q}&@cCj(_p@yplR&&;+G&3OTKWB}+8kt-txN=mHP8R-bv%B~i"
    b"8r1~L2d<F!vZ(#^0JUk-y-3A5wRyKzBPpc79SL!bEdCf;hzDn+gc*7v&E9Xg!@gRHLHkq~Pp|kfMkYY;2PL(gIHwybd)5&=QfS<be"
    b"s#w*^#oF@cqMa*+c)Td9~?ywQxL!)usz;l>*tHgzhCK$Yl~fWNJ~9J;fU_WKltBHiEvrfk2sHvdo<HKBfZe*3PEpXd9MA?yd9K|<P"
    b"@Ajk3%C7IoLnyKtO3plq%2p96hQ#R!9x592+Y&DI1^|q>^7x&?vcc;E&}@^EJndT%%2Qg#17wAsw9M^`BN^LrkY=?mOW@<s^G5AXh"
    b"mmEkGgCH~0W`mbF-Q{O|eYVu=GX{7@#cn-7}7wngHh*BMjCeduP8q2CJw@0fnEEwjvt#wDF1TlPuF<QBNt3?>p?G;3;=SiiZTgqks"
    b"L&p;!geVxl{WfD#p1U$=4re$fA53tf({>ECdk}Zu(oM&%{Rzr`$hT?>$pU8%H?#N#DZao11au;=G9c2awtqE$>b$UWmwJrFn(Hu?~"
    b"8T`d~*E|d>xt^aNwXpWb6jvou6K^m?xHn0AaCjN2Lm-a4P}13_dJafT*g=F{xyM{B%k5Zcn--(^b^@5;G2)<R|8dsAXbX%G07xGkA"
    b"yJ$9?=*lSYbXuS68nK3neoRTLC7st{jR#Y^SnO}fNy@;sVu{c`bbi>EF*_)aQ-=5tY_l01p;z)+&_?Q?w`eO!l}k5TeMc)UsMzYuM"
    b"ruu4LBBBg3~(}chyo8$&??CKaL$0WQbAu50*M5m#~+T{eeN*QEHN6{E14kCvdbXyz5A4aGE?r?9J_|PnP;nFcdnM>8ZZiGS&@-!kr"
    b"sHM*Gi=FHk9?pKnDZnpFZ?C?A1?+Hy7S?;%rbnkUvHyY}55|1}u-_%db>gj*05z0T30$SQ6E<mK=ITk+5XU$Ji8Ka&#srwn1wD|St"
    b"jFb&zUJ?g#aM7}Y#4TaZ)&`7PVX=8VHR$F8dN-Db_-67uUdEw08AOzf6K3<FHqd^S}H;eI1$q<D+&RG~ZSfUB$e)T}0yvO7D8>HZe"
    b"Dz#JWPM;)-FJ}69FZw9i|Kn{##{WOM!6KIyVU;B)0TJ(k(+&Mta^A2%FUlcGaYWKz*nMi4(Aj&@0S5m7xu&>{Rh+P?#W{9O^@J_jZ"
    b"Dt}VT9U(Kk<56cmfaVF+pr4gG~L6KAwmHtJf7kBK65^_1M-r(<J=X!7@UTz&(h8P*gPQQts%;TxK&zZUGkZ=47s>8;}>;44gxGZmD"
    b"B#TPZ|${CdE1j&liqz?Cx8*zZ1b293mtWcEIZVlk4}ac`S|~QgdEfM>&6gUnySh4bLyTV@vP!)+eeICu=5(Va_~v2Gs#5T157zoIV"
    b"^$eoWl3Jd~a8IWI8*eq<mWg53c(`bo5wn~MejQsCXiYI&Ze>+fAN{?m2Ys=-AU(4|FL06VQKn1)QlA3Ste%kU7CGxmILZ<ycC$%gV"
    b"3B=eVIvapv*TQ9_tAn-PoBQKRwQ;oFZN36=D+%>EOkWF`J|CFCb6*Q$PP)=x)ba3FQA#`5>Zuiafd{QlL#A?73$IU*KjW#WjZEU&N"
    b"6hH=LQhrOG4|a{Pd};PWSMlhj2D8jIAdnV;S7-wW+pA|+>)?|QvX5fMb4l@InYbDk^ZOV@T;*pDE{(~`p}l@+{zaT(i3{m^0N(+p2"
    b"ISu^3nV%h&q@6g4$F6&@o_r)@QTjjJl*`UHDsF0KG4mtanT?4UMlxPk8n-XzQFHhB8c$P%m9-$RG(s2;rJWMu7-JtPY&28XAhYfZd"
    b"ckAJ&-~gneG4WVE)o}57FhI*_GetcNhr3#gdp7ckUOBI$7Fa)y*h6ziResX~c;i=)Ruf2tVW&@RA6r&ZKT|W;r^5V?9K(c>OO}h+2"
    b"*7(9!}jBA8&p-Y_-iMn$P7<d>)P0b$(Pc{;PpGb_f&p9AhXuU8}wa;L2KAr><1POX+iz2i-I2bRVl%xUdV)dP>w8e9EkZG{8%{InZ"
    b"3lI5fniz^8l<c-~>rG_7xy0-rk!8~JOr#V;!3mca^(OeRTv|!NsbX7-<yo2KwVg@pjEfNw{L)7*)^#VN&C82$gx7XphE|#o#Liq_o"
    b"1iB{9t4`hiQGlJx6+lMgIaVT$3nHI$&vRmi#4jySRrpjJchFemrtkB!e&*N0DrtFfU^s9f7Jl78j6ldMj{F)8Yoz$EL5`@i)y=_kq"
    b"9^1Srt8FAu)DN<66C(3swpVuc!scJJo~%exaap>M8E@Kgni(9l9SLl(sccbCN9C1F3SM(V&CGXbvXqp8%*%OC&#ED>tngx;OT#_JL"
    b"mBKwsis4?072#3=-rT&2+En2l}(Cew2(U8MM<`nK<;qhIwCo*ociaVUtY-vbwBPc`-pG=9wy4PSJs%Z=CPuNUR*I^`V#PpF<yZby<"
    b"L}K9Am!vikrj0H8ZS#XGT>_q9@9wOpTIEjb#2#o*0H>92RW`f(Bnj<CF)a?>VEh(#pukENuG%?u_MrT}|h9AXy|>WqlgvfWl<8We-"
    b"&+4LUTCgO10^W&k_Zv=dJ15%_s0K=oDte$t#)h3AtebR3@#RdX<iW);XU)`z;GG8b~c1RZ=OW=s9_nZWIDGiL2&CIKYFx>C03;sHy"
    b"bbrM4zbMj4fKCQWw75&B#80@Q0%qo2|GSt$mHDefVv_cB@TmtmRw0&<;=0CDniT*gNOa<s0-gXGD%NVPxO|iV)l*k#E%{_zq~A|-t"
    b"XpnNMRzhf@q!r*&4AZFSXU#Ubp%U~%*wysrUcSn$?A7(zP&>hePwhJOz7yki(X)Pbk`Rsp&47VWjpCGb)WZ=S_)%o&bG_8JopWG@m"
    b"%iQq6b_G=W+k|k^<5(pbq+6gF?B(pwGxYdB~BIoSQycA_#TUXNfv!QzLkLNv$IRgkK<}r5kjvaL|_}Ihp14n#*_hG2MA0cV$oQN!C"
    b"Vf5cVppgMfjj!GOmkaWDET0cUgtHZp}4ciUiWg}wj8<aVy2{i9}bGy7MbzWs&g8T!tuA|>MT;U*MoWUzZfLne6$xqnKJ0;p#Wp`$v"
    b"W7IbmgR2NWe7MAphdjtHx!T<X1d0vty`vL-;Dq0t^uwE@@$jK%4wxSjNxTgr5pB{D85i~ShIENyGP~<{fh^LS>F2cmpMwS;)FIDbX"
    b"Y!VMAf_AJn9R5hk`wssXLK3cp%UY94hnUXyN5GZ8NH#5pz%wmT1onD-p2_(IJSU=TLUsu(;YJIonAl2ax=-@J;A8&&rGLbGE-Sl{a"
    b"pIXxS|+$(=z41l!iI+<8lKwF)GFJhYU72t;JY5Il*@*UOdx@`?&JTs4@8aR^DW-!CPsV1%=)NZykZ-`(?|^sOgLm%P<D%fdM3}-+F"
    b"=dI&C4Erl<_p+8TGQcM8%&Tj2aw0!<O+EOJY+6fM3{)h-m~1-z%7|VjIYSx;Wsu{JD~KDj|G-$Mmw|E`ZDCq_JPEv5ppDqBkGp#M("
    b"50r4~1e4mX=FwS#kVs>i1iaeN-yssl7FuT9Tz&N{;(&Ub_|s46S>=a7s|v&wQtM>&5!<x@wHM_mP<w>bTjg}VJbg}{{$ol-1Ajx{+"
    b"?Tu)-Sg+VXA7r|`h+Jrqo1_D+vXR+4JGGE?Bi%sD|w7Ypl6|Jo{wx>rcUf+u9f+lVDjuI}KRdJKo)e7<vHpZbF)XPp6@XNN%2k?aW"
    b"KDTOIc*JWW?@1n;{z~P_$ibrWu{fe0-Q(*S7U{k{&m$9A<jA2?NH|?zROzRs7Xmn~R|x7^jg_0Y)0=`xw7j5)6Ea2K+mC;h^j1d{u"
    b"U}+1KS$cFJVTk&`yF4lTQNx!MIkthR<4<C+nosm0Z04-Y0wOzG9kvdf}@;KX*3<-J(Z?cP|3;XCsXFn9937WRi{1x#Hr$~wqfaihC"
    b"#suKMXio=NK;T-hvuVrp~?`fAQll@sK{B2Km8LdrgR15eNylO1MioFRJ|n4lstpk>Y&FWEQyJim64`NxMH6GG5lmD&85YA><nsj>S"
    b"i?AmSinS*&zB`8}-R(pKLJqdjB3h;{K3Y%ei;It#hBZwu+!8|4|~rvGdXJ9cOH6aA&~I)^Byu~%Y`NSxH7P<tk{`m#lh6vW8=r)CE"
    b"1qLuzNw~UE-vIM8<UztK4%tiyS8ECNa?F$QC7alytA9dbZqj!z=QqF-oFuI6LwE|m6P7pDwhNJ^Db?SgB-_`ubY&2hh^5UNnftzKd"
    b"Z3N6<%-Y?CQ;XgX8neG!10y5<t1$I806qv}tg6jyx3nfkrToLrp|*m-+^N+M-^+m_<tWcqt#OR)CFspuj3Em4=63;&e=s+m%o+ki7"
    b"J_w^5x(ar#|wk*kXA4AIi$aH%X!|9D~3i#rS@xZYWN4Wt9m<b-#dVE$Wbsa1#0ph=qghZdVmRW@`alS>susjo*o2z8mEvQpBY{n-F"
    b"}X$Zo-{1e0)-3dw{!8<;RwRI#b&^^lme<sOd1#;c;CfaD4rXTod@a)B&5uHCq@035ITzfz0pXAM`DtqWMpsSwar16k--k$-zh;1m1"
    b"D|0*x9uzLQ~wm40-PrQ#<BQ~oFV<?&k&XanRn*7cocy)D;}1|aJJyCF7#+Qr!SZ^rqRs#=N)Oiy4(7nNEtEG~Q7=NLh9u@%rnqbfq"
    b"v4}tq?Ikk_=azi<J^j81_$3y7?k2BD>ds~9}@ag}rQ0qi^8LoH&m>}q7i%IH}5UDG+FhirLe)>i)3yCH2Jn|pJ<@XPLmD=v{C=y78"
    b"P)N|)u@{VRAwDz-T)CRYFdQ>L5`pf$afh<SxB}V5_w;Hp<Zn<Abum5G&ZkDpJkC8K1QXgdBXY%NW`QghrNN~I|Bcfs5RWMjA%+p;X"
    b"<5j2)jD&^DdL>iv+IGXDHsx{vD5S^$Y0aNUg1;MVO+0xSm32aIB9B{a+kLP%Wh*Kg1r8(#3*!@XmE>@+%mSorx^rAsqA$QfO;@Xv&"
    b"7-N7b_<o@6?K+ZgylqNoSy1rxjOr!#tyYJxFfKk*WCsD&5a&zqG{G_keVj$QLy^s+MsO*66glbNGGL>2ze(K34GyLxp|=pm0AKy)S"
    b"z8h?sr|9HIh1F?Ovx?sRwI0y!lKHjycdzhy&{{260d+n&w&Q5fdxe2Rg76{(@D1$MLjpa_*T9%&5JYUiQ&p|4qB>IgX-xBMT=Pi_O"
    b"}E^K%;2@DPQLzTC6#cc*;n{#<~%k-)vZYZ)=Uql|FKtzV{fkE*AmNt~QFX6;F<7P>wBxdyzS^OnU=?W!>d|*rMiC_T%ng6f#mTKk$"
    b"GSprI<qD`G)7+_WaoUWm&-kk*uH8bM2W)Wsoq4wCQfrXffVt|p`qH1a8IFJ8z&lW@MnyR+*w=$>0f+e!@<tv!cuj;c4fL5$x+>^Y*"
    b"6*3L6?D2|qHhd3FeV(*YWaBa0m=kYg%Nq;mPl+CbKJSN=kmN9eZRGeKI)ZfsR-h`1cv93`2RFD|4XZtPvv>7;C#6^R%8q4Ov`}Uee"
    b"g_gmkmjxv8wKOj}_gYq4_hk*tFmI4p$r2a8B}RGdV6eYwOLeo{zQ~flMdPO3_=%8LO8pt!xAnV<h=rG=|rCz8FnX(+y%%lC2KgXYB"
    b"s~ss*L8TaJ6AR5%>--zkWWY|d+4Ye8@AG^uJ(Q0oOaqNJsK1br2~Ol(S-kFPZo9rSnRpq+VH%(aL=080A5O`=MxEv(mI!+x&++DPG"
    b")77P>aoz`+(wlBiuP+o0m1{P2&2kUL$(BbN%vhDeP#)5p;VROxJP=SX>xT8f91crcRC5s$a{{)(ypQSj!>9Obi0aJW@h3Wd-r!60@"
    b"SWABBS!ug39erH#9#D+rPU%jJqH$x>SnieCkq~Tc=x+O*PK{lT{+Vh_X(WEpCv5=>tVp|$j!S~#sdw;tG|e;yaaqXi+R2U%(lsP-R"
    b"8^D)(>5*Z4dWy8gy>EB@2bH9X?&DyHNz~n+&8=b<XN?+dCu;m@qR0AN}#jQB3QSkCc-_NbxOA;az2>r6x083SiPBaGXVrZmM5!ug("
    b"yBZU=(raIQJbU!ki{w(V(g0Z*<LTc{d0T7v=VZ6K%+mDoF#)$%t0XxTrN2(10{{E%mi$g23GT3@pu<S#dOrH3CP`-7cyu5aTTd#cZ"
    b"WA?$l$-1kK~*H>XvhfkO~8G2yuv#+sn!0?XOoW<SV8e6mN`#~QIpO%YT=^D;1wa#mQ2*1hFTz=cwRWW(r+;1!%13MqQ1Yl14`T!w<"
    b"iU!(z0a<RoYf?P5Ku{Wqum2FB<=FxnlS#+OF*QT|pMiCHm^=TCxsI^$|Qo*o~lAHOX%;#e7F!vw+oV?<o^X^k46i$jM`O(b#qAp5#"
    b")&K?}%JXD$_mcEQx+Sww2kYl=S%G;%=^49F?f--li<)!3lofd#xNG2G;9*ng%hCqgQ!0q+4SK2-#k#76q|<{feED$Po+)lsV22=k^"
    b"_|Kb!N7{cPLj-F{KL1t;{VvkZe{@U^K2vTgrqH`hm~k6A^KSZH1m1CpV;ZohLmu&=pACjDHwZ^a)N@QacnwF|Lu}0SyOs21h*Fxm7"
    b"AVQ2Fb6xuWd`Q(MOT@e1`69<Ovi6+NFS&`b?E3TY!2zCCB#A)3Je;j8#NFtH{|Vm_#9@!}XsMF*)Fi;h1<3<BVB+xD#XN(IwMYTAC"
    b"jAy+t7h(b==#IrZ9wYbZj)Cu?xH)?Uo$51!UT`!wrBm<?aK`0j{K`1lVV!oSGno5XNU!f<IX*J|bpBT0V^>7u*8G@nfD;Ttm~)Sq!"
    b"*VuFF1VzSk^G5w$QSlWq~_YnWOJL^*NYVa#H2=K%9wt-5y`rdTNLo*ns#t4_Wm~sLUp3*olTN|qo)o^8F%Dr9&P2))hx%g$jIv&h+"
    b"N1!Fhx4%M(*bMM^8j4vQ&H>@I@QaR|7E;%6(i6+lM4P<F+2fJ?<}5st5eddGExj}|#-|Lr8vf1231l`lV{+X_IO5X#ud#m!xzr3LE"
    b"E~}zsjFz-TI$Hd57t+Ag)oxnF#9V_I7t2+S`v7dtqZhwO%0Y{qdhQ+Z3DxUInCp==Dh?!k!<5fq|K6AkfCMKqaks(7D(VK6Ub<CE4"
    b"Bdq)8rXL**}Nz*_#LS?1-g++MM9I{zO*inUB(aEKq|z2j9W^PkM;Wx>eY~9Jo99lF=N2jrjVTcI6hV@Hc(lOGWGB%-jbYV^2vz0Au"
    b"BFauB*vVZa{JlIAf`apqi{ABbgDptd?3*(vze?}c??iEEq5C6{&4Imz|TV^|{bZCD7YOLhy+Spa{$x%z|mO~}}Wq(pbda0oR4I<H2"
    b"U$eWZJ$RWmRRDjK^)ExB2KKy*!Y;2f~|M<Z@k#V}Nh&k6bg+>qf<0WA}jTU}6Ir(_TKv}oc+E12+i#5r%F(y3x;f;o7o(aOr`#Gd-"
    b"_BjCODrx1us8irbL@mY259jHp-&2%N&^a<IyY|4!VG$Ih`ca}{9j%pWU&gc9qXj$toL~kL;&?R2h^0stKpQXny$ch9$d#;MwC~5pH"
    b";6W#z(Z4~Vg^G<W3}SV+73L)hJ3DCfaK0L5SERpZGi2(1<r5y1$9&C|67Q%2nCM<m0SYXWV6K{Cn$WdT*RMnQmI1a=u_;bHHXd<NL"
    b"C_^lb*xHpY~niKNm=fW`n!@Rd}8%B<7vyaf%kq3x;mG+X4s=#aaxC@Y-HpS?NYJ)!86nskXA1MD1EWYe3}H4E`yZx&{g~h$E%hgv&"
    b"rVKbHI0_-oa$doi6iVDXY(P*XDZ`%5Wh^WvSmV`137y|u|vmc0K~==8YZXRW3EIsRLzHTX?+(KeNSueXhd7DEU1;#bIK!Ms0;H(5R"
    b"CH#xosrSL5LcXFpRvIfO+bxgFqKL#Zla<#CMEH+{lg)%ytnA3HeJvD6C%4w5=7DEs_e}{akOkhwK2*$?HcSeW=<WeTZ-?3}!I~`u|"
    b"nArz}wx=9T2lgi_FBMu&T2tJzIOqNk_p^vkX&6Ay{>lf~6Q?u8H{|799>68|FusH9?m?`WZ#dEk=(7Jq{ikq#YTFIoma!`uBMa2hk"
    b"4&pt{S^gKXo}&po&@UZGd3ZA6q!$H=zv%;%0a-zMl5-h8^?zVobic5Tmtn=s=PQqt&nU7l5=N`U+q+I2>7Ku1tv93hsc$TCRw95l?"
    b"%8L?_}zHuR0E2@YIQ=e}wgxJ3h^Yd$(V&0Iz5JE@$D|s@p;`l+%Vp;fH?wVe8*e-dlBW`?;yZU#<J*1ghcDotmSd+vmOGRG-ugR4P"
    b"|g5IFDG(L)GV2i?Bcb8<xr5mP=_xs5#jmzghj)lmkyhW0XOQD5k{7?dSS04^u;7I%jnE;7!ihs(?h(|Qpj4z{FCI70{Gp`#e;ug4I"
    b"vIXLH&x|Af-pwhUJ^3De<N;`wqYi*CL7+3Z0-mL{Wr`-Fja;PSuE$hQ^7F0jy>c-2>5V>*GAThmc3%G#O`8Lj6h<v85GegTEKQRMr"
    b"IueK8>OOgNpG3MX$_5C2gBC>dcT@58R{@+qlMOy;YJzd)<);ntxZ%{`!(i6#3%Gf)LB>HJVzvdN#QCrj&g8+$hmG3_(^!WPbU*5_c"
    b"WJuCyQ!xG&!WB;w0&x@O{cW4g<VSm{e399L_PNY@Id6gx$5w0qBVKY_?|2D3Fq*4O*$HMB)y%xk(5gR46g<sFT!0CY-fwFbrb}00p"
    b"H9KKvYAz(dR}{L>GVh6asB`zi}=_w*eX!sRB6GUfuKBhpb3ktNp!Do@O>$Q$zu6b1FZL1c4XaVa=QYj1pbxS?k7~8sfw@_gzscEvp"
    b"3kBE|HDtaQR796OHrtN@)a$J#aiO=e0@@#M?!+<=QjM@m(mT$PW+fffC+FbM#hHehP<G*qj(RbQAx7I9`r3x}#2=Da05sd8a?D`)#"
    b"G)vsF8DM!IuPtuazuozL_KgmOk;yu2-=DZhPSy7=DHy@1m$^itf*J1v{t;AWARz&@&P)#o)BMe}$V{dVK&^9e7T>)A#;^p6d$4XjW"
    b"0+NT=)Xy_-%s1gk=#gA=#9^25#*cy7X4jdFAac4Wgk*%D!*>_EuL5g}P_Z<Rk_**#aSA|?gDWDz12#O}+ZdwsjHMG+EPW~L?+VluJ"
    b"29Mk1oz%)|C*}ZdTpcM*I|B-^y;=nXn9twok3rjAW4P(YXIJ~k$r&6V4#N)aD-{;fVLLEJrFRyAHR{_(JxHBWA0XLF@9CI>2FfGyo"
    b"R~?2U-#=cr_%1w%xI;H63e<LkeaSRqloKXH#??6E0<~GvLLjYW{wkW}BLynSvHo_GM%z!$h;4N9Se8&#Dvb42P4rw^@kK_aXy&wXX"
    b"xWcYw*6KCkBzDGM@<O(AgaE)Be;Z&<;t3QUlWw^mUX&-ML2q!EI&fbaJ(SEZZ!oU|2jp;u)}TSkD-hWZKfYlYqdzlcm4iZmWk4vLd"
    b"cttPB>d3kCe3CZ^Krq3H8T#@3SSckq!B)SK2u<#m9w2FUa(e>$<E`@Oq*E>|c+iNhUvK=yv-Da<zbk8{4TA1`@X@Iq`T4`k)J4Zds"
    b"*n#sqpJ-8eNWaV{rD((69RlPZJKso^xy}y=fvAI{@btO*GgL<xJqn?;drks?u*g*mXS8K=Vaks2rUDV8UM~tZT-yM^Yt|<}6-PD+R"
    b"?p(3$(9!R!=R6=9xf_aIO|{?0pTXV*%`kZjmJ3exXeF}QpCJaSl;ObA(@F14GJ+glK2a=$5Trm$uTqTKX@-y&VITbVrDB>k|21P<O"
    b")L@wjc#DNoz8%T>gg*r^8cgRB-qrW1pDWjy6CdW1a5~DW1{@0G`o3t7M%lKTF@ri@7N%Hz{i#U$zV?;hWbf&oMVGqK{~%5Q(#U3Ul"
    b"8b?CbHVA+A=^P{oh4SgzmPcZEgEcOo>t{zu&ujAj*JkKX4Kz3OIbEtI#SD*<dXJRd`#(p=NSr(Q~Itt7ws@24D@ZzK|It<-mVfk8T"
    b"tfQjnb<H8p{l>|v$*a|S8LPVf!VyB0j0<k23NcyY7`|x|OIC^g<u-D{uqgg+!`43`ul86};0_VA@m;pNt``f@~qD>M;P2B<dd$8|9"
    b"6s{Kl!KtINGIngILzWgFqxDL7A?M!ks`8uH%}YfDYM5L2zCW&0q-B94<(h1`jvBKIG7p%??ho&nLVJvE@96P_MUT=nP*ZeMpdnreW"
    b"}EOO*fnXdomQPG{W@YebuB1giAGWInVHXEGJ%IHESC=~)c!_v^3Raq2Y|UK0l;w@Rn%x9RORDI-ds4mq>cHM8M78hTA-CF&kT1@B|"
    b"2g^->4HHl;zD>ngti9kdyf_gi0@-p8b|M&DFz^3>rCRs$(1}<mdD#y~#IY&#N6Yt)>q`7%Av{F?R)7^>5tiTl2Sms50J-HVGOVO+J"
    b"0JQw*JP1T193HbzAJx+y`jTB798bOIzGloi8wD`+mvKDph9S7?f|^DD#sE~le>LtbG?t8#$-xWK^lec9QV)e3i_Dy;sCwN!-)1ofx"
    b"!7hyYNnZ+E@Yr7a>GmhW3wtQI~l7j13=3O5<w!4UmcN<Hx(K--z&ke+{w(v%Zq@~g;&xhDRtIGXo3$0c_Eo{)5$%!>zCUmcDRY1q%"
    b"A{`ftu5kmA`HBwZ@JcA@$U&w^tNca3n<<S89VEmo>+w}wPUGFh%eQV)sH9ctX0J{~!HD`FDs@8Fi<v3d9fZU}ms{LaSLB24prsC8h"
    b"v77dtH#q;8%9^`r~voVR?EJ7h?tiV)skA^;jYENwOiAHMO}Z+7lJ1(OuYeOoKA9q;M`Y;`APwhm_5_-c0B0whVY*%48VV+6kB(T1g"
    b"YA;w{Z!tJP{Mm7qq+V8#8)#xS6x(UoSEEF9kq-YO*N1P~RIVvU8hz^*j@M)!&C-506SSXiz|x@LCz!V%A7>o1R!ne^L{4=c&Ev;Z%"
    b")I!MQwdzzd=v^OX7wLJiXqPW%jWSSqUH-gXh6(uy6i)Gkop;ppm>Y0PU4+3=!n!<3ED(_qUY5GMa(UQ%j*=%)A)48!I+)7yX|87S8"
    b"%P0$yMcz?=LOrEGN@KAIH#tuf7KV#`J>n(@ojQEHGSlf`9uEt^qghKq{5hu9wMg){Ui#dWLv3O?%vY6f8Bxh(cT7hyEh-dcJSbjGW"
    b"{O+@e-#>kT299c8d9=M!)16e)$4jjNQIsnz{zzoWq%a_SnQoUjI9W^PptBy`L(thahxh%<tO*XzoCt1`06?tO3{=%smjQ1=qkj&k3"
    b"toqj4J*tus4InWV1%7$$me3rwXXvbDy3Ts_N+(UTNjHf?Pfe*$dvbJ^_#S>?1%rX`Of7tDLFJ*WAxY$z5U~~kL(+tn_tZ!VH9JM_o"
    b"*OT2FmzFq90H00ptGc#PE9jNFfmubN<ba88450#F4bvjfU~d^zu1YVuV5J!IQe2weWQXVU!6Gt!dr|TSt;mV6u?Iu%ML&B=1<M0_0"
    b"Rh+;OI)Kg$2|Nx^I;Gvk9&pWhuz4yj9FGV`QwQvt(s0L>VXGno9<P2Z*Kh@3o`tVh+75RN`z)Bzox*na$-^?1}QMNEtt{*RN%F{l?"
    b"$H96evxb2BCf$M^A`8Cr0*2iD&GIT*7nQh_{2I*#7EXJKE+R4UB+AML?9SO1Nul0=nkinX&ZIZpZN}5NLFow9_K@>j%>AZ8d+Z->S"
    b"6x&;(eE9iI`Y<s%sd#gK(-B3=3)WSr3rr8#DHT-c15$)V1_V?-`TMUPok1uzGJ{+WOcNzdAKRp%Hl3@wQ_+GVB5Jwztk5y#;?fAO0"
    b"CFC8f+BK8T3B*;LNeT!4f0Tl2NH0NPuk#&#%1Ot7}epwLfTT4jD{QntBym}28J`4HJ9<PNcnogs4@2m9?jgl%befYXCG-%3&G?rA+"
    b"m(17Y9Exa-PX_t9Rua8e5u>|GZG*SrZd;vmjvM=$6+sb7~e3-I0)a17~zgx;aT;Ehr{j4%)Yn-<}4R{hxi_Ym8Vqzn$nVp$vyd6b7"
    b"1VrW66(!dgGx^)@zBRNM1zHn^gn_0rkp93dg=nL#}C!w(9EZFYiuslzajIY?}7#Y>3wa_nw!z%Y>8+&iP?W4c!sQy&v*;b;Rh!S{E"
    b"}K?ue{+ZWrfxjyIt7drAVliocnpIW2`bSajcG6QPF`;km0pm^OG34HZHVDIL<-x}Bss89_{4W|WRE2!iiyEXlLk-_j5HuoUD7weo1"
    b"i$`g!dNNsN!_T$9mhaMPSdRAvK@$h{QS=fVYvo;1jrG;G4A9Tg6rA@>xs`;-1qV_9(^7M171Wz&ks^`yl1-7hyZ+l~ft)zOu7{5P$"
    b"KtXnvi}meGZ=Z=V<^;l&1@&lF2aGbn9M3}k4Pr*HTDxj#7R!+V53EBUoYBoFx$@D#rBg&CGU+wtnVgcd|XZh6{ot6Xo|>&&2tS-BZ"
    b"m#;S{IG~?m+wKc?pzds&<{HS6eC+P$Vk3y4Y*jqxl%8=q1%1gypNyuj>px|J=7!3V*K{&2WI}d)O{xGXol%{DR%VkF~E*%Q1AnBa7"
    b"lW_7gU0mm&;$nshf$SLz;14(&so&o@pl%%g)vfu0c9wS<~Y=!Q6H_Coc?bBn%e`|14<h4bll<M4NcD76yd?8;82Cgn{n$fYzxDd=C"
    b"aZu)rSte&jkkPjvaP~FO5!+KbRb@2dFF_m8aSm6`{qYqElunUEVWbph@cnOZaQKi<^;<=Z)>MwCT?|IeyDnp29^tu$Hr&~MgE6ENZ"
    b"r=h;6{nYeRKOfK~>-g00a{^kV7u01<bKd-W$6SAEHL4ga_(M7vgQ};ey-_5f;Y!Xq1^OF1mYd}&Z8D%LT_hH31sry0<8PGj0(C6AU"
    b"aR2|1)ekKR6pE=A<EG&`h7qdAnl1#fN?%Ha@gXPsu|(T{)>8FP~znwn98)ww>@P4^8@wPgx4NUxMlMO$kX~c+;k<D!4!iI0}(8^bB"
    b"4d`%D1s&at5Ygxf3G$Ti}UahY0Z4h4-IG!Y0}m9?^ibWMxul_%Ps4&hVKV20j8N3P7k7^C;oPgF8$587hn81s=ng@Hh7aAS|dwg1L"
    b"|jAIj=U|F-uiwH_!fet3PxFm|-{)a1vRsPCziB3d**K@L}-a(1Re<3E)89nS&;^C}IL5O5MSy{Bn9CK;}I#2hb~U;a*t3Q4gd_guH"
    b"*bxH$Vs$G+pakU8s^5AmkT83amxzn|;JLhLi?Mx>f4#q-lrsD136)CPY{0s}EJgT6ajWF0Wq(u@^1f%Hv35@NU!MfH+buK9G&k}(%"
    b"%_N^-k*Bbzmyo}R%jl~?!6_FbVV%`_#;|4yD*9$u6VQ>3poS|{oeH9ti;d>{ObiB^QhO?#&c!AgG4Qm+poK%S@T9%{UH$&ppF@Mo|"
    b"JzGmtM?vM`eUJCCSuslKwhrbGMWQ|_VfW+qPd36?t^>$(%0{0T<S`ROw2G_ad>s6OiFHfzccm^2LRpA>+*?h892SI1#^a$C07Fajy"
    b"y_&NnoyO;2lSQmi$dAb~H%gn5mDf^%E$M-nwj1&sxt=zV$-VaL(XJrNVJRkKgIAT`pf>x~}7{LL6)3s(+$E+ReX9lUq`{Hz!>#*td"
    b"ST(Bo{SMB8fKR`X&OQ4)mzfHf>^eMO7VS4zHF#D1~*2Vnq@G}lQE{_Vo9xkazji%i#<fSk^$2&*sCUtWO4$Qwhc{DIzYSw^#%_Eu2"
    b"a(_8dvy$f9iy~!6t1eEZO^Od|YD&f36ue#}UNdL6r^~Q<H(<VomeK|xz8yTsLu+<CPL~_bPyXrCR0NHIAxOu;-4raqUgMQ)7-Pk;M"
    b"6_T=zmuJMe*Cqu&D-S0{C_Ku^H^_e&9>`V}9yU;3ml$Y2f}tcx_mGJ~2`e-D213j#Z_{~j#3k|WffLIBJvMh}-71=zBfLn8nM<A-c"
    b"zfeRhkn6qwf>&N5QzK(tdpBB3!owesMqj%(Q{ccr9>HTph0v^l<E7*FPEzfhaWSTQvObcSuo0;KNrR*{>k>gzrVZg@*TJgp@I*5r4"
    b"BwxlbHO>y2+C*4dS?X`wGW}NmGStWVrm}8Z>D}Ya!IVmca*l*xrMnSf66umGIb>-S7b^x4x+6${Xp;;u^Ja6)cr*9S59pv}_EaC{8"
    b"|Rg`KmK$;XyfZS$@Mk$5)BnRxFgkE>X8!-Tv^!iVwxh{=%jq!>v10>~_&Pcw3qDT>|zC30IXYFM(~pr@W1$n9-r2N7@slb+00fVZS"
    b"hh{={#Y!?#2<S0;;2ZKSb0o1cYVmIV({{L-$ch~F&MxWW%_uxL4;W@rbFg{I}ZO8tadaV%O4*BkH{!=X8z`2MMb1k;B`#R`}5CFg}"
    b")v%(`(+LG3qLv#ucwN8g3|jeklFNmJPFe7J@asq{?O~2<E+FBxv=e+NiwNToSaWfzeB{}JlG8o<evj?M5tllP2kou&jroz4NDCb5o"
    b"0JFV!>va+cEDQ4)p;Poi8qw8{|VXjwy+fUC90$w)u_3sxPLm$dJ#=fU)xjXw}$%9wjnw{x^;`@263UBl&Eio{ksOWU>3ypQ0(z=tw"
    b"th%Vn5&%+%sxSTU5&Ct3&-Z-ZZqZwvO{2o(46S%~)MxVNlsOmo<s9KPAhMg~?`_yx=t9=?zOO=TOHlL<qF*VqFMhWbB~aX{Feg`()"
    b"VE;&_gWyS8fJa8122e%E>`&~(t=aQguQSU5GRuwPyjUfzm3sjz9w4Slg6!BAn}_5M(v`5(#nOQLN%Zm-9j@Valt2MoXY1YjI82#qT"
    b"A=2vaUcYHd^$T@T*KcLu?ixTtT&sRH3Wn*VsZDUh$$@YbI8%SKzwLqd}O}%Bc{uwE(^1Y>bNA~JsEPFkDcp!d#?#u3{o`<m*C5)Ty"
    b"a8xIF{p~8R4rwn&4klC|A_k&>{i&gyp0jae>@jg*3_ddmr7uJGt#C6klHeI|Lx<tx5CuX{tJn2%HR3{<Uzx`%eeOR5Wr4IO6Ono!A"
    b"3-z~IGzO#c8X@sDA(Q-;J)jRGARGS_`mR0lQQT&0DO#e`dno{Kcqi=x=NG2VypHWfr{E})PESaV{^Q9(h1jOC~7|+^U6>PSS2<Fub"
    b"o5qDT{br;c(O@D}qj?i^&y_YdgAUc(K!+jypWLYRTDBdCZyXSpqD{_|LaR5vO0ULWPH7%X&5qztu~bP^|sc9c~ugOgW1<bx7<H`|a"
    b"65ZHRH|^_mr4a63+`@fiGxFmea4&I&iVR}|%QRkk)g7R9<ZY!K{$IPJtfK|?s!4RD_hdOYhp7%n)VkfjK}NH*T|tWG2IO@*bP$-Qw"
    b"cGO&$y%lLGOm_Y@sF?-_12=^SL>kjtaCeUx#;WAj8ws~31QgnAgjdS5|gl;{9$Vk^`#BAdx!T2l@W!(iTK!mjfV|upVsD)(8n#i#q"
    b"O8+xcyD{RhL!vkQGBPm<ZEkR|D-v;BW+qE)=q@@sXzg{WCvtwrzhZc_8vIc*tP=d3Y!+IDx+>}|dx^vkXz0Ku$?!u+$NJ5vVR8%QR"
    b"ywW_Jm-R)j<sNgXqQ<^P&#g5kiWtd(@;LyJh^@TMx%1_;Fo$IsRn3rSN%W0CUbBOy(`D`tAu{kodq=bHvW;7<l_zEVP8@56e*!Ut3"
    b"fLuv<Mq$l1AMje7?l;xd0p(KRYv5{ajWWV-X$YEZzUjMSX*#4{hs9+?vJm;<%}eEAhS<f9x3pT#yxlqUfG!sfB&hBRpN-p0D8HSxK"
    b"hCv)lbo#ye}Q%8UTcDEoXjZ6&s4gw*`tkwdzIXIALj=j_j9*%UE#i+foCLKPEF50UOWa2dbL0dn25#67U62rPdg6~)MU=Sj<%8d!r"
    b"j<G{|X__+Eo8(kaXWrJF_*SNVTUY8KFUk8aOmZ5`Vncl@H$Qzm6U50A3Ob7#yuj243k@x5xu;f=O_0Mf6`5%nDW{vAEYWQ29TaAVd"
    b"5|bGtN_t*H{S4yO!b922S?^dZB)XeB*&=#RY;_H&n(W1ORXONQc<;H>9*C1yBQ@;~K?ujezG(*UTzqc0#)veqQXdkSWlWQTgJAinA"
    b")TRQ(DaH<iEIy7Ec`~&<<a}6F9$|yw$8ie$4;M8{sEP}i#0^WsjJ*-=ED&R?a-le$&0)crroc3k^7t7F5lR7XOg~Ii{lfNaKv`Dg#"
    b"(Ykjr;GuUgJ`cANrt5B=d<x<Kyu<S7Sh4;){3@|M)0vwI^sTl61L)Zn{XZ*~*NC8&$b_Ek9TfG}7&Y8xv%)B1n|4WOx@8sERgU({u"
    b"~D&YokKWe6k$ry*WikVo@6_q!!z)Q@WmDOWA$vxJ`?*;{M9#5}#{QJk@gQWo5x?ed!4e{#_snhAw$G91GXDqJglI=A|LLixZboayL"
    b"6LSs0i;oA|(0kj+t$Z>6pBR~_F8l&~sX&P%9phuLP$~<DV@m9f5{onlJ7+R2$`+31LKK|#4f<@Gl)*3_7_o?;<O~qShNH76QMJTQ?"
    b"Wba0W1U+3AKQ)Jm==<%zz?W`8<AJwxB#X6S*5CH0Urc?|B;d2mQD8@5z|7Oda0JAAvRO0d(KM29gr{&IhJ5vUfwn0$QK2+Vc^o2SM"
    b"y2^b-~cKiL>up*1S=U=k&thBzG=I;hAN~DA@CGEn_m+&iRmv^;Ph#OsgOZU%KPl6h3MjJcuKVqp6>pDvZ@*ilzmE9&4B}YDE77DPL"
    b"-oFzsqFwC0^;#)7f&5X{Z0pj@dsCT8!HbRB5UgcNvZNpw-OD-OEIo|3(r|{3v9dm5vjeP^&9Eu1ezPK1c8KN6LPq`!2Q9Q1NlBsQV"
    b"_cYU3rloe>#AAJ7RDOZogqjJ`!|x)Ut~mWseu04j{@-C0AC_1feOSb2q5+HQKXoYDPij)+&^WXh}{RpL1#oD_#YHA@tCxukX>@Y3K"
    b"(rUEjRH@~4}UEav~VNsM|lmFW`(W*OXxd2WQ@OZ$O<2;}k!8mU_GMFgdBLif$f@w^jm+L}BR`mG6p5{V`4dat0+NU#A*$ZzMcoX0J"
    b"p^h6e&}KN(QLbK;9Av1}yYv_&jCe4znrB}YN$ehg+^cm&k~$n%{(27o(Wq_TPagUEeWuE>37jQXBySLfl8@=Bas#ImdhuL$hjXB<$"
    b"8iSb;tJ)l+xbL)P4fq5L{n)k72A6LF|pLG2lX9dX(|{5-~NWTQ;4G>ll;7L5=AnqN{;ZvsaN&3lDS;Z$Q3rh=}NgwrZ(+{w=nzC_o"
    b"SRNqWsfQq^p^_zgEi|Rnj_foJj)Jt9gKm-P)BM)DUyt1r0M(MMGBU_oxcdzm~6AI8J(2o^F+TVwu9FjM3;ty08k~s?JmrA4niCMk5"
    b"`1V^BNnZmul*!Y_ss(5DltDE3{R-h4M>5WR)fM0(K421K_N3j;PLzsj25y^nyeGFM4L3Rz-4t4TuE;{Zv`?T$;O;??QN5b_@a>6E-"
    b"`!Urn)X#+e@ea1cAQ1kZLTkry$;0CDJa<%cStZ10ea025rlC$!}TAu+oQGhM>ZQe2$s>Sm_Zg8B{bUvRTPMTG1=w_ls{bs<@tZQA2"
    b"EiIS)LX9#OKQx{)7buJ3*_&7aL@lWrvG^HolhT>^90Y7FS?oxCF!+Z}zHJzB9PI1T1;tI<l-@Ar9MMTz2&jN#T_U{;IYH$!%Bs8y{"
    b"@=BF*;0MREjtJo3goMmXND}q9f#nO965Ns-?}k=V%cb6-Z<QIIY;?j&ejn`F7l|}N^5D}?ThVh(${4)x$wveTrg*bBv}MVfbnX++_"
    b"n-yCox!8@y+a!QxhLxUv&Xv6BBju{64W_G5xHKcgg+Ebw+V6O<Uk0gIuwD#^PLrVGx<T(sg}sd878n@!g?1w{?Vb<Kdp33{^oL#VT"
    b"jB@<zeROmC1s(j1qr^xr9|qIN2naOik!iwI3(lqCnk)IxIqNViWs!+3fGmwlG-ztAQTwt?8vx6^*A%Fxwfz=?tdc3b^NgAfm_NZK&"
    b"6cU7f4*f}>NbLRf{OI-16#6U$?=F!#=XBE&(OK+RM<Ytf_{XINsosGw4A!dJ7*_fd*!<$iMCz;kh9jnd!Rj^C9Ce<xZ@=tm5uv5$|"
    b"i;<3_e8a%`UZT+Fx#P3D?N7&30IV}$R#&cYhd0(zIrPj)Sim(hqpn-K5L1Nj|J5b%i$Uh8pfKyg%94tc8#Hg|eHRHX^;^``JrlR{m"
    b"Xo#!Iq^w^-4W-X>&$Nb3aXi8=qA_8XEpTC4F!9OT7|^&Oieaj{$XTm-c|V$N;NVu2GBBg?M_BEN|(KpQBt(u&ws-{RuRIu{j$F%GA"
    b")N<9+0C}Hvfs)qjh0*ZM$n?F}tSpm~x8>L;FFEFha{T){0yqVtYi`3bBQ6D11^B+Jq9k!--R)-r3A6z1nu(j3fIR!h;1Y&4l*So35"
    b"0~vzA*r-GoB%piT0_5%#&(!}xnVI7%5IuEWMTDe_`CCVmGPP09rou~?**%4<Yi#BK(VRxu1r-N^!o+@h1KVNtr~-9m&4zF$&Z+IMw"
    b"|ei^VMSh=D9<3&~{QWq^?DDnt4s}g}**Jt=XCGnx45lMcUf<u|kPPad;dL6v!8vpLY@vD584@h=sVII)vbk(QXEnFr@mW~9J<i<lX"
    b"3g1xDhlzt!Lj}Gh(trKfqdH4(qVHUI^pY6e<h>8Hys7BBM;At#yoOxd6RPE^=XH|Lg(*PI{F>D-9j6XCC*AE0fm^#*X=Zs5yN5BYO"
    b"m<2I54XATQE8d`W{L$`NXvl-qr-D~S#OHUS%_8cTB_r+p~oe~7X7H&`bkbWI_yIljwu%!@$dP^5TGRDwFj?|t_+d#=oZ*X)hHMaxv"
    b"a(_yXJp5HPLtGcM%>8ZXhcHwqK5y+srnZ*A|_|fc9X;>Po+Ckm`+7U9j?zqT(nD7&Ea;I6&a_t^F*BoqKD#b7LFiiWiOV#5{goNRx"
    b"0yHDA^^LR=crqq89+ldxNg_=^%QQ5~kt%rM|c@cB|Z!Q17I{c=ICj#C>ZSzFCK32<Y`>guBtS_taEmsJYM_<Tg8DI@yFs5&^=yg2{"
    b"gL6dOWqgirXu~NEkaFTtznVz!D$Oqty*n8uEO?>6Ny?77a^<<sFsSYC4IOIt<rv*KjcdB&?&d&>OM1UyJB>!Nf@Qsx7$7!{=drUhK"
    b"R}B-zQ+&8TR+azYdZ9($l;$EtMaNQ59~?rmUNuP;b??RnNLfN34m<AJvb{Dy7)O6l1MR<^S5Bq_+|@Gz7I7_ScX_<DkWRE?m^bd+n"
    b"l%g5k&(6GZa1V&wU;5x2?dX6@>ZxK2}23ZUbYb#jl70~IJ86pPAwx-JU60B7snUMggIZeNxu-wZn8l5F9C&I8->h<?Mp+ZYODoyJ~"
    b"2##wS|Ns_-U2Nt??S}FggaXWey0t@evp=pH%m4N+#u(UqKJ}nG?HyC`()T-=Yj7kHYXH$jA~oH+W$ze!eT9E!v*IB`xTk8P_k+3;Y"
    b"l^h4<OU#AKA0ZP9+9CU7rgMnZCuH;F@lXe1A$b(f1wKSLOL;=(?9Jcsjqy$;x`pU`c2qX4_v_}a6(D(0puD1FAcaTN(~nf5{gBa^u"
    b"u<R&K2T@#i!;5bh+A~JMbU5!J0p%!bRTH_DdVTO^oUli7*U(U@5c+sj8GJHK^=)&r1^#BFBbQ_xc9@P+0;S_O;u=M}sEdxZvdkVy&"
    b"qrfSfjr7i6Q2iDL8K@I%wWpG{LOU$F5SM&Z43AI`)g7^_Ogun2XB*}Pb6T^^T*XCJZiaH7|4KHbi~Nwo9~ZbSWKw($%w&FN;AM_el"
    b"{!g^m6#*4&Pz2+fhgRFvdt9t^C!vi(=hY+<v3fAF0*Z{#|e4A_oqkhur%-Te~+JE=^xjg^Po<Kb&*`s5R%>Zo+FoAZEm*;eg#P_sa"
    b"=u&R>pbRUin&y6FU^1VjxL-jqGHld6{mc3)n~}Y7?cCr2b<blJBZCyh|wYR2#1hptMnh_#p^j)E1Ufu(1wgQwCDp2x9XrhyMXjs8Q"
    b"`fA|RMIGN#U?3#Hnj!hUzBWligt9w<DY-GsbMJQNOfg|c4H14Uf8^l14gS#f<vlMb)5<&a*%t=jwF?r5}-x9KiFp|#ogT{xtmCW58"
    b"dp*4G+B1KFHpGRLpVth-viwx9V`S&OA@OU@3KGkrRU=7Pbb?C$nOosZD+Riu?X=g8FM-~QQ6vRj0#!O@51s=PcC&N~yQ&qeqIjnq;"
    b"Cv-Aar5lVXeFy_&6ZDsEaHQ9p!4ib!dx(w?1|G4WEkr$KYFZEh>u{y$*i4oGCYUg2EP2ECr{YU?y?BYZnG>u=pR?i!ju-EZaDwMY$"
    b"z)6to<Qls_#Gc=GvbG5lsdSW1iPK4puFW|v|(KAP(2SQ1wBQU9L6Mzdvo$be(X%`JtyNja5MP!rPldE1=%e|*nyV^5^8d4pz(4msF"
    b"v|q!f=oaE!)C}CM!F(t4m}_81|Kdt(hK6!S{KqT<%HICo6Afq2-GP@bJm>Wk5L1QLe=gG13i#-CWSzj|NvQK6-%f{AibUC%FQPJHl"
    b"C)c>lq<)`n>*!;Cdv=9$~W0WyJ=Qi`58@yB?C3Xoriu@IqsZRfdKE~hBv;XKT87vKkBOEW#a^R9cGxJI~yRn)l;NBI~Rk%SsnFHGM"
    b"<J(QVUUEeZm0i$YprXcu8x*0WHIYAb4*{A`Vf`t28&UbsLA{v1|Z{^loy9f>?tsWCO{6jt7V<BCKR9SX3LsL5h|Ev1zbVy(9FrR0T"
    b"I>ye;!{r?fS{6i`hK)O=;w-yBru>le5Ks+JlW6-hEK4ONjVWtg!O=k9(d|FWxxanqeCS;WRlFPxXO+JQ!>lDRz*A{LkO~C9cRra<F"
    b"ir`GTw=>2KAF^{3%!lB5)r4nMJvN40g-sy>X5J0$S+)6m{mAy@Pu>Z%fpRqV#%;bgv8>I&g;&h{lF}B?gRd~Cx~#BbmP-Sx-d6=x="
    b"*w}3X~~;nn-OQ>Nx*sX-l%SMoVH!$eaBK1B>|ks}Jc6Spk*&5XaYS*y&BrX_^D-Cxvx90{VyiS1UnI${5zrc$(83YbC50dJ<+dMAV"
    b"C)taLA*#z}O`pkm+~LUu443Tr&M8>{1BSH7Z_f25Nj40Bn2=F=;Apj4c4x7AH=y}ld8hb!}LjWs>nnyfP<f$?7uDU{g4bPz`{^x_5"
    b"19T029OCaMIlcgPNeWwU&#u{#5HrWqUg8a~jm31lA+i!z@SNj}059)t`NpHoOXd)<A+wo;~vEnKIp(tSZb)^unHEdwPunh;?&J;=G"
    b"zUCQW&k9@M@~7Vu8$0#=%ba}lTsCpEFOdx7%S;8LOO#Z9G5VUI+g@hm$%JC3u~QmjV-~t>b)1eZAK_d<fvByyr9JslDAe)|rY{OGO"
    b"AIz-Uap%I5=^B`<1wCi)_`{Yq#=Gj6tYX(5=_6YBehz@TspsayH|{gtSMG$VTqu0sx$Zg7V@tp%r~U+7jyy+<;UihsDTv6ABpmXEr"
    b"yOs`4*SV%&-X)buTf<FC`$dz9tD0u+h!3)b%bd!p>ty*CqRA7T<wsIzxoWZdOduW$D2R-6YZ}faRBYiHJb*9YmfmMdt5Let)Xivmy"
    b"_HFRdb*`taZZqSKPZXk`vI>-?z}&>Zhu2D2bJz;Uo6sy%S`=ZQFn8NG<AN+4GqfHD1R0GY<)Z-r*P8t_mTv5&-X8A4@IcFDDxzJfM"
    b"NdRyyp<Phkxw4a<pr_N&zUBY4FV^Q0*q^^;PFXyi`9ummG0FSxqyZ}d%TE7eG*=l#MHFw4b9{?#r-lI-p`~qD3bw0Vkx(ca*x;!q%"
    b"QsDMum<1JdIsZO|{@XvcG06=Uke*J7(c&n+soiOdD1=2IV!Yqc4VbTzzwa05R1DXf^5eRAkYffk|9--ue{etQ0EU(>{8Sl@MMW+()"
    b"s9?YnLdEoe=fX<Rh*eHkicmy<z&HNHRY!T^3s7;_B0*)_N<*l+#G<OKKpvmBT1j{qPOJO%7kK}?o7Sk#sT<wg|oMoGo45uQb0`l_K"
    b"&5}T|fuHsJ&&tG)_Y?9xqY&qE0{jr%FR?>t#-dDga2b?y!Z>^V8U+55RLWpVn4{MQb~^THUH4<~h?o5oMQ}Awun%P;PKVPxC5GZPC"
    b"4azM{^zIZ|jyy2g|>zxNv<?w^y7X!TdfBonM$@iNwvp9X;=L7Vd_SR4(gAj$UVn<@q6I<+^~IgYE>7ARVz7FUg+5gOsxkbUp3*kma"
    b"!Uz);iji#&()^f(&2mgMvG>lAE@qR(N`20<`GuJ;IXC|aV<{8u?WFX%czuc(U*vSk1{fZx`nq3J)ew>M9ojn#b_OmN!6l7mH^(K9#"
    b"fZtlIq1{1#Ja=IW=V+$U%VNV6YaJ?q%K2doinCw#DC!5YyvTofZ7=U-E&8vpjL`WDtR5FND>CFZo&6ZpcUTwzS75-Kyhlep&eaFCY"
    b"echWeFWNbkY*r@{o^{01O2XM$3@Mi*cuSfX`(|g60_3cAhAGf>xd*M8;=9q1gIn##KVb@(WV4CM~<uKL(@?xla*qj44)XaBiJs^#2"
    b")p>r!^l<aSo`q<hKi6Q*b~YYa3}~Dy%bssDJGPhIx=F_IIl6xbGmIoz2AO{D>-5p1^mLwz2kWR#367!5{RmtySQH?BMSag#cYnN)V"
    b"Ze^O?YkuSpO5awF&|V*~=MoQT$ycbU+YLw_jcDy$n8fo?vrK*}>&7ihl&FG$Td8Y-#`jAlx-3i89`U;``x#c>YF0J7PM(nJ1SzVb6"
    b"Ul@pa_Hy{&>0~76=VhZpL=`#3$-Xi&nbP!6ZIB+=v)}`qxcAVx(p&(CL{unNRkW|jz%V~Kd!Sa)*?(@S88KlWpf=30MeFT-vYKD&2"
    b"0wEM7?Z+mNZJjk7{NDRog#tUN7<dZP;uj_zOm}_oEMtuC*;_-R<{H;0c?lW^+VO2H%fe_&%DcKH+Q%tUB!6H>4%U;^`Vp})gWze#$"
    b"mF^lyd^*CHq~xT{*{}H&i7YBaLKCpg0JkgKxuy87P#I*dLJ#08l^A^QFQ*_vCw(uOAG%crv-?~I|DoJ<e3@ZBx!!43&|JipXugx_b"
    b"|VQ&B9Rq9n6LWk|CHl7^HqgR%ZfTE#dFix#8zOy1A`UGR<%3@t@znjG_K&OD!>5jHyIjvfMa*V0EpBlXYf3f5x?l6FK4LG7qX)0Vt"
    b"KccCv+185=R&uD|AH!p`jC!-0Lf({$6;gy4oG{Bjq(X}(W^DU$vUcUT5)9nv@Jz7~BMm$QBTycp{mF8Z(txS@B++?i5FG++gRIMA%"
    b"U+n$#|c==wUXWX~SUQ<ii$6WJ_56Qs`q+4wNS<9!AZL0;$4hy)`B3(ewYClq~1#|$uMsI`g$u;T+nd4->5uDILV8xJ>P3epCA-+yJ"
    b"+>!EsSpI6D1$9*vy^9iW{H>*Y{Vm`j_s>Z;(rFuKlv`X3#cQ5Edv@fM`l}t$YuK_?qUSo29+HYL<?9CgL#zgq_O1Ml+Hejo*ic}nJ"
    b"?q8$Sat?chu8R433$@OPd*#>+$Wq)?`1j^)UICi=SmUpTsPS{Nz}G@&XkcD^RxH&ev^y;IYiswE=GL4g&7sp3m~dq?lh?12M5b<!}"
    b"U;+FE^aOnqy1q%53zWEk5#=_g0!|@V!fvbU0N5JscN_yG>pRN5UA`(K9C^dQ$aL<=dfY8GslQI}g^a=YJ$xs`DB~k!dtrp-T2I4;$"
    b"R_eHEL-LbM;gf{2i5w}LB46skUBnX==M^uQFH9l~j+2;TG`G-<fURML;r<VkeMEW}xZe~Hte<5jhA&msJp*LjRz3QpGS*AO&woI%U"
    b"dbl3s}rOoE+lc;ra&Eu{&5Y2;}Ix595k{jCt#>;v9h$1FDvfKd7VS){tTqausGuql;VyV4)r^unRj(!l0{a|=kR`1kM(ulD@D)z$R"
    b"G1NKn0o<a|*B-5S&oE<68WN#e(;@;My$S@_gH&dg;;%ULr`%}U|JhZ-{1zCH)1806?rnA%aG}!)GRJ+?l#P-cC=v=42SZKKf8u6dS"
    b"ZsK}oQ$G5kH5fb@_nWzSnWc)@&yd)0-C$F9)!^Xw1eUajJSURLBsPo2P?KzS(bkl7@LyyzvK6$&d7yH@o7r0@j?Vmb*?+r(3b@PQ^"
    b"UA7V(Qse>wb7%Xe^iIDAm%%Cf?GT`Bm6aRzSu!Oz|>_=w^je4q9bFV&U!gNWwlw6ePIsTawZhw*PEk=3p_u;NjBaT1<l%8!vjf!%k"
    b"zn?8+!*ai9iH!#$6BV@NzaCAl}$_-Akc1d0w?)HNdJh^Wsb+|2RjCdgLPiVERNP!0o1hW{P|!Z<U}oZjhU-dKv|Das|_DFNnTl6&i"
    b"@Tt%eu8%FV>GlZctTjkXSmLc0Hzacehus%QSnS;WRfxE^1aNuK6D8+0ml9>Y_qyDkk#oBGQR>soF4p~~yhH06_$`P#ODJ-TI!=}?b"
    b"qyJ<`7ug&6;;(~XE{RBC|7ZMBh(C+CNp4GPvBDl%_pt36gRvM)ky(|D*@lk+Odw}wG({c89#7y~&8+AFNQEi*Z6t=Qwg~gqQHw6Te"
    b"C+tvmzGs^K82R*xu7e$nt$^u-^gp>w%o=9o?-@x^&e+t0S2-kL~RP0C;bXdYh?wIj_G3?+^ALJNZMN7acw_*VO9rNo$-@P;S0)Z8a"
    b"fHn`m@jc9-=qe^W!n{q2iE)*rTWe!sQ$`@-0f$_SA+G91cm3Au;A3&msN~!eJ<Eh?3PJ!2vpqVUHYE8=_UANW{*-E-dt|S>c<NQtg"
    b"G%W}rnK%x47|IH6ASWq+EhmBRCoEfUp$%+W8e#!u`MWzS;x_>QT4wGB5u`b*r=Y>yG21Y7{q3$Vvcr85H_HqiVYj7Y`SPF7nxCD4t"
    b"FC&ZY#DT>v8tBVN80lbw4x6c7pJ5ybFk9EsTdBu63`Zx@rAt)H)Nsu@l^Q`j(II+kUK0WKtG*zkgrY|4)ODog}B?KO5o1p&n1l8w^"
    b"Itj{%>znu~p^z0TEI@A}g-~7tO8KW1odFbcQj~4|NInwO01>MpNviR$RN5242$9X3wkZ&nhI?W^(XbfZv@#Lc<5|a*PRzXq{)8H|-"
    b"v$m+dJYt4>i=RZcV(xdxMv8=*FxrW!NLpfAEUR1j&I8$BBno*K|H2F*>eTD7^UZGIY}(N`PMfMhGO#mU004H8cDhgy`esUCoIG`H;"
    b"R=V^ui*>D)8lxzNp^byNM8fAxMfPjlTF7MXTw{guFI!DG4TqOz491mlYX-B8^d2Qo5)u!l4$KSwlt=iBI>@%6bNpf13Mf{%elyb>`"
    b")jpjm_WyYT_ZB#)j|Rw3b*B{9t5CLhft$l6yQW)vv@?%Q8&502ALR1B=#r7E0^wq`Ptwa}J;KnXNstudLz3=oVFyMLeQcG^oC=f(W"
    b"KFySN}2$l!!j9Bs_Vp>#CtYSa&0|+=?^2^AG<5bt)c)@^$<XiRhSma>D_YAvZHsg8QEK>obZb8LR;vET;EF~i{d~EPM<Gk56NqpIq"
    b"*^OebcYKCyi?nkqwU5c}U9|TLM3+%@XLhB=$U7SJAav0z-W5EVE<%KpAqIaL6S_o4#<GmoUZ@j^K^A$MXBLS*jD{f>J1L%OU|H^~T"
    b"0gp*>!1PrPY~}qaz9e80C7US<QtMd&dVHx*&jN*rF~v=*LaL-5fAo?mpFSkcSn^2fg^nIoVH0xa0P+`R;;iOLi$DSOM6?@MO+Z@Gv"
    b"5;<do)G=qPv$hW^<wIvF$ijFvWPJJdZ#M>M{~dXRTg%|I~Gr5)IbWS-jKvQec3poEf#>X*;Y%?b<>a@=Wsh`hi8yjA?S%GSdf#Z|*"
    b"i*%8ycSuf?XFc~7rqow9)I4k(w*H7R=qV<e9-s5#f*{wJJ0vS#o!m;Q0(l4<Q73W!%~)RtR;NW?5GH+XY%kgYrfOK1iiqowHuLLrw"
    b"Hzz;^KqmN#^PyV0xBUq4)liQZV;Ef$%yoJ^<K&}=U&ryY|$@}{QfF<d$2K`RCrSE@&HW-*NGz-8`p{8IwPPXs-=6(@$=4Sv`pM?h`"
    b"qHt}G#D8fnX})o&=D|2Q*I-f7FX2f8G;PL$7$)a>j(ia<Od>OCOT*h)Wb<9(dG7Vjjxg5hj}HuO`109kO<*>flG>)P2Q!ZS?lvtq6"
    b"%<>@Y1=8m<n)@Og@!-C9E1FNIER8}Hl<>ZZ=$_8mlASY=ZwHy>Bo+sfPcKcb(*iht<#*TOy?-||K_I-c}eq$N-XRQZ-l`XeYO{iBk"
    b"GER)D<DGfU@N1WS5#yDzJ?kBrv`#XBo3=CK)VU8uDX-Vk|G;t6IpRF>m(8h-G<^%7F~h1?KZ1+ObH9T@VS|ZmT=|5l|z-Iefyf6^$"
    b"V|7@4)H!O1+-qN}DMbA(SoerQRa(bX5~%)GKRjnIj-j{_+ACYI+)y#U>rzP=<Nu0O$R`L`zTZ4slp_cN}P8^-JdA0oj^>pT6rnFTG"
    b"Mhz`CrKkSHV?VJSlV)l}7?&UdHMfYt#8x*fTD@hA)v@~XJnEkqaqdhFrBOeI-AP-05ODNWm1;K&K7jYC%hqyfW^NV2BjRrywW~{{>"
    b"`bD|vfM92652f1HAz-VVLSAUE_TholeYX^;x?$~|)$p(!7#5g6pESSR$6sI#;jYQWuM7dTfBp~*Myn&TW*dQJ37E}QHkOGD#E`9gP"
    b"h>bUO#_*-mgERSrw<Yq4eC)Ww0Di}B+tHuPoYZ)M=Y^ffnhm_z`uc5Pq}+LW9%i671w+=i*Sc4cYiL7ic*>{HO_jng?cNOTQaB=!="
    b"g;LwyKt?5Tli;Xj!VO6%Jv;bC(C~+ZeoaPfYQc!}XYxiEJo4j(o`j(f8N@)Zg_n?{{eRS_CGb;Tq2;`>)Usi3va>7o?Pr!SkRk#Ko"
    b"k%sBdRUf2#|<Qu>)jr=Zs#LY!iC<|IKl`b&)vA6PN>Ohps;K}_6*3Q|B6tTp2tvwxIX8G2Ft>0j2X`f-6p-OMi5{}jp3IkT9s*R{J"
    b"NHUxTuk{(y-EmBP3pDIu3>J}GQjX#&Y%U2mq0nt5U;T6iHQAKP!bo1(7=hG?eEjr){)GAJE8R$NYF#+m}?b9#-Me*#B0uSls=%&pO"
    b"FdPIveQS@Tqn9yZw0wuABJN7t8HB3=@SiLOVfT8}g?lL9S<2{4Tk4UX^h?{suI9uqy_JdHkaj_+9IBA4M7pHg^cXo~`J*-+;oIObp"
    b"`A^F`(4SuC{Fy)auCu|A^DK?&zSX$lU;}#t%qZA6VajtGjC0E2P*!<IReZ76jWqR{^n^xacxVV@I!Q5y{F()>`4<6NOWgt8?1DBgr"
    b"}LPZ;Y%Hz_gV`Vo0$7Z<mYmY0!68>De^*GV^#%N{@KNn&V&!TS<DsgkZ9znaTrZ&K?L_>AC76Z%c9DobV{Q6|@dHal)Ovgy|ZS;1R"
    b"p-h}B1I>YyQ>(Vqlyq;Kel`1~FV-i#c=6o<S@jG2gMlpe_a$O4;z0rZRYk~zgbVHj6@bRC0#FG|5W4(VnnOoy)>2)AdAcssv>W<c2"
    b"Jpp9ifLLI<i2*q#_Ao42IV(#KGT&S4L+8tEjpycjh*gR8bLM)aW067hoj)~7ts@{ePphgN!_e|<Pwd7x4kp<atB3ZJ;ye)AzBEeUe"
    b">N0pS;t=c|eZ`j}hr6W=j&UwTC2QUDuNvxIUr2NM{I&Juek{#1UCj}u4863A;wfFG8L30td0u&@q9adp0M}v6epROz#7DDCJj03lc"
    b"_510I^Rq<A2$mS=U|-vCrSkga&J9{QFlGJxg`Q5zJBP%MXy4_c-fE|QfRK~OxL+gD?Gvui#Cuge136Cp4W|O@!Ir^#nZV3F$|!VWE"
    b"*A2$L3f53;NN`Z;N+paWzS%Xf^2Xx70JaFQT;a_toNfJNU2ZR+llh)*7hQLc{o@gG6`3Y~VCz1cGyU<qToU_TOzXI}$Y&tMU?qD?!"
    b"KqOLsPC{Yy(fotjcQaR=G4HCiJsC?=AtGWCrR`O`-SH!d5Lae7_xPFz-fiGSBn&AYh59(vRSTYZjViwArn%I&=O8<zsBW;JB-v5Kh"
    b")H#YsxLr0oYNJ~CH?10d;!Ypds!m*$5k7s&KyWA&|aou+o^%*cv!nUG|jyYpSwSE)Bg&RA|5Id<A>(J&UtN;3S0qLZm%CscBAKz6~"
    b"KE%iRCGAO5KjR-b<)v|3tYJ|5jG;@}s(3Z>L>T0x@Afs&=U$M%G!xhAhW}mrL~M*I<G=nn!V=E_9u>AtY%k<G*cnBgH}@w;B*HelP"
    b"<%_kb^4_Uq5iGkIHg7iZbhTSusD(41f|B21uH_@BOJ9mE=U%2o@GXI&P20UM%xAi7<C@{ou4Kw9iQfPaA%ZHJ#r%WJM)}!_&C78Bl"
    b"q*Di_?~`V2@8veoDEt@d7&zH=EE!sV&b`A#CzlMP-*)=RHck$5>idtPt#O!)A|iNxG~(XeHk@<~njXd_hznhqwN|tV<ZJ^_4fM{%7"
    b"z)0A!*T#t5ApQlcbRrBN+SwQT!mY$^iz*efM~`_28B#L_Y>XuSpo&WUt?!xHVLH`F6<ofx_8*>DreR>nklY%b5l<E=>gJ*)Q2$<EW"
    b"<dls$5t~FIfdxtKiAd>(273Gc4YByF?U9|jg5}dHT>QjV=dcB^O;#V;&-X~Ea45TAx;6o_ZRNj)!B`3%!czieM#L9KCTkUv$x6)_e"
    b"Ad|1VK1o{qXabXa<q_`UXDYT?t@8=9=z-b~;J69oON{<(*T?$%znk;Lc;Uq9y2GD37#S{ELC7${6Kc>LVFWJh3FJhJZjLaP^4CXY%"
    b"zS<>nDaTN?9{umRiUV!u=3f@R=!7p=J7tCM@$uMN5s<raLm(G?{l?HQh6L1H41UcTy>k9h<%GuH<pT*n+DHYiP31ig;t)~3G0Hbqu"
    b"vRAD#aXC)Ke2h(;|R;%^DL|zO(qgy|*3|-EMt->qB3?O*>P?zp7w-EIX3pEvIO55ec`Gu3O#qj8kDsHl&4Ko%=Y_vI*t$8^z20j;S"
    b"}6)Wlu_*NZY;17OMlyID<9|FcUdscOCI#3p=RtQq5v%gfQaFl+MWh;^o<)5Pn5KUB0!i;cf`m4P;`ZZN?h55p^P+~0;`e)<giPi=u"
    b"{IVEFP)3l$ai=UTIQq2R=iUU7*ndJaeYOF`-oKqUJXgh+V`37|VT7U4D`dfwmw|2CULZxF9n&74jCM0k`)oFoukzQ1#jS`Vfwi^&@"
    b">W^?CP*1DAW^`_y#2OzsLf|(}CDQ&g>pz{lI7ridj+|6|f5<qj1;4#NE9ai;+TL$Q6ctaWnIaFIC8WhoSh<;@HOuSI2I=xgnh}Ka7"
    b"nl$#_4(*i)Ud$}7RA7z((4OH@g0uTqvWCYn0>i@Kf<Mr{98$yDugcUU-3gx9^!%7#r)UWGXj9Tl4Op`WW-x7&~jgUBoU<n_dNac`U"
    b"-X;l7k*Tx#2b690YHSWc8M$0^ND#&5hTU=(^P@ncRcf#pFx|QnH(4<n6>_Jk4G%&v*=LE>QCep~HT5;K5St1hYQY(TFYM?sp8kGPV"
    b"`asogxZTLwuj&*<LcLfA9|Nwjwy`U;Hr)#%4&hsfT8`AaqAM@iJVJ9bAbVTB^L?t3v*gD9)kIoZ3yPJeS1ww7U|VQq;i#Bqk*%TA("
    b"28mj(Q``6x!H}c5s&DL{HuTlAFrwL_=-GB!cW|BXFlwAM=HjBXlGNwJV4#voAuec8P<@cs8ls7OX9<FB+o67V!mqY;jD+h+9)1cU$"
    b"Efo8pHP264mv9V+!}bV`QF|#9w|Ldaa!pZ;LA*jnK@Z7&$S9Q`M=CLXRePq%EIt3Kv-(XeHW%qI4df)iC6XkWyaxKK(!PTumkK-c&"
    b"KYQAWbQ#})V_;h3YYIq*}8*SG5B%nn6-7DnIP&35m+0xFXml}j)}$Ncw9E5(#YHESI_lN^)^aU&j5Sl8tJ!+i5yXe*(L~cf0V4ZZf"
    b"NvqZltd<>!&s+-7t#=4me2y%|=P$^m6Ejy%5HHX_zC0{QYlQZCKcK9+H&vMw6^GAC;;q^Bt&K$wK#ztOO3XukE1C!6f_tFe&-tNEW"
    b"87V-kMc^bh0TE3k<7LPEmbeutfWsF~D&-22O9t+&W9V30I_Dd}Ra#+6PV%pQH@rOZmoqbt9HV~Yp1|ER-Lf6X_uG)4DXqxX=9P+Lq"
    b"`af7xD5sIgD%n4VJHqjGT)OCbcdLNx^$6M8JuU&Lr%Ehu;Jnc_ncf?XW{?gV07Zo%%KfE&nMs9l7jZ;uJwiisyV|vg9CSvXaE6bEQ"
    b"xQ9-M0&SEt-E_iJtJ^HOgJIFFzgoKJ&f6pv@BRJ*=L5wB{CRG_8}P|Dz_#cMpXyxRXN{1exf<rcvO?oziz!&a8@xbsCGH8x_^K+~$"
    b"pl8x5PUv?xvn6F+Kr)^Wq*}W<cG{-b|oT(=W08?%NNZlU!Wcsz`O_g++SJox%(67BXkTQ)&+qkNjz9k1T$8?dP{8lHaWrOKM$+b&!"
    b"$5a@exbNf+uFMh0#hwVvc(oRe?6xnE(dxDF-r5bYI*sd0$(C%i-A2wx3F(a9kaAT-O;^UF6r{F*XAwH0qXW@@Ro*pDlS3L7BFO54R"
    b"LhlBxdyqHAs2N7tM#)3f|wzU2_%wrj$03n_dqoR&b9TkuWN*wc4_y(x-5Iz7%b1}2d6W5>7>jCx~75Pk|$lKuVv??|n^6vHWG$-U8"
    b"-2U3R&F<9q}CH0YDOOuy6w?qmL^f)XP#C@(lQF;ydi`mKYhHG|PmYR5~0QH2$6bU?Z_Fi3hYT{&fXYKN?-VCKU8FR0MEMWSJqSfL@"
    b"=&T?POzkE;-4iARi9E26e*-*ux7RC8W*bwVAQqLF&}*qc`m8zdwi$XA8~IYQ=%-nNrIH24!k(d>0p*3JPmN>GT+-RHuKHLS&lb?kv"
    b"Ln@u*a8Xp56J^%u5Fx?&~G7qo#e><pFnf!6y;QEVmY@lFeC9%(C4D0tu0dbPz%#4UIxV~`^qY6ZVorA#dpKt-YXR~s(ql@88@Lm{J"
    b"6iEBsuBgK$@m!5v-Q?A%z5036m$BOzv$<Au_3z<_c6KhASHf?z)u78L0(Dw^GZ!Xo*cjbW7z_85JGpy%?0W>qqD)1L;lSj<kojMui"
    b"MtD+Do?$iSS|ZE?I_8fPCWAZ>P-C;trPq45OQktU~dH#t)y=_o3WdB--YDKM2$-7>ioPDC+5T3^w+aTtuM)G#k3a1TL3zyX-tuUZz"
    b"N13k~|w2KDVb`ul|o)Qqh4o+a67mu$F*uS+XJy!{_#k*0kq%r?QRBM&@aUs0?_p)+TVP30y`6GY(p=oq6&;2Sd&FazT+{uifOsw#)"
    b"q73%rx?e9>R~W4=wtBrPCrXKD25nKIwZC+P9rId~5IO65qC5O-A6fB3=sWn^DbYublg-?XD|jynD>>jBp%PcSNxuq1aa=(1gK8p6`"
    b"9Ymzr;WK^#IXLwl2yoFUaIawSH-{qgQIho9HGIbJ}t|(MSEsGakX|?yDpdLpQ-1}Y`)=AmkVz^8hmdCS0Nf^dO8@#!nGWSS>FhFb8"
    b"&=5$4YSKQBs_MwjGA*H#K80r5tQ?L{CAOuo2!-oEdfNNJr=8rcV~kI+wvy2gfo?18&}N2@{RVrw6~QW}Cjahg_NzFt?m^vVb#DLEC"
    b"&OR7(^-Hwe$a7Am(+R;Hr$c?ZU3au}bZO@~>xL3&bhZ`ct>it4$!l1}kZZ{z}i#Rxt$ut>ORRBY6Ngpb4jg47sY!7~4`i6@G!@5-)"
    b"4V1@x5O__}f5z0zAX-82mYqFdwbr-3>^0CqZis%%Ur7|*+JveS+Z!97wGa)9PnsgQ&S-BmOq8Y}xFm6RGObBE|+KY{&9U`ok1Lf0T"
    b"(sZ*9#)Rr@41!%-zoV&wXO?nh$3X#l$hX65$kH3dh2V#fK=1wM9VjJ$`?yr`vrSj3-|z-y2JfGL)MZ7cF}^$tX;*y2kHf8Pm>*A*e"
    b"n~rXCdjam=Nie=7~g(9S8zjIxX{qari@{Vys}&=))+)LzX;f7k+G)0M7Hs8)vDJImer}CqBJv{sNt!6Z93ktG0<@Bt{+lIS0=zVlI"
    b"|M_fLRUw%vFB`D7Fz~1}zkSnbseV^L&e%4T4LYClrqP0y+XFK*~Hhex(>731xjnKoX|0Y-A?oa(gc1rDI8sd%0JUEpRWA{#u;r8H9"
    b"`EfUF>-Yn#;MCQ{aS2O=MOw*+;uHV7qIiCFbYGPHxb)EYnM-GwHpO=JVzE3e>utg?T~;kz#O#IHF%YML(O`4(P4ZoiBe?NoTU5ond"
    b"CydI}tHWYLSqI}85c-H0N=C70K-}<?J-TcbK(7dsna@O4YKVnB?0YdGWhr<`Y@t6&HhLbC%vwc69uLm4wt7TBKj62WL*?=GBodO<u"
    b"%Qp2bs{hBX1703tDTUSXEw{)P<<GwJ?2xfXxrLJk6J-Xk1zB`NOZNNQmY_w&>w7?$!HP9g<&(g~JQD!lrq3)9oAzn|B-<R0Oggw2%"
    b"!?r$mT7B6=dbMoumWlm<Htfvzl`HZg#SnRh_*)r)tPp0C|y{3wmeDnh0te^50A>F@Hb?zRU+J!cs0VlF-lD%xVX^7%o*yv6;tXNba"
    b"_dfGH}zYC>x?`CU3AQhFXqJi(ab7tN02cEtE!2n$o%5Ob#7s|4t<gdL|nB^84=+8?NbO`0Ui>&Ah-o7P18uqlb>pt3*9S2jmMy=UX"
    b"np!Y7bN-VkL=mxphKV$KZT-<4S)=8nST`q3`?pBH+Ak7y8NXsPGUIi@I{-vN2bTnRyLPvP?%xxf2hmH-}Mkx}d>3wif!s!B+ftcaw"
    b"N8qUXmDPIX<8TM`qO7x-s5bi2btO~<4V*@GU^iT(zrap)c!AcAR+KhAO!qS4s-F(Xj$IM*S5)Zdcu!G5In*2|ZzB$q)0W_~8D*(LR"
    b"GJGV6Fa=kEAb1aN6~Ojxff4l1&E8}TyrtFR!IuKLruy6rvq6A%Gy5Q)HdUA-htLWpJp5_SW{l-@RW5X1h_q&Yl1`?#ArPdj-e2!q<"
    b"{+8z|A)wn!<nbAT{YyWC;|msP$e`oUJ)1iux&`xm|4oOr*lXfxcKKB$wy!NH*Oj^QXG44Vfp3f1oOTVVN;s8c=vk^-g9#V(C{o$Ad"
    b"wM77BrcjXUL-nP4}DSW%?XnvKO|t&t~g?&YIrY_$OKfW+rlvOWVXNZ0jrpYF5Priiqm-&{4O8%!ZdY@$LzY8}tuP{vid&!L_-&I0-"
    b"FJ;Z4jswEqr<Wr3XE_#d>Z>(<fok^_!tZyyd%@esUrzBten5B?iqew0b-pa&<^n*P;w9jx_>=nojQw_GmzVGz%R8FD_KSX_Fl_~Ut"
    b"|JB{GZY9w))jYtJ}?u$EI=C=4R=1uv;_{oCU;*MNLCSkh6A53q^jT$KWr7u6}5wk=nhv$@M>1W*P;synOjovg%qhl`voG_2^dUo!j"
    b"(Pl&#Ce2ORe}i_@;71!36HMG$hB&MqTnna#Y9buK5td(Vb&?&!cGTM#kS&89@x(=Nl-%<7gGShL+^r|eN!?y*3r$}!``dDn7ZAuwV"
    b">D`;RH3gaN_kwd6&yr*U7p)wxTn1yR(>|)hcu|QA1)#qHGEB}>PkMiKP=~c8mx`)dgX>=62gw9aXRW9;+Y^2*PtulARACRoBF`wt1"
    b"~6+>lbh*glXO#$>Bj?rR|3yL0QOES!sTO^vrMVPbJgRMC_uk+P?Y30)oTF@90S0p=H#jwZHoh9Be*v7*yFv>vFvbAAfFNv1y+ArsC"
    b"s%bE&`E-W8LI1%`I$TSjhz?UtsPnyVY)sznQ-tVvW^878%Es&KlcGm&nc%6MK+hcna2MbXN%bIbhUw6w_~$Txdz-dD?o2~&NT2x6("
    b"@eP)7a>vvezGQg)-6)6?hh<hy3i%R3EPtRwvF4eY(1t~sre_VmUWS|g;y<3+J6uv$aYq7OT#X&JCcJoWVw5uwYGbRJcp-gkn{O+x2"
    b"!g4I2&19|vSfU~fI6s;h6NA1Gow$2ea#bp&)Zk?KxlMvay(CY-qx<u%ZJoSKyaQo)i9ON^c}XwVtac+!D+%*YCf^Nzr9-p`r5oQ9L"
    b";|EWADu&5wq|=rF`;iLBrOZ2f{oI~2{kaEo@@yiL&*rGe406u;>Nl8*D`EiHvopQE?Tzo%rIiarDT28!h8t@TONMOcO<b{s6i@)Tv"
    b"v7a#fcKGEt>{Zia+%3{qWtBH0>AQV5IlODpk}~rJkZnbkOYc9B4d!h8ovo{}&^-p7R-mK9iWo;W+S4{=A2EXD{NN-||1N+w0Ip<3u"
    b"ZVOl;{2tSY4O>3bn4FX3@vTI@KGR@vSc#mLzt=b7$i@m6}QqAw?DQSmC#@evj*@<1bA7*$=Iq#5degf5@z{s|Xr!2K2)HiDiN#r7("
    b"hoTZ*8w1%zIS?GuCicE_2L~z04lXAo+pF8d@7JZL>0tc1C@|h%Nr*HOr7gxT?$>+kyo0Xh(!?DN+3T1mNM3|zEt2YyihG#h!T@^5C"
    b"OUDUl%L^`;4y^~opV&A#5kdCI8=#E$f?-o;^w*Y!ohAS+c!vdDdlfF-GO3TO3pk~(ua(Z`6-iu<T4*xC8bs)?@%HJDLS6{t+Z|+3Z"
    b"Nd9m@`^SO8u+WNK}?xvyEnUsUDsYzUOZ<hl~w-|RMAD#k2CttqD;@*p*2!mD?2}ftt)6n<?bK;3vXEiW#<7KJx956>ZWsj*~`L<db"
    b"NG&&)ry^#Sq!QL0arX2zPuWQ7dV<5bo10^DxMOwu;D%s)FV--@DY@!zv!PskWP#hCe=(j45T8AhxSn-cOA15nK@18a*HJxQ@0o(z_"
    b"lNfSJ?v<SbY$iDJ&<ItTTlf3D-yxJc!Cp#%|>SE#6-E<q3_$~mDQm0x_h==#E+5?b9tqyiiMM=h*smwChgBd{Iy!asjh%7Z+NAy^="
    b"N0`UiCghy*qD)SLOX`*s%tWEG#BkC3LGGs$85Y`UEiqUmu{*A;(z1!Cvg+mrCxHrTm8-^<O$5@l6N;>%##7H5Er6lEqMuI~Cy8KUU"
    b"(ve52Q2EOhLFjCQgvD!R*tA+ri!e6sP6%@pXd8!b$}2yzD>%wX;7y}E1az(CulzfhSHjbDms{UcuZ@Np6B4cRjp@)qe=yo+hHQSfw"
    b"*U%B2kG2ehCMsCc;lyDP;Dt8NME#jNTRW-uH&G-K;!<Rs&b53GoAD^0J*WLdH~`o+4``=+uRn<d6!Mjx2-4={tnnK5b$3(WeTh0qg"
    b"0STLSw@-NBkQ}?w@Hb?_Xs&2(tnB&f4wq4NCnUlnGx6`qNfl8L@pZ10X(zna4ESlgAlme*Do+OS<KcAY#)JA4vF+7qb9)t&_Pn6D5"
    b"eXwk%NuRRnUl{=4K<NO`=u%CV^&{*5@A%52z0uhP3;>Ia@-=D{@q+n|%1A!m-jG&F#f)*nIkli2{pyvkk@J=^H#C)%5#g>pF}-ihY"
    b"Ymy0;fa1%N)**Bf+K#z>AC(7LR1xTZGRJ3cVfOrKFkN6)$QP3!1C{NiQ*fy#21%8{ixPl58EMEFwgapTuy_ZRB@O_zZ>V%DEFYy*I"
    b"qY8vRs91}IO`dx0?n#f=n5@nm6I9tVg_iQS_~EkT<L<vC1d-LT*(for%eN<fk1t=&H>;DtyW>!b0ssaL;2e#f@=OP6n5A4c;WJrj$"
    b"7U>{^<^`4h})}=#yl0i1M$0{dnxKM{LagGhk9cl+m;-gocJ%!f8)=QW!Lq$yd|!=MG542!%a3mpAsl}4*8rkdVC7mm>8*r*6uR-c<"
    b"(X}5ew(W4`<RZAFaJjl(k(KH2c#4Ma(@X1Zb+O@}5as$q``NImD0-zxeS^hV?UFeRDX}BIkV`v|`b%kfWffP_wHRQoT_>^{^UEAQM"
    b"6~y%<kSGq8KiJXWea!Wfp2VnZ&9Z2bKm(A$x|L1T$`cG013K<B45^8e839kp13_#=IAK&$28fu9{a0JK>L@3Gj%05oRfoESHh4jgy"
    b"S?8b@MX|kIASi;zPPKFCn6GwonBFrN(anm`{z$)H`!GvZ-S~Ra{DD5xb+0waX>|}#=Ld}P~oAS_<1O#*4D%q`xA@anmBX*i<?(m#b"
    b"7(dg&m!xLZxy^M{Q(GZN_5-tkY=yqI0ey)RKDq@FMBIiDM%ToJ<G46hmTJ6C-_nAfP$WxEMosH)FpCrKsi;e?tEunTrziwf(m3BxJ"
    b"*YX)et?s9vQprWxN2HKWeKp=zjaZ>!dlLLeZ<&M-USSv8!8v7f<pW!DHmxF%7egDAlVlkHd9`h?#bQDw3;MnqdM{ryX8{m9;3(ChH"
    b"$_Q(-@srq+iq4&Pa`G?8FCiJsP`b1{lG~jhHtC3H$m|FCl2=7-~)6r&{`{8iPNSH<U3*CCzz!{Ac@2qGh`oC)VP4ej?@LK!D2~n}1"
    b"pNf_;jIzajGxq9H}{5)cQ29HjPWD}f8oca>1vAGRHwxi<E2#a9hyF>J>$Ig<NtkXxh{xNS#G=qLavEb`%m1luRTiN2V{R8apE2!D7"
    b">c4U{k!5klSgw$-!HRx#{`_O3YE9~e-xRFp8fVz$7coO}EW3T-B7(PfVrQ#twZnF1Eg`KIEUH>?0$6O6nV{h4i0=HifPj|oO)1lal"
    b"tU7aQQXRulhbNY{aq;<!;hwD8p^}PBjCuv~&K46gjVD%;yIgf0sNSoZbWSd&4%c(e+69vj^Mn^%)muCd{3tP>5pCicHlrEGoU$2@K"
    b"?%9eJt>Wf<-6D`pQF*^qEh>beYw4Nt3C_c+aE=4iTB38EOZ%Kv2|+THWV=(7H7-6<cJjh+mI3CQc3)!o%~S!*}xY67V2s3X~d)myB"
    b"lI8aaAPZ6~TsSw_kIqau#;<3h9LZDI>D^U<4vz%}lkA4{o}l!q_E-iBni$%7EX1>lFB*$29e=F+WlZAt#<x9h_wU-C-wkRy=Ufy1R"
    b"hhG_}*w^uGCJ1rYni>ZTi5HFIp(gEL6uxR^!1k7b=o+yiS?-G#kcsm$wY&CniHbiVzYH=kAFHiExP{Jp8(Yy$pu)zMrYb;6Q~NW-s"
    b"EK;j)>yze;dUR=EewL$gww$yp-G;4I`Zk5#g#37>f-vaN@O;9_cyaLnqp`@p_M}=FvGs+vlz^$W+5QJUZyX~*w?jQpzUF<l6bc*^a"
    b"%R@LA%cF8>)9f`vu3gzJ3=={wFY}Ne9^XrfXjhz7e>?Pf#ke6&N`f7z0L_Wgo)aR@TDmMj6Xx34MuLdVfAY1+!nme4$5Qce<-~{<i"
    b"JC7`=D*vhX=&5AF$b-CkfkNE4oQ<5QHZY<x^$fK`<*w3FLRNsZpp$}h&n(EaEvf?yAroFp0+%#8h4e?oyEDe&-tWYnnmA>BaBP+or"
    b"|w@Bt8FCJv}KtAU@&DNBtp`%fKPHAAy~&B4>gR9c!~@-f##BNOM1*_8UZ)pPt(TBkozKG#7O!J+=Y<O9HKVIhP{(7<l)VSt@R`uZ;"
    b"B*=#^)Mpv8(i2){>ZJoI#9h(mF3ek!2pwLt>=IINc->cwfo4&7U%qZOo2C*rcY3jQC<)-&Q&)aq8EeFC_qwe4>{Mw)xCeOh;Z1&sS"
    b"4D0<6COk21)IZb|F(v6V|T0E}(7b0L(iL558Ot*3`>g_3M#UE$ryV9m0EB7a_$Af|;Q*>OZVwe50-<1(K+t;ZU>*CrM?lm4PIh*<y"
    b"l9-T;mcE~{IuB)hX#b}jIf9ZnC?g)$3P^A*sDYb8$l;3l9+lmEa3q`F^L*>rR9}2&^F28T5?nH>S?FdT%&DP#N;h6yHz7lt2N#tgg"
    b"O<@dXW1LQ-2s{{$7McX2#;{g!~v?nWmpVllQqZN*=RX$cQ*Jj7B3$)ilAa((9b<g!?W&Veg>E-(oT#DrB{Q*HZR4Y9C9#R^cXGcUY"
    b"^FDY7L`Y1sB))D2s!+0Q3Vrnp@Ng(CUavUFHOKpe&LGsqGALKs8nu<$k2HHZiYlds6gG4?7yw1OxgZ{LKbrNe^wQ`s3kL*KvZXv|+"
    b"ov#<(@Lb11zb{M4Z!f|_$<?ynzLXglDHvFvv2KtI3cNOSAv%uA!u7sNh>OXWW;ba!aeCxDNZUgA+@uPnkEvyzH>MFBTi9D>Q7q}xO"
    b"?+O1o&9;X6^PLeC_DM!z@?<GvXE_&o@%*p{uyHK>*NKh|}&RWxwEknr{A3gwA6$2qaE5G*W#u^^bQi}(okETzPL@g9#E9onIn@v{g"
    b"-E81oQ{T3Uq9ah`9evarKTHw`ynLEF0Z2L<eFn!(?b)A(;>SdrRt{Qq0+LVO39fM)GwN%{+F1}$zdAs33FmKWjhGifx=EWm_#6SCz"
    b"wwmf@s1bH_S+e_|7bvYzao(WCF`pe7230CD#+k0l^C8{(neE{U+#jdFC76F<2T`Lr(9fp$P~aNc>y7?#v|pk@N?n5du1kkCSqO8^G"
    b"_%fu0!sKq2c8&5Q^T1bvkN+a-C9m9?00()Hj2g6>-3;?5cVn-qE1NUU2K>3YB<QWHb!$at;vpxJn?qfUB6}6a!#7jBrK}gu7ZcT%;"
    b"Ws=AIOnkH+Hfd|4NWRz#h!iV`%}Dj(ec+{F(wR6iu)B_u#c0_P$^p2*M@<7lSM5F>71|CclfZb>JoC2{*lmFfpmW#>})Le~`2(0K%"
    b"gy67JkkO$ltDVwY+uGpJXVaz~?k=$n;azP*Be3Np6+RzVVm<u=C?sS4E+06ZdZwGqnq^hB0=%@<xKIeuzY}S-HXJ6_iyPWig;_e}j"
    b"@&Jp05d&bgP4s||+WIYjdg_)CP)}3&A9+;HwomPJQ7F)@^#8+wD8>zP<uBX0zfx;8%|>ff-OW0~@p-p*Y8*rsj(e8+$9QdMtt|7lI"
    b"0&dgE>K$zM8&P9$(065U|Td1Zp3G1#P)c$&cdzMRy#aAeV(Rgo>^ua`&pjW<G%NoR9?rgP&y&L11)Fm?`IK*7v$XgCsPx#r}tC5Y#"
    b"0*FzreBs^K?xE!!;|R$7OAixyuv*I=i#Mw;9<VW&K8h*sGQzvrMuiu8A?1J2U4wpdT`}*+d~6;6;IaRu~Tjw3cpWj4+*BzyP-%Kyp"
    b"4OGX%iDa7~?6D{aL3U&Af{;531e!ix4NEhSE_3T4TlE6)%pDasCNwQ~(b`vDH6uqvn}#Xb)$jAkRgk(eDG_G!Ng0%wA|sbSx-qyh#"
    b"aU(*<IOt|I`cjtQg-^F2{`q&u<ryt^5LnzedTSn9XH7mC#A|>f1*Vz^{*J2}c{$J~B25u1qt>mGWb3#>p{Z6Utt8(|IcM0rlW#J|?"
    b"$83rVXyk6#o)PJ>6V+BpPz_!<eHIJ4m3Kox>+wU?tUOeT?;Ebt7^SvVV?+Jn2q4ihMaT$+BI{kTHaT)ydb6Azc>)eLC{MFT1v6B3{"
    b"D&50XV@<bRs5^0;5z3KneKK?N7tpQ?@4UpN3U3%ieRYQiF3bDk(<;Nl=sVf2?<fBI45D8K_T~TGu8ezXu_>Y4m!J|TneR;Qen48-V"
    b"dV-4o_ET?ZIiYH!|mN@z5I;&jQI0bWK-h75o2`X8#R2_(zTpLoKCq7?8Z@4DG#88l#>miN7T<AWA6FTR_cJu}_4d$e#s>fT+SkXeA"
    b"hei1zBIqowrpEjF$R8<a)*u05L5>P^mg+r!~htX9Nn+x--ziB&8)WvEsMBz49A>8kj&fE-HLwO)m>xx6oHOmoa*{Z@{Fthg*^4<mq"
    b"#3tUy*+{+^=0~ELkVgyn~=%NS$mLXBUVd~e{dTq^IwsYA3pZzqN*jkY0=3OIaOrWpq#15FY!&UhIJJ$%;X%Nl5o?bpN?EwvK(BV6J"
    b"1<r#^o(^SI?l+(W+TkI(14jnVG7`-o9x2uvDwQYy{daiuHiAKO;rrXq`#~R*sV^FFj@sWH+Ez+I?o;VFE{2{t;Nbhh%~rI^rIu~<B"
    b"P7U_)QlUb$yuCHfW#{JJgROxu8rW7(*ob!eBp4@I&MPoz5c5}9!^iHBhO9tH=>{L3(hsmVl`vyFk-5)!f>Vkf7oh3uVsG@Kp#qSDa"
    b"#@K(4KpHUJH;m-j8iq8OM$s&=vg|P?DS05Py!#<35)R(99$B(12G0X%A@Z_KUK_=Q>pHWB@jnN;vmx-vW*CpPuOMO|O7@hRX{&cFy"
    b"a$X(_hX*jACDM|Y-oHZ24dnmg8YPGYs6>7w3fL<HuzSxMh@Uwd2w9bbRW3SQ-LlcA*ybbY`FIE~VW?JTn${4pBr8~G$?lboCEQrb4"
    b"ZH|)EMat|gYoj4T=QnJ+`fE6mmbr4x$Y{MLHdblVcK;Lud#my;2BaS{+5W_@Sf*YPd4h;buR6l1UPGrL>r7YBD%iWb)gh*d{hMjM^"
    b"R^UN5W74IWs}wyw#JQi;H}Bi}E+mBuAZHQ*G?OxTuFK-0LJ)<#+7467vHjY}&_>WgZLbzdiL)*!f8SHCRLuQ;gkT}8kI&PTNGU-dF"
    b"BzIC6l}?0A4}xWaj+S}#^b&YWS&&C2Vw9-Y!iJ2TH4qhzm<Z|#hH1+%Kgk}bBi}LQfid^<?zS7qMLhXXkgqX3l=&nhCCk3aDzoAV("
    b"%L68>r4_$4l{i7dgC6-d<>$fLUJXBV~g1>MaH0z#xJYn;w%2R{AmQw@-{O!ypZ}gF%1d&F~Evy60<xJhIO<b~o~of9e<ga`D?bCSQ"
    b"S?j^VlVIVXJak92uEz;t*~`h0_Br*8H8>OGTE;yElpRI|ZZ1D5cLd<zQv$8~5MjBrXJs-5d~VP|}Zs^58nOV(nr(-p&k(Ptn(hVP9"
    b"RAPlU11B^)VN&W>(=w#qrhi-P{LOS}Js8*+hg9gE?Wk3mK&m+?t-lb-y-J}V#`@nMgXz;`e;GI5rN6c4hyLMFnvS8jQl*Fwf;v0*1"
    b"^wdy?iw?i}{dNBAYUt7h$EPt7*#2BFHHtQ8#EyQoF=MtkJ4eANp<m9$#z*foi!nh`VYo5_jyB*!>OQqDiC&V4TkAm@eEEg0Jast1C"
    b"^lDBnY;}8l*jhPrPMD)t@_#Dc_b`ruWR!ggvke;J7wY-$MRw!CljAbBcPn}AqPx9YKI}qKbQNPOb<#DgK(!$=2fS{pucu)85b-qcT"
    b"k=<fVn6v0|$)UT$d=_OIO8fni>ZSCm!K3DQ_$2d8z>P5(VY|=s_7g(z<w)IO*QeSviLe1Nd?vgw>mKqI)m5T7&rW%Te|*vpFYgO<j"
    b"lPe%J!c&aWWtt#vhd{WtMbY8)aYy7%;Ejf$rlGIh}K%EeGW@y0vaQq01KC47#<3s)o1g|EbkjA{DIM3l@}!C2~V|BW|Aw}B1^p_yH"
    b"nZL&EblPg2Ac<HOo7D0@D*<#<whV8Cw$ix97A&ajtByyK>+T%%L1#cu4rF^;o!p(szw&|oX5HnVNt+Gts@iu-(U=&#@#3`>ZSE$e5"
    b"Q2x-DN0@x6oG7I`Y^AoEhgo$0izX#J{%3Qu1kb}-LbclVIO8YtPiB<igByP4{Qb+99>p(RUXkN?V)a@LG9wITn=fV9&ehd8eE+|@m"
    b"!wt9WdpJ{7G*BhaVTsN)R^xwMv>^AF2}&<JL^1+v8wr~IY_rDFL!SSf9x-Yb<9@8g5(+0O+MdnQcN_)&0#<0PjFFQoJI%jdV!?)i("
    b"9<fBp`=#ZY-f8`~tHKF?~!Tp12KS&=50Vo$2)FN@M5*W#u<AMv`3WJRrEmQ47wK96(gS3=@ZjfQHQ9d66NKNIic?j&=gx`}^fSD`9"
    b"Pom8av<k0}KOU4ps83+EVteP>{Rw5DpkkA1#iv9$|$N;%&uk|}wjf%*6luVAB<+XbYQ+GR43l^^!>pD5nAVaCv{x(eh^j9yT}7@;L"
    b"wO9YtHDl*?%i+ac$lT~qj@q;5GA4@86v^}B&z)nd_$`?e<8o1Egf$2@crRYFybfW^Hc36~G<pAj4=_pX_IR&o*+dGzc-o*>teq(}v"
    b"mEARhPH!IAlJM5yZxnSJhH&KGKBJvs#mm-26~B`PfI6X0hdD)-pdD*kTEzh9T)rC9-Jz|9>l#HMP3t^D2?XWuYl2}NVyB&+(XaL^u"
    b"`M`xp{I%(CF8;sl$dDNgtJ4rWc4NkYnvvci(IF$T*=g6;t=B~B$!LY)5DAH6{Gi1q|LN1NotShF?sHe@^1gqnkTVuxNR{6h(5};Bw"
    b"TS$yi6RvI0wilj)a7#T>ia*khY)w%FhE$ywkH!E9Fb77Oj;MZnFl=Vj)mSXZ`<5b=E(FXinmee6za*-^Owt<(^VFnQ9<%B6;uk<KZ"
    b"~3`od1_Q#{Pmvnb&wAw+m;b1&M@C_BpZLbY%$G$~n_xM35_yq4KVCgxGlbXPD~B2(<=GU(3@l0JER5()D-L;4QKK5hA#zUM0Qp=G("
    b"+)6Uf;I?jo^3j1+X*AA&QLTvWn>Pi`qq@ZHie3U>pyqixJHwd9VP8|YcQ{;f3OofgpmLy0OiK3TMi17Xz2hh|!fuQ)TdIyOKs9Tu-"
    b"!BZN>t(E)ns3RvVTpFU?HqxJIhK(zTxMaz^AIV2Yq-0qs+S0V@bq5))e)5j%Ws^IJ)QYmC^3#d6%s3RUODEWPleQpoToj<0(g5Oc3"
    b"M);8#!<t7Yq`?M%<R!pSb;S;ffIvmyAoDQ*ymC#l^S3BG8lp1gA5qm;f-e#pmp7hQxn0j04%n6Qron8u(2pXb6Z!p7aL+i1p9N<{|"
    b"6YrV6E`T@ktL;V0Iq}b<aKDYuR)5_F~y@wYl&h^gmSTU@Eg*MUR|@AF{}nwaab1A4hgsEd<+}=j~gF{_Itycs|XcQH@`=UZCO>SPL"
    b"E+{8W0eA4;k>-dtU3y8{{M;1uK~j8ev0-cNGsLlQ($`DASHtwkc3V}tVlV$&&IIn$XWKZcqWX^vq#RZBkUHyhw!4SE0zSIl-2latn"
    b"C)uUn7Xu8#Ka4fFk8XN*YS$oj*z}EMFG~386odV-qGD4@MWv^Atn!>gRAmdzA)u{4oOJAcZ|I=M&_Gn)neRPU>=)Y^)2!UHd718W@"
    b"#d9RnQV#J!d`D5xO-jiJSOl#eC;g27j$a#pBqwc;KWOa(L_%}I&Mc{lZ**|IlZOcE9p524<!(3hX#k$@?VP^=E9=bv9o#CFlTU5$#"
    b"7`ercbhfOl}@+O7zLkibCIl-<^RX)RRn-dka~QeB~bS3Fvx%-Ww`ejA)*ZTqGx6En)DP$6^njrTKOPs7h*)bC7c#Elh6P!TIz9oHZ"
    b"}%fva0OyNk-YO83YiBlF$D(wMBgwL|YBtHSW*pRDy}q0v$SRpO9Y0p%^}oB1%|3*b}rkZjYWBD9^l1@l|;XFSGh^+pYzLS(=Gov?k"
    b"k(B)}-Zi8C7R>4%Ch{QmtRUK71w#_4r{c|foTGcZsoQ(>|${?Jmh#&i|s1WS17oJCU-sytUF*s#1Pg+=9fsDo;rrN!Pp=Dm<!m6zZ"
    b"a^NBtI&<Dcuj<w;udFVOU)Y!tKIGO*KJT8~+QS-+Kf3m5wpX*v03*k&2p;x1k-Nbn$RtV)o#-xW1uiL<D2?WbhrjFN#1mJMS#t%l6"
    b"Xpm0+Vg(UeM&=+^NMX9O8r%^}EC>?dYL<V<mVq1GjNt$AF_p+9pO9wq949=8pZCrA$M^veWce=fgNxQcbkLB{UrL#MOmBkodz`~hL"
    b"6(zwX3l`3eV5`DsTg(bH~t`MU~nNOp}LF-ysx?YgjE330`$t%(uf+5<dqlzXFz`psBv%cEjgXq$4Wc6&}S9mBN_V!&;bMMak_>c>8"
    b"!hOx>FV+?%<f5Iq)E|I>ktp13Pa=Sfl;UeGdVt#TT8F9roGv!35AK@T#cEgtbA^-L&>NCerOW!C@&VNm)Q)+}0Oa9(gbZN6mU1qkG"
    b"*H?{sDv7aL}WF%BgyoejHUi%aUahlbIxm_^~9z75NEDjk%>O+frx!4KKb$>^_TQ^#ggzMP<`4XU?aoBz#CAey<(4_b9TbeeuIZv$D"
    b"zY*OMwu)iRIZQUk%)-ngd<YvOm%ZPpP+uMp>YQG5NrJS7K`Yz^-%hp-O;{7&InxQtMs{7J>qvFiQ%QLqSv=p`v#(cYZY>>qZ<kus@"
    b"25sRx<y>kbq?(Y7&6XB+M?=C6fYLzTSjs?>%FLZ$T4?;g+$I*`h9^>}qP+GgPMk@cmH>LZU1YO|wN;d(mWm$e%|01w(ER6}&4NDhv"
    b"~#H5S#aYngB54on5^GPGy^&A)FB#nJaMYnPH5h)a_OC&WP=x(#7%K%-qdwe4jl5l`P&)Hbo5!t>$NO7Jv~xT|Dr5S3Sw)qtc7);S&"
    b"8VM#dzd-%h23JVyDPxx4b8d7W*Y=CGH;mrn8;5Kd8`wn<5UvZiYmv<vACzV0wI-{C(qb<F!3$>~BiBpPc1kxbU;wpZ>CE(b-?$g|8"
    b"Kl(1Z@$2Gr^duV?K)EB^wD`H%>gB+F>OF0vu^YATY(pgDvv5iBpH#HTC&&&P^B@^8X)H%Kz(Zh<6><AD$U(EXpo8ch@C*8@xaP&=*"
    b"BwViKEBqa?ZEKV(-5$`_|D0>4%eOuVK(p8?~<@QDRuAT2cb|g{MwA}cU$Os46Xugq_{tdwN_k7cRR%^??=LwVFIPC$>Wg)B^y|KzA"
    b"On8pu3^&|&y4wVgV9J$H!RHEV5<KgxmWOtGf8^3HwR|p<2$_po0ynE)w<)Go{byfXfQDO*9lNzz1KK_-Lmsm{4WG!!fUn1aHnHl&("
    b"<3N=V-;UIUv6wGpJ5EKTA!F{Lae6~YEZm*c=%<KauG`BU3TD0+yvML%f1i^vb|U0N9kz2C+%DKw67C2s4j|0laJPd385z91)ihX=S"
    b"JGM8fLl7u9(XVmM=hxRd!P<q6N^|#gR4Hg-qe)NXDd5t#m<AUKH~@q#2hxEi=()UC;1<ilqKh3Zv`6_YfcPm8{!e5MHT2j9;@9QdM"
    b"^@{<BdL*~>#1L_?zrSF^G@YoxLhV=!>HPfLv03%TF;8Oa*h4zlZAT0gUbq!RJd1a^nMswSg0W~i3*Pz7b~VQ~$M#s#1@aI|q>Vx7_"
    b"XRGrP7NIz9y#+`@RO;bcqR$CJ}dzP-h?;Lx@Z!Yf6GUAroZ)rT1E2f72oWk9khnR}OnLZoGYq4md#$6hvandNESJ7wO`AU!Dcz0K*"
    b"o|Lb)(h!>CCDlLa5Ik))i6sk;{_@e<!NxGRCWi$n3UM2<l;Je#@_sbafeU41uhhrcAA%&;n)IBwWRpk>u|3hyph}MNA0=xK1D}p0S"
    b"8Hb7gQ2}5Q6`MH*lX}n6CK)o!SBPT={oWP!M?Z!$XWk2nM7Om#JchBQQM!KTdhpa*!ZqqkITmt2>Cl-s?M(u!h!4*H^E>AGtWat<!"
    b"}k+B`?y}m?Fs=<-0?xji=4`y$8Ueb97)q@QYKHTo__nJXiIz5O3HvysxS8>>!^8*zwd;_;ac=UCeEI<pYQMJ_N)Z`kbJF4$R*+>ll"
    b"csqXyFlUI_NA-uh~G9xLSW@8v1-mdbM|e@eESWEzG7XJ4t*W>aJn3yKs{iQ%Ppbd-27$^vtyPBAWkhS15E0GNcJ^&o$gFz#<+9%V8"
    b"EE0F+Tq;69UlalIT#REipwUx^6)A9UjE#aXEN>bK@3|ocCyR6Atxbn3kUx7RQvZnGcz;?{5MjPTd3#PmH8dn1@Ml`cXa1<NtTU>xC"
    b"GetEq3@Z}GW{K`0{U+MKaUcI8$y`S7FSZg-s!uvma8HAON56=r<DMy``H>-j@xb1o=7XOW3UDjP_EJp?8AyiJXqy7I)KqLVMS}iEF"
    b"Z2LkTsX{!8753%mH^qOYz7aw|NU;EG@zFGBjJd;r$Lg$%#{@&-?U}UE0X}J)dD8M=M!4G#4*DE5a(HFV8?U_y?T!E2skG$*ee~KXx"
    b"CQ835t^8;4W&JlbZi5^q^VN7F=zBj+jFQcvV2~2{+Q!jmI!^O>?Vd<6E$OUANiMF2dqypFIA};1FctOq<onBvaf)@T8L;L5GfIh-Q"
    b"c$7!X$WD6`qbN&@zh!f1^b>uGVEfr;xLFN1D*f-KX!eb66acl{Z-Ca$^+ThVrV(ZM8<c3N;G#`6J+crfy9b?!187~3D)fcFG)q9ZT"
    b"6V-4jlR^qaVa~o=CA1gS}!jb@qECAo`JC*>y0Ns&17J9}XJUBx8!JEanH96R?s_AU0{T)Uf`~Ztc=Z}0NGnC>R9Qgb10-NRjg%Q1~"
    b"-vLP*JBv!6!drSsFzm-9`IBqBtS+qoKrNwXa{SE<`!&-w$O(;|fK%RTdM~g+haravQYOtQ1JmighPip_D0Ccbl3tueJ*VVNL?k+Q>"
    b"_$zMaOJhE1J~{`;bLKat#>E&%3qOxtNdxCn40lE8h3D3Oc84Hp5Y)#1*LrDh7U-}fDYVR8P#>c^cX{!xO16qYE-vmTjVwGXC(XwlO"
    b"9n@a#lv3Rzy(JPVtgLW=I$yv=zB?jYy~9N~PZwuCh^Jc_Yc;=NerxHP{{=`OdOi)5y5)Y`aU|BvMMX2#hi6jSIkuhF!}-YM5$)3Fx"
    b"S2+qy7ctZ$V~*EVt@mp*J`P%#bp`o8yBaMmP$K7h!r_mwfHj~sANiEYM-ngn?+aP_!Q*WG%wCqPXvy$nuQ4%vc>nh-|=fR+tv$eB3"
    b"VlTPlI3q25K<M4I#N4gynit|-0#}`eGL6S<_b`&d+Hx666v&(4z1}U@ULFdmYE;EtRJ)oL%->iGGs5qlKKK$0?#^t$p6x!q{A(;^X"
    b"TpMVrAIH<riRGZcIR#J`N-^+x*II69&?1Wd=!K&Uy@2FH;*<Lf(ZQHN?}oH#!6wFex&jor^pFqs(7N<{J@ZA@yLW3x(i5Gw?}JnFf"
    b"Opfl_%{HtG;1`><$6YH5j=ahuF(U#>OO?bMsW62>wpk{rKPBHXXPJGQYs}Sw6^5Mf&)6QJYm*ZCn0b-fuWm1mXBT`z}~_?BuxL?Jo"
    b"zq$l}P&e@az{bDe?2*8TDZB6{_iWi6xx&xSWtWOT(yCr1Jt-JfcFMp@A^9gC@-ep!PxFkZo&}7`+|jTxc}`-<CH%QWMIKb4py35`M"
    b"!nkwlB_FHA4U38B18r{L)Va)&YzYdNMpMmy*h>Ba8Me^w=gg3B@$cKSa@y1{J4sSm2mKW?a3N9(ebeHV<56_WwCE<I<PHpIL8x$=}"
    b"(jCH^RKspg-eh4@|XTd6$5K}atlCX3652X0h>VweRmYfvf7&uauqx2_uhX=P}Ll>|UF0m?jW!o9OcESka*17*~@Frg`15P||jvW+_"
    b"J;DAE(3#T<Sy?S^Gb8n`Ek*Y)(!sH})V3(nKT~D_%L#Or+76(*QXPDA0Aye#0g~XeVmF4U1q<Zc{95Y{NXp~5Ce$N*N%-1=^i&maQ"
    b"ET$_=)j1#DDt6ycwyKHFIzlA(TwV`G{QMcPSFl`n!x6C41l^uG(BUm)~b2J<UoGLB(w_(d9m66#5X{^r-vMSZH@+BuX1*MbXUUfX7"
    b"qXiWaRFjd+l5dThw<q%d@C@vOF!Xx-iZ*PORTn#Log;y+A*;GRA+$yc(9k6`{^dJ3>;_@qxRFUaY3Kcow4<Z}ChB9&NEGeTvyIXxG"
    b"VRzu7%!Sm6u2wQZxPr+3{w(gIEj{CcoOqcf3+8ff1YTYo07w@^l2+x+XvCxl$_AF{F7%QG#C6@TiUW-*Y49voxhfwuOUU13I%?r6V"
    b"s8Ly;xYXtG0o$(w5(vlX4DM-m2Ni>*y>1%cbA)yYefETs#pD@nObBep8?WD@^6Hy?>QYz@wi(Ls_1t@FRNOV_wA#KKaOuvXcACss?"
    b"nzPR2-5Ya-8<#$>Z|F+lacLF{+H<y>ZQo;v_%0^ODK>~un~JGdD0{5P&|moX^`jB{Y$?X~8KB24pmE8cyg(&1zZ40zQtFBO`uupc*"
    b"gw@PX#X-!Kpn<I$$z{w&Ddz@0bC8XzpL|(*F~8|Mpn?^vs4d<{<&Pv?n)s_3@7{QYWgciL?IwI9}-CsE+-bzlxA95$B4B)g!so%c3"
    b"V9J4EyVFFc?RvQfb*9VD6DFiA`h`$Il#wFcW;+56pZXT1ejjru(>Xb|p>*w`10@>oR9$7ZCQ+d8lXcAH!|sNY8dD0eCp-jljz+o@P"
    b"KPy9R0^aVh1}^nJPkqw0n@r<rMfQ&_lJj%=g+D#B=ikE_8s-xGxC^@XL<mzO7|u&N3ah_V^~AD77k1K`<%uWg4pF4W~|R|`_YFVDM"
    b"1@al~{%5B$nnd|d65<xkKw(5Dv^ac*soy`)fXv#Ean2|of%K2Z;UZG6ooNiQ2p>3ZP+Qh+Tl(e!~Ga>oZK?G(4!AOHGVA)TwD8Lb2"
    b"heUVUM_s}ZR*9Q<N=853bS8{q1SMm;;;q$&orIgc1hc=6sCFiVvQV^G*)Wq}brrf3(slQ${dFNWJ81m6!s9T7#rbPZ2Kcki_#Vg?n"
    b"$X9N2l%i_??hinU|sLnIzqzelz3)u98qm|8d1hQGUkw=$8^W@nA|lt@7%_q!sx*XSuOr&<^e7HGRD$!je5=Kki)qOJv^|ZhTlF7L8"
    b"eR-i$oKJ*BcuBU7h!4M#0IHW-4(A{GD1UNblSB?_+ixHhD}*+}$`Keze=h?8u&y)(suplui+?y7F~z#M!VoaDG${C=ndR)MuFTH5o"
    b"4u`@cZ18MXmA1AUb1_+=HJTdk(<0UihaX-+gY&<t<EakC<sT@t4iXRmwY!oY@vWiul^^)nBw(r^5F(EQ(vj~7$=hcqW19`*r3z?LC"
    b"EhcLkK1FfuBc4HBpnp#o5<Ihl}CC+as_2eOBtNe^EKIJtZYCN4MOg$i@vR4?OrWHvRsL^qq<!#W~v1~CtRU6?mr$RXBh*hxLs0&C>"
    b"3=~W^!4oe0xIu(=-G7k(@Nli%Mb4v(%O^~Mi!E~=%4m00Y)f9(hT9H1BK^y>PA2~j$l%k!hbf7!>3EShp)Z{1+fn<-67}n{hfc3%A"
    b"Ggi8i3EMvMgg99lr0uHuLc{)sX`ddEFMa<*<!Bb^vg}Rwc#YoVTc`uJyXZh<{_X~nBB=}VJf`5@oEn=zH<*Y7!H3gJBX~AwUM0))Z"
    b"fN2-`jBXbxWYHLv5=6`BRN~eGd05AjLdG1otM7@64j-glT!A8nKGq-=^(zcA~wbPx2TLYq~gAsU5?Py6v5ZRupzZ)nw7fhd-<v{hB"
    b"_&C_9C_TwC{(l$OaiDh$IiwN+}=2s)>4<t)g<=^ieYi<E7hk=Wi>6E_2e^wSk4s~^Oj+9dO3aw~nXPEfBM=5^3FJA<u|#LkySch>F"
    b"nQKjq>O=D}Y>XgX88_7@lTWDg`bdin?|9(EqPPv(?A4U|S-T2_G9rispnt=j?LaGkWLY}HBz%;5#g-tS<i)H&SK82W5r1o*n{365D"
    b"`qF$%Y{4;9BJ9j)_7`^BpkM3^iiXbQU+Iqo*lQtJDg%=#q%#ybS#K&jQUx7Er`8PKR)4t7`B2~u_pofFG4osgR&O1EZb=ZkTVtXO;"
    b"t?Ptmzkk~n#tJ&VLHisY99f&k=^W2xRb^vjFJDe=U})RQMpnDg$@Up5NY@Q(o%JxJhEx^N#vs*q7>q{8y#~V_$?d~;NqJ~$TZ<O=>"
    b"0&y2+#PFD6?>AijJvxjAy9>m#{G(QjTS6##!QIf-XW;-g2U_kNdT_{~`?>4=V3JNjm@$&|7hjhJgMnqiJHHA%)c>gTP!bX0vBCOcK"
    b"U13M+>_Hx(}q7E(XxS%9y&mdi!fcE;e8>(#X)8hE00-SajKiFi!{c1n}j{i}mo@pbsmnCPT!_YL3HKyrE?aVi5N0a>PlFxh0ao=rI"
    b"fJJtmkn<ko^Htt?hKe&d{e<!3YXJLGdzPL1k0(+rS%<80C(qIygn<Da9wX2{P<FD2P_G4HaV+-ENcFnpPeqF9|f`X2xZ}7KSo}KIH"
    b"fjx#3*rVlo2ku}CYV%+TC7cK>f9q{yd$A^S1h%=dLSBK#Wu>O&WHd{Llc0t2a-Lx}Yr)}90o@wZpG6OvjxQ?R;aJHwTrlZ?WETqXK"
    b"Dax2A@%G7AG4^EJ=u^DSY9%;<`DOAn8y?_basDswX;OrcCI%eoAR$<vz*D;gcvh{Bx|@H`dO!|?Fmdu9q*|z@gt6)Mo_r)iRLG7Q&"
    b"g!hs^AN9U>m|@v-7>bDj1v>^Yn?^EKQasnd<~fwtBdUo$c_Qx6q1}j7mo0>M-NHHN7*lL2l^-A+h}L+h%R=VgGQ=bhB_VY5|O;qkT"
    b"dq#^Ht3z63u{m_QfMDt^S9)4|R$&09!?N~&5bl3VH314{%lO;YmzX~$&DG$%L{uE_c7ng%ObU5ZV}SKvVwg04_vA>G}*wOO|=hy-e"
    b"oc#pwaGkeh``;#4h=O?L|Cieue9gLaS$G}IDmB5@3$iiBj!k`mB=ssui7{3eJz<c38&=I?cVf69%k>Slyvjo{PbrC389u<k{rLwLm"
    b"`FJEs5#<oF(B|oxj1A7XJ)^yQ9XZ_nrNT0Zz@;vXzxJ)~%DL+bII2NV+7c~z5dVW%Pa<zlZdMG!0lXms3D?@KZ!BrNb7)96Klq%Ce"
    b"B4W_4n~?Fd9t=(Rjkb&&z|H$6X<@9N&&}J)5%G=+mPu%+;v%gaJoiWfbZ1}?j@4?Pe2|(XNH4xa<3G|Nm<3w`gQku%d!chAK*;f0}"
    b"T?_yH-&5J9#1}2Q|hcJ^vo|v|A!o)-cDvO3vI=RIyKx$}wOb(q4;Psj%=RF>*)`VRsYRW+fTi#l|0*WeHz59bR3%>dRXBv|#3cUEY"
    b"IJyk!A7K0RIDWfEzxO)(I7@%&|KMp;FtG$O{mDOc*ZVxn{~jU(M;=7>lX>f`m=e823E%^hkSSVoBD6K)X5_A!F&%L02YvlSi-(<~g"
    b"7$4(8N7S1K|Z6~bR3~1;Zy07SsR^W^HFqQ_}``_I1g?dC-j#lMWbK!C{@og(&)l&(k#axO)Q&;hR|DY<PerR7ggPidkdk=3NA~7~2"
    b"Oe)a=TMZX^sT;Gf$Hk9&sOKBEUoB?y83|mg7>iK8BE6ti={XU06I$ow6>#0fQ;H$IdP8k5s`~;bhqa?wo_Ha47NFYp42oJ1pE=LB7"
    b"c!qce>7<lY3lQ!Gart7YpB9kbY(Im;OdGH28;+yU)K>zUblj(s=cr1+{+UU>4;+hHs6Z+x_r2Riiq^mZ)IcQmoc-vELyuF!oS3aM!"
    b"?o3t?L%u6;SeBB?|;j^TXp-w!VXoMWIa-JNx_IUdD9>WWHFwwuo!mFR_}SjFAa!HMrhzKh=KMh9+Z`Egr<jo!@axD}4KQrkqpJ9;L"
    b"yf)kw{Al^1I$>3;|QB2v6BhVP;iIXY-=Wrtf3j5McR#NS}Wu#jYnMJI+e{lMVM-Q}5`hym(nV&&e;dT3F>ukV+Udl*V5td`kiVC``"
    b"+#bx12QZi3dHPDx5_2>S~NTSRiks_fR2orxks>^7kq(b*6nC(SIw0kB~po%!Mw7;qB_K?ez;2m{Fg|xKXtmCT(+e>awcP7gkkeLo&"
    b"7oy^3-i}&-asISE3##7sv>+DJmv~Sj`IeKp1Hg;Y(n^i!8FTjdL)OB81@`!uY;*cwV#OGyGeJ@^fn3>)Ev~%?g^GQG!lo+p<Q4;Pp"
    b"Es=l=Co2TFAsQB1Sh^45{D%jq?{Tua6NiPQQ;M9-0+&!@N5V)k{WR{n>+!MGFJ1K)=y<p>|%7}o?CgxYj@DfuZDxv=rK}pl=^ytfB"
    b"6yNcXUfZe^L8!(W8k?>SgoJks*fxP#?q*XJ8U9xJgz2>BNUqN+i#8W=mn7VnwwB2?Wd<V*QoU%<<N@EI*kQO|sG4su=LtGMmq6@xY"
    b"t=(yd_FRE;t`z&Ih;qid>va^Tb>D18~_TsY=(#S43hc$<ZD-=G|y<qqI)Sb2A^$__(9d8WGY<~uv0dxmRSf@iZbC;#K@@ttiD75xq"
    b"^;PkGC!eR~I&utP+3OwLf&!vZu=U|(<&Lxm2L)B!`Uhp@dIu4k5dk=?uWTrAoBM!DciVBU7o7}`4T8?|!QTQ~2FEPXELLN!{Dci6}"
    b"oL2L88}PiuPApYke>QAOHDk<*w8wqceJo&Kb1|8*?+0S6JZv%+4cOm=@dlsLE1)@SdSiem)A1DCO6|+0=Ph<$*e|dT7(4R*7}XCTz"
    b"rF;VHb@B~#xXwl<fO`2-t+o>=<slmjV#T`5~y915QB8tJ-Nz4>5c5dZH~)odXKX%G`6Cu`sJ8FV+)@ZrFaxaiL*PBsgYfd8^DW>tS"
    b"9Xqkh}ES_zjKmWf_zn)QUgb<Yl*}GF!L$aNlVz_iBilT-rbg!WQ;7aH7KG_&Rd0(5pzBe2mt)9O=hA=}5Un#mB|)Z%9d=D^KIY9ip"
    b"2_3tVOJayKN>h{XA362RE!0_+PS@Id-}wDM8YMciXFZ}|N7!m!!qmK;no_Kn0Vw)uVP%^ld6Q8qcBjljGX#3*n!hPMI$^<SWie3B_"
    b"JP<p;olMIl9B=*I!W~g>#>eKv(tvi~2#kGzOLp;^800_?)%JGt=xnBr05{U`4v%lIa%*3w=cShsON97E8?!7wi2QiW#{Tht#pjPe}"
    b"8V7`@ee2pJcNVadwAL0}UL`2dVazrhTu!r??_7=G9hvHeQm}5jhnbzH@sBlmZ6e$?;0Z&`k}po$I>Kr0L2i_qHTm~-?w~y3>1ckdX"
    b"THg4ZX6iYEFs0NK2`1k)zg?g2F|`Q4zhV$e`7f^?L_qRsVdODsZ!4s@6OtcCQ7ryfMcj@_7+wf{qlSe_@F{XaAFY*qBxp;g-Uryl)"
    b"sZon96*&2}$vg7pZ<}ZE1LRtMde#x9J&`!$TLH%1l$<CKqfJ4YaE@?d0gf5nL|6cY?(^$pm~0a?kz4JCQke-wL;8s7)qa@g&+#ue{"
    b"2s=lX#faVK@|g;)}A+MxRmJqdKCw_L0BKOyiDNdpz{p|nvnqgd!F=_^{6X{I~`i)^Yn`Ea<z&820?MhVfg**Z0oeF{|%<fyl?w#{a"
    b"p$Xyb<05E8T96wX{<DbEXdjQVsl;$a&eLq#)Yw|+r>tJtM5Me!iyBv6*#H;?cXF3<xJx0MAES$e`l@yYOM#)*B!zL*eTopy?f>C_`"
    b"j5vk=llHg{A5H5_-|qsC;bj6)*}lmLv~5-YW@Pu6^-GQyAp%%i$56yQr?V~wkA64`AW>%=By@RQFJUhxDwD>4OTy7qW0&BCt1^LDk"
    b"~MfJ#ly>n0=EmHgQnha$|ZXO7{7U-Q78R*55Vu8tjU$L=x#^7z9Oku5Z<!EvhRv6oI`$7C<V-0*$3Rqm{~1E(-M5xHmHP4o0K=Pd0"
    b"sMtxvhS30f(ZIE0H+a?c)Wy6Tb$)J(>R}y}|e{i*g<^^!4TEdh%QypGHs|+RuBnNi2-}U~)aB#RQqtWvBV^Ekw+|R(#Z1KQ45wZDr"
    b"W8R)dPmHlB~5aQr7i8B3xJ+Vs4jkbDm58CpOq0h!G}bf=a|3y429=kF#YSoLH=`f8=X%xN_Z!SYz!^5rs0GSeO!k9R}7F(0wu%152"
    b"-rYbDB)Z#MW4MiXxT`}m2xJ2BNk~I+fikWQdmPyv92aNzmoA4qTg=&j_xGFY^n{kX+uX&p*>@YO1b1Q!?75njvs|t?R|Hx}!biScw"
    b"G1n$Gkr<>HBe}HvG>-b8lZiEyAO0xf8uw$BqH6JMM4g>U7F0pELR@1%H}NC6q>3b%zkhk<tT?eO@YOOlbL$U^y)YrWRE9&(z*FC~Y"
    b"gpXK^J1h+dBtc;7V$%=*jW7;R6=l>@7Rf_Fj2(=Ns6@LS`9)1fQG9_tK$bv4R%O@T1@TM{XnZNmpO1gh%g_SmJdm+R({?W&;ja-zk"
    b"zxfQ=o;l0A^=>E@yrHTSHBP@cBJ>^6d<&W-X;7-#@0;QzBNIcTNe?lClELXGAjKT7gyT9oLp@A8R-g*0}|b;aJJHe+kQ2K8E{#t9}"
    b"mRb|k603fPV%T&8d&E<!SBHUF9%x^5n2GXW@a4GbrIFLtPMqtwPC4Xr}P0rG+W|KN#B0nzF~+NEUXU~~+K>9Z2&tsS+#bDB9X4eyY"
    b"sDAQ*jo}to$Z>;PR?qD-R$=#yO)q85p;%;A;LqEGaU8~4VpbQJ1HQ0slwGN%QF_#Pf@Qc^Y5=@AF-S^FG09G<>I^#Rl%ErvM9hOzJ"
    b"+7qA}BF^n;{DDQcks^^lwxnQ;JUE@0yCCf{PmQ2V@^PRtSo<F9*&67SU`0H>-txwOE>BPZ-DUs+&nGL%h0w+|7SRc&5g2SpVtW{Ii"
    b"WOL|PuLPP^ue(Pnk}w>>2?4&%lDG)!@(+#?wPU4{s|Vy^VCImmJL*pVw*g;%XEV;$T-=ZA{D%+pUPknt9_cG2uXRMov<DG(o+sQy~"
    b"U@$&nRp}MES_wFc!nk6Tyn0CC<T-K3(^rE5WwKzg#3ZwfMP!e*^NKDWKHm!(n4ec?LC&4&^8}E3<ncV~q&Ri^H4=F#W50{U9G6+AJ"
    b"7b_+V`j<J&5g4^ggQ(hjm?>}n6MIV0H^)=)Q$+Gp)$?sZHGFW7T;wdgVTx6x*9pnIs@Da$%5gZC$7Anxh5MZP4~{z?Rk0eKPCHN<h"
    b"2z3!2nVLMB&qv#Uaic-q%mBL65Y+Zq|<KMjadpuL-u`Hd6n<?iwQ?|MNHT3eRLe3{R6q-1Ne_@=v5Q&%5tjE-V_F3{LhB`{~`FbjR"
    b"gZ~sjC`+0EKUrppfOp(a?_m(k6su!x^~AU1!^pEi7wO)!-L!x^K)-B-3{`5b$11_)#|!NdECD0Dij>gwWqviYP?|lFj>dbi4_JQPH"
    b"5q#ec-2zB30WT54OjfkW-VRlY%)|LK(8z9$VDKQg3({pQ{U?&3!Y@>=JZ=}5q`tGM_%{+2%^4K)sYHJKVf|8QwY-7)7T4r9+*o~DS"
    b"i&*lSEo0f&yZ^%V)%lLxEUe$={&=v_2o>jZA~JuxZw=P0TzPX!VuIotqDUXHpGys*k&`Xu#bH&|ySVXhN=zpsnlt;nbN*7DY0buOq"
    b"kSIkH7;w7Ys932_+myi4DB+S{l+Rhj84i}~`g?|(S>`{WFf<VeQk8I|KLgTQ2T%2ItaMbFV7;hL9C@RawQ3ussWo`kR$2+OIHo3}M"
    b"PT4|_0=!zk1Fu)7$44}y^T!I7lRnVU}wpP*0%zUK*3)=R)AnBYZUbH|#aKI(nEeQg4SC1ur2tp$e&VqhkHyVSdY7*_e0e~~4nznOQ"
    b"rFMJmDz5(@7>EJ>ramC6(}u-2Xp5WP-~Ol}szp&`Z;u@qQyfXluKx9VOh%oFfY|I+5xx5(j`Tx+HTs)=9PjE5s$B&%>#vZsY?MgE1"
    b"maY77Lny7AI(|F*i1LObE=r>oNBv4tVl@3$X<l$U1Xqw5aEW-F%b`02W@N?{*I^R(fh?^qBkp#N2UQiyR%ig{oTd#GR-Bys#eI8?2"
    b"H&l4BnfVxZPH%>yy7O_$i-xFzBhMM68r~nb!)Oq(N&QD;HM?r&oR%ZQ&43qZrU8!>|0BK5B)ggtVOMQ8alTxuN6dEAXo|m0K^}3<P"
    b"@r(D<uxM7oZ>R;jl!(u-8->_V5k+VRq1GWw>`gwEo}7R+&zC4Zkit2l_oRYFCd!6~*<#+6hbci9POky0S4g9H|aw2-Jamlge%9jH{"
    b"e0b5FwLy#x+UHe<wZT6Dvbbz_%kuiz`n{mI1;QAl&*LG-RP4dhM;r+HZJrF|SUXU1%o@5Bi<z@1K8Rj77g4Jdut>_+&LcLiYkM1Fq"
    b"<+lwb4=W!%gK`|91%S=2_qkW>t8fJc!mFh$fKM;q&q!)3Q_e1Z1~bF7-YhY&e3*=16&k9HE7oc!hKp79p!IG5r5U&9?j_*EMF5HhW"
    b"MRx>Uz9q%Ec?Zv-+m9Q*#F%Ao9-1XE!)HK8BIs0?S>bNsWC#TV?u8hPZ`H}lYpW(Ywrh81a>uWi<xv1$2wCgsHCt+^~g^6^<3_@VM"
    b"D&7m2S15#FXfFZp9@)XxyPT=b8vH`d>&uCT<9PmTvUTt!i~2pB4X}0`G?jagvt@G{@L15ND9mzQ6Ci5)P5X{JdiBdCE#d^|r=q2)L"
    b"*e>w)#VbrM$H`!XrTLB3g;?VY9kYx)B`H&Y>KHKncFgsbp6Ql?}~&VQ+EZ`_b#Br)KP8203IE}ye7&yvbwRs}M7h+=q@u1c0y(T-}"
    b"-N|d@P6&#R4(0Z3F*_<OkL7eMEeVX)1^E6MMz8{rio`d%8v!SrW%Sx1$XPpj3$;2lKAMDO_-6!-R9F@+1W{+rGzq6M(I%K-bjV~Ck"
    b"DZ{2xVzxigg$zk2!2m6hb>oU-(G<_9!KojoV{D)-w`v_dshiS-U^ZRv4ZeO{8H10B-$*q{f;nfz_PPC;((sK>S_d`Z*ivU+mz3@M6"
    b"ww^AW{czqT>Yk6yIvs6o(;{tyj!PGIr~ERPq@cmDOa8NDy)ugQAbe0ju%$iFY6C2$$$@=9m;Vlr3bIJL8+hdldu&MGcFTLrs+7gWF"
    b"RErlgtSXwErJRGM==QD(6rnWR>5f@x>P>Iu&fpto+(Y!Tlbtcta4C48?J-i>TDu8o6(LA-L)_=bf7`G`tsWkHPdj6;xu5h_CQk>NT"
    b"WTw9oe(@Y>XxFdaeNlp@5LjP|QSP0gO9PUw`txfO^pcLH~tIL=s0GVe9=ub>T9=&pTXFU*`w*cvDybv!QafsAgIh?|8Mqm^^$J7j@"
    b"BEWGPIurS`G$SAbnmBaP6hFb5<^mQ`O(7S>(DB(NLHCwn!z<&m#&O4fzm9$TPo4F!_b*lt7BfZH|gW$EiJgNftXGBGOA73rxky0R9"
    b"XdIBC#D;*nj-Zp}u;rd#?YzGLn&7;QCP6qsaWN3!VQ>gKBT7ILH$JRoDW9GmP&emz+~X<7UP2A>46SJtMnRAcjFN1#_7K?-4_gdEZ"
    b">d3dfXLho^7CnR(fNK6F0i3?cq#RMrsF;X+ZI+PRIp_ZyDY{szh=_b<ifaRdaTDH4L>hXsNkny=cQ+LyS6@sE+8Z_rh_Cmx=4GLGz"
    b">Zi($oP4lTZ6`h9M#8jzw<8t!OF8&~xia;mtsydf&~+rPIN)Vniq9D_$7XXyDt?h;C2TUi(Yh<bzVq1!{W4X!(o_j)2p<p}QV$GGL"
    b"FEF27(8TODDvF5Tz`9G9Hsf7ScE??*+9RpZ|#&Y>H371oTqB&K&4FKn3umOUvduyTu9gvT%Qs#8S8iNfM&BGh<Z!(=@2s7In2GF&B"
    b"kDR!(W!a52Np7;U(OBmhLKtM9Bjxi{ke{t)|_wA+>ajcxto!WAuE$x21^)grQSPOCT^)k6zsll5mm13NPds`=@Ks}$?^jO!Jo<{*l"
    b";whQ2j@S$S*-?ku8eYoht0Sm`grB@KF0-D)C4(k|A@3R$n8Hs$v<ycxe%QKJR}+|26%OkNKJ%niPsal4YZuYnL}D>w?<{ii_W=k=H"
    b"mSn%7RuOl3%YrT>-By^K{iutuf=G#yWtI>Wb?&#rFyqu<pDH`t#{+La&oYntmmB6akB!51TIh}Aaov7z2)Tsm1x$y8dk*d%B1neA3"
    b"n%6_~V1xZADr;vIZmH0HJz*@JQ)EVB;l%DU)0zisIL<YCL?;Cl-(_w<;Q$bniQ9oa5}b3%o4<>!V{2?Llie&Su^`%mPG&#pEM}DE1"
    b"raH)t@VrQ8&mc)LchIc;!b=^F<o<I91;?BGzhvYXs9uzD!wd{o?FyuFUfo(N$2x}z^T?Og-2pG3UwKX9-;g6=cq@orPt$2@Y&mH*@"
    b"}=dUYMGq~p-pwq2**m&c~;s{V+%dlxe{!3BAQHgMU!n0&&Jf>67n(Qz%7EUzY=hDPDa|Kg>R<v`zWk~J;`3jQdXhGs1RmQekIk_-d"
    b"Gu-`=L|d(<dE$8MJuIR848;rY?pyc2q~jI3Q3=hvEljG317ftB_<51bcfE?AwAZfWs9n(KdJk7F<hq$v>&UFzAVc@S>_R*UMok=`s"
    b"6KBxWh<P}0j%XNq()y^|8X!Ryx0ABsL)mr>nP@zX4h6opG*<`g8JJL7~oVg@JJ-)>fVbi*ldlHV^u{L#G~!BX|ojHa~^Sd!sL>`DI"
    b"1+fdi`3TrXbH3?>Y7@*GVpfb-f^RB;qUc9E5?;D2hooJGXcQ0W|UhhGkiky_?@PdUV?74)R^%B&&xl2Ez@^VyQkzPPSBYE56mUy-6"
    b")F1b9!cI^v;D#?^n>?&;seAwA#(M#*(Ej)kH38%?b?qOea<t@=Eta;3#zdqMrg4)=wZ2;I7&>qk5PnXT9AbB#(eL$)i~!enL2nf5>"
    b"(yCCAh_ED3QJlofDH#4H4I-H&F)__CTOZ-btr8hWnFYgeo=on8$O^fbRcFic(^QO2I*HlotQ6{PZo-Zrta^@Q_19RzJL9~kkF7O$A"
    b"C@G8Jg4HzdEKj@EL3<}&62iUWh3l1mrg%L+UUW<C;n^eVFd1~nd-z|DeJPCHKd1p;+ir<&Y11!-zoR<aEcQedff?lgKOaQh%3lJtm"
    b"mV`|GW>(-e$@NSL?56sQrkxtGmkHoqbWxM%cw|Yt!UpWlW!Fxw3OKI%ouj_vX4Wow>B{?ERCoN(&YUPGMi$>M%cT#N>9XA!*d77E="
    b"`g24<#&1j$Qhu;f0Icyg8#awv3q?a<|T{SPSGq0ZVB*T4(cIlB!D2ImoW7P<orJH`>i|7rr!0COs7IS8IhCd1zd^qQ>aeuLWz7(QS"
    b"PG-GW0w5|SjO*@CpvL+;#cn~4-;O12YAB8@y<tYT0_AW{Sb@!w!#E*;gvk&Z|Q$(+NCN!}ztA5!bnMD}kFXv`;hqsJEI12T7x{Ht4"
    b"37tR+IH5!Y@ZUShe+5pJ1a0fSv{N0~8yZuwu62JFE(x#WI9e{<Bh<EoZfGr!*hg3PEcg#iz9Z{*EwLa+UJiKt3ZlYsKY=t0+zDC-A"
    b"IUN=>h~MjL%xe3VubQ)=m1B|w3vB=oalqXa<suRBnB&N+8$*gtY=kR}qRLJ~A}NQIiFBt=LWM@lX#jT*fJW}&cGphXK7?=O$RnT+5"
    b"4^OVZIWkpe!cnGdY!z@&0MES%|8PyYlDBcgTmvr>+gE_Akd{0(+K?5GZH8<+!1`ZORmHlf1qL~PH~7gA#HP#_gykz99&i~m=sFf<Y"
    b"dRx9Cc<i2(?KxSDgi43?rEaFOH_S&x70MED<7ncY%1$T^;HnwCalX0L5%;ypIX`g{!K_NIvk#k;v={%};HRp8uq((W5mgGpq@8;(B"
    b"VET<SA@wI|ycvOP^B)qWfLE8E6@DSXZmcBvG30F>S$lT5T>MElC8)%JL}?5P@wA5K1x!8WNZ@*Fgo_Y!R*7B5MDEb;@@bRps!e<Tn"
    b"aEfwTJ0~GbxVrf!XboCxweWs5r2@(k!mQVRjzI4{m%b66M0DWB{tQh(-vr69o0))!vSRrPUf9he=Spt_^8s^7tm9z6+_nU%j62=p{"
    b"^>MjH67mo_kPO_7994g!zJAq-I{u5<N_~}?k;Ssa-_QRz|AyJ`V~RiOWFw32=P5Y}n5T!+dL31HjhXr2n_ljX;FTL_Ov3YoWoMz!F"
    b"gvlt6Z!$FAUio1a$MuUY#4FIGJ%pxDzc4e?`;~!!NxB%C7zw~nhgnnGH2Tr46(mX8I%z<*_>N~T*%M?Nc`5&YbJd^$h;w$=FKh#q8"
    b"S}t?pobAAHiOPvHvV<jci$QRp4{<+KI!o%n(oK`XW7Z&fQx^q0rg>iPV`760vT>4CcDvZHa>g9B4>pa~GevULqbA-k8FToFl7J*~*"
    b"HP_Q{BR4ck$lcW7Px_Mak<)0pMgW}IR+5^n)^j6oQKYK=Po(d;;A6#wwLe}B)lIuCD14t1LYJ}>$%{#Td!N$(gy+Q2LqHT4RR<O7_"
    b"qz_c3qKAj?vL&x@Aj9OKW`RPBSD9F7OPYg`pm!N9bnGy;d2J`cdHPOiOo2o8gRkJxa2Q`0Q(`1+GlSQ3Jr#LS2M{Tgn3=mUlcsi<D"
    b"iG6YE8ZFQ2h!&TSAgeI`V(62%c+-g%RnNl0pkA;mftk<%=SV4HH2)?~@N~I<Sjv#fijA5PV9mCHFOD9Y2xD^t<(6x}??S2-!AQ^Y9"
    b"D7)Qrc+^9-hGqJg}3)!kp=dV=W<G_nt2~ngobbY@7l3TmqZU_W`pFkJ;fjeUrw71&&pq=khbZuK*sMt`(Sq0>InW;c^Ishtl!0Pxf"
    b"BIQ_uv~^Ld)ibjy+yZi8C;Fk>$fs<^Yqu*)j+>qr#qs(N3s85Q^`Z>+XniRDcU%A;Xc*nVP6P76*uRD}e%M8DpR6{pjkxz!dbVx9M"
    b"Bx=Hzo)0jRlIVD}dQOcd30fT%`M#rc6G%nP$v;@zv#@AE(~e`R>tzA=iyCw<r^ss;1Yw|B>5RYL6khj(_xfm~#sLnZqKeC4)upkgb"
    b"B4Lc;sXXE{sguG5v<jlkT827q)_$qQKUK`(px1eHT+O2EiAiRo|hFnoKv9T(zMC1vL`R&uHuTko4$S3O+NHH-ak0Fl&1-39eN?bBh"
    b"C>4Zd1DoAEWTo%tQJZ1ciw4ki|2sUpZ6;(~A1Dd^$4DX|iSxTe$~6fme$LVs6N<KSOQa2EV6q=b5wyg1TI9Xa#1ey00)>T|*icK<o"
    b"!#e#wZBb|W^R>bEvGQ<liN+{8PIqz1G_Pk5mBIza)Rn3mWoy=tpUxW{`bH@td!8_1UYrXEA|ckALq^qU}<2T2!n{K^`R0%3tlMyPs"
    b"l-jJe|wuT=e1-AHJrFQ}7B7GUK>y1B*&@i}aM0W#<}rwSlU6kTh;hA}D$QfENmZd^%4D49Yq)Am>c{+J=BP?WnX6yXyeVKfeaGD|`"
    b"g!@>jXwa9LWkjV4zWJ>+mHA)2H4p(_U$M`XvhMTFT{mDsH2X|B=c&cGC4154xrQZjLltH5XE&Fe5c>0m+=eOCzJ^!BC5Uy@+mLDjJ"
    b"GwnPYl@SC9pFgn{{|7`q0+wWF%IEPZUqH;R6QXVu=Cr3F6R*m%Re>7?gSS8WhHU8`t%`g1qK1Z9KegtueFL1s(C{vX7Mrsa`@K+VT"
    b"#TC&ElSc%dFOO8n<#~HR+ZxiP=Z5ifPh6L7Py$loS~0wA=U<en*s~AcB*vMX7d}R3nV_+KSzF1b?A9q^S0N{T<i@YaWlyPzaw!=3l"
    b"qi@{x@LPhK*?m~Aype;0kv2f?sN%I26-})P{I0umCa5_&6`?D4>Ii<#C?P3G@&9S--M1D28LJX$u!%uFF=$dTZs^F>-5$`FS)fsOk"
    b"+Qp0OS*~S(h>KfFVxlU!hi+`fQqS7!a?;tdiVeO6G(gYrfK*(SE6NJh74gt|u77p%rTXPgjTuy}19TQ5+=SVmb}+KyG5wPzb7=5)l"
    b"i7CRh%~$t<$wH>MY2K41$<*{2d?^bD@C>lc8J5#0c+rDpAINZ3`wj+e!99UnSUmfIV18a;5=t@Mq$rLlWQhqi%2dE1dnH=dhe`?EY"
    b"U9v~!r`-kNRC(f#jeLgwBnKw%O(nFASGu49Jk584kWL=3i^8NL*pN+e{$;32F0`_WWbi$<s%kK<&Dm0OD)xhd<BaM6{lNEKH&uyfO"
    b"?*(>}u#PaX!`tS=oW?)D7x^(Tx8nl93=FXfC-e)H_KXf@qpAn{lC(R8h(uQA?*?*~Ne%c6ku8CUoJ>NM;Mu1fRRMl2hHhRqR9V)MO"
    b"-T^5APH3kxB13Zl)iFJ;pXiFPjHqR2{4K|c-v*|t{e=-pbJpmVQ9s(Egfz@tHWU|xiO>_YYA;f095*qz<8pRpJ%*){d8N=FZtgbYr"
    b"2rM*{`i&U|#Nof_6|SoAN4%Agj|8k5`E>`tQG5)F9TziS);1>z<AvRSq$+mQl85UHufOvsZ0W?tV!8K`BOAkdU7iMm80R^El2u;W*"
    b"h<f`BoDVfRoWhed82M(jO_Eotz%F!$!$=?~cWwCeA|ZiG<xWGhonS3o1HyD%I2`9k$e)U4}8fj^TL3}!weZHE<yr)hJfM}<w;3v8$"
    b")%4S&AnL)|1f*ojLW^cS;*Q)-46XJ#_t>SbMppE<8HDo;v0lU9HOhgZ4>4!NLDn<kzMFu>N!!j-XP{EvxHb>{5kl@94duE1LVUM{1"
    b"o=X2hr}-)wSxcCWVQpJmE$M@SqCV1<W=&bXoI{RU3Usq;C?SAHUC;Z%XB^b_+Jv0x2+P-RrS=uMC|UB{9khpLbo$+XK9|NX;uCLX)"
    b"7knZ85Ext8utYcOg)Q1KNgw~44bVEzPl#dN>wAh1tGu})W}vm!I3$an_IPXd*n!Mf(|c(A4-3wJRyoOI`cqlbwltfyL4&o%iz|YVB"
    b"?8nv;}xI2%FRM2eyp8ct3qF8^``vYXk05`_*dtb19At>K1OA+p;T61k?#lvuZ`p5OjtSmlz^CM6?S$kcA5OBHU*X%s~i0Oz%D4K$I"
    b"3+2TkVP)^B-nbk3m$muz8P_kuBArksom%u&gX>_bq;PRLoipwTgV;dG^{m+3R%CH|f=$0iy3gO>ir3|`s6Kqu|YPeqw{;PU8Bt8y8"
    b"kQ+Utr*BoW%F$+#^3N~%D_i})zPHv}URxzGXdp#!oyg*Cvx(Ax<6GLb!t?N@O(a%~2uS8%fI?e72kPvy~bhQJu*nN@*<cdVan25f|"
    b"$^{N$c@=ZM6mF710=0Q2Qc2Y^t<G~xVk41~b{^!M8TQnv`^+Z8Cmn?0r{Y;diM>~N86A9|;6i%+#<p%TOq<~!7*TnZT1_wQCq&+3E"
    b"<k^Uem0hyFw@6e5!=2{2PzAmi4SWpk3>GOwu7_882Dy0P4dI&njkz5t617-E?)7lWa;{WqJ{2|;;>vZdeyM!kp{a%Qq)+ea3UPk;+"
    b"l3%cb7Za(TNfmh(-5BhT)+qlQ&TDPj^0HLhU%0u3AsO3xzA;rZS`~noZ_%ag4B?48=+QK5kFkJ-VC9_N(1DkIR*763FF`<SJ(^2W6"
    b"{`*O<DI?`pCvI^Yiut=oZ%CbP?<+7z_z%b9=CUrp^A*igp{`NP)*jt1Qa;6H-nHa9uL0e>zvf<$3s)}V9pjqeE*HRy`zd4j$~G+<4"
    b")mDs}6LHJw$M!fC#C{?+rZl~w^^_F~(BQAbgKXzplGX8g@Ab)V&KXQEbpvNv)W1gHw>k$r$7o2HAG{^(fvUoRIYDC=r4iJt>xUhV_"
    b"w}D=FmlSh=-TP&P{l!J%GlMnZj0ObDs<Z2~$=R9Z+{Dug)Nj}&u3iv>ytnSx9&K3my)tYX+~&>UJir8UxUi6`IE|Ykv*E3+%!_0mg"
    b"gd(DX*il`@Ev+x(P4G_dE6!YlvkgMl0*CZB-c3GJL(U>ecyHjW&x}3KDRqB9Vmob7-e}M!wFTwq~LG3370j}G7+NvUwk<hA#we+3V"
    b"bbW8I`J^u|Hg4DmS=XvLhC4=wd*!=&otjuIDN3wH)eT%OH1^G;4PHaawi15mhc9<1R2J-gmXG)#wu;fg<b!gW&t>BD&oYg>h1h^Q)"
    b"D@B35YCb@W~eBYra3r8OpwhrH5Z(2dOz>0eGPb9w?cOY|toOzVa?z?MOIq-I(Nil;~=R;mM~Y;ca{k!_d9#54n2qVF%PwvbVqdH|s"
    b"}$s#92RRq55b&au{pGf^y@OZ0Cy+qi^8mEyL^dw31&DeZ{8ftF@p2BV%GFa@YGZw~{`Zz|k4^vco(9RJ68E#E*1B5TIH`}qca>n<u"
    b"`&8+k&(9@pVK<^0n#s_BBwE|9f+oOvoyM$Pe{l$cPHTO=1rYtDb$8Q2ddq}<Yhu(xN#*Zrx5KkuB0|9*1c4<nD*eVRl^;t7^abo{3"
    b"gQE|RmSFyK9CG46!M9NA+*jxf$2*qwf2`K(cYsZD-^EIeEX5waNR3_LF4h>qQUR>Vy5S0Dlv(st}FDOcg=>Lj>)QBbtl8^&0O0-a<"
    b"nwF;Gxr#+y%=G?dllq#Wm_426*uX0+}IM8ArB1D=G79&XdXYt~`oghcH>=!KdR66qREhrgR4d07Ml0t*gXW!{!Ke!TFn*_NRbvcUx"
    b";NgBNt~A&f?q4BBMH-QxDzd+E*l7UiJ;&mgJLt{N1V#~k+Lc~hN81@I8V`RD{|HPJ(Qk~$R@ChVR*PEtyQvK5~jygTQaK#y}TgWFf"
    b"zo~0HIOr`rNcT;R5G7umjU!6AJ*m~j5j>b3b#?S$H6<<$)RrX^^Usq2MWSG{e&GVvUVW4`(901xIb38@!?O;`2#uNpGl4-Er*8nDK"
    b"I=K6-Uq0dFa6<L`9>6ks_(i>9sWYsxZjHMs(a84SLFeL)q5xV3S%>gF&3x-qRh^-EGCrF`#hL(KbxjgU-mD7?aO6Q+2eR-RUTax><"
    b"wuJ^<9~C+5J!X;oGh~Iycyp_NKPr(xM=f+mJ<`pf|Rxs5btVXL6O7c;S|2GKEnxjm`kn_HTh&NTNjha(L)1=eRl=G+n+$YN%{vWWW"
    b"6qv4_Ck*w$~l0hriFpUgqco(tJCA0H$Zod4VkD1L#KF7kj=e<Ilpol>=1>O}Qh;EUSkdXy`u>pD#m?B2M58t|(iC$NV~O!Jy^?q!2"
    b"1?%RO{)=SYb#@5s=Zl0uT3P4*}GLH6@5rEv|>2h!&;zN=;FbNh~rJO)L<B&k)2T!@8K+yoLGtcW(D4ssJNlv;^9*oHaas`GtmJt|V"
    b"sXdV5j!&Yx9>M|M|Vg|<l{bUADQn4xN5-glW85fnZ$3+wEp5+Y!!^x`}uCza>QHGoUS7U+F4u-MUk%^Rh>QnfeQOEu%LbVAM|92;M"
    b"#vJH+fa*?jH)A3c7@LbgMBeGlB)+fx&h<?}Q~Bc@TtLW;wbCIotS@?g&H7J_NXCZWv}u~am1-GV=XU}ueLKyP)@%f!$b?=(O9I_Wp"
    b"A<lfXLt1+Js6?b`t0vvCrtX&GJKKr@rM<f^-d>x=J?o3#PRAsXl7g)xEF-v5wH}kA^X$FA%`^mr2VsT!VyxD_vl=8|EKPN@^-mAqW"
    b"V@(ez}RsQ&%)!;eXHKiM2{?<~9eB<i(hkBNo&FdK^m6`CSvSeD9QA@1@pm_(D0kgQI$o-UaOmMn>T5IUJuaJf1skqeS6hM%}KD7qs"
    b"#ldX(G%cWrCh`KN~)?E-iD#5iV)0>SLi&c_!fL;9$uxGT9Y*w_mpe-OwA5%R9y3#$hsHr`{S>4C``pWz2Y)}!fJl}RJ5H7{^Gp1k4"
    b"gTdsv+{UKU%S^T<QV9<vEQm0vWKMKGr{|5zLeUu|CpIP0h4JU98gGC)Nqh77jF2jpNoxD?3RgrB3S=w4KBm<2upQ@mG%2SzArgxh$"
    b"0ceO)K0fe7!}_=fsaQA2W@$;lMd)yuakGlQ*y@EpBAF`(<UlNukR62bo(sS16-%FnJYw^9`l1(&oCunra|6WA3yY}8D9s9b<CUKF4"
    b"{C6BoFLYPibA712*D<@P#Q3WrFtUfOY<5#NXC+CGr%0q-Aor@Gue|?)sg!)BO_?h#$EQMq&)~7oV<}+$7@eA;*<q?dK3_#z~=-v%?"
    b"PG+XY+n7l?~=OU4Mq4;+Nj~e8>f031c~yr~Y1ykJ-T;(&)FYLuHtRCiLInU@pWe>{Vf<|H4o)(J2!0?b_8k+a9ZlCiuO>vdO-StG%"
    b"h0^lO!9E}H`;6-iv1m=KHZq?d6kn~-5V7$8oEVQxXI3<T|NXc6HoPz-UaYR{1}Mb;e4g7DO}eG?HLG%Nqzhl)JRS!<@o`QNn)Q?8)"
    b"(UNv~Dit|{A7gv=wQJFw2o+STF)kLE_5aqNb4ak&H`=#K9U-XY2-*!o-8Nz|h|Dq_;s7Q+?%|vJ6=+uO|S8W+u>78$rH$?&pkB*w@"
    b"@)-n*5_7>cQT7^sDad$qi>?L&ZYj&Ki0o6sp*99Z+{dx+nJ!#iFI-8|a*T6GyBvn{t&huI$gPQJHIRaJN?4BvQ*2YcfAad`dn-jkI"
    b"Lk~mc(A{DwIyv9{Hho3JlMi;Vm(3<`NVW`OgAse5JQ_Rf-!Ry^N@kiqO;OVO>Ob8*&Tob68*uaEmRe&J-uaKK#;q_ylbqQLAu5JfN"
    b">p({#+wir|S)e{C5A8v&|ErZ&-f)15b)B46!Z_0~B2nt*q>}+MKH&xG4b3f3n~)jX2;KMj~R7D&u&;jW~*KT?!WVC54H<PcTu14S4"
    b"_$6gM+dJP4KSC`tsp{Ae$QJBi_mLk|HtSfOua@YTfSrTf_y5yGE&`VGRsP&Pl{mSOQTf{GwWEa>(QM`z(NA|=&`c(HIIwCFsJC!<4"
    b"~v8`s%$td&Q+>(8pG>J)JfyQ8yL^J-uqFUEA+gA9%0B-1mYcJgR&>YC}d`#TQE*%aeVk~#aIpGe1=}tK0h;BiKZJekB&(+Miprzmq"
    b">H|J%rHLf!A|KE3r#E(x@mIc<1-xVjMh8<K{yrJ4WUve_2gVs51!rha6UPQPY5m_#1Kva>6bYa(Id^R17aF*6E3{rk<po6SGBDi@y"
    b"eycEv%=LK@QX_Wo0jd{n{~nfnJx$Dt(+0x;kP{Za3#hM(=)QcS!_06VJ%jz337Cd-eX~Cvo7TY3s!hMF4IhLS5-JjUAk(i?k;YW4A"
    b"fI=OAR@j)#ow_65TTc7v=}znR7n;rP%Z|R;~pw=qtvao)095|FxW4MAyTq=$h2H+d6VOsFAAnkMmVQi}-vmH+r0+Wi!@d<b6CanK8"
    b"|OoF1-|V1*v|Z>~hnw$u>gI~l@-Y}7-FMXzN~?S;`puXkRQUP}PfMb5uUNdP!ts#jNEIx2&-vFtBCNvcY?Pt~L5%0)Cq-`d+j$;($"
    b"4ZNAc#6V<2yszFM{0#!6hWn^321(jJ6LCutQU&s5Nc_YZXWUw_Y+A|W!G*R6xRS<ztfbx#EVWG5a9ozR0N2qjX&zCHOkYzsu2ZtUl"
    b"N#QPBzgM##;y`;%9lpy)<O-Un*Us8=2HAy5-|G?XEhm3svm>;851)LvoXgpNvx#N{o19`=cc;mgw){rQgRP%VJ#s*+P+ZLA36Rc9Z"
    b"+N4K92>Os6x2^W%m8?*b1{j%Z`;js9<V(WcwjX&WoRddkDpVp-%0_N&n%BKrl54t<Q7%gNXo(NxGadpbCpt^QO<uy<;Ko=o@0FQ;K"
    b"f8aR%c+*r}Zk~hJh(B_u*~f?F|W_qwC3Go*Q_1=eT=e+fvpfq&iVddc=P4iRydUq%-6FYdlB{2J#;F0?{Ll|3qn96nRwbrR3t6eQg"
    b"X0pN`~?U`nDmo+%-!eeeO~h900a+9tI<&#^)UVewx!mMm(pP9mdGSrY9rrh`tsjJ5EX{CNDxtSXP2<7!!CSZ^}4eBrk?4DH?od;b#"
    b"7&}Enbb*slX0%0`3{%Oc7evTPBMpoe3f>8|^E!|5tf{8FY8o@B`$woLqKE1>sHf4CHkuN3f@=4G-N^`xR_YBJlSorCmADvk9F9fmB"
    b"^$?a=L>B$~@Ig#Nm`A;8E>j1+hy`9sx0c$K2#kj3At)jV59Xh5%I+oC`0_--*zz>YVFO)FHqlx;NjzZ}yAdNeesC<XGXp*tdc>J|5"
    b"`>dUGj~$6z??Oebf<)j3HjK2#<9eVrRzbU*=PG!nb6GlpLDSf08k(=>f=W9p^}XTKff%H1Zs)o7EK+V#+jUvN5ITmH!)Bv<S9Uq3?"
    b"Qz{2{c~Maws>aGp(k#9c;U_Uc46J;}Hn2QB}ZN7bR*Kd*K6w?Zo|k!f+^tP^Xmy=;U;GG)%CSTpF$$mtf60t&aqZ?Ls>%Zya|(@5W"
    b"(}hhvA-MT2CzxENw`Y>p>ueg<9U*V;4I1snTH8qp*2A(Y=@UxPt2*$Y*tlFNh9K6)zshme#X#~hV8Ne2WMOFX&Zp_~!fgZIp<%jag"
    b"YEEjf6>9y(lO~*oSo%T=hadaa8oPiR|v#?K9iI}PVa|{{96X;)cSM^ViOx;gewIdLmzd<e?Co^%PmH70X3IU^JBKvAr7Dk<3yCO+T"
    b"v=2pVE{|EJ<yE;NKe-blSh<<!X14tEUu!$YS=%aoOnjM`zYZ!J`=LzMD*V#Uj(Qz(DG2eqBS(9IbV*fa)P4|+M99=~;9C6p(h276c"
    b"A)!%L$z}Mk=Z5C9zvK8!RYqAK#5qatwKWXxiGp|bggr}{T1M2cFS(LLc^4jdrehEIbfrut%klj-Tpj`m(IHNBl%I6^8@pv_dLb-B?"
    b"%4Ue_6EHnkacC4q(7IQ}urer+L3_VcV)m)lJdx==aw7#^pnhF-MsI&}tG<<k1D@m*`%6Of>!xe`HiS)M8UrWLU^9*0n^<qZJzb;(?"
    b"gWuY?Uum0Zm#^GXkHO`s=q3^)J)Ls>=wOa#TnvPo>o=iUW(*<ehB$(~IIv6sL}wOK;jfM5fzQKeqxpElt!QzwId8z~mJ(R-Ekdhs6"
    b"9e3X&Px!e!zW`yb;VRe8&10@GhD2NY1@mg9sY|0dR49d9Ao~Kg4@t-1GQ8y>19Zu8*5t{5A`3U_Sp*X%iE^?BbN^i(e3zikR`pj#Y"
    b"QUi&u_<wb7&Y!=<a)X^le<u_Etl1sf#5LY@2N@j2AmCEDsp$hn``F&Q;D*_(=hS(zUqgG#P4=7)r-B><hDfEZjH^>)yl6a&P1#^%Y"
    b"#O3-CFKb!`0-5(A_4#->Bz<07|#>em(pl7C%DKvumzM?$IE+&w#%e>qn$D~29E&{T-sF4VK+IDD8Cq(W=WdFUm68&UUYo!>8)T6-|"
    b"RPHG*>n5d0+xF45yqcqN5ariZ6gkKcb-0C={Wj3fv?4{VM2@6ob3JrYK>H0*fS$c5h+U=j#ePiDDEor}PXDo`UgvaVcnwofPy$5AN"
    b"VKVT@;FcBK~+>9t0?20$!kBM0KpukT|d-`Dwj8X!edo=Llr4~GLZ)(@nnYO3YrLlhPhFimaqq4z<0c;&4}M3(^9q%nqub$Jki*n-R"
    b"RmAWO~Db85P;1!xCZPSOer?~Y47xO`!?tMnWd_IM&tKG8g(k^}z&MFzkvp4K~e3~k4?)IGx{CYn_!)F*a768Stw>p606jv4g_)pB#"
    b"ZHlUDI_|45BQ2h2%The?k}2noDhyeG%+p@0kiJ?@#4+N(!G_0NPg6e?ht#P+#c{O*=xI5(FVYjotjCkcgmERk1P|~m;TKM%JTigSc"
    b"I(cXE5e_o9=J*6%YHI@4xzbbe{bT|IruZHRR2|VMXSDwQ{~ex(C*`je@op$a3)3J@9=CIr(dX#!M6v5GsH+AU+p)Bzvr`NYt@G}pT"
    b"&Q>`Vnso0blbf0sjjAC$^gp-DB9+c0;HsI2v~XfaVnc+BMA&+L6sK3)EA-L*BUN@zQIyXD4u>={nBPE&YI%$G1q;^dI?FKBmgG`lx"
    b"TcEPhNX1+&ce%$95ymB-3{T3Q4fgC&$2LZSw4_lW|AKp=ocke|f^9W}Ftr_=YWWsI>z^z~9B>kTAHYK`fMHM~qby}ClVizkCWA@=D"
    b"ejQ0803UI(8(-F3maKV<!GFDTe$p?9irNOdVt}^;`2$F0qS}c3`EeLi&gV&*T#;ZrF80JE~?|rxgb@j9YK-YXP8Ha(t`0$y2pZAk8"
    b"DEv($+H=cQt)teg*Wtu8VG?imtdp?ca{StQCS8Yf@lyM~Uc~zPi8r_piuRQO(rPbRGm!d9_mGETiHT^@f!XH&*c<#&H*UR;9DFRqz"
    b"2-e2>Q?BrFW=b57y>qIdKO%ZsfJRs>Z2$G)!Q7rD+W!^CMVVwuYcI}0xUev_;hcwo}qbiIyw}r?4ae4fCX=MHN<!3<E7UJcb}X3qu"
    b"(;is%|M<n*Ja_ReC_?^2!sG6<sNLE>D_(7T`C19J#kK>Iv>FONy)k8eafBEh6<eFnMQVv4WAlARnM6_@cx)^JytLl$u@ynnUVO+Fr"
    b"XY#fxcPPr(?dA!ExB5BJO84BZ{ECbk$OPpz9YuU<s09VvJJ`$r1J?x0)=Xs^`fKPeNbSnSfkD%H0a&@rc&$iO2~jwZ^0T5R67)#K2"
    b"y;l=}3eA~JNVrXS6@;&P1FYl}Q+7$GoD&VY0F9AzAHB&O7KQ03Olo|qN32y2S=?EpzUO2!RU1rKV8ygZM5tn%6Oc{2iX0*Bx3H4^_"
    b"TWMg~ggM1xBx;MVsZ0nj_G1c8q}eOtnN|-)(-Rr}TNAG#s*?YqmEEW3AM_m8?kRF?p=%8U4ifqTV1zPFdNKgHXo1&}-ci?kcR2|}8"
    b"~u&mQ%fwco>5%ZFVVJ>8|Mo7&gz_Ipb}4nTrO-^zu%hGae#Lx!qAyt{P0-c@@D;SdL4#^rk8-4zaCv<xR_Kg&sIhn{y;kXx;P_^9>"
    b"Yx}xuS5|hOTz+VdACFrr?5PfkRvRsha=<>{xZok0;SZpzPr_YoED~XYtx6hE&AJ{N^yElKL6Sfn{tN?MQD#D7olUK><G??A>)Z#cc"
    b"n!mz|iRm9|R65^zkm7t}E?C!b2VIXE`(pix{&j=>XSPaQ>ErgxN~pzNt;dWi?SJQ-ze&l&kmgD^+icEEli#-O>CK1UnnY}%lqTV-r"
    b"w_c~z_GaoMiit9|w>yqm`@w>D~7qr`u%dYcl5tv5hzld(e6N>SefIk2C@?%OtcZLLas9lIOk!>?A?I>xobE8h-fS{2bkVN^KcG(I}"
    b"hkEkEYRo?IFM9@V=}j)W*ycYzLkc<wZB4@Pd6-`ZkCl^%&Sl97b)&Z&;Ji5qC@yQ&)u(m9&$*&;ak=D#j&H2BZqX9<)V{0~{EA<N@"
    b"dsJt=t`?eIOY&dEXK|=jcPTRLBm`@n2>Vk;T_zC5`s+Pwqid>kzOIJp`~{LfAB4=OY>5s@vYd`!cpy+{qW9o4Fn4X#mc8$0R<lBV`"
    b"555(0U<g%80$bPd+1e|8X@3H*!uD`0v9g#_!9OSfjtZIonY6b9M=Zk60_dg?q;2#SI<8Aba^8FUHWU$Kd{k(~$Z~NtsUn)ZDwcEok"
    b"~8UrNAQ*|m+RSV^Mij~bphReTUj?X4QR>effKlX<rTTp#-<9)#B+8+SDN%3IdY{MRrcP`@oCzjc08k~M?x|A#uzj-@7(t8f*dcr&7"
    b"%cA#hRo62k-8O+lo5GL_DSyWsHSxP69y0S=vNK<dx!&g%qoPSR%X$NXaHS02ax=zXy8av4$0@Hg8YVXtq(9>i9lLNj`zF&%b8t&7o"
    b"SmXBahsrgP>FtS~9v^YLrw&TF*mIleAac!j7noe~^leI*ROTh<EpHc~OyFb;W4>XEIS;8ZtBD46Jb1~T@#lI!$Vioq23Qcx>TuAnF"
    b"3uM}B%ssHv-)hID;#J)aSB(()KaL_`zVqg=1F>ndnt=pPN%SA0i~FyjGw67ys^Yay0^^f=h|B*!(id7jiE<Z6k<(r#W8Db_=@}Cp6"
    b"Hq|7oW-R7Izv{+8!Q_k_JJJ*C<b!v~(qB-I$XE?D|I2&EE@B?Kgz^_KzTv2SvYmB7n#MXpY$w|1V@lX;?HdA0;UN4XBtM61-)>okg"
    b"Y*<-}{+y4BOK8vOhpc!RS5Kxl*JWh{4SDux#{%^xJ?JD&40gG)=yMR>gxOfwsi$QS1QQUr^&>3j$iqx`S#(mgKB7;VBL4#`7W2ZK!"
    b"+`i4h@j73~jGINO|!}&f_|AQguE*8-CiyH)7rm-g!;tXo}eCd5{c^<_lFgiNZh$^<!ANlRfmmJ&Lsu~sW*xSa~CI|Umn|g&e;9i68"
    b"V-jb{h#k)O1_Dce3s~8ZqIYL|9P+5X;y*EtBZkFaQj@?W*&v>%MvV#Tq${`{ml!+ARrn-7Ttwk(R6(e0j?h{qd%N`Zk7G`boCM|rV"
    b"`24>boo7Yx+5XHw(QcKe?|$bhQDehmBj&CtjF_fnlD1-?8GtSiP|x}o1S9hw9B8J4|K_%e&Aa&2&vUWh=XW7W7X}xyVfy$u^Ob4Lf"
    b">Ek<dN0!4Ue4#Brew3toNF1!N_v{L%rlr?4c<C;$d!P{K9bGnk-~JET!ZKvV^=kijlo#N8r@%wVa49hLt&!waGFR`3Lu&OIQ(2&v|"
    b"1)3A2v-$c{SO@`@q{Xbi6Lx73jDl9$!Ucvhlm(_E;4fH#+pvd*O0zY#zkMR%=%JeMo3K?AysHp=|*{`Q~Zn*@B1_e$K--TJHP1o6z"
    b"QS#cbmq`#w8eUraULigc$X^2|%_8b6r06_hBk)UuGkBCsQ|FQRr@R$>21Csscbyt2V4{tSWA}<V=pc5+1yYo5<nmyED-Tq)IOR9&S"
    b"$UPL`bsx@?dZeZYQF*>7;25PR04DlOe~(H*faPAQ)g^*aS^dwT#O4bL=J)CV;so-X>{Mt>uevJ!Xlt_fOb7b#N3ie7deffD{3090L"
    b"p}K6Wwkib1)Kbz6J)@1{mPc?4We3oSL?=ZAZEn|-*k{ebVv`$s(+{`sx}g9i9^ACjH~9tW;ZhPD?~uOfvUt2Loirm1Ayge)b$$o!&"
    b"e&0qtGM!XnPw6GKSV<;-kGtA%oDeR#u`AA+u)f#je+q4FWuVw;MXziGEhCU#*(6H%o?_b(YK3<*T<hKCD~m7-Y}<%E^lV{hEeHyFm"
    b"~!FsuRCV{9v4!T?^?_xsu()sv28AQKBO@ZGvOQI><r_4pT?u{8cvhsByz^rCEa8y=RJmm^E-kpwq?ijay{9%5A{W8m|j_C0(kSPw!"
    b"Ju5wi#668h&-UprRM(YjE32hXHFx3F%={Qy+G2_q{u*42En1IHBZyFE$wq1M~sr2H!;GT7z9=4Qn)oSjuzRk7Kx+1Itz5_74Q?ae*"
    b"J135XRk+lThw^s@u80DH@|)&X?hmxvvSLmmAnlr;OAEh;yrW!5>qmq^2@vkGEUq#g#TTrWD<UG-SYW$C<XbJv_v>N2S`Z!XRRvw$c"
    b"xQkZMu2f}OEP>aFO|yD=X@aQO+dr^a7P3biagVOn1$>w8Llg7k@vT2>KJ>&d?PM;D!!V!^T|uVcTcmg_g9_VOJ4HCK&{m-{Uh>7f9"
    b";SF06<zf*lVZ#;bv<>bf#3`y;Zry&P5QCayp~31#=gxpXVk|Y3VGwPk+5ld}XJ>3=FgMcnwKakOPt+U>rl(kA3X;-D$0ZJ|?ACgz%"
    b"0Wee<FdZp{>{m(mlx3h|U5ID<N)b>{?KuifY$U69J}a79c5hdxfwQZ4H1pru;pz8}_F-}!QDW+jl-<tC1qczAT=k_U&){xZoP14KJ"
    b"bU${zGPH<H#W)Uf<+!Z2a<{iWc>deXf{`knxcJ!44h@E8H{{HiXPj+3+j~duzJ^ec!cyH0M+(X3;u(w4#tw#nydxxtuI*+hjS@Z`i"
    b"%vb7LSpdEMRW$Po9Mb92(8wWQHc#>Ceodx)JToV&k9l!_)q(bSV{GeE9TJX%N~3j_qAf9tKy$~&_*4rQwx4)>M5gN<&kOX=yYFH6;"
    b"R+I`U~C~4;(@5-u`pOQdWpp|jPW$|!r8yII$2jS$Uyam%SU|@IA}fU;aM+whHr^<!*wB0<~ix{*z2TEqV`mCY{t)Dn?>4%R)0TD%s"
    b"Ce3Ng9!QMJ(*0vH`tQ=%pPlsHXDguAJXro72!>myA2aaGSKjMOQY>dM@INDX={@(QiQ%{+zU@9Nex_&h*>jF43p;08F8ly7-<jq2F"
    b"=EbaF5H*%Vsq6LV#=n#M4Alo`3N2c>>i8*=ed;HdJ)?6wfxI4{j+*O1DTwog{{%VEi#`B{&#+!^mVmyg-Rr!ULx+0VsXN?({6M2D6"
    b"6CW%VYjwKEz1#+CeZRwDlumca;{V(!}+S9^I#aJf4Je)ri-jNTgE?wV8Js0L$!9Q_1*?e-<{#-hOt=z6QCAe)e()rb3z>Oxq&(7ts"
    b"6w{2*001kr6W__Ev4-T;>M_%dKVL41Crrtf()x+G!&QFRXtS?wAmyD|{TSiIrN)^LVoY%4cQ5e(;xXylRpvpf$abK4#eY2g{3>@FC"
    b"d%UPa}oP%#<8G9s~_quhld<W$$z~od%m_FDKW}ih@6AV*opOX(L+b78H4eJFn&s5(~4F2;s^O`2!`YKYh4^ZEanm8R_3Rbd!72u@u"
    b"s3*AEowXCZLfFCCL-v+r^NKvs}GUkWhD+89&U^zG;RT{O7TM1c1<pS;aJ?+j-&%9LkCJiF0PY{-(>dg1sn?0*f{8Gb`6kF7?Mc))3"
    b"1WNyeDm05c?{U5fzH448@H>(P_WdvU#Wb2m4eNmt=o6w4%1VVj3a7ii`L&0j<w7grT&F*PEE?@jx|@S-$v$Cm4E{7wFR1~5PKBptR"
    b"26J5(d%OM$*d-Y6`&e?l%+obYgI+6yLW3kI$DLN%dg@|4%5M)DCb<oBy5l<GqcJ8q*M_+1W;UgxEzhUJ1l)_tiNTB^k97+v_6n*#+"
    b"KXf&+VCtZiB<U;0%%zD+^G2*Q6a1_F_b`(k@EbdWyei|+Yem=K_nNE;&l(Ph;|-h!fXG(tmzK!I)gV>PE#u#Ir%MSTg`_s?u7!Px;"
    b"hTI>>X=%0d?|+%f+zQgpleYs4jqgu*<c8-rFJI%l>jqI<1%>2xFG;vj{X@3dY;DL5GgCmKRomA!mxv%?`U7F*lpm$i75k{)&CL%L0"
    b"#&Pn@qBFX9ksRbMm;HR+3x|iX_{F!PP4%QhKTG?wpUsTY-fSdXDgm<M3x*_Ao>7X49)`O&!o%fmpZ;x;)ufAQz1eekl<b(!l;%KXN"
    b"rfT(W?gUf@noI|TD?PMjCQ5a<dqs275k`J%En{=q~CKg-0H-5pqcn9<@iLQ~%EKwn6H(?TM=z^)%*@oQ6V92VBD`0JO=c0^7@mF8o"
    b"V*=O?4K9N#kzn0LV=_Xx`S@=@|1Wx4}gZ<DYo5|;9!*^79QIvRN8_;1WLpp?q%a(0Qf?XLSdKO2;$qKa@-|*f`KhMeDRW#&|h(P@@"
    b"?XnGSnvxn>Z`I0Vse66E00F2wqqDwZCXi8GW$J=-m>fXrhCgYOSte{+bC(IX>(TL@%xWElp^JAXjqSn5V0bfk_@0>i(OS9^hnx5HA"
    b"vLh(P^KXy-|#Wb_9^h5TX9Lu%;xGeA!nn15d-|(K+xH8J4Gc$mB{({W-NLM&1oO^NVpQVmtgT^gh&p0F;l%({g`CMpI0=31j4{3Tv"
    b"3N6|3RLBCp<$sfy&^GqJaWj1>~_9v^zqOpmcLx2QN6F$%jK&sOc9(j=}QR#gJk{47t{naQpv7Fu4@(=Jt?UthfuV#xVq40H*s21#_"
    b"5UxFzNO3$epa%3<MYvt;rw?DQkh&SIDXsB&9}TO(||blheF<<A2%My+=f{m;b{lw^y2D;>dAF}L69>jtl>`;CEN@zMG*vlE}mkwAN"
    b"i?C%{Vs(MT&=^DX_B&ZZtgpw*J)ym~eGcXoFQst~8OooZpa_?VKy(bUkcX>+i6q^ZfMCaIr>iDiL%Sn<+wuEPu@CLzou(znPL-V%+"
    b"Nj<O&TJ;$Hoj;oor4;<1?|d=w1}^u(K4dwM<5l~!wnCO%bu&)v&jG|9kWxG6H^ngV{7}QIfdM3hfsNX@0s4xIsN#x-`r^D1g|3Yt9"
    b"l?W=Dz(Gf2SUXkh4cdqqh#8&Z?4wbT|#y5)CT1sB{nBQRVQ;uWRJe-d<H}UAdhDu48Cj#?{~%YDL5C3$5#9|)6GhP!QGz$tUbM5Yc"
    b"|tjj%`m|8|sshC`9|FEW+W2d>k)Uas<-+!zZm(O(zggu)o-kx_@S?hzkIMZ>^4s=?Mc3rAZdQKUCpg6j@{6@t~(u#!$`LH@2C8jj6"
    b"}*OW$VGz(#>OSzb0C5#T(e2ka@df7lT$#~h804c!1%=XhP8W3kZ8Q-qb2QNhUO?1Mv?&`#Eco}nWvZkHBOlLOH~;FF%aVO5-efRwB"
    b"A3*|(Sf59Xf-dVSfd+b)1ZypU}>CvL{9y38FZA`W;Ea<t4=rv9ZpvjA7-2Z&g52_;nXB2n_$GF8lz2a~w+R;_;@@5vWY>*BTuW-EK"
    b"3s!|Gv$QoS_4dPfk0D_ap+%a^t2}wYAW6n4!>9ZBfSbDIm|3ni_7GUtJt4Zj<jjcs*b20}4ar@b+m0wqO%z}!sv<kG1PMA-DZy=|y"
    b"Nmz!ydQM-cG!zY<+@khl>)QGsHh-#o@~ii!&nT#cUJy3JyXOvq*3!vkB5zE#+JfgCoNlxo^m$E5`n5W@O7F^{K1#@*JOpF!s#4E*L"
    b"OZmz#m&8#SlFi-`U)~M8cwntFark@-3g9d4Jw&gI(5^S`Y0~6MH)SWRLbRL@C1gr{Zq*2hv7h7eA^6?oYODr!LF{_#TgILb9?JJ};"
    b"xiQKYIk9jN7w`>Di>@WC{MpB`G&n|OS#e4x{m<l*{OldPN}(9_ts4V~rhKyvaN;pe436~?JlCO^$RV-Q<Y=Cii)zgP;ev1VmrFW93"
    b"`etn&09oQyD^E}2byJ^CblikG6^YDrXBtPb0P%3*9PrvJRk>id!mW7GxXj?C~$GS#7dnpxj6&78(wYhh>bdm%Q{}F5H5mOJ1AcL8H"
    b"frLgL=z-DO&yP+D%u!<6wOIL9--t2DrG(EgqFYorv?fFqv?jP$@0k!d=v8qRI`ApM$XZ;bE1VSUsp00xRcByzgW13+z5j1`i3}<@g"
    b"&N>m2^x*i0I2DXA<Po}-ASq)U;ZHG2=UW4s}ls^Hsv}%EkeD8%jbiI*K)FLBR(!Wsn~J=gI$h@aimw(Z=w~9u%!1KLJQU3m$3BGn="
    b"1ApmgK=7VEpO*>rSa)VstfjoC2!P2{d3wl%GI-c40%B`<_ZgchL?kmi?4x@D)4hi-XOqb-mq&Qq9W?z_au|lZ#|R%H<oG#fDd4S74"
    b"3th6O5d?}$MJq^ZP@@?^@`s&c{#`Fh18g?0Rk783K~o1pZ}A}TPhU_`7bsseD~t*>iOm5PXoS0SQC|7M?P&|IbH^%ais<yc%ht7zA"
    b"j+E^-y&B0^2Ww~VIRUR-t^z_+YJQI>hRx{b>*WBJ|p4aV(8A(@!?636gdT82-HPN6(yF8M{e{NX!(U?Rws7A%vob}0;6mqOZM@mOT"
    b"k<TIw;gPxL%VkMYQufi}=cPL4q5yEC(@95aD!SxpUpCM6!}%_m1sw-PtVlb$ZTFMWgY?DWr&@||3Ki&{1ble4X8MaE*U-Bo)B!AaB"
    b"=cHHClfEZkq8H=!=wTN_FSlPa<DwP$gy$ayFd?+l~lzQCh5RGCZ#TQ0Y_V#Z!P41c#jdhj0*GS(3~r|weJobS`ArtJE0?9lg~BF))"
    b"cydeyVBMq~|Z4wtg*<+t`Rp<)yGS$SP&?xsgn*;W>8ir)b+$$k5nKu`Y|7Y!eR8$~<+P<fti(YT?H{4JA9y?MNM$p5JSr>jQm#(f#"
    b"UANz^mw_kmhYxg~BjZ$S4^#Z=UjUHO8v`Vxp}J58h%KXBeQOug~@oM0a)B$J`(sQVST#7ickF>hGiUELEI08x(c1J_%4FQj<||1(t"
    b"fV&M$~r&@Ptkm1y(NsG7zGe{#cKN=7e0a8=9-UQ2j50aeZ+R>Lm5vn05wk_LWO~gnp*j<NR)U9pbTYGEW&*uxW$Dg!<a`-&#Ib_i*"
    b"4eUO%5iwExpn-a&+?ml`0-|FS+Vm8B1lgR>3;^*L8dcagtw@|p=2&s$U}Y9K9OIai`wSmO3ug&;E`8R~w=>Q0UM`t-Cb@kvKg<jmT"
    b"z*{j;B9k(FJq(x&?($?I>wKKoAr~=2DCH_{MhnR{|$;T75tnEgYWHa#);4m2(KX?T|>=Oz*gY12z<~3%Z9XR@~)?`V651@EXU$xC?"
    b"&2L;oGC=2#?<qTb{ZMF(IQx&r+zqV_n;U#=u12aV24|q~^nn{0{O4B`5E;@+)wwHt-f!fapl_P!{<)DKB^LPcOFdyYFm&55TTvGH*"
    b"zwM#Y1xXaE$88vsEF-mS<xUUO#Vphdg7cQMQxdR0(MjzeLEBPVvN;Vf`IW2>P7*_9Yu%&-oqU{C#R*Bxmd3}7P=<)VdC_1*TTZ)Z^"
    b"Y1C36VbYz91FfHZa$4Gy>^6dLEXP04BE|RnXl#kWN)6N?(!9+C=Of5MJ@q7lErDNYyxuWctpr_H$9ewg3^&!an>R!ld&^fEanLgEI"
    b"P7GY31Y!7El`>MRzyaWpUdjf?@v#JoKILB7wG6q)=VKuu3*VIfe+6HW_C9>X{BSZ#)XkJ!VdQGhi-8^+`bI@l6~i|4*yX3K;<+Y%A"
    b"powP{dLRV`>Ve~yaDlia-c)l?mo)^q-jqkbIa{+L9NlEWmV$M5Ya41|Ex_TAcPP{zD!$)9W99P0U`<V?JOw?34`wL@xOV^>k)d-(u"
    b"|8+Fu4B5DW#{ulTh^T9&SvE;Tl;h%f9;}J@xF`d`cX)N}$zdpmhqast*m12DIh?9OD@VhUQMq<yEAB52sMlq?2r;0WlgAw7D?<FyU"
    b"o~chPgROjDeFJBH;_=><`?#Q>RN2~Bis18eS`<x0zE4Lj>=(X#BWy<ZFLyYsLSSY3?uU1@Hd5c5A{25y9aQWNmgVXMHkx(yi0<K7Q"
    b"<XR$&sC{j^bzqIb1KmLzg3^-FLb9LL+)gQ*v8Xg1Ic-q0YI>|q?*<i`sW6inU8FU>^(#~HdOKgC0A~(8UuZ*<ty6I7Ce0<JH9OWuf"
    b"X&JTISkw{dRLr6GwgB&X5YkfAlY1iM&Pw*vs7_@|QQ^ho=x^g6lM0WcQxsea7yc}fz#1@FUqU<zH{plmDp>1G7bStctkibh#w9)M6"
    b"Ajl0jjz!s0@(gB!l|TN-4)^<m98s7BtdR=($gV#Oe~JKQvfS%W0UK}xRPRZcL;>piCAotaU#~-g2TgKs9mN?t=S)E*lHr~crv}5&U"
    b"z9Ep?{&2mcYL%0RoM5jn3{8Dp>*@1c3{R;$d&9CtDS$iSfYGu1Yy;*ka`c9b=YM_29sN?8p3%J!GEe&^oA5w6!?gaOBW8_&Py?7&M"
    b"!ppt&Gi;^Bo}TBb;F7iD*^i@B{=vfHzhrhs|z`f8A26nVZ}><wo)jV#8TC&<R4qhCNKCpQ;)5d5NKypEp<M6||eqzHHBaL?^5`FhD"
    b"if3cGk*s&d2{6E)W=;`cF)J}ye$lzGvvokGf6k^<r_)MGS!T+DVe_UZ=;QdN)^+qovyN15{IU^8<VT>sY&-CyNN9-s@l^Zq!W9_uR"
    b"_xz5eGz4JUq(r3S@A2fJT<P?<A5JxEf>Mwe3Ky%p3zhyF|I}_((jQUP&$~b}*Q>2HQWNzUKemTC5NcXJ*9P^&@8bZ~7<3769nD53$"
    b"VoYNuW$yTWFO}I3JW6U|LolVY07<xeh@6|xvMjdp(#&8n;_yKQU<s1GkqS*HvskEg&e<_!SfA5=2D@Ng-#pjo(efFBguS>|LH<VLd"
    b"YX2vaIVDf*15y+<MFl3ePiOEvX{_;iG;01KE$mDQj2SgIfV5QCuUS&!jO9xti^YY{+?TU+e!rttk6P5CgW3E1eZ+Ae$9-77kPC;8f"
    b"_|oMxO|I2W%Iv=@Iy)SWhf$D7FfgNhVEW#P6hrt>r1^xC}`VJHE#3X}KLz8Yc+>abzLXHL?TP>1lXbd@+@OwybC)f@e3s%WttbPEO"
    b"tJvXbKA@^cGkY_=`DFd~`VEb`Ai2i?vr^Vpy-`BJG$-qOU1e|Q6e3*QLw)oe{LP~)S`4Jtimdm&csv0n6(QNrYJtJw%J1>oPDY^=0"
    b"AdsS+o*4Eok7EFM?<3BHMBSSn{TtkLnVu3@r1hxY7;vqzU^u~za?Cb>d@Upd^Lnj{F!Ucg%0Y}(3A8>V&E)K~1fn&|=qUk;o@4JLt"
    b"ay>TsKg!mW<n>Z&0SpEaZ#T^M(Hcqy(s}Ak}<H#Ze%nSLE$6<nziE;0n1kIe1JkIcQ^5k2w*IFoE63=xnhzd;;!|(oGz$1eM_d7{0"
    b"_sBlxeR}sdyA@*@oJCEB6-*%s-G1?OYyP_^CC~3E1-k1mF=%R-NxWCmyODCJb=j4e8TlDpr$};%&4~xE(%F2&ywwAp#MY!jG%l>bz"
    b"?U(OcZ35;*a6Y_7~S2imc{@$5t-B`e!ljCHMkt{uj|$;plhA^+cm+r;DJbPlMULg^RSgAO8)&M@sO*Y*PJ7c+N4<vqe#|DyyDEe}o"
    b"*fPj0RVW<EO9V}<-NwD>&y|w0|{iguv2BY!wTKJ2yt{YR<|9$?ZrzQTZY_L>`Mziaf;&N-<=+JL4uP{-*76+SfpX2#6tI<Z_M_AdW"
    b"6d+N+Q#XAji|cI}Q&5X6mCFEa#?Gq<&Q}aC6bRAmlf0nqXN2NUqL~)E6FWv4AR{AbmngS*<DR2XwG2wZCs>7I?;c<}puV1#sA&nfN"
    b"qMCG8X<E<8wEBw3ZgzZ`r!cvmXaYE9KLqyrLbZ^4hrQ<+Fu0a5(48;^hu<T&XR!r=6M{Gr3<-`Nedt1W!~Wt6{{NwiVKGEr<8jM0s"
    b"DQm`?Ctb0%R`GPQO!W(vQ&m?u50aCPz|<tNqgkfDGn7c|b_4=!$j*DN*DSGb02-+*9_RL<6w#|4qCk#LnmggEAd_^2X0gWGi0pZ@o"
    b"@P!Xaq!p7(ZA9J5T|c=4<oYT^1AG71ZJSRz#7ot{JRYheQ%YxVBvnh2VqWR|HYe9K&0$PERFT)r-fEs>vEl-E4G?`=SWofbWkn^MG"
    b"IDs_bsHhTI0c84_iaQry<IKKT^BsgiF)&X4-`1QXx@LWciGOCYL%HG}=v%OGP^l#*&;9<`7Z#;b&Xn~c|{HO9f2M|9p@<8~1WlJ1h"
    b"iMgdMe^=5jU)md#d6-GA#h{K4pr)=Ah3}anqbn0)GtatB+*EiLe*9Mp_S-yb*Q66<?o58>`wRfH8ep~qSuoDYVVfK?0l1prxNxL?>"
    b"V=*#btP4ZV*H@12zA<O;?zS#vDOSz%{)b|GWYfJGIyy~d7K7M+IFwGEldq*Ww^;V?1*Bl-Ckoi4p(xz*T2udheY_WXe_$SX8nw~${"
    b"0$$;xrQ5*kG8N3I-52U!?_49v8$MQQG0@`G(QKar}4b$$HBqZ(2v8z2y7olHO;WPq`*1L>1Rgf1dK<#MxgxQb{~TSHkX?E<5>K%QM"
    b"1Y>(Gn)3Dw45$c<jZN`!R+p_+BvLr}F-N?6haC$S7fmkpXR5tyZ_A4mLn#cs;Ih%z)7bPU9gz$2~>sOK$ux=gF7LeRu59c^5rt0U8"
    b"3L{-mP!QXD^+ONg8!2IsvA4KuU1P!8Em%~;Ne7LsUy7&zm?LDG66oDJBonmd5kqSnuuy?P3ZxLWGM29uL%r_&&NFDF1fvEdb94Eb*"
    b"<~<+6`$9A*4z783QgwGcA#?On`@w2K`?a>G6<8FRzJ)$AjPN&$OlDYUBajLPdD^6S(AcK5vS;0@g(ZgZZjC`3k!dv8JJDw59F!6&R"
    b"15zRB~_pZ;(pA+mlQNSm5~9tj71QQ88w}wMPzcHTP&UNjvg4IBp+?BzGNopK^ZBPn2_OSP(_|DiYd_iCT<mNH8u}up_8;{)gh?K@L"
    b"|kb()8X)VC@f@KdQQVV5L;;Vnv8yIN8vts|E|o02E(>pW~V5${?3bI7)xin6Ic9$Ti(~NZ&>l68m5^P#hy4H@C3Z(KKKE-;Bn>oe@"
    b"m`MRO?$jr=8jym{=$`hY+WGGx!~O*t?&5WwUqW5#{_WTw^fU7M-ULJV}W5N_`;0-|vj{akql^QQr(CQF*JQhDUz!`p+4ecr;zTDsW"
    b"vZ9<KN^}pc9TY*}Hojc(4OXhp;H!Wf$)u46;ryctN!ov<fY(F?0s&=55DDO;C^i!=raQXbKU_0*7fT^wRaX+xVkfPsmqsb6Ehg_j5"
    b"Pkbn-rRB#UXvuqo9zMSF?-AL75_<0;0)Ngsu$?2Yy2X>k<R4XE5`->$GbX@8{t}=Au6*B6WHL*>*k(nC?KESW^&~<Z5+W3bywyi8s"
    b"Ax;;M(vQmZ>2yxq6+Q!lxbO_CqxMj`c58lo+f?t3NEEmJ$XV^yN=hz`L2FFi}O}sF?XCItLT06n>`*-UY;_c->Bv!0yw6=ul|E4>`"
    b"7<RuWziQYbdLmVZI8|q84WNzn{`(;DfEw*d{liw3e6W6qDw5vTXIOFcljn&B+YzH>Cmsdr0(j1(pAwz@q;c&oRqYL=ZY8AViHMPXl"
    b"a15&9H!D`ZDQs-}E{SM~oFx=cCz4r;e54$s!@Um(^EvBx<gOO#3aKkRCd1%?iSV*H@QrY{5FV}kgn+>`Pb%2Eo=16X%0h677WL^7y"
    b"(eg+Yk1i^AiRi61l$6urkYIQFD;R!r08J|;9JvWxqV|#=ieR}J!1&5II=z9uRn6piB8LK=|xN>YLm<lK5793oOXEz9`_c7V+*6v@!"
    b"g5fBbwwVTg<9}}hY&QuO%Vpg?P!u>65GZF}R!NfTI!$~U)~2`PkkAF9sz3t(^N8p;3!B%xKzKc;xmVAUxaP}k+HRUOelO}OxAZS2T"
    b"s44$R(lIt0xwavRv206b-?z&8%?t%YfDoxFVM4wDQZSBQKaj5V%>MZ=I+!iS!#?oJ(rMC)k`t6w^n7AZZm!6DNK-Be3T>rjSVr1!`"
    b"JArYRUP`Nu&w$a9nGQxu+))5)HK%G2?r4dv5j`x1H?KgI1w38{zMC38gc_^MMwKmD`lGstt)=#-bD|1Amsm{5!@az4LnoY;b=csI5"
    b"n=TlH~$S=amyfIzSZ_a*8+pZ*o-gQ%XQ2zDk2U<lYb=8ltYm-7qbAfg@l{u0YAka}U$_s}u*@K>S1hYs<r_n6UUOb9!sDT)_3$~V5"
    b"CX6fi(9o?wp9>@GX5Y8?`XuNkOBMDimc%^`JB^`Xb42Q$H2qg6ose0yZI{w2`*UOn35JRUVoEwQQ$9#e{^HE^pi`sTl$PFCOZq>=w"
    b"+jZjjVGLTfn#Z>qg6sPJ6x)%hX&0K5!^yAmBS^Bgxv?yWxAx8DMlnYMc#w4kV5a9y>Hf7XgEKQ;%-doS3su5_DLATGY(J~GT%k_<2"
    b"dq^uwB@?7-b$<-TrRmuZ7N~is_7r$|B|#jBoGFP@y3uOE{TvTI+_r{moI)T9OG^B!tv^)U~@M$8hor74_vpr?5HX6hcCK64;E&^GL"
    b"0?ZyHc#oCK&#nLMT+`CoW~JS2GdlKcII-01B1}jf?QJSX!&|NT7>-70Chqk>;ku2g|vtcOS*%J6;;{pR3Dijz{w)@m-(C(f-GSgU+"
    b"^}I~`_!6MbjV8;QNVev_}aGJwo}Rtb2FBgAYEOqns44d3ZooQ<09psB>&+;xPRVm(h$QIC#ay5Nq2c^wHfE=vCqW_;hr9j5G0xQL$"
    b"qBfB|mzE2(2(%?u9Ps1_)pPL%PfgPJ5$KL83_r_@W|Ba}}okyDIt_A|1Y|Y1~)k7UQGCz-_nxDV8#hXmYz*-B@bJ_^mc9Y$qG5rSh"
    b"C;RWCp^E!d<(<jdYCXyisPa&x#S<9TVu!Dr@bQSgvOQJ4X%QSv8@lL^Tf%hJhCL)XA0-kZUG;=_^|7L%ac?ra-*<P!v~TT28Bf~Mi"
    b";8pcFbB)seA1##)d8r*mL6VH9#UuW{t-ecNQqd8nN!x5sk+we7$Di7lI<}*No7q+#sA^WlB|eW8CrB+uEfRRBqc?#g><5sNt{sNCM"
    b"X;@X29j;&(#Gq6)j_7>4hW8T1DBkXmoSOT0TrYq#u=s5LDQ(2c=d1A3*D3R=wsxdb2ZjDRAdhKNid!isbL^A44+=<y!4WyIYO&(WK"
    b"#j%zo_wGh;TDJ?n>YxMg7@L)YP~>(!~~pNihkc=Kl3grmy^uMQ1kQ>}Q+_wen5NWHbOJbU~hg9ZvW50kq55wqGCIh$VSKL~7!JD%6"
    b"~1y$<W9Sos50RKfE-wuN3PmT!Orld)t2+BipIc@`5n$>dn3ZnBk9IYgLI++&Qt`t#&Er)r*^*@gO5D_HY(TwL=BFq&{DH$h;$9Uz<"
    b"bb@%Xk)^92TG>gglc|nmd}sSb-<iGHc|yjQ(Gku5p-O8S$#W6JT$pHwb*?;IIVjxnQGR6eBle;p1%>UK&!OxtiN3){>S6(Sw2`q!y"
    b"4%Cbzv!^p1tARn)4P8H69`Xa7hZrNj$DGG_y<0Oa{eH1i|sT2<<dZ|;zqzU*`i~CN!0I2*H%qazC^7ZCgP>!gov49lwf7iBY6bW7T"
    b"}y$-hp|e^tmGVnG0s$*Y|R1sc#k1FN)gQkT=_yS|w0D)1W2u8C(R6IJ+FYB6m-_LMdmYm%hX2WNQr557{n0d@NZ@4f6Zeoi(ucQSe"
    b">H7c*T+9Fg8FG%RR4#r*(eJU6ai6EUh(aLAzRS~Bo;9@|3zfSrt^CB3e6T3geEFU?J8wLl$$p`7LWM8XQ%<UO087``d|MGrSXwW65"
    b"PI+QtvU)g)JJ<cv8i<QRQt)%*#YTk13*32?6aSb?D?kh(JE>Fc|E04tbf*1859resDzi@c4J?CdpvVCE(FdNv#`bG)!xyHl};lz3l"
    b"RmN0gv}tui60Vdfe?XC~mp5bV?Q-zwjdh-{j7!gAZP<}JIsRJW4J{;PS}IYv;j49_+>>9xzYt=&!e2XlTiOD37HIJb^W?Bx1p(5qK"
    b"wP447}{aVP~un8itMvt%x)-@Nb#+BW-Wu0$Lh*1b)KDXrkYkPQc_Sw)dVG~%`TL1-1uzjcbS9n$9iDf9=aK$k?2c+53I~y9T{1jJQ"
    b"f6|Ti~Ru-R_{(zK$e-Ns|w0fL-8b09WPKE}EoDaj9v+DBh+$$#hOGAc1R&v)R2oc0I~tQyW+4g*_-M&>$9Yh%6Aqz}qUr!THJYJD2"
    b"hG?4^5_ZBf>2S2L4wwMSKXkoHT#<9QK;90H`gw>%I)Qx!pY$vUVtH^Rk&5x^!4KL&R-KEaah+b5*Wq>YGy+|~|XE=KrjRu@ZD;L)6"
    b"}V4iMon;?N1-v|GQG;XmxABqIUqqUm9$me;H)0kZSLUykumYUa@mIxb9l&i`NHcKeV7BtqNZY5C$VE&TN4Fd!?`s?()hoeQW6uwA}"
    b"Z4(K;iA|LV6FwDv6kv20dj{7?J9b&u_s8^Q5sKYFvrV}@tIMp0&-R{|C|ptc*tidA^IIQY3+fcQAugLFM^piecDV(73~7!@=)wIfQ"
    b"~7COuw}DRjYD&)1{w55pIe${&L{_GhrKy3mge;^?0lfxJ9UtbvxOul<n=SHH=>Xz)bD!q8ly|-v`aiTWW%KrjCi_kh8zU_lIZWtb("
    b"?XiGk5X{?E3O4GU2d({YLYjBkhWceifG@vt2#ouII;xR|^R=YE9edsLSH<D6S0d+H=iz{!on^hT<<QVy^1;Q3tc!OU0h7IV5$($^k"
    b"XbEGsc1ZahQM0C3Rk0E4o}e8!{_5?Q^nV8kZ2APJ|`0@CmBeTe;tmbRRgj(dp|ZW;5WEty^uAra#{CerL|n@FmPaj;q<j{q_*YIxV"
    b"p*wwogP1?d8ab3CbW2OC<wakq!P{k26S<Xuk8hDCo+k58&T1__>^kUZ;9F&9;g)ZGTCef<}Q2R*FhlkugnaDu&P~Hqk$cdty%Bmxq"
    b"8s?R|0`K^35j>rPGWJ8GtL)fTEK)H+_UgdV9!e%4+(jH>m=7%w{D*%DdO?#Djs@W%XEqCffs{aehPcmJCkMuLa)<hu;TcAme-=;N`"
    b"sGK_y`kuTh#4pv$c#x>Mn0%s1k1Csa0KMifp<?B*Y8_B18Win;Lb4HQ9|dcGFn56f?rjo)W(@XL&czgAmRz}V7UOOQwn`+Z;_@WZ)"
    b"gfo;m+E2B7$%wI;N_en)X8rY71#`M3-7y+vcVv{Gz)+ylmcf<JocYI{Eo+TY95u)aKA~XI(Jee`tElcAj1j2Ga=-MEqQuqlXBH<*4"
    b"WXIigM_4dGBYj;-9MCa^JLYy%($n=A%CXTAx6s1T`xuf`t(oVPe_-Hn*K>ab<_)Wu92#bGBz<&ny|el~DFu&-q|JXhc3;9<uT&hoH"
    b"8n9!!H!5gdpL96g5b;U7!7XBlXlty8@7DfJ*q(3+JXeg=Em3)wDGepC`0rYKSbXMHP$;&@o^mmR-SCKHxpV%AM9B!WVpi*a?<UbZQ"
    b"-9<TMms#t0`{2Tdk)Xy0g%6Z#<ydxnRDaAppskg=wNmQ;r7~yK!W=LB3arP8YjZFBS@d08y9Yl2zzJBIb@tB<D~CNFqVcRc%f2}Kc"
    b"V}b*$8t?o4N}XGU;3AvT>xMwQ*k$4dh4|6&@&_;GNT%v#33D`I9%Lx|KU8l>hqDsNwgHNxT|U<*KSP13gJl<Z%0>n7z5~aU%1=jC%"
    b"_X2E1<*d2DV_%q#5s%>Yp1_WVSMKTCaEzk$?>}2+>sjjVn$P7(+5>RPoUm58;z5w2&x#N(!t1p$NohqDW3M#TEjbY~FJW7m@X9N<>"
    b"u0T3!K56xfT6!YHq<X+2b32-zPBD!i)toB!Dg<_GEGi#)4`_TXn4_%oSZadM%?CeK~(QjGpaweOnWbgDf6>~MGiuy)DOh5pwO`X5;"
    b"BlnI;{3H6_CSxWF@Y=^v33@tn26wu@^1OXGix!^`P9po9+MVq;lGV;Zt?#09r;eto*jbm<-whJBn{@d9>nVF*a`%ss{Yl_zP4QV5!"
    b"TkXf}&}YfuciQgcR+Rsvf*pk`o>zZL*uyh@gSj`=*b)1LL#j6CL&i7>9+{O0L;JFk)*|=N^j!jPc+R$f17&<00S`y_GL5t3ZG4i>T"
    b"96O@H0pm*Mup;i4?9YlvA=WPC{8S_q`vX$((gpS{6{uXr$BOuKC-{Dwv~!f;c|O{SUxXe;704lg49zd5|H^CV!WDD2r|@{4UqcvJz"
    b"UvDqQ8*xTQ6&*$Oqp^%7j8DV*6N^jrrp!wB?8hO--O6B7gAz^}j%J^SZ0M_w{~+t<LUKqixT%=a2FlM4>rWmE%=4S!Y^$iS{E?BHn"
    b"y{-p7*)iTG8<FmQV3ISSYMYb4hgOBhK~jfPD@#`CW1mZU@L*6_e@rp*Hq8D6AsTusH=!DA#BDnGL3@)%(kLrnjRJwwD^+6lcd`o=!"
    b"eRcACoW__8bieq!sKj^XgMN98)CE%ROCSbcBeEz_8Fal}SMdA1P$#O7w9UCyF6sw!>ybahhzKTzJtBrg5!6|4|+!f0-!DeMIo%%~W"
    b"Ht5iu-sY)xrywd}8a_d+d8mb~QnE|P;$lbtu<|QDdl9gx*E@%hAjoukjyp?KFx+)-|1A*ZQmY!F4z2N!-K+K__%!+Lt3~N{kmDJ);"
    b"8>(u$pX-GGpizTVd_RN2!4nsB3)?&Vx;Fob*~O)Z`c_zND3_pUMJL8UKgV+BsVyi;dIU8ii9OvetVE9gkf~++fD!q_dFLmzswW85G"
    b";R`#<%teU%aQrMZ&&~a9C+(d`wyE{91#rIi>_#&7gFk+T#_lCfX^d%~$TifUdSr`x{k0kMkzswoNlW##8EH%AA0}uyI!2`AXF`y!%"
    b"jO*hEzp6GlmMEG(yT31L2keFJNC=Jl3U7bzYNY;A8J5w1~vQ0oAFG&rVUVSw>qEOK|<jecMtV4Av&WxW<4-o$^7pX?_v*)J5;{G<K"
    b"!m;(Pp--Z5&sRiZfx$c7G?dr^`PSuzk7MM5K1A%f{5WNOVE~2xaq~zc0qcp=K=6FUD6%la>qmLw?!~Sesh#nhMZR>B4_b78X)+KHp"
    b"D<$P{kGp@<(?(rVd41N}1Q=0BDbbi-Z0<SyI?w`fO?htouok;FsOlUgv#b30Y;tM><~>Lc09`esM<S`=#k>?^$%0|m2$s*Wl_TtuH"
    b"Qsi;+Z}>yBI4u@mlrK1(B%%NhKup)C^~1=HRezaQyiL{5oQ3Vh2fS`w=68zD@s<;=jm4=Vxz*&#*Q`97)7Vv+m+ykG{ThVPJs}Q42"
    b"1r;N{e{c1(#Nmb!b9lN<|@=E14v}KffhGoMou*yUT3yb*tn#s#z0JDu$}%3uIGsL21%8)Y1-IAEJaChTPx&7fP?--2cFm4Rl=GCFs"
    b"iKHLajLW%suTg3S@oY#a6vUNeyL9@`Y;S8xbBB{U)2LxO_1V8kMf#)w2{q=Yypsw{Uc6FA#5YTt6TR$no400ZiGrgoF)$<@=a1Y~~"
    b"khHH;}Is>FffBnW@Vz#c4FkNzds#UNUpjrok3fk8qFhH{eL=MKYpo>jS**lb{Wo&;L74t#4LZ9k_Y$J$!u|rt~l6oXNjoNeKvmMce"
    b"yL6eDWQLm$^Y@_nV9T}$1>{gk)}7sfLCoa+g~Sw`?Ad`HRv)7@z`$!(3YJ-za}PB*gL$Ki>Ocs`(8@nX69`Ejf7k#|Y!~u2S(%xM)"
    b"s(}TR=*n%N*){Wmyx|zXq{!zi_Jdyf7Tg0JL&WkR0Gp<gUQYvSAO8O3MRt)+!aznXoAyz4zcc<{acK7K9W|$|6?M4-9YU%0)NqKlj"
    b"iy=Lu>AKU<TJ`Kp(7g_7l6Zk+eRGBx%3SLZX<(ieHz7*n@jb4eR}50%>L%>Y)1|tDKG?PZbHzZp>D_lvrN{yuhdBjYj{C$o~|eZmX"
    b"8ON@ggn!o)H%uE~}5!j#c&zMTlmV=3W=luf)goFy3vxx`|41yNU!o4)JuIwcs_?vqAi-odKC=-N9xOzk;Qe?f*EoXCe`tc*2$mG2M"
    b"};5@e-PS4>@J~k+qQ^zMYQfno%P+lSSGusnUus@ywqp}PZ93X!e;N*ht+n&`I_Hs3`3YIA>9dB+3Ge6hk@86c}NO0ZGH%KlGIE6`8"
    b"-N5fryNI|qbqo&XKGRE=NxCQt&mVeS=2GZh9S_@we#!fitrL*vdU1E2wj|1KTd9j5Zl)eB^@{b02y?|i=0?_6Dg62T`0lcW=#ulGY"
    b"|p8*90>!?LCO%ss&@H~>dpH<#wHtNT)d!Ha0l|LBqxfg0P(b5wn!yN-dg=PH+8JA8p3gdL&G`e7UT}UVQD?w)0+K8vVU+p3;Qv~1l"
    b"zqb0+>;cS99czD@3PV&0wv^EU^*l(Xbp$o+Z86(ka*)MQ@JCG>MC4Z3a^%)mO_1lxj%K=4O|s{p+F+vgPAE#yw%M809k`8Nv};)CM"
    b"zFON%;KZ6|9a-!XzX_+8&(v4YqSS>NK?ee}LIxdpy|BgW(g>B;lmRZ8Td4$WvRm($pB2QU<yt183)z2`E%0kEuD5)0+-?B|$6F1TS"
    b"|ucFg5H%QqdjYeWEn4UKP6Sqp}-J3yCXTM|UiJ?Y+(_A6X=jD#rafs36i5{~*g_egrLLvWUP)<CZixQcz;-EU$Q5q%Ls~ZAieg_VU"
    b"w+XW86PqIW)CEC8ur!ejG2`*tap(1$#fh*jk>lj7dVK&F3XnPh$k!X_fJO?xWi^g3;~Pb*876yua61upL1D=u`+1~;t%~b6VbCw7?"
    b"YBeE<UO~;kMFA^c+(1&`(t@`I_CX$x`RJBj!afg<fnr4xDJd^z`#TFk#pqj&-brTrOv_z0XM?YZxC~>j3*g)OL+X@9Kfo&y5V=9s$"
    b"JGCm{FVsDwQ~5gmJz*YSfC+3eaw+2h%A#B|w!Vr*2WJP96VX*9m6JuMx6J2#vp(#GdLeziSANNp<qz@dmU+*01#eFBTKYL%QRw!&%"
    b"MBNwtat$a&kyky&<}?mTa^fG-5E6oD`6?Hwwy_E8WKtLP+7#lj4{ryWy0x}e>>MPZo{nls4f_Z>D+!yZUPr}2oO3aEv{4dn=ZJ!D6"
    b"53J;ks%i7c*<Q>M5fX(~ycL)L4+BWa_|M|dS^|3OS3j`83jjg*B?<9sf+H8u^A#xZWCr1rbb&=3iBu0ekt0S$c$IGKbSy{}G<I}mN"
    b"GK~_}ZfhNRE8pi3g2zCTp>3ATGP89Z?g|=YH%r=R7;p_3i&cr-HR4`T*Pi4!3HSAo)OU6({%J7wM#bNTmilv><d9cn2o(OXoPj?D6"
    b"*02y&QQ`v`;Uw3z*ad-WZQX6Ov3J7U#oN5k;zf;sxg*-)Mpoc!>G+fd0%mMlGCmRH@rC0RE>)RW#(nk2}x2y=$=BwKh4J(7N&Gvn!"
    b"v)3^5ZqSfAa=qc$)|ZAW4=Q$kP3fXb#7$;Qum*nC^3?cT4`wi-C&!DVX2p&Ch&eRHNR>t9-0lVj>y%$LAxOiQ`t$z)vUcicsrJ|J9"
    b"BnR;LPRyM)YTqYy%Zx6gXi%@%S`6v?}|*oMk@tVBI_Tz;pfb6jKdwf7xTYJ=>xS=J;(_Jp&qCu*(AXB%#QL0*wj8BzD`lZ0<1AW+b"
    b"2!+^0Ih~q=$t_E#m8LAPefy>@(W-~y^3E%<y+*tBLUbOMW(~aXnA10AA9LwK(-6R5M)XhpDAw{dM=RU~e++yao1Yj@UXHj@x4oSDR"
    b">`vtO#_>(t=mty_@6WC~?mBc}r$o&W%qyO=Gq_Mm9MOo&;0(%>aNW!X?v>Na1!sj!7Ngs@1q)v&s#&j;ibwT)^z~3S=!DyFFFC#HR"
    b"9h<>g}ij}sLcpNAG{AoX|XDaLDZ|9mG1kRJ9^4X(n()UZ<Gf2wcq`B)-jS7zsF1&;XE{diTOPVH7)=tNKUy`?dw_h^f!@1ff0o>FU"
    b"7RODXgU(;`~z`d>Ln+y~+JUDhq*LKL6E;C;X641wUNhOTb6ei;RtwKy$Lh;DC~Sr7N#t{hurc>tl{KP7xiA31<BC5nse`baxy@wB6"
    b"MUorjADk@lhH!%ZLQ?bNZ|f8{Z-In5|x)q^8NeOjuJ(o&u9zP3J&W@%4}5g?L=dEzN3oY<Fqv=G`RR?k6x#$EDk<8SoRQ)UYM%5V@"
    b"ChTw_3>Uq`nR%)d2#^*eR=psA-Hk9}YoSZhFu2jvw`CB_OG>A`B57(o$Yx-*Kz4lNe{qcQ3k1t4or0`}HfEfiF7<dYEtbsIzFNU8F"
    b"Gkk^OV*IDfKR8QzP2UatCSaz$DEIX)H(vL3!7AR044I~oQ_>k<Qj=YbrDTiP62@l3Z%^Ox*AeGV8fk*BE0}JIw}C4;FI|7`3<`8lO"
    b"2;a;QzJydT3e$RDQi57c%73UFA7C7%o&WpgFTU*{}kI7L0kp(R@KBMt{!NqF%l%M$;I8Q$@016>uluL-rUS0H22KRp`(g<x;qY>I>"
    b"S?o2WGk5HE-nr6&P{5z|XfcvJ)BRjsazMqgt{X72zpHKCfd)v7U>}4M>b@AX%spYg}luo&Rid=MdDqtw;w-r67{_EG<_Yj<0P{5PE"
    b"-ZMo{ty*nJxuMmydzYi3_?{WZD>MEX#75P9U8TaaLvy(_F89uHm?xkTif8v(<LJ>2el0dcnSe=|RcS#4urTijC6Hvsx-Aq)Z~)zSB"
    b"w=&>=71=6#izvQhRf0OE)-MGJL?~wX@#_D}GTmlbe`qwX(CZXHODBtqWMa^gg-#^N<DAJK`+&Te|yl}Mx$VM#UqB2Wzb=_uLy9VJB"
    b"?-ybO8V;conO1E4_*v{}USYgk%3g*xp$C*ofx>L`5~E&q#EkvoD^j6%8rGHAYS5MtV5q}26c2FyaqOEaL-=g9!aPt;Bzm+ok@i_OZ"
    b"LWCr6@g`9D#s8!0m)A#WZbQ&?DZ}WN^q<-LL^cV@3|YuxKw~M!>pCwb&*oTFahOIY8-pL&d0SPG+Z=e?z0~@wQwZ%CQ!+=uaBVn!0"
    b"|#AZ0lEGfS^j79A{*n8gg^NU!xaxhpiqj%hx8yHH;x~@p21K9mP60P@n5F#C5RagkLaMUuu3rXRu9K^>;Z!0QnVz`YZBOM`rZYJ$s"
    b"@$$8v!}AsYFcfWJtqw#2Ab9y;`aNlZxe+66TwW8Ff29uL~}vG!qUBzojD``jK8SQxF|^f5mx4hKiXR{Xn1wQo}LaX6<?LfzsGkEQ<"
    b">-rU*-tn08eLcqEC#{J9n)tVTXoeUO`oQ9v;Lm@`Mn=7A*_ett_CQi%I#%Qs-9hv_r=&w>KVFV5S(Rhgvq&tRUnM!|CxgIlkc>nAn"
    b"d8_6Cmc2=7z<4G)D94d%3WaQ-HO{KJmdpGLZyVfscWO}+G=2ZC74eG;u^98)Ou!fg>O&>8P)t~U@xs;D7M9GphnRSZGF?hzP5HG+V"
    b"3MiN5fFyN%j%YjXZ`}XDbX(V&!fuYBjjWFqX9u{vSV4EUliRD!RnRtHagZ<@7nt}-`)P6F+~~Rxzyr|w8Q{}cR~R<g7jr(bjs4Gpe"
    b"CHdq+#Kn45m_9?(V*Ac@RHJJkDu-sIhp80#B%n?6B1wYZtOIxr=`*rJqn6V<vOc5rBNkzoaiAxgPEvapsH}s)o{s@h>@<Mf@p=$iD"
    b"Q!1+@o!2&rhx^>l`^g;^Ex=Lg_(mlu&$B;SOh`K%%BL2J1tulP~*dU<3Qi@MV*s#2N4Vzfvb)oWx)R2|+r3V;*IE>?;I(+-k+tp}V"
    b"X!BZA>M#{iz$<@qyQaVvo##o%o8ch}0T7lURsE%}(CT68O9L1NiZIQJrCS}nwXoLS;V`6~s#7hQxWOeF6Uq>!tKVW?1pwSRsu!7KG"
    b"6bO@iYyIeBv8Yg&jK~gRCcbaE?CA~0FEN;T?vM>0{r);P6IH0_?M_6rp#LDl>15F9_#-Vw9QObz+$xF@aPN`~I@8t`Lq?gKM%MqQd"
    b"6-zW#*Zc$jQ#2!)RhrjmC`xsI*QWAIXavWd==xP-{}8{wBh{2StTWSub)f$Q@n)u2yd`myNmE5Lmbn@3`1U^i$RfEllZ3CEzzKpXs"
    b"2$azJO?~%!)bueLEM5@qWl>3dHM!sbmjqk00$Z)owWPH$!*~EaOGwn}I%1NO`ny%t{Gj-Qxw>{(7yQ+y<|8{dDfAutUn$WGIZNvPE"
    b"{P<tW@Vj#nFvyuh&CwEV%=vjHV5Pk8JUYG8CV%ZA%r1B<EnC~GIqNDei+|7@&fwKd?aavb|xMY+TZCm2;?nU9_?RhyjFaifP9V^S)"
    b"uVz$K+4?WFQnxk&JcQbZ0=F^W%xXfyHNixWK!G&WW%EkqSI9bL_&6d9J9x)sVx&8MDM6tL{Rk11tSUL4&faZYaMhYm9RrHX0gtb#*"
    b"2rWR+tV|T-06p>+0KPF@Sg)<TorT?K^g;G`4+$4OMc223nFb3>*1DsTwa|l2ICkfuT#)M}#Cx$TQE^_mCpgUI9FG8hK{*V*^<rcxh"
    b"`-;F-8D=f^O0f3cN8R6Nd+z23V3@=p+$0rrbR1!u+b6zFy;M4$ggooKB4+2wz1-{&Y1eX!55Pp^!44y*oROQwOMwQZ>@W<2v5Ceot"
    b"ZX<ARu0YR>IKt`3yX(q2;{)53^Ag72@;P%H{>nUs;EYO@BgxLg2XxVTS`*#z-!7t<7rjfiudFB=udFAOs3!^?AUV*I7^9v^lq*5Xm"
    b"i6pRyG*XFox}tAvcbcSTc8M~taKBqL0gloWubGBogQsCf9M?gHNV7Ey*O4k)%<FLUpW%TW|Pho}K_BZb4Ou%;}-?dv7XGx!h~z!b9"
    b"M2vJi`Vg}4UH=<5P6bUBM#M{Re(I)MQQBrA~@@xs8xmcVF&e!OVy*1z7lKyf5^)d5`M<8do>B_;s?D<_}>myhNJ;I`^<=Dbl+N>)i"
    b";aYMF%<~d=y*xyug*P}V@)9A<uD8lT7#p%atBqYn>V#gip2G`;XeS6j+fgRG62~mcrb^Rx8&@5F`9Ch^urqI2pD{~lqGXu%0DzYkh"
    b"Mf)W>2ARFxJi`(Z##GVox?-Z<z1?@{52`NjuD$UAAK4En+2ePtw?&?;<*(mItzcKz5aVT#5OKQ+k<dSce+9F)1JIId>y>suI~+&7J"
    b"wB)Qv2bQYwOjE(q!`*YfJ5khB?QH#clU9Gh7IOpoVKUPu|Z24@|zY8L)Gb-LSaF8T2eOitqN45RXl*X#tQZ!q17W%{BEU&@1<0_T;"
    b"$}W$&oNSN53{gDiG7i-@<C#l2P&;j*#~`G!}emM{4j8?QcLaLz4k83AT6>2PDbULOKs?y~!qKTHi}6PdC>+T+lq(QE(PCja|Ne9Xb"
    b"%WrJ=+4Y022NKJ0vqh@~|0K)~8Xu%kG)*U<VBpz%~@#{4eJ-tfd=?B>aY+fb8cQ+oLyC0!Cq#bffht%$xWI8*Zqlo`mlPqMQ(WFl4"
    b"W-_A#I8CmbIYPcUNRB}>W(U4<YLg394_tSmPTLv_UoL5c7vjVQ=dBs|0PC^XHon!Ct>;9sYT)u`y5*z1>&Mkj=umtK7qi;--fJ%DS"
    b"Rl2b@J>6>6a4G+t0-YG^HkrPi~@j!S5C+4AAV#ypqovRVvL3b2+4}|f6e(!JxeapO$o=bosvM&`4VummdsSZ1mA_#;)z@b#@>CI{o"
    b")DTMpoS1#(h>e;X*a(fDcMevJzRIwFa&5O(e(XKDH%R?~dt;G8L`G-Fd!9(4V3oFy05}7l|+}%)o{DJ@=@@KL~uW*Ni%DDrJMC^fI"
    b"*`1cq}J2N`|vT1Hrc(OBFmkPXKXYjt1A-F}$4m*$@(!Ov|hkCTAlT5-R4Vtn=l3EeSyk2IpmCKZwXSeAXt`toAh@O$5cKgIOjGyHs"
    b"qGoHQCB&`ISr^t!_7q*ia0b=88wI<YernG@zy(equ2x>2gE^s20HQepAF;WnHU@CI2F6j%J0lDm?wSN|A!$|ZC*W8<s^;RbyxMC8x"
    b"M?7?eTDyydUhnkeE8qNLY5RAB&+5^wG?kkQR1zr?6$iOVJYPsJX})iN@w2<xWp}Uys<e{_*8p0&3i7~SJms65S~pt&g6D>33b6Sr-"
    b"8)KQD)=ST@dE_a6vMk+MR~LuIuEwv(?XpRV<z1!LJ}h*4!5|GYV*1gF?y}9nu?bXO^*9RxKe&`0m@WU;|pdg*uJ7!30cBMtjrUbFw"
    b"g^jx&b0N!K_u<&Y@i7jO_mCf(d#~HZfpRnEy~zEd;}!lWL(@Py=O)1OpAe1W=bJ8GsgI@Be>}NNFZxsP$*yvK1KiM}aBPb-5V~Mx+"
    b"@7OoshO#RVt3=srN2`=ULwPz%{2<I7{?I|1}BJciB!!=Sci#0y?xw|iB*Wk3oOPWUu6@G4vP{tv8JXe(&!x%9x8|7`620d#0-Dk6&"
    b"#?JM;yp4x%U!t!2E@w4_43!^}3(<DPvI1!rN>6(RzTW80iB(MF7g;uQwtSG^wcZyP(w!G`^)O!h0WG-RM7TY#%D0K0EKtp|phhZ~n"
    b"NBI$Lg3Bn|PwD?D@rRb;Y~`RA^L2H1IFq*qd{x4~Mx<IgmWzUR`PWBm!<!9DuB*@e;&Hg5(L&TUEX=9_3-B76Psy0lIz^1b$S;x}C"
    b"!(`eK2a1U$mGgXDPK0TR!+Brua)P3Vvvli6%36~!0R<|O0ABHL1qPT$|w9L?is7vD#Nxm@MrPtl(-aJ;jN(ia?IlSRu1<vY)@Nbc~"
    b"gC~&yTo^w=myXifV#3!$Af(IQH1nG>z=!VEK2_r=56<+!q_%=}Fa}CB;8EHa)y#xZ^`u4#=!4(CPC?Dsq|%3L=;?OS$cc<*1OB#d`"
    b"4>Ss-I;d1iKS98eElR(|R~q$DdY0^b^gAE9r{BUT{3QzMPDjI!ASrN~e~lq+h^KWVyOC|<4~1x5y$%(ApBI(ax}uO{;wHib|!a8i^"
    b"IDji(D_4vEnb_nKk%2-=8+sk$AiY$kW7DrYQ@B9k`ADe9%19gk?FK6z`tYjOC_kI`R=vo8eU9iQqiFzTJvy}Ptc$8K7=rK=GKVER>"
    b"$nK}uwq0<CsiixE#A3uuflM^S;?ez#^sZllq33S?+P93B<we{Y4-%;dBCk!%7uxrJ!-iuchH(gzvOA0KksT*vPE5xj|L$15>kLlWi"
    b"JE^0T_BD6WYKKO4+_knaZBOa+Jy%@4Gw4f6)Pj3u=5gcdJ7zn{hE4nE!w+EwT5>HqD#0Vn_mJpBA~VHM(<J<APcA+%y?TDD=3Yt{N"
    b"g(<c(xM|J_eD5-12?031YKgnoDR(^>S)45bw2{t06%5Qau0wIJbdq!H(iF00H2c2FI<O0RR91edm%b6c;-%0{{R300dcD"
)
EXC = {
    "E6": [
        ("", 1),
        ("343243543245", 2),
        ("14", 2),
        ("131431245431243565432456", 3),
        ("13", 3),
        ("1356", 3),
        ("343245", 4),
        ("1436", 4),
        ("1432", 5),
        ("123154654234", 6),
        ("3425", 6),
        ("12342346542345", 6),
        ("1325", 6),
        ("13432456", 9),
        ("146235", 12),
        ("1", 2),
        ("146", 2),
        ("1343243543245", 4),
        ("143", 4),
        ("132", 6),
        ("13256", 6),
        ("14635", 6),
        ("13425", 8),
        ("14326", 10),
        ("1425423", 12),
    ],
    "E7": [
        ("", 1),
        ("767567456724567345672456345243", 2),
        ("545245345243", 2),
        ("75", 2),
        ("7523", 2),
        ("76", 3),
        ("656456243456245313452431", 3),
        ("7642", 3),
        ("545243", 4),
        ("7562", 4),
        ("75452453452431", 4),
        ("7675645245345243", 4),
        ("7563", 4),
        ("7654", 5),
        ("76545245345243", 6),
        ("5423", 6),
        ("123154654234", 6),
        ("7641", 6),
        ("7675645243", 6),
        ("12342346542345", 6),
        ("752641", 6),
        ("765431", 7),
        ("752341", 8),
        ("34234765", 8),
        ("65452431", 9),
        ("765423", 10),
        ("756231", 12),
        ("75452431", 12),
        ("641532", 12),
        ("764231", 15),
        ("000000000", 2),
        ("7", 2),
        ("752", 2),
        ("7545245345243", 2),
        ("753", 2),
        ("4235423465423457654234560", 6),
        ("000", 6),
        ("34235423465423450", 6),
        ("542654234765423143500", 4),
        ("6545245345243", 4),
        ("756", 4),
        ("7545243", 4),
        ("75623", 4),
        ("765452453452431", 10),
        ("764", 6),
        ("75231", 6),
        ("7656456243456245313452431", 6),
        ("75423", 6),
        ("76421", 6),
        ("75264", 6),
        ("75364", 6),
        ("420", 14),
        ("65423", 8),
        ("42542365420", 8),
        ("0", 18),
        ("75641", 10),
        ("3423465", 12),
        ("75631", 12),
        ("65420", 12),
        ("2423542765431", 30),
    ],
    "E8": [
        ("", 1),
        ("000000000000000", 2),
        ("234234542345", 2),
        ("16", 2),
        ("234234542345654234567654234567", 2),
        ("23142314542345654234576548760000", 4),
        ("2357", 2),
        ("67", 3),
        ("123456712345671234567123456712345671234567123456712345670", 6),
        ("0000000000", 3),
        ("00000", 6),
        ("123431542345654231435465", 3),
        ("314315423143546576000", 6),
        ("2478", 3),
        ("001314234542345654234567654876", 6),
        ("242345", 4),
        ("1234561234561234561234561231431765423143542654876500", 4),
        ("2342346576542345", 4),
        ("3768", 4),
        ("12342345423457", 4),
        ("123456000", 8),
        ("143768", 4),
        ("3546", 5),
        ("2342345423456542345676540", 10),
        ("000000", 5),
        ("000", 10),
        ("23423454234587", 6),
        ("5423", 6),
        ("231423154316542314354265476500", 6),
        ("1457", 6),
        ("23423454234567", 6),
        ("234500", 12),
        ("342354231456", 6),
        ("4354234565423456765423456787654231435426543178", 6),
        ("23423454231456", 6),
        ("254387", 6),
        ("231578", 6),
        ("2546542347", 6),
        ("5465423765423876542314", 12),
        ("142657", 6),
        ("254687", 7),
        ("34235436540", 14),
        ("235468", 8),
        ("24234567", 8),
        ("343542365423143542654376540", 8),
        ("31425426", 9),
        ("234234540", 18),
        ("13423143546500", 9),
        ("2343540", 18),
        ("126578", 10),
        ("235476", 10),
        ("43540", 20),
        ("34234578", 12),
        ("131454365423143542765423143542654376540", 12),
        ("1234231435423456540", 12),
        ("123142542346540", 12),
        ("142365", 12),
        ("12314231435436540", 12),
        ("123576", 12),
        ("12342548", 12),
        ("340", 24),
        ("318765", 15),
        ("2423542346542376540", 30),
        ("00", 15),
        ("0", 30),
        ("3", 2),
        ("123456712345671234567123456712345671234567123456712345671234567", 2),
        ("168", 2),
        ("2342345423457", 2),
        ("143", 4),
        ("2342345423456542345676542345678", 4),
        ("2342345423456", 4),
        ("3542348", 4),
        ("242345423143565423456765423143567", 4),
        ("234542345768765423456", 4),
        ("12548", 4),
        ("142", 6),
        ("2342345423456542345676542314567", 6),
        ("3143154231456542314354268", 6),
        ("123423542314654234567", 6),
        ("23158", 6),
        ("54237", 6),
        ("31658", 6),
        ("23423145426542314354657", 6),
        ("1231423542314354654234567", 6),
        ("1234265423458", 6),
        ("25476", 6),
        ("234234542314568", 6),
        ("23154", 8),
        ("234234542345768", 8),
        ("23565423476542314", 8),
        ("1436587", 8),
        ("12546", 10),
        ("123423465423457", 10),
        ("234234542314587", 12),
        ("4254231", 12),
        ("42376", 12),
        ("23423457654234568", 12),
        ("142542378", 12),
        ("6542378", 12),
        ("1423658", 12),
        ("42543165765", 12),
        ("1246587", 14),
        ("314254267", 14),
        ("315423468", 18),
        ("2654317", 18),
        ("1423687", 20),
        ("254234768", 20),
        ("4231578", 24),
        ("43542345687", 24),
        ("2316587", 30),
        ("2423165423457", 30),
    ],
    "F4": [
        ("", 1),
        ("000000", 2),
        ("2323", 2),
        ("21", 3),
        ("0232343", 6),
        ("000", 4),
        ("43", 3),
        ("1213230", 6),
        ("0000", 3),
        ("00", 6),
        ("0", 12),
        ("1", 2),
        ("232343234", 2),
        ("143", 6),
        ("432", 6),
        ("23213", 4),
        ("3", 2),
        ("121321323", 2),
        ("214", 6),
        ("321", 6),
        ("24323", 4),
        ("13", 2),
        ("32", 4),
        ("00023", 4),
        ("023", 8),
    ],
    "H3": [
        ("", 1),
        ("1", 2),
        ("12", 5),
        ("13", 2),
        ("23", 3),
        ("123", 10),
        ("1212", 5),
        ("12123", 6),
        ("121232123", 10),
        ("121213212132123", 2),
    ],
    "H4": [
        ("", 1),
        ("1", 2),
        ("12", 5),
        ("13", 2),
        ("23", 3),
        ("123", 10),
        ("124", 10),
        ("134", 6),
        ("243", 4),
        ("1212", 5),
        ("0", 30),
        ("12123", 6),
        ("12124", 10),
        ("120", 20),
        ("12320", 15),
        ("123123123", 10),
        ("1231230", 12),
        ("321231230", 10),
        ("31231231230", 10),
        ("123123123123123", 2),
        ("1231231231230", 10),
        ("0000", 15),
        ("121213212134320", 20),
        ("12121321213214320", 6),
        ("1212320000", 6),
        ("123212132123432121320", 5),
        ("12312312312123432121320", 5),
        ("0000000", 30),
        ("000012312312312432", 4),
        ("000000000", 10),
        ("12312312312312343212132123432121320", 10),
        ("0000000000", 3),
        ("000000000000", 5),
        ("000000000000000", 2),
    ],
}

def root_action(kind):
    r = int(kind[1])
    sz = {"E6": 72, "E7": 126, "E8": 240, "F4": 48, "H3": 30, "H4": 120}[kind]
    edges = [(i, i + 1) for i in range(r - 1)]
    if kind[0] == "E":
        edges = [(0, 2), (1, 3)] + [(i, i + 1) for i in range(2, r - 1)]
    root = [tuple(int(i == j) if k == 0 else 0 for j in range(r) for k in range(2)) for i in range(r)]
    lookup = {p: i for i, p in enumerate(root)}
    maps = [[] for i in range(r)]
    for v in root:
        for i in range(r):
            a, b = -v[2 * i], -v[2 * i + 1]
            for j, k in edges:
                if i != j and i != k:
                    continue
                h = j + k - i
                u, t = v[2 * h:2 * h + 2]
                if kind[0] == "H" and (j, k) == (0, 1):
                    u, t = t, u + t
                if kind == "F4" and (i, h) == (2, 1):
                    u, t = 2 * u, 2 * t
                a, b = a + u, b + t
            z = v[:2 * i] + (a, b) + v[2 * i + 2:]
            if z not in lookup:
                lookup[z] = len(root)
                root.append(z)
                need(len(root) <= sz, "root system bound")
            maps[i].append(lookup[z])
    need(len(root) == sz, "root system size")
    return [bytes(v) for v in maps]


def compose(a, b):
    return b.translate(a + bytes(256 - len(a)))


def conjugate(x, y, xi):
    return compose(x, compose(y, xi))


def exc(kind):
    maps = root_action(kind)
    base = bytes(range(len(maps[0])))
    cox = list(range(len(maps)))
    if kind == "E7":
        cox.reverse()
    cert = []
    for w, declared in EXC[kind]:
        x = base
        for sym in w:
            for j in (cox if sym == "0" else [int(sym) - 1]):
                x = compose(x, maps[j])
        powers = [base]
        g = x
        while g != base:
            powers.append(g)
            need(len(powers) <= declared, "Carter order bound")
            g = compose(g, x)
        need(len(powers) == declared, "Carter order")
        powers.append(base)
        d = next(i for i in range(1, declared + 1) if all(compose(powers[i], s) == compose(s, powers[i])
                                                            for s in maps))
        primes = [p for p in range(2, d + 1) if d % p == 0 and all(p % k for k in range(2, p))]
        tests = [powers[d // p] for p in primes]
        seen = {x}
        todo = [x]
        for z in todo:
            if all(compose(t, z) != compose(z, t) for t in tests):
                cert.append((d, z))
                break
            for s in maps:
                v = conjugate(s, z, s)
                if v not in seen:
                    seen.add(v)
                    todo.append(v)
            need(len(seen) <= 10000, "witness cap")
        else:
            raise ValueError("CHECK:no exceptional witness")
    sig = digest(b"".join(bytes([d]) + z for d, z in cert))
    return len(cert), sig

def wr_action(m):
    d = list(itertools.product(range(m), range(2)))
    els = list(itertools.product(d, d, range(2)))
    ix = {g: i for i, g in enumerate(els)}
    def dp(a, b):
        return ((a[0] + (-1) ** a[1] * b[0]) % m, a[1] ^ b[1])
    def mul(g, h):
        a, b, i = g
        s, t, j = h
        if i:
            s, t = t, s
        return dp(a, s), dp(b, t), i ^ j
    def inv(g):
        a, b, i = g
        ai, bi = [((-(-1) ** u[1] * u[0]) % m, u[1]) for u in (a, b)]
        return (bi, ai, i) if i else (ai, bi, i)
    def act(x):
        g = els[x]
        v = inv(g)
        return [ix[mul(mul(g, h), v)] for h in els]
    gens = [ix[((1, 0), (0, 0), 0)], ix[((0, 1), (0, 0), 0)], ix[((0, 0), (0, 0), 1)]]
    return len(els), gens, act


def signed(n, even):
    els = []
    for p in itertools.permutations(range(n)):
        for sign in itertools.product(range(2), repeat=n):
            if even and sum(sign) % 2:
                continue
            h = [p[i] + sign[i] * n for i in range(n)]
            els.append(bytes(h + [(u + n) % (2 * n) for u in h]))
    idx = {p: i for i, p in enumerate(els)}
    base = bytes(range(2 * n))
    def act(x):
        h = els[x]
        hi = bytes(h.index(i) for i in base)
        return [idx[conjugate(h, z, hi)] for z in els]
    seeds = []
    for i in range(1, n):
        h = list(base)
        for j in (0, n):
            h[j], h[j + i] = h[j + i], h[j]
        seeds.append(idx[bytes(h)])
    h = list(base)
    for j in range(2 if even else 1):
        h[j], h[j + n] = h[j + n], h[j]
    seeds.append(idx[bytes(h)])
    return len(els), seeds, act


def signed_list():
    ans = []
    for even in (False, True):
        for n in range(3 if even else 2, 7):
            mat = matrix(*signed(n, even))
            need(all(verdict(r, i) for i, r in enumerate(mat)), "signed")
            ans.append((even, n, len(mat), signature(mat)))
    return ans
NFAIL = [
    (36, 10),
    (48, 15),
    (48, 16),
    (48, 17),
    (48, 18),
    (48, 38),
    (48, 39),
    (48, 40),
    (48, 41),
    (60, 8),
    (72, 20),
    (72, 21),
    (72, 44),
    (72, 46),
    (80, 15),
    (80, 16),
    (80, 17),
    (80, 18),
    (80, 39),
    (80, 40),
    (80, 41),
    (80, 42),
    (84, 8),
    (96, 13),
    (96, 14),
    (96, 15),
    (96, 16),
    (96, 17),
    (96, 29),
    (96, 30),
    (96, 31),
    (96, 32),
    (96, 33),
    (96, 34),
    (96, 35),
    (96, 36),
    (96, 39),
    (96, 40),
    (96, 41),
    (96, 42),
    (96, 43),
    (96, 44),
    (96, 84),
    (96, 85),
    (96, 86),
    (96, 87),
    (96, 88),
    (96, 89),
    (96, 90),
    (96, 91),
    (96, 92),
    (96, 93),
    (96, 94),
    (96, 95),
    (96, 96),
    (96, 97),
    (96, 98),
    (96, 99),
    (96, 100),
    (96, 101),
    (96, 102),
    (96, 103),
    (96, 104),
    (96, 105),
    (96, 113),
    (96, 114),
    (96, 115),
    (96, 116),
    (96, 117),
    (96, 118),
    (96, 119),
    (96, 120),
    (96, 121),
    (96, 122),
    (96, 123),
    (96, 124),
    (96, 125),
    (96, 126),
    (96, 138),
    (96, 139),
    (96, 140),
    (96, 141),
    (96, 142),
    (96, 143),
    (96, 144),
    (96, 145),
    (96, 146),
    (96, 147),
    (96, 148),
    (96, 149),
    (96, 150),
    (96, 151),
    (96, 152),
    (96, 153),
    (96, 154),
    (96, 155),
    (96, 156),
    (96, 157),
    (96, 158),
    (96, 197),
    (96, 199),
    (96, 201),
    (96, 202),
    (96, 209),
    (96, 210),
    (96, 211),
    (96, 212),
    (96, 213),
    (96, 214),
    (96, 215),
    (96, 216),
    (96, 217),
    (100, 13),
    (108, 16),
    (108, 38),
    (108, 39),
    (112, 14),
    (112, 15),
    (112, 16),
    (112, 17),
    (112, 31),
    (112, 32),
    (112, 33),
    (112, 34),
    (120, 8),
    (120, 9),
    (120, 10),
    (120, 11),
    (120, 12),
    (120, 13),
    (120, 14),
    (120, 36),
    (120, 39),
    (120, 42),
    (126, 8),
]
EXPECTL = [
    (False, 3, 3, 'ac650487ab3c1b74ca2803918949dd3570a2f780a2607a8ab3a1a568762b5c7b'),
    (False, 4, 5, '25e1c9046cd0ed6d23757b6ada6022c61c5f4a1ce1fa1e67163c598fddf3990d'),
    (False, 5, 7, '9b403bc2c2c9b56d6864bbfc4cd554dd37a16930736352d2ee94233f4a37b4b2'),
    (False, 6, 11, '1b50a7d951297ebf0d6cb709cac2e063a9b85f9d1f77438d4cbb08e76888e8d0'),
    (False, 7, 15, '4bddfa49079928337e7ea8fde09fb54a2b8c482819bf5060b39a15edf146b46c'),
    (False, 8, 22, '8bdeec3e6d1be3d3ad2c568540fc2d4f7829314747c3325206ca16e4726fc59c'),
    (True, 4, 4, '3554e64ebd128127a5c8d5b4e00b8bfef8ec070d9f1eacb7a3c0929261dab512'),
    (True, 5, 5, '23f2e8108e0dc140111021ddbe66efcff0f733362791a397793041c7ac51676d'),
    (True, 6, 7, 'ecc4431cccb8efaf2c1883fa62914fe1f04095266c3597d1be2b9d197bb9c75c'),
    (True, 7, 9, '2beba63675c37c031c54be9c660c009cae857a88400eb2b7c1503ffcbe59a313'),
    (True, 8, 14, '9e55c1b9d0dec5a90dd6992281ae599f7f5f6fc42d2e03be917eea3e228d3ca9'),
]
EXPECTS = [
    (False, 2, 5, 'b1ffc63c1aaa71275a093b767b4e52f8a190632eb02eaf6553515ea82e771bde'),
    (False, 3, 10, 'b9292ac10fa3b5712eed24ef090c0485fd657d1cf377b1e02d3250c99e87ec19'),
    (False, 4, 20, 'ebc5ae1168bd63c94bed5a65d412f8d4545808bdee108e25967dd0d65e585a11'),
    (False, 5, 36, '81513e15f3460bf7a7b03bb4da0ccec80cb79da7e1eb0197cca8dae9f3ac3ed3'),
    (False, 6, 65, '4e32c1c69b129006f9b3478d87c5e306de575c81b2b7829898213abe9744768c'),
    (True, 3, 5, 'e232a0ea09be282618b42eb7ae8efae02923b3f4f2b4686ef5c7964968cf8e7b'),
    (True, 4, 13, 'ea047c37b26557127d9605496a9c5fb9a625cd7487ab91e31e8cc467ffc7fba1'),
    (True, 5, 18, '93e74a98d26f5053cc09f669f49518d095c438ba19ce4bc1b1d2c64dd18af4cb'),
    (True, 6, 37, 'b4a220670612eeaa48eb62fc82d9b913da25af61b15c7fd81573e600354ed43a'),
]
EXPECTE = {
    'E6': (25, '553dd0dcf0e922f0b4346ac4734300f057e6dc258772a392591f6295cd7bef97'),
    'E7': (60, '95f91782a6cfdf6b09cc616be64f92d6a446ee36711ae87d784590fbfcd67a07'),
    'E8': (112, 'a1620c27fbd885c2756f41fc16b91d89ec4e5f7857fa6de9ae6f77245ccebcb7'),
    'F4': (25, '03a06185105087632647269401f173dbc5d83549df5814932c960d926c452d86'),
    'H3': (10, '071bcdbb47aed19a5917abf4920d592ad170ac5ba0f5ac70c2a00d50cac27358'),
    'H4': (34, '1d029b56f2637cf11ecdd195a178bb901df232100305b3a7d3ec2171f52a8da8'),
}
EXPECTSML = {
    (6, 1): 'ac650487ab3c1b74ca2803918949dd3570a2f780a2607a8ab3a1a568762b5c7b',
    (24, 3): '688c460fe5b23879ffeaed4a5a0504c164316e9b72c1e7848daea73450a7ff73',
    (36, 10): '4d8836173fa93b90d0af58c5a81f1197b7871d2ef2d1dc6e3f3ca0f730dccd18',
    (48, 29): '7184fd7d9e7043d9f6c898e23c33605011b0e0a73f4545b9efca92429cebd42a',
}

def units():
    db = database()
    need(digest(db) == "bc228b9ca7b6b8f0cb02ae8601634e5a69eaa20f5fd3a613cbf076db86aa484c", "catalogue")
    ids = set()
    for n, i, gg in raw(db):
        if n > 48:
            break
        if (n, i) in EXPECTSML:
            mat = matrix(n, *regular_actions(n, gg))
            need(signature(mat) == EXPECTSML[n, i], "regular table")
            ids.add((n, i))
    need(ids == set(EXPECTSML), "catalogue subset")
    for even, n, k, sig in EXPECTL:
        if n <= 4:
            mat = matrix(*symmetric(n, even))
            need(len(mat) == k and signature(mat) == sig, "small S/A")
    for even, n, k, sig in EXPECTS:
        if n <= 3:
            mat = matrix(*signed(n, even))
            need(len(mat) == k and signature(mat) == sig, "small B/D")
    for kind in EXC:
        need(exc(kind) == EXPECTE[kind], "exceptional certificates")
    mat = matrix(*wr_action(12))
    need(signature(mat) == "3a21671cf7852b780d14a053767a79c4f7b09ee0010f096dea951d97ac325bb2", "wreath")
    need(sum(verdict(row, i) for i, row in enumerate(mat)) == 51, "wreath genuine")
    need(sum(numerical(row, i) for i, row in enumerate(mat)) == 54, "wreath numerical maxima")
    ds = [dict.fromkeys(k, 1) for k in ((1,), (2,), (3,), (6,), (2, 3), (1, 2, 6), (3, 4), (4, 6))]
    for row in itertools.product(ds, repeat=3):
        for i in range(3):
            need(literal(row, i) == verdict(row, i) == marks(row, i), "three-block oracle")
    need([mob(i) for i in range(1, 13)] == [1, -1, -1, 0, -1, 1, -1, 0, 0, 1, -1, 0], "Mobius signs")


def mutations():
    # Every pair replaces one real source line in a fresh physical Python program.
    swaps = [
        ("j = g[i]", "j = i"),
        ("v = rows[i].translate(g)", "v = rows[i]"),
        ("left = bytes(row[x] for row in rows)", "left = rows[x]"),
        ("iv = rows[x].index(0)", "iv = 0"),
        ("return [g[0] for g in gens], action", "return [0 for g in gens], action"),
        ("return sum(a > b", "return sum(a == b"),
        ("if not even or not perm_sign(p)", "if not even or True"),
        ("pick = bytes(h.index(i) for i in unit)", "pick = h"),
        ("maps = [act(x) for x in seeds]", "maps = [act(0)]"),
        ("w, size = z, 0", "w, size = z, 1"),
        ("bucket[size] = bucket.get(size, 0) + 1", "bucket[size] = 1"),
        ("return [math.lcm(*ks) for ks in row]", "return [max(ks) for ks in row]"),
        ("return all(v % u == 0 for u, v", "return all(v >= u for u, v"),
        ("inflated = [math.lcm(a, b)", "inflated = [max(a, b)"),
        ("witness and chain(inflated)", "witness or chain(inflated)"),
        ("range(len(others) + 1)", "range(1)"),
        ("if math.lcm(*lengths) not in lengths:", "if max(lengths) not in lengths:"),
        ("if ms[anchor] != math.lcm(*row[anchor]):", "if ms[anchor] == math.lcm(*row[anchor]):"),
        ("v = -v", "v = v"),
        ("v = 1", "v = -1"),
        ("b % anchor and anchor % b", "b % anchor or anchor % b"),
        ("if score == 0:", "if score < 0:"),
        ("for f, m in c.items() if t % f == 0", "for f, m in c.items() if f % t == 0"),
        ("2 * u, 2 * t", "u, t"),
        ("u, t = t, u + t", "u, t = t, u"),
        ("if even and sum(sign) % 2:", "if even and False:"),
        ("cox.reverse()", "cox.sort()"),
    ]
    source = Path(__file__).read_bytes().decode("ascii")
    body, suffix = source.split("\ndef mutations():", 1)
    lines = body.splitlines()
    jobs = []
    for a, b in swaps:
        locs = [i for i, line in enumerate(lines) if a in line]
        need(len(locs) == 1, ("mutation site", a))
        pos = locs[0]
        jobs.append((pos, lines[pos].replace(a, b)))
    # Truncate 24 distinct nonempty Carter/Geck-Michel representative words, one per physical mutation.
    found = set()
    for i, line in enumerate(lines):
        if not line.startswith('        ("') or '", ' not in line or not line.endswith("),"):
            continue
        word = line.split('"')[1]
        if len(word) < 2 or word in found or not word.isdigit():
            continue
        found.add(word)
        jobs.append((i, line.replace('"' + word + '"', '"' + word[:-1] + '"')))
        if len(found) == 24:
            break
    need(len(set(i for i, v in jobs)) == len(jobs) and len(jobs) >= 40, "distinct mutation loci")
    flags = ["-B", "-S"] + (["-O"] if sys.flags.optimize else [])
    with tempfile.TemporaryDirectory() as td:
        trial = Path(td, "physical_mutant.py")
        for idx, (pos, value) in enumerate(jobs):
            new = list(lines)
            new[pos] = value
            trial.write_bytes(("\n".join(new) + "\n\ndef mutations():" + suffix).encode("ascii"))
            p = subprocess.run([sys.executable] + flags + [str(trial), "--unit"], capture_output=True, timeout=25)
            need((p.returncode, p.stdout, p.stderr) == (67, b"MATH_REJECT\n", b""), ("survivor", idx, pos + 1))
    return len(jobs)


def main():
    if sys.argv[1:] == ["--unit"]:
        try:
            units()
        except ValueError as excp:
            if not str(excp).startswith("CHECK:"):
                raise
            print("MATH_REJECT")
            return 67
        return 0
    if sys.argv[1:] == ["--tables"]:
        census(True)
        return 0
    units()
    total, rows, cells, sig, fails, faux, counts = census()
    need((total, rows, cells) == (3596, 130404, 5928474) and fails == NFAIL and not faux, "census")
    need(sig == "f034c5798cb413ba962f565569703e0962e31602c91389c7e1fe77b3c3d5dd69", "all cycle tables")
    need(large() == EXPECTL and signed_list() == EXPECTS, "all classical")
    print("3596 catalogue groups; 3461 pass; 135 fail; 130404 rows; 5928474 class pairs")
    print("S3..S8; A4..A8; B2..B6; D3..D6; six exceptional types, 266 full-order anchor certificates")
    print("Wreath order 1152: 54 classes, 51 genuine passing rows, 54 numerical-maxima passing rows")
    print("Physical mathematical mutants rejected:", mutations())
    return 0


if __name__ == "__main__":
    sys.exit(main())
