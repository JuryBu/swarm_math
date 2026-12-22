"""Rooted exhaustive 13-shore certificate. No graph packages, no caller-provided inputs."""
import ast
import base64
import hashlib
import itertools
import json
import sys
import zlib
from collections import Counter
from pathlib import Path


def need(ok, msg):
    if not ok:
        raise ValueError(msg)


def pc(m):
    return bin(m).count("1")


def vertices(m):
    while m:
        a = m & -m
        yield a.bit_length() - 1
        m -= a


def pairbit(i, j):
    if i > j:
        i, j = j, i
    return 1 << (j * (j - 1) // 2 + i)


def adjacency(n, code):
    g = [0] * n
    for j in range(n):
        for i in range(j):
            if code & pairbit(i, j):
                g[i] |= 1 << j
                g[j] |= 1 << i
    return g


def independent(mask, g):
    return all(not (mask & g[i]) for i in vertices(mask))


def registry():
    old = [0]
    for n in range(1, 8):
        reps = []
        index = {}
        aut = {}
        perms = None
        for small in old:
            g = adjacency(n - 1, small)
            for mask in range(1 << (n - 1)):
                if not independent(mask, g):
                    continue
                if pc(mask) > 5 or any(pc(g[i]) >= 5 for i in vertices(mask)):
                    continue
                edges = pc(small) + pc(mask)
                if edges > 10 or (n == 7 and edges < 5):
                    continue
                code = small | (mask << ((n - 1) * (n - 2) // 2))
                if code in index:
                    continue
                reps.append(code)
                aut[code] = []
                if perms is None:
                    ps = list(itertools.permutations(range(n)))
                    perms = [(p, [pairbit(p[i], p[j]) for j in range(n) for i in range(j)]) for p in ps]
                ix = list(vertices(code))
                for p, e in perms:
                    image = sum(e[k] for k in ix)
                    if image == code:
                        aut[code].append(p)
                    if image not in index:
                        inv = tuple(p.index(i) for i in range(n))
                        index[image] = (code, inv)
        old = reps
    return reps, aut, index


def rows(g):
    d = list(map(pc, g))
    b = sum(d) // 2
    opts = sorted(((pc(m), m) for m in range(128) if pc(m) <= 4 and independent(m, g)), reverse=True)
    chosen = []

    def rec(start, rem, left):
        if not left:
            if rem == 0:
                yield tuple(sorted(chosen))
            return
        for j in range(start, len(opts)):
            s, m = opts[j]
            if s * left < rem:
                break
            if s > rem:
                continue
            ix = list(vertices(m))
            if any(d[v] >= 5 for v in ix):
                continue
            for v in ix:
                d[v] += 1
            chosen.append(m)
            yield from rec(j, rem - s, left - 1)
            chosen.pop()
            for v in ix:
                d[v] -= 1

    yield from rec(0, 25 - b, 5)


def rowgraph(code, rr):
    es = [(0, a) for a in range(1, 6)]
    es += [(6 + i, 6 + j) for j in range(7) for i in range(j) if code & pairbit(i, j)]
    es += [(a + 1, 6 + j) for a, m in enumerate(rr) for j in vertices(m)]
    return sorted(es)


def directed_edges(data):
    n = ord(data[0]) - 63
    need(n == 13 and len(data) == 14, "g6 framing")
    bits = [u >> j & 1 for u in (ord(c) - 63 for c in data[1:]) for j in range(5, -1, -1)]
    return [(i, j) for j in range(n) for i in range(j) if bits[j * (j - 1) // 2 + i]]


def masks(es):
    g = [0] * 13
    for i, j in es:
        need(i < j and not (g[i] >> j & 1), "simple graph")
        g[i] |= 1 << j
        g[j] |= 1 << i
    need(len(es) == 30 and max(map(pc, g)) <= 5, "degree or edge count")
    need(all(not (g[i] & g[j]) for i, j in es), "triangle")
    return g


def permute(m, perm):
    return sum(1 << perm[i] for i in vertices(m))


def index_graph(g, index, aut, dest, label):
    all13 = (1 << 13) - 1
    for anchor in range(13):
        a = g[anchor]
        if pc(a) != 5:
            continue
        bb = list(vertices(all13 ^ a ^ (1 << anchor)))
        c = sum(pairbit(i, j) for j in range(7) for i in range(j) if g[bb[i]] >> bb[j] & 1)
        rep, inv = index[c]
        row = [sum(1 << inv[k] for k in range(7) if g[i] >> bb[k] & 1) for i in vertices(a)]
        for h in aut[rep]:
            r = tuple(sorted(permute(m, h) for m in row))
            key = (rep, r)
            need(dest.setdefault(key, label) == label, "duplicate unrooted representative")


def completion(es):
    d = [0] * 13
    for i, j in es:
        d[i] += 1
        d[j] += 1
    ports = [i for i in range(13) for _ in range(5 - d[i])]
    need(len(ports) == 5, "five ports")
    return [(i, 13) for i in ports] + list(es)


def verify_star(es, j, witness):
    need(len(es) == 35 and 0 <= witness < 1 << 35, "orientation framing")
    flow = [0] * 14
    tails = []
    for i, (a, b) in enumerate(es):
        if witness >> i & 1:
            a, b = b, a
        flow[a] += 1
        flow[b] -= 1
        if i < 5:
            tails.append(a)
    need([i for i, v in enumerate(tails) if v != 13] == [j], "minority identity")
    need(all(x % 3 == 0 for x in flow), "not a ternary flow")


def cut_hist(g):
    # Include precisely one side of every cut: nonempty X subsets, never the root.
    sub = [0] * (1 << 13)
    minimum = 66
    interior = 66
    for m in range(1, 1 << 13):
        a = m & -m
        i = a.bit_length() - 1
        w = sub[m ^ a] + 5 - 2 * pc(g[i] & (m ^ a))
        sub[m] = w
        minimum = min(minimum, w)
        if 2 <= pc(m) <= 11:
            interior = min(interior, w)
    return minimum, interior


BLOCK = (
"c-pO9Yg3#zvi>jonGd>OK7q$DXHSyFbxvv_F$Q~`*sk4d7#pt{2TXqZc1vn?Yu<MToKQ)nI(X(mm+scn7s+R5fB9~I|LOAeFLzIFm#e$|zwDh^"
"YrIM+7!~$d_Io;poSiX7*)Hpx_jIsXr=+6J=jVGJ@CE^I7%(QK-5$%f$lBx_v}RdF`b=~wO2F&G_3_IK1nj>(Ivz<Bql%j45cgcN%DCjL9`F`t"
"JV5J%a?X_*H`(tTpw`;CIL!F^;P&|CT^(SK!MI?e+A|(zQ@(43tXWQRFKZoB^db8R-c7}eDkiN`TfsW0?JG#1HybO6fR~$qCVS_NPCjKJM<Lri"
"Z%r_;gwqK>n@qUNA#a`V7M(fy2k6YnO8|r^nWUV`Zm)~9!4_6Z$Ug5`9hD6+Cp)0Mx@`&rQ?Vhz;v}=jvfhq|Yl;8KdIRvg)$=kuZ5(J;h-t5j"
"aVs3j%8J>(`jyAWrWJ&lZJ1mLL0Jte8(FzcoB)>bY217jz0I&6B*Xr)jC){w48bZKE&W{cgcnyIZ;sX{f6V0Srhz5J4ZP!LRRNPxCfXEIXshk4"
"^H#{3Ww!&bIjv#BZKa~pT@J-jk&G*wVe@>{)=vPNh13s(U>;_|Hk+W}-{}A^{ve(W;AMnL6W;mD4LpsS?-OjL-eGZd@;Z(a?ry)CBxp132s*jq"
"?3`2ZC(g2L!A6YBNhz@5JOQjm2Y(LR0`4R2vD}n5Ya5MaS?BJ+lIc@ET0XhGT!7oZt|O#<HCy-C>f#3is0@j0bPaB?t~*Tnk4D#J@cJe?@O0oC"
"HOu7nt+n8^7;yjY@{j=Qv0z};+X@!h3z_sAY%X>$qq5Hvz~u@69k?l@lx}!%C@JqW%Qg$y(=iv==@+;K!7+vz@Zd1e&Sx7_6tXR{4-U@5al-p|"
"&tDcm*wK)Kt1AcwZFP<gceu-*4s#pY<cqAm1U!BVPPJ1H&^!2U+GClP-sI4oX`>!p9!7ZlX8pXW3><M_NFMOI7)b=PAyG+j#QGVq>h{89QT_2u"
"V%d&^!xhoV6(>!y9kzG*i3V5oLcu9b`hv0-@`LoH0QL>muwdW{_quFtm(lC9EPfv4eq3yf5T=&B>eI|F3pomzmqK{eqeIC%OjZ`u$%0$j$~(Z2"
"z0M~3=vijJ-vFDN1_QxU7;GJh49UE1ovZ@c$X>JT>;&-mWuG$YUFsmVt02n0(*w;LWQ1Quz{{gGa}SeUDr?wfmxYW|R#_SAwC|!4M*MnpgX6nq"
"G7Wr;sG!zh`_<-PojhntGj34ONX`PLoW&l$epe<eY!19R0T!7kK}IJ490wLpfr`g@lWTZim?_xgv)YPRC*f2Gb{pU&pPXQq5Q2E0sz(B+Z%h_)"
"#N!2yfE3V5KnsFaz$}Ip{Pyy2+>oqXFncU(mXQF$Qi3CJWyW(m@-6s<M)tw4JJ6}zPGZo&=m12>w({Ljxpe(}1V(KqfMg`VDB*j+E_qw?u*K!f"
"1Mdy`Sd7PI@a57k0N|_Ji~YOJE$MQ~Ele<Q`1;Z6X1AmQmOTcK5rLpM@3!LIt1=a?gg5oGHlvpw7Z3so_{VQ(U}HWmZor*Ta5F#Ms*P}*M&D)K"
"r)y<6*8wj!0YQafqhX?DKQIaemf;~lf(Q;g7`hmuwoy;u1{Z@Cw{3r=i)lX}{QdzjtwSP4VCWDarHs^#WiMoV4>3Ae-F;b}wo|zBDR44+7ner1"
"7!C4{E^{=}0l#blR+i_%oV<`Jyn%B#YnGY(cEC$9VGRbbl}z6UczCs9c3zho_P4~ZTbxXBEI_)VZw?2d2acDH4&Sej-@beCf|&<=JY&4nJ>TdB"
"F(nb<IK=p-%0Tvn4jx|pbiG(_(DR6Hux>;&+6q|{i-oh8HYmXUOaZ@a0v3M^bOVD}mOY2*hBVR{sn!HYTId20EO2anBNFT~%XR=PF#&8(_EW&N"
"%f+k1Qf=RqhXQg$0(J*HxkVn}0aO<9!vT+58URQ=IPz2+6nxO@*myHg8CO$JVA4QJFj3&aKgNv>=?Afa;|tUab-Jy!3z!2C8Z*sN81M~of_E+A"
"uK;9g^wQGJXrQX_i(v{o0WWtSBRM4ac5H4RVs(t?W~o-gJAO%c2~I+1wr)rBgWz#<*Fdj_?ce~B{2i(^%TdVSb081{R{_7(&pE=w4<$*_m;!7r"
"&{A}Hdn|h)+xwUT;dRH4$xjRra{#LEF!9G?Ifb1A&GDT~Zy4N%ngW<=UlV!7tP`upJUvO4aQOZstRA_n;)5Vm3dZcQtXak&9ek^Twe%Qk!=V*m"
"RVDL%|MB?kaE<^gsZRBNVpKmr9-IVt(+3FCsl;gBsSd<whG`KXpCjN#LOF>srh`z{Mj`tL1J*6^5l)E!e6nV&43M~<NzF<mp*VJcEfK`%;AX{H"
"x55NLrOJ+US+fi~QVB_bm>P5u2BwkIWQoT+@(`-pJ_A;v+wLf!A$|gQGuh%TJ5o=1P)9ev#RN#)Hv$g@YfxKvr1D+RV-t4*?%0tMzejL`-7uVU"
"u@eQA<b;1)7v^y>Ipn(Rg>3KLk%lL@Ab3%?eTPe8B58-g5`c!BoD~7~!TR=Y`R;3sxB+_8QX$~Dvl!n`cbA=MO}QY*igOXh5|?(~N?CHj2G}MH"
"zS7qm#nvR=OiCfk8UJ*5b+T%~O<O^jFC{%t)+}o|TD@(AS0|^igrZ(m!yA^ZkoCh6ub%ZyfrXB{5sS=z8(fnhz}H(0nPok?)+)m}>gNr)0e<OZ"
"!Fz`lh=&2r*xmL0cGs55l~ir9!O9ip?CulV$qcz9n@Pl0lPkGZVJBd7DO<3VVR%Rth8Tx($;5=CkVp1Q1GLIc0KaTWPS5c3P2Ueur;NfH;5CsC"
"?<06l^&r4Xv#pbf9s<1Fj1vC@;PIO^r4^*}Cpl!n4dYk_o7I^L_+=B271D17te>$ktvCUEpb}EzQPDw#*~@W{0q*?em)#Q<d6X&#9XMo?i3I|@"
"*|fS5aNg?X_y+-APZ*K}lnklLDmuFZ@VThD%uTr@%Y&jL1WxRncTBkF(7{b(_Qp@f$Aqio&0D3t<k{h$jUE1(?YQvAj0}#F@+E58vVyw+Cwp9?"
"BlsUUvHlR?<<1q{HsvjAh=4U$0V`-Avd4t-2q@BnRW76zjwSHq#jYoSJFKLOBHyj^ypepWLC)iO)&}@^p0xqqNQ$KOpYW^=@KPL34!bG-ET9ZL"
"P4IsTP=;cUU?vUl@yz6t2*n=7Og`NkicPf|2%_iQhdi1--freZ|D;woz(1$easeCQ;~noGf19L%Aqb%nqO5mJd75z~z#(hv10@KZ4Le3SO9~rc"
"O&~!u6qQoZqM1Or<h{rIj09}iN6fp?l>NAdpKg{zI6E_Ca)4Zsbv|{T?)4Bp0pQU<k!IKMYo=TQcTSl(u^%{1mEkNH^zc(jF^If!w74n7NCQM8"
"ej`E_Ouc?41=$opfR~TEh9`X90iVxVZ2;oAhJAXm%eLgrifods$PysO+`48}wpmIJFmp`&HZeKPY0TwvaeBR6$+ikCIocN771{Q@M<#Do<QDV="
"CC7(=rB9=k>kJmUf-iYdk~JHf-BcRX0}L+h1aLCK(%=DdZQkNUbsHhLz_t(&a!1ZfA>eX#$1ykfU7u>ZACccUM}$G96p-_xFJQTRa&~>hoh}gU"
"28Ts=7?{IaZYm9RBzqxKsTNL|U<bTj<3-0Ba&&macUfhUk;<^FxQRhDe>6b3ge`T;vTsXhe2!VjRN5-#CkeQO5V?C-(0JI~SdRE6+i9!=*4_>j"
"_>2lZ`U&8dO~8_rhDnCJ9k6~z!9q>}Ih(Gqq>*Zzkl=TNtLX=;EusfYqpCJoiRMm?4tLSU=bVO-SU128)f|+afyh1X1gzahlq>foRhV4H29Uyi"
";eV2i)Jkk(a=vvU8Ek7FlxF!!^q0+V$tDHCKG#UCO<BgX9k4|^V6K3oY6vd?N2U%8DH@7)U=mtS0a>kK%~RX}+_Hwd0J&ob9D_??>l(6bx31yU"
"ns<424axfl)n$w6Jq#X!EV>yy+T`lzL|><-T0RWi)XF3Ty|o9fwKOSF(^(!pr2Au=XGj5kC)f#F$<aT4xn2y-8Z#;Snt@8-mW3R+3}c03IC^<|"
"$r<La1gtAKnDNuApV$>{D`MT_3Wotcz54#<4+Db5qZ<(^@a5C@AIku5c4n+I#1-Hn6c#zU?C0uY%crYzpoPcVh%24%)U&YJzc3+P9q`Kpup}9S"
"%d%y`58Vch(ZE?{CwSNMM7UPUw*k)Z)($AP1mdsg{xIOt)%XAET3x)7iP`$vf>h;L70;={{VBnoiO|7k2EY#=pL75C!vW!N(jCxnlh1PhX2n{="
"8#{)`M1HaHk7S)mgIo>+;3=%($?nPy6-%-Zbx$y7VI}+P^IC|xM+@ioWKIh^qAcye!K-E(EMRsi3fa!?G9a!mHcBTssh(8NNqHe#DiCqV4ZkH!"
"@xDkrligN4Y%MmbtYPUQGlOe=dUN{uekJVZN7Em0iOTjHFkaGD0Q~o&>kMW-gANMIpIz1iVAT`P4YyOk7cUMUh6tgx)dON#P4Ly?JbwCl{rP?~"
"5qOg+!|^A2j1lm~3q*X-2wk_0?IZl{?DpO@thR<R9o4%r({C%bg6;ML;CWH&htIjnKBT(k5a(jYpqTU7?ct*i@$=cQUpK^Z4nvSwt|QHk@EEUd"
"+_e751e7O2fY(JrNTmy@f*Eo;<A&`2zWR+-rhdzn$@0*e9KpLZcZOQyE2Th97h?mwt3%PwiWDyu##K6dz`<Kfaxlqqs)u+wgq|tI383)Qwl?95"
"?PxMMf8qT46$vBr)gAD<_Xr^4v#Ij&2qQ3_WRs#F0876>)bcJ(2NWC*CQSDjX4dclfNwhkd89QgfRDI_r)(p`2p<4g&K@ip4Qg{LZR9KU5M^iL"
"a5(*b`tJ=E*QWe{H7wCaQdtsV0%V>Uw6DATfGN*x%A4n_s{^t;Y<PfB3y))%B?O4@1&E#S#}F23S3{?)+WAh4BC<4Zp1=FgeQ>$lO2XvU{cu07"
"KR<a?xPLDwEO`{TtHrxV8r_p8%f%YP#MaqKR085+5<@RX;#D7(sg)JZ&k#nq_qV;X4!g}YR@g{%x%Z%t7b1FMzK0_WCT``Jaz%yZZlie1RLH#+"
"5x89*0QWC07VDE|_e~bCe3UX5@3=d=!X17Tlf_gY46lpSngZ68qL6LvVnsHrCunW98tXQgI^JVh_q!^J5&&A4l5yqKN_ATP<Y>7-f=XSnt~7{3"
"u-ES6Xv|r8;-$U841#`B3la&o0)q&~J6K-~xlqi+>ge`Z7TH>x`RA(t9DbRWfXnL@HD=fHx3P4^48*u2jaM3R#9au6qaNkplW}xO5A`(eNb$5D"
"2)y?+0X*(kmGQ2Pnd=fwzE2nYGUqKhz0Yt`n<Ga5lwIqW9AObWYjD(LYnb}&fl>v$8k({_Fetp6-DTY;pLtY1L_KG39q<8dvB^aGu@!k*Wv6JI"
"_=TmxtK%$p<{h!8vu3Zo>OIQF^Hp!e`*?@?Ow*09a~`iavTnz*2R%mAw-hzCg@wRZ`592$>g0R7C|i~LC9s%%f5t&kN)&r$f>fBZyU{}MRvBI3"
"(xvDmWY0Ixs3Sn-#Me_Q;CRCfh8O7;p}{K9Y+Fz11D@Bx3fR)1Xk%dH-G+fd=gl=F*>2h73MjfT9WHcl2aUa|R&NoKT#^ak(SncM15xq1)2d!5"
"n|^aQ1xy@l%y^?d0@EG6)){LJ%or9s0ZTCt(i(KGF<77T1dn}wzzTr8xIjlm4Ae}Ao_^1S3^o);gF72F5I(MxcN2vvTG!QBXdwI&CpB>Y766(0"
"0U5x7B)*rHw78>|H>;-bc^&w93I^=82M7|%T^FQv8WW7s3VBi}wy^(tm~sPbWmx=ETSCl!S~#o~!unyY(qq|BgVV=Gd2MiPM$UKf^7sPn?e>34"
"g%frQQ%QJccDbtscniOWw-h3ra6Z$~r-VlUxZ}4&S_fYuXfC?S+?%U=64ge<71(Hn0TUpn#(*qk0hmm4F?bi1X$D3`L_Y$*?!ka{!fj%XdUoXq"
"i)@+NP}ev{3wpqNy`}-yj#aE9?6K_mo@pl<cwdhbjXhLgJmC+prb?6zWpX5V3#{K^t=T}_H8{1cnDFxT>Nz@?#Tx6Im~{ZRm)%}@=OVb)L=9gH"
"vE9oC9rn1)<s)Xpp}t;y^LjmphRJmodVw7{awVk>d!IwE>|(#XgnM_gc>@@)!VG~?E|<^)ws=pyY1D#@cRao>i2+(n!wukiAqn4VA;$%Nu%E%;"
"P0bXrSsSL7VL0dxurAN_b&Cx#oI1AUjv0IeQ|trU@~t35Sb59_`(&^mv8zhCHp7Q_3Y~gHGx!#Od%Yf3&w0GkUSeQp%O$W9nnJ9geVaJ!6CG}#"
"i5sg|@Gkg9dju*4t{(YWFy$p3v3T_(NM&;Qh{FVJoWR{bTfCE78ND|>ZD6p(E++fxmy@L=lX%MbT2{wrc~q^0I3Lh~a{VX-JFj{#e=T_Y))cC2"
"Y7gHOwHa4W>RwHTiDzmUj}{NCGuErMr5ul0y||%z)b-FO9OVF?e6zkd__RFz8`E7|%7rX*|9?nS!;E;Nj6`vcFTOe5q(Zh7YDiWwZlyxgo+<{M"
"TxsMMj=Yr$O|LXEpuC(6rx;(~7Z*N^@uHQ-QTfqv)dKMTdUn?}hWMGw<)tZfq+q`EMuF3|zfs^c)kiVb<nEX!i^XF7<{Dhz8?hrH^&*1>D#i_R"
"ISAQ{BmmENv0R)^B0|hI^d;;iX7sY&58W}uCi(Ft06ai<Kvnt{z*~OBB=8dwD07G;lK3)a0Kl`0-eFYD%LZMHnB;c6X}sjXawE_hFSc=o6ab(6"
"_<-gUy6fibv@H#Gjf-atxU;!~FO&IAf`xtO#>go*z)5q5TtjeGu$Q_tp7-VjM`{xkr^zeeA8t$_N-lCl9q|6ngcca~K$ufJ;_4Ov?w`YysaLQP"
"l+xDSM8{W`#N$CabrtubtX|=+MC&2<1J#v^-gO?766JV2zHmeY-EqSz<1xo7+Zu)~#<x<ye*-@!Y{QS$!1j4R!5g9mr~2zRx<3lgtOR&DR%RT&"
"H-$1VZl~DOES|pq`OUx98`aFxl1y^Qth`>ze&$6i24vccc}ZnNT{W}vdd;$ntl)eWH$X1a*OsPaxV<UWY$6b@P*M|3q#agj7~h*8AyEJBoqQ6Y"
"^@5W8HT|><_`@lU4;0FT*5?pwBStse?oEM=<vmbIg?)fb77*?N;VyQK59f&S9Vc^w=`L}!IKq4W>^_StDF7xmF6y0tG~YV0WO$NE&j4ae3i}Et"
"0e?Dwelm%?l!$A3AXk%5eac&mm;goO1v}~KC{eEGVr;opOC$?uaeuK=re_P_|8GP}3A1A?w@W;&-)myTm_?evl`ZM&U^sD-d((s=b_B>G%`w33"
"fBNx<X+wfdyzo7FhcXj&AH-TFF}_bf7A{kF7@v^Ps^rRRlZ-9dN|tR;P1y3{13n*x-^c?XmcJWd0@d=U`hrx_Lzi&iw$zD3%F%A!0-XtQz<com"
">01Frw+7!8UJDp&&o6?^M#tSxMvK<hhByu}z;{#Yrz&zs6ekIwJ5eiS#O3nfbW8{;IErJVg!qIT0pia?<TuM=)-0z1P%tjc-hpqim`~_3rzyLm"
"G2*O4na>gc{QhEW!N!VvV_fCQ+UoinS?Z6^Y2Q0HF${<dxWBzSw~-=oW+c&(TV3l$cP<0Y6QpK$(zo^_fe6yj{mOvz1W7A!#l<9GS%b^H;}vV3"
"nq?<9<?MW1Lu@XhL^t*w(j8^|d1qO54a?eU`CLc=Jl?-!0s>y%wZ{fTY*+G>UOSn&tLy3TP!+LG2W)Ey48Yk^DcC46!#aV91uHUlxypF2fSq9n"
"Y-@;@De%<}x=aykZK=GY6Y0G?=aj8C>53jIndVs@y*&TsWOY2ec;OV?!2zpwCU2^Zq#)QiuDQhg1RMK)cvQgs_4)a7F?d*XF=lW#!=}i9dk5f!"
"1Pndd12S5Q*p#|iu2_o2`wXz`q8@~R;1M^5sJu@P8e*@Pnm9$=Hb#ZSX6qR1gPl<-4j`UPRuLQLTB{B|X#JHVJeeJ!BqG}eSk6?J1P>{VcwKFH"
"Bd8{n(OV2^(|VUmMt;jK7r-^1Dc-<2lJOeRuz>t~EN2cqUJ-yJ3PPQ}$BUzb*MFU+K@@F>u{I^Yal>VDwM@iL3^;jGt;>#hNc38Wnp>P_;J$me"
"1Fmxq+q3Xi3sFnB?=DyJ?Jfve=|y$qmOb{=#X}7b(sj8ze*nB%-IjFnFMWK$QV|wqRbwZYaHRAyY)T@jk~F*40{9yO9^96<rxIQk=66@I_)?u8"
"UbfHmK*p=(Se&3bqj>wb;QiY1s2bq=OQapJ$#t;6=(MH;dXf)^E)Ew9SiQS;CyF9iGGTmzh@wT5OM8)z<+WT&(ty@$e(-_;1!ZvFV{lUI_96NH"
"3I{i3aE$~)Wy5_6j8}5<n*&5lWwHou?Is}7$IP4t0Z+#PmPDNEONgzgeF<HVGCwAi#0ZxM>*LJ>9$#|r2YhT*Km56_*UI{N+)lf|H*5>w^6iTD"
"L}z@Mo!&dfD}*My9@N3s(oyQlV>m6ORGDYI+`s*M$Lq&#iSH-@Os#ho`%XqY{EUqzi9LR@I$vU$Y5lD@Nu=A-J(ro4(%c6ddf!44J>rYQgLmiu"
"cRj`@;Q4xT6bmr~f<>L~S8eZ@HpqZ%2i(7f(-TNx@v9p9h|srIrNN?2Zka-mlWO!Fq76sI1BHDlopUV?-aNbg@amtx3(kccig;^THoLKe$d7am"
"vF*3c;-Py4{Lcqm!tcJX6e&U=lS6+Myn24{1*j>(mB$cCMnL#HOi1j>!K;6+&yW88!)aYYyc1nc2LSAH%bdGVoA8>qr}x3eJwAB#?iL2v@XGg0"
"tgocZ>r5Rt42w>cEqEVRo2<3en=z$KmuhX`Ev|r#D~Pk00axpGHzNjoqQ<p)Gd_P2hlsJ2L3(U52l!?=+$qMXxkf(Fk5vqC{G9&=nV#p6j}rmh"
"zn*+}|5@Y-;Q-Id^WV;a6^?4H<ofZ<%Bjja;z(!kK5#nS6`d~GT4Pghu+ms2=}ljbZkJ`Pf|7XuTQ%_8+MMgLWyY0f<Wb9<kG?rjpGyg={k&XJ"
"Bbom)4FG(;_;m1@jo4!SCsR1<4AvBd+!G5Waa$G$|E7Ww@EAk*)ko=O$_OU`cVS25TKe5ko5Z8m1@ObGVM{VFgL)jp5gc@+h6)&=>$wy+q?Y+<"
"zs14(tC!2a9sMp}>anpYb(7irLu2|l&8+4w051-HeYQS6I{aPas$K56>cSHG*U|uy`-GWKFW$U)w*K34wSPx9p0UYB)rUE;U(3Uxf|TD{1)e~c"
"zbXK@ufjWuC4{u4U52;hr%$imJtpAQ!K>G+<D;X4+rGy@QVrGF40Z*zu1oaPl(GQlsB&wHLQgHO8!f)voZT$nUF`336Q{u-r;CwA&!X-khVJM8"
"1&6WDD*"
)


def records():
    raw = zlib.decompress(base64.b85decode(BLOCK))
    return json.loads(raw.decode("ascii"))


def catalogue(reps, aut, index):
    cover = {}
    hist = Counter()
    for i, (code, ws) in enumerate(records()):
        es = directed_edges(code)
        g = masks(es)
        c, k = cut_hist(g)
        full = completion(es)
        need(len(ws) == 5, "missing orientation")
        for j, w in enumerate(ws):
            verify_star(full, j, w)
        index_graph(g, index, aut, cover, i)
        p = tuple(sorted((5 - pc(r) for r in g if pc(r) < 5), reverse=True))
        hist[c, k, p] += 1
    return cover, hist


def exhaust(reps, cover):
    by_b = Counter()
    for code in reps:
        for rr in rows(adjacency(7, code)):
            by_b[pc(code)] += 1
            need((code, rr) in cover, "an anchored graph absent from certificate")
    need(tuple(by_b[k] for k in range(5, 11)) == (4627, 2858, 1493, 1428, 616, 606), "rooted envelope")
    need(sum(by_b.values()) == len(cover), "coverage count")
    return by_b


def transfer(es, ws):
    # A degree-preserving switch may use different directions at each of the five labelled stars.
    eset = set(es)
    counts = Counter()
    g = masks(es)
    original = completion(es)
    for j, (a, b) in enumerate(es):
        for k in range(j):
            c, d = es[k]
            if len({a, b, c, d}) != 4:
                continue
            for u, v in ((c, d), (d, c)):
                if tuple(sorted((a, u))) in eset or tuple(sorted((b, v))) in eset:
                    continue
                if not all(((w >> (5 + j)) & 1) != (((w >> (5 + k)) & 1) ^ (u != c)) for w in ws):
                    continue
                # The only triangles introduced must traverse a NEW edge. Remove the old incidences.
                na = g[a] ^ (1 << b)
                nu = g[u] ^ (1 << v)
                nb = g[b] ^ (1 << a)
                nv = g[v] ^ (1 << u)
                tris = pc(na & nu) + pc(nb & nv)
                new = list(original)
                new[5 + j], new[5 + k] = (a, u), (b, v)
                for h, w in enumerate(ws):
                    old = w >> (5 + k) & 1
                    newbit = 1 ^ (w >> (5 + j) & 1)
                    verify_star(new, h, w ^ ((old ^ newbit) << (5 + k)))
                counts[tris] += 1
    return counts


def reject(f, *args):
    try:
        f(*args)
    except ValueError:
        return
    raise ValueError("invalid input accepted")


def panel(name):
    if name == "bits":
        for m in range(128):
            expected = [i for i in range(7) if m & (2 ** i)]
            need(list(vertices(m)) == expected and pc(m) == len(expected), "bit enumeration")
        for k, (a, b) in enumerate((a, b) for b in range(7) for a in range(b)):
            need(pairbit(a, b) == pairbit(b, a) == 2 ** k, "pair code")
        g = adjacency(7, 1015808)
        for m in range(128):
            naive = not any((m >> i) & (m >> j) & 1 and g[i] >> j & 1 for i in range(7) for j in range(i))
            need(naive == independent(m, g), "independent vertices")
        need(permute(5, (2, 1, 3, 4, 6, 0, 5)) == 12, "renaming")
    elif name == "registry":
        reps, aut, ix = registry()
        need(len(reps) == 88 and len(ix) == 126157, "seven-class coverage")
        need(all(len(aut[r]) * sum(1 for s, _ in ix.values() if s == r) == 5040 for r in reps), "orbit sizes")
    elif name == "rows":
        for c, sig in ((1015808, "5f490ecf86fd4b389f13e59b6532c8cf7e4f8671649192c92a585a14b0f99e82"),
                       (1840320, "bb0636c21eaece37c6e1573cd584fb5937dee4b19230b6e356f30a363c352510")):
            allrows = sorted(rows(adjacency(7, c)))
            need(hashlib.sha256(repr(allrows).encode("ascii")).hexdigest() == sig, "row incidence")
    else:
        rr = records()
        es = directed_edges(rr[0][0])
        g = masks(es)
        full = completion(es)
        ws = rr[0][1]
        if name == "geom":
            need(es[:5] == [(0, 6), (0, 7), (1, 7), (2, 7), (3, 7)], "graph6 order")
            reject(masks, es + [es[1]])
            bad = list(es)
            bad[0] = (0, 1)
            reject(masks, bad)
            need(full[:5] == [(i, 13) for i, row in enumerate(g) for _ in range(5 - len(list(vertices(row))))], "labelled port degrees")
            t = [(0, 1), (0, 2), (1, 2)]
            rest = sorted(set(es) - set(t))
            reject(masks, t + rest[:27])
        elif name == "witness":
            for j, w in enumerate(ws):
                verify_star(full, j, w)
                reject(verify_star, full, (j + 1) % 5, w)
                reject(verify_star, full, j, w ^ (1 << 10))
                reject(verify_star, full, j, w | (1 << 35))
        elif name == "cuts":
            for k, value in ((0, (5, 7)), (4, (4, 7)), (123, (5, 8)), (329, (0, 5))):
                need(cut_hist(masks(directed_edges(rr[k][0]))) == value, "subset cut recurrence")
        elif name == "switches":
            need([transfer(es, ws)[i] for i in range(7)] == [2, 9, 3, 14, 24, 12, 6], "switch histogram")
        else:
            raise ValueError("panel")


def hygiene(src):
    need(src.endswith(b"\n") and not src.startswith(b"\xef\xbb\xbf") and b"\r" not in src, "UTF-8 LF")
    need(max(map(len, src.splitlines())) <= 240, "line too long")
    tree = ast.parse(src.decode("utf-8"), feature_version=(3, 9))
    for x in ast.walk(tree):
        need(type(x).__name__ not in ("Assert", "Match"), "forbidden statement")
        need(not isinstance(x, ast.Constant) or not isinstance(x.value, float), "floating literal")
        need(not isinstance(x, ast.Attribute) or x.attr != "bit_count", "3.10+ attribute")
        need(not isinstance(x, ast.BinOp) or not isinstance(x.op, ast.Pow) or not isinstance(x.right, ast.UnaryOp), "negative power")


def mutators():
    return [
        ("a.bit_length() - 1", "a.bit_length()", "bits"),
        ("j * (j - 1) // 2 + i", "j * (j + 1) // 2 + i", "bits"),
        ("all(not (mask & g[i])", "any(not (mask & g[i])", "bits"),
        ("1 << perm[i]", "1 << i", "bits"),
        ("for n in range(1, 8)", "for n in range(1, 7)", "registry"),
        ("n == 7 and edges < 5", "n == 7 and edges <= 5", "registry"),
        ("if pc(m) <= 4", "if pc(m) < 4", "rows"),
        ("if s * left < rem:", "if s * left <= rem:", "rows"),
        ("if any(d[v] >= 5", "if any(d[v] > 5", "rows"),
        ("rec(j, rem - s", "rec(j + 1, rem - s", "rows"),
        ("rec(0, 25 - b, 5)", "rec(0, 24 - b, 5)", "rows"),
        ("for _ in range(5 - d[i])", "for _ in range(int(d[i] < 5))", "geom"),
        ("range(5, -1, -1)", "range(6)", "geom"),
        ("if witness >> i & 1:", "if witness >> ((i + 1) % 35) & 1:", "witness"),
        ("witness < 1 << 35", "witness < 1 << 36", "witness"),
        ("if v != 13] == [j]", "if v != 13] != []", "witness"),
        ("all(x % 3 == 0 for x in flow)", "sum(flow) == 0", "witness"),
        ("5 - 2 * pc(g[i] & (m ^ a))", "5 - pc(g[i] & (m ^ a))", "cuts"),
        ("if 2 <= pc(m) <= 11:", "if 1 <= pc(m) <= 11:", "cuts"),
        ("(u != c)) for w in ws", "(u == c)) for w in ws", "switches"),
        ("tris = pc(na & nu) + pc(nb & nv)", "tris = pc(na & nu)", "switches"),
        ("newbit = 1 ^ (w >>", "newbit = 0 ^ (w >>", "switches"),
    ]


def trials(src):
    prefix = src.split("\ndef mutators():")[0]
    for i, (old, new, name) in enumerate(mutators()):
        need(old in prefix, "bad mutation location: " + str(i))
        ns = {"__name__": "mutant"}
        changed = prefix.replace(old, new, 1)
        exec(compile(changed, "<mutant>", "exec"), ns)
        try:
            ns["panel"](name)
        except (ValueError, IndexError, KeyError):
            continue
        raise ValueError("surviving mutation " + str(i))


def main():
    sys.stdout.reconfigure(encoding="utf-8", newline="\n")
    sys.stderr.reconfigure(encoding="utf-8", newline="\n")
    src = Path(__file__).read_bytes()
    hygiene(src)
    for name in ("bits", "rows", "geom", "witness", "cuts", "switches"):
        panel(name)
    reps, aut, ix = registry()
    sizes = Counter(r for r, _ in ix.values())
    need(len(reps) == 88 and len(ix) == 126157 and all(len(aut[r]) * sizes[r] == 5040 for r in reps), "seven-class census")
    cover, hist = catalogue(reps, aut, ix)
    by_b = exhaust(reps, cover)
    cutrows = [(k, interior, list(port), v) for (k, interior, port), v in sorted(hist.items())]
    expected = [(0, 5, [5], 1), (2, 5, [4, 1], 3), (4, 5, [3, 1, 1], 7), (4, 5, [3, 2], 3), (4, 7, [3, 1, 1], 22),
                (5, 5, [2, 2, 1], 6), (5, 6, [2, 2, 1], 5), (5, 7, [2, 1, 1, 1], 71), (5, 7, [2, 2, 1], 32),
                (5, 8, [1, 1, 1, 1, 1], 113), (5, 8, [2, 1, 1, 1], 67)]
    need(cutrows == expected, "exact cut and port classification")
    stats = Counter()
    rr = records()
    for l, ws in rr:
        stats.update(transfer(directed_edges(l), ws))
    need([stats[i] for i in range(9)] == [1683, 2333, 3162, 5465, 5189, 2830, 1010, 59, 6], "transfer counts")
    trials(src.decode("utf-8"))
    print(json.dumps({"PASS": True, "graphs": len(rr), "stars": sum(len(ws) for l, ws in rr), "rooted": sum(by_b.values()),
                      "cut_table": cutrows, "switches_by_triangle_count": sorted(stats.items()), "source_mutants_rejected": len(mutators())}, sort_keys=True))


if __name__ == "__main__":
    main()
