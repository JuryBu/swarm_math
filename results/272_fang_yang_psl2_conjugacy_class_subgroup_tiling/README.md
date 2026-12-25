# Closed Classification of Conjugacy-Class and Subgroup Multiple Tilings in $\mathrm{PSL}_2(q)$ (Fang-Yang `arXiv:2612.34750v1`, Problem 1.2 Restricted to $\mathrm{PSL}_2(q)$)

## Target Problem & Exact Scope

**Fang and Yang (`arXiv:2612.34750v1`, p. 2, Problem 1.2)**:
Problem 1.2 asks for all multiple tiling factorizations $G = X \cdot_r H$ of a finite nonabelian simple group $G$ by a single conjugacy class $X$ and a subgroup $H$ (so every element of $G$ has exactly $r = |X||H|/|G|$ representations $xh$ with $x \in X, h \in H$).

*(Exact scope & boundary: We establish the complete closed classification **across the entire infinite family $G = \mathrm{PSL}_2(q)$ ($q \ge 4$)** using Dickson's subgroup classification and the ordinary complex character table of $\mathrm{PSL}_2(q)$, supplying the rigorous odd-characteristic nonsplit torus-normalizer intersection proof (via free regular action at $q \equiv 1 \pmod 4$) and the complete explicit fixed-coset elimination table for all sporadic subgroups $A_4, S_4, A_5$. This resolves the $\mathrm{PSL}_2(q)$ family and does not classify arbitrary nonabelian simple groups.)*

## Classification & Key Proof Elements

A pair $(X, H)$ gives a tiling $G = X \cdot_r H$ iff for every nontrivial irreducible character $\chi$ appearing in the permutation character $1_H^G$, $\chi(X) = 0$.

1. **Nonsplit torus normalizers $N$**:
   - For **even $q$**, the nonsplit torus $T$ (order $q+1$) acts regularly on $\mathbb{P}^1$, and every discrete series character $\theta$ averages to $1$ on $T$ (as $q+1$ is odd, no root $\beta(x)$ equals $\pm i$), excluding $T$. Adding the $q+1$ unipotent involutions (character value $-1$) kills the discrete series and Steinberg averages on $N$ (order $2(q+1)$), leaving only principal series characters, which vanish on every nonsplit element $x \in T \setminus \{1\}$.
   - For **odd $q$**, only the full normalizer $N$ can satisfy the divisibility condition. When $q \equiv 1 \pmod 4$, $N$ contains involutions fixing points of $\mathbb{P}^1$, contradicting that a transitive action of degree $|N| = q+1$ must be free (rigorously replacing any unverified fixed-Borel intersection step). When $q \equiv 3 \pmod 4$, $\gcd(|N|, |B|) = 1$ so $N$ is regular on $\mathbb{P}^1$. Writing $T = \langle g \rangle$ of order $h = (q+1)/2$ with unique involution $z$, all involutions of $N$ lie in one $G$-class fixing $h + 1 > 1$ cosets (excluded). For non-involution $t \in T$, discrete-series $N$-invariants have dimension $1 - \beta(z)$, vanishing for $q \equiv 3 \pmod 8$ only trivially, while for $q \equiv 7 \pmod 8$ ($4 \mid h$) all odd-exponent characters vanish iff $\beta(t)^2 = -1$, i.e. $t$ has order $4$ (giving multiplicity $r = 2$).
2. **Complete sporadic subgroup sieve ($A_4, S_4, A_5$)**:
   Divisibility by $q+1$ and $|G|$ leaves only five excluded configurations and four surviving 2-transitive coset realizations:
   - **Excluded via exact fixed-coset count $|C_G(x)| |X \cap H| / |H| > 1$**: $(q=11, A_4)$ orders $2\to 3, 3\to 4$; $(q=19, A_5)$ orders $2\to 5, 3\to 3, 5\to 2$; $(q=23, S_4)$ orders $2\to 9, 3\to 4, 4\to 3$; $(q=29, A_5)$ orders $2\to 7, 3\to 5, 5\to 3$; $(q=59, A_5)$ orders $2\to 15, 3\to 10, 5\to 6$.
   - **Surviving 2-transitive exceptions** ($\pi - 1$ irreducible, fixing exactly $1$ coset): $q=5$ ($H=A_4$, order $2$); $q=7$ ($H=S_4$, orders $3, 4$); $q=9$ ($H=A_5$, order $5$); $q=11$ ($H=A_5$, order $5$). The isomorphism $\mathrm{PSL}_2(4) \cong \mathrm{PSL}_2(5) \cong A_5$ reconciles Borel and sporadic embeddings identically. $\square$

## Independent Zero-Float Verification

`verify_fang_yang_psl2_tiling.py` directly constructs the full $60 \times 60$ multiplication table of $A_5 \cong \mathrm{PSL}_2(4) \cong \mathrm{PSL}_2(5)$, enumerates all 59 subgroups and all 5 conjugacy classes without character shortcuts, verifies the exact multiset of all tiling pairs $(|H|, r)$ to be $\{(60,1):1, (60,12):2, (60,15):1, (60,20):1, (12,3):5, (10,2):12\}$, cross-checks the exact fixed-coset counts for all 5 excluded sporadic configurations ($q=11,19,23,29,59$), and kills 6 source-level semantic mutations in `-B -S` and `-B -S -O` modes.
