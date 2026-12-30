# A prefix obstruction for equivariant quantum lens spaces

## Abstract

The two directions of Eilers and Zegers' proposed regular-language classification of equivariant quantum lens spaces are incompatible. Building on the full-corner graph presentation and terminal-weight quotient exact sequences of Hong and Szymański [3] together with the gauge-invariant ideal lattice of Bates, Pask, Raeburn, and Szymański [2], we track the canonical circle action through the prefix quotient and show that deleting the last weight is an intrinsic circle-equivariant quotient. The printed language admits the word $1010$ but excludes $101$, although any nontrivial realization of $1010$ necessarily descends to a nontrivial realization of $101$. This refutes Conjecture 7.4 of [1] without assuming that an isomorphism of dimension quadruples lifts. The same obstruction applies to the modulo-eight version of Conjecture 7.5, while the mixed-modulus $(8,5)$ print version fails by single-level circle-kernel orders. Independently, an admissible-path count modulo $15$ separates conditions (V) and (VI) in dimension five, refuting Conjecture 7.2. No classification by a replacement language is asserted.

## 1. The prefix quotient

Throughout, internal theorem, definition, and conjecture numbers follow the published version of record [1] unless arXiv v2 is explicitly noted. Fix $0<q<1$. Write $A_r(m)$ for the quantum lens-space algebra with its canonical circle action, where $m=(m_1,\ldots,m_s)$, each $m_i$ is a unit modulo $r$, and the dimension is $2s-1$. The full-corner graph-algebra realization of quantum lens spaces, their primitive-ideal layer structure, and the short exact sequence deleting the terminal weight (with kernel $C(\mathbb T)\otimes\mathcal K$) were established by Hong and Szymański [3, Equations (18) and (24), Lemma 2.1, and Proposition 2.6]; see also Crisp [4, Theorem 4.6] for general corners of graph algebras. In the equivariant formulation of [1, Definition 1.1 and (1.1)], $A_r(m)$ is the gauge-invariant corner $pC^*(E)p$ of the skew-product graph $E$ with
$$
 E^0=\{(i,t):1\leq i\leq s,\ t\in\mathbf Z/r\},\qquad
 (i,t)\longrightarrow(j,t+m_i)\quad(i\leq j),
 \qquad p=\sum_{i=1}^s p_{(i,0)}.
$$
There is one edge for each indicated choice. The circle action is the restriction of the ordinary gauge action on the skew-product graph algebra $C^*(E)$, not the ordinary edge action on the compressed admissible-path graph.

Our contribution in this section is to record that the terminal-weight quotient of [3] is canonically preserved by *arbitrary* circle-equivariant isomorphisms between quantum lens spaces (even across different moduli of equal length), yielding the equivariant prefix functor needed in Section 2.

**Lemma.** For $1\leq h<s$, a circle-equivariant isomorphism $A_r(m)\cong A_r(n)$ induces a circle-equivariant isomorphism between the quantum lens spaces associated to the first $h$ entries $(m_1,\ldots,m_h)$ and $(n_1,\ldots,n_h)$. The same assertion about truncation holds for a circle-equivariant isomorphism between different moduli when both weight vectors have $s$ entries and all weights are units in their respective rings.

*Proof.* Because each weight $m_i$ is a unit modulo $r$, each level $i$ is a single directed $r$-cycle. A hereditary subset of $E^0$ containing one vertex of level $i$ must contain all of level $i$ and all vertices of every higher level $j\ge i$; hence the hereditary subsets are precisely the terminal unions of entire levels, including the empty set. Every such terminal union is automatically saturated, because any vertex outside it emits at least one edge within its own level. By [2, Theorem 4.1(a)], the gauge-invariant ideals of $B=C^*(E)$ therefore form a finite chain of length $s+1$. The projection $p$ is full (compare [3, Lemma 2.1]): the ideal it generates contains every vertex projection $p_{(i,t)}$ by following the intra-level path $\mu$ from $(i,0)$ to $(i,t)$ via $s_\mu^* p_{s(\mu)} s_\mu = p_{r(\mu)}$.

On a full corner $pBp$, the ideal lattice maps $I\mapsto pIp$ and $J\mapsto\overline{BJB}$ are mutually inverse inclusion-preserving bijections: compressing $\overline{BJB}$ recovers $\overline{(pBp)J(pBp)}=J$, while approximating $1_B$ by finite sums $\sum b_k p c_k$ shows $\overline{B(pIp)B}=I$. Since $p$ is fixed by the gauge action, both bijections commute with the circle action. In particular, the unique position of each gauge-invariant ideal in the chain is intrinsic to the equivariant corner $A_r(m)$. Write $I_h$ for the gauge-invariant ideal determined by the terminal levels $h+1,\ldots,s$. By [2, Theorem 4.1(b)], the quotient $B/I_h$ is equivariantly isomorphic on edge and vertex generators to the graph $C^*$-algebra on the first $h$ levels, matching the quotient exact sequence of [3, Equation (24)]. The induced quotient of the corner is $(p+I_h)(B/I_h)(p+I_h)$, whose unit projection is the sum of the surviving zero-coordinate projections over levels $1,\ldots,h$. By [1, (1.1)], this corner with its induced circle action is $A_r(m_1,\ldots,m_h)$. Applying the equivariant isomorphism to the matching chain positions yields the lemma. $\square$

## 2. A two-word obstruction

For $r=5$, normalize each consecutive window of four weights by multiplying it by the inverse of its first entry modulo $5$. The type of a window is its row in [1, Table 3]; distinct rows are disjoint. Type $0$ consists of all six permutations of the four units beginning with $1$, and type $1$ consists of $(1,2,3,1)$ and $(1,3,2,1)$. Types $2$ and $3$ will not enter the argument. Nontriviality means that the two entire weight vectors are not scalar multiples of one another by a single unit modulo $r$; it is a condition on the parameter vectors, not on whether the isomorphism is the identity map. A weight vector of length $s$ (dimension $2s-1$) produces a pattern word of length $s-3$.

**Theorem.** Conjecture 7.4 of [1], as printed, is false.

*Proof.* The printed regular language in [1, Conjecture 7.4, p. 40] is
$$
0^*\vee 0^*1\vee 0^*(10(00)^*)^*0^*\vee 0^*20^*\vee 0^*30^*.
$$
The word $1010$ belongs to this language: take two copies of the factor $10(00)^*$ with no external zeroes. The word $101$ does not belong to it: it contains two ones, neither branch using $2$ or $3$ can produce it, $0^*1$ has only one $1$, and every nonempty concatenation of $10(00)^*$ ends in $0$.

If the realization assertion of Conjecture 7.4 holds for $1010$, choose a nontrivial equivariant isomorphism $A_5(m)\cong A_5(n)$ realizing $1010$, where $m,n$ have seven entries (dimension thirteen). By the lemma, their six-entry prefixes induce a circle-equivariant isomorphism $A_5(m_1,\ldots,m_6)\cong A_5(n_1,\ldots,n_6)$ in dimension eleven. The surviving windows are precisely the first three windows, so the prefix pair has pattern $101$. Suppose the prefixes differed by an overall unit scalar $a\in(\mathbf Z/5)^\times$, i.e., $n_i=am_i$ for $1\le i\le 6$. Because the final four-window $(m_4,m_5,m_6,m_7)$ and $(n_4,n_5,n_6,n_7)$ both have type $0$, their first three entries are three distinct units modulo $5$ and uniquely determine the fourth entry as the sole remaining unit. Multiplication by the unit $a$ permutes the four units, forcing $n_7=am_7$ as well, contradicting nontriviality of $(m,n)$. Thus the shorter pair is a nontrivial equivariant isomorphism realizing the excluded word $101$, refuting the necessity direction. Conversely, if no nontrivial realization of $1010$ exists, the realization direction fails directly. These two alternatives are exhaustive. $\square$

Concretely, the only normalized candidates for the longer word $1010$ are $1231432$ and $1321423$ (digits denote entries modulo $5$); their six-entry prefixes are $123143$ and $132142$. To list them, start with either normalized type-$1$ quadruple, append the unique missing unit at each $0$, and repeat the first entry of the current quadruple at each $1$, checking its two middle entries after normalization. Thus the obstruction is not a shortage of local parameter choices, nor does it decide which of these two dimensions first violates the classification. More generally, the word pairs $0^j1010$ and $0^j101$ produce the identical incompatibility in dimensions $13+2j$ and $11+2j$ for every $j\ge 0$, so raising the dimension threshold cannot repair the statement.

**Modulo eight (Conjecture 7.5).** In arXiv v2 [1, p. 41], both spaces in Conjecture 7.5 have modulus $8$. In the journal version of record [1, pp. 40–41], the displayed statement prints moduli $8$ and $5$, although the surrounding table and discussion concern modulus $8$. In the same-modulus $(8,8)$ reading, the binary portion of the printed language is unchanged and type $0$ still consists of four distinct units modulo $8$; hence the lemma and the last-window argument above yield the exact same contradiction (without needing to merge the three separate zero-type rows), with normalized $1010$ candidates $1371573$ and $1731537$. In the literal mixed-modulus $(8,5)$ print reading, no circle-equivariant isomorphism can exist at all: truncating by the lemma to the first level yields the one-vertex corner of a directed $r$-cycle, which is $C(\mathbb T)$ generated by the full $r$-cycle unitary $U$ satisfying $\gamma_z(U)=z^r U$. Its circle action has kernel precisely the group $\mu_r$ of $r$-th roots of unity, so an equivariant isomorphism would identify $\mu_8$ with $\mu_5$, which is impossible.

## 3. A composite-modulus obstruction in dimension five

**Proposition.** For $r=15$, the triples $m=(1,2,8)$ and $n=(1,2,11)$ satisfy condition (VI) but not condition (V) of [1, §7]. Hence Conjecture 7.2 of [1] is false.

*Proof.* Both triples consist of three distinct units modulo $15$, and their consecutive differences $(1,6)$ and $(1,9)$ both have greatest common divisors $(1,3)$ with $15$. This is precisely the first alternative of condition (VI). We count, in the multiset of [1, Definition 1.5 and Notation 1.6] (Definition 1.4 and Notation 1.5 in arXiv v2), admissible paths of length $0\pmod{15}$ from the first level to the third level. Put $w=(1,2,c)$ with $c\in\{8,11\}$, and write $[z]$ for the least nonnegative residue of $z$ modulo $15$.

For a direct path jumping from level $1$ to level $3$, choose $x\in\{0,\ldots,14\}$ self-loops at level $1$. The final self-loop count at level $3$ is uniquely $z=[-c^{-1}(x+1)]$, giving length residue $[x+1+z]$. For a path passing through level $2$, fix $x,t\in\{0,\ldots,14\}$ self-loops at levels $1$ and $3$. Set
$$
 u=[-8(x+1)],\qquad v=[-8ct-1].
$$
Since $8\equiv 2^{-1}\pmod{15}$, the required number of self-loops at level $2$ is $y=[u+v]$. On entering level $2$ at coordinate $x+1$, precisely $u$ self-loops reach the zero vertex $(2,0)$, so the path factors through $(2,0)$ if and only if $y\ge u$; with $0\le v<15$, admissibility (avoiding $(2,0)$) is therefore equivalent to the carry condition $u+v\ge 15$ of [1, §5]. Its length residue is $[x+t+2+y]$.

| $c$ | Direct at $0$ | Via middle at $0$ | Total at $0$ | All direct | All via middle |
|---|---:|---:|---:|---:|---:|
| $8$  | $1$ | $6$ | $7$ | $15$ | $105$ |
| $11$ | $5$ | $4$ | $9$ | $15$ | $105$ |

As a global check on the last two columns, the direct paths give one path for each of the $15$ choices of $x$; for paths via the middle level, since $2$ and $c$ are units modulo $15$, the map $(x,t)\mapsto (u,v)$ is a coordinatewise bijection on $(\mathbf Z/15)^2$, and each $u\in\{0,\ldots,14\}$ admits exactly $u$ values of $v$ with $u+v\ge 15$, yielding $\sum_{u=0}^{14} u = 105$ admissible paths across all residues.

One may verify the middle zero-residue column directly: when $u+v\ge 15$, the length vanishes modulo $15$ precisely when $x+t+2+u+v\equiv 0\pmod{15}$. Substituting the definitions gives $-7(x+1)+(1-8c)t\equiv 0\pmod{15}$, so each $t$ determines a unique candidate $x=[13(1-8c)t-1]$ (as $7^{-1}\equiv 13\pmod{15}$), which survives if and only if $u+v\ge 15$. For $c=8$ the surviving values are $t\in\{1,2,4,6,8,12\}$ (giving $6$ paths); for $c=11$ they are $t\in\{4,7,13,14\}$ (giving $4$ paths). Combined with the direct counts ($1$ for $c=8$ at $x=14$, and $5$ for $c=11$ at $x\in\{2,5,8,11,14\}$), the total multiplicities at length $0\pmod{15}$ are $7$ and $9$. Since condition (V) requires equality separately for each endpoint pair, (V) fails while (VI) holds. No claim of equivariant non-isomorphism between $A_{15}(1,2,8)$ and $A_{15}(1,2,11)$ follows merely from the failure of (V). $\square$

For context, the authors' supplementary worksheet [5] describes its composite-modulus comparison as dimension five, but its displayed calls in the performed-experiments section pass $k=1$, whereas `GetUniverse(r,k)` supplies $k+1$ weights (pairs, i.e., dimension three, rather than triples). This observation concerns the posted printout only. The obstructions above do not settle Conjecture 7.6 of [1].

## References

1. S. Eilers and S. E. Zegers, *Equivariant Isomorphism of Quantum Lens Spaces of Low Dimension*, Commun. Math. Phys. **407**(9) (2026), Article 192. [DOI](https://doi.org/10.1007/s00220-026-05709-y); [arXiv:2408.17386v2](https://arxiv.org/abs/2408.17386v2).
2. T. Bates, D. Pask, I. Raeburn, and W. Szymański, *The $C^*$-algebras of row-finite graphs*, New York J. Math. **6** (2000), 307–324, Theorem 4.1(a,b). [Publisher](https://nyjm.albany.edu/j/2000/6-14.html).
3. J. H. Hong and W. Szymański, *Quantum lens spaces and graph algebras*, Pacific J. Math. **211**(2) (2003), 249–263, Equations (18) and (24), Lemma 2.1, and Proposition 2.6. [DOI](https://doi.org/10.2140/pjm.2003.211.249).
4. T. Crisp, *Corners of graph algebras*, J. Operator Theory **60**(2) (2008), 253–271, Theorem 4.6. [arXiv:math/0503626](https://arxiv.org/abs/math/0503626).
5. S. Eilers and S. E. Zegers, *Equivariant Isomorphism of Quantum Lens Spaces of Low Dimension* (Maple supplementary worksheet PDF printout, cited as Ref. 14 of [1]). [ERDA](https://sid.erda.dk/share_redirect/B4fQXYgeGy/EZdeployfinal.pdf).
