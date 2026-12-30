# The signs in Francone's spherical-minor identities

## Abstract

For the choices of positive systems and representatives in Francone's *Generalised spherical minors and their relations*, arXiv:2407.15114v2, the two generators for the pair \((E_6,F_4)\) have different signs. In Bourbaki numbering, the sign for \(b=\varpi_6\) is \(+1\), although the defining sum has five terms. This disproves Conjecture 1.0.3. We determine the coefficient for every generator in the classification: the predicted parity works in every other case. The computation compares two lifts on an extremal weight line. Its input is the original compatible pinning; no minors are rescaled.

## 1. Statement and normalization

Let \(G\) be a complex, simply connected semisimple group and \(H\) the spherical subgroup of minimal rank in [F]. We use the representatives and sets in §§4.2–4.7 of that paper. In particular \(z\) is the specified minimal-length representative of the open orbit and \(y=z^{-1}\); an arbitrary change of \(z\) is not part of the statement. Let \(b\) be a free generator of the monoid of spherical dominant weights, \(h=b^*=-w_0 b\), and choose \(v_b\in V(b)^H\setminus0\). Write \(L(f)=f(v_b)\) for the associated invariant functional on \(V(b)^*=V(h)\). Let \(\phi\) be the \(yUy^{-1}\)-fixed covector normalized by \(L(\phi)=1\); its weight is \(yh\). For a simple reflection use
\[
 n_i=x_i(-1)x_{-i}(1)x_i(-1).
\]
Write \(n_x\) for its product along a **reduced** word for \(x\). Definition 3.0.2 of [F] sets
\[
 \widetilde w=n_y n_{y^{-1}wy}n_y^{-1},
 \qquad \Delta^b_w(g)=\phi(\widetilde w^{-1}g v_b).
\]
In particular \(\Delta^b_w(1)=L(\widetilde w\phi)\), not a coefficient computed by simply replacing \(\widetilde w\) with \(n_w\).

**Theorem.** In Theorem 1.0.2 of [F], with the data of its indicated sections, the exact signs are as follows.

| Pair | Generator \(b\) | \(\lvert U_b\rvert\) | \(\epsilon_b\) |
|---|---|---:|---:|
| \(G=H\) | none | — | — |
| \((H\times H,H)\), diagonal | \((\varpi_i,\varpi_i^*)\) | 2 | \(+1\) |
| \((\mathrm{SL}_{2n},\mathrm{Sp}_{2n})\), \(n\ge2\) | \(\varpi_{2k},\ 1\le k<n\) | 3 | \(-1\) |
| \((\mathrm{Spin}_{2n},\mathrm{Spin}_{2n-1})\), \(n\ge4\) | \(\varpi_1\) | \(n\) | \((-1)^n\) |
| \((\mathrm{Spin}_7,G_2)\) | \(\varpi_3\) | 4 | \(+1\) |
| \((E_6,F_4)\) | \(\varpi_1\) | 5 | \(-1\) |
| \((E_6,F_4)\) | \(\varpi_6\) | 5 | **\(+1\)** |

These are the simple-subgroup cases of [F, Theorem 1.0.1]; products introduce no new signs by pullback from the factors as in its introduction. The range of \(k\) is the one used in §4.3, not the misprinted bound in (8). The assertion concerns the coefficient in the identity when the length-additivity hypotheses of [F, Theorem 1.0.2] hold. In computing the coefficient it suffices to take \(w=e\), which satisfies these hypotheses.

The same parity question also occurs in Luca Francone’s [doctoral thesis](https://drive.google.com/file/d/1fvXzHi19zfqAPdcOECMIL3eFZQBHHcWw/view), Conjecture 11.0.4; its Remark 14.2.1 gives the identity-evaluation reduction, not a determination of the exceptional signs.

## 2. A comparison on one weight line

Set \(w=\widehat w_b\), \(v=y^{-1}wy\). For the non-diagonal cases the reduction in [F, §4.1, Claim 3 and Remark 4.1.1] gives
\[
 \epsilon_b=\Delta^b_w(1).
\]
Indeed the normalized minor with index \(e\) has value one; at the identity all terms indexed by \(U_b\setminus\{e\}\) vanish, since at least one factor has nonzero restricted weight. The remaining monomial on the right is one. This reduction does not determine the sign. In contrast, the *ordinary* representative \(n_w\) fixes \(L\), because \(w\in W_H\) and \(n_w\in H\) by [F, Lemma 3.1.8]. This is where the compatibility of the pinnings is essential.

All the highest weights \(h\) used below outside the diagonal case are minuscule. Use the minuscule basis \(m_\xi\) of \(V(h)\) indexed by \(Wh\), relative to the fixed pinned simple generators. In this basis the raising and lowering operators have coefficient one when an edge exists. Thus for \(p=\langle\xi,\alpha_i^\vee\rangle\),
\[
 n_i m_\xi=
 \begin{cases}
   -m_{s_i\xi},&p=-1,\\
   m_{s_i\xi},&p=0,1 .
 \end{cases}                                                  \tag{1}
\]
This is [G, Definition 2.2, Lemma 3.1] with **\(t=-1\)**, not Geck's abbreviation \(n_i(1)\). It also follows by multiplying the three specified unipotents on each two-dimensional root string; a one-dimensional string is fixed. Applying the pinned model to the given compatible generators is valid for any such pinning: identification of the Chevalley generators with these generators transports both the module and its weight basis. In particular (1) does not assume that all matrix entries of the ambient group's input pinning are positive.

For a reduced word \(x=s_{i_l}\cdots s_{i_1}\), let \(N(x,\xi)\) count the negative pairings in (1) while reflecting \(\xi\) in the order \(i_1,\ldots,i_l\). Equivalently it counts the positive roots \(\beta\) with \(x\beta<0\) and \(\langle\xi,\beta^\vee\rangle<0\): the tested coroots in the original coordinates are conjugates of \(\alpha_{i_j}^\vee\) by the inverse of the preceding partial product. They enumerate precisely these inversion coroots. In particular \(N(x,h)=0\) for dominant \(h\).

**Lift comparison.** For the non-diagonal rows the sign is
\[
 \epsilon_b=(-1)^{N(y,vh)+N(w,yh)}.                         \tag{2}
\]
Indeed \(\phi=c n_y m_h=c m_{yh}\), with the scalar fixed by \(L(\phi)=1\). Acting by \(\widetilde w\) gives \(c n_y n_v m_h\), while acting by \(n_w\) gives \(c n_w n_y m_h\). Both lie on the line of weight \(yvh=wyh\). By (1) their ratio is the right side of (2). Applying \(L\) to the latter vector gives 1 by \(H\)-invariance, and to the former gives \(\epsilon_b\). This also explains why the ordinary lift always returns \(+1\), which agrees on positive rows but does not establish their sign.

## 3. The exceptional rows

We give the counterexample first. Write a string of indices for the product of simple reflections in the displayed order, with its rightmost factor acting first. For \(E_6\) the edges are \(13,34,24,45,56\). Use Dynkin labels \(x_j=\langle\xi,\alpha_j^\vee\rangle\). To execute a letter \(i\), record \(x_i\), then replace
\[
 x_j\leftarrow x_j-x_i\langle\alpha_i,\alpha_j^\vee\rangle
 \quad\text{simultaneously for all }j.                       \tag{3}
\]
The paper fixes \(y=153423454316\) in §4.6. For \(b=\varpi_6\), \(h=\varpi_1\),
\[
 v=13425431,\qquad w=163561.
\]
For \(b=\varpi_1\) one applies the diagram permutation \((16)(35)\) to the letters of \(v\) in the **conjugated** simple system, not to \(y\); one obtains \(v=65423456\), \(w=35\), \(h=\varpi_6\). These words for \(w\) can be checked without assuming equivariance of the normalization. On the regular label vector \((1,1,1,1,1,1)\), both \(yvy^{-1}\) and the displayed ordinary word for \(w\) give respectively \((-1,1,-1,5,-1,-1)\) and \((2,1,-1,3,-1,2)\) in the two cases. The stabilizer of a regular vector is trivial. The displayed words for \(y,v,w\) are reduced: testing their letters from right to left on the regular vector gives only positive pre-reflection labels (equivalently, a gallery crossing a new wall at each step).

| \(b\) | \(yh\) | \(vh\) |
|---|---|---|
| \(\varpi_6\) | \((-1,0,0,0,0,1)\) | \((-1,0,0,0,0,1)\) |
| \(\varpi_1\) | \((-1,0,1,0,-1,1)\) | \((1,0,0,0,0,-1)\) |

Here is the entire sign computation from (3). A zero is a fixed string and contributes no sign.

| \(b\) | labels for \(y\) acting on \(vh\), in application order | labels for \(w\) acting on \(yh\) | negative counts |
|---|---|---|---|
| \(\varpi_6\) | \(1,-1,-1,-1,0,1,1,0,0,-1,1,0\) | \(-1,1,1,-1,0,0\) | \(4,2\) |
| \(\varpi_1\) | \(-1,1,1,1,0,-1,-1,0,0,1,-1,0\) | \(-1,1\) | \(4,1\) |

For \(\varpi_6\) the common terminal label is \((0,0,1,0,-1,0)\). The two lifts agree on the normalized line, so \(\Delta^{\varpi_6}_{w}(1)=+1\). But the five indices in the conjugated Coxeter system are \(e,1,31,431,2431\); their lengths are distinct. Thus \((-1)^{|U_b|}=-1\). For the other generator the terminal label is \((0,0,-1,0,1,0)\) and the sign is negative. The original claim of a sign in \(\{\pm1\}\) is unaffected.

One can also obtain the counterexample without evaluating the ordinary lift. Rescale the model functional so that \(L(m_A)=1\), where \(A=yh=(-1,0,0,0,0,1)\); this makes \(m_A\) the normalized covector. Put \(B=(1,0,-1,0,1,-1)\) and \(C=(0,0,1,0,-1,0)\). In the compatible pinning the two folded raising operators are \(E_1+E_6\) and \(E_3+E_5\); the functional annihilates their images. Apply the first to the basis weight \(s_6A=(-1,0,0,0,1,-1)\) and the second to \(s_3C=(1,0,-1,1,-1,0)\). Their images are respectively \(m_B+m_A\) and \(m_C+m_B\), by the simple raising rule. Hence \(L(m_C)=L(m_A)=1\). The word \(n_y n_v\) carries \(m_h\) to \(+m_C\) (four negative steps). This gives the same positive value directly from a 27-dimensional representation.

For \((B_3,G_2)\) the long vertices are 1 and 2. Section 4.7 gives \(y=323\), \(v=323123\), \(w=13\), and \(h=\varpi_3\). In (3) use \(\langle\alpha_2,\alpha_3^\vee\rangle=-2\) and \(\langle\alpha_3,\alpha_2^\vee\rangle=-1\). Then \(yh=(1,0,-1)\), \(vh=(0,0,-1)\); the two pre-reflection lists are \((-1,-1,-1)\) and \((-1,1)\), respectively. The exponent in (2) is four. The four indices in the conjugated system are \(e,3,23,323\), as required.

## 4. The infinite families

**Symplectic subgroup.** Put \(m=n-k\), \(d=2m\), \(\bar r=2n+1-r\). In the standard subset realization of the weights of \(h=\varpi_d\), the initial subset is \([1,d]\). Pairing with the coroot of \(e_i-e_j\) is the occupancy of \(i\) minus that of \(j\). Section 4.3 and the choice of \(z\) in Example 2.2.4 (the permutation displayed in §2.2) give
\[
 y=[1,\bar1,2,\bar2,\ldots,n,\bar n],\quad
 v=s_d s_{d+1}s_{d-1}s_d,\quad
 w=(m,m+1)(\overline{m+1},\bar m).
\]
The subset for \(vh\) is obtained by removing \(d-1,d\) and inserting \(d+1,d+2\). To count \(N(y,vh)\), look for positions \(p<q\) with \(p\) empty, \(q\) occupied and \(y(p)>y(q)\). Only \(p=d-1,d\) and \(q=d+1,d+2\) can occur. The position \(d-1\) has image \(m\), smaller than both images on the right; the position \(d\) has image \(\bar m\), larger than both. Thus the count is two, including when \(m=1\) or \(m=n-1\). The subset for \(yh\) is the union of the pairs \(r,\bar r\) with \(1\le r\le m\). The two disjoint simple transpositions of \(w\) have pairings of opposite sign on this subset, so \(N(w,yh)=1\). Equation (2) gives \(-1\), independent of \(n,k\). There are three indices: \(e,s_d,s_{d+1}s_d\) in the conjugated system. This includes the determinant example of [F, Example 4.3.1].

**Orthogonal subgroup.** In type \(D_n\) set \(h=e_1=\varpi_1\) and take the branch roots \(\alpha_{n-1}=e_{n-1}-e_n\), \(\alpha_n=e_{n-1}+e_n\). Section 4.5 gives \(y=s_{n-1}\cdots s_1\), so \(yh=e_n\), and \(w=s_n s_{n-1}\), so \(w e_n=-e_n\) and \(vh=-e_1\). Along \(y\) acting on \(-e_1\), the intermediate weights are \(-e_1,-e_2,\ldots,-e_n\). Every step has negative pairing. Along \(w\) acting on \(e_n\), the pairings are \(-1,+1\). Formula (2) gives \((-1)^n\); \(U_b\) consists of the \(n\) successive prefixes in application order of the path from \(e_1\) to \(e_n\).

**Diagonal and trivial pairs.** The diagonal set is \(\{e,(s_i,e)\}\), not a singleton. Under [F, Lemma 4.2.2] the coefficient is the positive unit in the generalized-minor identity of Fomin and Zelevinsky [FZ, Theorem 1.17], in all types and for every simple root, without any minuscule hypothesis. When \(H=G\) there is no nonzero generator. This exhausts the classification and proves the theorem.

## 5. Two low-rank qualifications

The vector representation in the orthogonal calculation descends to the special orthogonal group. The pair \((\mathrm{SO}_6,\mathrm{SO}_5)\) can also be checked through the central isogenies \(\mathrm{Spin}_6\simeq\mathrm{SL}_4\), \(\mathrm{Spin}_5\simeq\mathrm{Sp}_4\): identifying nodes \(1,2,3\) of \(D_3\) with nodes \(2,3,1\) of \(A_3\) sends the vector weight to \(\varpi_2\) (the second exterior power) and \(y=s_2 s_1\) to \(s_3 s_2\) (matching the \(n=2\) symplectic representative), while the central kernel \(\{\pm I\}\) acts trivially on \(\bigwedge^2\mathbb{C}^4\), so the coefficient descends and is \(-1\). Alternatively the explicit vector calculation above applies to the labeled diagram \(D_3\).

In contrast, \((\mathrm{SO}_5,\mathrm{SO}_4)\) is **not** a minimal-rank pair and has no coefficient in [F, Theorem 1.0.2]. Both groups have rank two. A flag whose stabilizer contains a maximal torus of the smaller group is therefore a torus-fixed flag of the larger group. The stabilizer in \(\mathrm{SO}_4\) contains its torus and the two positive \(D_2\) root spaces of the chosen chamber; its orbit has dimension two, whereas the \(B_2\) flag variety has dimension four. Thus such an orbit is not open. The same positive-root argument separates \(B_n/D_n\) from \(D_n/B_{n-1}\). The pair \((\mathrm{Spin}_7,G_2)\) is genuinely a spin example and is not inferred from an \(\mathrm{SO}_7\) vector calculation.

### References

[F] L. Francone, *Generalised spherical minors and their relations*, J. Pure Appl. Algebra **229** (2025), 107989, [DOI](https://doi.org/10.1016/j.jpaa.2025.107989). All section numbers, words and conventions in this note refer to [arXiv:2407.15114v2](https://arxiv.org/abs/2407.15114v2).

[FZ] S. Fomin and A. Zelevinsky, *Double Bruhat cells and total positivity*, J. Amer. Math. Soc. **12** (1999), 335–380, [Theorem 1.17](https://arxiv.org/abs/math/9802056).

[G] M. Geck, *Minuscule weights and Chevalley groups*, [arXiv:1603.07179](https://arxiv.org/abs/1603.07179), Definition 2.2 and Lemma 3.1.
