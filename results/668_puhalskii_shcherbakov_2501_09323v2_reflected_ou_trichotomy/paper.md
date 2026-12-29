# A recurrence criterion for reflected graph Ornstein–Uhlenbeck diffusions

## Abstract

For a finite connected graph, we classify the normally reflected diffusion with generator second-order part \(\Delta\) (noise coefficient \(\sqrt2\)) and linear drift \((\alpha I+\beta A)x\) in the positive orthant. At the positive-interaction spectral threshold the process is null recurrent, not transient as proposed by Puhalskii and Shcherbakov. On the competitive axis the graph has two relevant invariants: the greatest neighborhood deficiency of a nonempty independent set, and the longest strictly nested chain attaining it. At deficiency two, three nested maximizing sets suffice for transience, whereas one or two do not. The proof compares the energy of radial cutoffs with that of a family of curves in logarithmic coordinates. It also identifies graph-dependent exceptions to a stated integrability criterion.

## 1. Classification

Let \(G=(V,E)\) be finite, connected, simple, undirected, \(n=|V|\ge2\), \(A\) its adjacency matrix, and \(\nu\) its largest eigenvalue. On \(H=[0,\infty)^n\), consider
\[
 dX=DX\,dt+\sqrt2\,dB+dL,\qquad D=\alpha I+\beta A.
\]
The coordinates of \(B\) are independent standard Brownian motions. Each \(L_i\) is continuous, nondecreasing, starts at zero, and increases only at \(X_i=0\). Write \(U(x)=x^\top D x/2\), \(\rho=e^U\), and \(m(dx)=\rho(x)\,dx\).

For a nonempty independent set \(I\), let \(N(I)\) be the set of vertices adjacent to a vertex of \(I\). Set
\[
 d=\max_I\bigl(|I|-|N(I)|\bigr),\qquad
 \ell=\max\{s:I_1\subsetneq\cdots\subsetneq I_s,\ 
 |I_j|-|N(I_j)|=d\text{ for every }j\}.
\]
Here and throughout the chain consists of **nonempty independent sets**. The empty set would give an erroneous lower bound of zero on \(d\). Thus \(\max(0,d)\) is the familiar critical difference of a graph [Levit–Mandrescu]; the negative values retained here distinguish finite mass.

**Theorem.** For every starting point the following table holds. In each positive recurrent case the unique stationary probability is \(m/m(H)\).

| Parameters | Type |
|---|---|
| \(\alpha<0,\ \alpha+\beta\nu<0\) | Positive recurrent |
| \(\alpha<0,\ \alpha+\beta\nu=0\) | Null recurrent |
| \(\alpha<0,\ \alpha+\beta\nu>0\); or \(\alpha>0\) and any \(\beta\); or \(\alpha=0,\ \beta>0\) | Transient |
| \(\alpha=\beta=0\) | Null recurrent for \(n=2\); transient for \(n\ge3\) |
| \(\alpha=0,\ \beta<0,\ d<0\) | Positive recurrent |
| \(\alpha=0,\ \beta<0,\ d>2\), or \(d=2,\ \ell\ge3\) | Transient |
| All remaining \(\alpha=0,\ \beta<0\) | Null recurrent |

Within the connected-graph scope \(n\ge 2\) (which guarantees a simple positive Perron mode; no classification for reducible graphs is asserted), parts 1 and 2 of Conjecture 1 in the arXiv v2 statement [PS, §6] hold, and part 3 holds with its non-strict spectral inequality replaced by a strict one. Here we identify the invariant probability density \(m/m(H)\) of the continuous diffusion whenever \(m(H)<\infty\) (matching the finite-\(Z\) density in [PS, Theorem 5.1]); we do not claim a weak-convergence proof for discrete stationary distributions across the newly identified finite-mass competitive regimes. The published conjecture does not specify the entire \(\alpha=0\) line.

## 2. Reversibility and capacity

The coordinatewise Skorokhod map is Lipschitz on finite time intervals. With globally Lipschitz drift it gives a unique nonexplosive solution by iteration and Gronwall's inequality; see also [PS, (3.2)]. In the interior the backward generator is
\[
 {\cal L}f=\Delta f+Dx\cdot\nabla f=\rho^{-1}\operatorname{div}(\rho\nabla f).
\]
For compactly supported smooth functions satisfying the normal Neumann condition, integration by parts gives \(-\int g{\cal L}f\,dm=\int\nabla g\cdot\nabla f\,dm\). On a face the forward current is \(J=Dx\,\rho-\nabla\rho=0\); the condition is **not** \(\partial_i\rho=0\). In particular, at \(x_i=0\) both terms of the normal current are \(\beta(Ax)_i\rho\).

For clarity, the closed form in use is the closure of restrictions of compactly supported smooth functions on \(\mathbb R^n\), with energy \({\cal E}(f)=\int_H|\nabla f|^2\,dm\) on \(L^2(m)\). These test functions need not vanish or have zero derivative at a face: the boundary condition is natural, not absorbing. Local comparability of \(\rho\) to a positive constant and reflection/mollification on bounded boxes give closability, regularity and local Sobolev approximation. The associated diffusion is the stated SDE: localizing coordinates in a box, integration by parts gives
\[
 {\cal E}(x_i,g)=-\int_H (Dx)_i\,g\,dm-\int_{x_i=0}g\rho\,d\sigma .
\]
By the coordinate Fukushima decomposition and Revuz-sign identification [FOT, Ch. 5, §§5.2 and 5.4], the associated form process has drift \((Dx)_i dt\), a nondecreasing continuous face additive functional \(+dL_i\) supported on \(\{x_i=0\}\), and martingale bracket \(2\delta_{ij}\,dt\) by the energy-measure identity. Surface measures here have locally finite energy by the local Sobolev trace inequality; pairwise face intersections carry zero surface measure and no extra corner mass. Localization on bounded boxes and pathwise uniqueness of the Skorokhod SDE identify the Dirichlet-form process with the SDE solution quasi-everywhere up to lifetime, and nonexplosion yields a conservative symmetric semigroup with invariant measure \(m\) (even when \(m(H)=\infty\)). On the selected pathwise-unique strong Skorokhod solution from any fixed starting point \(x\in H\), let \(\tau_R\) be the first exit time from the outer boundary of \([0,R]^n\): on \([0,t\wedge\tau_R]\) the bounded drift allows a two-sided Girsanov equivalence with normally reflected Brownian motion, and taking the union over \(\{\tau_R>t\}\) as \(R\to\infty\) via nonexplosion yields equivalence of the unstopped finite-time path laws. Because normally reflected Brownian motion has a strictly positive product Neumann transition density and zero mass on the faces at every positive time \(t>0\), the transition law \(P_t(x,\cdot)\) of the SDE is equivalent to Lebesgue measure on the open orthant for every \(x\in H\). This proves irreducibility and, by the Markov property at time \(t>0\), transfers the form's \(m\)-almost-everywhere recurrence or transience conclusion to every starting point \(x\in H\).

We use the energy-sequence recurrence criterion [FOT, §1.6] (compare also the whole-space capacity tests in [Ichihara, §1; Pinsky, Ch. 6]): for an irreducible conservative regular diffusion of the preceding kind (with \(\sigma\)-finite invariant measure \(m\)), recurrence is equivalent to zero capacity to infinity of every compact box \(K\subset H\), where capacity to infinity is the infimum of \({\cal E}(f)\) over compactly supported functions equal to one on a neighborhood of \(K\), without an \(L^2\) term. Indeed, compactly supported cutoffs equal to one on an exhausting sequence of boxes with vanishing energy directly supply the [FOT, §1.6] recurrence sequence; conversely, given a recurrence sequence \(u_k\in[0,1]\) converging a.e. to \(1\) with \({\cal E}(u_k)\to0\) and a smooth compactly supported \(\chi\) equal to \(1\) near \(K\), the glued cutoffs \(f_k=\chi+(1-\chi)u_k\) are compactly supported, equal \(1\) near \(K\), and satisfy \({\cal E}(f_k)\le 2{\cal E}(u_k)+2\int_{\operatorname{supp}\nabla\chi}|1-u_k|^2|\nabla\chi|^2\,dm\to 0\). Locally Lipschitz cutoffs suffice, by approximation and truncation. In particular a uniform positive lower bound on the energy for one box implies transience. Finite \(m\) implies recurrence (ordinary cutoffs of slope \(O(R^{-1})\) suffice) and positive recurrence. In the recurrent case the invariant measure of the irreducible recurrent process is unique up to scale; infinite \(m\) then means null recurrence. Equivalently one may use the Harris recurrence version of these conclusions, since the transition kernels have positive densities in the measure-equivalence sense above.

## 3. The spectral boundary

When \(\alpha<0\), \(\beta\ge0\), and \(\alpha+\beta\nu<0\), the quadratic form is strictly negative definite. For \(\beta<0,\ \alpha<0\) one instead uses \(x^\top A x\ge0\) on \(H\); hence \(2U\le\alpha|x|^2\) there, irrespective of the spectrum on the rest of space. Both cases have finite \(m\). As another check, \({\cal L}|x|^2=2n+2x^\top D x\) has no face local-time contribution.

At \(\alpha<0,\ \alpha+\beta\nu=0\), let \(v>0\) be a unit Perron vector. Then \(\beta>0\), \(Dv=0\), and \(D|_{v^\perp}\) is strictly negative definite. In coordinates \(x=sv+z\), \(z\perp v\), the density is just \(\exp(z^\top Dz/2)\). Every orthant section at fixed \(s=v\cdot x\) has mass per unit \(ds\) bounded above by the full transverse Gaussian integral. For all sufficiently large \(s\) it contains a fixed transverse unit ball, so that its mass is also bounded below by a positive constant. Thus \(m(H)=\infty\). The cutoff equal to one for \(s\le R\), zero for \(s\ge2R\), linear between, has energy \(O(R^{-1})\); its support is compact since \(v>0\). This proves null recurrence. The reflected Perron projection itself need not be Brownian motion, nor does this energy argument require it to be.

Whenever \(U\) is positive at some point of the open orthant, there is a solid subcone of directions \(\theta\) on which \(U(r\theta)\ge c r^2\), \(c>0\). For a cutoff equal to one near its radius-one cross section, Cauchy–Schwarz along each ray bounds the radial energy below by \((\int_1^\infty e^{-cr^2}r^{1-n}dr)^{-1}>0\). Integrating over the subcone proves transience. If \(\alpha>0\), a coordinate axis has positive quadratic form, and continuity supplies interior directions even for arbitrarily negative \(\beta\). If \(\alpha+\beta\nu>0\) the Perron direction works. These cover the noncritical transient rows apart from the zero-drift and competitive cases. For \(\alpha=\beta=0\), folding ordinary \(n\)-dimensional Brownian motion coordinatewise gives normal reflection; the usual dimension threshold and infinite Lebesgue measure give the stated classification.

## 4. The competitive axis: mass of a logarithmic shell

Fix \(c=-\beta>0,\ \alpha=0\), and write \(M(x)=\max_{\{i,j\}\in E}x_ix_j\), \(r=\max_i x_i\), \(t=\log r\). We first replace \(\rho=\exp(-c\sum_{\{i,j\}\in E}x_ix_j)\) by the indicator of \(M\le1\). Let \(B_0(t)\,dt\) denote the Lebesgue mass of the resulting shell. For \(t>0\), put \(y_i=\log x_i\). The strictly positive \(y_i\)'s form a nonempty independent set \(S\). Except on null hyperplanes they have a unique order \(u_1>\cdots>u_s>0\), corresponding to vertices \(v_1,\ldots,v_s\). Put \(u_1=t,\ u_{s+1}=0,\ g_j=u_j-u_{j+1}\), and \(I_j=\{v_1,\ldots,v_j\}\). For each \(w\notin S\) define \(m_w=\max(\{0\}\cup\{u_j:v_j\sim w\})\). The hard constraint is precisely \(y_w\le-m_w\), independently for each such \(w\). Integrating \(e^{y_w}\,dy_w\) gives \(e^{-m_w}\). Consequently the shell mass in this order is exactly
\[
 \int_{\substack{g_j\ge0\\\sum_jg_j=t}}
 \exp\!\left(\sum_{j=1}^s d_j g_j\right)\,dg,\qquad
 d_j=|I_j|-|N(I_j)|.
 \tag{1}
\]
Here \(dg\) is the product of all but one gap differential, not Euclidean surface area; the omitted gap is determined by the sum. The Jacobian is one and \(\sum_j u_j-\sum_w m_w=\sum_j d_jg_j\) by counting layers. For a singleton order the integral denotes its integrand.

Let \(a=\max_j d_j\) and \(b\) be the number of occurrences of \(a\). After fixing the nonmaximizing gaps \(v\), the maximizing gaps form a simplex of coordinate volume \((t-\sum v)^{b-1}/(b-1)!\). The remaining integral has weight \(e^{at}\prod_j e^{-(a-d_j)v_j}\). Upper-bound by integrating each \(v_j\) to infinity; for a lower bound restrict each to \([1,2]\). Thus this order contributes \(\asymp e^{at}t^{b-1}\) as \(t\to\infty\), with the same proof when there are no inferior gaps. Summing the finitely many orders gives
\[
 B_0(t)\asymp e^{dt}t^{\ell-1}.
 \tag{2}
\]
Indeed, maximizing prefixes form a nested chain, and conversely each maximizing chain occurs as prefixes of an ordering of its largest independent set (insert the differences successively).

The density \(B(t)\,dt\) for \(m\) satisfies the same estimate. The lower bound follows from \(\rho\ge e^{-c|E|}\) on \(M\le1\). For the upper bound use
\[
 \rho\le e^{-cM}=\int_0^\infty c e^{-cq}{\bf1}_{M\le q}\,dq .
\]
Homogeneity sends the shell density for \(M\le q\) to \(q^{n/2}B_0(t-\tfrac12\log q)\). For \(q\le e^{2t}\), (1)–(2) give the bound \(C e^{dt}(1+t)^{\ell-1}q^{(n-d)/2}(1+|\log q|)^{\ell-1}\); this last factor is integrable against \(c e^{-cq}\,dq\) since \(d\le n\). For \(q>e^{2t}\) the full shell has density \(ne^{nt}\) and the exponential tail in \(q\) makes this contribution negligible. Bounded \(t\ge0\) in the upper estimate may be included by increasing \(C\). We have proved
\[
 B(t)\asymp e^{dt}t^{\ell-1}\quad(t\to\infty).
 \tag{3}
\]
In particular \(m(H)<\infty\) exactly when \(d<0\), since the remaining cube \(r\le1\) has finite mass.

## 5. Sharpness of the resistance test

At a unique maximum coordinate, \(|\nabla t|=e^{-t}\). Ties have zero volume. A cutoff \(f=F(t)\) therefore has tail energy \(\int |F'(t)|^2 e^{-2t}B(t)\,dt\). With \(T\) large, choose a cutoff decreasing from one to zero on \([T,T']\), with slope proportional to the negative reciprocal of \(e^{-2t}B(t)\), or equivalently use its smooth comparison from (3). Letting \(T'\to\infty\) proves recurrence if
\[
 \int_T^\infty e^{(2-d)t}t^{1-\ell}\,dt=\infty .
 \tag{4}
\]
A finite radial test integral alone would not prove transience. The matching lower bound requires paths that actually explore the logarithmic widths of the shells.

Choose an order in (1) attaining \(a=d,\ b=\ell\). Parametrize curves for \(t\ge T>4s+1\) as follows. Inferior gaps \(g_j\) are fixed parameters in \([1,2]\); call their sum \(C_0\). The \(\ell\) best gaps are \((t-C_0)p_j\), where \(p_j>0,\ \sum p_j=1\). Take \(p\) in a compact subsimplex of positive relative volume in its interior (a point for \(\ell=1\)). For each \(w\notin S\) put \(y_w=-m_w-z_w\), with \(z_w\in[1,2]\), and reconstruct \(x\) by exponentiating. The collective parameter \(\eta\) ranges over a fixed bounded set of positive \((n-1)\)-dimensional coordinate volume \(V_0\), counting zero-dimensional factors with unit mass. The map \((t,\eta)\mapsto x(t,\eta)\) is injective away from endpoints: logs, their order, individual gaps and the slacks recover all parameters. Every edge product is at most one. The ordered positive logs are partial suffix sums of gaps; each \(m_w\) is zero or the first adjacent positive log in this fixed order. Hence \(|\partial_t y_i|\le1,\ x_i\le e^t\), and \(|\partial_t x|\le\sqrt n\,e^t\).

In logarithmic variables the Jacobian of the change to gaps and negative-coordinate slacks is one. Replacing the best gaps by \(t\) and \(\ell-1\) shares contributes \((t-C_0)^{\ell-1}\); the inferior gaps and slacks have identity diagonal blocks. Exponentiation contributes \(\exp(\sum_j d_jg_j-\sum_w z_w)\asymp e^{dt}\), uniformly on the parameter set. Consequently the weighted Jacobian \(J=\rho(x)|\det(\partial x/\partial(t,\eta))|\asymp e^{dt}t^{\ell-1}\).

If (4) is finite, choose a compact box containing all initial cross-section points \(x(T,\eta)\) in its neighborhood. For any smooth compactly supported cutoff equal to one there, the fundamental theorem of calculus along each curve and then Cauchy–Schwarz give
\[
 V_0\le \int\!\!\int |\nabla f(x)|\,|\partial_t x|\,dt\,d\eta
 \le {\cal E}(f)^{1/2}
 \left(\int\!\!\int \frac{|\partial_t x|^2}{J}\,dt\,d\eta\right)^{1/2}.
\]
The second factor is bounded by a constant times the square root of the integral in (4), independent of \(f\). This proves positive capacity and transience. Combining (3)–(4), recurrence occurs for \(d<2\) or \(d=2,\ell\le2\); separating the finite-mass cases completes the proof.

## 6. Checks and consequences

* For \(K_2\) the competitive-axis invariants are \(d=0,\ell=1\); the process is null recurrent. For \(K_3\), \(d=-1\) and the process is positive recurrent. In fact integrating the third coordinate gives \(Z=c^{-1}\int_0^\infty\int_0^\infty e^{-cxy}(x+y)^{-1}dx\,dy=\pi^{3/2}/(2c^{3/2})\), by \(x=su,\ y=s(1-u)\). This contradicts the necessity direction of [PS, Lemma 5.2] for the **continuous** integral.
* For the star \(K_{1,m}\), \(m\ge2\), all leaves together uniquely maximize the deficiency, so \(d=m-1,\ell=1\). Three leaves give null recurrence, four give transience. At fixed deficiency two the chain length really matters. To a center with three leaves attach \(q=0,1,2\) extra paths of length two, meeting only at the center. A set omitting the center that uses only original leaves and path endpoints achieves deficiency two exactly when it contains all three leaves and an arbitrary subset of the endpoints. More generally, if it contains an intermediate vertex instead of the corresponding endpoint, that arm too contributes at most zero to the deficiency (one selected, its opposite vertex neighboring); the center is charged once when any original leaf or intermediate vertex is selected. Attaining two still forces all three original leaves, and then each arm can supply at most one extra selected vertex. Sets containing the center have negative deficiency: they omit all three original leaves and all intermediate vertices, and can add only endpoints. Thus \(d=2,\ \ell=q+1\): the first two graphs are null recurrent and the last is transient.
* The proof does not require a Gaussian covariance on the entire ambient space. For \(K_2,\alpha=-1,\beta=-2\), for example, \(D\) has eigenvalues \(1,-3\); the orthant density is integrable nevertheless. Conversely the discrete and continuous critical laws cannot just be identified: the lattice potential includes the additional linear term \(-\alpha\sum x_i/2\) at unit lattice spacing, which disappears in the diffusion scaling [PS, §5].

### References

[PS] A. Puhalskii and V. Shcherbakov, *A diffusion limit for Markov chains with log-linear interaction on a graph*, Markov Processes Relat. Fields 31 (2025), 127–142. [arXiv:2501.09323v2](https://arxiv.org/abs/2501.09323v2); [journal DOI](https://doi.org/10.61102/1024-2953-mprf.2025.31.2.003).

[FOT] M. Fukushima, Y. Oshima and M. Takeda, *Dirichlet Forms and Symmetric Markov Processes*, 2nd revised and extended ed., de Gruyter, 2011, §§1.6, 5.2, 5.4.

K. Ichihara, *Some global properties of symmetric diffusion processes*, Publ. RIMS 14 (1978), 441–486. [Publisher](https://ems.press/journals/prims/articles/2894).

R. G. Pinsky, *Positive Harmonic Functions and Diffusion*, Cambridge University Press, 1995, Ch. 6, §4. [Chapter](https://doi.org/10.1017/CBO9780511526244.007).

W. Kang and K. Ramanan, *Characterization of stationary distributions of reflected diffusions*, Ann. Appl. Probab. 24 (2014), 1329–1374. [Preprint](https://arxiv.org/abs/1204.4969), Cor. 3.4 (adjoint boundary conditions).

S. Janson, V. Shcherbakov and S. Volkov, *Long term behaviour of a reversible system of interacting random walks*, [arXiv:1810.01229](https://arxiv.org/abs/1810.01229), Thms. 2.3 and 6.1 (discrete state space).

C. E. Valencia and R. H. Villarreal, *Explicit representations by halfspaces of the edge cone of a graph*, [arXiv:math/0506281](https://arxiv.org/abs/math/0506281), Cor. 3.8 of the arXiv version (related independent-set inequalities for edge cones; not a stochastic capacity criterion).


V. E. Levit and E. Mandrescu, *Critical independent sets and König–Egerváry graphs*, [arXiv:0906.4609](https://arxiv.org/abs/0906.4609).
