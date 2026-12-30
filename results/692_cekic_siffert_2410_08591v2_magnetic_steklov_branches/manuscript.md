# Recovering branch expansions from the magnetic Steklov spectrum on a surface

## Abstract

The magnetic Steklov spectrum of a compact oriented Riemannian surface is an unlabelled union of two asymptotic branches per boundary circle. Within the class of magnetic surfaces with pairwise distinct boundary lengths and normalized fluxes avoiding a quarter and three quarters modulo integers, the unlabelled spectrum uniquely determines, for each boundary length, the affine frequency lattices together with the full inverse-power asymptotic series attached to each lattice. When the two lattices on a circle coincide (zero or half flux), the spectrum determines the unordered pair of full series, counted with multiplicity, in a single common frequency coordinate. The proof requires no rational-independence assumption on the boundary lengths. By contrast, recovering coefficients with physically prescribed directional signs fails already on the Euclidean unit disk with zero boundary flux, as an immediate consequence of the conjugation symmetry and leading formulas established in the source paper.

## 1. Data and statement

Let \(M\) be a smooth compact oriented Riemannian surface with nonempty boundary, \(A\) a smooth purely imaginary one-form, and \(q\) a smooth real-valued function on \(M\). Assume that zero is not a Dirichlet eigenvalue of \((d+A)^*(d+A)+q\). The magnetic Dirichlet-to-Neumann operator \(\Lambda_{g,A,q}\) maps a smooth boundary function to the outward magnetic normal derivative of its harmonic extension at energy zero. Throughout, all spectra are understood as multisets with multiplicity.

For each boundary circle \(N_j\), write \(a_j = 2\pi/\ell(N_j)\) for the frequency step, and let
\[
  \alpha_j = p_j + \frac{1}{2\pi i}\int_{N_j} A \in [0, 1)
\]
be the normalized flux lift determined by the unique integer \(p_j \in \mathbb{Z}\) placing \(\alpha_j\) in \([0,1)\). By [1, Theorem A], each boundary circle contributes a signed-integer indexed asymptotic family whose positive and negative rays correspond to the two orientations of the boundary covariable. Setting \(n = |n_{\mathrm{signed}}| \in \mathbb{Z}_{>0}\) on each ray and taking the matching dimensional offset lifts \(u_{j,\pm} = \pm a_j \alpha_j\), the branch eigenvalues satisfy, through every finite order \(k_0 \ge 0\),
\[
  \lambda_{j,\pm}(n) \sim a_j n + u_{j,\pm} + \sum_{d \ge 1} \beta_{j,\pm,d}\, n^{-d},
  \qquad \beta_{j,\pm,d} = b_{d+1}^{(j)}(\pm 1),
\]
where the error after the \(n^{-d}\) term is \(O(n^{-d-1})\). No convergence of the formal series is assumed. Changing the integer lift \(p_j\) shifts \(n_{\mathrm{signed}}\) by an integer (acting in opposite directions on the two positive-ray indices) and transforms the higher coefficients by formal substitution. To eliminate this indexing gauge, set the intrinsic frequency coordinate \(x = a_j n + u_{j,\pm}\) and rewrite each branch as
\[
  \lambda_{j,\pm}(n) \sim x + H_{j,\pm}(x), \qquad
  H_{j,\pm}(x) = \sum_{d \ge 1} h_{j,\pm,d}\, x^{-d}.
\]
An affine lattice here means a two-sided lattice \(a_j\mathbb{Z} + u_{j,\pm}\); only its positive tail contributes to the large eigenvalues. The formal series \(H_{j,\pm}(x)\), called the *mark* of the branch, is expressed in the physical energy coordinate \(x\) rather than a branch-dependent integer index. Opposite directional branches on the same boundary circle may carry distinct marks.

**Theorem.** *Within the class of compact oriented Riemannian surfaces with magnetic potentials satisfying the assumptions of [1, Theorem C(2)]—namely, pairwise distinct boundary lengths and normalized fluxes \(\alpha_j \notin \{1/4, 3/4\}\) (while allowing \(\alpha_j \in \{0, 1/2\}\))—the unlabelled magnetic Steklov spectrum \(\mathrm{Spec}(\Lambda_{g,A,q})\) uniquely determines, for each boundary length \(\ell(N_j)\), the marked-lattice pair*
\[
  \big\{(a_j\mathbb{Z} + u_{j,+},\, H_{j,+}),\;
         (a_j\mathbb{Z} + u_{j,-},\, H_{j,-})\big\}
\]
*as a two-element multiset. More precisely:*
1. *If the two lattices \(a_j\mathbb{Z} + u_{j,\pm}\) are distinct (i.e., \(\alpha_j \notin \{0, 1/2\}\)), each full formal series \(H_{j,\pm}\) is uniquely assigned to its specific affine lattice.*
2. *If the two lattices coincide (i.e., \(\alpha_j \in \{0, 1/2\}\)), the unordered pair \(\{H_{j,+}, H_{j,-}\}\) of complete formal series—counted with multiplicity—is uniquely determined in the single common coordinate \(x\) on that lattice.*

*Consequently, for any choice of residue representatives and integer-ray indexing conventions, the corresponding coefficient sequences \((\beta_{j,\pm,d})_{d\ge 1}\) are determined by formal substitution; at coincident half flux, choosing two opposite lifts \(\pm a_j/2\) still entails an arbitrary assignment between the two recovered marks. Thus the answer to the inverse question in [1, §1.5] is **yes** for the intrinsic marked-lattice pairs within the class of [1, Theorem C(2)], and **no** if physically prescribed directional labels \(\pm 1\) are required (Section 4).*

This theorem is a statement of identifiability from the exact spectrum within the class of [1, Theorem C(2)], not from its equivalence class under perturbations tending to zero (a close almost bijection can erase all negative powers). The examples following [1, Theorem C] show that uniqueness does not persist among arbitrary competitors outside that class, which is why the comparison is restricted to two magnetic surfaces satisfying the hypotheses of [1, Theorem C(2)], matching [1, Lemma 4.6(3), equations (4.2) and (4.4)].

The question of determining all coefficients \((b_k^{(j)})_{k\ge 0}\) from \(\mathrm{Spec}(\Lambda_{g,A,q})\) under the assumptions of Theorem C(2) was raised in [1, §1.5], where the authors suggested adapting [2, Proposition 6.3]. By [1, Theorem C(2)] (proved via [1, Lemma 4.1 Step 1] for irrational-rotation density, [1, Lemma 4.3] for unmarked progressions, [1, Lemma 4.5] for rational-ratio partitioning, and [1, Lemma 4.6(3)] for paired length-holonomy separation), the spectrum already determines the boundary lengths and the conjugate holonomy pairs—hence the exact multiset of affine lattices for each length—when comparing two surfaces in this class. In the unmagnetized setting, the leading length-progression inverse problem was studied in [3, §2.3 and Remark 2.10], and [2, Proposition 6.3, equation (25), proof Step 3] extracts joint asymptotic prefixes and multiplicities along isolated subsequences for unions of sequences with leading terms \(j\alpha_m\), zero constant offset, and paired coincident entries through the given order. In the magnetic case, branch-dependent constant shifts \(u_{j,\pm}\) and genuinely distinct directional tails require both residuewise recovery of complete marks in the energy coordinate \(x\) and a complex-character inversion that separates the two asymmetric directional marks on each circle without any incommensurability hypothesis.

## 2. Reading complete marks above a common residue

Fix two surfaces in the class of [1, Theorem C(2)] having the same unlabelled spectrum. By [1, Theorem C(2)], they share the exact list of steps \(a_j\) and, for each step, the exact unordered pair of two-sided affine lattices \(a_j\mathbb{Z} + u_{j,\pm}\). Partition the finite set of steps \(a_j\) into equivalence classes under the relation \(a_j / a_{j'} \in \mathbb{Q}\).

Fix one commensurability class and pick a common positive period \(T > 0\) such that \(T/a_j \in \mathbb{Z}_{>0}\) for every step \(a_j\) in the class (for example, choosing a base step \(a_0\) and writing \(a_i/a_0 = p_i/q_i\) in lowest terms, \(T = a_0 \operatorname{lcm}_i p_i\) works). Every affine lattice in this class is a finite union of residue classes modulo \(T\). Let \(V \subset [0, T)\) be the finite set of distinct residues modulo \(T\) occurring in this class. For each \(v \in V\), we recover the multiset of complete marks \(H\) attached to the branches whose lattices contain \(v + T\mathbb{Z}\).

Set \(x_n = v + nT\) for \(n \in \mathbb{Z}_{>0}\). Choose \(\delta > 0\) strictly smaller than one quarter of every positive circular gap in \(V\) (including the gap \(T\) if \(|V| = 1\)). Then every center from the same commensurability class distinct from \(x_n\) lies at distance strictly greater than \(4\delta\) from \(x_n\).

Now consider any affine lattice \(u' + a'\mathbb{Z}\) belonging to a foreign commensurability class. Necessarily \(T/a' \notin \mathbb{Q}\), because otherwise \(a'/a_0 = (T/a_0)/(T/a') \in \mathbb{Q}\), contradicting that \(a'\) lies in a different class. Provided \(6\delta < a'\), the condition \(\operatorname{dist}(x_n, u' + a'\mathbb{Z}) \le 3\delta\) defines an arc of length \(6\delta/a'\) for the irrational rotation \(n \mapsto n(T/a') + (v-u')/a' \bmod 1\). By equidistribution of one-dimensional irrational rotations (every nontrivial character average vanishes as a bounded geometric sum divided by \(N\), and interval indicators are approximated from above and below by trigonometric polynomials), the limiting density of indices \(n\) falling within \(3\delta\) of \(u' + a'\mathbb{Z}\) equals \(6\delta/a'\). No joint equidistribution or multi-dimensional rational independence is required: shrinking \(\delta > 0\) further so that
\[
  \sum_{\text{foreign lattices}} \frac{6\delta}{a'} < 1,
\]
the finite union bound yields a set \(S_v \subset \mathbb{Z}_{>0}\) of positive lower density on which every foreign lattice center lies at distance strictly greater than \(3\delta\) from \(x_n\). Crucially, \(S_v\) depends only on the known lattices, not on the unknown marks.

Because there are finitely many branches and each branch satisfies \(\lambda - x = O(x^{-1})\) uniformly as \(x \to \infty\), there exists \(n_0\) such that for every branch, all eigenvalues with center above \(x_{n_0} - 4\delta\) lie within \(\delta/2\) of their own centers, and all finitely many initial or nonpositive eigenvalues lie strictly below \(x_{n_0} - \delta\). Hence for every \(n \in S_v\) with \(n \ge n_0\), the open spectral window \((x_n - \delta, x_n + \delta)\) contains precisely the eigenvalues belonging to the branches passing through \(x_n\), counted with multiplicity, and no others.

For each such \(n \in S_v\), order the \(M_v\) eigenvalues in \((x_n - \delta, x_n + \delta)\) in nondecreasing order:
\[
  y_{n,1} \le y_{n,2} \le \cdots \le y_{n,M_v}.
\]
Any two distinct formal marks \(P(x) = \sum_{d\ge 1} p_d x^{-d}\) and \(Q(x) = \sum_{d\ge 1} q_d x^{-d}\) differ at some minimal index \(r\), so the corresponding eigenvalues satisfy \((p_r - q_r) x_n^{-r} + O(x_n^{-r-1})\) and maintain a fixed strict order for all sufficiently large \(n\). Since there are finitely many branches, all distinct marks appearing above \(v\) separate strictly beyond a single threshold \(n_1 \ge n_0\). For \(n \ge n_1\), the \(r\)-th ordered value \(y_{n,r}\) can switch only among branches sharing the *identical* complete formal mark; all branches in such an identical-mark group satisfy a common \(O(x_n^{-d-1})\) remainder bound at every fixed order \(d \ge 1\). Consequently, for each \(r \in \{1, \dots, M_v\}\), the coefficients of the \(r\)-th mark in lexicographic order are uniquely determined recursively by
\[
  h_{r,d} = \lim_{\substack{n \to \infty \\ n \in S_v}}
            x_n^d \left( y_{n,r} - x_n - \sum_{k=1}^{d-1} h_{r,k} x_n^{-k} \right),
  \qquad d = 1, 2, \dots.
\]
Equivalently, one may extract the multiset of jets truncated to any fixed order \(D\) (following the prefix-extraction scheme of [2, proof of Proposition 6.3, Step 3]), and since only finitely many branches occur, the consistent projections across all \(D \ge 1\) determine the exact multiset of complete marks. Write \(m_v(H) \in \mathbb{Z}_{\ge 0}\) for the multiplicity of a complete mark \(H\) above \(v \in V\).

## 3. Separating a marked pair of affine lattices

Fix the commensurability class and one complete mark \(H\) occurring in it. Each count \(m_v(H)\) is the sum of indicator contributions from all branches in this class carrying mark \(H\) (a coincident pair of branches on the same circle carrying the same mark \(H\) contributes \(2\) to each of its residues).

Order the boundary circles in this commensurability class by strictly decreasing step size \(a_j\); strictness holds because the boundary lengths are pairwise distinct. We proceed inductively from largest to smallest step. At a given stage, suppose all larger steps in the class have already been resolved, and let \(m'_v(H)\) denote the residual counts after subtracting their known contributions. Let \(a\) be the largest remaining step, and define the complex character sum
\[
  F_a(H) = \frac{a}{T} \sum_{v \in V} m'_v(H)\, e^{2\pi i v / a}.
\]
Because \(T/a \in \mathbb{Z}_{>0}\), the character \(v \mapsto e^{2\pi i v/a}\) is well defined on \(\mathbb{R}/T\mathbb{Z}\). Consider any remaining branch of strictly smaller step \(a' < a\) and shift \(u'\). Its residues in \([0, T)\) form a progression \(u'_0 + k a'\) for \(k = 0, 1, \dots, L-1\) where \(L = T/a' \in \mathbb{Z}_{>0}\). Since \(0 < a'/a < 1\), the ratio \(e^{2\pi i a'/a}\) is strictly different from \(1\), while its \(L\)-th power is \(e^{2\pi i L a'/a} = e^{2\pi i T/a} = 1\). Therefore its geometric character sum vanishes identically:
\[
  \sum_{k=0}^{L-1} e^{2\pi i (u'_0 + k a')/a} = e^{2\pi i u'_0/a}\, \frac{e^{2\pi i T/a} - 1}{e^{2\pi i a'/a} - 1} = 0.
\]
By contrast, a branch of step \(a\) and shift \(u\) has \(T/a\) residues in \([0,T)\), each congruent to \(u \pmod a\), so it contributes \((T/a) e^{2\pi i u/a}\) to the unnormalized sum and therefore \(e^{2\pi i u/a}\) to \(F_a(H)\).

Let \(\theta \in [0, 1/2]\) be the unique representative in \([0, 1/2]\) of the conjugate flux orbit \(\{\alpha, 1-\alpha\} \bmod 1\) for the circle of step \(a\), and set \(z = e^{2\pi i \theta}\). Let \(c_+, c_- \in \{0, 1\}\) count whether the mark \(H\) occurs on the affine lattices \(a\mathbb{Z} + a\theta\) and \(a\mathbb{Z} - a\theta\), respectively.
- **Distinct lattices (\(\theta \notin \{0, 1/2\}\)):** By the hypothesis of [1, Theorem C(2)], \(\theta \ne 1/4\) as well. We have
  \[
    F_a(H) = c_+ z + c_- \bar{z}
           = (c_+ + c_-)\cos(2\pi\theta) + i(c_+ - c_-)\sin(2\pi\theta).
  \]
  Viewing \(F_a(H) \in \mathbb{C} \cong \mathbb{R}^2\), the real \(2 \times 2\) coefficient matrix of \((c_+, c_-)\) has determinant \(-2\cos(2\pi\theta)\sin(2\pi\theta) = -\sin(4\pi\theta)\), which is nonzero because \(\theta \in (0, 1/2) \setminus \{1/4\}\). Hence both \(c_+\) and \(c_-\) are uniquely determined, including when \(c_+ = c_- = 1\).
- **Coincident lattices (\(\theta \in \{0, 1/2\}\)):** Here \(a\mathbb{Z} + a\theta = a\mathbb{Z} - a\theta\) and \(z = \bar{z} = \pm 1\), so \(F_a(H)/z = c_+ + c_- \in \{0, 1, 2\}\) uniquely determines the combined multiplicity of \(H\) on the coincident lattice.

Performing this calculation for every mark \(H\) determines the exact marked-lattice pair for step \(a\) (and in the coincident case, the combined counts \(c_+ + c_-\) suffice to subtract the exact contribution of step \(a\) at every residue \(v \in V\) without splitting the two branches). Repeating down the remaining steps in the class, and then across all commensurability classes, proves the theorem.

To convert a recovered mark \(H(x) = \sum_{k\ge 1} h_k x^{-k}\) back to integer-ray coefficients \(\beta_d\) for a chosen lift \(h = u/a\) (so \(x = a(n+h)\)), expand \((1 + h/n)^{-k}\) binomially to obtain
\[
  \beta_d = \sum_{k=1}^{d} h_k\, a^{-k} \binom{d-1}{k-1} (-h)^{d-k},
  \qquad d \ge 1.
\]
This lower-triangular map has nonzero diagonal entries \(a^{-d}\) and is therefore invertible once a lift \(h\) is fixed. Note that at coincident half flux (\(\theta = 1/2\)), the two opposite integer-ray lifts \(h = +1/2\) and \(h = -1/2\) act by distinct substitutions on the same affine lattice; hence the intrinsic unordered invariant is the pair of full marks in the single common coordinate \(x\), and assigning those two marks to the two opposite lifts still involves an arbitrary choice (whereas independently pairing sorted \(\beta_d\) lists order by order can yield invalid combinations).

## 4. A prescribed physical orientation is not audible

For a single boundary component, [1, Remark 5.1] already notes via [1, Proposition 2.1] that complex conjugation prevents the spectrum from distinguishing the sign of the holonomy or of the integrated normal magnetic field in the first three asymptotic terms. Combining [1, Theorem A] with [1, Proposition 2.1] immediately shows that recovering the physically labelled coefficients \(b_k^{(j)}(+1)\) fails even at zero normalized flux and fixed canonical lift \(p = 0\).

On the oriented Euclidean unit disk \(\mathbb{D} = \{x^2 + y^2 \le 1\}\) with \(q = 0\) and nonzero real parameter \(t \ne 0\), define the smooth purely imaginary one-form
\[
  A_t = i t (1 - x^2 - y^2)(x\,dy - y\,dx).
\]
In polar coordinates with positive boundary angle \(\varphi\), \(A_t = i t (r^2 - r^4)\,d\varphi\), so \(A_t\) vanishes identically on \(\partial\mathbb{D}\) and has normalized flux \(\alpha = 0\) with canonical lift \(p = 0\). Zero is not a Dirichlet eigenvalue of \((d + A_t)^*(d + A_t)\): any zero-trace harmonic function satisfies \(\int_{\mathbb{D}} |d_{A_t} u|^2 = 0\), forcing \(u\) to be parallel with vanishing boundary value and hence \(u \equiv 0\). Along \(\partial\mathbb{D}\) with outward unit normal \(\nu = \partial_r\), one computes \(\iota_\nu dA_t = -2it\,d\varphi\), whose boundary integral is \(-4\pi it\). By [1, Theorem A], the first negative-power coefficients are
\[
  b_2(+1) = t, \qquad b_2(-1) = -t.
\]
(This also follows directly from the radial variational energy of Fourier modes \(e^{\pm i n\varphi}\) at fixed \(t\), yielding \(\lambda_{\pm n} = n \pm t/n + O_t(n^{-2})\).) By [1, Proposition 2.1], complex conjugation intertwines \(\Lambda_{g, A_t, 0}\) and \(\Lambda_{g, A_{-t}, 0}\) antiunitarily, so both operators have identical real spectra with multiplicities and identical zero flux lift \(p = 0\), yet opposite values of \(b_2(+1)\) while sharing the same unordered pair \(\{t, -t\}\). This negative observation is an immediate corollary of [1, Proposition 2.1 and Theorem A] and clarifies why the natural marked-lattice quotient in Section 1 is sharp.

We emphasize that the positive theorem recovers the full asymptotic normal-form coefficients attached to the frequency lattices; it does not invert the boundary jet of the original metric and magnetic potential, nor does it characterize when the spectrum is eventually an exact union of arithmetic progressions.

## References

1. M. Cekić and A. Siffert, Magnetic Steklov problem on surfaces, *Journal of Functional Analysis* **289** (2025), no. 12, article 111159, 47 pp. [DOI: 10.1016/j.jfa.2025.111159](https://doi.org/10.1016/j.jfa.2025.111159).
2. J. Lagacé and S. St-Amant, Spectral invariants of Dirichlet-to-Neumann operators on surfaces, *Journal of Spectral Theory* **11** (2021), no. 4, 1627--1667. [DOI: 10.4171/JST/382](https://doi.org/10.4171/JST/382).
3. A. Girouard, L. Parnovski, I. Polterovich, and D. A. Sher, The Steklov spectrum of surfaces: asymptotics and invariants, *Mathematical Proceedings of the Cambridge Philosophical Society* **157** (2014), no. 3, 379--389. [DOI: 10.1017/S030500411400036X](https://doi.org/10.1017/S030500411400036X).
