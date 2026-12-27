# Unconditional Equivalence of Selflessness and Uniform Selflessness Without Fiber-Norm Continuity (`arXiv:2612.40162v1`)

## Target Problem, Exact Citation & Scope Boundaries

**Felipe Flores, Ben Hayes, Aareyan Manzoor, and Christopher Schafhauser**, *Selflessness with Respect to a Family of Traces*, [`arXiv:2612.40162v1 [math.OA; math.FA]`](https://arxiv.org/abs/2612.40162v1) (24 December 2026, 47 pages), open question immediately following **Theorem 1.1** (Section 1, pp. 2–3):

> *"We do not know if selflessness of $(A, K)$ implies that $(A, K)$ is uniformly selfless when the additional assumption of (iii) [that $\tau \mapsto \|\pi_\tau(a)\|$ is continuous for all $a \in A$] is dropped."*

**Main Verdict (Unconditional Affirmative Resolution)**:
For **every** unital $C^*$-algebra $A$ and nonempty weak-$^*$ compact faithful family of tracial states $K \subset T(A)$, **selflessness of $(A, K)$ unconditionally implies uniform selflessness of $(A, K)$**, with **no** continuity assumption on the GNS fiber norms $\tau \mapsto \|\pi_\tau(a)\|$, and no separability, metrizability, exactness, or countable-ultrafilter assumption.

**Honest Scope Boundaries**:
- This settles **Theorem 1.1(iii)(a)** without fiber-norm continuity (combining with [FHMS, Prop. 4.8] for full unconditional equivalence).
- It does **not** remove the continuity assumption from **Theorem 1.1(iii)(b)** (pureness via [FHMS, §8.1], where closed-set ideal identification and Lemma 8.8 / Prop. 8.10 use upper semicontinuity independently), nor does it imply that coefficient GNS norms become continuous (ruled out by [FHMS, Thm. 5.14 & Prop. 5.16]).
- Prior art on ideal exactness and rank-one prefix contractions in pointed reduced free products ([Skoufranis, `1202.5455`, Thm. 2.1.3 & §2.2]), strong convergence ([Pisier], [Hayes §§2.2–2.3], [Gao–Kunnawalkam Elayavalli]), and scalar Toeplitz semicircular models ([Robert §§2–3]) is explicitly credited.

## Core Proof Mechanism (in `proof.md`)

1. **Scalar Toeplitz Trace-Kernel Corner (Lemma 1)**: Given any unital $C^*$-algebra $D$ with a possibly nonfaithful tracial state $x$ and $J = \ker \pi_x$, in the universal scalar Toeplitz algebra $T_x(D) = C^*(D, t \mid t^* d t = x(d)1)$ with semicircular subalgebra $S_x(D) = C^*(D, s)$ ($s = t + t^*$), the relations $jt = t^* j = 0$ and normal-order rewriting $t = s - t^*$ force $J T_x(D) J \subseteq J$ and show that the entire Toeplitz ideal $L = \mathrm{ideal}_{T_x(D)}(J) = \overline{\operatorname{span}}\, S_x(D) J S_x(D)$ already lies inside $S_x(D)$. When $Z(D/J) = \mathbb{C}1$, $S_x(D)/L \cong (D/J, \bar{x}) * (C([-2,2]), \nu)$ with faithful reduced free trace $\omega$.
2. **Kernel Identification via Exterior Four-Factor Sandwiching (Lemma 2)**: If two representations $\rho_1, \rho_2$ of $S_x(D)$ have kernels contained in $L$ and agree on $J$, then for $h \in \ker\rho_1$, $j,k \in J$, and $a_1,a_2,b_1,b_2 \in S_x(D)$, $(a_1 j a_2) h (b_1 k b_2) = a_1 (j (a_2 h b_1) k) b_2 \in S_x(D)(J \cap \ker\rho_2)S_x(D) \subseteq \ker\rho_2$; passing to closures yields $L h L \subseteq \ker\rho_2$, and a two-sided approximate unit of $L$ gives $\ker\rho_1 = \ker\rho_2$.
3. **Moving-Trace Localization Without Continuity (Theorem)**: For any moving family $y_i \in K$ with ultralimit $x = \lim_{\mathcal{U}} y_i$, both the actual norm-ultraproduct semicircular map $R_1$ and the free fiber reference map $R_2$ annihilate $C_0(K \setminus \{x\}) S(E)$ and factor through the central localization $q_{\mathrm{loc}} : S_x(A) \twoheadrightarrow S(E)_x$ (without identifying central and GNS fibers). Faithfulness of the reduced free trace $\omega$ on $S_x(A)/L$ (via the second quotient $Q : S_x(A) \twoheadrightarrow S_x(A)/L$) forces $\ker\rho_k \subset L$; equal moving norms $\lim_{\mathcal{U}} \|\pi_{y_i}(j)\|$ give equal kernels on $J$, hence equal kernels on all of $S_x(A)$ by Lemma 2, yielding pointwise ultraproduct norm equality and uniform selflessness after pushing forward to Haar unitaries $u_i = \exp(2\pi i F_\nu(z_i))$.

## Independent Blind Referee & Verification Record

- **Independent Zero-Code Adversarial Blind Referee**: Passed with **`MINOR_REVISION` (`0 P0 / 0 P1 / 3 P2`)**; all 3 P2 clarifications (explicit four-outside-factors computation in Lemma 2, distinct notation for $q_{\mathrm{loc}}$ vs $Q$ and one-line faithful-trace argument, and Haar-subalgebra reduced free product norm plus Skoufranis/Hayes §§2.2–2.3 attributions) are incorporated into `proof.md`. Independent referee verifier checked `504` word-column comparisons, `1,008` sandwich cases, `504` anchored cases, `8` block ideals, and killed `14/14` physical mutants per mode (`28/28` dual-mode).
- **Standalone Exact Finite-Model Verifier**: [`verify_selflessness_noncontinuous.py`](verify_selflessness_noncontinuous.py) (100% Python 3.9+ stdlib, pure ASCII/LF, zero floats, zero `ast.Div`, zero bare `assert`; verifies `1,365` untruncated Fock words, `126` creation chains, `64` rational free moments, and kills `13/13` physical mutations in both `-B -S` and `-B -S -O`, `26/26` total). Note: finite algebraic checks test signs and mechanisms and do not substitute for the infinite-dimensional proof in `proof.md`.

```sh
PYTHONUTF8=0 python -B -S    verify_selflessness_noncontinuous.py
PYTHONUTF8=0 python -B -S -O verify_selflessness_noncontinuous.py
PYTHONUTF8=0 python -B -S    verify_selflessness_noncontinuous.py --mutate
PYTHONUTF8=0 python -B -S -O verify_selflessness_noncontinuous.py --mutate
```

## Priority & Attribution Note

- **Audited commit**: `3cfcb164b84f993fef00ceeac964642017361782` (`2026-12-26T19:58:20Z`), resolving the open problem stated after Theorem 1.1 of F. Flores, B. Hayes, A. Manzoor, and C. Schafhauser, *Selflessness with Respect to a Family of Traces*, `arXiv:2612.40162v1` (`2026-12-24T01:51:51Z`).
- **Priority & foundational bibliography**: No prior or concurrent external resolution of this problem was found across S1-S10 as of `2026-12-27` UTC. In addition to L. Robert (`arXiv:2609.15776`), attribution should include the foundational article introducing selfless $C^*$-algebras, L. Robert, *Selfless $C^*$-algebras*, Adv. Math. **478** (2025), 110409 (`doi:10.1016/j.aim.2025.110409`, `arXiv:2309.14188`), as well as the published journal citations for P. Skoufranis, *J. Reine Angew. Math.* **700** (2015), 129-153 (`doi:10.1515/crelle-2013-0014`, `arXiv:1202.5455`) and G. Pisier, *Infin. Dimens. Anal. Quantum Probab. Relat. Top.* **19**(2) (2016), 1650008 (`doi:10.1142/S0219025716500089`, `arXiv:1203.3186`).
