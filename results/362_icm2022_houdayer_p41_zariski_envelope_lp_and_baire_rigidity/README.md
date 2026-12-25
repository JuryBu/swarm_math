# Stationary States on Higher-Rank Lattices: Zariski-Non-Dense Induced $C^*$-Completions, Brown–Guentner $\ell^p$-Rigidity, and Baire-Generic Singular Full-$C^*$-Stiffness

## Target Problem, Three-Way Quantifier Separation, and Scope

- **Target Problem**: **C. Houdayer**, *Noncommutative ergodic theory of higher rank lattices* (ICM 2022 Lecture; *Proc. ICM 2022*, Vol. 4, EMS Press, pp. 3202–3223, `doi:10.4171/ICM2022/39`, `arXiv:2110.07708v1`, **§4, p. 3218, Problem 4.1**). For a higher-rank irreducible lattice $\Gamma < G$ ($G$ connected semisimple real Lie group with finite center, no nontrivial compact factors, $\operatorname{rank}_{\mathbb{R}}(G) \ge 2$) and a group-generating probability measure $\mu \in \operatorname{Prob}(\Gamma)$ ($\langle \operatorname{supp}(\mu) \rangle = \Gamma$), Houdayer asks whether the conjugation action $\Gamma \curvearrowright \mathscr{P}(\Gamma) \cong \mathfrak{S}(C^*(\Gamma))$ is $\mu$-stiff (every $\mu$-stationary state on the full group $C^*$-algebra $C^*(\Gamma)$ is tracial).
- **Strict Three-Way Quantifier Separation**:
  1. **(a) Universal over ALL group-generating probability measures on two intermediate $C^*$-completion families (Theorems 1 & 2)**: Established for $\Gamma = \mathrm{SL}_d(\mathbb{Z})$ ($d \ge 3$) and real-quadratic Hilbert modular groups $\Gamma = \mathrm{SL}_2(\mathbb{Z}[\sqrt{q}])$ ($q > 1$ square-free, embedded via both real places into $\mathrm{SL}_2(\mathbb{R})^2$), for **every** $\mu \in \operatorname{Prob}(\Gamma)$ with $\langle \operatorname{supp}(\mu) \rangle = \Gamma$ (allowing finite support, non-symmetry, failure of semigroup generation, and arbitrary tails with no moment condition):
     - **Theorem 1 ($A_{\mathcal{H}}$)**: Complete classification $\mathfrak{S}_\mu(A_{\mathcal{H}}) \leftrightarrow \mathfrak{S}(C^*(Z(\Gamma)))$ via zero-extension off $Z(\Gamma)$, with norm decay $\|C_N u_g\|_{\mathcal{H}} \to 0$ for all $g \notin Z(\Gamma)$, on the unified real-Zariski-non-dense induced group-ring $C^*$-completion $A_{\mathcal{H}}$ (not an Arveson/Hamana non-self-adjoint $C^*$-envelope). Moreover, $C^*_\lambda(\Gamma) \subsetneq A_{\mathcal{H}} \subsetneq C^*(\Gamma)$, $A_{\mathcal{H}}$ is not dominated (even up to a multiplicative constant) by any finite-$p$ completion $C^*_{\ell^p}(\Gamma)$, and admitting even a single finite-index subgroup collapses the completion back to $C^*(\Gamma)$ (Proposition 2.6).
     - **Theorem 2 ($C^*_{\ell^p}(\Gamma)$)**: Complete classification of **all** $\mu$-stationary states on every Brown–Guentner group-ring $C^*$-completion $C^*_{\ell^p}(\Gamma)$ ($1 \le p < \infty$), without assuming $\ell^p$-integrability of the state itself, via non-self-adjoint tensor-power spectral transfer $\|\beta\|_{\ell^p}^{2k} \le \|\lambda_\Gamma(\beta)\|$ ($k = \lceil p/4 \rceil$) applied directly to random conjugate distributions.
  2. **(b) Baire-generic over ALL higher-rank irreducible lattices on the full group $C^*$-algebra $C^*(\Gamma)$ with simultaneous flag singularity (Theorems 3, 4 & 5)**: Established for **every** higher-rank irreducible lattice $\Gamma < G$ in Houdayer's standing setting:
     - **Theorems 3 & 4 (Ambient space $\operatorname{Prob}(\Gamma)$)**: A dense $G_\delta$ subset of $(\operatorname{Prob}(\Gamma), \|\cdot\|_1)$ — which may simultaneously require full support, asymmetry, and infinite first word-length moment — such that every $\mu$-stationary state on the **full** group $C^*$-algebra $C^*(\Gamma)$ is tracial ($\|T_\mu^n b\| \to 0$ on the real coboundary subspace $D$) **and** every $\mu$-stationary probability measure $\eta$ on the standard flag variety $G/P$ is mutually singular with the $K$-invariant smooth measure class $\nu_P$.
     - **Theorem 5 (Symmetric subspace $\operatorname{Prob}_{\mathrm{sym}}(\Gamma)$)**: Directly inside the intrinsic $\ell^1$ topology of the closed symmetric subspace $\operatorname{Prob}_{\mathrm{sym}}(\Gamma) = \{\mu = \check{\mu}\}$, using the reflected reset convolution $\rho * \check{\rho}$ (which preserves both left operator contraction $T_{\check{\rho}} T_\rho = T_{\rho * \check{\rho}}$ and uniform concentration on $G/P$), there likewise exists a dense $G_\delta$ subset (simultaneously full-supported and of infinite first moment) for which **both** full-$C^*(\Gamma)$ stiffness and mutual singularity of every $\mu$-stationary flag measure with $\nu_P$ hold simultaneously.
  3. **(c) Explicitly Open Core**: Whether every *individually specified* group-generating probability measure (in particular, every finitely supported measure on a fixed generating set) is stiff on the **full** group $C^*$-algebra $C^*(\Gamma)$ remains **open**. Finitely supported probability measures form a meager $F_\sigma$ set in both $\operatorname{Prob}(\Gamma)$ and $\operatorname{Prob}_{\mathrm{sym}}(\Gamma)$, and Baire genericity does not assign probability $1$ or produce a new finitely supported stiff measure on $C^*(\Gamma)$.

## Key Structural Results and Obstructions (`proof.md`)

1. **Unified Zariski-Non-Dense Completion Without Illicit Supremum/Limit Swap (`proof.md`, §2)**:
   - Every infinite $H \in \mathcal{H}$ has Lie algebra $\mathfrak{l} = \operatorname{Lie}(\overline{H}^{\,Z})$ with $0 < t = \dim \mathfrak{l} < \dim \mathfrak{g}$ that cannot be an ideal of $\mathfrak{g}$ (using injectivity of each real place and Whitney's finiteness of Euclidean components in Family II), hence fixes a projective point $x_H \in X_j = \mathbb{P}(V_j)$ in a **finite** list of nontrivial split real-irreducible summands $V_1, \dots, V_s$ of $\bigoplus_{t=1}^{\dim \mathfrak{g} - 1} \bigwedge^t \mathfrak{g}$.
   - Packing all $(H, \sigma)$ in each class $\mathcal{C}_j$ into a **single** covariant direct sum $(U^{(j)}, m^{(j)})$ of $(C(X_j), \Gamma)$ (generating a separable $C^*$-algebra even on a non-separable Hilbert space) lets **Hartman–Kalantar** (`arXiv:1712.10133`, Thms. 4.12, 5.1) and **Benoist–Quint** (*Random Walks on Reductive Groups*, Lemmas 3.5, 3.6, 5.23, Prop. 3.7, Thm. 5.36) drive uniform Cesàro norm decay on each of the $s + 1$ classes simultaneously, with zero interchange of an infinite supremum and a limit.
2. **Non-Self-Adjoint Spectral Transfer on $C^*_{\ell^p}(\Gamma)$ (`proof.md`, §3)**:
   - Following **Brown–Guentner** (`arXiv:1205.4649`, Def. 2.1) and **Nevo** (*Math. Res. Lett.* **5** (1998), Thm. 1), proves $(\pi \otimes \bar{\pi})^{\otimes k} \prec \lambda_\Gamma$ ($k = \lceil p/4 \rceil$) without assuming uniform $\ell^2$-constants across vectors, then applies complex Jensen convexity to non-symmetric random conjugate distributions $\beta_N$.
3. **Baire-Generic Full-$C^*(\Gamma)$ Stiffness & Simultaneous Flag Singularity (`proof.md`, §4)**:
   - Adapts the total-variation Baire-category averaging framework of **Alpeev** (`arXiv:2504.13017v1`, §5, Lemma 10, Corollaries 4–6) from $C^*$-simple reduced algebras to the coboundary subspace $D$ of $C^*(\Gamma)$ (allowing multiple traces), seeded by Houdayer's Furstenberg discretization measure $\mu_0$ ([Hou22, p. 3218]).
   - Combines Hahn–Banach uniform concentration (preserved under $\rho * \check{\rho}$ for symmetric measures) with **Gorodnik–Maucourant** (`arXiv:math/0406219`, Thms. 1–2: equidistribution and fixed-pair ball-averaged contraction) to establish simultaneous mutual singularity with $\nu_P$ on $G/P$ in both $\operatorname{Prob}(\Gamma)$ and $\operatorname{Prob}_{\mathrm{sym}}(\Gamma)$ (contrasting with **Kaimanovich–Le Prince** §9 on real special linear groups, **Lee–Tiozzo–van Limbeek** in infinite covolume, and **Forghani–Kaimanovich** §1).
4. **Reverse Checks & Structural Obstructions (`proof.md`, §5)**:
   - **Zariski-non-dense SRS rigidity** (Corollary 5.1, extending **Hartman–Kalantar** Thm. 5.4 and Cor. 5.7 via $A_{\mathcal{H}}$);
   - **Margulis Normal Subgroup Theorem obstruction** (Proposition 5.2) ruling out abelian-kernel quotient constructions on higher-rank lattices;
   - **Measure-Class Barrier Lemma** (Lemma 5.3): a normal ucp map $L^\infty(X, m) \to L^\infty(X, \nu)$ fixing $C(X)$ exists **if and only if** $\nu \ll m$;
   - **Exact analysis of Houdayer §§3.2–3.3 and Ben Ayun (`arXiv:2609.12133v2`)**: clarifying why singular $\nu_\mu$ cannot be substituted in place into §3.3, why §3.2 induces to $G$ before taking complementary-factor fixed points, and crediting Ben Ayun (Lemma 4.2, Thms. 4.4 & 5.4, Cor. 5.5) for the Type III factor classification of extreme non-tracial stationary states under semigroup generation.

## Files & Reproducible Verification

**Honest separation of analytic proofs and finite certificates**: The infinite-dimensional ergodic, operator-algebraic, Zariski-density, and Baire-category theorems are proved mathematically in `proof.md`. The accompanying script `verify_houdayer_p41_rigidity.py` is an exact finite-algebraic / combinatorial certificate verifying the key algebraic identities, non-commutativity orderings, tensor-power inequalities, Plücker stabilizers, tree Schur bounds, root-group interpolation, and finite-index Mackey containment — it does not substitute for the infinite-dimensional proofs.

| File | Description |
|---|---|
| [`proof.md`](proof.md) | Complete self-contained monograph (Sections 1–7): Theorems 1–5 (including the symmetric-subspace simultaneous stiffness + flag-singularity theorem), Propositions 2.5–2.6, Corollary 5.1, Proposition 5.2, Lemma 5.3, primary-source comparison table, and 28-entry bibliography |
| [`verify_houdayer_p41_rigidity.py`](verify_houdayer_p41_rigidity.py) | Standalone Python 3.9+ stdlib-only exact integer / Gaussian-integer / `Fraction` verifier (offline, pure 7-bit ASCII, pure LF, $\le 82$ cols, no shebang, zero floats, zero `ast.Div`, zero bare `assert`, zero `Path.write_text`) with `--mutate` running `44` physical temporary-file source-level semantic mutants in isolated subprocesses |

### Verification Commands

```sh
PYTHONUTF8=0 python -B -S verify_houdayer_p41_rigidity.py
PYTHONUTF8=0 python -B -S -O verify_houdayer_p41_rigidity.py
PYTHONUTF8=0 python -B -S verify_houdayer_p41_rigidity.py --mutate
PYTHONUTF8=0 python -B -S -O verify_houdayer_p41_rigidity.py --mutate
```

**Verified Execution Record (Windows x86-64, CPython 3.9, `PYTHONUTF8=0` and `PYTHONUTF8=1`)**:
- Source file `verify_houdayer_p41_rigidity.py`: `28,348` bytes (`775` lines, max line width `82 <= 115`, pure 7-bit ASCII, pure LF, Python 3.9 AST validated), SHA-256 `2bd0ccbf1ccb94191e89f0fa25d857cc191e3984127cd554cc78ec3f0a82dfdf`.
- **Default mode** (`-B -S` and `-B -S -O` $\times$ `PYTHONUTF8=0` and `1`): runtime `0.32s`–`0.38s`, exit code `0`, `0` bytes on `stderr`, byte-identical `389`-byte ASCII/LF `stdout` with SHA-256 `85d9ab87f3bf7c02a3d1ab97a6809b239ae6c3f07c4c043079bfad57f0bf44c8`:

```text
projective=SL2(F3):24,GL3(F2):168; cocycle=2304; fano-inc=8232
first-hit=12; renewal-horizons=8; reflected-reset=ordered,sym-conc
conjugate-support=4; complex-Jensen=k1,k2; tensor-orders=8
sl3=wedge3/56,block/84; samples=37; flags=4
free-tree=F2:485,norm^2=3/4; nonsym-conj=3,norm^2=8/9
positive-words=259; mod2=168; interp-deg=4
finite-index-collapse=Q8<SL2(F3):index3; containment=exact
```

- **Mutation mode** (`--mutate`, `-B -S` and `-B -S -O` $\times$ `PYTHONUTF8=0` and `1`): runtime `3.93s`–`4.15s`, exit code `0`, `0` bytes on `stderr`, `44/44` physical source-level semantic mutants cleanly killed (`survived=0`), byte-identical `424`-byte ASCII/LF `stdout` with SHA-256 `8763c5956ba6e2860678c07a826aa090851a51fd59cda61d2042a5dc32ac1431` (identical to the 7 lines above followed by `physical-mutants=44/44; survived=0`).
