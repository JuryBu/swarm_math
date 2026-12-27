# Quasi-Complete Non-Complete Separable $(LF)$-Spaces of Arbitrary Positive Countable Completion Codimension $\kappa \in \mathbb{N} \cup \{\aleph_0\}$ (Albanese, Bonet, Frerick, Peris, Wegner, and Wengenroth `arXiv:2612.38577v1`)

## Target Problem & Exact Scope

**Angela A. Albanese, José Bonet, Leonhard Frerick, Alfred Peris, Sven-Ake Wegner, and Jochen Wengenroth (`arXiv:2612.38577v1`, equation (10) on p. 7)**:

`arXiv:2612.38577v1` constructs a quasi-complete, non-complete separable $(LF)$-space $E = \operatorname{ind}_n E_n$ whose completion $\widehat{E} = E \oplus \mathbb{K}\xi$ has codimension $1$ and whose bornologification satisfies $(\widehat{E})_{\mathrm{born}} \cong E \times \mathbb{K}$. Here we extend this construction to **every positive countable algebraic codimension $\kappa \in \mathbb{N}_{\ge 1} \cup \{\aleph_0\}$**, carefully distinguishing boundedness-preserving maps from continuous maps and proving completion-direct-sum commutation for **arbitrary (not necessarily bounded) Cauchy nets**.

*(Exact scope & boundary: $\kappa = 0$ is excluded because a non-complete space cannot have zero codimension in its completion. The accompanying finite certificate checks the cut-constant example in equation (10) of `arXiv:2612.38577v1` at the explicit pair $(v, w)$ showing coefficient $3$ works while $2$ fails at $h = 7$, without claiming global optimality of $3$ over all parameters.)*

## Main Theorem

Starting from the quasi-complete non-complete separable $(LF)$-space $E = \operatorname{ind}_n E_n$ of `arXiv:2612.38577v1` with $\widehat{E} = E + \mathbb{K}\xi$ and $(\widehat{E})_{\mathrm{born}} \cong E \times \mathbb{K}$, define $F_\kappa = E^m$ for $\kappa = m \in \mathbb{N}_{\ge 1}$ and the locally convex direct sum $F_{\aleph_0} = \bigoplus_{j=1}^{\infty} E$ for $\kappa = \aleph_0$. Then for every $\kappa \in \mathbb{N}_{\ge 1} \cup \{\aleph_0\}$:

1. **$F_\kappa$ is a separable $(LF)$-space**: $F_m = \operatorname{ind}_n E_n^m$ and $F_{\aleph_0} = \operatorname{ind}_n E_n^n$ (with separable Fréchet steps, needing neither closed nor strict step embeddings).
2. **$F_\kappa$ is quasi-complete**: Every bounded set in $F_{\aleph_0}$ has uniformly finite coordinate support (otherwise a continuous diagonal seminorm $P(x) = \sum p_j(x_j)$ blows up on it); hence every bounded Cauchy net lies inside a finite product of quasi-complete steps and converges.
3. **Completion Commutes Without Assuming Bounded Tails & Algebraic Codimension Equals $\kappa$**:
   $$\widehat{F_\kappa} \cong \bigoplus_{j < \kappa} \widehat{E}, \qquad \dim_{\mathbb{K}}(\widehat{F_\kappa} / F_\kappa) = \kappa.$$
   In particular, $F_\kappa$ is non-complete for every $\kappa \ge 1$.
4. **Bornologification Splitting & Non-Bornological Completion**: The coordinate projection $J : \widehat{E} \to E$ and functional $\tau = \widehat{\mathrm{Tr}} - \mathrm{Tr} \circ J$ are **boundedness-preserving but discontinuous** (a continuous retraction onto the dense subspace $E$ would equal the identity on $\widehat{E}$, contradicting $J\xi = 0$). Using the finite-support characterization of bounded sets in locally convex direct sums and bornologicity of Fréchet inductive limits yields
   $$(\widehat{F_\kappa})_{\mathrm{born}} \cong F_\kappa \times \mathbb{K}^{(\kappa)},$$
   while $\widehat{F_\kappa}$ itself is not bornological (its first-coordinate functional $\tau$ is bounded yet discontinuous).

## Proof Note on General (Unbounded) Cauchy Nets

To avoid the invalid shortcut of assuming a general Cauchy net in $\bigoplus \widehat{E}$ has a bounded tail: extend each coordinate seminorm to $\widehat{E}$ so $F_{\aleph_0}$ carries the subspace topology and is dense in $\bigoplus \widehat{E}$. Any Cauchy net $(x_\alpha)$ converges coordinatewise to some $z = (z_j)$. If infinitely many $z_j \ne 0$, pick seminorms $p_j(z_j) \ge 1$ and form the continuous seminorm $P = \sum p_j$; Cauchyness for $P$ bounds $P(x_\beta)$ on a tail, yet taking coordinatewise limits over arbitrarily many nonzero coordinates forces the tail bound to diverge, a contradiction. Thus $z$ has finite support; fixing $x_\alpha$ in a $P$-Cauchy tail and passing $x_\beta \to z$ on the finite union $\operatorname{supp}(x_\alpha) \cup \operatorname{supp}(z)$ yields $P(x_\alpha - z) \le \varepsilon$, proving completeness of $\bigoplus \widehat{E}$.

## Independent Zero-Float Verification

`verify_albanese_2612_38577v1_cutoff_witness.py` verifies the exact rational cut-constant witness from equation (10) of `arXiv:2612.38577v1` across $h = 4 \dots 150$ (`3 * weight = 1 + 3/h > 1` while `2 * weight = 20/21 < 1` at $h = 7$) and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_albanese_2612_38577v1_cutoff_witness.py
python -B -S -O verify_albanese_2612_38577v1_cutoff_witness.py
```

## Priority & Attribution Note

This result was committed on `2026-12-25T07:18:12Z` (`36d625e5a719016f4c55c8dcd6edf19df2d6e3d6`). **Author Attribution Erratum**: The base paper `arXiv:2612.38577v1` (*A quasi-complete (LF)-space that is not complete*, submitted `2026-12-23T08:31:41Z`, equation (10) on p. 7) is authored by the **six** mathematicians **Angela A. Albanese, José Bonet, Leonhard Frerick, Alfred Peris, Sven-Ake Wegner, and Jochen Wengenroth** (*erratum*: an earlier version of this README erroneously listed Werner J. Ricker and omitted Leonhard Frerick, Alfred Peris, Sven-Ake Wegner, and Jochen Wengenroth). Their official Lean 4.19.0 / Mathlib v4.19.0 formalization (`doi:10.5281/zenodo.25555503`, deposited `2026-12-23T07:18:31Z`) verifies the codimension-$1$ construction (`LF9.manuscript_real` and `LF9.manuscript_complex`), following their predecessor $(LB)$-space work (`arXiv:2612.35460v2`). No external preprint, repository, or registry record preempts the extension to arbitrary positive countable completion codimension $\kappa \in \mathbb{N}_{\ge 1} \cup \{\aleph_0\}$ ($F_m = E^m$, $F_{\aleph_0} = \bigoplus_{j=1}^{\infty} E$, and $(\widehat{F_\kappa})_{\mathrm{born}} \cong F_\kappa \times \mathbb{K}^{(\kappa)}$) as of `2026-12-28 UTC`.

## References

- Angela A. Albanese, José Bonet, Leonhard Frerick, Alfred Peris, Sven-Ake Wegner, and Jochen Wengenroth, *A quasi-complete (LF)-space that is not complete*, [arXiv:2612.38577v1](https://arxiv.org/abs/2612.38577) [math.FA], December 23, 2026 (`2026-12-23T08:31:41Z`), 9 pp., equation (10) (p. 7) (DOI: `10.48550/arXiv.2612.38577`).
- Angela A. Albanese, José Bonet, Leonhard Frerick, Alfred Peris, Sven-Ake Wegner, and Jochen Wengenroth, *A quasi-complete (LF)-space that is not complete — Lean 4 formalization*, Zenodo software artifact, December 23, 2026 (`2026-12-23T07:18:31Z`) (DOI: [`10.5281/zenodo.25555503`](https://zenodo.org/records/25555503)).
- Angela A. Albanese, José Bonet, Leonhard Frerick, Alfred Peris, Sven-Ake Wegner, and Jochen Wengenroth, *A regular (LB)-space that is not complete*, [arXiv:2612.35460v2](https://arxiv.org/abs/2612.35460) [math.FA], December 2026.
- Pedro Pérez Carreras and José Bonet, *Barrelled Locally Convex Spaces*, North-Holland Mathematics Studies 131, North-Holland, Amsterdam, 1987.
