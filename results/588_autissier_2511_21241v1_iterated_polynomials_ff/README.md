# Asymptotic Counting and Normalized Limit for Iterated Polynomials over a Fixed Finite Field

## Problem Statement

Let $k = \mathbb{F}_q$ be a fixed finite field of characteristic $p$, and fix an integer $r \ge 2$. Following Autissier, Furter, and Yasinsky (*Iterated polynomials are dense*, *Bull. London Math. Soc.* **59**, e70595, [doi:10.1112/blms.70595](https://doi.org/10.1112/blms.70595); [arXiv:2511.21241v1](https://arxiv.org/abs/2511.21241v1), §1.3 & §1.5, Question 1.5), let
$$
 \mathcal{I}(N, r) = \{ P^{\circ r} : P \in k[x],\; \deg(P^{\circ r}) \le N \}
$$
be the set of formal $r$-fold self-compositions in $k[x]$ of degree at most $N$ (without monicity restrictions, including all $q$ constants with $0^{\circ r} = 0$). Question 1.5 asks for the asymptotic behavior of $|\mathcal{I}(N, r)|$ as $N \to \infty$, and specifically whether the normalized rational sequence $q^{-n-1} |\mathcal{I}(n^r, r)|$ has a limit as $n \to \infty$.

## Main Results

1. **Uniform asymptotic bound and normalized limit `1` in arbitrary characteristic (Theorem 1):** For every fixed finite field $\mathbb{F}_q$, every $r \ge 2$, and every $N \ge 1$ with $n = \lfloor N^{1/r} \rfloor$,
   $$
    0 \le q^{n+1} - |\mathcal{I}(N, r)| \ll_q q^{n+1} \frac{\log^2(2 + n)}{n}.
   $$
   In particular, $\lim_{n \to \infty} q^{-n-1} |\mathcal{I}(n^r, r)| = 1$. Moreover, the exceptional set of roots in our bound is **independent of $r \ge 2$**: all but a proportion $O_q(\log^2(2+n)/n)$ of exact-degree-$n$ polynomials are the unique $k$-polynomial root of $P^{\circ r}$ simultaneously for **every** $r \ge 2$, including wild degrees $p \mid n$ and wild iteration orders $p \mid r$.
   - *Method:* (i) Off-diagonal equal-fiber curve rigidity (Lemma 2): when $D_P(X,Y) = (P(X)-P(Y))/(X-Y)$ is absolutely irreducible of smooth projective genus $g > 1$, a back-and-forth coalescing argument builds a separable self-endomorphism $H = P^{\circ i} \circ Q^{\circ j}$ of degree $\deg H$, forcing $i = j = 0$, $Q = L \circ P$, and $P \circ L = M \circ P$ (whose affine intertwiners number $O_q(q^{n/2+2})$); (ii) Three clean critical values criterion (Lemma 3): over $K((w))$ a clean value decomposes into one separable quadratic field and $n-2$ linear factors (even when $p = 2$, where the quadratic ramification is wild rather than tame), yielding a transposition in geometric inertia, full monodromy $S_n$ by primitivity from indecomposability over $k$, and $2g - 2 \ge n - 4 > 0$ via effective different bounds; (iii) Closed-point Hasse-derivative sieve with $P = V + W^p$ decoupling (Lemma 4), modeled on Poonen's closed-point sieve idea.

2. **Exact Möbius fiber formula in tame degrees $p \nmid n$ (Proposition 5):** For all $n \ge 2$ with $p \nmid n$, every fiber of $P \mapsto P^{\circ r}$ is completely classified via centroid coordinates $\beta = -a_{n-1}/(na_n)$ and $M = \gcd(1 + n + \cdots + n^{r-1}, q-1)$, giving the exact Möbius image count $A_{n,r} = \sum_{s \mid M} \frac{1}{s} \sum_{s \mid m \mid M} \mu(m/s) N_m$ and sharp leading deficit $(1 - 1/\ell) N_\ell$ (going beyond the algebraically closed structure of Dorfer--Woracek, *Monatsh. Math.* **127** (1999), Theorem 4.3).

3. **Wild-characteristic phenomena, exact right-quotient algorithm, and BWZ affine-chain bridge (Section 6):**
   - Exact finite right-quotient root enumerator valid in all characteristics;
   - Non-affine wild counterexample over $\mathbb{F}_4$: $P_a(x) = ax^2 + x$ ($a \in \mathbb{F}_4^\times$) all square to $x^4 + x$;
   - Translation lower bound $(1 - 1/p) q^{\lfloor n/p \rfloor + 1}$ whenever $p \mid r$, and explicit wild-degree singleton $P(x) = x^8 + x^7 + x^3 + x \in \mathbb{F}_2[x]$ (unique $r$-th root for all $r \ge 2$);
   - Beals--Wetherell--Zieve (BWZ) affine-chain bridge for all indecomposable $P$ with $n > p^{(r-1)v_p(n)}$, yielding sharp deficit $O_q(q^{n/2})$ in that range.
   - *Scope boundary:* The optimal asymptotic order of the deficit for general wild degrees (especially $p$-power degrees) is not asserted.

## Verification Artifacts

Two independent, zero-shared-code, offline Python 3.9+ standard-library verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical output under `-B -S` and `-B -S -O`, killing **58/58** physical single-line mathematical mutations in total):

- `verify_autissier_iterated_polynomials.py` (`30/30` physical mutations killed): verifies exhaustive formal polynomial iterates across $q \in \{2,3,4,5\}, r \in \{2,3,4\}$, exact tame Möbius counts, right-quotient root enumeration, $\mathbb{F}_4$ non-affine wild squares, $\mathbb{F}_2$ wild degree-8 singleton, BWZ affine-chain bridge for $(2,6,2),(2,6,3),(3,6,2)$, and binary square counts through $d = 8$.
- `verify_independent_autissier_iterates.py` (`28/28` physical mutations killed): clean-room verifier checking all `2,982` root-order pairs (`2,730` distinct images) across $q \in \{2,3,4,5\}, r \in \{2,3,4\}$, `13,376` binary 2nd-order Hasse jets over all irreducibles of degrees $2,3,4$, characteristic-5 wild right quotients for $x^{5^r}$, translation-orbit lower bounds, and BWZ chains for `40` indecomposables at $(q,n)=(2,6), r \in \{2,3\}$.

### Reproducibility Commands

```bash
python -B -S verify_autissier_iterated_polynomials.py
python -B -S -O verify_autissier_iterated_polynomials.py
python -B -S verify_autissier_iterated_polynomials.py --mutate
python -B -S -O verify_autissier_iterated_polynomials.py --mutate

python -B -S verify_independent_autissier_iterates.py
python -B -S -O verify_independent_autissier_iterates.py
python -B -S verify_independent_autissier_iterates.py --mutate
python -B -S -O verify_independent_autissier_iterates.py --mutate
```
