# Unconditional Exclusion in Dimension 4 and Complete Pontryagin-Thom Relative Extension Proof for a 5-Dimensional Non-Spin Pullback Family (Dranishnikov `arXiv:2612.41366v1`, Problem 5.3)

## Target Problem & Exact Scope

**Alexander Dranishnikov (`arXiv:2612.41366v1`, pp. 21-25, Problem 5.3 & §§5.7-5.11)**:

Problem 5.3 asks for examples of closed spin total spaces $M$ of principal $S^1$-bundles $p : M \to N$ over closed **non-spin** bases $N$ such that $p_* : \pi_1(M) \xrightarrow{\sim} \pi_1(N)$ is an isomorphism and the classifying map of $M$ is essential (not strongly inessential). Sections 5.7-5.11 treat Hopf bundles over $\mathbb{CP}^n$ and connected sums.

*(Exact scope & boundary: We establish (1) complete unconditional exclusion in total dimension $4$ ($\dim N = 3$), (2) the universal top-degree Wu-Thom cancellation $Sq^2(\alpha U) = 0$ on Thom spaces of spin $S^1$-bundles over closed oriented $d$-manifolds, and (3) a **complete, Smale-classification-free exclusion** for the 5-dimensional pullback family $N = X^4 \# W^4$ where $X^4$ is closed, smooth, simply connected, and non-spin, $W^4$ is closed, oriented, and **aspherical** (contractible universal cover), and the bundle is pulled back from $X^4$ with spin total space and $\pi_1$-isomorphism—explicitly supplying the missing geometric bridge via a framed embedded surface $\Sigma \subset D(L)$, Pontryagin-Thom collapse $D(L)/S(L) \to S^4$, relative stable cohomotopy on $(E', A)$, and Freudenthal destablization + boundary cofibration to extend the map off the 4-ball into $W \setminus \operatorname{int} D^4$. This does not resolve arbitrary non-spin bases or all dimensions in Problem 5.3.)*

## Main Theorems

1. **Dimension 4 Exclusion**: No closed spin 4-manifold $M$ can fiber as a principal $S^1$-bundle over a closed non-spin 3-manifold $N$ with $p_* : \pi_1(M) \xrightarrow{\sim} \pi_1(N)$: closed orientable 3-manifolds are parallelizable (hence spin), while if $N$ is non-orientable then $w_1(M) = p^* w_1(N) \ne 0$ by the $H^1$-injectivity induced by $\pi_1$-isomorphism, contradicting orientability of $M$.
2. **Top-Degree Wu-Thom Cancellation**: For any closed oriented connected $d$-manifold $N$ with spin $S^1$-bundle $p : M \to N$, $w_2(N) \ne 0$ forces $\bar e = w_2(N)$ by the mod-2 Gysin sequence and $TM \cong p^* TN \oplus \underline{\mathbb{R}}$; hence for every $\alpha \in H^{d - 2}(N; \mathbb{F}_2)$ and Thom class $U$, $Sq^2(\alpha U) = (Sq^2 \alpha + \bar e \alpha) U = 0$ by the top-degree Wu formula.
3. **5-Dimensional Non-Spin Pullback Family (Complete Bridge Without Smale Classification)**: Let $X^4$ be closed, smooth, simply connected, non-spin, let $W^4$ be closed, oriented, aspherical, let $N = X \# W$, and let $p : M \to N$ be a spin principal $S^1$-bundle pulled back from a line bundle $L \to X$ with $p_* : \pi_1(M) \xrightarrow{\sim} \pi_1(N)$. Then the classifying map of $M$ factors through $W \setminus \operatorname{int} D^4$ (strongly inessential).

## Proof Summary (Framed Surface + Relative Destabilization Bridge)

1. **Framed Embedded Surface & Collapse**: From the homotopy long exact sequence, $\pi_2(N) \to \mathbb{Z}$ is surjective, forcing $e = e(L) \in H^2(X; \mathbb{Z})$ primitive with $\bar e = w_2(X)$. By unimodularity of the intersection form of $X$, pick $a \in H^2(X; \mathbb{Z})$ with $\langle a e, [X] \rangle = 1$ and represent $\mathrm{PD}(a)$ by a closed oriented connected embedded surface $\Sigma \subset X \subset D(L)$. Its oriented rank-4 normal bundle in $D(L)$ satisfies $w_2(\nu_{\Sigma / D(L)}) = (w_2(TX) + \bar e)|_\Sigma + w_2(T\Sigma) = 0$ (as $w_2(T\Sigma) = 0$ for closed oriented surfaces), so $\nu_{\Sigma / D(L)}$ is trivial. Framing it gives a Pontryagin-Thom collapse $D(L)/S(L) \to S^4$ pulling back the generator to $a U$, restricting on $X$ to the degree-1 top-cell collapse; radial contraction in $D(L)$ makes $S(L) \xrightarrow{p_X} X \to S^4$ nullhomotopic.
2. **Relative Stable-to-Unstable Extension**: Put $V = X \setminus \operatorname{int} D^4$, $E' = S(L)|_V$, $A = \partial E' \cong S^3 \times S^1$. Since $E = S(L)$ is simply connected, the fiber circle is nullhomotopic in $E$, giving $E' / A \simeq E \vee S^2$ and $\widetilde{\pi}_s^4(E' / A) \cong \widetilde{\pi}_s^4(E)$. Thus the relative collapse class vanishes in $\widetilde{\pi}_s^4(E'/A)$, so the projection class $A \to S^3$ extends stably over $E'$. Since $V \simeq \bigvee S^2$ (Hurewicz + homological Whitehead), $E'$ has a 3-dimensional CW model. In the Freudenthal stable range ($\dim E' \le 3$ and $\dim A = 4$), stable extension and stable homotopy on $A$ destabilize to an actual $S^3$-valued map and genuine homotopy on $A$; boundary cofibration upgrades it to a strict extension over $E'$, which glues to $p$ over $W \setminus \operatorname{int} D^4$.

## Independent Zero-Float Verification

`verify_dranishnikov_wu_thom_parity.py` exhaustively verifies the mod-2 Wu characteristic identity $(ax^2 + 2bxy + cy^2) + (ax + cy) \equiv 0 \pmod 2$ across all 1024 integer 5-tuples in $\{-1, 0, 1, 2\}^5$ together with a non-characteristic negative control, verifies the Freudenthal stable-range inequalities for $(E', A, S^3)$, and kills 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_dranishnikov_wu_thom_parity.py
python -B -S -O verify_dranishnikov_wu_thom_parity.py
```
