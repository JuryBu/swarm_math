# Generalized Brownstein--Lee Conjecture for All Finite Simple Graphs

Complete integral proof of Conjecture 7.12 of Peio Ardaiz Galé, *Cohomology of the pure symmetric automorphisms of right-angled Artin groups* ([arXiv:2604.13749v3](https://arxiv.org/abs/2604.13749v3)).

## Main Result

For every finite simple graph $X$, the integral cohomology ring $H^*(P(X); \mathbb{Z})$ of the pure symmetric automorphism group of the right-angled Artin group $A_X$ is free of finite rank in each degree, generated in degree one by the dual partial-conjugation classes $\{x^i_A : i \in V(X),\, A \in \pi_0(X - \operatorname{st}(i))\}$, and isomorphic as a graded ring to the quadratic exterior quotient $R(X)$ modulo
$$x^i_{D_i(j)} x^j_{D_j(i)}, \qquad x^i_C x^j_C - x^i_C x^j_{D_j(i)} - x^i_{D_i(j)} x^j_C \quad (i \not\sim j,\; C \in \mathcal{D}_i \cap \mathcal{D}_j).$$

Because Ardaiz Galé already established a graded epimorphism $\Phi_X : R(X) \twoheadrightarrow H^*(P(X); \mathbb{Z})$ that is an isomorphism in degrees $0, 1, 2$ ([arXiv:2604.13749v3](https://arxiv.org/abs/2604.13749v3), Corollary 7.4 and Theorem 7.11; note that the introduction's Theorem C prints the arrow in reverse), proving that $H^*(P(X); \mathbb{Z})$ is quadratic settles the isomorphism in all degrees without any Koszulness assumption.

## Proof Architecture (`proof.md`)

1. **Integral Quadratic Lifting (Lemma 1 & Lemma 2).** Any group extension $1 \to K \to E \to B \to 1$ with property Q on $K, B$ and integrally surjective $H^1(E; \mathbb{Z}) \twoheadrightarrow H^1(K; \mathbb{Z})$ satisfies $E_2$-collapse of the integral LHS spectral sequence and lifts every quadratic fibre relation to a genuine integral quadratic relation in $E$ without field division; graded algebra retracts preserve property Q.
2. **Terminal Free-Product Groups (Lemma 3 & Lemma 4).** For $S = G_1 * \cdots * G_m$ ($m \ge 2$), the whole-factor conjugation group $D$ has a quadratic integral presentation straightened via a two-coordinate lexicographic measure (counted over individual letters to handle parallel arrows) to clique-decorated planted directed forests, matching Griffin's weighted Prüfer rank integrally. The Whitehead group $W = D \rtimes \prod_a \operatorname{Inn}(G_a)$ inherits property Q, and a genuine group-homomorphic section $\bar{W} \xrightarrow{\sim} \ker(\chi) \hookrightarrow W$ built from free-product malnormality $C_S(G_a) = Z(G_a)$ and the central projection $\pi \circ \rho$ realizes $H^*(\bar{W}; \mathbb{Z})$ as an algebra retract of $H^*(W; \mathbb{Z})$.
3. **Relative Character Extension & Restriction Induction (Lemma 5 & Proposition 6).** For every saturated relative pure outer subgroup $J = O(X; \mathcal{G}, \mathcal{H}^t)$ containing all vertex cyclic subgroups, lifting block characters to one chosen component per equivalence block gives an integral surjection $H^1(O(X); \mathbb{Z}) \twoheadrightarrow H^1(J; \mathbb{Z})$. Day--Wade restriction induction terminates in five exhaustive cases (including unboundedly many relative free-product factors), yielding property Q for $O(X)$ and hence for $P(X)$ via $1 \to \operatorname{Inn}(A_X) \to P(X) \to O(X) \to 1$.

## Files and Reproducible Verification

| File | Role | SHA-256 |
|---|---|---|
| `proof.md` | Complete self-contained mathematical proof and literature notes | (see root `SHA256SUMS`) |
| `verify_ardaiz_gale_2604_13749v3_brownstein_lee.py` | Primary exact integer Smith-normal-form verifier (all 1,253 graph classes on $\le 7$ vertices, 37 physical mutations) | `6b4d7976bfcb2078d09d4d8550fb9b8053d3429460cdc69cf6988be65f891667` |
| `verify_ardaiz_gale_2604_13749v3_referee.py` | Independent adversarial exact verifier (heap normal forms on 813 RAAG relations, 144 section pairs, 88 forest descents, 36 physical mutations) | `d040201289dd66a0323acdf5a76d1fb20963af5ea622e2ef976ff6dedf8bdd9f` |

Both scripts use pure Python 3.9+ standard library integer arithmetic with zero floating-point operations and produce byte-identical stdout under `-B -S` and `-B -S -O`:

```bash
python -B -S verify_ardaiz_gale_2604_13749v3_brownstein_lee.py
python -B -S -O verify_ardaiz_gale_2604_13749v3_brownstein_lee.py
python -B -S verify_ardaiz_gale_2604_13749v3_brownstein_lee.py --mutations

python -B -S verify_ardaiz_gale_2604_13749v3_referee.py
python -B -S -O verify_ardaiz_gale_2604_13749v3_referee.py
python -B -S verify_ardaiz_gale_2604_13749v3_referee.py --mutations
```

- Primary verifier: `1,253` graph isomorphism classes through order 7 (`739` direct + `464` decomposable cores checked directly, `50` larger decomposable classes checked by union/join decomposition), `37/37` physical mathematical mutations killed (`stdout` SHA-256 prefix `b4b25303ae30fabc`).
- Independent adversarial verifier: `53` full small graphs through order 5, `813` RAAG presentation word checks (`237` star, `180` disjoint-nested, `324` product, `72` inner), `75` lifted coarse basis characters, `144` section multiplication pairs (`52` noncommuting), `88` forest descent checks (`40` second-coordinate tie-breaks), `36/36` physical mathematical mutations killed (`stdout` SHA-256 prefix `aa559357b31493f9`).
- The finite computations serve as independent adversarial diagnostics and do not enter the general proof.
