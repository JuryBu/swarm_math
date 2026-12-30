# Result 706 — Affirmative Resolution of Question 1.12 of Loginov (*Épiga*, 2026) in Dimension Three

## Target Problem

- **Source paper**: Konstantin Loginov, *Finite abelian groups acting on rationally connected threefolds I: Groups of product type*, **Épijournal de Géométrie Algébrique 10** (2026), Article 13 (45 pp.), DOI: [10.46298/epiga.2026.15051](https://doi.org/10.46298/epiga.2026.15051), [arXiv:2408.11645v3](https://arxiv.org/abs/2408.11645v3).
- **Open question**: **Question 1.12** (VoR p. 5): Does there exist a finite group $G$ acting faithfully on a rationally connected Mori fiber space $f:X\to Z$ ($\dim X = n$, $\dim Z > 0$) that does not act faithfully on any terminal Fano variety of dimension $n$? (Note that [1, Proposition 1.11, Corollary 3.14] rule out *abelian* examples in dimension $n=3$.)

## Main Result

**Answer: Yes in dimension $n=3$ (via a nonabelian solvable group $G_\ell = (\mathbb Z/\ell)^3 \rtimes \langle s\rangle$ with $|s|=4$).** We prove in [manuscript.md](manuscript.md):

> **Theorem.** Set $D = 324\cdot 97^3 = 295\,706\,052$, $k = 14(D+3)+1 = 4\,139\,884\,771$, and $\ell = 5^k$. There is a smooth projective rational surface $S$ such that $G_\ell = (\mathbb Z/\ell)^3 \rtimes C_4$ (where $s$ inverts $(\mathbb Z/\ell)^3$ and $s^2$ is a central involution) acts faithfully on $X = S\times\mathbb P^1$, preserving the trivial $\mathbb P^1$-bundle projection $X\to S$ (which is both an ordinary and a $G_\ell$-equivariant Mori fiber space with $\rho(X/S) = \rho^{G_\ell}(X/S) = 1$). Yet **no** terminal Fano threefold $Y$ (with no smoothness, $\mathbb Q$-factoriality, or Picard-number-one restriction) admits a faithful regular action of $G_\ell$.

## Proof Overview

1. **Geometric source ($X = S\times\mathbb P^1 \to S$)**: Take the smooth conic bundle $S = \{uv = (x^{2\ell}+y^{2\ell})w^2\} \subset \mathbb P(\mathcal O_{\mathbb P^1}(\ell)\oplus \mathcal O_{\mathbb P^1}(\ell)\oplus \mathcal O_{\mathbb P^1})$ for odd $\ell\ge 3$. The base rotation $\alpha$, fiber rotation $r$, and $\mathbb P^1$-rotation $c$ generate $A_\ell \cong (\mathbb Z/\ell)^3$; lifting $\beta(x,y)=(y,-x)$ together with fiber swap $j$ and $h\mapsto h^{-1}$ gives $s(t,u',h) = (-1/t, -(t^\ell+t^{-\ell})/u', 1/h)$ whose frame-transition factor $(-t)^{-\ell}$ forces $s^2(t,u',h)=(t,-u',h) \ne \mathrm{id}$ whenever $\ell$ is odd. The Mori fiber structure is the product projection $X\to S$ with $\rho(X/S)=1$.
2. **Effective Chow-form stabilizer bound**: For any nondegenerate integral threefold $W\subset\mathbb P^{N-1}$ of degree $d$, the diagonal stabilizer $J$ satisfies $|J/J^0| \le (8d)^N$ via Smith normal form and Hadamard's bound on difference weights of the $4$-block Chow form.
3. **Target exclusion via order-four inversion rigidity**: For any terminal Fano threefold $Y$, $|-97K_Y|$ defines a $G_\ell$-equivariant birational map to a nondegenerate integral threefold $W\subset\mathbb P^{N-1}$ of degree $d\le 324\cdot 97^3$ (Chen–Jiang [2], Jiang–Zou [3]; sharper bounds [8, 9] also noted). Choosing $k-1 \ge 14(D+3) \ge 14N$ forces $A_\ell[5] \subset T = J^0$, giving a unique $s$-normalized dense open $3$-torus orbit $T\cdot p \subset W$. The conjugation matrix $P\in\mathrm{GL}_3(\mathbb Z)$ satisfies $P^4 = I$ and $P\equiv -I\pmod 5$, forcing $P=-I$ and $s^2|_{T\cdot p} = \mathrm{id}$, contradicting faithfulness. (The relation to Moraga's qualitative toric characterization [7, Theorems 3.62 and 4.1] is explicitly discussed.)

## Files and Independent Verification

- [manuscript.md](manuscript.md): Complete self-contained proof.
- [verify_fano_obstruction.py](verify_fano_obstruction.py): Pure Python 3.9+ standard-library verifier auditing the finite-field geometric charts ($q=41, 101, 109$), simultaneous inversion, nontrivial central square $s^2$, Chow-weight saturation index and Hadamard bound, $5$-torsion component annihilation, and explicit threshold arithmetic (`31/31` single-line physical mathematical mutants killed under both `-B -S` and `-B -S -O`).
- [independent_verify_fano_obstruction.py](independent_verify_fano_obstruction.py): Zero-shared-code independent verifier checking (i) exact characteristic-zero `Fraction` chart formulas and frame transition $(-t)^{-\ell}$ across odd $\ell\in\{3,5,7\}$ vs. degeneration for even $\ell\in\{2,4\}$; (ii) genuine integer Hermite/Smith elimination for saturation indices on $3\times 3$ and $4\times 4$ Chow difference lattices; (iii) all $\mathrm{GL}_3(\mathbb Z)$ order-4 conjugacy classes proving $P^4=I, P\equiv -I\pmod 5 \Rightarrow P=-I$ (contrasted with mod-2 counterexamples); (iv) both classical $(97,324)$ and sharpened $(59,72)$ effective thresholds (`22/22` physical mathematical mutants killed).

```bash
python -B -S verify_fano_obstruction.py
python -B -S verify_fano_obstruction.py --mutate
python -B -S independent_verify_fano_obstruction.py
python -B -S independent_verify_fano_obstruction.py --mutate
```
