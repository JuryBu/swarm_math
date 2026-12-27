# Sharp Local Exactness Factor for Variational-Inequality Gap Penalization (`arXiv:2612.32369v2`, Section 5 Open Problem)

## Problem Resolved

In *Exact penalization of bilevel variational inequality problems via the Auslender gap function* ([arXiv:2612.32369v2](https://arxiv.org/abs/2612.32369v2), Theorem 8, Example 10, and the open problem at the end of Section 5, p. 12), E. M. Kalmoun proved that for a uniformly $\nu$-strongly monotone, $L$-Lipschitz lower-level variational inequality on a bounded polyhedron $Y$ satisfying the global Auslender-gap error bound $G(x,y) \ge \eta \|y - s(x)\|$ ($\kappa = L/\nu$), the local and global minimizers of $f + \mu G$ coincide with those of the bilevel program whenever $\mu\eta \ge C\beta$ with $C = \kappa + \sqrt{\kappa^2 - 1}$ in general and $C = \kappa$ for symmetric Jacobians (where $\kappa$ is sharp). The exact optimal uniform factor $C_*(\kappa)$ without Jacobian symmetry was left open.

## Main Theorem

**Theorem ($C_*(\kappa) = \kappa$ for all $\kappa \ge 1$, without Jacobian symmetry).**
1. **Sharp Upper Bound (Including Equality $\mu\eta = \kappa\beta$)**: For every $\kappa \ge 1$ and every $\mu > 0$ with $\mu\eta \ge \kappa\beta$, the penalized problem $\min_{X \times Y} (f + \mu G)$ and the bilevel problem $\min_{x \in X} f(x, s(x))$ have identical sets of local minimizers and identical sets of global minimizers—with no symmetry assumption on $D_y F$.
2. **Matching Lower Bound for All $\kappa \ge 1$**: For every $\kappa > 1$ and $0 \le c < \kappa$, an explicit 3D globally $C^1$ family with an everywhere nonsymmetric Jacobian ($B = \nu I + \sqrt{L^2-\nu^2} J$ coupled to a flat-bottom scalar notch) achieves best constants of ratio exactly $\kappa$ and admits an infeasible strict local minimizer at some $\mu > c\beta/\eta$. At $\kappa = 1$, the 1D example $Y=[0,1], F(y)=1+y, f(y)=-y$ gives $L=\nu=\eta=\beta=1$ with an infeasible strict local minimizer for all $1/2 < \mu < 1$.

## Key Proof Mechanism & Attribution

- **Quantitative Exposed-Face Geometry (Lemma 1)**: While qualitative nondegeneracy $0 \in \operatorname{relint} T$ follows from Ferris–Pang (*SIAM J. Control Optim.* **34**, 1996) via root linearization, the global error bound forces two explicit quantitative margins at the root $s(x)=0$: a tangential relative ball $B_D(0, \eta/L) \subset T = A(0)$ and a normal margin $\langle p, z \rangle \ge \eta \|z_N\|$ for all $z \in Y$.
- **Active-Face VI Feasible Descent (Lemma 2)**: Solving an auxiliary strongly monotone VI on the active face $A(y)$ yields a feasible direction $d$ controlling all tied active vertices simultaneously, producing the strict uniform slope $-G'(y; d)/\|d\| > \eta/\kappa$ at every infeasible point $y \ne 0$ (via a clean three-branch split on $a = \|y\|$ and $q_D$).
- Full attribution to Auslender (1976), Marcotte–Dussault (1987, 1989), Marcotte–Zhu (1996), Ferris–Pang (1996), Ye–Zhu–Zhu (1997), Luo–Pang–Ralph–Wu (1996), Scholtes–Stöhr (1999), Dolgopolik (2018), and Kalmoun (`2612.32369v2`) is documented in the manuscript.

## Files & Independent Exact Verification

- `proof_kalmoun_2612_32369_bilevel_exact_factor.md`: Complete standalone English proof (incorporating all independent referee revisions, including the fixed $\kappa=1$ sharpness proof and Ferris–Pang / classical penalization attribution).
- `verify_kalmoun_2612_32369_bilevel_exact_factor.py`: Pure Python 3.9 standard-library, zero-float exact verifier (Bernstein interval polynomial certificates on the 3D nonsymmetric family across 5 Pythagorean triples and $r \in \{64,127,509\}$, plus 29 physical source mutants killed 100% under both `-B -S` and `-B -S -O`, complemented by an independent zero-code referee verifier executing 3,546 exact checks and killing 38 additional physical mutations in both modes).

```bash
python -B -S verify_kalmoun_2612_32369_bilevel_exact_factor.py
python -B -S -O verify_kalmoun_2612_32369_bilevel_exact_factor.py
```
