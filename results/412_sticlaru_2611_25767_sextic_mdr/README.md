# Sticlaru (arXiv:2611.25767v4) Conjecture 5.5: Cubic Jacobian Relations on Six-Cuspidal Plane Sextics

## Source Problem

G. Sticlaru, *Hypersurfaces attaining the Dimca–Saito–Sernesi bound and Jacobian syzygies of pencil-type and net-type hypersurfaces*, [arXiv:2611.25767v4](https://arxiv.org/abs/2611.25767v4) (6 December 2026), §5, Conjecture 5.5 (`conj:sextic`):

> Every irreducible six-cuspidal plane sextic $C = V(f) \subset \mathbb{P}^2_{\mathbb{C}}$ of non-torus type has minimal Jacobian syzygy degree $\operatorname{mdr}(f) = 4$. Equivalently, an irreducible six-cuspidal sextic is DSS-extremal if and only if it is of torus type.

## Main Results

We prove Conjecture 5.5 completely and **pointwise** on the entire equisingular locus (requiring no moduli-space irreducibility or genericity assumptions), establishing the four-way equivalence for every irreducible, reduced complex plane sextic $C = V(f)$ whose singular locus consists of precisely six ordinary cusps:

$$A_3 \neq 0 \iff D \sim H \text{ on the normalization } X \iff C \text{ has a torus equation } f = g^2 + h^3 \iff \text{the six cusps lie on a conic (possibly split)}.$$

In the torus case $\dim A_3 = 1$ and $\operatorname{mdr}(f) = 3$; in every non-torus case $\operatorname{mdr}(f) = 4$ (with $\dim A_4 \ge 2$).

- **Normalization Derivation Restriction & Adjunction:** Restricting a degree-$r$ Jacobian relation ($0 \le r \le 3$) modulo Euler's radial field to the normalization $\nu: X \to C$ induces an injection $A_r \hookrightarrow H^0(X, \mathcal{O}_X((r-1)H - K_X - D))$, since at each ordinary cusp $u = t^2, v = t^3$ a derivation $b(t)\partial_t$ preserves $\mathbb{C}\{t^2, t^3\}$ iff $b \in t\mathbb{C}\{t\}$. The Poincaré residue gives $K_X \sim 3H - 2D$, leaving the bundle $(r-4)H + D$ of degree $6(r-3)$. At $r = 3$, any nonzero relation forces the degree-zero bundle $D - H$ to be trivial ($D \sim H$) and $\dim A_3 \le 1$.
- **Conductor Descent of Two Powers:** A section $s \in H^0(X, H)$ with $\operatorname{div}(s) = D$ has $s^2, s^3$ lying inside the local cusp conductor $t^2\mathbb{C}\{t\}$ at all six cusps, so $s^2, s^3$ descend to $C$ and lift uniquely to forms $h \in S_2, g \in S_3$. Unique factorization rules out $g^2 - h^3 \equiv 0$ because no plane line can pull back to order $1$ at a cusp; thus $f = g^2 - h^3$ up to scaling. We also include a self-contained proof of the conic criterion covering both smooth and split conics, and a direct degree-$9$ length-two jet interpolation ($A^2 M E^2$ of degree $6+1+2=9$) proving $\dim A_4 \ge 2$.
- **Cyclically Symmetric Collinear Non-Torus Family:** For every real $k \neq 0$, the complex sextic $F_k = (V + kP)^2 + 4L^3 P = 0$ ($L = x+y+z$, $P = xyz$, $V = (x-y)(y-z)(z-x)$) is proved to be reduced, irreducible, and non-torus with precisely six ordinary cusps (three collinear on $L = 0$ plus the three coordinate vertices, all rational at $k = -10/3$), demonstrating directly that three collinear cusps and order-$3$ cyclic symmetry do not force a cubic Jacobian relation.

## Independent Verification

- Independent zero-code blind referee audit passed with `P0 = 0, P1 = 0` (both `P2` clarity/attribution remarks incorporated into the proof manuscript), independently confirming all algebraic-geometry steps, the degree-$9$ jet interpolation, the global singularity exclusion on $F_k$, nine-source + classical-literature non-collision, and `24/24` physical mutations under both `python -B -S` and `python -B -S -O`.
- Accompanying pure-integer, zero-float Python 3.9+ stdlib verifier [`verify_sticlaru_2611_25767_sextic_mdr.py`](./verify_sticlaru_2611_25767_sextic_mdr.py) computes exact Bareiss ranks over $\mathbb{Z}$ and algebraic number fields ($\mathbb{Q}(\zeta_{12})$, $\mathbb{Q}(\sqrt{6})$, cubic fields) for torus, Oka, and $F_1, F_2, 9F_{-10/3}$ curves, certifies $\dim(S/J)_{12} = 12$ and Veronese rank $6$, and kills `33/33` physical source mutations under both `python -B -S` and `python -B -S -O` with identical stdout SHA-256.

## Files

- [`proof_sticlaru_2611_25767_sextic_mdr.md`](./proof_sticlaru_2611_25767_sextic_mdr.md): Self-contained proof of the pointwise criterion and the collinear non-torus family $F_k$.
- [`verify_sticlaru_2611_25767_sextic_mdr.py`](./verify_sticlaru_2611_25767_sextic_mdr.py): Pure-integer, zero-float Python 3.9+ verifier with 33 physical source mutations.
