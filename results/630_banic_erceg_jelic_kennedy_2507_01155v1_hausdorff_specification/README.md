# Separating Hausdorff Initial Specification from Hausdorff Specification for Surjective Closed Relations (Banič–Erceg–Jelić–Kennedy, *Topology Appl.* 2026, Problem 6.11)

- **Target Source**: Iztok Banič, Goran Erceg, Ivan Jelić, and Judy Kennedy, *Specification in Mahavier systems via closed relations*, *Topology and its Applications* **381** (2026), 109742 (`DOI: 10.1016/j.topol.2026.109742`, `arXiv:2507.01155v1`), **Problem 6.11 (1) & (2)**.
- **Status**: Complete simultaneous affirmative resolution of both parts of Problem 6.11 by a single explicit closed relation on a Cantor space; passed independent zero-code blind peer review (**`0 P0 / 0 P1 / 3 P2`**, all 3 P2 refinements incorporated into `proof.md`).

## Main Result (`proof.md`)

On the Cantor space $X = A^{\mathbb{N}_0} \times D$, where $D = \mathbb{Z} \cup \{\infty\}$ is the one-point compactification of $\mathbb{Z}$ with ultrametric $\rho(a,b) = \max(2^{-|a|}, 2^{-|b|})$ ($h(\infty)=0$) and $A = \{+,-,b\} \sqcup \{r_a : a \in D\}$, define the closed relation
$$
F((u,a)) = \{\sigma u\} \times T_{u_0}(a),
\quad T_\pm(a) = \{a\pm 1\},\quad T_b(a) = \{\infty,0\},\quad T_{r_c}(a) = \{c\}.
$$
1. **Closedness & Full Bi-Surjectivity**: $F$ is the union of two graphs of continuous self-maps (selecting $0$ or $\infty$ on the clopen fork slice $b$) and satisfies $p_1(F) = p_2(F) = X$.
2. **Hausdorff Initial Specification (HISP, [1, Definitions 5.2–5.4])**: Given $\varepsilon > 0$ with $2^{-q} \le \varepsilon$, gap $N = q+1$ suffices: copying $L_i+q$ control letters per block and placing $r_{a_i}$ immediately before block $i>1$ reproduces exact full fibre sets across every block with control-tail error $\le 2^{-q} \le \varepsilon$.
3. **Failure of Hausdorff Specification (HSP, [1, Definitions 4.4–4.6])**: At $\varepsilon = 1/2$ and any gap $N$ ($K = \max(2,N)$), the intervals $[0,0]$ (forcing a reset $v_0=r_0$ and singleton fibre at time $1$) and $[K, 2K-1]$ (forcing $K-1$ backward shifts $-$ after a target fork at time $0$ and $K-1$ forward shifts $+$) leave any candidate either a singleton or $\{\infty, z\}$ with $z \le -1$ at time $2K-1$, at Hausdorff distance $1 > 1/2$ from the target fibre $\{\infty,0\}$.

## Independent Dual Verification Suite (`70/70` Single-Line Physical Mutations Killed)

Both scripts are 100% offline, pure 7-bit ASCII, LF-only Python 3.9+ standard-library verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical stdout across `-B -S` and `-B -S -O`, empty stderr):

| Script | Role | Physical Single-Line Mutations Killed |
|---|---|---:|
| `verify_banic_cr_hausdorff_spec_prob611.py` | Author verification suite (ultrametric, closed relation, HISP block gluing, HSP gap-$K$ obstruction) | `34 / 34` |
| `audit_verify_banic_cr_hausdorff_spec_prob611.py` | Independent clean-room blind-referee verification suite (1,875 word-start enumerations, 1,296 HISP observations, 1,937 HSP reachable binary states, symbolic affine budget certificate) | `36 / 36` |
| **Combined** | **Dual zero-shared-code offline suite** | **`70 / 70`** |

### Reproduction Commands

```bash
python3 -B -S verify_banic_cr_hausdorff_spec_prob611.py
python3 -B -S -O verify_banic_cr_hausdorff_spec_prob611.py
python3 -B -S verify_banic_cr_hausdorff_spec_prob611.py --mutate
python3 -B -S -O verify_banic_cr_hausdorff_spec_prob611.py --mutate

python3 -B -S audit_verify_banic_cr_hausdorff_spec_prob611.py
python3 -B -S -O audit_verify_banic_cr_hausdorff_spec_prob611.py
python3 -B -S audit_verify_banic_cr_hausdorff_spec_prob611.py --mutate
python3 -B -S -O audit_verify_banic_cr_hausdorff_spec_prob611.py --mutate
```
