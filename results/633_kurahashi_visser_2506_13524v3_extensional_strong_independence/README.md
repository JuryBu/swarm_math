# Consistently Extensional $\Pi^0_n$-Strong Independence over Peano Arithmetic (Kurahashi–Visser, *ZMLGM* 2026 / `arXiv:2506.13524v3`, Open Question 2.3 / Open Question 8)

- **Target Source**: Taishi Kurahashi and Albert Visser, *Extensional Independence*, *Zeitschrift für Mathematische Logik und Grundlagen der Mathematik* **72** (2026), 533–552 (`DOI: 10.60866/CAM.331`, **Open Question 8**, p. 538; preprint `arXiv:2506.13524v3`, **Open Question 2.3**, p. 7).
- **Status**: Complete simultaneous affirmative resolution of both questions for every fixed $n \ge 1$ over $\mathsf{PA}$; passed independent zero-code blind peer review (**`0 P0 / 0 P1 / 2 P2`**, both P2 refinements incorporated into `proof.md`).

## Main Result (`proof.md`)

For every fixed positive integer $n \ge 1$, there exists a single $\Pi^0_n$ formula $R(x)$ such that for all sentence codes $i, j$ ($T_i = \mathsf{PA} + A_i$):
1. **$\Pi^0_n$-Strong Independence**: Whenever $T_i$ is consistent, $T_i + R(\bar{i})$ is consistent and $T_i + \neg R(\bar{i})$ is $\Pi^0_n$-conservative over $T_i$.
2. **Consistent Extensionality (hence also Conditional Extensionality)**: Whenever $T_i$ is consistent and $\mathsf{PA} \vdash A_i \leftrightarrow A_j$, already $\mathsf{PA} \vdash R(\bar{i}) \leftrightarrow R(\bar{j})$ (without adjoining $A_i$).

The dual $\Sigma^0_n$ formula $D(x)$ ($R = \neg D$) is built by Gödel diagonalization over a primitive-recursive partition of sentence labels into open/closed blocks carrying finite lists of $\Sigma^0_n$ sentences admitted by proof certificates $T_j \vdash \theta \to \neg D_j$. Equivalence certificates $\mathsf{PA} \vdash A_i \leftrightarrow A_j$ merge open blocks while preserving both pre-merge histories; a proof $T_k \vdash D_k$ permanently closes the block so $\mathsf{PA}$ internally proves $D_k \leftrightarrow \bigvee_{a=1}^m \theta_a$ across all (including nonstandard) stages, forcing inconsistency of every represented theory. Thus no consistent block closes at a standard stage, every true $\Pi^0_n$-conservativity counter-request is admitted, and $\mathsf{PA}$-provable equivalence of $R_i$ and $R_j$ follows from a single verified standard merge without asking $\mathsf{PA}$ to prove perpetual openness or consistency.

## Independent Dual Verification Suite (`68/68` Single-Line Physical Mutations Killed)

Both scripts are 100% offline, pure 7-bit ASCII, LF-only Python 3.9+ standard-library verifiers (zero floats, zero `ast.Div`, zero `assert`, byte-identical stdout across `-B -S` and `-B -S -O`, empty stderr):

| Script | Role | Physical Single-Line Mutations Killed |
|---|---|---:|
| `verify_kurahashi_visser_extensional_q23.py` | Author verification suite (extensionality models `[216,120,64]`, 16,384 conservativity tests, 7,381 event prefixes, 40 GL frames, witness comparison & prefix compression) | `32 / 32` |
| `audit_verify_kurahashi_visser_extensional_q23.py` | Independent clean-room blind-referee verification suite (exhaustive 1,721-state / 37,862-edge transition graph, 8,190 quantifier prefixes for $n=1..12$, 4,096 extensional assignments, 16,384 consequence families, 512 certificate identities) | `36 / 36` |
| **Combined** | **Dual zero-shared-code offline suite** | **`68 / 68`** |

### Reproduction Commands

```bash
python3 -B -S verify_kurahashi_visser_extensional_q23.py
python3 -B -S -O verify_kurahashi_visser_extensional_q23.py
python3 -B -S verify_kurahashi_visser_extensional_q23.py --mutate
python3 -B -S -O verify_kurahashi_visser_extensional_q23.py --mutate

python3 -B -S audit_verify_kurahashi_visser_extensional_q23.py
python3 -B -S -O audit_verify_kurahashi_visser_extensional_q23.py
python3 -B -S audit_verify_kurahashi_visser_extensional_q23.py --mutate
python3 -B -S -O audit_verify_kurahashi_visser_extensional_q23.py --mutate
```
