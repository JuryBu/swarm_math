# Strong Difference-Product Divisibility Condition $6552^2 \mid \Delta(X)\Delta(Y)$ for $3 \times 3$ Semimagic Squares of Distinct Cubes (Boyer Enigma #3 / PPL 082)

## Target Problem & Exact Scope

**Christian Boyer (Multimagie Enigma #3 / `MagicSquaresEnigmasE.pdf`, pp. 1, 3-4; PPL 082)**:

Boyer's Enigma #3 asks for nine distinct positive integer cubes forming a $3 \times 3$ semimagic square (all 3 rows and 3 columns sharing a common magic sum $S$, without requiring diagonal sums equal), or a proof of impossibility.

*(Exact scope & boundary: This establishes an unconditional, elementary arithmetic necessary condition $(8 \cdot 7 \cdot 9 \cdot 13)^2 = 6552^2 = 42{,}928{,}704 \mid \Delta(X)\Delta(Y)$ on the Vandermonde difference product $\Delta(X)\Delta(Y)$ of the $\mathbb{F}_3^2$-reparameterized addition table—improving the naive odd-plus-single-parity product $(2 \cdot 7 \cdot 9 \cdot 13)^2 = 1638^2$ by a factor of $16$ via 2-adic even-cube analysis. It is neither a construction nor an impossibility proof, does not assert divisibility of the magic sum $S$, and does not claim optimality of $6552^2$.)*

## Main Theorem

In any $3 \times 3$ semimagic square of nine integer cubes, reindexing grid coordinates $(i, j) \in \mathbb{F}_3^2$ by the bijection $(i, j) \mapsto (i + j, i - j)$ converts the square into an exact $3 \times 3$ addition table $b + X_r + Y_c$ of cubes (with $X_0 = Y_0 = 0$ and $b$ the minimal cube). Writing $\Delta(X) = X_1 X_2 (X_2 - X_1)$ and $\Delta(Y) = Y_1 Y_2 (Y_2 - Y_1)$, every solution satisfies
$$6552^2 = (8 \cdot 7 \cdot 9 \cdot 13)^2 \;\big|\; \Delta(X)\Delta(Y).$$

## Proof Summary

1. **Float-Free $\mathbb{F}_3^2$ Addition-Table Reparameterization**: Under $(i, j) \mapsto (i + j, i - j) \in \mathbb{F}_3^2$, the original rows and columns become the two diagonal line families. Any $2 \times 2$ rectangle in the new coordinates has opposite corners lying on two 3-point lines sharing the same third point (the intersection of the missing row and column). Subtracting their equal line sums $S$ yields equal opposite-corner sums, so the reindexed matrix has exact form $b + X_r + Y_c$.
2. **Odd Prime-Power Factors ($7^2 \cdot 9^2 \cdot 13^2$)**: Let $C_m$ be the set of cubic residues mod $m$ ($C_7 = C_9 = \{0, \pm 1\}$, $C_{13} = \{0, \pm 1, \pm 5\}$). For every nonzero shift $d \in \{1, \dots, m - 1\}$, $|C_m \cap (C_m + d)| \le 2$. Hence if one triple ($X$ or $Y$) takes $\ge 2$ distinct residues mod $m$, the other cannot take $3$ distinct residues. Therefore either one side is completely congruent mod $m$ (contributing $m^3$) or both sides have a repeated residue (each contributing at least $m$), forcing $m^2 \mid \Delta(X)\Delta(Y)$ for $m \in \{7, 9, 13\}$.
3. **2-Adic Strengthening ($8^2 = 64$)**: Every even cube is divisible by $8$. If both $X$ and $Y$ contain mixed parities, each side has a same-parity pair; choosing an entry of matching parity on the opposite side makes both resulting cubes even, hence their difference is divisible by $8$ (giving $8 \cdot 8 = 64$). If exactly one side has constant parity, picking a column/row of matching parity on the other side makes all three cubes even, so all three differences on that side are multiples of $8$. If both sides have constant parity, all six differences are even ($2^6 = 64$). Combining yields $(8 \cdot 7 \cdot 9 \cdot 13)^2 = 6552^2 \mid \Delta(X)\Delta(Y)$.

## Independent Zero-Float Verification

`verify_boyer_semimagic_cubes_6552sq.py` exhaustively enumerates all valid cubic addition tables over $\mathbb{Z}/m\mathbb{Z}$ for $m \in \{7, 9, 13, 8\}$, verifying exact tuple counts (`87, 87, 389`) and maximum distinct-residue support sum (`4`), verifying $64 \mid \Delta(X)\Delta(Y)$ for $m = 8$ and $m^2 \mid \Delta(X)\Delta(Y)$ for $m \in \{7, 9, 13\}$, checking the $\mathbb{F}_3^2$ reindexing bijection, and killing 6 physical source-level mutations in `-B -S` and `-B -S -O` modes.

```sh
python -B -S verify_boyer_semimagic_cubes_6552sq.py
python -B -S -O verify_boyer_semimagic_cubes_6552sq.py
```

## Priority & Attribution Note (`PARTIAL_OVERLAP` on Step 1 Reparameterization)

- **Prior formalization of the $\mathbb{F}_3^2$ addition-table reparameterization & mod-7 filter**: Prior to commit `5abefb2a125124a51fb710bccff3f985fd9e044e` (`2026-12-25T07:57:53Z`), the cyclic-diagonal addition-table reparameterization $m_{i,j} = u_{i+j} + v_{i-j}$ over $\mathbb{F}_3^2$ (Proof Summary Step 1) and $\bmod 7$ cubic-residue filtering were already formalized in Lean 4 on `MagicSquares.exists_semi_magic_square_cubes` in `lefttosolve2/open-math-agents` Commit `0d4d7110` / PR `#273118` (`2026-12-12T16:59:19Z`, `-1,090,714 s`) and PR `#291808` (`2026-12-14T05:01:11Z`, `-961,002 s`; see also PR `#335257`, `2026-12-22T13:58:54Z`).
- **Distinctness of the $6552^2 \mid \Delta(X)\Delta(Y)$ Vandermonde bound**: Other pre-commit December 2026 partial bounds establish analytic root-diameter/spread bounds (`vincentkoc/solved-conjectures#1306`, `2026-12-01`, $24R < H^2$; Yi Yu Zenodo `10.5281/zenodo.24807519`, `24811966`, `24812024`, `2026-12-04`, $N^3 - M^3 > 11 M^{8/3}$). None derives the combined modular sumset-intersection and 2-adic Vandermonde difference-product divisibility $6552^2 = (8 \cdot 7 \cdot 9 \cdot 13)^2 \mid \Delta(X)\Delta(Y)$ proved in Steps 2–3 here.

## References

1. Christian Boyer, *What are the smallest possible magic squares? Twelve enigmas for winning €8,000 and twelve bottles of champagne!*, Multimagie (`MagicSquaresEnigmasE.pdf`, 2010, pp. 1, 3–4, Main Enigma #3); status page: `http://www.multimagie.com/English/SquaresOfCubes.htm`.
2. Prize Problem Ledger, *PPL 082: Boyer enigma #3 — $3 \times 3$ semi-magic square of cubes*, `https://prizeproblems.org/problems/082/`.
3. Google DeepMind Formal Conjectures, `FormalConjectures/Wikipedia/MagicSquares.lean` (`MagicSquares.exists_semi_magic_square_cubes`).
4. `lefttosolve2/open-math-agents`, `reductions/MagicSquares.exists_semi_magic_square_cubes.R2.lean` (PR `#273118`, 2026-12-12) and `R1.lean` (PR `#291808`, 2026-12-14).
5. `vincentkoc/solved-conjectures`, *Root spacing in a semimagic square of cubes ($H^2 > 24R$)*, PR `#1306` (`2026-12-01`).
6. Yi Yu, Zenodo preprints DOIs `10.5281/zenodo.24807519`, `10.5281/zenodo.24811966`, and `10.5281/zenodo.24812024` (2026-12-04).
