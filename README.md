# Integral stability for finite unitary theta lifts

Which combinations of character values can be recovered from a theta lift? For the full finite unitary groups $`U_r(2)`$ and $`U_n(2)`$, every source class value can be recovered from the lifted character when $`n\ge 2r`$. The coefficients are integers and work for every ordinary complex character of $`U_r(2)`$.

[Read the paper (PDF)](paper/integral-unitary-recovery.pdf) · [Zenodo DOI 10.5281/zenodo.24745897](https://doi.org/10.5281/zenodo.24745897) · [LaTeX source](paper/integral-unitary-recovery.tex) · [日本語の概要](#japanese-summary)

**One rank before stability**, at $`n=2r-1`$ with $`r\ge2`$, the answer depends only on the sum of the coefficients. Write $`\chi(C)`$ for the value on a source conjugacy class $`C`$. An integer combination $`\sum_C a_C\chi(C)`$ can be recovered as an integer combination of target class values, with the same coefficients for every $`\chi`$, **if and only if $`D_r`$ divides $`\sum_C a_C`$**.

| Source rank $`r`$ | 2 | 3 | 4 | Every $`r\ge5`$ |
|---|---:|---:|---:|---:|
| Divisor $`D_r`$ | 3 | 6 | 12 | 3 |

For example, in a lift from $`U_4(2)`$ to $`U_7(2)`$, the coefficients of $`\chi(C)-\chi(C')`$ sum to zero, so every such difference is recoverable. For a single class $`C`$, the least positive multiplier that works is 12. Moving the target to $`U_8(2)`$ recovers each $`\chi(C)`$ itself. [Boundary criterion and proof (fixed version)](https://github.com/sugish/finite-unitary-theta-stability/blob/1d1d5e4a9fdd5b9fd4f73e25436eca33aa7a1f4d/boundary-index.md#which-character-values-can-be-recovered-at-the-boundary) · [Stable recovery](proof.md) · [Reproduce the rank-two example](#reproduce-the-computations)

## Extending the boundary theorem to all prime powers

For every prime power $q$, in source rank $r=2$ and every $r\ge5$, the integer quotient of the stable Weil columns by the columns available at $2r-1$ is cyclic of order $q^2-1$. Thus every difference of two source character values is recoverable via the lift, and the least positive multiplier for recovering one value is $q^2-1$. The proof is a research supplement to the December 1 preprint. [Theorem and recovery criterion](boundary-all-q.md#boundary-theorem) · [Rank-two proof](rank-two-all-q.md) · [High-rank proof](high-rank-all-q.md)

At rank four the quotient is cyclic of order $q^2(q^2-1)$. Two source types on the same degree-two orbit account for the change in the annihilating relation. Congruences on the stable lattice prove that the entire factor $q^2$ is necessary. [Rank-four theorem](rank-four-all-q.md) · [Symbolic congruence check](test/rank-four-congruences.py) · [Independent computations of the exceptional quotients](test/exceptional-all-q.py)

At rank three the cyclic order is $q(q^2-1)$. Lifting the same identity over a scalar orbit introduces a denominator $q$. Evaluation on a regular Jordan block detects that factor for every prime power, including extension fields. [Rank-three theorem](rank-three-all-q.md) · [Hall transfer and detector checks](test/rank-three-transfer.py)

Run `python -B -S test/all-q-boundary.py --high-rank` to reconstruct the integer quotients from all target columns for $r=2$, $q=2,3,4,5$ and for $r=5$, $q=2$. A second check, `python -B -S test/all-q-high-weights.py`, evaluates the identities used in the proof on 9,976 class types, including odd and nonprime field sizes. [Integer lattice verification](test/all-q-boundary.py) · [High-rank identities and expected output](high-rank-all-q.md#finite-checks-of-the-two-identities)

In odd characteristic, a direct calculation for $U_5(3)$ recovers the cyclic quotient of order eight from all 53,948 target types at rank nine and 163,072 at rank ten, using permutations of orbit labels to reduce the integer membership tests. [Reproduce the odd-characteristic calculation](high-rank-all-q.md#direct-quotient-calculation-in-odd-characteristic)

## Three targets for the same source

Keep the source $`U_6(2)`$ fixed and lower the target rank $`n`$ from 12 to 10. The quotient in the table is the stable integer lattice of Weil columns divided by the lattice spanned by the columns at rank $`n`$. A trivial quotient means that every stable column combination is available at that target.

| Target rank $`n`$ | Quotient | How the entry is established |
|---:|---|---|
| 12 | Trivial | [Stable recovery theorem](proof.md) at $`n=2r`$ |
| 11 | $`\mathbf Z/3`$ | [Boundary theorem](boundary-index.md) at $`n=2r-1`$ |
| 10 | $`\mathbf Z/3\oplus(\mathbf Z/6)^2`$ | [Exact computation for this pair of ranks](#rank-six-replay), using all 7,020 target classes |

## Research contribution and prior work

Guralnick, Larsen and Tiep describe irreducible characters by level and express a Lusztig induction of the regular character as a polynomial in the normalized Weil character. Thiem and Vinroot give the class parameters and centralizer orders used here. The question in this note fixes the target rank and asks for integral coefficients that recover a specified source evaluation. Whether an earlier integral Hall-algebra formula already implies the boundary criterion is open. [Guralnick–Larsen–Tiep, Theorem 1.1 and published Propositions 3.5–3.7](https://doi.org/10.1017/fmp.2019.9) · [Thiem–Vinroot, Proposition 3.1](https://www.math.wm.edu/~vinroot/charunitary.pdf#page=6) · [Literature comparison and question for specialists](prior-work.md#does-the-hall-calculation-already-give-the-boundary-quotient)

The paper asks whether an existing integral Hall identity identifies the kernel of the rank-$`(2r-1)`$ congruence. Its two ingredients for $`r\ge5`$ are an integer-valued difference of group averages which detects index three, and a rank-two identity which gives the matching upper bound. [Comparison and question for specialists](prior-work.md#does-the-hall-calculation-already-give-the-boundary-quotient)

At the boundary the quotient of the stable column lattice by the columns available at rank $`2r-1`$ is cyclic, of order $`D_r`$ for $`r\ge2`$ and infinite at $`r=1`$. The proof shows that the evaluation at every source class gives the same generator in the quotient after the centralizer normalization. Integer certificates give the exceptional indices in ranks three and four. [Boundary theorem](boundary-index.md) · [Exceptional-rank certificates](boundary-index.md#integer-certificates-for-the-exceptional-ranks)

## Results

Let $`L_{r,s}`$ be the integer span of the columns of the unitary Weil character for the tensor pair $`U_r(2)\times U_s(2)`$. A column fixes one target element and varies the source element. Include the trivial target of rank zero.

1. **Finite determination.** For $`r\ge1`$ and $`n\ge2r`$,

   ```math
   \sum_{s\ge0} L_{r,s}=\sum_{s=0}^{r} L_{r,s}=L_{r,n}.
   ```

   For each source class $`C`$, the common lattice contains its indicator multiplied by the order of its centralizer. Pairing this indicator with a character recovers the corresponding value. Counting homomorphisms by their images gives a triangular system with diagonal entries one. Its integral inverse gives the reconstruction, also modulo any ideal of the ring of character values. [Proof](proof.md)

2. **Arbitrarily many lifts.** Start with the two nontrivial conjugate characters of $`U_1(2)`$. Lift their full multiplicity spaces at every step, at least doubling the rank each time. After any number of steps the ideal generated by the differences of their values is exactly $`(1-\zeta_3)`$ in $`\mathbf Z[\zeta_3]`$. The ranks $`1,2,4,8,\ldots`$ give one example. The analogous statement for arbitrarily many successive ranks $`1,2,3,4,\ldots`$ remains open here. [Proof of the iteration statement](proof.md#consequences-for-lifts)

3. **Four lifts.** Along $`1\to2\to3\to4\to n`$, the same ideal is $`(1-\zeta_3)`$ for every $`n\ge5`$, including targets below the general bound. At $`n=3^k`$ with $`k\ge2`$, the dimension of the output is divisible by exactly $`3^k`$. Thus the dimension can acquire arbitrarily many factors of three while the difference ideal stays fixed. [Formula, witness and verification table](four-lifts.md)

## Reproduce the computations

From the repository root, these two commands compute the boundary index at $`r=2`$. The first uses all Weil columns for the nine source classes and 24 target classes. The second uses a Hall injection matrix and integer Hermite normal form. Both return 3. The scripts declare their Python dependency for `uv`. [Full column calculation](tools/boundary-index.py) · [Hall calculation](test/boundary-certificate.py)

```sh
uv run tools/boundary-index.py 2
uv run test/boundary-certificate.py 2
```

To check the four entries in the table at ranks two through five, pass `2 3 4 5` to either command. Passing `6` gives a further check with expected index 3. The proof for all $`r\ge5`$ is in the [boundary theorem](boundary-index.md).

Lean 4.33.1 checks the identity on the nine rank-two classes, the deduction of $`3x=0`$ from the stated column relations, and the modular arithmetic of the detector. The written proof supplies those column relations, the Hall average formula and their interpretation for the unitary groups. [Lean source](lean/Boundary.lean) · [Mathematical proof](boundary-index.md)

```sh
cd lean
lean -DwarningAsError=true Boundary.lean
```

From the repository root, `node --test` (Node.js 22 or later) runs two four-lift checks, one using matrices over the field of four elements and the other using conjugacy types. It also checks the class-indicator reconstruction for all 96 source conjugacy classes in ranks one through four. [Verification programs](test/)

<a name="rank-six-replay"></a>

### The rank-six example

With Python 3.10 or later and PARI/GP on the path, run the following from the repository root. To use a GP executable at another location, pass its path with `--gp`. The calculation uses the existing Weil-column generator and was checked with 64-bit PARI/GP 2.17.4.

```sh
python -B tools/rank-six-example.py
```

```text
324 source classes, 7020 target classes, 6088 distinct target columns
nonunit Smith factors = [3, 6, 6]
```

The stable theorem supplies generators from target ranks 0 through 6. The script expresses every rank-10 column in an integer basis of that lattice and computes the Smith factors of the inclusion. Their product is the index 108. [Class enumeration](tools/weil_columns.py) · [Replay](tools/rank-six-example.py) · [Exact lattice calculation](tools/rank-six-example.gp)

## Project history and review

For the unified account, cite Hiroki Sugishita, *Integral recovery of character values at the boundary of finite unitary theta lifts*, research manuscript dated 1 December 2026. [Paper](paper/integral-unitary-recovery.pdf) · [Source](paper/integral-unitary-recovery.tex). The tagged release records the cyclic boundary quotient in all ranks. The later fixed version includes the criterion for individual evaluations and their integer combinations. [Boundary-index release](https://github.com/sugish/finite-unitary-theta-stability/releases/tag/boundary-index-v1.0.0) · [Class-value criterion](https://github.com/sugish/finite-unitary-theta-stability/blob/1d1d5e4a9fdd5b9fd4f73e25436eca33aa7a1f4d/boundary-index.md#which-character-values-can-be-recovered-at-the-boundary)

The earlier two- and three-lift examples motivated the four-lift calculation. The note and verification programs were developed with AI assistance. External review is welcome, especially a reference establishing the integral recovery theorem or a correction to a specific proof step. [Earlier computational note](https://github.com/sugish/cubic-lattice-oscillations/blob/v0.1/finite/README.md) · [Issue tracker](https://github.com/sugish/finite-unitary-theta-stability/issues)

<a name="日本語の概要"></a>

## Japanese summary

[統合論文（英語PDF）](paper/integral-unitary-recovery.pdf)・[LaTeX原稿](paper/integral-unitary-recovery.tex)

続稿では、すべての素数冪 $q$ について、階数 $r=2$ とすべての $r\ge5$ で、安定直前の整数商が位数 $q^2-1$ の巡回群になることを示しました。したがって二つの指標値の差は整数係数で復元でき、単独の値を復元するのに必要な最小の正の倍率は $q^2-1$ です。[一般の定理と証明](boundary-all-q.md#boundary-theorem)

有限ユニタリ群 $`U_r(2)`$ から $`U_n(2)`$ へのテータ持ち上げで、元の共役類の指標値をどこまで復元できるでしょうか。$`n\ge2r`$ では、どの通常指標にも共通の整数係数を使い、各共役類の値を復元できます。一段手前の $`n=2r-1`$、$`r\ge2`$ では、$`\sum_C a_C\chi(C)`$ をそのように復元できる必要十分条件は $`D_r`$ が $`\sum_Ca_C`$ を割り切ることです。$`D_r`$ は $`r=2,3,4`$ で順に $`3,6,12`$、すべての $`r\ge5`$ で $`3`$ です。[境界での復元条件と証明](https://github.com/sugish/finite-unitary-theta-stability/blob/1d1d5e4a9fdd5b9fd4f73e25436eca33aa7a1f4d/boundary-index.md#which-character-values-can-be-recovered-at-the-boundary) · [安定範囲の証明](proof.md)

例えば $`U_4(2)`$ から $`U_7(2)`$ への持ち上げでは、任意の差 $`\chi(C)-\chi(C')`$ を復元でき、単独の値を復元するための最小の正の倍率は12です。整数係数の境界商と既存の Hall 代数の公式との関係について、先行文献との照合を続けています。[先行研究との比較](prior-work.md#does-the-hall-calculation-already-give-the-boundary-quotient) · [階数2の再現手順](#reproduce-the-computations)

入力を $`U_6(2)`$ に固定すると、安定な列格子を標的の列格子で割った商は、標的階数12では自明、11では $`\mathbf Z/3`$ です。この二行は一般定理から従います。階数10では全7,020標的共役類から商を計算すると $`\mathbf Z/3\oplus(\mathbf Z/6)^2`$ になり、指数は108です。[三つの階数の比較表](#three-targets-for-the-same-source) · [階数10の計算と期待出力](#rank-six-replay)
