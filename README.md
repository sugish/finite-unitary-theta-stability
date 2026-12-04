# Integral stability for finite unitary theta lifts

Which integer combinations of character values can be recovered from a single finite unitary theta lift? For $U_r(q)$ over $\mathbb F_{q^2}$, every value is recoverable at target rank $n\ge2r$. At $n=2r-1$ all differences of two values are still recoverable. The table gives the quotient of the stable Weil-column lattice by the columns available at that boundary.

[Read the all-prime-powers paper (PDF)](paper/unitary-boundary-all-q.pdf) · [LaTeX source](paper/unitary-boundary-all-q.tex) · [Theorem and recovery criterion](boundary-all-q.md#boundary-theorem)

| Source rank | 1 | 2 | 3 | 4 | Every $r\ge5$ |
|---|---:|---:|---:|---:|---:|
| Cyclic quotient, given by its order | Infinite | $q^2-1$ | $q(q^2-1)$ | $q^2(q^2-1)$ | $q^2-1$ |
| Example at $q=2$ | Infinite | 3 | 6 | 12 | 3 |

For $r\ge2$, an integer combination $\sum_C a_C\chi(g_C)$ is recoverable with the same coefficients for every character exactly when the order in the table divides $\sum_C a_C$. At $r=1$ the condition is $\sum_C a_C=0$. For example, at $U_4(4)\times U_7(4)$ the least positive multiplier for any individual class value is **240**. The direct computation below reconstructs this quotient from integer Weil columns.

The same rank-two identity explains the two exceptional factors. In ranks three and four the orbit used to lift it can meet the original type. The two Hall coefficients on that orbit have denominator $q$ or $q^2$. Integer congruences show these factors are necessary even over extension fields. [Rank two](rank-two-all-q.md) · [Rank three](rank-three-all-q.md) · [Rank four](rank-four-all-q.md) · [All ranks from five](high-rank-all-q.md)

The December 1 preprint treats $q=2$. [Earlier paper (PDF)](paper/integral-unitary-recovery.pdf) · [Zenodo DOI 10.5281/zenodo.24745897](https://doi.org/10.5281/zenodo.24745897)

## What changes two ranks before stability?

For $U_5(q)\to U_8(q)$, put $M=q^2-1$. The integral obstruction is $\mathbb Z/M\mathbb Z\oplus(\mathbb Z/(q^2M)\mathbb Z)^q$. At $q=3$, individual character values can need multiplier 8, 24 or 72 depending on the scalar eigenspaces. From source rank six onwards, the same problem at target rank $2r-2$ has quotient $\mathbb Z/M\mathbb Z\oplus(\mathbb Z/(qM)\mathbb Z)^q$ for every prime power. [Theorem and exact recovery criterion](high-rank-second.md) · [Detecting the factor $q$](high-rank-second-characteristic.md) · [Integer computations](high-rank-second.md#reproduce-the-results)

[Read the paper for ranks five and above (PDF)](paper/high-rank-second.pdf) · [LaTeX source](paper/high-rank-second.tex)

For $U_4(q)\times U_6(q)$, all character values can be recovered over the rationals. The integral obstruction is $(\mathbb Z/D\mathbb Z)^{q+1}$ with $D=q^2(q^2-1)$. Its exponent is the same as at target rank seven, where the obstruction is cyclic. For $q\ge4$ every individual value needs exactly the multiplier $D$, while some differences are integrally recoverable. [Rank-four paper (PDF)](paper/rank-four-second.pdf) · [Theorem and recovery test](rank-four-second.md) · [Recompute the quotient from Weil columns](rank-four-second.md#reproduce-the-finite-checks)

For $U_3(q)\times U_4(q)$ the quotient is $\mathbb Z\oplus(\mathbb Z/D\mathbb Z)^q$, with $D=q(q^2-1)$. A rank-four lift loses one irreducible character of degree $q(q-1)$. On the remaining directions, $q$ independent congruences determine integral recovery. For instance, at $q=3$ the value on a single length-three Jordan block is recoverable exactly at multiples of 24, whereas no positive multiplier recovers a value on an irreducible degree-three class. The test for any combination uses only the dimensions of its scalar eigenspaces. [Theorem and recovery criterion](rank-three-second.md) · [Proof of the relations](rank-three-second-presentation.md) · [Independent congruences](rank-three-second-detectors.md) · [Reproduce the Smith factors and all class images](rank-three-second.md#reproduce-the-finite-checks)

[Read the rank-three follow-up (PDF)](paper/rank-three-second.pdf) · [LaTeX source](paper/rank-three-second.tex) · [Calculate the least multiplier](rank-three-second.md#apply-the-criterion)

## Three ranks before stability

For $U_r(q)\to U_{2r-3}(q)$ the quotient stabilizes at **source rank nine** for every prime power $q$. In ranks six and eight every individual character value requires exactly $q^2(q^4-1)$. In rank seven and every rank from nine, a simple degree-$r$ class requires only $q^4-1$, while a class with a Jordan plane can still need $q^2(q^4-1)$. At $q=3$ the simple-class multipliers in ranks 6, 7, 8 and 9 are **720, 80, 720 and 80**. [Invariant factors and proof](high-rank-third.md#invariant-factors) · [Recovery of character values and their differences](high-rank-third.md#recovery-on-any-combination-of-classes) · [Check the certificates](high-rank-third.md#reproduce-the-results)

For $U_5(q)\to U_7(q)$, write $M=q^2-1$ and $D=q^2M$. For every prime power $q$ the nontrivial invariant factors are **one $qM$, $(q+1)^2-2$ copies of $D$, and one $D(q^4-1)$**. A single Jordan block of length five requires the largest multiplier. At $q=2$ its value needs 180, while its difference with another class whose value also needs 180 is integrally recoverable. Four explicit divisibility tests decide recovery for any signed combination. [Rank-five classification](rank-five-third-classification.md) · [Recovery formula and calculator](rank-five-third-classification.md#closed-recovery-test)

For every $r\ge5$, the quotient at target $2r-3$ has exactly $(q+1)^2$ nontrivial invariant factors. A separate determinant formula on the source computes all factors and the least multiplier in every rank. [Source presentation and independent computations](third-boundary.md)

## Four ranks before stability

The lift $U_6(q)\to U_8(q)$ loses one irreducible character, the cuspidal unipotent character indexed by $(3,2,1)$. At $q=2$, 243 of the 324 individual class values admit no positive recovery multiplier. For every prime power a single integer equation decides existence, and the least multiplier on its kernel is given by four defining-characteristic tests and four coprime core lattices. [Recovery formula and examples](rank-six-fourth-classification.md#least-multiplier-for-a-character-value-combination) · [The missing character](fourth-boundary-detectors.md#identification-with-the-cuspidal-unipotent-character)

The rank-six quotient has one free summand and exactly $q^3+2q^2+3q+2$ nontrivial torsion factors. Their orders and multiplicities have closed formulas for every $q$. For example, swapping the lengths of a size-four and a size-two block at two distinct scalars gives a difference with least multiplier $q^4(q^2-1)^2$. At source ranks seven and above, every fourth-boundary class value admits a multiplier. [Full invariant-factor table and proof](rank-six-fourth-classification.md) · [Independent checks at seven field sizes](rank-six-fourth-characteristic.md) · [Rank transition](fourth-boundary-rational.md)

At $U_7(q)\to U_{10}(q)$ the free component disappears. The largest invariant factor falls from $q^4(q^2-1)(q^4-1)$ in rank six to $q^3(q^2-1)(q^4-1)$. A single value on the scalar block partition $(6,1)$ already requires this full multiplier. At $q=3$ the least multipliers on a simple septic orbit, the scalar partition $(7)$ and the scalar partition $(6,1)$ are respectively 640, 8,640 and 17,280. [Full table for every prime power](rank-seven-fourth-classification.md) · [Least multiplier for any signed combination](rank-seven-fourth-classification.md#least-multiplier-on-a-specified-combination) · [All 7,020 target columns at $q=2$](test/rank-seven-fourth-target.py)

For $U_8(q)\to U_{12}(q)$, two scalar counts decide the least multiplier of **every individual character value**. If $k$ scalar orbits occur and $d$ of them have at least two Jordan blocks, the answer is $q^4(q+1)(q^4-1)/\gcd(q^2,1-k+qd)$. A simple degree-eight orbit attains the maximum. At $q=2$ the odd part stays 45 across ranks seven and eight, while the defining part grows from 8 to 16, taking the maximum from 360 to 720. [Invariant factors and proof](rank-eight-fourth-classification.md#invariant-factors) · [All single-value multipliers](rank-eight-fourth-single-spectrum.md) · [Recovery of signed combinations](rank-eight-fourth-classification.md#least-multiplier-on-a-signed-combination)

## How to check the classification

From the repository root, Python 3.10 or newer can reproduce the exceptional ranks using only the standard library.

```sh
python -B -S test/exceptional-boundary.py 3 4
python -B -S test/exceptional-all-q.py
python -B -S test/rank-three-transfer.py
python -B -S test/rank-four-congruences.py
```

The first two commands compute or verify the relative integer lattices. The last two check the local identities in the proofs. For $U_4(4)$ the second command covers all 31,885 rank-seven target types and all 128,290 rank-eight types, and checks that a rank-three column has order 240. [Integral quotient verifier](test/exceptional-all-q.py) · [Rank-four symbolic verification](test/rank-four-congruences.py) · [Scope of the literature comparison](prior-work.md#the-fixed-rank-quotient-for-all-prime-powers)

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

For $r\ge5$, a difference of two group averages detects $q^2-1$ and lifting an identity from rank two gives the matching upper bound. For ranks three and four, integral relations additionally detect $p^f$ and $p^{2f}$, where $q=p^f$. Is there an earlier fixed-target Hall identity that also gives these full powers in the relative integer lattice? [Comparison for all prime powers](prior-work.md#the-fixed-rank-quotient-for-all-prime-powers) · [Question for specialists about the earlier paper](prior-work.md#does-the-hall-calculation-already-give-the-boundary-quotient)

## Further results for the field size two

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

To check the $q=2$ entries at ranks two through five, pass `2 3 4 5` to either command. Passing `6` gives a further check with expected index 3. [Boundary proof at field size two](boundary-index.md)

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

For the all-prime-powers result, cite Hiroki Sugishita, *The integral boundary of finite unitary theta lifts over every finite field*, 3 December 2026, with the repository revision consulted. To rebuild the paper, run `tectonic paper/unitary-boundary-all-q.tex` from the repository root. [Manuscript](paper/unitary-boundary-all-q.pdf) · [Source and bibliography](paper/unitary-boundary-all-q.tex)

For the December 1 preprint on $q=2$, cite Hiroki Sugishita, *Integral recovery of character values at the boundary of finite unitary theta lifts*, research manuscript dated 1 December 2026. [Paper](paper/integral-unitary-recovery.pdf) · [Source](paper/integral-unitary-recovery.tex). The tagged release records the cyclic boundary quotient in all ranks. The later fixed version includes the criterion for individual evaluations and their integer combinations. [Boundary-index release](https://github.com/sugish/finite-unitary-theta-stability/releases/tag/boundary-index-v1.0.0) · [Class-value criterion](https://github.com/sugish/finite-unitary-theta-stability/blob/1d1d5e4a9fdd5b9fd4f73e25436eca33aa7a1f4d/boundary-index.md#which-character-values-can-be-recovered-at-the-boundary)

The earlier two- and three-lift examples motivated the four-lift calculation. The note and verification programs were developed with AI assistance. External review is welcome, especially a reference establishing the integral recovery theorem or a correction to a specific proof step. [Earlier computational note](https://github.com/sugish/cubic-lattice-oscillations/blob/v0.1/finite/README.md) · [Issue tracker](https://github.com/sugish/finite-unitary-theta-stability/issues)

<a name="日本語の概要"></a>

## Japanese summary

$U_8(q)$ から $U_{12}(q)$ への持ち上げでは、単独の指標値の最小復元倍率は、スカラー固有値の種類数と、そのうち複数のジョルダンブロックを持つ種類数だけで決まります。$q=2$ の1,560共役類では180倍が348類、360倍が402類、720倍が810類です。次数8の単純軌道はすべての素数冪で最大倍率を取ります。[階数8の公式と証明](rank-eight-fourth-classification.md)

$U_7(q)$ から $U_{10}(q)$ への持ち上げでは、階数6で残っていた自由成分が消え、すべての指標値が有限倍率で復元できます。任意の素数冪で商の不変因子・重複度と各整数結合の最小復元倍率が決まりました。全体の最大倍率は階数6の有限部分の $1/q$ です。[階数7の分類と具体例](rank-seven-fourth-classification.md)

$U_6(q)$ から $U_8(q)$ への持ち上げについて、全素数冪で商の不変因子と重複度が決まりました。自由成分は一つで、有限部分には六種類の位数が現れます。指標値の任意の整数結合について最小復元倍率を求められます。たとえば、異なる二つのスカラーで長さ4と長さ2のブロックを交換した指標値の差は、ちょうど $q^4(q^2-1)^2$ 倍で復元できます。[分類定理と検算手順](rank-six-fourth-classification.md) · [失われる指標](fourth-boundary.md#the-missing-character)

安定域の三段手前では、全素数冪 $q$ で、どの共役類の指標値も階数6と8では単独で $q^2(q^4-1)$ 倍を要します。階数7とすべての階数9以上では共通の生成元の位数が $q^4-1$ に下がり、各共役類に必要な倍率をジョルダンブロックから判定できます。[不変因子・復元条件・階数8が例外になる理由](high-rank-third.md)

階数5から7への持ち上げでは、全素数冪で商の不変因子と、指標値の任意の整数結合に必要な最小倍率を決定しました。最大倍率 $q^2(q^2-1)(q^4-1)$ は、長さ5のジョルダンブロック一つからなる共役類で達成されます。階数5以上の三段手前では、非自明な不変因子の個数は常に $(q+1)^2$ です。[階数5の分類と復元公式](rank-five-third-classification.md) · [高階数と検算手順](third-boundary.md)

階数5から8への持ち上げでは、$q=3$ の単独の指標値に必要な倍率は、固有空間に応じて8、24、72のいずれかです。すべての素数冪で整数係数による復元条件を決定し、階数6以上ではスカラー方向の因子が $q^2(q^2-1)$ から $q(q^2-1)$ に変わることも証明しました。[一般定理と復元条件](high-rank-second.md)

階数4から6への持ち上げでは、すべての指標値を有理係数で復元できます。整数係数での復元を妨げる商は、すべての素数冪 $q$ で、位数 $q^2(q^2-1)$ の巡回群 $q+1$ 個の直和です。[復元条件と小さい体での例外](rank-four-second.md#how-much-does-a-single-value-cost)

階数3から4への持ち上げでは、一つの既約指標が消えます。残る指標値のどの整数結合が復元できるかは、一つの等式と $q$ 個の合同式で判定できます。[第2境界の定理と計算例](rank-three-second.md)

すべての素数冪 $q$ について、有限ユニタリ群のテータ持ち上げが安定する一段手前で、元の指標値のどの整数結合を復元できるかを決定しました。2個の指標値の差は常に復元できます。単独の値に必要な最小の正の倍率は、階数2と5以上では $q^2-1$、階数3では $q(q^2-1)$、階数4では $q^2(q^2-1)$ です。階数1では係数の和がゼロであることが必要十分です。[統合論文（英語PDF）](paper/unitary-boundary-all-q.pdf) · [階数4の証明](rank-four-all-q.md)
