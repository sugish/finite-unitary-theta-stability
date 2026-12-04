# Four ranks before stability for $U_8(q)\to U_{12}(q)$

A single value on a simple degree-eight orbit attains the exponent of the integral recovery quotient. At $q=2$ it requires the multiplier 720. On the same group a single scalar Jordan block requires 180. For every class the least multiplier depends on just **two counts**: the number of occupied scalar orbits and the number having at least two blocks.

## Invariant factors

Let $q=p^f$ be any prime power. Let $Q=L_{8,16}/L_{8,12}$ be the stable lattice of integral Weil columns on the full unitary group modulo the columns from target rank twelve. Put
$$
 m=q+1,\quad M=q^2-1,\quad B=q^4-1,\quad K=q^3+2q^2+3q+2,\quad
 A=(q^3-q)/3,\quad E=\binom q2,\quad S=K-A-E-2.
$$
Here $K$ counts the types of dimension three and $A$ its simple cubic orbits. Set $i=1$ at $q=2$ and $i=0$ otherwise.

**Theorem.** The quotient has free rank zero. Its nontrivial invariant factors in divisibility order are as follows. A row of multiplicity zero is omitted.

| Order | Multiplicity |
|---|---:|
| $M$ | $A$ |
| $qM$ | $1$ |
| $q^2M$ | $S-i$ |
| $q^2B$ | $i$ |
| $q^3M$ | $E-q+i$ |
| $q^3B$ | $q-i$ |
| $q^4mB$ | $1$ |

**Proof.** Finiteness follows from the [rational Gram computation](fourth-boundary-rational.md#every-rank-from-seven). Write $T=Q_p$. The [first two layers](rank-eight-fourth-layers.md) give one cyclic factor of order $q$ and $K-A-1$ others of orders divisible by $q^2$.

For $q\ge3$ the [relations for the high powers](rank-eight-fourth-upper.md) bound $q^2T$ by a quotient of $\mathbb Z/q^2\oplus(\mathbb Z/q)^E$. At $q=2$ the [integral elimination of every target column](test/rank-seven-fourth-target.py) gives $4T\simeq\mathbb Z/4\oplus\mathbb Z/2$ directly. For the matching lower bound take the [common congruence modulo $q^4$](rank-eight-fourth-common.md) and the [triangle congruences modulo $q^3$](fourth-boundary-uniform-triangles.md), one for each pair of nonbase scalar labels. On $x$ the common congruence has value one and every triangle is zero. On marks $t_{a^{\oplus2}\oplus b}$ for nonbase $a<b$, the triangle array is diagonal with entries $\pm1$ and the common congruence is zero. The combined map is surjective modulo $p$ and hence onto $\mathbb Z/q^4\oplus(\mathbb Z/q^3)^E$. Multiplying by $q^2$ attains the order of the upper bound. Consequently $q^2T\simeq\mathbb Z/q^2\oplus(\mathbb Z/q)^E$. A cyclic summand of order $p^h$ contributes order $p^{\max(0,h-2f)}$ there. Uniqueness of elementary divisors gives one factor of order $q^4$, $E$ of order $q^3$ and $S$ of order $q^2$, including when $f>1$.

Away from $p$ the [four integral core lattices](rank-eight-fourth-coprime.md) give $K-q-1$ factors of order $M$, $q$ of order $B$, and one of order $mB$. Pad the defining list with $A$ leading units and multiply the two lists in divisibility order. For $q\ge3$ there are at least $q$ cubic factors, whereas at $q=2$ there is just one. This accounts for $i$. ∎

## The least multiplier on one character value

Fix an inverse class $\lambda$. For each of the $m$ scalar orbits let $k_a$ be its number of Jordan blocks, including zero. For $X=-q$ set
$$
 L_a=[k_a]_X=\frac{1-X^{k_a}}{1-X},\qquad
 D_a={k_a\brack2}_X
 =\frac{(X^{k_a}-1)(X^{k_a-1}-1)}{(X-1)(X^2-1)}\quad(k_a\ge2).
$$
Set $D_a=0$ for $k_a=0,1$. Define
$$
 C=1-\sum_a L_a,\qquad
 H_{abc}=D_a(L_b-L_c)+D_b(L_c-L_a)+D_c(L_a-L_b).
$$
Let $k=\#\{a:k_a>0\}$ and $d=\#\{a:k_a\ge2\}$. The least positive multiplier is
$$
 \boxed{\displaystyle \frac{mBq^4}{\gcd(q^2,1-k+qd)}.}
$$
In particular a simple orbit $P_8$ gives $q^4mB$ and a scalar block $J_8(a)$ gives $q^2mB$. At $q=4$, for example, the defining part can also be 32 or 128. [List of all possible single-value multipliers and witnesses](rank-eight-fourth-single-spectrum.md)

The signed Hall count for $a^{\oplus2}\oplus b$ is $D_a L_b$ for distinct labels, giving the displayed triangle residue. All single indicators have order $mB$ away from $p$. At $p$ every single indicator has order divisible by $q^2$. An absent scalar gives this divisor by multiplication into the third boundary. With full scalar support, removal of a line at a scalar of local dimension one or two gives a unit difference of two plane coordinates modulo $p$. The triangle orders are absorbed by $q^2$ or the common fourth-power order, and $C\equiv1-k+qd\bmod q^2$. The [single-value proof](rank-eight-fourth-single-spectrum.md) gives the details and classifies every multiplier that occurs. The [profile replay](test/rank-eight-fourth-spectrum.py) independently checks all full-support cases.

## Why 360 becomes 720

At rank seven the largest multiplier is $q^3MB$, and the simple septic indicator has no defining-characteristic obstruction. At rank eight the common fourth-power obstruction takes value one on the simple octic indicator. In the upper-bound proof the source dimension eight permits two pure types at a degree-four orbit, whose positive centralizers both contain $q^4$ at $p$. These two calculations bound the order of the octic indicator from below and above at $p$. The largest coprime multiplier changes from $MB$ to $mB$. Thus the ratio of successive exponents is $q/(q-1)$, and at $q=2$ the common odd factor is 45 while the defining factor grows from 8 to 16. [Rank-seven comparison](rank-seven-fourth-classification.md#individual-character-values-and-the-sharp-uniform-multiplier) · [The two degree-four source types](rank-eight-fourth-upper.md#why-the-fourth-power-appears)

## Least multiplier on a signed combination

Let $F=\sum_\lambda n_\lambda\chi(g_\lambda)$ with inverse matching source types. The normalized inverse indicators pair with every ordinary character to give its values, so the least uniform multiplier is the order of their signed sum in $Q$. [Marked presentation and pairing](fourth-boundary-presentation.md#the-six-families-of-coordinates)

1. Fix a base scalar $b$. Let $d_1$ be the order modulo $q$ of the sum of $n_\lambda$ for which the local partition at $b$ is exactly $(1)$. These are the restricted means $E_4-E_5-E_6+E_7$ of the [short-factor proof](rank-eight-fourth-layers.md#the-factor-of-exact-order-q). On a normalized indicator, appending $J_h(b)$ to a residual partition contributes the positive centralizer ratio. Its exponent in powers of $q$ is $h-1+2\sum_j\min(h,k_j)-m_h$, where $k_j$ are the existing block lengths there and $m_h$ counts those equal to $h$. It vanishes only for $h=1$ and an empty residual partition at $b$, when the ratio is $q+1\equiv1\bmod q$.
2. For each scalar $a$, multiply the coefficient of each class by $(-q)^{k_a}$ and apply the rank-eight third-boundary recovery test. Also remove a scalar line of label $a$ or $b$ with its signed Hall count and take the difference of these two removal sums. Apply the rank-seven third-boundary test to that difference. Let $d_2$ be the lcm of the defining-characteristic parts of all these orders. Each divides $q^2$. [Removal and multiplication maps](fourth-boundary-detectors.md) · [Closed third-boundary tests](tools/rank-six-third-recovery.py)
3. For $d_3$ take the joint order modulo $q^3$ of the residues $\sum_\lambda n_\lambda H_{acb}(\lambda)$ for pairs of nonbase scalars $a,c$. Let $d_4$ be the order modulo $q^4$ of $\sum_\lambda n_\lambda C(\lambda)$.
4. Take $d'$ from the [coprime core calculation](rank-eight-fourth-coprime.md) on the combined coefficients. The answer is $d'\operatorname{lcm}(d_1,d_2,d_3,d_4)$. Unscaled integral recovery is equivalent to this integer being one.

For sufficiency in step 4, the reductions modulo $p$ of the common and triangle rows give $E+1$ independent forms. Together with the square rows in step 2 they span the reductions of all $q^2$-valued forms, of dimension $K-A-1$, by the [square-layer proof](rank-eight-fourth-layers.md#the-square-level-lower-bound). Extend the high forms by square rows to a basis of that space. They all vanish modulo $p$ on the short witness $u$, and the first test takes $u$ to one. The joint homomorphism onto the cyclic groups of the stated orders is surjective modulo $p$ and hence surjective. Its codomain has the order of $T$, proving that the tests recover the exact order of every element.

## Reproduce the results

~~~sh
python -B -S tools/fourth-boundary.py 2 --rank 8 --closed --term 1 8.0:1
python -B -S tools/fourth-boundary.py 3 --rank 8 --closed --term 1 1.0:8
python -B -S test/rank-seven-fourth-target.py --rank 8
python -B -S test/rank-seven-fourth-primary.py 4 --rank 8
python -B -S test/rank-seven-fourth-primary.py 5 --rank 8
python -B -S test/rank-seven-fourth-recovery.py --rank 8 2 3
python -B -S test/rank-eight-fourth-spectrum.py
~~~

The first two commands return 720 and 2,880. At $q=2$ the quotient has orders $3^{[2]},6,12^{[18]},60,120,720$, where brackets indicate multiplicity. The 1,560 single values have least multipliers 180 (348 classes), 360 (402 classes) and 720 (810 classes). The target replay starts from all 30,225 columns of $U_{12}(2)$ and compares to the independent source lattice. The source calculation gives the following defining components.

| $q$ | Source classes | Order $q$ | Order $q^2$ | Order $q^3$ | Order $q^4$ |
|---:|---:|---:|---:|---:|---:|
| 2 | 1,560 | 1 | 19 | 1 | 1 |
| 3 | 17,784 | 1 | 43 | 3 | 1 |
| 4 | 128,290 | 1 | 82 | 6 | 1 |
| 5 | 646,476 | 1 | 140 | 10 | 1 |

The all-field proofs use exact polynomial identities, integral lattice arguments and finite certificates verified in Python. The numerical Smith computations above provide separate checks at the indicated fields.

At the proper prime power $q=4$, the labelled source Smith calculation also gives defining order 128 for three distinct scalar lines plus a simple quintic, and 32 for three scalar doubles plus two other scalar lines. These examples test intermediate powers of the field characteristic.

~~~sh
python -B -S test/rank-seven-fourth-primary.py 4 --rank 8 --term 1 1.0:1,1.1:1,1.2:1,5.0:1
python -B -S test/rank-seven-fourth-primary.py 4 --rank 8 --term 1 1.0:1,1.0:1,1.1:1,1.1:1,1.2:1,1.2:1,1.3:1,1.4:1
~~~
