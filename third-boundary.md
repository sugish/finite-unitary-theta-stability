# Three ranks before stability

For the lift from $U_5(2)$ to $U_7(2)$, one character value can require a multiplier of 180. Two values that each require 180 can have a difference recoverable with integer coefficients. This note gives the least multiplier of **any** integral linear combination, for every prime power $q$ and every source rank $r\ge5$. The quotient always has exactly $(q+1)^2$ nontrivial invariant factors. Their orders are given by finite determinants on the source. In every rank the part prime to $q(q^2-1)$ also has a short closed formula.

In rank five the three distinct orders have a closed form: $q(q^2-1)$, $q^2(q^2-1)$, and $q^2(q^2-1)(q^4-1)$. There is also a direct gcd test that uses only the classes in the requested combination. [Rank-five theorem and multiplicities](rank-five-third-classification.md) · [Direct recovery formula](rank-five-third-classification.md#closed-recovery-test)

## The quotient and the recovery test

In source ranks six and seven, the invariant factors and three explicit divisibility tests are known for every $q$. Every individual rank-six class requires $q^2(q^4-1)$. In rank seven the common generator loses its characteristic factor of order $q^2$, and a simple degree-seven class requires $q^4-1$. [Rank-six classification](rank-six-third-classification.md) · [Rank-seven classification and recovery](rank-six-third-classification.md#what-changes-in-rank-seven)

Use the full unitary groups over $\mathbb F_{q^2}$. Let $S_r=L_{r,2r}$ be the stable integer span of the Weil columns on $U_r(q)$, $n=2r-3$, and $Q_r=S_r/L_{r,n}$. Integral recovery of $\sum_C b_C\chi(g_C)$ means that a single integer combination of the lifted character values at target rank $n$ gives this sum for every ordinary character $\chi$ of the source. The overall sign of the Weil character can be absorbed in the integer coefficients. Label source types by inverse classes as in the [stable recovery theorem](boundary-all-q.md#stable-lattice).

Let $\lambda$ run over partitions on the orbits of $z\mapsto z^{-q}$, with weight $|\lambda|$ equal to the sum of the block lengths times their orbit degrees. Put $c_\lambda=|C_{U_{|\lambda|}(q)}(g_\lambda)|$, $a_\lambda=(-1)^{|\lambda|}c_\lambda$. Write $B_{\nu\lambda}$ for the submodule count polynomial evaluated at $(-q)^d$ on each orbit of degree $d$. The Hall injection has value $I_\lambda(\nu)=a_\lambda B_{\nu\lambda}$. In particular $I_\lambda(\nu)=a_\nu\mathbf1_{\lambda=\nu}$ if both weights are $r$.

Use $W=\mathbb Z^w$, with two basis vectors $X,U$, one $Y_a$ for each scalar $a$, and one $Z_\mu$ per type of weight two. With $m=q+1$, this gives $w=2+m+m^2$, independent of $r$. Define $P_\lambda\in W$ by

| Weight | Vector |
|---|---|
| $\le r-4$ | $0$ |
| $r-3$ | $X$ |
| $r-2$ | $U+\sum_a B_{\lambda a}Y_a$ |
| $r-1$ | $-U+\sum_\mu B_{\lambda\mu} Z_\mu$ |
| $r$ | $-X-\sum_a B_{\lambda a}Y_a-\sum_\mu B_{\lambda\mu} Z_\mu$ |

Let $H=|U_r(q)|=q^{r(r-1)/2}\prod_{j=1}^r(q^j-(-1)^j)$. For each **lower** type $|\lambda|<r$, form

$$
 R_\lambda=H P_\lambda-\sum_{|\nu|=r}(H/a_\nu)I_\lambda(\nu)P_\nu .
$$

The integer matrix $A$ has $w$ columns. Include each $R_\lambda$ as a row. Also include the rows
$$
 H^{-1}\sum_\lambda u_\lambda R_\lambda,\qquad
 0\le u_\lambda<H,\qquad
 a_\nu\mid\sum_\lambda u_\lambda I_\lambda(\nu)\quad (|\nu|=r).
$$
These formulas specify $A$ entirely in terms of $q,r$. The computation below generates the same row lattice locally at each prime and avoids enumerating the coefficient box.

**Theorem.** Write $\Delta_j(A)$ for the nonnegative gcd of all its $j$-rowed square minors, with $\Delta_0=1$. Then $\Delta_w(A)>0$ and
$$
 Q_r\simeq\bigoplus_{j=1}^w \mathbb Z/\big(\Delta_j(A)/\Delta_{j-1}(A)\big)\mathbb Z.
$$
For a combination with coefficients $b_C$, let $z=(-1)^r\sum_C b_C P_{\nu(C)}$, using the top injection matching the normalized indicator of $C^{-1}$. The least uniform multiplier is
$$
 k=\frac{\Delta_w(A)}{\Delta_w\!\left(\begin{smallmatrix}A\\ z\end{smallmatrix}\right)} .
$$
In particular the combination is integrally recoverable exactly when the two maximal determinantal divisors agree. Every individual class value is rationally recoverable. Two classes with identical signed counts of all weight-one and weight-two submodules have integrally recoverable difference.

**Proof of the presentation and test.** The Hall injections of weights $\le r$ generate $S_r$. The [marked presentation](rank-five-third-presentation.md#a-presentation-using-source-relations-only) identifies $Q_r$ with $W/P(K)$, where $P(e_\lambda)=P_\lambda$ and $K$ is the integer kernel of $e_\lambda\mapsto I_\lambda$ on the source. For the exceptional input $r=5,q=2$, the degree-two simple used in the top-row proof is absent. The [direct integer certificate](test/rank-five-third.py) verifies that row on every one of the 141 normalized class indicators using the stated integral representatives of the formal generators. The formal boundary identity, surjectivity and kernel argument in the marked presentation then apply unchanged.

By the top diagonal, a given vector of lower coefficients $v$ extends to an element of $K$ exactly when the displayed divisibilities hold. Its unique top coefficient at $\nu$ is $-\sum_\lambda v_\lambda I_\lambda(\nu)/a_\nu$. Its image in $W$ is $H^{-1}\sum_\lambda v_\lambda R_\lambda$. Since every $a_\nu$ divides $H$, the allowed $v$ are generated by $H$ times the coordinate vectors and the listed residue representatives. This proves integrality of the rows and identifies their span with $P(K)$. The full-rank assertion follows below. Smith normal form gives the invariant factors. Adjoining $z$ to the rows replaces the group by its quotient by the cyclic subgroup generated by $z$. The ratio of indices is the order of $z$. Pairing a character with the normalized inverse-class indicator gives its value at $g_C$, and the irreducible characters distinguish class functions. This proves the test.

## Finiteness and the primes to check

Over the rationals and over each field $\mathbb F_\ell$ with $\ell\nmid H$, the quotient vanishes. To see this, let $f$ be a linear functional on the quotient over either field. The normalized indicators form a basis of all source functions there, since their centralizers are units. The mean of the pointwise product is a perfect pairing. The top row of the table says that $f$ is pairing against a function $V$ in the span of $J_\mu=(-1)^{|\mu|}I_\mu$, $|\mu|\le2$: on an indicator its value is a common signed linear combination of $1,B_{\nu a},B_{\nu\mu}$, and $J_\mu(\nu)=c_\mu B_{\nu\mu}$.

For $|\lambda|,|\mu|\le2$ the [signed injection pairing, equation (3)](rank-five-third-presentation.md#rank-five-primes-away-from-qm) gives
$$
 \langle J_\lambda,J_\mu\rangle_r
 =\sum_\tau B_{\lambda\tau}c_\tau B_{\mu\tau}.
$$
No term is truncated because $r\ge5$. The matrix $B$ on these types is unitriangular. Each $c_\tau$ divides $H$ by the block embedding of the smaller group. The Gram matrix is therefore invertible over either field. When $r\ge6$, the table kills every injection through weight two, forcing $V=0$.

For $r=5$, $f$ kills weights zero and one and takes one common value $x$ on the weight-two injections. Write $V=\sum w_\mu J_\mu$. In the Gram factorization above the equations at weights zero and one kill the corresponding entries of $\operatorname{diag}(c)B^{\mathsf T}w$. The equations at weight two now read $w_\mu=x/c_\mu$. Thus $\sum_{|\mu|=2}w_\mu=x$ by the class equation of $U_2(q)$. A simple degree-three orbit $P$ is disjoint from every type of weight at most two. Equation (3) gives $\langle J_P,J_\mu\rangle=1=\langle1,J_\mu\rangle$ for these types. Hence $f(J_P)=f(1)=0$, while the table gives $f(J_P)=-f(U)$, writing $f(U)$ for the value on its class. A simple degree-four orbit $D$ has the same pairings for $|\mu|\le1$ and pairing zero for $|\mu|=2$, since the combined weight exceeds five. Consequently $f(J_D)=-x$. The table gives $f(J_D)=-f(U)=0$. Thus $x=0$ and the small Gram matrix forces $V=0$. Simple orbits of both specified degrees exist for every $q\ge2$. This proves finiteness and excludes all primes outside $H$.

## Which parts have a short formula?

Put $M=q^2-1$ and $C_0=(q^2+1)/\gcd(2,q^2+1)$. For **every $r\ge5$** the part of $Q_r$ prime to $qM$ is cyclic of order $C_0$. On any combination with coefficients $b_C$, this part of the least multiplier is $C_0/\gcd(C_0,\sum_C b_C)$. The four-dimensional mean coordinate also gives the elementary necessary condition $q^4-1\mid\sum_C b_C$ for integral recovery: it vanishes on every boundary column and takes value one on every normalized top indicator. [Rank-five proof](rank-five-third-presentation.md#rank-five-primes-away-from-qm) · [Transfer to all higher ranks](rank-five-third-presentation.md#all-ranks-primes-away-from-qm)

Exactly $(q+1)^2$ generators are necessary and sufficient for $Q_r$. The lower bound comes from simultaneous cyclic quotients whose orders all contain $M$. For the upper bound, a relation on the residual $U_2(q)$ eliminates each scalar-double coordinate with coefficient one. Two independent sum relations eliminate two more of the original $2+(q+1)+(q+1)^2$ coordinates. Hence the determinantal formula has precisely $(q+1)^2$ factors greater than one. [Minimal-generator proof](rank-five-third-presentation.md#minimum-generator-count) · [Simultaneous coordinates](rank-five-third-presentation.md#restriction-and-degree-two-marks) · [Witnesses](rank-five-third-detectors.md)

In **rank five**, for $q=p^f$, the complete $p$-primary part is
$$
(Q_5)_{(p)}\simeq \mathbb Z/q\mathbb Z\ \oplus\
       (\mathbb Z/q^2\mathbb Z)^{(q+1)^2-1}.
$$
Thus one characteristic factor has order $p^f$ and all the others have order $p^{2f}$. To obtain the upper bound, Hall transfer clears the mark denominators with $q^2$. A target with one long Jordan block on each orbit gives the separate bound $q$ on the image of a weight-two column. For the matching lower bound, the certificate for an individual degree-two orbit verifies 504 **polynomial identities** before specializing $q$. The small field with no degree-two orbit is covered by the direct integer computation. [Upper bound and matching orders](rank-five-third-presentation.md#rank-five-defining-upper) · [Single-orbit proof](rank-five-third-local-mark.md) · [Verify the identities](test/rank-five-third-local-mark.py)

The table records the **nonunit invariant factors**, with multiplicities in parentheses. The rank-five entries independently test the closed theorem. At primes dividing $q^2-1$, the additional factor in the largest order is detected by correcting the four-dimensional mean with a second average at a chosen scalar. The correction also applies at the prime two. [Proof of the largest factor](rank-five-third-classification.md)

| Source rank | $q$ | Invariant factors |
|---:|---:|---|
| 5 | 2 | 6, 12 (7), 180 |
| 5 | 3 | 24, 72 (14), 5,760 |
| 5 | 4 | 60, 240 (23), 61,200 |
| 5 | 5 | 120, 600 (34), 374,400 |
| 6 | 2 | 6 (3), 12 (5), 60 |
| 7 | 2 | 3, 6 (3), 12 (4), 60 |

For $U_5(2)$, six simple degree-five classes need multiplier 90. The 27 classes containing a scalar Jordan block of length three need 60. The remaining 108 classes need 180. For instance, the length-five block at the first scalar and the direct sum of a length-two block there and a simple degree-three orbit both need 180. Their marks coincide, so their difference needs multiplier one. For $U_5(3)$, the 48 simple degree-five classes need 1,920 and the other 552 need 5,760. The last two rows of the table show why a rank-independent list of factors from rank six onwards would already fail at $q=2$. The theorem and recovery test apply also in these higher ranks.

## Reproduce the results

Run from the repository root using Python 3.10 or later and its standard library. The source-only calculator accepts every prime power and every rank $r\ge5$. Its class IDs refer to the inverse orbit/block labels listed for that particular $q,r$.

~~~sh
python -B -S tools/third-boundary.py 4
python -B -S tools/third-boundary.py 2 --classes
python -B -S tools/third-boundary.py 2 --term 1 6 --term -1 109
python -B -S tools/third-boundary.py 2 --rank 7
~~~

The signed combination in the third command gives multiplier 1. At a prime $p\mid H$, the calculator intersects the lower-coefficient congruences modulo $p^{v_p(H)}$. For a single congruence it takes a coefficient of least valuation, clears the other coefficients with that pivot and multiplies its generator by the order of its residue. Adding period multiples of the coordinate vectors lifts the resulting kernel. Dividing the projected rows by this period differs from division by $H$ by a local unit. Local Smith elimination increases precision until every pivot is visible and applies its column operations to the requested class combination. The finiteness proof ensures termination. Runtime and memory grow with the number of source types.

The source calculation at $q=7,8,9$ also gives the rank-five pattern above. The largest factors are respectively 5,644,800, 16,511,040 and 42,508,800. The operations in this calculation are exact; the target-side checks below cover $q=2,3,4,5$.

An independent calculation builds the **actual target columns**, the stable lattice and the relative Smith form. The following runs verify all marked class images, test minimality of their individual multipliers by exact lattice membership, and reproduce the two small-field rank-five rows and both higher-rank rows of the table.

~~~sh
python -B -S test/rank-five-third.py 2 --term 1 6 --term -1 109
python -B -S test/rank-five-third.py 3
python -B -S test/rank-five-third.py 2 --rank 6
python -B -S test/rank-five-third.py 2 --rank 7
~~~

The last command is the longer check. It covers all 14,622 rank-eleven targets and 126,522 stable rank-fourteen targets in 1,583 and 7,084 symmetry representatives. At rank six all 324 classes need multiplier 60. At rank seven, 33 classes need 15, 69 need 30 and 615 need 60.

For $q=4,5$, the independent projection check takes actual columns for all 31,885 and 129,000 boundary types, grouped by label symmetries. The images of stable functions in the product of the projected quotients give the full lists in the table as **lower bounds**. The source calculation supplies the matching upper bounds. Thus the map to the joint image is injective. Its single-class orders give an independent calculation of the recovery multiplier for all 1,935 and 5,088 classes respectively. At $q=4$ the four possible multipliers are 12,240 (75 classes), 15,300 (204), 20,400 (930) and 61,200 (726). At $q=5$ they are 74,880 (624), 124,800 (1,674) and 374,400 (2,790).

~~~sh
python -B -S test/rank-five-third-projections.py --classes
~~~
