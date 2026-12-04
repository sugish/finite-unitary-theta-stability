# Rank seven four steps before stability, away from the characteristic

Let $q=p^f$, $m=q+1$, $M=q^2-1$, $B=q^4-1$ and $k_3=q^3+2q^2+3q+2$. Write $Q=L_{7,14}/L_{7,10}$ for the integral recovery quotient of the single lift $U_7(q)\to U_{10}(q)$. For every prime power its part of order prime to $p$ has invariant factors
$$
 (\mathbb Z/M)^{k_3-q-1}\ \oplus
 (\mathbb Z/B)^{q-1}\ \oplus
 \mathbb Z/(mB)\ \oplus\ \mathbb Z/(MB).
$$
All $k_3$ factors are nontrivial. The group $Q$ is finite, so each class evaluation is recoverable after taking a suitable positive multiple. [Finiteness in rank seven](fourth-boundary-rational.md#every-rank-from-seven)

## Four fixed matrices

Use the [two-alphabet decomposition](rank-six-fourth-coprime.md#separating-the-orbit-labels) over $\mathbb Z[1/q]$. Its Hall identities and integral change of variables apply to every source and target dimension. With a monomial of weight $k$ in the invariant alphabets, its coefficient is in the fixed two-alphabet summand with source $s=7-k$ and target $s+3$. For $s\le3$ the stable-range theorem gives equality of the two spans. Therefore it suffices to consider $k=0,1,2,3$. The stable rows, relative target rows and coordinates are exactly those in the [core matrix construction](tools/fourth-boundary-core.py) using `gap=3`.

| Source $s$ | Number of ambient coordinates | Nontrivial invariant factors prime to $p$ |
|---:|---:|---|
| 4 | 20 | $M$ |
| 5 | 36 | $M,M$ |
| 6 | 65 | $M$ four times, $B$ once |
| 7 | 110 | $M$ eight times, $mB,MB$ |

Here are the symbolic calculations establishing the table. They use $Y$ for the formal field size. The stable rows are put in echelon form, allowing multiplication by powers of $Y$ and their inverses. Every target row is expressed in this basis by exact polynomial division. Removing entries of the form $\pm Y^a$ splits off integral units at every prime of interest. The calculation then treats the following two sets of primes.

* **Primes dividing $M$.** At a prime $\ell\mid M$ one of $q\equiv\pm1\pmod\ell$ holds. The [integer polynomial pivot calculation](test/fourth-boundary-core-identity.py) inverts only pivot polynomials whose value is $1$ or $-1$ at the selected sign. After all such pivots and at each subsequent stage the numbers of residual columns are as follows.

| $s$ | Sequence of residual column counts | Divisions between successive counts |
|---:|---|---|
| 4 | $1,0$ | $M$ |
| 5 | $2,0$ | $M$ |
| 6 | $5,1,0$ | $M,\ q^2+1$ |
| 7 | $10,2,1,0$ | $M,\ (q+1)(q^2+1),\ q-1$ |

The factors in the last column accumulate under successive divisions. For example, the last two nonunit columns for $s=7$ have local factors $M(q+1)(q^2+1)=mB$ and $mB(q-1)=MB$. This argument also applies at $\ell=2$ for odd $q$ with the full valuations of all factors.

* **Primes away from $qM$.** Every torsion prime divides $|U_7(q)|$, so the order $d$ of $-q$ modulo $\ell$ belongs to $\{3,4,5,6,7\}$. Write $F(Y)$ for the monic associate of $\Phi_d(-Y)$ and work over $R=\mathbb Z[1/d!]$. Since $d\mid\ell-1$, every denominator in $R$ is a unit at $\ell$. For $d=3,5,6,7$ elementary reduction modulo $F$ splits off every residual column at every $s$. The specialization $Y=q$ maps this calculation to $\mathbb F_\ell$, giving trivial $\ell$-primary quotient.

  For $d=4$ the relation calculation is first performed over $R[Y]/(F^2)$ with $F=Y^2+1$. Modulo units it leaves exactly $0,0,1,2$ columns for $s=4,5,6,7$. In each residual row every entry is a multiple of $F$, and dividing representatives by $F$ spans the full remaining free module modulo $F$. To see why this determines the exact exponents, let $v=v_\ell(q^2+1)$. Evaluating the original reduction modulo $\ell^{2v}$ preserves the invertible transformations. It gives zeros modulo $\ell^v$ on the residual coordinates and, after division, a full-rank matrix modulo $\ell$. Thus each remaining local Smith factor has valuation exactly $v$. This also proves that no higher cyclotomic powers have been lost in the computation.

The [new standard-library checker](test/rank-seven-fourth-core.py) performs both parts. For a cyclotomic pivot it computes a polynomial inverse by Euclidean division, checks that all denominator primes are at most $d$, and checks the product with the original pivot in the quotient ring. When no single matrix entry is suitable, it forms a combination of rows and their polynomial multiples whose entry is a unit. Adjoining this row preserves the row span. Each step removes one unit coordinate. The calculation takes place in a ring of bounded polynomial degree independently of the numerical value of $q$.

Let $e_k$ be the number of weight-$k$ monomials in the invariant alphabets. Then $e_0=1$, $e_1=m-2=q-1$ and $k_3=10+5e_1+2e_2+e_3$, by the [degree-three monomial count](rank-six-fourth-coprime.md#fixed-polynomial-matrices). The four rows of the table thus supply $8+4e_1+2e_2+e_3=k_3-q-1$ copies of $M$, $e_1$ copies of $B$, and one copy each of $mB$ and $MB$. This proves the formula.

## A simple septic orbit and a scalar Jordan block

A simple orbit $P_7$ of degree seven exists for every $q$. Its class evaluation has prime-to-characteristic multiplier **$MB=(q^2-1)(q^4-1)$**, the entire coprime exponent. The class $J_7(a)$ with one length-seven block at a scalar has multiplier **$mB=(q+1)(q^4-1)$** away from $p$. Thus when $q>2$ these single evaluations require different multiples even before the defining characteristic is considered.

For $J_7(a)$ choose $a$ as the reference alphabet $D$. Its vector in the $s=7$ summand is $D_7$. The cyclic generator on the degree-seven orbit $P_7$ becomes the seventh power sum $p_7(D)$ plus an invariant generator of weight seven. The latter has stable target span, so its class in the quotient vanishes. Newton's formula expresses $p_7(D)$ in the same integral ambient basis as $D_7$.

To compute the order of each element, adjoin its vector as an extra relation to the $s=7$ core. The same symbolic reduction at $q\equiv\pm1\pmod\ell$ now gives residual widths $9,1,0$ in both cases. The consecutive common divisors are $M,m(q^2+1)$ for $p_7(D)$ and $M,B$ for $D_7$. Hence, at these primes, the nonunit factors of the quotient by the indicated vector are $M$ eight times, followed by $mB$ for $P_7$ or $MB$ for $J_7(a)$. At primes with $d=4$, the reduction modulo $(Y^2+1)^2$ leaves one copy of the local part of $q^2+1$ in both quotient groups. All remaining primes already had trivial group. The ratio of the order before and after adjoining the vector gives the announced multiplier at each prime, including $2$ when $q$ is odd. These two additional relations are checked by the [same polynomial verifier](test/rank-seven-fourth-core.py).

The class with two blocks of lengths six and one at the same scalar $a$ also has coprime multiplier $MB$. For the reference label $a$, the normalized Hall product $D_6D_1$ is $1/X$ times the split type $(6,1)$ plus $(X-1)/X$ times the single length-seven type, at $X=-q$. Thus its vector is $X D_6D_1-(X-1)D_7$. Adjoining this third vector gives the same reductions as adjoining the simple septic: eight local copies of $M$ and one of $mB$ at primes dividing $M$, and one local copy of $q^2+1$ at order four. These steps are checked for the polynomial vector before evaluating $q$. The [single-scalar congruence](rank-seven-fourth-standard.md) gives defining-characteristic order $q^3$ on this same class, so its individual character value attains the full exponent $q^3MB$.

## Recovering a prescribed signed combination

Write a normalized inverse-class indicator of type $\lambda$ as its Hall vector $v_\lambda$. Expand it in the cyclic symbols via the integral change from flag counts to complete symmetric functions. Substitute the two retained and the invariant alphabets, adding the expansions of the input classes with their prescribed signs. For each invariant monomial of weight $k\le3$, evaluate the order of its coefficient vector by the corresponding fixed matrix in the table. The least common multiple of the prime-to-$p$ parts of these orders is the **exact prime-to-characteristic multiplier**. In particular, integral recovery away from $p$ holds precisely when each of these parts is one. The decomposition is a direct sum, so cancellations within a coefficient vector and signed cancellations across classes are both included. [Coordinate construction](rank-six-fourth-coprime.md#least-multiplier-of-a-combination) · [Calculator](tools/rank-six-fourth-coprime.py)

~~~sh
python -B -S test/rank-seven-fourth-core.py
python -B -S tools/rank-six-fourth-coprime.py 7 --rank 7 --term 1 7.0:1
python -B -S tools/rank-six-fourth-coprime.py 7 --rank 7 --term 1 1.0:7
python -B -S test/rank-six-fourth-coprime.py 2 3 --rank 7 --limit 64
~~~

The two individual classes at $q=7$ in these commands have prime-to-characteristic multipliers $115{,}200$ and $19{,}200$. The final command compares the orders against the original labelled source relation lattice, also checking signed combinations with different choices of the retained and eliminated scalar labels. Setting `--limit 6000` repeats the check on all 717 and 5,816 classes respectively. The flag computation truncates invariant weight at three and reserves at most two scalar alphabets plus the labels required by its invariant monomials. It does not enumerate $U_7(q)$ or $U_{10}(q)$.
