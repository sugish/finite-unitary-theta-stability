# The first two defining-characteristic layers at the fourth boundary in rank seven

Let $q=p^f$, $m=q+1$, and $K=q^3+2q^2+3q+2$, the number of types of dimension three. Let $T$ be the defining-characteristic part of $S_7/L_{7,10}$. This quotient is [finite](fourth-boundary-rational.md#every-rank-from-seven). Use the marks $x,u,y_i,v_i,z_\mu,t_\nu$ of the [integral presentation](fourth-boundary-presentation.md#the-six-families-of-coordinates).

**Theorem.** $T$ has exactly $K-1$ nontrivial invariant factors. Exactly one has order $q$, and the remaining $K-2$ have orders divisible by $q^2$. The order-$q$ summand splits on $u=[I_{P_4}]$, for a simple quartic orbit $P_4$.

## Counting the generators

Start with $2+2m+m^2+K$ marks. For $j=3,2,1$, transfer relations on the source $U_j$ by multiplying their injections by $I_{P_{7-j}}$ at a simple orbit of degree $7-j$. Here $7-j>j$. Every summand in the relation omits that orbit, and a source meeting the orbit has exactly one box on it, leaving a complement of weight $j$. Thus these are relations on actual functions.

For $j=3$ the residual kernel is primitive of rank $1+m+m^2$. Its projection on the $t_\nu$ after transfer is minus its coefficient on each weight-three type $\nu$, since the quartic orbit contributes no small marks. In the kernel of this projection modulo $p$, the relation is supported in weights at most two. In the stable lattice on $U_3$ there is at most one independent such relation modulo $p$, by the [small-source lemma](rank-six-fourth-generator-count.md#low-injections-on-the-rank-three-source). We obtain at least $m^2+m$ independent relations detected on the cubic marks. The residual kernel for $j=2$ gives $m+1$ independent relations detected on $(v_i,z_\mu)$, with zero cubic marks. The $v_i,z_\mu$ entries are the negatives of the line and plane coefficients, and a constant supported on the empty type cannot vanish in $S_2/pS_2$ unless it is zero modulo $p$. The $j=1$ relation gives a further independent row with coefficient $-1$ on each $y_i$ and zero on all those higher coordinates. See the [residual-source argument](rank-six-fourth-generator-count.md#relations-from-residual-sources) for the primitive kernels.

There is one more relation in $T/pT$, supported on $x$. Omit a single simple orbit $P_d$, first of degree $d=3$ and then $d=5$. Take a target with 24 blocks of length seven at every other orbit of degree at most seven. Every rank-seven source has positive dimension outside $P_d$, so the target column is divisible pointwise by $q^{24}$. Each source centralizer has $p$-part at most $q^{21}$. Expanding the column in the centralizer-weighted indicators places it in $p(S_7\otimes\mathbb Z_{(p)})$.

Modulo $p$, the subtypes contributing to its Hall expansion are precisely the semisimple ones away from $P_d$, each with coefficient one. Indeed in the subgroup formula the second column of a nonsemisimple diagram contributes a positive power of $q$ against 24 ambient blocks. Every Gaussian coefficient counting a semisimple subtype has constant term one. Their weight series through degree seven is
$$
 F(t)=(1+t)(1-t^d)\pmod p,
$$
by the unitary orbit product $\prod_O(1-t^{|O|})^{-1}=(1+t)/(1-qt)$. Marking a fixed allowed semisimple subtype of weight $e$ multiplies the series by $t^e$. Write $Y,V,Z$ for the sums of all semisimple marks in their respective $y,v,z$ families. For $d=3$ the marked row is $-x-u-Y-V-Z$; for $d=5$ it is $u+Y+V+Z$. To see why even the omitted cubic mark causes no extra term, its multiplier in either row is $F_3-F_4=0$, with $F_j=[t^j]F$. Adding gives $-x=0$ modulo $p$. This relation is independent of the selected preceding rows by their successive projections. Subtraction from the presentation width gives $\dim_{\mathbb F_p}T/pT\le K-1$.

## A simple septic class has no defining-characteristic obstruction

In fact $x=0$ in $T$. This gives the **least multiplier $(q^2-1)(q^4-1)$** on the value at a simple septic orbit, by the [exact coprime calculation on that class](rank-seven-fourth-coprime.md). The mod-$p$ relation in the generator count can be lifted to every precision by also omitting an orbit of degree six.

Write $X=-q$ and work modulo $q^N$ for arbitrary $N\ge1$. Take at least $N+28$ blocks of length seven at every included orbit in each of the three large targets. Their columns belong to $q^N(S_7\otimes\mathbb Z_{(p)})$ by the same centralizer bound, since none of $3,5,6$ divides seven. For a local parameter $X^e$ the expansion again has only semisimple terms at this precision. The coefficient on $k$ simple summands is now $\prod_{i=1}^k(1-X^{ei})^{-1}$, by the subgroup formula. Marking $l$ of them gives this same weight with $k$ replaced by $k-l$, multiplied by $\prod_{i=1}^l(1-X^{ei})^{-1}$. Thus every allowable semisimple mark gives a shift of the *same* series times a constant depending only on the mark. The [large-rectangle calculation](rank-six-third-upper.md#why-the-common-generator-disappears-in-rank-seven) yields through degree seven
$$
 F^{(d)}(t)=(1+t)\prod_{j\ge0}(1-X^{dj}t^d)
$$
for the rectangle omitting $P_d$. Indeed the series at one included orbit is $\prod_{j\ge0}(1-X^{ej}t^e)^{-1}$. Multiplying over all orbits and applying the unitary orbit product at each $X^jt$ telescopes to $1+t$. These series may equivalently be evaluated at finite precision before taking their coefficients.

Use $Y,V,Z$ now for the corresponding weighted sums of the semisimple marks in the $y,v,z$ families. Write $a_d=(1-X^d)^{-1}$ and $b_3=[t^6]\prod_{j\ge0}(1-X^{3j}t^3)$. The three marked rows are
$$
\begin{aligned}
 R_3&=-a_3(x+u+Y+V+Z)-b_3(x+u+Y),\\
 R_5&=a_5(u+Y+V+Z),\\
 R_6&=a_6(x+u+Y).
\end{aligned}
$$
Each cubic-mark coefficient is zero because $F^{(d)}_3=F^{(d)}_4$, so the missing cubic mark does not affect the common weighted sums. The combination $R_3+(a_3/a_5)R_5+(b_3/a_6)R_6=-a_3x$ gives $x=0$ in $T/q^NT$, since each $a_d$ is a $p$-unit. The group $T$ is finite, so taking $N$ sufficiently large gives the result in $T$. The normalized indicator on a simple septic orbit maps to $x$ by the top injection row.

## The split factor of order $q$

On $U_3$ complementary submodule counts give $N_2=N_1$. Write this identity as
$$
 \sum_{|\mu|=2}(q/c_\mu)I_\mu+(q/m)\sum_i I_i=0
$$
with $c_\mu$ the positive centralizer. These coefficients belong to $\mathbb Z_{(p)}$. Transfer by $I_{P_4}$. The rows of $I_{P_4\oplus i}$ and $I_{P_4\oplus\mu}$ are $v_i$ and $-u-\sum_i B_{\mu i}v_i$, respectively. The class equation $\sum_\mu 1/c_\mu=1$ and the mean $\sum_\mu B_{\mu i}/c_\mu=1/m$ give $qu=0$.

Fix any scalar $a$. For $3\le j\le6$ let $E_j(F)$ be the group mean of $F(g\oplus J_{7-j}(a))$ for $g\in U_j$. On a stable column $c_h$ it is $c_h(J_{7-j}(a))M_j(h)$, an integer, with $M_j=\sum_{i=0}^j(-1)^iN_i$. The first factor reduces to the indicator that $h$ omits $a$, independently of $j$. Therefore
$$
 (E_4-E_3-E_6+E_5)(c_h)
 \equiv \mathbf1_{h_a=\varnothing}(N_4(h)-N_6(h))\pmod q .
$$
This vanishes for every boundary target of weight ten. It is one on $c_{P_4}$ and zero on the empty column, so it takes $u$ to one. The resulting retraction proves the splitting over $\mathbb Z_{(p)}$. On a normalized class indicator $Z_\lambda$, the individual $E_j$ is zero unless the indicated block occurs, and otherwise equals $c_\lambda/c_{\lambda\setminus J_{7-j}(a)}$, by the class equation. In particular the calculation can be applied directly to a character-value combination.

## Independent functionals modulo $q^2$

We need $K-2$ independent reductions modulo $p$ of functionals **already defined modulo $q^2$**. Use the Hall-mark polynomial notation of the [second-layer argument](rank-six-fourth-second-layer.md#small-hall-products-modulo-p). Thus $V$ has basis the scalar variables $x_i$, the functional $\epsilon$ sends each monomial to one, and $I=\ker(\epsilon|_V)$. The plane space $Z$ has basis $x_i^2,x_ix_j\ (i<j)$ and $h_H$ for each quadratic orbit. Its dimension is $m^2-m$. In the actual plane arrays the entry of $x_i^2$ is one at each of the two partitions at $i$.

* Use the primitive lattice of pure cubic removals, of rank $K-m^2-m$. Compose each removal with the [rank-four first-boundary map](rank-four-all-q.md) modulo $q^2$. On weights six and seven the residual injections have weights three and four, with values $+1,-1$; on lower weights they give zero. Thus these functionals are supported on the $t$ coordinates. A basis of the primitive lattice gives $K-m^2-m$ independent reductions. [Pure-removal construction and rank](rank-six-fourth-split-primes.md#pure-submodule-removal)
* Remove a difference of scalar lines, and use the common rank-six third-boundary coordinate with $x'=1,u'=-1$ and zero scalar and plane arrays, reduced modulo $q^2$. All source weights through three give zero after removal. At weight four the residual weight is three and gives one per removed line. Therefore the resulting $y$ arrays span $I$, of dimension $m-1$, and $x=u=0$. [Simple removal](fourth-boundary-detectors.md#removing-a-simple-submodule) · [Rank-six coordinate](rank-six-third-classification.md#closed-recovery-test)
* Multiply by a scalar column $c_a$, which sends target ten to eleven on $U_7$. On its third boundary take a $q^2$-valued plane functional with reduction $Z'=U+x_a B$, where $B\in V$, $U\in Z$ uses no $x_a$, and $\epsilon U+\epsilon B=0$. Every such plane array lifts by the [rank-seven third-boundary theorem](rank-seven-third-detectors.md#three-types-of-differences). The injection identity $c_a I_\lambda=(-q)^{k_a(\lambda)}I_\lambda+I_{\lambda\oplus a}$ gives $x=u=y=0$ and
$$
        (v,z,t)=(B,U,-x_a U)\pmod p.
$$
  The calculation uses weights five, six and seven, with the third boundary supported in weights six and seven; it is exactly the [scalar-column identity](rank-six-fourth-second-layer.md#liftable-arrays) with all weights increased by one. Taking $U=0$ gives $I$ in the $v$ coordinates with $z=0$. Every basis monomial of $Z$ omits some scalar $a$, also when $q=2$; take that monomial for $U$ and any $B$ with $\epsilon B=-1$. The joint projection onto $(v,z)$ therefore has dimension at least $m-1+(m^2-m)$.

The first family has only cubic entries, the last has independent $(v,z)$ projections, and the second has independent $y$ projections. The total is $K-m^2-m+(m-1)+(m-1)+(m^2-m)=K-2$. Independence modulo $p$ makes the joint map onto $(\mathbb Z/q^2)^{K-2}$. Every such map takes the order-$q$ generator $u$ to a multiple of $q$, so the retraction onto $u$ adds one independent row modulo $p$. The generator bound now gives exactly the asserted list below the second layer, including when $f>1$.
