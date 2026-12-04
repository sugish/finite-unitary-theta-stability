# The characteristic part for $U_6(q)\to U_9(q)$

Let $q=p^f$, $m=q+1$, and $M=q^2-1$. In the [marked integral presentation](rank-five-third-presentation.md) let $x,u,y_i,z_\mu$ be the generators, with inverse source labels. Signs below refer to the injection basis $I_\lambda$, so $\operatorname{avg}_{U_j} I_\lambda=(-1)^{|\lambda|}$ if $|\lambda|\le j$ and zero otherwise. Write $M_j(h)$ for the mean of the unsigned Weil column $c_h$ on $U_j(q)$. All reductions at the defining prime are in $\mathbb Z_{(p)}$. [Group mean identity](boundary-all-q.md#mean-detector)

**Proposition.** The third-boundary quotient at rank six maps onto
$$
(\mathbb Z/q^2)^{qm}\oplus(\mathbb Z/q)^m.
$$
One of the order-$q^2$ coordinates takes value one on every weight-three column. Together with the [upper relations](rank-six-third-upper.md) this computes the $p$-primary part for every $q$.

## Lifting the rank-two mean into rank six

We construct a rational linear functional $E$ on rank-six functions for which
$$
 E(c_h)\equiv M_2(h)\pmod{q^2}
$$
on all target columns, with $p$-integral values on their entire integer span. A rank-two source type is supported on one scalar, on two distinct scalars, or on a degree-two orbit. The construction realizes the contribution of each part of the rank-two class equation as values of a rank-six function. Set $X=-q$. Every appended block below uses the actual inverse of the indicated target label.

**One scalar $a$.** Put $k=\#\{\text{blocks at }a\}$ and $l=\#\{\text{such blocks of length at least }2\}$ in $h$. The rank-two mean from the two pure types at $a$ equals
$$
 \frac{X^{k+l}}{X(X-1)}+\frac{X^{2k}}{X(X-1)^2(X+1)} .
$$
For a rank-six function $F$, use the following linear combination of its three pure-source values at $a$:
$$
 (-X^{-1}-1+X)F((6)_a)
 +(X^{-2}+X^{-1}+1)F((5,1)_a)-X^{-2}F((4,2)_a).
$$
Here partitions list Jordan block lengths. For either expression on a column the following residues hold. In each of the first seven partitions the possible poles cancel by direct substitution. If the total local size is at least four, all three rank-six exponents are at least four. In the exact rank-two mean a single block of length at least two gives cancellation of the two linear terms. For two or more blocks of total size at least four the exponents $k+l$ and $2k$ are at least three.

| Local target partition | Residue modulo $X^2$ |
|---|---:|
| empty | $X$ |
| $(1)$ | $-1$ |
| $(1,1)$ | $-X$ |
| $(2),(3),(2,1),(1,1,1)$ | $0$ |
| total size at least four | $0$ |

**Two scalars $a,b$.** Write $A_1=(1)$, $A_3=(2,1)$, $A_5=(4,1)$. For each unordered pair of distinct scalars use
$$
 \frac{F((A_1)_a\oplus(A_5)_b)+F((A_5)_a\oplus(A_1)_b)
                -F((A_3)_a\oplus(A_3)_b)}{m^2}.
$$
Its residue is $X^{k_a+k_b}/m^2$, exactly the rank-two contribution. A two-block source at a matching nonempty target gives a multiple of $X^2$. If both targets are absent the numerator is one. If only one is present, only the term using the one-block source there can contribute. If both are present all terms vanish modulo $X^2$.

**One quadratic orbit $H$.** Use $F(J_3(H))/M$. On a column this agrees with $X^{2k_H}/M$ modulo $X^2$: both numerators are one when the target at $H$ is empty and multiples of $X^2$ otherwise. Both $m,M$ are units at $p$. At $q=2$ there are no such orbits.

Now sum these terms over the scalars, their unordered pairs and the quadratic orbits. This defines $E$. The [local computation](test/rank-six-third-mean.py) can be reproduced with the Python standard library.

~~~sh
python -B -S test/rank-six-third-mean.py
~~~

Subtract the rank-six group mean from $E$. On columns the resulting coordinate is $M_2(h)-M_6(h)\bmod q^2$. For a target of weight nine this is $N_3-N_4+N_5-N_6=0$ by complementary weights, where $N_i=\sum_{|\lambda|=i}B_{h\lambda}$. A target of weight three has value one. On injection generators, the coordinate is $1,-1,1,-1$ at weights $3,4,5,6$ respectively and zero below three. Equivalently its values on $(x,u,y_i,z_\mu)$ are $(1,-1,0,0)$. This construction uses that each orbit degree in a rank-two source divides four, the increase in source dimension here.

## Detecting each scalar modulo $q$

For a fixed scalar $a$ evaluate the following difference of actual rank-six restrictions:
$$
 D_a(F)=\operatorname{avg}_{g\in U_3(q)}F(g\oplus J_3(a))
             -\operatorname{avg}_{g\in U_5(q)}F(g\oplus J_1(a)).
$$
On a column the two terms are integral. Their residues modulo $q$ give
$$
 D_a(c_h)\equiv\mathbf1_{h_a=\varnothing}
        (M_3(h)-M_5(h))
 =\mathbf1_{h_a=\varnothing}(N_5(h)-N_4(h))\pmod q.
$$
Indeed the extra fixed-tensor exponent in either term is positive precisely when $h_a$ is nonempty. By complementarity $D_a$ vanishes on target weight nine. On weight three all these coordinates vanish. On a simple degree-four target $P$ each coordinate is $-1$; on $c_{J_4(i)}-c_P$ their values give the unit vector at $i$. One may take the latter differences for every scalar $i$ to realize the $m$ independent coordinates.

In the formal presentation $D_a(x)=0$, $D_a(u)=-1$, $D_a(y_i)=\mathbf1_{i=a}$. The values on $z_\mu$ are $-1$ at $\mu=J_2(a)$ and $\mu=a^{\oplus2}$ and zero elsewhere. To verify the last assertion, reduce the subgroup formula at $X=0$: exactly one local subgroup type of each size from zero to $|h_a|$ survives with coefficient one. Thus the sum of the two-box marks at $a$ is the indicator that the local size is at least two. On adding the signed rows for weights $4,5,6$, the coefficients with local size zero and one cancel unless $h_a$ is empty; the remaining value is exactly the formula for $D_a(c_h)$ above. [Subgroup formula at zero](high-rank-second-characteristic.md#local-averages-at-a-scalar)

## The quadratic coordinates and independence

Let $\mathcal T$ be the $qm$ weight-two types other than the scalar doubles. Fix a base $b$. For each $t\in\mathcal T\setminus\{J_2(b)\}$ use the [pure two-box transfer](rank-five-third-detectors.md#pure-removal-of-a-submodule-of-weight-two) with array $\mathbf1_t-\mathbf1_{J_2(b)}$. Compose it with the first-boundary coordinate on rank four, reducing modulo $q^2$; its full modulus is $q^2M$. A rank-nine target gives a combination of rank-seven targets in rank four, so the map descends. It kills columns of weight at most four: after removal their weights are at most two, where the rank-four first-boundary coordinate is zero. On the [weight-five witness](rank-five-third-detectors.md#independent-coordinates-and-witnesses) $Y_s$, $s\in\mathcal T\setminus\{J_2(b)\}$, these maps give the unit vectors.

First choose those witnesses for all $qm-1$ quadratic coordinates. Next use the scalar differences in weight four, invisible to the quadratic coordinates, to correct the $m$ scalar residues. Finally any weight-three column corrects the $M_2-M_6$ coordinate independently. This proves simultaneous surjectivity. The upper relations can be expressed on the $m^2$ retained generators obtained by the two sums and the scalar-double eliminations. In the basis $x,u+x,y_i$ ($i\ne b$), $z_t$ ($t\ne J_2(b)$ in $\mathcal T$), the upper relations accord orders $q^2,q,q,q^2$ respectively in the $p$-primary part. Their product matches the lower bound, giving independence in that basis. In particular, the $x$ coordinate of a normalized inverse-class indicator is $-1$ in that basis: eliminating the sums always adds the same coefficient to $x$ and $u$ before replacing $u$ by $(u+x)-x$. Thus every single character value needs $q^2$ in the defining characteristic.
