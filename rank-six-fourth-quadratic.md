# Exact quadratic and scalar summands in the defining characteristic

Let $q=p^f$, $m=q+1$, $M=q^2-1$, $D=q^2M$ and $n_2=(q-2)(q+1)/2$. In the $p$-primary torsion of $Q=L_{6,12}/L_{6,8}$ there is a direct summand
$$
    (\mathbb Z/q^2)^{\,m\max(n_2-1,0)} .
$$
It splits off simultaneously with the [cubic summand](rank-six-fourth-cubic.md#exact-summands-of-order-q) $(\mathbb Z/q)^{(q^3-q)/3-1}$. These are assertions about direct summands of the actual group. In particular the scalar and quadratic directions here have exponent exactly $q^2$ in the defining characteristic. At $q=2$ there are no quadratic orbits.

## Bounding a double difference

For distinct quadratic orbits $H,R$, write
$$
   x=z_H-z_R,\qquad t_i=t_{H\oplus i}-t_{R\oplus i}
$$
in the [fourth-boundary presentation](fourth-boundary-presentation.md), with $i$ a scalar label. We prove $D t_i=0$ integrally and $q^2x=0$ at $p$. Use the ascending transfer $T_\alpha$ which lifts a source relation by a fixed submodule $\alpha$. Its coefficient on $I_\kappa$ in $T_\alpha I_\sigma$ is $g^\kappa_{\sigma,\alpha}e_\alpha e_\sigma/e_\kappa$, with $e$ the signed centralizer order. [Transfer identity and local coefficients](rank-four-second-presentation.md#two-hall-transfers-from-rank-two)

Let $L_a$ be the exact rank-four source relation obtained by applying $q^2T_{J_2(a)}$ to
$$
      M I_\varnothing-\sum_i I_i-\sum_{\sigma\in\mathcal T} I_\sigma=0 ,
$$
where $\mathcal T$ consists of the $N=qm$ nonscalar plane types. The coefficient sum in $q^2T_{J_2(a)}I_\sigma$ is $q^2$, and its coefficient-weighted count of scalar lines at $i$ is $q^2(\beta_i(\sigma)+\mathbf1_{i=a})$. Here $\beta_i(\mu)=B_{\mu i}$. A term in $L_a$ meeting $H$ or $R$ must be $J_2(a)\oplus H$ or $J_2(a)\oplus R$, with coefficient $-q^2$ because the two supports are disjoint.

Apply $T_H-T_R$ to $L_a$. The result is an actual zero function on rank six, with integral injection coefficients. Indeed a disjoint extension has coefficient one. In the only overlapping case a simple quadratic is extended by itself, with coefficients $(q^2-1)/q^2$ for the length-two block and $1/q^2$ for the split pair. The factor $q^2$ in the preceding paragraph clears both denominators.

Under $T_H$ the weighted mean count of quadratic simples at $H$ increases by one: in the overlapping case the new counts are $1$ and $1+q^2$, whose weighted mean is $2$. Scalar line counts are unchanged. Counts of mixed marks $H\oplus i$ are products of the counts at their two orbits. Thus the marked image under $T_H-T_R$ of a residual injection of weight two is $x$; in weight three it is $\sum_i\beta_i(\mu)t_i$; in weight four it is $-x-\sum_i\beta_i(\mu)t_i$. Marks avoiding both quadratic orbits cancel, and weights at most three have no other marks involving a quadratic orbit.

Also take the rank-two kernel $\alpha=a\oplus b$ at distinct scalars. At either orbit the inputs have at most one block, of length one or two. The two scalar-extension coefficients at a shared orbit are $(X-1)/X$ and $1/X$ with $X=-q$; their mean line count at that orbit is two. Products at the two orbits have denominator dividing $q^2$; the coefficient sum after clearing is $q^2$ and its line-count mean is again $q^2(\beta_i(\sigma)+\beta_i(\alpha))$. The two terms meeting a quadratic kernel in the next transfer still have coefficient $-q^2$.

Set $U=\sum_i t_i$ and $V_\alpha=\sum_i\beta_i(\alpha)t_i$. For either kind of scalar kernel the relation in the marked module is
$$
 q^2\big((M+N)x+qU+M V_\alpha\big)=0 .
$$
Indeed $M I_\varnothing$ contributes $q^2Mx$, the scalar terms contribute $-q^2(U+mV_\alpha)$, and the plane terms contribute $q^2(Nx+mU+NV_\alpha)$. Each scalar has total line count $m$ over $\mathcal T$. Subtract the relation for $J_2(a)$ from that for $a\oplus b$ to obtain $D t_b=0$. All $t_i$ are consequently killed by $q^2$ at $p$, and $M+N=2q^2+q-1$ is a $p$-unit. The relation then also gives $q^2x=0$ at $p$. In terms of normalized indicators, $x$ is the negative of the difference on the two rank-six classes $J_3(H),J_3(R)$.

## Retraction on the defining part

For each pair of quadratic labels $H,R$ apply the [descending removal difference](fourth-boundary-detectors.md#removing-a-simple-submodule) into $L_{4,8}/L_{4,6}$. Then apply the rank-four coordinate $E_{a,b}$ taking the difference of the two scalar components modulo $D$. [Rank-four coordinates](rank-four-second.md#recovery-test-and-least-multiplier)

On the triple mark $t_{K\oplus i}$ this composition has value $(\mathbf1_{H=K}-\mathbf1_{R=K})(\mathbf1_{a=i}-\mathbf1_{b=i})$. It vanishes on all other marked generators. To check the signs, the rank-four scalar coordinate is zero on injections through weight two, is $\beta_a-\beta_b$ at weight three, and is its negative at weight four. Removing a quadratic simple leaves all scalar counts unchanged. On residual rank-six injections the two nonzero rows are therefore the weight-five mixed mark and its negative in weight six.

Fix a base quadratic $R$ and a base scalar $b$. The matrix of the resulting maps on the differences $t_a-t_b$, for $H\ne R$ and $a\ne b$, is the Kronecker product of the two matrices $I+\mathbf1\mathbf1^{\mathsf T}$ of sizes $n_2-1$ and $m-1$. Their determinants are $n_2$ and $m$. Both are units at $p$ when $n_2>0$: for odd $p$, $n_2\equiv-1\pmod p$; for $q=2^f\ge4$, $n_2=(2^{f-1}-1)(q+1)$ is odd.

For each $H\ne R$ also compose the descending removal with the common coordinate of the rank-four second boundary, sending its weight-two generator to one. On $z_K$ the resulting map has value $\mathbf1_{H=K}-\mathbf1_{R=K}$. This follows from its first nonzero injection row, in weight four; the rank-four image has weight two. In this row the scalar and plane marks are independent, since their rank-four Gram matrix has no dimension cutoff. The preceding scalar-difference maps are zero on these $z_K$. Thus appending the $n_2-1$ witnesses $z_K-z_R$ gives a block triangular evaluation matrix with an additional diagonal block $I+\mathbf1\mathbf1^{\mathsf T}$ of size $n_2-1$. Its reduction is invertible modulo $q^2$. Together with the upper bounds this gives the asserted retraction, and proves the exact defining-characteristic multiplier $q^2$ for the difference on $J_3(H),J_3(R)$. Quadratic removal has zero coefficient on the pure cubic marks: in weight five its remaining rank-three row involves scalar marks only after a quadratic submodule is chosen. The individual cubic detectors vanish on all these witnesses. This proves the simultaneous splitting.

## Least multiplier for a quadratic class difference

For any two distinct simple quadratic orbits $H,R$, the least uniform multiplier for the difference of character values on $J_3(H),J_3(R)$ is exactly $q^2(q^2-1)$. Indeed these are cyclic types. Their prime-to-$p$ expression in the [two-alphabet decomposition](rank-six-fourth-coprime.md#least-multiplier-of-a-combination) is $h_{H,3}-h_{R,3}$. Choose both base alphabets at scalar labels. Setting all invariant variables to zero identifies these two terms. Every remaining monomial involves a variable from $H$ or $R$, of weight at least two. Only weight two can contribute: weights from either quadratic alphabet are even, and weight four or higher gives a trivial core. The rank-four core has exponent $M$, which bounds the prime-to-$p$ order above.

When $n_2\ge3$, choose a third orbit $S$. The common rank-four coordinate after removal at $H$ minus removal at $S$ takes value one on $z_H-z_R$ modulo $D$, by the weight-four row above. For $n_2=2$ the field is $q=3$. The source-lattice calculation below gives defining part nine and coprime part eight. These cases, together with the defining upper bound, prove the formula. At $q=2$ there is no quadratic orbit.

~~~sh
python -B -S test/rank-six-fourth-quadratic.py 3 4
python -B -S test/rank-six-fourth-primary.py 3 3 --power 5 --term 1 2.0:3 --term -1 2.1:3
~~~

The first command rebuilds both transfers, checks that the two relations vanish on every source type, and checks their full marked rows. The second gives the least multiplier 72. [Transfer check](test/rank-six-fourth-quadratic.py) · [Local Smith calculation and recovery](test/rank-six-fourth-primary.py)
