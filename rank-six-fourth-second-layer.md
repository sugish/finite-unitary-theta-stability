# The first two defining-characteristic layers in rank six

Let $q=p^f$, $m=q+1$, $n_2=(q-2)m/2$, $n_3=(q^3-q)/3$ and $k_3=q^3+2q^2+3q+2$. For every prime power $q$, the $p$-primary torsion of $Q=L_{6,12}/L_{6,8}$ has **exactly $n_3+1$ factors of order $q$**, and **all its other $k_3-n_3-1$ factors have order divisible by $q^2$**. This determines the entire range below $p^{2f}$, including fields with $f>1$.

The [generator theorem](rank-six-fourth-generator-count.md) gives $k_3$ factors and the [cubic and regular witnesses](rank-six-fourth-cubic.md#one-additional-summand-from-regular-types) split off $n_3+1$ copies of $\mathbb Z/q$. It remains to construct a surjection to $(\mathbb Z/q^2)^{k_3-n_3-1}$. We count independent reductions modulo $p$ of functionals already defined modulo $q^2$. Independence on the marked generators gives simultaneous surjectivity over $\mathbb Z/q^2$. Every functional below vanishes on the generator $u$ of the free summand, so their restrictions to the torsion have the same image.

## Small Hall products modulo $p$

Work over $k=\mathbf F_p$. Use the ordinary Hall product on arrays of marks, whose coefficient at $\lambda$ in $[\sigma][\tau]$ is $g^\lambda_{\sigma,\tau}$ at the signed orbit parameters. Write $x_i$ for the simple mark at scalar $i$ and $h_H$ for a quadratic simple mark. Let
$$
 V=\langle x_i\rangle,\quad
 Z=\operatorname{Sym}^2V\oplus\langle h_H\rangle,\quad
 T=\operatorname{Sym}^3V\oplus\langle x_i h_H\rangle .
$$
These spaces embed in the line, plane and triple arrays respectively. For example $x_i^2$ has coefficient one on both $J_2(i)$ and $i^{\oplus2}$, $x_i^3$ has coefficient one on all three local partitions, and $x_i^2x_j$ for distinct labels has coefficient one on both $J_2(i)\oplus j$ and $i^{\oplus2}\oplus j$. Indeed at parameter zero there is precisely one submodule type of each local size with nonzero count, with count one. All flags of successive simple dimensions therefore have total one there, while products at disjoint labels simply concatenate types. Different displayed monomials have disjoint sets of types. [Local subgroup polynomial at zero](rank-six-fourth-cubic.md#lifting-a-small-mean-to-rank-six)

Write $\epsilon$ for evaluation of all these polynomial variables at one, $I=\ker(\epsilon:V\to k)$ and $Z_0=\ker(\epsilon:Z\to k)$. Fix a base scalar $b$ and abbreviate $x_b$ by $b$ in polynomial products. In the [six-family presentation](fourth-boundary-presentation.md#the-six-families-of-coordinates) denote the values on $(v_i,z_\mu,t_\nu)$ of a functional by $(v,z,t)$. A polynomial represents the coefficients on the **marks**. Its value on an injection of a given weight uses the counts $B_{\lambda\tau}$ and the signs prescribed by that table.

## Liftable arrays

The following three families have zero on $x,u,y_i$ and lift to genuine functionals with values in $\mathbb Z/q^2$.

1. **Remove a difference of scalar lines.** For every $\delta\in I$, $Y\in V$, $Z'\in Z$ with $\epsilon Y=-\epsilon Z'$, we obtain
   $$
           (v,z,t)=(\delta\,\epsilon Z',\ \delta Y,\ \delta Z').
   $$
   On the third boundary of rank five, reductions of the order-$q^2$ functionals have $x'=0$, $u'=\epsilon Z'$, with scalar and plane arrays $Y,Z'$. In fact the rank-five elimination sends $z_{i^{\oplus2}}$ to $z_{J_2(i)}$ modulo $p$, the sum over nonscalar planes to $u'$, and the sum over scalar marks to $-u'$. All retained generators apart from $x'$ have order $q^2$ in the defining part, so every indicated array lifts. Apply the [simple-removal map](fourth-boundary-detectors.md#removing-a-simple-submodule), linearly extended from $i-b$ to $\delta$. Choosing the removed line first in a flag gives the three displayed Hall products on weights four and five, and the negatives of the appropriate products on the complementary weights. [Rank-five elimination and recovery](rank-five-third-classification.md#closed-recovery-test)
2. **Remove a plane and apply the common rank-four coordinate.** We obtain $(0,U,-bU)$ for each $U\in Z_0$. Indeed an integral pure-removal array is specified by its entries on the plane types other than $i^{\oplus2}$, of sum zero. Its entry on $i^{\oplus2}$ reduces to its entry on $J_2(i)$, so the reductions are precisely $Z_0$. The common coordinate on the second boundary in rank four has modulus divisible by $q^2$. [Integral plane arrays](rank-five-third-detectors.md#pure-removal-of-a-submodule-of-weight-two) · [Six-family values](rank-six-fourth-split-primes.md#pure-submodule-removal)
3. **Multiply by a scalar column.** For each scalar $a$ choose $Z'=U+x_a B\in Z_0$, with $B\in V$ and $U$ free of $x_a$. We obtain $(B,U,-x_a U)$. Multiplication by $c_a$ takes the boundary weight eight to nine, so we can apply the rank-six third-boundary functionals. In that quotient the reduced $x'$ can be zero and the plane array any $Z'\in Z_0$, with $u'$ and the scalar array zero. This follows from the retained generators and the sum and scalar-double substitutions in the [rank-six classification](rank-six-third-classification.md#why-the-factors-have-these-orders).

   To verify the formula on actual injections, set $\zeta(\lambda)=\sum_\mu Z'_\mu B_{\lambda\mu}$ in $k$. The rank-six third-boundary functional just chosen takes the values zero through weight four, $\zeta$ in weight five, and $-\zeta$ in weight six. If $\lambda$ has $k_a$ blocks at $a$, then
   $$
            c_a I_\lambda=(-q)^{k_a} I_\lambda+I_{\lambda\oplus a}.
   $$
   For positive Hall parameters a pair of injections of $\lambda$ and the simple $a$ has either disjoint images or the line inside the first image; specializing this count gives the identity. In $k$, $(-q)^{k_a}=1-B_{\lambda a}$. Appending $a$ leaves the marks in $U$ unchanged. The marks in $x_a B$ then evaluate to the line array $B$ on $\lambda$: for $x_a^2$ this says that a local size of at least two after adding a line is equivalent to original size at least one. Hence the new weight-four row is $B(\lambda)+U(\lambda)$. Its weight-five row is $-B(\lambda)-(x_aU)(\lambda)$, and its top row is $-U(\lambda)+(x_aU)(\lambda)$. The lower rows are zero. These are exactly the marked rows claimed.

There are also $m$ functionals with $(x,y)=(1,-x_a)$, zero on $u$, and $t=0$. Multiply by $c_a$ and instead take the common rank-six third-boundary functional with $(x',u')=(1,-1)$ and zero line and plane arrays. Its signed injection values are $1,-1,1,-1$ in weights three through six. The same product identity gives $v=x_a$, $z=t=0$ and the indicated $x,y$. The common functional has modulus divisible by $q^2$. These $m$ rows are independent of the first three families by their $x,y$ entries.

## Dimension of the span

In $V\oplus Z\oplus T$ quotient first by families 1 and 2. Family 2 allows $z$ to be replaced by $(\epsilon z)b^2$, adding $b(z-(\epsilon z)b^2)$ to $t$. In these reduced coordinates family 1 imposes exactly $IZ_0=0$ in the last slot and $I=0$ in the first. To check this, take first $Y=0,\ Z'\in Z_0$, then $Y\in I,\ Z'=0$ (whose remaining last slot lies in $IZ_0$), then $Z'=b^2,\ Y=-b$. The last choice kills $(\delta,0,0)$ after the reduction of $z$. These choices span the whole parameter space. Thus the quotient consists of $\epsilon v,\epsilon z$ and $T/IZ_0$.

To describe its last slot, use $x_i-b$ for $i\ne b$ as a basis of $I$. The subspace $Z_0$ is spanned by $\operatorname{Sym}^2I$, $bI$ and $h_H-b^2$. It follows that $T/IZ_0$ has basis $b^3$, the $(x_i-b)b^2$, and the $b(h_H-b^2)$. The quotient by the first two families has dimension $2+m+n_2$. In this quotient family 3 gives $\epsilon(U)(-1,1,-x_ab^2)$. For each $a$ we may choose $U=x_c^2$ for a scalar $c\ne a$ and $\epsilon B=-1$. These $m$ rows are independent. The three families therefore span dimension $m+\dim Z+\dim T-(2+n_2)=m^2+\dim T-n_2-2$.

Finally include the $\binom q2$ [scalar triangle maps](rank-six-fourth-characteristic-third-power.md), reduced from $\mathbb Z/q^3$ to $\mathbb Z/q^2$. For $s<t$ away from $b$ use the witness $t_{s^{\oplus2}\oplus t}-t_{J_2(s)\oplus t}$. Every preceding triple array has equal coefficients on these two marks. The triangle maps evaluate on the first marks in a diagonal matrix with unit diagonal modulo $p$, and on the second marks in zero: all entries of the underlying three-power table at a mixed Jordan pair are zero at $q=0$, including the small-prime cases. [Signed mark tables](test/rank-six-fourth-q3.json)

Together with the $m$ common functionals just proved independent, the dimension is
$$
       m^2+\binom{m+2}{3}+mn_2-n_2-2+m+\binom q2
               =k_3-n_3-1 .
$$
This many independent reductions modulo $p$ give a full-rank minor with unit determinant in $\mathbb Z/q^2$. The resulting joint map is onto, as required.

The [labelled-mark check](test/rank-six-fourth-second-layer.py) builds the rows from the scalar-line quotient counts at $X=-q$ and the tabulated three-power functionals, then performs elimination over $\mathbf F_p$. The command `python -B -S test/rank-six-fourth-second-layer.py 2 3 4 5 7 8` gives ranks $21,47,89,151,351,497$ respectively. The dimension argument above covers every prime power.
