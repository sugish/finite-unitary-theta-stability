# Relations in the third boundary at source rank six

Write $Q_r=S_r/L_{r,2r-3}$, $q=p^f$, $m=q+1$, $M=q^2-1$, and $B=q^4-1$. The primary component at a prime $\ell$ is $Q_{r,\ell}$. Use the generators $x,u,y_a,z_\mu$ in the [marked Hall presentation](rank-five-third-presentation.md), with $\mathcal T$ the weight-two types other than the scalar doubles $D_a=a\oplus a$. Write $J_a=J_2(a)$ and $ab=a\oplus b$ for distinct scalar labels.

**Proposition.** There is a surjection
$$
(\mathbb Z/q)^m\ \oplus\ (\mathbb Z/q^2)^{m^2-m}\ \longrightarrow Q_{6,p}.
$$
For every $r\ge6$ and $\ell\mid M$, the component $Q_{r,\ell}$ is the $\ell$-primary part of $(\mathbb Z/M)^{m^2-1}\oplus\mathbb Z/B$. In rank seven the common weight-four generator $x$ vanishes in $Q_{7,p}$.

## Transfer from the residual rank two

Recall the elementary relations
$$
\sum_a y_a=-m(u+x),\qquad \sum_{\mu\in\mathcal T}z_\mu=m(u+x),\qquad
z_{D_a}=m z_{J_a}+q\sum_{b\ne a}z_{ab}+qm y_a .
$$
Eliminating all doubles, one $y_a$, and one $z_{J_a}$ leaves $m^2$ generators, including $x,u$. [Integral eliminations](rank-five-third-presentation.md#minimum-generator-count)

For a kernel $\alpha$ of weight $r-2$, transfer the rank-two identity
$M I_\varnothing-\sum_a I_a=\sum_{\sigma\in\mathcal T}I_\sigma$. If $q^k$ clears the denominators of this transfer on these inputs, then
$$
q^k M\left(\sum_a B_{\alpha a}y_a+
                     \sum_{|\mu|=2}B_{\alpha\mu}z_\mu\right)=0 . \tag{1}
$$
The proof of [equation (4) in rank five](rank-five-third-presentation.md#rank-five-defining-upper) uses only the three presentation rows of weights $r-2,r-1,r$. Both those rows and the double and sum relations are unchanged here. The flag calculation includes overlaps with a marked orbit. The weighted dimension $\sum_O |O|\dim\operatorname{Hom}(\sigma_O,\alpha_O)$ bounds the power needed to clear denominators by the extension-count identity there.

For every $r\ge6$ use these kernels in order.

| Kernel of weight $r-2$ | $k$ | Expression multiplied by $q^kM$ in (1) |
|---|---:|---|
| $P_{r-3}\oplus a$, with $P_{r-3}$ simple of degree $r-3\ge3$ | 1 | $y_a$ |
| $J_{r-2}(a)$ | 2 | $y_a+z_{J_a}$ |
| $J_{r-3}(a)\oplus b$, $a\ne b$ | 2 | $y_a+y_b+z_{J_a}+z_{ab}$ |
| $H\oplus J_{r-4}(a)$, $H$ simple of degree two | 2 | $y_a+z_{J_a}+z_H$ |

A cyclic block in an input contributes the smaller of the two lengths at its orbit; a mixed input meeting both scalar orbits contributes one at each. A shared degree-two simple contributes two. The simple scalar in the first row meets any rank-two input in dimension at most one because the scalar double is excluded. On a single long block the signed counts of a simple submodule and a cyclic plane are one. These observations prove the entries. At $q=2$ there are no degree-two simple types and the last row is empty. Thus $qM y_a=0$ and $q^2 M z_\mu=0$ for every $\mu$, including doubles. At $p$, the first sum now gives $q(u+x)=0$.

## The regular target and its degree-three variation

Let $K$ have one block of length $r$ at every orbit of degree at most $r$. Its column is the constant $(-q)^r$ on the source and hence is zero in $Q_r$. Up to weight $r$ it counts once every submodule type with at most one block per orbit. Their count has series
$$
G(t)=\sum R_jt^j=\frac{1+t}{1-qt},\qquad R_0=1,\quad R_j=mq^{j-1}\quad(j\ge1).
$$
This is the orbit product $\prod_O(1-t^{|O|})^{-1}$ by the fixed-point count for $v\mapsto v^{-q}$. The series marked by a particular scalar or a particular type in $\mathcal T$ is $tG$ or $t^2G$ respectively, by removing the specified boxes. Scalar doubles do not occur. For any series $F=\sum F_jt^j$ with those shifts the presentation and sum relations give
$$
A_r(F)=\big(F_{r-3}-F_r+m(F_{r-1}-F_{r-2})\big)x+
                     q(F_{r-1}-F_{r-2})u .
$$
Substituting $G$ gives
$$
q^{r-4}M(x-q^2u)=0 . \tag{2}
$$
Locally at $p$, substitute $q(u+x)=0$ to obtain $q^{r-4}(1+q^2)x=0$. In rank six, $q^2x=q^2u=0$. Use $u+x$ in place of $u$ and retain the $m-1$ simple marks after elimination. These $m$ generators are killed by $q$, while $x$ and the remaining two-marks are killed by $q^2$. This proves the claimed defining-characteristic upper bound. In rank seven we get the provisional bound $q^3 Q_{7,p}=0$.

For $r\ge6$ append one simple on an orbit $P$ of degree $d=r-3$ to $K$. Its column has class $(-q)^rx$. In $v=t^d$ the first two local subgroup totals of the new partition $(r,1)$ are $1,1+X$, where $X=(-q)^d$. Only at $r=6$ does a local plane fit in the source; there are $X$ cyclic planes and one semisimple plane. Thus $(1-v)^{-1}$ becomes $(1+Xv)/(1-v)$ to the required order. Every mark is disjoint from this orbit. The series becomes $(1+Xt^d)G$ with the same marking rules. Now $A_r(G)=0$ and $A_r(t^dG)=-qx+qM u$ by $r-d=3$. Comparing $X(-qx+qM u)$ with $(-q)^rx$ gives
$$
q^{r-2}M(x+u)=0 . \tag{3}
$$
At every $\ell\mid M$, (1) kills all marks after multiplication by $M$. Equations (2) and (3) give $M(x+u)=0$ and $Bx=Bu=0$. Thus $m^2-1$ generators are killed by $M$ and $x$ by $B$. The [simultaneous lower coordinates](rank-five-third-detectors.md#independent-coordinates-and-witnesses) have $m^2$ cyclic factors of orders divisible by $M$, including the four-space mean of modulus $B$. Their $\ell$-orders match the upper bound, also at $\ell=2$. The [theorem away from $qM$](rank-five-third-presentation.md#all-ranks-primes-away-from-qm) then identifies the entire prime-to-$q$ part with $(\mathbb Z/M)^{m^2-1}\oplus\mathbb Z/B$. In these coordinates $x$ generates the order-$B$ factor.

## Why the common generator disappears in rank seven

Omit a simple orbit $P$ of degree three. No rank-seven source can be supported entirely on $P$. Take a target $H$ with 24 blocks of length seven at every orbit of degree at most seven except $P$. Its column takes the values $(-q)^{24j}$, where $j=1,4,7$ is the total dimension away from $P$. Every rank-seven centralizer has $p$-part dividing that of $|U_7(q)|$, namely $q^{21}$. The stable lattice contains the centralizer-weighted indicator at each class. Dividing source values by their centralizers shows that $c_H$ lies in $q^3(S_7\otimes\mathbb Z_{(p)})$. Hence $[c_H]=0$ in $Q_{7,p}$ by the provisional exponent bound.

Compute the same class by its Hall expansion modulo $q^3$. At an included orbit of degree $d$ and parameter $X=(-q)^d$, a submodule partition $\lambda$ with a part of length at least two contributes zero modulo $q^3$. Indeed the [subgroup formula](rank-five-third-local-mark.md#a-local-laurent-identity) includes a factor $X^{\lambda'_2(24-\lambda'_1)}$ and $\lambda'_1\le7$. For $k$ simple summands the Gaussian coefficient reduces to $\prod_{i=1}^k(1-X^i)^{-1}$, since every numerator factor $1-X^{24-i+1}$ equals one modulo $q^3$. Work through dimension seven, over $\mathbb Z_{(p)}/q^3$. The total series is
$$
 F(t)=\prod_{O\ne P}\prod_{j\ge0}(1-(-q)^{j|O|}t^{|O|})^{-1}
          =(1+t)(1-t^3)\pmod {q^3}.
$$
The local product $\prod_{j\ge0}(1-X^j v)^{-1}$ has coefficients $\prod_{i=1}^k(1-X^i)^{-1}$, as seen by comparing the series at $v$ and $Xv$. With all orbits included the product telescopes: for each $j$ the orbit-count identity for $G$ gives $(1+(-q)^j t)/(1+(-q)^{j+1}t)$. Removing $P$ multiplies this by $1-t^3$ at the stated precision.

The series marked by each scalar is $tF/m$. Those marked by a weight-two type are $t^2F w_\mu$, where
$$
w_{J_a}=0,\qquad w_{D_a}=-1/(mM),\qquad w_{ab}=1/m^2,\qquad
w_{H_2}=-1/M
$$
for any degree-two simple $H_2$. Every denominator is a $p$-unit. Multiplying the local semisimple coefficient for $k$ boxes by the Gaussian count of subspaces of dimension $i$ gives $\big(\prod_{j=1}^i(1-X^j)\prod_{j=1}^{k-i}(1-X^j)\big)^{-1}$. This proves the shifts for simple and semisimple marks; a mixed mark uses two independent simple shifts. The scalar-double and sum relations give
$$
\sum_\mu w_\mu z_\mu
=-\big(\sum_{\mu\in\mathcal T}z_\mu+q\sum_a y_a\big)/M=u+x.
$$
Among $F_4,F_5,F_6,F_7$ only $F_4=-1$ is nonzero. Thus the unmarked contribution in the four presentation rows is $-x$, the simple marks contribute $(F_4-F_6)\sum y_a/m$, and the two-marks contribute $(F_4-F_5)\sum w_\mu z_\mu$. This gives $[c_H]=-x-\sum y_a/m-\sum w_\mu z_\mu=-x$. Therefore $x=0$ in $Q_{7,p}$ for every $q$. A simple degree-seven class has no scalar or two-dimensional submodules, so its normalized indicator represents $x$ up to sign. Its exact recovery multiplier is $B$ by the four-space mean.
