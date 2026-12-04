# Simultaneous lower bounds at the fourth boundary in rank six

Let $Q=S_6/L_{6,8}$, $m=q+1$, $M=q^2-1$, $B=q^4-1$ and $D=q^2M$. Write $k_3=q^3+2q^2+3q+2$ for the number of conjugacy types of $U_3(q)$. Every prime power $q$ admits a simultaneous surjection
$$
 Q\longrightarrow\mathbb Z\oplus
 (\mathbb Z/(DB))^{q}\oplus\mathbb Z/(q^2B)\oplus
 (\mathbb Z/D)^{m^2-m-1}\oplus
 (\mathbb Z/(qM))^{k_3-m^2-1}.
 \tag{1}
$$
In particular the torsion group has at least $k_3-2$ cyclic factors divisible by the full $M$, and at least $q$ divisible by $DB$. The statement includes the entire powers of two in these moduli when $q$ is odd. The orders below refer to the image in (1). The full group is given by the [determinantal formula](fourth-boundary.md#invariant-factors-for-every-prime-power).

## The long coordinates on class values

Fix a scalar label $b$. For $i\ne b$ remove a scalar simple of type $i$ minus one of type $b$ using the integral map $H_{i,b}:Q\to S_5/L_{5,7}$. It sends $c_h$ to the signed sum of $c_{h/U}$, with weight $+1$ on lines of type $i$ and $-1$ on lines of type $b$. The same rule holds for signed injections $I_h$. [Simple removal](fourth-boundary-detectors.md#removing-a-simple-submodule)

The rank-five quotient has a map to $\mathbb Z/(DB)$ taking $u=[c_P]$ to one for a simple cubic type $P$. Use the reduced $u$ coefficient modulo $q^2$ and the long group-mean coordinate modulo $MB$, combined by the Chinese remainder theorem. It also has a map to $\mathbb Z/(qM)$ given by the reduced $x$ coefficient. The latter takes $x$ to one and $u$ to zero. Both facts follow from the [rank-five classification and its explicit changes of generators](rank-five-third-classification.md#closed-recovery-test).

Here are formulas on normalized rank-five indicators for both projections. Fix the same $b$ in the rank-five reduction, let $J_b$ be the length-two Jordan block and $D_b=b\oplus b$. For a rank-five type $\rho$ put
$$
 U(\rho)=m\big(B_{\rho J_b}-B_{\rho b}-M B_{\rho D_b}\big),\qquad
 T(\rho)=q^2+(q^2+1)(N_2(\rho)-N_1(\rho))
               -B(B_{\rho J_b}+mB_{\rho D_b}).
$$
The first integer is the reduced $u$ coefficient: the coefficients at $y_b,z_{J_b}$ after eliminating the scalar doubles are $B_{\rho b}+qmB_{\rho D_b}$ and $B_{\rho J_b}+mB_{\rho D_b}$. Eliminating those two generators gives $U$ at $u$ and $1+U$ at $x$. The long coordinate is $(U\bmod q^2,T\bmod MB)$ and the short one is $1+U\bmod qM$.

For a combination of normalized indicators at rank six with coefficients $n_\lambda$, apply the integer linear form
$$
 S_i(F)=\sum_{\lambda,\rho}n_\lambda
             (g^\lambda_{\rho i}-g^\lambda_{\rho b})F(\rho).
$$
The line counts refer to the specified quotient type $\rho$. If the local partition at scalar $i$ has $a_j$ blocks of length $j$, shortening one such block gives coefficient $X^{\sum_{t>j}a_t}(1+X+\cdots+X^{a_j-1})$ with $X=-q$. This counts socle lines of height exactly $j-1$. Changing a normalized indicator from even rank six to odd rank five adds a common minus sign. Therefore the **exact multiplier in the $q$ long and $q$ short scalar projections** is
$$
 \operatorname{lcm}_{i\ne b}\left(
 \frac{q^2}{\gcd(q^2,S_i(U))},
 \frac{MB}{\gcd(MB,S_i(T))},
 \frac{qM}{\gcd(qM,S_i(1+U))}
 \right).
 \tag{2}
$$
This computation uses only the occupied orbits of each source class and the fixed base label. At the remaining common cyclic projection, multiply a source function by $c_b$ and apply the rank-six third-boundary map $M_2-M_6$ modulo $q^2B$. The product with $c_b$ raises a boundary target from eight to nine. On a normalized top indicator the common map before multiplication has value $-1$, by its top injection row, so the value after multiplication is $-(-q)^{a_b}$, where $a_b$ counts all blocks at $b$. [The common coordinate in rank six](rank-six-third-detectors.md#lifting-the-rank-two-mean-into-rank-six) · [Prime-to-characteristic group-mean formula](rank-five-third-detectors.md#independent-coordinates-and-witnesses)

## Pure submodule removal

For $j=2,3$ let $A_j$ be the integral lattice of arrays $v=(v_\tau)_{|\tau|=j}$ satisfying
$$
 \sum_{|\tau|=j}\frac{v_\tau B_{\tau\sigma}}{c_\tau}=0
                   \qquad (|\sigma|<j).
$$
Here $c_\tau$ is the positive centralizer order. These are rational linear equations, so $A_j$ is a primitive sublattice of the full integral coordinate lattice. The weighted extension average $R_v=\sum_\tau v_\tau D_\tau/e_\tau$, with $e_\tau=(-1)^j c_\tau$, removes precisely a submodule of dimension $j$. Indeed its value on $I_\lambda$ is $\sum_{|\tau|=j,\rho} v_\tau g^\lambda_{\rho\tau} I_\rho$ because the displayed equations cancel the terms of each smaller intersection type. Counting a flag from its bottom submodule gives the identical formula on $c_h$ with columns in place of injections. Thus $R_v$ is integral on the stable lattice and the boundary maps to target weight $8-j$ and source rank $6-j$. [Extension identity](rank-five-third-detectors.md#pure-removal-of-a-submodule-of-weight-two)

The rational rank of the displayed equations is the dimension of the span of $J_\sigma=c_\sigma B_{\cdot\sigma}$ on rank $j$ for $|\sigma|<j$. At rank two the Gram matrix on weights at most one is $C\operatorname{diag}(c_\sigma)C^{\mathsf T}$ for the unitriangular subgroup matrix $C$. At rank three on weights at most two, the same formula omits only the zero-intersection term when both types have weight two. Factoring $C,C^{\mathsf T}$ therefore replaces the weight-two diagonal block by $\operatorname{diag}(c_\mu)-\mathbf1\mathbf1^{\mathsf T}$. Its kernel has dimension one by $\sum_{|\mu|=2}1/c_\mu=1$. Thus
$$
 \operatorname{rank}A_2=m^2-m-1,\qquad
 \operatorname{rank}A_3=k_3-m^2-m.
$$
These Gram matrices are positive semidefinite over the rationals since they are the actual group-mean pairings of real functions. [Intersection formula](high-rank-third-marks.md#the-weighted-group-mean)

For each vector in a basis of $A_3$, compose $R_v$ with the rank-three first-boundary coordinate modulo $qM$. On the six families of the fourth-boundary presentation this has value $v_\nu$ on $t_\nu$ and zero elsewhere. Indeed the signed injections of weights two and three in rank three have values $+1,-1$. For each vector in a basis of $A_2$, compose with the rank-four second-boundary common coordinate $F_b$ modulo $D$. On a signed rank-four injection $I_\rho$, the values of $F_b$ at weights two, three and four are respectively $1,-mB_{\rho b},-1+mB_{\rho b}$, and the smaller weights give zero. After removing a plane $\mu$, a scalar line in the quotient has a weight-three preimage $\nu$ carrying a flag counted by $g^\nu_{b,\mu}$. Thus this composition gives $z_\mu=v_\mu$ and $t_\nu=-m\sum_\mu v_\mu g^\nu_{b,\mu}$ in the marked table, with zero values on $x,u,y_i,v_i$. These assignments agree on every signed injection. [Rank three](rank-three-all-q.md) · [Rank-four coordinate](rank-four-second-detectors.md#the-defining-characteristic-and-the-base-coordinate) · [Integral construction of the rows](fourth-boundary-presentation.md#boundary-relations-and-the-middle-weights)

To evaluate these extra projections on normalized class indicators one can apply the stated $R_v$ formula directly. The normalized indicators in rank three give $+1$ at the first boundary, and those in rank four give $-(-q)^{a_b}$ under $F_b$. Replacing a signed top injection by a normalized one contributes $(-1)^r$ in rank $r$.

## Why all projections are independent

The inclusion of each $A_j$ in the integral coordinate lattice splits because it is primitive. The transposed matrix of any basis is therefore a surjection over the integers, hence over every modulus. The [marked presentation](fourth-boundary-presentation.md#the-six-families-of-coordinates) realizes every integral vector on the six coordinate families. First use the $t_\nu$ to prescribe all the $A_3$ residues; then use the $z_\mu$ to prescribe the $A_2$ residues.

For each $i\ne b$ use the column $c_{J_3(i)}$. Its scalar-removal images are $x$ at $i$ and zero elsewhere, so it adjusts the short scalar coordinate by one. The long scalar coordinate can now be prescribed by $c_{P\oplus i}$, which maps to $u$ at $i$ and zero elsewhere. Both families vanish in the preceding pure-removal projections: at weight three their residual targets have weight at most one, and $P\oplus i$ has no submodule of weight two and only $P$ in weight three, with residual target of weight one. The column $c_P$ adjusts the primitive free coordinate by $-1$ and has zero image in all these finite projections. Finally any weight-two column corrects the common $q^2B$ residue by one while all preceding projections and the free coordinate vanish on it. Indeed multiplication by $c_b$ gives a weight-three column, the common unit at the third boundary. This proves (1).

**One further local direction.** For every prime $\ell\mid D$ with $\ell\nmid m$, the $\ell$-primary part of the torsion surjects simultaneously onto the $\ell$-part of the finite group in (1) and one further cyclic group of order $\ell^{v_\ell(D)}$. In particular at every odd $\ell\mid q-1$ this gives at least $k_3-1$ invariant factors divisible by the $\ell$-part of $M$. To see this, restrict the source by appending the scalar $b^{-1}$. The map on columns is $c_h\mapsto(-q)^{a_b(h)}c_h$ in rank five, so it preserves the target weight eight. In the rank-five second boundary choose the scalar coordinate that takes $z_b$ to one, using another scalar as the omitted generator, and that kills the common generator $x$. The witness $Y=\sum_a c_{P\oplus a}$ has zero scalar-removal differences and zero pure-removal projections. Its restriction is $\sum_a z_a+(-q-1)z_b=-m z_b$, since $[c_{P\oplus a}]=z_a$ there. Adjust its free and common projections by $c_P$ and a weight-two column as above. Their restrictions map to zero under this scalar coordinate, so the adjusted witness still gives $-m$, a unit at $\ell$. This also shows integrally that the scalar coordinate of the kernel of (1) contains $m(\mathbb Z/D)$. [Rank-five second-boundary generators](rank-five-second-presentation.md#images-of-the-top-weights)

## Numerical check of the scalar projections

Run `python -B -S test/rank-six-fourth-long.py 2 3 4 5`. The checker applies the two scalar projections to actual target Hall expansions, using representatives under relabellings that fix both distinguished scalars. It separately evaluates the explicit block formulas on normalized indicators and tests the diagonal scalar witnesses. The four fields have 1,560, 17,784, 128,290 and 646,476 boundary types, respectively. All 324, 1,888, 7,900 and 25,704 rank-six class evaluations agree. [Standard-library verifier](test/rank-six-fourth-long.py)
