# Two scalar counts determine every single-value multiplier

Let $q=p^f$, $B=q^4-1$, and $m=q+1$. In the single theta lift $U_8(q)\to U_{12}(q)$, fix an inverse conjugacy type $\lambda$. Let $k$ be the number of occupied scalar orbits and $d$ the number of those carrying at least two Jordan blocks. The least multiplier for recovering its character value is
$$
                    mB\,\frac{q^4}{\gcd(q^2,\,1-k+qd)}.
$$
In particular the lengths of these blocks and the non-scalar partitions need no further inspection. For a signed sum the individual classes can cancel in different coordinates; its full test is given in the [classification](rank-eight-fourth-classification.md#least-multiplier-on-a-signed-combination).

**Proof.** Write $b_i$ for the block count at scalar $i$, $X=-q$, $L_i=[b_i]_X$, and $C=1-\sum_iL_i$. Every single indicator requires $mB$ away from $p$ and a multiple of $q^2$ at $p$, by the argument below. Its remaining defining-characteristic tests are the common residue $C$ modulo $q^4$ and alternating triangle residues $H_{ijl}$ modulo $q^3$. [Coprime proof](rank-eight-fourth-coprime.md#why-every-single-class-reaches-the-exponent) · [Defining-characteristic tests](rank-eight-fourth-classification.md#least-multiplier-on-a-signed-combination)

If $q\nmid C$, then $v_p(C)<f$ and the common residue already has order greater than $q^3$. If $q\mid C$, then $k\equiv1\pmod q$ because every occupied label has $L_i\equiv1\pmod q$. Since $0\le k\le q+1$, either there is only one occupied label or every scalar is occupied. In the former case every alternating triangle is zero. In the latter every difference $L_i-L_j$ is zero modulo $q$, so each triangle has order at most $q^2$. Thus in all cases the defining multiplier is $\operatorname{lcm}(q^2,q^4/\gcd(q^4,C))=q^4/\gcd(q^2,C)$. Finally $L_i\equiv \mathbf1_{b_i\ge1}-q\mathbf1_{b_i\ge2}\pmod{q^2}$, yielding the formula.

## Why the square divides every single multiplier

If a scalar is absent, multiplication by its Weil column preserves this normalized indicator and maps it to the rank-eight third boundary, where its defining order is $q^2$. Suppose therefore that every scalar is occupied. Write $s_i$ for the **total dimension** on scalar $i$. Since $m\ge3$ and the source dimension is eight, there is a scalar $a$ with $s_a=1$ or $2$. Choose two other scalars $b,c$.

Apply the transfer $H_{a,b}$ to the rank-seven third boundary, which subtracts the signed sum of quotients after removing a line at $b$ from the sum after removing a line at $a$. The total coefficient of the sum for each occupied label $i$ is $L_i\equiv1\pmod p$. The total dimension at the removed label drops by one in every contributing quotient. The rank-seven plane coordinates, taken in differences, give functions modulo $q^2$. On a single indicator their residues modulo $p$, up to a common sign, are differences between the binary entries
$$
 Z_i=\mathbf1_{s_i\ge2},\qquad Z_{ij}=\mathbf1_{s_i s_j>0}\quad(i\ne j).
$$
Indeed the local coordinate is the signed Jordan-plane count plus $m$ times the double-line count. Modulo $p$ their sum is one exactly when the local dimension is at least two. The mixed-plane coordinate uses the product of the two line counts plus a multiple of $q$. These differences are well-defined choices of the rank-seven quadratic tests. [Line removal](fourth-boundary-detectors.md#removing-a-simple-submodule) · [Plane differences in the third boundary](high-rank-third.md#the-three-possible-multipliers-for-a-single-value)

If $s_a=2$, then $H_{a,b}$ has residues $-1$ on $Z_a$ and $0$ on $Z_{ac}$. If $s_a=1$, its residues on $(Z_{ab},Z_{ac},Z_{bc})$ are $(0,-1,1)$ when $s_b=1$, and $(-1,-1,0)$ when $s_b>1$. In each case a difference is a unit modulo $p$, including at $p=2$. Its order modulo $q^2$ is therefore exactly $q^2$. This proves the square lower bound without a field-size restriction.

## All values that occur

The three values $q^2mB$, $q^3mB$ and $q^4mB$ occur at every field, on the scalar block $J_8(a)$, the two blocks $J_7(a)\oplus a$, and the simple orbit $P_8$, respectively. The table lists all additional multipliers after dividing by $mB$.

| Field | Additional values after dividing by $mB$ |
|---|---|
| $f=1$ or $p\ge11$ | None |
| $p\in\{3,5,7\}$ and $f\ge2$ | $q^4/p$ |
| $p=2$ and $f\ge3$ | $q^4/2$, $q^4/4$ |
| $q=4$ | $q^4/2$, $q^4/8$ |

For $f=1$ the interval from $p^2$ to $p^4$ contains just three powers of $p$. For the other fields with $k=1$, $d=0$ or $1$ gives $q^2$ or $q^3$. For $k\ne1$ put $j=v_p(k-1)$; for $k=0$ take $j=0$. Whenever $j<f$, the defining multiplier is $q^4/p^j$. Since $k\le8$, the extra possibilities are $j=1$ for $p=3,5,7$ and $j=1,2$ for $p=2$. To realize $q^4/p$ take one Jordan block on each of $p+1$ distinct scalar labels, extending the first block to length $8-p$. Five scalar blocks of lengths $4,1,1,1,1$ at distinct labels similarly realize $q^4/4$ in characteristic two for $f\ge3$.

The only remaining proper prime power with $k\ne1$ and $p^f\mid k-1$ is $q=4$ with all five scalars occupied. Here $0\le d\le3$ since each additional block uses another dimension. The two-count formula uses $1-k+qd=4(d-1)$. For $d=0,2$ the defining multiplier is $64$, for $d=1$ it is $16$, and for $d=3$ it is $32=q^4/8$. Three scalar doubles and two other scalar lines realize the last case. This proves both exhaustiveness and attainment.

## How many classes require each multiplier?

Count each conjugacy class once, irrespective of its size. Work modulo $t^9$, with the partition series $P(t)=\prod_{j=1}^8(1-t^j)^{-1}$ and the one-block series $A(t)=t/(1-t)$. The series of all unitary types is $H_q(t)=\prod_{j=1}^8(1+t^j)/(1-qt^j)$ through degree eight. Indeed each length $j$ contributes a geometric factor at every orbit; multiplying the [unitary orbit product](rank-six-fourth-coprime.md#separating-the-orbit-labels) at $t^j$ gives the stated expression. Removing the $m$ scalar factors gives $H_q/P^m$. Reinserting them with $x$ recording occupancy and $y$ recording two or more blocks yields the rank-eight enumerator
$$
   [t^8]\frac{H_q(t)}{P(t)^m}\bigl(1+x A(t)+xy(P(t)-1-A(t))\bigr)^m.
$$
Its coefficient of $x^ky^d$ counts exactly the types with the two specified scalar counts. Summing these coefficients by $mBq^4/\gcd(q^2,1-k+qd)$ gives the full distribution at any field size using only degree-eight polynomial arithmetic.

| Field | Classes requiring $q^2mB$ | Classes requiring $q^3mB$ | Classes requiring $q^4mB$ | Total |
|---|---:|---:|---:|---:|
| $q=2$ | 348 at 180 | 402 at 360 | 810 at 720 | 1,560 |
| $q=3$ | 3,817 at 2,880 | 2,348 at 8,640 | 11,619 at 25,920 | 17,784 |

The [profile check](test/rank-eight-fourth-spectrum.py) compares the two-count formula with the full square, triangle, and common orders on every feasible unlabelled type at thirteen fields. It also compares every coefficient of the enumerator with the actual individually labelled types at $q=2,3$.

```sh
python -B -S test/rank-eight-fourth-spectrum.py
```
