# Exact order of the scalar differences at the fourth boundary

**Theorem.** Let $q=p^f$ and fix a scalar $b$ of norm one. In the defining-characteristic torsion of $Q=L_{6,12}/L_{6,8}$, the $q$ elements
$$
  w_c=t_{J_3(c)}-t_{J_3(b)},\qquad c\ne b,
$$
generate a direct summand $(\mathbb Z/q^4)^q$. It can be split off simultaneously with the [previously constructed summands of orders $q,q^2,q^3$](rank-six-fourth-cube-edges.md). Here $J_j(c)$ means a single block of length $j$ at $c$. The result gives exact defining-characteristic orders for differences of two normalized class indicators with exchanged long and short blocks.

## From source identities to upper bounds

Distinguish two scalar labels $a,b$. For each mark profile $\tau$ let $e_\tau$ denote its orbit sum, taking the positive orientation when the partition at $a$ is lexicographically larger than that at $b$ and the negative orientation after the interchange. All other labels of a given degree can be permuted. There are 16 profiles among the scalar, plane and cubic marks. For $\tau=J_3(a)$ the orbit sum is precisely $w_a$. Let $B^-_{s\mu}$ be the signed sum of submodule counts on **one fixed ambient type** of profile $s$, varying the submodule labels over the profile $\mu$. Let $B^+_{s\tau}$ instead sum the same counts over **ambient labels at fixed mark** $\tau$. The formulas, including repeated slots and the common denominator 120 for the latter sum, are given in the [Hall counting argument](rank-six-fourth-characteristic-fourth-power.md#verifying-every-field-size-at-once).

Each row of the [certificate](test/rank-six-fourth-q4-split.json) specifies a positive denominator $d$ and polynomials $A_\mu(Y)\in\mathbb Z[Y]$ for the oriented lower profiles, extended by antisymmetry. Missing coefficients are zero. Substitute $Y=q$. For an oriented top profile $s$ of weight six define
$$
   H_s=-\sum_{|\mu|<6}(-1)^{|\mu|}\frac{c_\mu}{c_s}
             B^-_{s\mu} A_\mu ,
   \qquad c_s=Y^{v_s}U_s(Y),\quad U_s(0)=\pm1.
   \tag{1}
$$
The polynomials $A_\mu$ are the numerators; there is no $d$ in (1). The row with lower coefficients $A_\mu$ and upper coefficients $H_s$ is an exact relation of actual signed injections: at the inverse class of type $s$, the upper injection has value $c_s$ and the lower injections have signed values $(-1)^{|\mu|}c_\mu B_{s\mu}$. Fixed profiles cancel in pairs. Profiles with more slots than available give empty orbit sums. This remains valid when $q=2$.

Let $D_{i\tau}$ be the coefficient on orbit sum $e_\tau$ after projecting the $i$th relation. Thus a source coefficient $A_\mu$ or $H_s$ contributes its product with $B^+_{\mu\tau}$ or $B^+_{s\tau}$, with the signs and weight pairs in the [marked presentation](fourth-boundary-presentation.md#the-six-families-of-coordinates). The empty marks cancel by antisymmetry. Set
$$
                  M_{i\tau}=D_{i\tau}/(d_iq^4).
$$
The [checker](test/rank-six-fourth-q4-split.py) verifies the following identities and divisibilities.

1. For every top profile the coefficients of $Y^{15} H_s$ in degrees $0,\ldots,14$ vanish. Since $v_s\le15$ and every $U_s(0)=\pm1$, the exact rational functions $H_s$ are integral at $p$ when $Y=q$. Thus the projected rows give genuine relations $\sum_\tau D_{i\tau}e_\tau=0$ over $\mathbb Z_{(p)}$.
2. The integral series $120D_{i\tau}$ has zero coefficients in degrees below four and coefficient $120d_i\delta_{i\tau}$ in degree four. Three sets of 16 rows are supplied. The generic set, used for $p\ge5$, has denominators supported at 2 and 3. The set for $p=3$ has 3-integral normalized rows. The set for $p=2$ has $v_2(d_i)\le1$; only the cubic profiles `1/-/1:1/1:1` and `1/-/2:1` have even denominator.
3. The matrix $M$ is $p$-integral and invertible modulo $p$. For $p>5$ the degree-four identity proves $M\equiv I$. At $p=2,3,5$ put $h_i=v_p(120d_i)$. When $f>h_i$, the $i$th row reduces to that of $I$. Otherwise, to compute its reduction it suffices to evaluate the series of $(120D_{i\tau})/Y^4$ through degree $\lfloor h_i/f\rfloor$ modulo $p^{h_i+1}$, before dividing by $120d_i$. This covers $f=1,\ldots,4$ at 2 and $f=1$ at 3 and 5. Only $q=2$ yields a matrix different from $I$ modulo $p$. Even there, the row indexed by $J_3(a)$ in $M^{-1}$ has zero entries modulo 2 in both even-denominator columns.

For $j$ indexing $J_3(a)$ the coefficients $(M^{-1})_{ji}/d_i$ therefore lie in $\mathbb Z_{(p)}$. Taking this linear combination of the $D$-relations yields $q^4 e_j=0$. Every entry used comes from an actual relation (1). In particular, the argument proves an upper bound for $w_a$ in the quotient itself. For odd $p$ the same proof kills $q^4e_j$ for all 16 rows.

## Matching the upper bound and splitting

Let $Z_{c,b}$ be the normalized indicator of $J_4(c)\oplus J_2(b)$. Reversing $c,b$ keeps the signed counts of each scalar and plane and of each cubic meeting both labels: a submodule of a specified length up to two in one cyclic block is unique. The single-orbit cubics change by $J_3(c)-J_3(b)$. Hence $Z_{c,b}-Z_{b,c}=-w_c$ in the marked presentation.

For $a\ne b$ use the [scalar functional $\mathcal F_{a,b}$ modulo $q^4$](rank-six-fourth-characteristic-fourth-power.md#independent-witnesses). Modulo $q$ its value on $Z_{c,b}$ is $-\mathbf1_{a=c}$. Its value on $Z_{b,c}$ is $1$: at $b$ the long block is present, and moving the short block from $a$ to an undistinguished label leaves the constant term unchanged. Thus the pairing with $-w_c$ is $-I-\boldsymbol1\boldsymbol1^t$ modulo $q$. Its determinant is $(-1)^q(q+1)$, a unit at $p$. The exact upper bounds give a homomorphism from $(\mathbb Z/q^4)^q$ to the localized quotient, and the pairing matrix gives its left inverse after an invertible change of basis. This proves the claimed summand.

For simultaneous splitting, write $L$ for the earlier summands, all killed by $q^3$, and choose their retraction. Subtract the $L$ component from each $w_c$. The adjusted elements still have order dividing $q^4$, and the pairing modulo $p$ is unchanged: any homomorphism $L\to\mathbb Z/q^4$ takes values in $q\mathbb Z/q^4$. The same inverse matrix argument splits the adjusted generators in the kernel of the earlier retraction. It shows that $L$ together with the original generators also forms a direct summand.

From the repository root run

~~~sh
python -B -S test/rank-six-fourth-q4-split.py --direct 2 3 4
~~~

The symbolic calculation covers all field sizes. The optional fields recompute all 16 rows by the separate integer Hall evaluator on each individually labelled rank-six class (324, 1,888 and 7,900 respectively), including the signs and reductions at the actual marks.
