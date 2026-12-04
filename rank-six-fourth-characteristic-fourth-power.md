# A fourth power of the field size on each scalar difference

**Theorem.** Let $q=p^f$, fix a norm-one scalar $b$, and let $Q=L_{6,12}/L_{6,8}$. Its $p$-primary torsion has a quotient $(\mathbb Z/q^4)^q$. For each $c\ne b$, the normalized class indicator of $J_4(c)\oplus J_2(b)$ is free-null and its least positive recovery multiplier is divisible by $q^4$. The theorem gives the following necessary conditions on every recoverable combination, for fields of either parity.

Fix $a\ne b$. In the [six-family presentation](fourth-boundary-presentation.md#the-six-families-of-coordinates) set $x=u=0$ and assign the polynomials in $q$ from the [certificate, under **marks**](test/rank-six-fourth-q4.json) to the other four families. The small-prime certificates can specify replacement polynomials under **additional_marks**. A key such as `t:2/-/1:1` assigns its polynomial to the three-dimensional mark consisting of a length-two block at $a$, an empty partition at $b$, and one scalar line elsewhere. Exchanging $a,b$ negates the value. Marks omitted from the table have value zero. Write $P_j(\mu)$ for the assigned value of the weight-$j$ signed injection, using the signs and the signed subgroup counts from the presentation. The full recovery test includes
$$
                  \sum_C n_C P_6(\lambda(C))=0\pmod {q^4}
                  \qquad(a\ne b).
$$
Only submodules of weights one through three enter these conditions. The certificate's remaining entries serve to prove that the tests define functionals on the actual source lattice.

## A rational functional with prescribed residues

For a source type $\nu$ of weight six let $c_\nu$ be its positive centralizer order. Group the types by the partitions at $a,b$ and, for each remaining orbit degree, by the multiset of occupied partitions. Interchanging $a,b$ acts on these profiles. Keep the orientation in which the partition at $a$ is lexicographically larger than the one at $b$. Profiles fixed by the interchange have value zero. There are 211 possible oriented source profiles, 130 lower profiles of weights less than six, and 16 mark profiles before specializing the number of available labels. For unrealizable profiles the counting formula below has zero coefficient on every realizable lower type.

The certificate gives a polynomial $\epsilon_\nu(q)$ for every oriented source profile, extended by antisymmetry. In each certificate the entries under **residue** are the numerators of these polynomials over its common **denominator**, a unit at each prime covered. Define the rational functional on actual class functions by
$$
 \mathcal F_{a,b}(F)=\sum_{|\nu|=6}
       \frac{P_6(\nu)+q^4\epsilon_\nu(q)}{c_\nu}\,F(\nu).
 \tag{1}
$$
On a weight-six normalized indicator (1) gives the prescribed residue directly. We verify for every lower injection $I_\mu$, of weight $j$, that
$$
 \sum_{|\nu|=6}\frac{(-1)^j c_\mu B_{\nu\mu}}{c_\nu}
                  (P_6(\nu)+q^4\epsilon_\nu(q))-P_j(\mu)
        \in q^4\mathbb Z_{(p)} .
 \tag{2}
$$
Once (2) is established, (1) takes values in $\mathbb Z_{(p)}$ on the generators of $S_6$, and reduction modulo $q^4$ agrees there with the marked presentation. The signed weight pairs in that presentation annihilate every actual boundary column by complementary submodule counts. Thus (1) descends to $Q\to\mathbb Z/q^4$. This verifies both well-definedness on source relations and vanishing on the target lattice.

## Verifying every field size at once

Use $Y$ as an indeterminate for $q$. On an orbit of degree $d$ the Hall parameter is $(-Y)^d$. The number $N_d(Y)$ of undistinguished degree-$d$ labels satisfies $\sum_{d\mid j} d N_d(Y)=Y^j-(-1)^j$ before subtracting the two reserved scalars from $N_1$. On that degree let $t$ be the number of occupied slots of a fixed lower type and $s$ the number in the ambient profile. To sum $B_{\nu\mu}$ over actual ambient labels, assign the $t$ occupied lower labels injectively to the $s$ ambient slots and multiply the corresponding local Hall counts. Multiply the sum by
$$
 \frac{(N_d-t)(N_d-t-1)\cdots(N_d-s+1)}
      {\prod_\pi m_\pi!},
$$
where $m_\pi$ counts the copies of the partition $\pi$ in the ambient slots. If $s<t$ the sum is zero. To sum over submodule labels at fixed ambient type, take the same sum over injections and divide only by the factorials for repeated submodule slots. At $a,b$ subtract the product of the two Hall counts in the interchanged orientation from the original product. The local formula includes the multiplicities of repeated Jordan blocks.

The ambient-label count has polynomial denominator dividing $120$. Indeed its product of denominators divides $\prod_d d^{s_d}\,s_d!$, which divides $5!$ by the cycle count for permutations of $\sum_d d s_d\le5$ objects. At least one dimension of the ambient type occurs at a distinguished scalar. Each centralizer has the form $Y^{v_\nu}U_\nu(Y)$, with $v_\nu\le15$ and $U_\nu(0)=\pm1$. On a degree-$d$ orbit with partition $\lambda$, the contribution to $v_\nu$ is $d(\sum_j(\lambda'_j)^2-\sum_t m_t(m_t+1)/2)$ and the unit factors are $Y^{di}-(-1)^{di}$ for $1\le i\le m_t$. Consequently the left side of (2), multiplied by $120\,e\,Y^{15}$ with $e$ the certificate denominator, has an integral power series at zero.

The [standard-library checker](test/rank-six-fourth-q4.py) builds that series for every lower profile. Every coefficient through degree 18 vanishes over the integers. At $p=2,3,5$ the coefficient of degree $19+h$ for $h=0,1,2$ is divisible by $p^{\max(0,v_p(120)-h)}$. All higher terms automatically have sufficient valuation at $Y=q=p^f$. Since $e$ is a $p$-unit, division by $120e q^{15}$ proves (2). The inverses of the $U_\nu$ have integral coefficients and converge $p$-adically at $q$, so the finite check implies the stated divisibility for the exact rational sum. For primes above five only the vanishing through degree 18 is required.

## Independent witnesses

Write $Z_c$ for the normalized indicator of $J_4(c)\oplus J_2(b)$, $c\ne b$. Its free coordinate is $-2+4-2=0$ by the [three-dimensional flag formula](fourth-boundary.md#the-missing-character). In the table of marks, $P_6(Z_c)\equiv-\mathbf1_{a=c}\pmod q$ for the map with distinguished pair $a,b$. The checker evaluates both cases from their signed Hall polynomials. Thus the $q$ columns $Z_c$ map to a square matrix congruent to $-I$ modulo $q$. Its determinant is a unit modulo $q^4$, proving simultaneous surjectivity already on the torsion subgroup. Exchanging the two block lengths gives a difference of indicators of exact defining-characteristic order $q^4$. These differences generate the [direct summand of rank $q$](rank-six-fourth-q4-split.md). The scalar cycles yield an independent [order-$q^3$ family](rank-six-fourth-cube-edges.md). The exact [determinantal classification](fourth-boundary.md#invariant-factors-for-every-prime-power) also tests any further characteristic-primary conditions.

Run the following command from the repository root. The default verification covers all prime powers symbolically. The optional field sizes also test (2) by summing over the individually labelled classes and using the ordinary integer Hall evaluator.

~~~sh
python -B -S test/rank-six-fourth-q4.py --direct 2 3 4 5
~~~
