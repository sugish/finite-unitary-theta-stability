# Two scalar families and one common coordinate of order at least q³

Let $q=p^f$, let $T$ be the defining-characteristic part of $L_{7,14}/L_{7,10}$, and fix a scalar $b$. There are homomorphisms
$$
             T\longrightarrow (\mathbb Z/q^3)^{2q+1}
$$
whose joint map is onto. In the [marked presentation](fourth-boundary-presentation.md#the-six-families-of-coordinates), a set of witnesses consists of $y_i-y_b$ and $v_i-v_b$ for the $q$ scalars $i\ne b$, together with $t_P$ for any simple cubic orbit $P$. A cubic orbit exists at every field size. The maps also evaluate arbitrary signed combinations of character values through their labelled subgroup counts of weights at most three.

## Construction on the actual lattice

For each distinguished scalar $a$, the [certificate](test/rank-seven-fourth-standard.json.gz) gives three tables $Y_a,V_a,C_a$. In each table the entry for a mark depends on its partition at $a$ and on the multiset of its occupied partitions at the other labels, grouped by degree. Write $d$ for the stated denominator. For each mark the stored polynomial divided by $d$ specifies its value in $\mathbb Z_{(p)}$. A missing entry is zero. Apply these assignments to the signed marked row of a weight-$j$ injection $I_\mu$ to obtain $P_j(\mu)$, using the weight pairs $(3,7),(4,6),(4,7),(5,6),(5,7),(6,7)$ on $x,u,y,v,z,t$, respectively. The top normalized indicator is $-I_\lambda$ because the source rank is odd. A common minus sign therefore converts $P_7(\lambda)$ to the value on the normalized indicator.

For a top type $s$ let $c_s$ denote its positive centralizer order and let $r_s$ be its stored residue polynomial divided by $d$. On actual source functions define
$$
        F(h)=-\sum_{|s|=7}\frac{P_7(s)+q^3 r_s}{c_s}\,h(s).
$$
On the diagonal signed injections $I_s$ this gives $P_7(s)$ modulo $q^3$. For every lower weight $j<7$ the coefficient check establishes
$$
  \sum_{|s|=7}(-1)^{j+7}\frac{c_\mu B_{s\mu}}{c_s}
                 \big(P_7(s)+q^3r_s\big)-P_j(\mu)\in q^3\mathbb Z_{(p)}.
  \tag{1}
$$
Consequently $F$ is $p$-integral on the stable generators, and its reduction there has the assigned marked rows. Complementary submodule counts kill the weight-ten boundary in each row. This proves that every table gives a homomorphism on the actual quotient.

The [verifier](test/rank-seven-fourth-standard.py) computes (1) in the indeterminate $Y$ for $q$. Its signed Hall counts sum over all labelled top types for each fixed labelled lower type, retaining the multiplicity of each orbit assignment. A formally unavailable larger profile has zero count on available smaller types. The orbit denominator divides $7!$ and $c_s=Y^{v_s}U_s(Y)$, with $v_s\le21$, $U_s(0)=\pm1$. Multiplying the left side of (1) by $7!dY^{21}$ gives an integral power series. Its coefficients through degree 23 vanish. At a prime $p\mid 7!$ the next coefficient of degree $24+h$ is checked to be divisible by $p^{v_p(7!)-h}$ for $0\le h<v_p(7!)$. Each denominator $d$ is a unit at the primes for which it is used. At $Y=p^f$ these checks prove (1) for every $f\ge1$. [Orbit counts and centralizers](test/rank-seven-fourth-profile.py)

## Independence on the witnesses

For any scalar $c\ne a$, evaluate the three tables on $y_a-y_c$, $v_a-v_c$ and $t_P$. Their constant terms give the identity matrix, which the verifier checks. Fix $a$ in turn at each nonbase scalar. On $y_i-y_b$ the first table then takes $\mathbf 1_{a=i}$ modulo $q$, since two unpinned labels have identical coefficients. It vanishes modulo $q$ on all $v_i-v_b$ and on $t_P$. The second table reverses the roles of $y,v$. The third table with $a=b$ has value one on $t_P$. Hence these $2q+1$ maps have a square minor invertible modulo $p$, which gives simultaneous surjectivity over $\mathbb Z/q^3$.

For a scalar Jordan block $J_7(c)$ choose $a\ne b,c$. Its top indicator has four nonzero marks, $x,y_c,z_{J_2(c)},t_{J_3(c)}$. In the first table their sum is $-1$ modulo $q$, also checked in every characteristic. The characteristic multiplier of this individual class is therefore divisible by $q^3$.

The same first table also takes a unit value on $J_6(c)\oplus c$. For the partition $(6,1)$ at $c$, the signed counts of the line, the double line, and the type $(2,1)$ are all one modulo $q$. The other plane and triple counts vanish modulo $q$: the cyclic block of length two or three has a positive local Hall exponent, and three independent lines do not fit. Thus the surviving marks are $x,y_c,z_{c^{\oplus2}},t_{J_2(c)\oplus c}$, and the verifier checks that their sum has constant term $-1$ on the first table with $c$ unpinned. Hence this individual class also has characteristic multiplier divisible by $q^3$.

The optional labelled replay computes both the three single-scalar evaluations and the alternating evaluation on every actual source class. For each lower injection it forms the full sum in (1) directly, with the ordinary labelled Hall counts and centralizers.

```
python -B -S test/rank-seven-fourth-standard.py
python -B -S test/rank-seven-fourth-standard.py --direct 2 3 4 5
```
