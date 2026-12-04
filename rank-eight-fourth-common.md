# A fourth power detected by counting scalar lines

Let $q=p^f$. For an inverse source class $\lambda$ of $U_8(q)$, let $N_1(\lambda)$ be its signed count of scalar lines. If $k_i(\lambda)$ is the number of Jordan blocks at scalar $i$, then
$$
 N_1(\lambda)=\sum_i \frac{1-(-q)^{k_i(\lambda)}}{1+q}.
$$
For the fourth boundary $Q=L_{8,16}/L_{8,12}$ there is a surjection $Q\to\mathbb Z/q^4$. On a signed combination of normalized inverse class indicators its value, up to a common sign, is
$$
                 \sum_\lambda n_\lambda\big(1-N_1(\lambda)\big)\pmod {q^4}.
                 \tag{1}
$$
In particular, the indicator of a simple degree-eight orbit requires a multiple of $q^4$ to recover its value uniformly on ordinary characters. Such an orbit exists at every $q$. It has no scalar line. The order in this coordinate on any input is $q^4/\gcd(q^4,\sum_\lambda n_\lambda(1-N_1(\lambda)))$.

## Proof on actual source functions

Assign $x=1$, $y_i=-1$, $v_i=1$ for every scalar $i$, and assign zero to $u$ and all plane and triple marks in the [marked presentation](fourth-boundary-presentation.md#the-six-families-of-coordinates). Let $P_j(\mu)$ be the corresponding integer on a signed injection $I_\mu$ of weight $j$. In weights $4,5,6,7,8$ these are respectively $1,-N_1(\mu),N_1(\mu),-N_1(\mu),N_1(\mu)-1$; lower weights give zero. In rank eight the top signed injection itself is the normalized indicator. Every target column at weight twelve has total zero in each paired coordinate by the complementary-submodule identity.

To show that actual source relations are respected, write $c_s$ for the positive centralizer order of a top type. The [certificate](test/rank-eight-fourth-common.json.gz) specifies 72 integer polynomials $R_s$ in the field size. They depend only on the multiset of orbit degrees and local partitions; unspecified profiles have zero polynomial. On rational source functions define
$$
                 F(h)=\sum_{|s|=8}\frac{P_8(s)+q^4 R_s(q)}{c_s}\,h(s).
$$
On a top signed injection, $F$ has the required residue by its diagonal evaluation. For every lower injection the [coefficient verifier](test/rank-eight-fourth-common.py) proves
$$
 \sum_{|s|=8}\frac{(-1)^j c_\mu B_{s\mu}}{c_s}
                  \big(P_8(s)+q^4R_s(q)\big)-P_j(\mu)\in q^4\mathbb Z_{(p)}.
 \tag{2}
$$
Here $B$ denotes the actual signed Hall count. Consequently $F$ is $p$-integral on the stable lattice and its reduction modulo $q^4$ agrees with the marked assignment. This proves (1) and the stated surjectivity.

For details of the finite polynomial check, replace $q$ by $Y$ in (2). At each occupied orbit the subgroup polynomial has parameter $(-Y)^d$. Summing over labelled ambient slots for fixed lower type introduces a denominator dividing $8!$ and accounts for repeated partitions. Each $c_s$ is $Y^{v_s}U_s(Y)$ with $v_s\le28$ and $U_s(0)=\pm1$. Thus multiplying (2)'s left-hand side by $8!Y^{28}$ gives an integral power series. Its coefficients in degrees below 32 vanish on all 380 lower profiles, using all 441 top profiles. If $p\mid8!$, let $w=v_p(8!)$. For each $0\le h<w$ the coefficient of $Y^{32+h}$ is divisible by $p^{w-h}$. These verified coefficients and the integrality of the higher terms suffice at $Y=p^f$ for every $f\ge1$. The same integer polynomials cover every characteristic. The [profile arithmetic](test/rank-seven-fourth-profile.py) specializes available-label counts, so profiles with too many labels contribute zero on actual lower types.

The optional labelled check computes (2) by summing over individual conjugacy classes at the specified fields.

```
python -B -S test/rank-eight-fourth-common.py --direct 2 3 4
```
