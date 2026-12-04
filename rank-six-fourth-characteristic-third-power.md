# Third powers from triangles of scalar labels

**Theorem.** For every prime power $q=p^f$, the $p$-primary torsion of $Q=L_{6,12}/L_{6,8}$ surjects onto
$$
      (\mathbb Z/q^4)^q\ \oplus
      (\mathbb Z/q^3)^{\binom q2}.
$$
The cubic conditions distinguish a semisimple scalar plane inside a three-dimensional mark. They hold also in characteristics two and three.

## The three-label congruence

For two distinct scalar labels $a,b$, let $G_{a,b}:Q\to\mathbb Z/q^3$ use the [cubic certificate](test/rank-six-fourth-q3.json) in the [fourth-power construction](rank-six-fourth-characteristic-fourth-power.md). In that construction replace $q^4$ by $q^3$ in the top values and in the required precision. The same signed Hall formula sums over the 211 oriented source profiles and checks all 130 lower profiles. After clearing $120\,e\,q^{15}$ every coefficient below degree 18 vanishes. At degrees $18+h$, $0\le h\le2$, the same small-prime divisibilities imply the full modulus at $q=p^f$. Thus $G$ gives the indicated functional on the actual boundary quotient. It changes sign on exchanging $a,b$.

Fix a base scalar $b$ and order the other $q$ labels. For every $i<j$ among them use the condition
$$
 C_{ij}=G_{i,j}+G_{j,b}+G_{b,i}=0\pmod{q^3}
$$
on the combination of normalized class indicators to be recovered. Each term is obtained from the signed submodule counts of weights through three and the tabulated mark polynomials. The following witnesses explain why all $\binom q2$ conditions are independent.

For $s\ne t$, write $X_{st}=t_{s^{\oplus2}\oplus t}$ for the triple-mark generator in the [six-family presentation](fourth-boundary-presentation.md#the-six-families-of-coordinates). For $a,b$ distinct and $d$ outside $\{a,b\}$, put
$$
 L=G_{a,d}(X_{ab}),\qquad S=G_{b,d}(X_{ab}),\qquad
 A=G_{a,b}(X_{ab})-L+S .
$$
The numbers depend only on the indicated placement of labels. The [table verifier](test/rank-six-fourth-q4.py) checks $A\equiv-1\pmod q$ in each certificate. More explicitly, putting $\delta_{rs}=\mathbf1_{r=s}$, permutation symmetry and antisymmetry give the identity
$$
 G_{a,b}(X_{st}) =
 L(\delta_{as}-\delta_{bs})+S(\delta_{at}-\delta_{bt})
 + A(\delta_{as}\delta_{bt}-\delta_{bs}\delta_{at}).
$$
The first two terms cancel in the triangle sum. If $s<t$ both differ from $b$, then $C_{ij}(X_{st})=A\delta_{is}\delta_{jt}$. The free component of each $X_{st}$ can be removed using the generator $u$, since the [primitive free coordinate](fourth-boundary-rational.md#rank-six) takes a unit on $u$, and every $G_{a,b}$ and fourth-power map vanishes on $u$.

## Keeping all the fourth-power coordinates

Write $Z_{d,c}$ for the normalized indicator of $J_4(d)\oplus J_2(c)$, where $d\ne c$. Each such indicator is free-null. Let $H_c=\sum_{d\ne c} Z_{d,c}$ for $c\ne b$. It is invariant under every scalar permutation fixing $c$. In the rational source functional defining $G_{a,b}$, opposite terms cancel exactly if neither distinguished scalar equals $c$. The two other placements have opposite values. Thus $G_{a,b}(H_c)$ is a constant times $\delta_{ac}-\delta_{bc}$, and every triangle sum vanishes on $H_c$. This cancellation takes place before reduction and applies at $p=2$ as well.

For the fourth-power map $F_{a,b}$ the table gives the following residues on $Z_{d,c}$. If the long block is at $a$ the value is $-1\bmod q$, whether the short block is at $b$ or at an unreserved label. If only the short block meets $a$ and the long block is unreserved the value is zero modulo $q$. The values at $b$ follow by antisymmetry. Hence $F_{a,b}(H_c)=\delta_{ac}\bmod q$ for $a,c\ne b$. Use the free-corrected $X_{st}$ to prescribe all the cubic coordinates, then the $H_c$ to prescribe the fourth-power coordinates. The two square matrices are units at $p$, which proves the joint surjection.

The following command verifies the identities for all prime powers. Its optional field arguments additionally check the functional on the individually labelled source classes and lower injections in six cases.

~~~sh
python -B -S test/rank-six-fourth-q4.py --cube --direct 2 3 4 5 7 8
~~~
