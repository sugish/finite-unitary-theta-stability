# A two-term correction for scalar triangles at every fourth boundary

Let $q=p^f$, $X=-q$, and choose three distinct norm-one scalar labels $a,b,c$. Let $D_i=i^{\oplus2}$. On the weight-three marks take the array $v$ assigning $+1$ to $D_a\oplus b$ and alternating its sign over permutations of the three labels, with every other entry zero. For **every source rank $r\ge6$**, this gives a homomorphism
$$
 S_r/L_{r,2r-4}\longrightarrow\mathbb Z/q^3 .
$$
On a normalized inverse-class indicator its value, up to the common sign $(-1)^{r+1}$, is the signed sum of the six subgroup counts. Fixing the third label as base and taking all unordered nonbase pairs gives $\binom q2$ jointly surjective coordinates. In particular the same simple array that works at [rank seven](rank-seven-fourth-triangles.md) also works at rank eight. The verification below uses two alternating weight-five types and four local identities.

## Four moment comparisons

Write $e_\nu=(-1)^{|\nu|}c_\nu$, where $c_\nu$ is the positive centralizer order. On types $\nu$ of weight three use the weights $v_\nu/e_\nu$. Their injection moment at $\rho$ is $v_\rho$ for $|\rho|=3$ and zero otherwise. In smaller weight two distinguished partitions of $\rho$ coincide, so the alternating terms cancel. At weight three the injection matrix is diagonal.

Write $(i,j,k)$ for $i,j,k$ **simple summands** at $a,b,c$. For a correction in weight five assign the following rational weights $d_\sigma$ and extend by alternation. Set all other weights to zero.

| Type | Weight |
|---|---:|
| $(3,2,0)$ | $X^{-1}-1$ |
| $(4,1,0)$ | $-X^{-1}-2$ |

We claim that $\sum_\sigma d_\sigma I_\rho(\sigma)\equiv v_\rho\bmod X^3$ as Laurent polynomials, where $v_\rho$ is extended by zero outside weight three. Sources of an injection into either displayed type must be semisimple and use at most two of the pinned labels. A repeated local partition cancels by alternation. Up to permutation the only remaining tests are $(i,j,0)$ with $i>j>0$, $i+j\le5$. Write $P_i(s)=\prod_{k=0}^{i-1}(X^s-X^k)$ and $A_{ij}(s,t)=P_i(s)P_j(t)-P_i(t)P_j(s)$. This is the alternating injection moment before multiplying by a correction weight.

| $(i,j)$ | $A_{ij}(3,2)\bmod X^4$ | $A_{ij}(4,1)\bmod X^4$ |
|---|---:|---:|
| $(2,1)$ | $-X^2+X^3$ | $-X+X^2$ |
| $(3,1)$ | $X^3$ | $X^3$ |
| $(3,2)$ | $0$ | $0$ |
| $(4,1)$ | $0$ | $0$ |

Multiplying the columns by $X^{-1}-1$ and $-X^{-1}-2$ and adding gives $1,0,0,0$ modulo $X^3$. In particular all four moments are integral at $p$ upon specialization, also at $p=2,3$. [Polynomial verifier](test/fourth-boundary-uniform-triangles.py)

## Passage to the single target

For signed injections $I_\lambda$ put $v(\lambda)=\sum_\nu v_\nu B_{\lambda\nu}$. Take the difference $W$ of the two weighted sums of injections, of weights three and five respectively. By the [intersection identity for the weighted group mean](high-rank-third-marks.md#the-weighted-group-mean) the series $\sum_j(-u)^j\operatorname{avg}_{U_j}(I_\lambda W)$ is congruent modulo $q^3$ to
$$
       \frac{u^{|\lambda|}}{1+u}(1-u^2)v(\lambda)
                  =u^{|\lambda|}(1-u)v(\lambda).
$$
Indeed the shift in the numerator is the excess of the weight of the correcting type over the surviving intersection weight three. Taking minus the coefficient at $u^r$ gives an actual functional, integral at $p$ on the stable generators. Its values on injections are $v(\lambda),-v(\lambda)$ at weights $r-1,r$ and zero elsewhere, the specified $t$-array in the [marked presentation](fourth-boundary-presentation.md). For a target of weight $2r-4$, first choose the marked three-dimensional submodule. In its quotient the two remaining submodule dimensions are $r-4,r-3$, complementary in dimension $2r-7$. Their total counts are equal. The functional therefore kills all boundary columns modulo $q^3$. On the nonbase generators $t_{D_i\oplus j}$ with $i<j$, the matrix of triangle evaluations is the identity, proving the simultaneous surjectivity.
