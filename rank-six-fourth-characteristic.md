# Independent scalar flags in the defining characteristic

Put $Q_r^{(k)}=L_{r,2r}/L_{r,2r-k}$, $q=p^f$, $M=q^2-1$, $D=q^2M$, and $A=\mu_{q+1}$. Write $n_d$ for the number of simple orbits of degree $d$, so $n_2=(q-2)(q+1)/2$ and $n_3=(q^3-q)/3$.

**Proposition.** For every prime power $q$ there is a joint surjection
$$
 Q_6^{(4)} \longrightarrow
 \mathbb Z\oplus Q_5^{(3)}
 \oplus(\mathbb Z/D)^{q\max(n_2-1,0)+\binom{q+1}{3}}
 \oplus(\mathbb Z/(qM))^{n_3-1}.
$$
The binomial coefficient counts additional independent tests on three successive scalar lines. The tests work for the full modulus $D$. On the $p$-primary torsion alone this gives the quotient
$$
 (\mathbb Z/q)^{n_3}\oplus
 (\mathbb Z/q^2)^{(q+1)^2-1+q\max(n_2-1,0)+\binom{q+1}{3}} .
 \tag{1}
$$
Here we use the [defining-characteristic part of the rank-five quotient](rank-five-third-presentation.md#the-defining-characteristic-group-in-rank-five). The free coordinate supplies its own unit in the joint surjection.

**The test.** Fix distinct $a,b\in A$ and order $I=A\setminus\{a,b\}$. For $i\in I$ put $H_i=H_{i,b}$, the integral map that removes a simple submodule of label $i$ and subtracts the removal of one of label $b$. It acts this way on both the injections and the columns, with the signed Hall counts as multiplicities. On $Q_4^{(2)}$, let $E_{k,b}$ take the difference of the $k$ and $b$ components in the scalar part of the rank-four presentation, sending the separate weight-two generator to zero. On a column for a weight-three target $\gamma$ this reads
$$
 E_{k,b}(c_\gamma)=\beta_k(\gamma)-\beta_b(\gamma)\pmod D,
 \qquad \beta_k(\gamma)=B_{\gamma k}.
$$
Indeed $[c_\gamma]=\sum_j\beta_j(\gamma)z_j$ and $\sum_jz_j=0$, so taking a difference of components is well-defined. This weight-three identity uses a cubic orbit, available also at $q=2$. [Simple removal](fourth-boundary-detectors.md#removing-a-simple-submodule) · [Rank-four quotient](rank-four-second.md) · [Weight-three column identity](rank-four-second-presentation.md#the-first-three-nonzero-weights)

For each multiset $\{i,j,k\}$ with $i\le j\le k$ in $I$ define the map
$$
 C_{ijk}=E_{k,b}\,H_jH_i:Q_6^{(4)}\longrightarrow\mathbb Z/D .
$$
It uses the intermediate quotients $Q_5^{(3)}$ and $Q_4^{(2)}$. On a target of weight five it counts a flag of three simple subquotients, in the indicated order, using the differences of scalar labels $i-b,j-b,k-b$. On a normalized indicator $Z_\lambda=I_\lambda$ of weight six the sign is reversed: two removals reach a top injection in rank four, where $E_{k,b}(I_\gamma)=-(\beta_k(\gamma)-\beta_b(\gamma))$. Thus simultaneous vanishing of these signed flag differences modulo $q^2$ is a necessary condition for integral recovery in the defining characteristic. [Normalized rank-four indicators](rank-four-second.md#recovery-test-and-least-multiplier)

**Independence.** Choose $c\in I$; this is possible for every $q\ge2$. For a multiset $T$ of size three on $I$, write $m_s(T)$ for its multiplicities. Form the target $h_T$ with one cyclic Jordan block at each occupied label of length $m_s(T)+2\mathbf1_{s=c}$, omitting zero lengths. This has weight five and avoids $a,b$. Each nonempty block has a unique simple submodule, with Hall coefficient one. On $c_{h_T}$ the test indexed by $S$ gives one if $m_s(S)\le m_s(T)+2\mathbf1_{s=c}$ for every $s$, and zero otherwise. In particular $S=T$ gives one. Every other nonzero test satisfies $m_c(S)>m_c(T)$, since $S$ can differ from $T$ away from $c$ only by decreasing multiplicities there. Ordering by $m_c$ therefore gives a unitriangular integer matrix.

All these columns vanish under the previous removal maps at $a-b$, at differences of quadratic orbits, and at differences of cubic orbits. The pre-existing free coordinate can be adjusted by a column $c_{P_0}$ with $P_0$ a simple cubic. Its value on the free coordinate is $-1$ and every $C_{ijk}$ is zero there. First realize the [previous joint quotient](fourth-boundary-detectors.md#independent-directions-in-rank-six), then correct all the flag coordinates by the columns $c_{h_T}$, and finally correct the free coordinate with $c_{P_0}$. This proves the proposition.

**Seven Smith calculations.** Each entry counts factors of the indicated exact order in the full source quotient. The number of factors of order $q^4$ equals $q$ at every field size in the table. [Determinantal formula](fourth-boundary.md#evaluation-and-independent-checks) · [Local Smith check](test/rank-six-fourth-primary.py)

| $q$ | $q$ | $q^2$ | $q^3$ | $q^4$ |
|---:|---:|---:|---:|---:|
| 2 | 3 | 16 | 3 | 2 |
| 3 | 9 | 41 | 3 | 3 |
| 4 | 21 | 79 | 6 | 4 |
| 5 | 41 | 136 | 10 | 5 |
| 7 | 113 | 323 | 21 | 7 |
| 8 | 169 | 461 | 28 | 8 |
| 9 | 241 | 634 | 36 | 9 |

There are exactly $(q^3-q)/3+1$ factors of order $q$ and every remaining one is divisible by $q^2$. In addition, $\binom q2$ direct summands of exact order $q^3$ and $q$ direct summands of exact order $q^4$ have explicit witnesses for every prime power. At $q=2$ the direct Smith calculation supplies two further factors of order eight. [Exact first two layers](rank-six-fourth-second-layer.md) · [Exact cube-order witnesses](rank-six-fourth-cube-edges.md) · [Exact fourth-power witnesses](rank-six-fourth-q4-split.md) · [Additional square-order witnesses](rank-six-fourth-regular-flags.md)

The sum of the four columns is $k_3=q^3+2q^2+3q+2$ by the [generator-count theorem](rank-six-fourth-generator-count.md), valid for every prime power. The [local Smith calculation](test/rank-six-fourth-primary.py) eliminates the top injection block using the Gram matrix of marks of weight at most three. It retains each top-source integrality congruence and rejects any diagonal entry that reaches the requested precision. At $q=7,8$ it uses 164,224 and 348,948 rank-six classes. On a free-null input at the defining prime it combines the local order with the [coprime calculation](rank-six-fourth-coprime.md#least-multiplier-of-a-combination) to give the full least multiplier.

~~~sh
python -B -S test/rank-six-fourth-primary.py 7 7 --power 5
python -B -S test/rank-six-fourth-primary.py 8 2 --power 13
python -B -S test/rank-six-fourth-primary.py 2 2 --power 5 --term 1 1.0:4,1.1:2
python -B -S test/rank-six-fourth-primary.py 9 3 --power 9 --term 1 1.0:4,1.1:2
~~~

The third command gives $16\cdot45=720$ for the indicated single class. The last checks 682,600 classes in characteristic three with extension degree two and gives $6,561\cdot524,800=3,443,212,800$.

Run the [flag checker](test/rank-six-fourth-scalar-flags.py) with the following commands. The first compares the flag divisibility against the full recovery lattice on all 324 and 1,888 normalized indicators, after removing their free components. The second checks the integer witness matrices at four further field sizes.

~~~sh
python -B -S test/rank-six-fourth-scalar-flags.py 2 3
python -B -S test/rank-six-fourth-scalar-flags.py 4 5 7 8 --witnesses-only
~~~
