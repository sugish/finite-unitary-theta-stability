# Three ranks before stability from source rank six onwards

At $U_8(q)\to U_{13}(q)$ every individual character value needs multiplier $q^2(q^4-1)$. A simple degree-seven class in the preceding rank needs only $q^4-1$. The common generator regains a characteristic component of order $q^2$ in rank eight and loses it permanently at rank nine.

Let $U_r(q)$ be the full unitary group over $\mathbb F_{q^2}$, $L_{r,n}$ the integer span of Weil columns on $U_r(q)$ at the single target $U_n(q)$, and $S_r=L_{r,2r}$ the stable lattice. Set $m=q+1$, $M=q^2-1$ and $B=q^4-1$.

## Invariant factors

**Theorem.** For every prime power $q$ and every $r\ge6$, the multiplicities of the nontrivial invariant factors of $S_r/L_{r,2r-3}$ are:

| Source rank | $M$ | $qM$ | $q^2M$ | $q^2B$ |
|---|---:|---:|---:|---:|
| $r=6,8$ | 0 | $m$ | $qm-1$ | 1 |
| $r=7$ and every $r\ge9$ | 1 | $m$ | $qm-2$ | 1 |

In particular, both groups have exponent $q^2B$. Their orders differ by $q^2$. In rank five the largest invariant factor is $q^2MB$ and the formula is different. [Rank-five formula](rank-five-third-classification.md)

**Proof.** Write $q=p^f$. Use the marked Hall presentation with common generator $x$, second unmarked generator $u$, scalar marks $y_i$, and two-dimensional marks $z_\mu$. Fix a base scalar $b$. Eliminating the scalar doubles, $y_b$ and $z_{J_b}$ gives the following generating set. The orders in each row below are independent in the indicated coordinates. [Integral eliminations](rank-five-third-presentation.md#minimum-generator-count)

| Generators | Number | Order at $p$ | Order away from $p$ |
|---|---:|---:|---:|
| $u+x$ and the $y_i$ with $i\ne b$ | $m$ | $q$ | $M$ |
| $z_\mu$ for nonscalar two-dimensional types $\mu\ne J_b$ | $qm-1$ | $q^2$ | $M$ |
| $x$ | 1 | $q^2$ in ranks 6, 8 and 1 otherwise | $B$ |

The prime-to-$p$ statement and the characteristic upper bounds on the first two rows follow from transfer of a rank-two identity and the regular-target relations. To detect the scalar residues, append $J_3(a)$ to a source in $U_{r-3}(q)$ and $a$ to a source in $U_{r-1}(q)$. The difference of the two group means, multiplied by $(-1)^r$, takes the value $\mathbf1_{h_a=\varnothing}(N_{r-1}(h)-N_{r-2}(h))$ modulo $q$ on a column, where $N_j(h)$ counts the signed submodules of dimension $j$. The two dimensions are complementary at the boundary. On $c_{J_{r-2}(i)}-c_{P_{r-2}}$, with $P_{r-2}$ simple of degree $r-2$, the value is $\mathbf1_{i=a}$. This gives all $m$ scalar residues. [Transfer and prime-to-$p$ part](rank-six-third-upper.md#the-regular-target-and-its-degree-three-variation) · [Restriction of the means](rank-six-third-detectors.md#detecting-each-scalar-modulo-q)

A group average weighted by the difference of two injection sums detects all $qm-1$ two-dimensional coordinates modulo $q^2$. Counting the intersection of two injections reduces the proof to 94 local polynomial identities that work in every rank. The two-dimensional witnesses have weight $r-1$, and these functionals vanish on the weight-$(r-2)$ scalar witnesses. Hence both sets of residues can be prescribed independently. [Uniform lower bound](high-rank-third-marks.md)

For $x$, the rank-six mean detects order $q^2$ and a target omitting a cubic orbit kills the characteristic component in rank seven. In rank eight a mean on $U_4(q)$ can be evaluated modulo $q^2$ on actual $U_8(q)$ functions. Subtracting the $U_8(q)$ mean gives one on a weight-five column and zero on the boundary. This extra residue can be adjusted without changing the scalar or two-dimensional residues. For the matching upper bound, a source supported on a scalar and a cubic orbit, using both, has scalar dimension two or five. A polynomial with roots $(-q)^2,(-q)^5$ vanishes on all those sources. Its Hall expansion gives $q^2$ times a unit times $x$ after the other relations are applied. [Ranks six and seven](rank-six-third-classification.md) · [Rank-eight lower bound](rank-eight-third-detectors.md) · [Rank-eight upper bound](rank-eight-third-upper.md#rank-eight)

For every $r\ge9$ there is an orbit of degree $d=r-4\ge5$ and $d$ does not divide $r$. Every source therefore has some dimension outside that orbit. A target with many long blocks on all the other orbits has zero class in the characteristic component. Its Hall expansion is a unit times $x$, so that $x=0$ there. At $r=8$ the corresponding degree is four, which divides eight. The independent lower residues now attain the order permitted by the generators in all cases. Combining the primary orders in increasing divisibility order gives the invariant factors in the theorem. [Proof for all ranks from nine](rank-eight-third-upper.md#all-ranks-from-nine)

## Recovery on any combination of classes

Given integers $n_C$, ask for the least positive $k$ such that $k\sum_C n_C\chi(g_C)$ can be recovered by one integer combination of target values for every source character $\chi$. Set $n=\sum_C n_C$ and
$$
A_r=\begin{cases}q^2B&r=6,8,\\B&r=7\text{ or }r\ge9.\end{cases}
$$
For each scalar or two-dimensional type $\mu$, sum its signed submodule counts on the inverse-labelled source classes with weights $n_C$. Call the result $w_\mu$. For a scalar $i$ put $D_i=i\oplus i$ and $J_i=J_2(i)$. For $i\ne j$ write $ij=i\oplus j$, and let $H$ range over the degree-two simple types. Define
$$
s_i=w_i+qm w_{D_i},\quad t_{J_i}=w_{J_i}+m w_{D_i},\quad
t_{ij}=w_{ij}+q(w_{D_i}+w_{D_j}),\quad t_H=w_H .
$$
All these counts have short expressions in the Jordan block lengths of the supplied classes. [Block formulas](rank-six-third-classification.md#closed-recovery-test)

Take the lists $Y=(m(t_{J_b}-s_b),(s_i-s_b)_{i\ne b})$ and $Z=(t_\mu-t_{J_b})_{\mu\ne J_b}$, with $\mu$ running over the nonscalar two-dimensional types. Integral recovery holds exactly when $A_r\mid n$, $qM$ divides every entry of $Y$, and $q^2M$ divides every entry of $Z$. In general the least multiplier is
$$
\operatorname{lcm}\left(
\frac{A_r}{\gcd(A_r,n)},\
\frac{qM}{\gcd(qM,Y)},\
\frac{q^2M}{\gcd(q^2M,Z)}
\right).
$$
Here a gcd with a list includes all its entries. Indeed the normalized inverse-class indicator pairs with $\chi$ to give $\chi(g_C)$. Up to a common sign, $n,Y,Z$ are precisely the coordinates of the sum of these indicators in the generating set above. The orders in that basis prove the test. [Coordinate derivation](rank-six-third-classification.md#closed-recovery-test) · [Calculator](tools/rank-six-third-recovery.py)

**Example.** Let $P_j$ denote a simple orbit of degree $j$, and let $a\ne b$ be a scalar. At $q=3$ the four rank-eight classes $P_8$, $P_7\oplus a$, $P_6\oplus J_2(a)$ and $J_8(a)$ each need multiplier 720. Taking their consecutive differences gives multipliers 24, 72 and 1. In rank nine the corresponding four single values need 80, 240, 720 and 720. Their consecutive differences still need 24, 72 and 1. The first class has no scalar or two-dimensional mark. The next two introduce respectively a scalar mark and a Jordan-plane mark, while the last has the same marks as its predecessor.

### The three possible multipliers for a single value

In ranks seven and $r\ge9$, the only single-value multipliers are $B,qB,q^2B$, including when $q$ is a proper prime power. All three occur, on $P_r$, $P_{r-1}\oplus a$ and $P_{r-2}\oplus J_2(a)$ respectively. Here is a way to read the multiplier directly on any class. Form a list of binary entries:

* For each scalar, enter one if its total local dimension is at least two.
* For each pair of distinct scalar labels, enter one if both occur.
* For each degree-two orbit, enter one if it occurs.

If both zero and one occur in the list, the multiplier is $q^2B$. If all entries are zero, it is $qB$ if a scalar occurs and $B$ otherwise. If all entries are one, it is $qB$ if some scalar has precisely two blocks of length one and no further blocks at that label, and $B$ otherwise.

Indeed these entries are the residues of $t_\mu$ modulo $q$ by the block formulas. Unequal residues differ by a unit at $p$. When they are all zero, at most one scalar line occurs and there are no quadratic marks. When they are all one, every $s_i$ equals one modulo $q$. Modulo $q^2$ each $t_{ij}$ and $t_H$ is one, while $t_{J_i}$ is $1+q$ for scalar partition $(1,1)$ and one for all other partitions of size at least two. To see the last assertion, for $k\ge2$ blocks the scalar double count is $1$ at $k=2$ and $1-q$ modulo $q^2$ at $k\ge3$. The Jordan count is $(-q)^{k-1}(1+(-q)+\cdots+(-q)^{\ell-1})$, with $\ell$ the number of blocks of length at least two and an empty sum zero. Substitution into the recovery test gives exactly the three multipliers.

For example, at $q=4$ the all-one case first fits in dimension 20. Use a Jordan plane at each of the five scalar labels and one simple at each of the five degree-two orbits. The multiplier is $B=255$. Replacing the Jordan plane at any one scalar by two scalar lines changes it to $qB=1020$.

## Reproduce the results

Run these commands from the repository root with Python 3.10 or newer and its standard library.

~~~sh
python -B -S test/rank-eight-third-mean.py
python -B -S test/high-rank-third-marks.py
python -B -S test/rank-eight-third-upper.py
python -B -S test/rank-six-third-check.py --rank 8 2
python -B -S test/third-boundary-recovery.py --rank 8 2 3 4
python -B -S test/third-boundary-recovery.py --rank 9 2 3
python -B -S tools/rank-six-third-recovery.py 3 --rank 8 --term 1 8.0:1
python -B -S tools/rank-six-third-recovery.py 3 --rank 9 --term 1 9.0:1
~~~

The first two commands check 398 and 94 Laurent polynomial identities before specialization. The third independently recomputes the rank-eight upper relation using finite rectangles at $q=2,3,4,5,8,9$. The fourth computes a joint image from actual $U_{13}(2)$ columns, covering all 61,998 target types by orbit relabelling. It detects three factors of order 6, five of order 12, and one of order 60, and checks all 1,560 single values and 35 signed combinations.

The source-relation checks take a different route. In rank eight they compare the closed formula on all 1,560, 17,784 and 128,290 source classes at $q=2,3,4$, respectively, together with signed combinations at each field. The final two examples return 720 and 80. The all-rank conclusion follows from the common-generator and marked-coordinate proofs above.
