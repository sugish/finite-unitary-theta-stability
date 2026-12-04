# Which character values survive the lift from $U_6(q)$ to $U_8(q)$?

Four ranks before stability, a source value can be lost even over the rationals. At $q=2$, 243 of the 324 single-class evaluations on $U_6(2)$ have infinite order in the recovery quotient. Yet the difference of two such evaluations can be recovered with integer coefficients. The same phenomenon occurs for every prime power $q$.

Write $H=|U_r(q)|$ and $Q_r=L_{r,2r}/L_{r,2r-4}$ for the stable integer lattice of signless Weil columns modulo the columns at the single indicated target. A multiplier works for a combination of source values if one set of integer coefficients recovers the multiplied combination from the lift for **every** ordinary source character. All class parameters below are inverse matching types.

## The missing character

**Theorem.** The free rank of $Q_6$ is exactly one. It is detected by a genuine irreducible character $W_6$ of degree $q^4(q-1)^2(q^2+1)(q^3-1)$. The kernel of the lift on complex class functions is the line spanned by $W_6$. For every $r\ge7$, the fourth-boundary quotient $Q_r$ is finite.

Let $B_{\lambda\tau}$ be the signed Hall count of submodules of type $\tau$ in $\lambda$ and $N_1(\tau)=\sum_a B_{\tau a}$ its total signed scalar-line count. At an orbit of degree $d$ the Hall parameter is $(-q)^d$. For a rank-six inverse class of type $\lambda$ set
$$
 K(\lambda)=-N_1(\lambda)
       +\sum_{|\mu|=2}B_{\lambda\mu}N_1(\mu)
       +\sum_{|\sigma|=3}B_{\lambda\sigma}(1-N_1(\sigma)).
$$
A positive multiplier exists for $\sum_C n_C\chi(g_C)$ **if and only if**
$$
 \sum_C n_C K(\lambda(C))=0 .
$$
Indeed $K$ is the value of $W_6$ on the corresponding normalized indicator under the mean pairing. The character comes from lifting the missing rank-three character to rank six. Complementary dimensions five and six in an eleven-dimensional Hall count show that its pairing with every rank-eight column vanishes. On a length-two block at a cubic orbit its value is one, so it gives a primitive integral obstruction. To prove uniqueness, the top row of the marked presentation expresses every invisible function in terms of injection counts up to dimension three. Their small Gram matrix leaves precisely one parameter in rank six and none in any higher rank. [Construction and degree](fourth-boundary-detectors.md#an-integral-obstruction-on-the-original-character-values) · [Uniqueness and higher ranks](fourth-boundary-rational.md)

**Two lost values with a recoverable difference.** Fix a scalar $a$ and distinct simple degree-five orbits $P,P'$, available at every $q$. On both $a\oplus P$ and $a\oplus P'$ the free coordinate is $-1$. The only nonempty submodule type of weight at most three in either case is the line $a$. The integral presentation therefore identifies their normalized indicators in $Q_6$ and their difference needs multiplier one. For a single degree-six simple orbit the free coordinate is zero; its finite order at $q=2$ is 180. [Integral presentation](fourth-boundary-presentation.md)

The calculator's option `--free-only` applies this rational recovery test directly to the supplied blocks. Its cost at rank six is independent of the number of unoccupied orbit labels. For example, `python -B -S tools/fourth-boundary.py 125 --free-only --term 1 3.0:2` returns free coordinate one without enumerating either group.

The missing $W_6$ is the cuspidal unipotent character indexed by the staircase partition $(3,2,1)$. Its first target dimensions in the two unitary Witt towers are three and ten. Thus eight precedes its classical first occurrence in the even tower. The integral calculation gives a normalized obstruction on class evaluations and determines the multipliers of the combinations that survive. [Identification from its Hall expansion](fourth-boundary-detectors.md#identification-with-the-cuspidal-unipotent-character) · [Adams–Moy](https://doi.org/10.2307/2154558) · [Ma–Qiu–Zou, §5.5](https://arxiv.org/html/2208.00431#S5.SS5)

## Invariant factors for every prime power

The following determinantal formula specifies every finite invariant factor using $q$ and source types alone. It applies to every $r\ge6$. The number of columns carrying the marks is independent of $r$. The formula for rank six uses $1+2(q+1)+(q+1)^2+k_3$ such columns, where $k_3$ is the number of conjugacy types of $U_3(q)$.

Index the rows by types $\lambda$ of weights $0,\ldots,r$. Index $N$ evaluation columns by the weight-$r$ types $\nu$. Form the integer matrix
$$
 E_{\lambda\nu}=(-1)^{|\lambda|} c_\lambda B_{\nu\lambda},
 \qquad c_\lambda=|C_{U_{|\lambda|}(q)}(g_\lambda)|.
$$
The weight-$r$ block is diagonal with nonzero diagonal entries. The orders $c_\lambda$ are the ordinary positive centralizer orders. For an orbit $O$ of degree $d$ with local partition $\alpha$, put $X=(-q)^d$. Its Hall automorphism factor is
$$
 a_\alpha(X)=X^{\sum_j(\alpha'_j)^2}
          \prod_{s\ge1}\prod_{i=1}^{m_s(\alpha)}(1-X^{-i}),
$$
where $m_s$ counts parts of size $s$. The absolute values of these factors multiply to $c_\lambda$. The subgroup count is the product over orbits of $I_\tau(\lambda)/I_\tau(\tau)$ in the local injection notation, taking only the local partitions at that orbit. [Class parameters and centralizers, §3](https://www.math.wm.edu/~vinroot/charunitary.pdf) · [Hall counts and signs](boundary-all-q.md#stable-lattice)

In a second integer matrix $P$ each column is specified by a mark and a pair of weights in the table. Put $+B_{\lambda\tau}$ at the first weight and $-B_{\lambda\tau}$ at the second, and zero elsewhere. An empty mark has count one.

| Mark $\tau$ | Weight pair | Coordinate |
|---|---|---|
| Empty | $r-4,r$ | $x$ |
| Empty | $r-3,r-1$ | $u$ |
| Each scalar $a$ | $r-3,r$ and $r-2,r-1$ | $y_a,v_a$ |
| Each plane type $\mu$ | $r-2,r$ | $z_\mu$ |
| Each three-dimensional type $\sigma$ | $r-1,r$ | $t_\sigma$ |

For $r=6$ delete the $u$ column to obtain $P'$. For $r\ge7$ put $P'=P$. Write $w$ for its number of columns. For $0\le j\le w$ define $D_j$ as follows. Pick any $j$ columns of $P'$, adjoin them to **all** $N$ columns of $E$, and pick any $N+j$ rows. Take the gcd of the absolute determinants over all these choices. In particular $D_0$ is the positive gcd of the maximal minors of $E$.

**Invariant-factor formula.** All $D_j$ are positive. Writing $d_j=D_j/D_{j-1}$ for $1\le j\le w$ gives
$$
 Q_r\simeq\mathbb Z^{\,\mathbf1_{r=6}}\ \oplus\
             \bigoplus_{j=1}^w\mathbb Z/d_j\mathbb Z .
$$
Omit factors $d_j=1$. The remaining list is in divisibility order.

**Recovery formula.** If the free obstruction vanishes, define $z=(-1)^r\sum_C n_C P'_{\lambda(C)}$ using the row of the matching top type. Adjoin the row $(0,z)$ to $(E,P')$. Let $D_w(z)$ be the gcd of its maximal minors. The least positive uniform multiplier is
$$
                       D_w/D_w(z).
$$
In particular the combination itself is integrally recoverable exactly when this ratio is one. At $r\ge7$ the same formula works on every combination.

**Closed formula away from $q(q^2-1)$ in rank six.** Put $C_0=(q^2+1)/\gcd(2,q^2+1)$. The entire torsion subgroup of order coprime to $q(q^2-1)$ is $(\mathbb Z/C_0)^{q+1}$. For a combination with zero free coordinate, let $b_a(g)$ count the Jordan blocks at the scalar $a$ in its matching type. The part of the least multiplier coprime to $q(q^2-1)$ is
$$
 \frac{C_0}{\gcd\!\left(C_0,\ \big(\sum_C n_C(-q)^{b_a(g_C)}\big)_{a\in\mu_{q+1}}\right)} .
$$
This follows because $1-(q+1)B_{\lambda a}=(-q)^{b_a}$. Indeed, for a torsion prime $\ell\nmid q(q^2-1)$ the group order forces $\operatorname{ord}_\ell(-q)$ to belong to $\{3,4,5,6\}$. Orders three, five and six contribute no torsion. At order four the local group has $q+1$ cyclic factors of order $\ell^{v_\ell(q^2+1)}$ with the displayed independent scalar residues. The odd part of $q^2+1$ is $C_0$ since an odd square is one modulo eight. The command `python -B -S tools/fourth-boundary.py 125 --away --term 1 6.0:1` gives 7,813 directly from the class label. [Order-three proof](rank-six-fourth-order-three.md) · [Orders four through six and realization of the residues](rank-six-fourth-large-primes.md)

**Proof.** In the free module on the Hall types let $\mathcal K$ be the integer kernel of evaluation by $E$. Complementarity after marking a submodule makes every boundary row vanish under $P$. For the converse, integral elimination using a simple orbit and padding the largest scalar block in the top weight constructs representatives for every coordinate. It proves $Q_r\simeq W/P(\mathcal K)$ in the free group $W$ on the marked coordinates. This converse includes $r=6,q=2$, where no degree-two orbit exists. At $r=6$ the column $c_{P_3}$ represents $u$ and has free coordinate $-1$. Therefore quotienting by $\mathbb Zu$ gives exactly the torsion summand, presented by $P'(\mathcal K)$. At every other rank the quotient is already finite. [Integral elimination proof](fourth-boundary-presentation.md) · [Free ranks](fourth-boundary-rational.md)

Apply a unimodular row change to $E$ to leave an invertible $N$-row block on top and zeros below. The bottom rows of the change matrix form an integer basis of $\mathcal K$. Apply the same change to $P'$. For any selection of its $j$ columns, the gcd of the indicated minors is invariant under this row change. Each nonzero minor after the change must use all $N$ top rows. Its determinant factors as the top determinant, of absolute value $D_0$, times a $j$-rowed minor of the bottom block. Thus $D_j/D_0$ is the $j$th determinantal divisor of the torsion relation lattice. Its successive ratios give precisely the invariant factors. Adjoining $(0,z)$ quotients the finite group by the cyclic subgroup generated by the requested combination, so the ratio of the two maximal divisors equals its order.

## Evaluation and independent checks

The [calculator](tools/fourth-boundary.py) evaluates the formula without enumerating minors. It uses the diagonal top block of $E$ to express the top coefficients of a relation in terms of the lower ones. The integrality conditions are congruences modulo the top centralizer orders. The same prime-by-prime kernel reduction used at the third boundary then computes the Smith factors and keeps the column operations for recovery. The rational-rank argument over fields of characteristic prime to $|U_r(q)|$ proves that checking its prime divisors suffices. [Kernel reduction](third-boundary.md#the-quotient-and-the-recovery-test)

| $q$ | Finite invariant factors for $U_6(q)\to U_8(q)$, with multiplicities in parentheses |
|---:|---|
| 2 | 2, 6 (2), 12 (16), 24 (2), 360, 720 (2) |
| 3 | 3, 24 (8), 72 (41), 216 (2), 8,640, 51,840 (3) |
| 4 | 4, 60 (20), 240 (79), 960 (5), 81,600, 979,200 (4) |
| 5 | 5, 120 (40), 600 (136), 3,000 (9), 468,000, 9,360,000 (5) |

Each row also has one free summand. For every prime power the torsion has $q^3+2q^2+3q+2$ nontrivial invariant factors and exponent $q^4(q^2-1)(q^4-1)$. The closed classification gives six orders and their multiplicities, and the local recovery tests give the least multiplier on individual combinations. Use the calculator's `--closed` option at rank six. [Six invariant factors and their multiplicities](rank-six-fourth-classification.md) · [Recovery tests](rank-six-fourth-local-recovery.md)

In the defining characteristic there are $q$ simultaneous scalar tests modulo $q^4$. Each detects a normalized indicator with zero free obstruction and with least multiplier divisible by $q^4$. At the other end, the difference of the class values on $J_2(P)$ and $J_2(R)$ for distinct simple cubic orbits has least multiplier exactly $q(q^2-1)$, including both the defining and the coprime parts. [Fourth-power tests and witnesses](rank-six-fourth-characteristic-fourth-power.md) · [Exact cubic multiplier](rank-six-fourth-cubic.md#exact-summands-of-order-q) · [Simultaneous lower bounds](rank-six-fourth-split-primes.md) · [Scalar flags](rank-six-fourth-characteristic.md)

Finiteness from rank seven does not give constant invariant factors. For example, at $q=2$ the exponents of $Q_7$ and $Q_8$ are 360 and 720 respectively. The value on a simple orbit of degree equal to the source rank has multiplier 45 and 720 in these two cases.

At $q=2$ direct elimination of all 30,225 target columns gives the rank-eight factors $3^{[2]},6,12^{[18]},60,120,720$. Of the 1,560 source classes, 348 need multiplier 180, 402 need 360 and 810 need 720. All individual orders and 64 signed combinations agree with a separate source calculation. [Full target replay](test/rank-seven-fourth-target.py) (`--rank 8`)

For every prime power the exponent at rank eight is $q^4(q+1)(q^4-1)$, realized on a simple octic orbit. The multiplier for every single class depends only on two scalar block counts. [Invariant factors and proof](rank-eight-fourth-classification.md#invariant-factors) · [Single-value spectrum and distribution](rank-eight-fourth-single-spectrum.md)

In rank eight the defining-characteristic component has exactly $K-(q^3-q)/3$ cyclic factors, where $K=q^3+2q^2+3q+2$. One has order $q$ and all the others have order divisible by $q^2$. In particular each simple cubic mark drops out of the generator count. The $\binom q2$ triangle congruences modulo $q^3$ have a two-term proof valid at every fourth boundary with source rank at least six. [Rank-eight low layers](rank-eight-fourth-layers.md) · [Uniform triangle proof](fourth-boundary-uniform-triangles.md)

At rank seven the simple septic class has exact multiplier $(q^2-1)(q^4-1)$ for every prime power. Three large targets omitting one orbit each eliminate its defining-characteristic part. Every class in that primary part is killed by $q^3$. [Septic multiplier](rank-seven-fourth-layers.md#a-simple-septic-class-has-no-defining-characteristic-obstruction) · [Cubic upper bound](rank-seven-fourth-upper.md)

At $q=2$ the [target calculation](test/rank-seven-fourth-target.py) first eliminates the Hall expansions of all 7,020 targets in dimension ten. It gives the finite invariant factors $3,6,12^{[16]},24^{[3]},120,360^{[2]}$, where brackets denote multiplicity. Among all 717 rank-seven class values, 18 have least multiplier 45, 99 have least multiplier 180 and 600 have least multiplier 360. Every class and 64 signed combinations agree with the separate calculation using the source presentation.

From the repository root, Python 3.10 or newer with its standard library can reproduce the computations:

~~~sh
python -B -S tools/fourth-boundary.py 2 --term 1 3.0:2
python -B -S tools/fourth-boundary.py 2 --term 1 6.0:1
python -B -S tools/fourth-boundary.py 2 --term 1 1.0:1,5.0:1 --term -1 1.0:1,5.1:1
python -B -S tools/fourth-boundary.py 3
python -B -S tools/fourth-boundary.py 4
python -B -S tools/fourth-boundary.py 5
python -B -S test/rank-six-fourth-columns.py
python -B -S test/rank-six-fourth-hall.py 2
python -B -S test/rank-six-fourth-hall.py 3
python -B -S test/rank-six-fourth-free.py 2 3 4
python -B -S tools/fourth-boundary.py 2 --rank 7 --term 1 7.0:1
python -B -S tools/fourth-boundary.py 2 --rank 8 --term 1 8.0:1
~~~

The first three examples give infinite order, order 180, and order one. The independent calculation at $q=2$ starts from the actual fixed-tensor dimensions on 324 source classes and all 1,560 target classes at rank eight. It checks the stable lattice against the rank-twelve endpoint with 30,225 target classes. Individual evaluation orders are infinite on 243 classes, 180 on 30, 360 on 6, and 720 on 45. [Actual column calculation](test/rank-six-fourth-columns.py)

A separate calculation expands every boundary target in Hall injections and retains its relations directly. At $q=3$ this uses 17,784 targets and 1,888 source classes. It finds 1,044 single-class values of infinite order. Among the others, the orders are 2,880 on 192 classes, 5,760 on 60, 17,280 on 12, 25,920 on 112, and 51,840 on 468. At both $q=2$ and $3$ it compares every individual value and 64 signed combinations with the source formula. The rows for $q=4,5$ above use the source formula. The free-coordinate check separately compares the missing character with the direct rank-three group mean. [Full target Hall calculation](test/rank-six-fourth-hall.py) · [Free-coordinate check](test/rank-six-fourth-free.py)
