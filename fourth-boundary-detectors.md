# A free coordinate and quotient maps four ranks before stability

Write $S_r=L_{r,2r}$ for the stable Weil-column lattice and $Q_r^{(k)}=S_r/L_{r,2r-k}$. Put $m=q+1$, $M=q^2-1$, $D=q^2M$. All source types use inverse orbit labels. The signless Weil column is $c_h(g)=(-q)^{\dim\ker(g\otimes h-1)}$. Its group mean on $U_j(q)$ is $M_j(h)=\sum_{i=0}^j(-1)^iN_i(h)$, where $N_i(h)$ is the total signed Hall submodule count in dimension $i$. In particular $N_i(h)=N_{|h|-i}(h)$. [Group mean identity](boundary-all-q.md#mean-detector)

## An integral obstruction on the original character values

Let $W_3(s)=-m^{-1}\sum_a c_a(s)$, summing over the scalar labels. This is the irreducible character on $U_3(q)$ whose lift to $U_4(q)$ vanishes. Define
$$
 W_6(g)=\operatorname{avg}_{s\in U_3(q)} W_3(s)c_g(s)
       =-\frac1m\sum_a M_3(g\oplus a).
$$
The second expression only requires Hall counts through dimension three. The first is the character of the $W_3$-multiplicity space in the Weil representation for $U_3(q)\times U_6(q)$: the Weil sign is positive and $W_3$ is real. Thus $W_6$ is a character with rational values, which are integers. The map $F\mapsto\operatorname{avg}_{g\in U_6(q)}W_6(g)F(g)$ is integer-valued on $S_6$: every generating column indexed by a target element is the value of a generalized character after taking this multiplicity space, and its rationality follows from the formula. [The missing rank-three character](rank-three-second.md#the-missing-character-and-earlier-work)

**Proposition.** This map sends $L_{6,8}$ to zero and induces a surjection $Q_6^{(4)}\to\mathbb Z$. In particular, for every prime power $q$ a single length-two block $J_2(P)$ on a cubic orbit has a character value that cannot be recovered with any positive multiplier.

For a target $h$ of dimension eight, expand the two group means. The inner mean on $U_6(q)$ is $M_6(s\oplus h)$ with $|s|+|h|=11$. Since $N_5=N_6$, this equals $M_4(s\oplus h)$. Interchanging the means again gives the pairing of $c_h$ with the lift of $W_3$ on $U_4(q)$, hence zero. For the claimed class, $M_3(J_2(P)\oplus a)=1-1-1=-1$ for every $a$; there is exactly one cubic submodule. The map therefore takes the value one on the normalized indicator of that class. For an arbitrary collection of classes a necessary condition for recovery with **any** positive multiplier is
$$
 \sum_C n_C W_6(g_C^{-1})=0.
$$

One can also take a stable column for a unit in this free direction. For $P$ simple cubic the mean $M_6(s\oplus P)$ uses every submodule dimension. If $s\ne P$ has weight three, the separate cubic factor contributes $1+(-1)^3=0$. At $s=P$ the mean is $1-(1+(-q)^3)+1=q^3+1$, the order of its centralizer. Thus the free coordinate on $c_P$ is $W_3(P)=-1$.

For direct computation let $\lambda$ be the matching type of $g$. Then
$$
 W_6(g)=-N_1(\lambda)+\sum_{|\tau|=2}B_{\lambda\tau}N_1(\tau)
             +\sum_{|\tau|=3}B_{\lambda\tau}(1-N_1(\tau)).
$$
Indeed expand $c_g$ in the injection basis and multiply by $c_a=1+I_a$ in the rank-three mean. An injection of weight $j$ has mean $(-1)^j$ for $j\le3$. In the product with $I_a$ the zero-intersection term cancels this mean when $j\le2$, while the one-dimensional intersection contributes $(-1)^j B_{\tau a}(-m)$. At $j=3$ the zero-intersection term in the product exceeds the source dimension. Summation over $a$ with weight $-1/m$ gives the displayed expression. [Intersection identity](high-rank-third-marks.md#the-weighted-group-mean)

**Irreducibility.** Write $c(\rho)$ for a centralizer order, and write $\alpha_\tau=-1,N_1(\tau),1-N_1(\tau)$ at weights one, two, three, respectively. In rank six the intersection identity for any two such types has no dimension cutoff. It gives
$$
 \|W_6\|^2=\sum_{|\rho|\le3}c(\rho)T_\rho^2,\qquad
 T_\rho=\sum_{1\le|\tau|\le3}\alpha_\tau B_{\tau\rho}/c(\tau).
$$
Here $T_\varnothing=-1+1+0=0$, since the mean of $N_1$ is one at every positive rank. For a scalar $a$, the contributions are $-1/m$, the rank-two mean of $N_1 B_{\cdot a}$, and $1/m$ minus the same mean at rank three. Those two means agree by the intersection identity. For $|\rho|=2$ the contributions after weight one are $N_1(\rho)/c(\rho)$ and $-N_1(\rho)/c(\rho)$: on $U_3$, the means of $B_{\cdot\rho}$ and $N_1 B_{\cdot\rho}$ are $1/c(\rho)$ and $(1+N_1(\rho))/c(\rho)$, respectively. In weight three only the diagonal remains, giving $T_\rho=-W_3(\rho)/c(\rho)$. Thus $\|W_6\|^2=\|W_3\|^2=1$ and the multiplicity space above is irreducible. At the identity, writing $G(n,j)$ for the Gaussian coefficient and $[j]_X=G(j,1)$, the flag formula gives its degree
$$
 -G(6,1)+G(6,2)[2]_X+G(6,3)(1-[3]_X)
 =q^4(q-1)^2(q^2+1)(q^3-1),\qquad X=-q .
$$

Run the [direct check](test/rank-six-fourth-free.py) from the repository root:

~~~sh
python -B -S test/rank-six-fourth-free.py 2 3 4
~~~

It compares the flag formula to the rank-three group average on 324, 1,888 and 7,900 actual source classes respectively. The resulting integral functional vanishes on all 1,560, 17,784 and 128,290 boundary target classes, checked as 224, 407 and 431 column representatives under simultaneous orbit relabelling.

## Identification with the cuspidal unipotent character

**For every prime power $q$, $W_6$ is the unipotent character indexed by $(3,2,1)$.** Write $H_j$ for the trivial character of $U_j(q)$ and use the signed Hall product for juxtaposition. Multiplication by $H_{6-j}$ sums a function over the signed $j$-dimensional submodule types. Thus the preceding flag formula reads
$$
 W_6=-H_5H_1+H_4H_1^2+H_3^2-H_3H_2H_1 .
$$
The unitary characteristic map converts this product into ordinary multiplication of symmetric functions. In the alphabet of the trivial dual orbit it sends $H_j$ to the elementary symmetric function $e_j=s_{(1^j)}$. Indeed $H_j$ is unipotent of degree one, and in Thiem and Vinroot's partition convention the defining-characteristic part of the unipotent degree at $\lambda$ is $q^{n(\lambda')}$, where $n(\lambda)=\sum_i(i-1)\lambda_i$. Degree one forces $\lambda=(1^j)$, for which the Schur sign is positive. [Thiem and Vinroot, Corollaries 4.1–4.3 and Theorem 5.1](https://www.math.wm.edu/~vinroot/charunitary.pdf#page=12)

The dual Jacobi–Trudi determinant for the self-transpose partition $(3,2,1)$ is $e_3e_2e_1-e_3^2-e_4e_1^2+e_5e_1$. Hence the image of $W_6$ equals $-s_{(3,2,1)}$. This is exactly the sign for its genuine character, since $\lfloor6/2\rfloor+n(3,2,1)=7$. The staircase labels the unique cuspidal unipotent character. Adams and Moy's first-occurrence theorem on the two unitary Witt towers gives dimensions three and ten for this character. In particular eight precedes its first occurrence in the even tower. The [Gram calculation](fourth-boundary-rational.md) determines the dimension of the entire kernel at eight. [Staircase labels](https://pure.mpg.de/rest/items/item_3262036_2/component/file_3262038/content#page=11) · [Adams and Moy](https://doi.org/10.2307/2154558) · [Ma, Qiu and Zou, §§1.3–1.4 and 5.5](https://arxiv.org/html/2208.00431#S5.SS5)

## Removing a simple submodule

Let $A,B$ be distinct simple orbit labels of the same degree $d$. There is an integral **surjection**
$$
 H_{A,B}:Q_r^{(k)}\longrightarrow Q_{r-d}^{(k-d)},\qquad 1\le d<k,\quad r>d .
$$
Here the formula is used with nonnegative target ranks $2r-k\ge d$. On $c_h$ the map sums $c_{h/U}$ over simple submodules $U$ at $A$ and subtracts the corresponding sum at $B$, using signed Hall counts. On $I_\lambda$ it performs the same operation with injection functions. Indeed apply the extension average $D_A$ and subtract $D_B$, then divide by the common signed automorphism count $(-q)^d-1$. Only the empty and full submodules of a simple label occur in the extension identity. The empty contribution cancels. The resulting rational map on actual functions is integral on every stable generator. Removing dimension $d$ from the target $2r-k$ leaves exactly $2(r-d)-(k-d)$. [Extension average](rank-five-second-detectors.md#averaging-over-extensions-by-a-simple-module) · [General kernel identity](rank-five-third-detectors.md#pure-removal-of-a-submodule-of-weight-two)

For integral surjectivity, fix a target type $\gamma$ of weight at most $r-d$. Extend a longest block at $A$ by one box, creating a line there if that orbit is absent. The new type has a unique longest block at $A$. Exactly one simple submodule shortens this longest block: the line of greatest height. Its Hall coefficient is one before and after specialization. Every other removal at $A$ or $B$ leaves a longer block at $A$ than $\gamma$ had. Induct downwards on that longest length among the targets of weight $|\gamma|$. This expresses $c_\gamma$ integrally in the image. These columns generate the stable lattice on $U_{r-d}(q)$.

In particular $Q_r^{(4)}$ surjects onto the fully classified third boundary $Q_{r-1}^{(3)}$ for every $r\ge6$. A regular scalar block $J_6(a)$ with $A=a$ and $B\ne a$ maps on normalized indicators to the negative of the normalized $J_5(a)$ indicator. Thus any multiplier recovering the first value must be divisible by $q^2M(q^4-1)$. [The rank-five multiplier](rank-five-third-classification.md) · [Higher third boundaries](high-rank-third.md)

## Independent directions in rank six

Let $k_2=(q-2)(q+1)/2$ and $k_3=(q^3-q)/3$ be the numbers of simple quadratic and cubic orbits. There is a simultaneous surjection
$$
 Q_6^{(4)}\longrightarrow
 \mathbb Z\oplus Q_5^{(3)}
 \oplus(\mathbb Z/D)^{q\max(k_2-1,0)}
 \oplus(\mathbb Z/(qM))^{k_3-1}.
$$
Use the free coordinate and remove the difference of two fixed scalar labels $a,b$ into $Q_5^{(3)}$. For each quadratic orbit $K$ other than a base $K_0$, remove $K-K_0$ into $Q_4^{(2)}$. That quotient has a basis over $\mathbb Z/D$ given by a common weight-two column $x$ and the single Jordan-block columns $c_{J_3(i)}$ at all scalars $i\ne b$. Project to $x$ and the $m-2$ coordinates $i\ne a,b$. For every cubic orbit $P$ other than a base $P_0$, remove $P-P_0$ into $Q_3^{(1)}=\mathbb Z/(qM)$, where a weight-two column gives one. [Rank-four second boundary](rank-four-second.md) · [Rank-three first boundary](rank-three-all-q.md)

First assign the full rank-five coordinate by surjectivity. Choose a scalar $c$ different from $a,b$. For a nonbase quadratic $K$, the columns with targets $K\oplus J_2(c)$ and $K\oplus J_3(i)$ ($i\ne a,b$) correct precisely its indicated coordinates, without changing the scalar removal or any cubic removal. Similarly $P\oplus J_2(c)$ corrects the coordinate of the nonbase cubic $P$. Finally $c_{P_0}$ adjusts the free coordinate by a unit. Its scalar and quadratic removals vanish, and its cubic removals are multiples of the empty column, which is zero in $Q_3^{(1)}$. All choices exist at $q=2$, where the quadratic family is empty. This proves independence of all these directions.
