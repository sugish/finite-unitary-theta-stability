# An individual cubic mark in the defining characteristic

Let $q=p^f$, $X=-q$, $Q=L_{6,12}/L_{6,8}$ and fix any simple cubic orbit $P$. In the [marked presentation](fourth-boundary-presentation.md) the assignment $t_P\mapsto1$ and all other generators $\mapsto0$ defines a homomorphism $Q\to\mathbb Z/q$. On a normalized rank-six indicator of matching type $\lambda$ it has value $-B_{\lambda P}$, with $B_{\lambda P}=(({-q})^{3a_P}-1)/(({-q})^3-1)$ for $a_P$ blocks at $P$. Thus integral recovery of $\sum n_\lambda\chi(g_\lambda)$ requires $\sum_{\lambda:\,a_P>0}n_\lambda\equiv0\pmod q$ for **each** cubic orbit.

One such coordinate supplies an additional independent $\mathbb Z/q$ in the [simultaneous lower bound](rank-six-fourth-split-primes.md#why-all-projections-are-independent), including its final local coordinate at $p$. In particular, putting $m=q+1$ and writing $k_3$ for the number of conjugacy classes of $U_3(q)$ gives a surjection from the $p$-primary torsion onto
$$
(\mathbb Z/q)^{k_3-m^2}\oplus(\mathbb Z/q^2)^{m^2}.
$$
This proves that at least $k_3$ cyclic factors have order divisible by $q$ for every prime power. Moreover, if $n_3=(q^3-q)/3$ is the number of cubic orbits, $n_3-1$ factors of order **exactly** $q$ split off the defining-characteristic torsion. For two distinct cubic orbits $P,R$, the character-value difference on their length-two Jordan classes $J_2(P),J_2(R)$ has exact uniform recovery multiplier $q(q^2-1)$.

## Lifting a small mean to rank six

For a target $h$ let $s_O$ be the total number of boxes at orbit $O$, whose degree is $d_O$. Write $N_j(h)$ for its total signed submodule count of dimension $j$. Its column mean in rank $j$ is $M_j(h)=\sum_{i=0}^j(-1)^iN_i(h)$. Modulo $q$ the local submodule series at $O$ is $1+u+\cdots+u^{s_O}$, where $u=(-T)^{d_O}$. Indeed the subgroup formula evaluated at local parameter zero has precisely one nonzero term in each size: its conjugate partition fills successive columns of the ambient diagram and may partly fill the last. Its coefficient is one. Using the orbit identity $\prod_O(1-t^{d_O})^{-1}=(1+t)/(1-qt)$ gives
$$
 M_j(h)\equiv[T^j]\prod_O\bigl(1-(-T)^{d_O(s_O+1)}\bigr)\pmod q .
$$
The factor left after the orbit product is $1/(1+qT)$, which is one modulo $q$. [Subgroup formula](rank-five-third-local-mark.md#a-local-laurent-identity) · [Orbit identity](rank-six-third-upper.md#the-regular-target-and-its-degree-three-variation)

For $j=1,3$ each coefficient is a sum of signed products of conditions $s_O=k_O-1$ on distinct orbits with $\sum_Od_Ok_O=j$. Every such product is realized modulo $q$ by a rational linear combination of actual rank-six evaluations that is $p$-integral on the stable lattice. Write $F_\alpha$ for evaluation on the indicated local Jordan partition. Products in different orbits below mean evaluation on their direct sum, extended linearly.

* The condition $s_O=0$ is realized by a single block of any positive length at $O$. The column value is one on an absent orbit and divisible by $q$ on a present orbit.
* The condition $s_a=1$ at a scalar $a$ is realized by $(F_{(N)}-F_{(N-1,1)})/X$ for $N\ge2$. The numerator is zero on the empty target, is $X-X^2$ at size one, and both exponents are at least two at larger sizes.
* The condition $s_a=2$ at a scalar is realized in dimension six by
$$
 X^{-3}\bigl(XF_{(6)}-(1+X)F_{(4,2)}+F_{(4,1,1)}\bigr).
$$
The numerator vanishes at sizes zero and one. At size at least two the exponents of the latter two evaluations are at least four. The exponent for $(6)$ equals two at size two and is at least three at larger sizes. This proves both integrality and the required residue, including for arbitrarily large targets.

For $j=1$ use dimension six at the scalar. For $j=3$, a cubic orbit alone uses a length-two block; a quadratic orbit and a scalar use local dimensions two and four. Two scalar labels contributing $2+1$ use dimensions five and one. Three scalar labels contributing $1+1+1$ use dimensions four, one and one. The remaining case is the single scalar with $s_a=2$. This exhausts the coefficient. Subtracting the two lifted means gives a functional $E$ on actual rank-six functions, $p$-integral on stable columns and satisfying $E(c_h)\equiv M_3(h)-M_1(h)=N_2(h)-N_3(h)\pmod q$ for all targets.

## Pure cubic removal

Let $\psi_3$ be the [rank-three first-boundary coordinate](rank-three-all-q.md#detecting-both-factors) reduced modulo $q$. It takes $c_h$ to $N_2(h)-N_3(h)$. Write $e_P=X^3-1$, a $p$-unit. The [extension average](rank-five-third-detectors.md#pure-removal-of-a-submodule-of-weight-two) with kernel $P$ satisfies
$$
 D_P c_h=c_h+ e_P\sum_{U\text{ of type }P}c_{h/U}
$$
on rank three, where the sum includes the signed Hall multiplicities. The same identity holds for injections. Consequently $(\psi_3D_P-E)/e_P$ on the stable lattice is the pure-removal functional on columns modulo $q$. A boundary target of weight eight gives quotients of weight five, where $\psi_3$ vanishes. On injections it has values $B_{\lambda P}$ at weight five, $-B_{\lambda P}$ at weight six, and zero below. These are exactly the stated values in the presentation. On the top indicator $B_{\lambda P}\equiv1$ for $a_P>0$ and zero otherwise.

## Independence of the other coordinates

Use the primitive lattice $A_3$ of arrays orthogonal to every smaller mark in the [pure-removal construction](rank-six-fourth-split-primes.md#pure-submodule-removal). For rank-three types $\nu$ set
$$
 F(\nu)=1-2N_1(\nu)+\sum_{|\mu|=2}B_{\nu\mu}N_1(\mu),
 \qquad w_\nu=\frac{c_P}{c_\nu}F(\nu).
$$
Here $c_\nu$ is the positive centralizer order. Since $N_1=N_2$ in dimension three, $F$ is the negative of the submodule-poset Möbius value from zero to the whole module. Its alternating chain count uses all proper submodules and all proper flags. Orbit products and Hall specialization preserve this identity. Locally the Möbius value vanishes on nonsemisimple types. On $k$ simple summands at an orbit of degree $d$ it is $(-1)^k(X^d)^{\binom k2}$. For completeness, at positive field size this is the elementary subspace formula from the Gaussian binomial theorem. For a nonsemisimple module all semisimple submodules lie in the nonzero proper socle; the sum of their Möbius values is zero, proving the vanishing by induction. The chain-count identity specializes to the signed parameter.

On semisimple $\nu$, its Möbius value has exactly the $p$-valuation of $c_\nu$ by the centralizer formula. Hence $w$ is $p$-integral and $w_P=1$. Since $F$ is a combination of smaller marks, $\sum v_\nu w_\nu=0$ for all $v\in A_3$. Thus the $t_\nu$ coordinates realize the extra residue at $P$ independently even after prescribing all the $A_3$ residues. All lower-weight adjustments in the joint bound preserve this value. In particular $P'\oplus a$ leaves a target of weight one after cubic removal, $c_{P'}$ leaves an empty target, and a weight-two target has no cubic submodule. This also covers the sum $\sum_a c_{P'\oplus a}$ used for the extra local projection. The independent primitive free coordinate in that construction allows the finite projections to be realized on the torsion.

## Exact summands of order q

Put $M=q^2-1$. There is an integral relation $\sum a_\mu I_\mu=0$ on rank three with all $\mu$ supported on scalar and quadratic orbits, and
$$
 \sum_{|\mu|=2}a_\mu-\sum_{|\mu|=3}a_\mu=qM .
$$
Explicitly, apply the transfer $qT$ with a fixed scalar kernel to the rank-two identity $M I_\varnothing-\sum_a I_a-\sum_{\sigma\in\mathcal T} I_\sigma=0$, where $\mathcal T$ consists of the $qm$ nonscalar plane types. Each transferred term is homogeneous one rank higher, with integer coefficient sum $q$. If the chosen scalar is absent the sole coefficient is $q$; if present there are two terms of coefficients $q+1,-1$. The difference of the displayed weight sums is therefore $-qm+q^2m=qM$. These transfer identities use no cubic orbits and apply also at $q=2$. [Transfer proof and coefficients](rank-three-all-q.md#lifting-the-rank-two-identity)

For distinct cubic simples $P,R$, the function $(I_P-I_R)\sum a_\mu I_\mu$ vanishes on rank six. When neither orbit is present its first factor is zero. When one is present, remove a simple constituent at that orbit. The residual type has rank three and gives the same evaluations of every $I_\mu$ in the relation, since $\mu$ omits both cubic orbits. Disjoint supports give $I_P I_\mu=I_{P\oplus\mu}$. In the marked presentation the difference $[I_{P\oplus\mu}]-[I_{R\oplus\mu}]$ is zero for $|\mu|\le1$, equals $t_P-t_R$ for $|\mu|=2$, and equals $-(t_P-t_R)$ for $|\mu|=3$. Indeed the only changed mark is the whole cubic simple. It follows integrally that $qM(t_P-t_R)=0$.

Fix $R$ and localize at $p$. The $n_3-1$ differences $t_P-t_R$ are killed by $q$ and their images under the individual cubic coordinates for $P\ne R$ form the identity matrix over $\mathbb Z/q$. They therefore generate a direct summand $(\mathbb Z/q)^{n_3-1}$ of the torsion, with the indicated coordinates as a retraction.

Over the integers each individual difference has exact order $qM$. If there is a third cubic orbit $S$, the array $v=\mathbf1_P-\mathbf1_S$ lies in $A_3$ because both simple orbits have the same centralizer and only the empty proper submodule. Its pure-removal coordinate modulo $qM$ takes value one on $t_P-t_R$. Fixing $S,R$ gives a diagonal retraction on the $n_3-2$ differences with $P\ne S,R$, which split off integrally. At $q=2$ there are exactly two cubic orbits. The array $\mathbf1_P-\mathbf1_R$ takes value two on their difference, a unit modulo $M=3$, and the individual mark already detects its defining part of order two. Finally, $J_2(P)$ has just one nonempty mark of dimension at most three, namely $P$. Its normalized indicator has class $-x-t_P$. This identifies the order of the difference with the least multiplier for the two original character values.

## A separate exact summand for every cubic orbit

In the $p$-primary torsion, the elements $t_P-u$ over **all** $n_3=(q^3-q)/3$ cubic orbits generate a direct summand $(\mathbb Z/q)^{n_3}$. To prove the absolute upper bound, use the pointwise identity $N_2=N_1$ on rank three. Here $N_j(\lambda)$ counts submodules of dimension $j$ at the signed Hall parameters; duality pairs submodule dimensions one and two. In terms of signed injections this gives the localized relation
$$
 \sum_{|\mu|=2}\frac{q}{c_\mu}I_\mu
       +\frac{q}{m}\sum_i I_i=0,\qquad m=q+1.
$$
Indeed the signed line centralizer is $-m$ and every plane centralizer has positive sign and $p$-part at most $q$. All coefficients therefore belong to $\mathbb Z_{(p)}$.

Multiply by $I_P$ on the rank-six source. On any class carrying a simple constituent at $P$, removing one such constituent leaves exactly rank three and preserves all the marks in this relation, which omit the cubic orbit. Thus the product vanishes also on a class supported entirely at $P$. Products on disjoint orbits are the injections $I_{P\oplus\mu}$ and $I_{P\oplus i}$. Their marked rows are respectively $t_P-u-\sum_i B_{\mu i}v_i$ and $v_i$. The rank-two class equation gives $\sum_\mu 1/c_\mu=1$, and the rank-two mean of $B_{\mu i}$ is $1/m$: the signed injection $I_i=-mB_{\cdot i}$ has mean $-1$. Hence every $v_i$ coefficient cancels and the localized relation reads
$$
                         q(t_P-u)=0 .
$$
This also forces the integral free coordinate of $t_P-u$ to vanish, since its value is an integer and $q$ times that value is zero in $\mathbb Z_{(p)}$. The individual cubic detectors in this note vanish on $u$ and take value $\mathbf1_{P=R}$ on $t_R$. They give a retraction modulo $q$ for all $n_3$ witnesses. When a simple quadratic orbit $H$ exists, $t_P-u$ is itself the class of $I_{P\oplus H}$, since $H$ has no scalar mark. The proof also applies at $q=2$, where there is no such orbit. The [integral orders of pairwise differences](#exact-summands-of-order-q) retain the factor $M$ away from the defining characteristic.

## One additional summand from regular types

The defining-characteristic torsion admits a direct summand $(\mathbb Z/q)^{n_3+1}$. For the extra witness, put one Jordan block of length six at every orbit of degree at most six in a target $K$. On every rank-six source, $c_K=(-q)^6$ is a constant, whose class in the fourth boundary is zero. Its submodules of weight at most six have at most one Jordan block per orbit; call these types regular. Each occurs with coefficient one. The number $R_j$ of regular types in weight $j$ has generating function $(1+s)/(1-qs)$ through degree six, so $R_0=1$, $R_j=mq^{j-1}$ for $j\ge1$. A fixed regular mark of weight $d$ occurs inside exactly $R_{j-d}$ regular types in weight $j$ with coefficient one, by removing its boxes orbit by orbit. A nonregular mark never occurs. [Regular-target count](rank-five-third-presentation.md#the-defining-characteristic-group-in-rank-five)

In the [marked presentation](fourth-boundary-presentation.md#the-six-families-of-coordinates), the coefficient on a regular mark paired at weights $j,j'$ is $R_{j-d}-R_{j'-d}$. Every index $j-d,j'-d$ in the table is at least two, so every coefficient is divisible by $q$. Let $V$ be the integral vector obtained by dividing this entire marked row by $q$. Its class satisfies $qV=0$ over the integers. On each regular triple mark its coefficient is $(R_2-R_3)/q=m(1-q)$, a unit at $p$.

Fix a scalar $a$, a cubic simple $P$, and put $X=-q$, $T=1+X+X^2$. Take an array on the four triple types $J=J_3(a)$, $K_a=J_2(a)\oplus a$, $D=a^{\oplus3}$ and $P$, with
$$
 \left(\frac{v_J}{c_J},\frac{v_{K_a}}{c_{K_a}},
        \frac{v_D}{c_D},\frac{v_P}{c_P}\right)
       =\frac{1}{X^3}(XT,-T,1,-X^3).
$$
All other entries are zero. The array $v$ is $p$-integral: the $p$-parts of $c_J,c_{K_a},c_D$ are $q^2,q^3,q^3$, respectively, and $v_J$ is a unit. It belongs to the localized [pure-removal lattice $A_3$](rank-six-fourth-split-primes.md#pure-submodule-removal). Indeed the plane counts at $J_2(a)$ and $a^{\oplus2}$ on the three scalar types are $(1,X,0)$ and $(0,1,T)$, both orthogonal to $(XT,-T,1)$. Their sum is the line count by $N_2=N_1$; every other nonempty proper mark vanishes. The empty count gives $(X-1)T+1-X^3=0$.

Let $L_v$ be the pure-removal coordinate given by $A_3$ reduced modulo $q$, and $\phi_P$ the individual cubic coordinate above. The functional $L_v-v_P\phi_P$ kills every $t_R-u$. It sees only the three displayed scalar triple marks, of which just $J$ is regular. Therefore it takes the unit $m(1-q)v_J$ on $V$. The individual cubic evaluations of $V$ can be removed by subtracting multiples of $t_R-u$. Together these $q$-annihilated witnesses have an invertible evaluation matrix modulo $q$, giving the claimed splitting.

This splitting is simultaneous with the [quadratic summands](rank-six-fourth-quadratic.md). The new functional is zero on their witnesses, whose marks involve a quadratic orbit. Conversely, $V$ is invariant under every permutation of the quadratic labels, so every quadratic removal difference sends it to zero. At $q=2$ the quadratic family is empty.

The [finite check](test/rank-six-fourth-cubic.py) evaluates the lifted means on columns, the signed flags and Möbius formula, and the rank-six relation for two distinct cubic orbits. Run `python -B -S test/rank-six-fourth-cubic.py 2 3` from the repository root.
