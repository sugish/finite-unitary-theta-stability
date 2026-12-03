# The integral boundary for finite unitary groups over arbitrary finite fields

Let $q$ be a prime power, $G_j=U_j(q)$ the full isometry group of a nondegenerate Hermitian space over $\mathbb F_{q^2}$, and $G_0=1$. On $G_r$ let $L_{r,n}(q)$ be the integer span of the columns

$$
c_h(g)=(-q)^{\dim_{\mathbb F_{q^2}}\ker(g\otimes h-1)},\qquad h\in G_n .
$$

The actual Weil kernel has the constant column sign $(-1)^{rn}$, so gives the same lattice. Put $S_r=\sum_{n\ge0}L_{r,n}(q)$. This note proves the stable-lattice, congruence and rank-two identities used in computing $S_r/L_{r,2r-1}(q)$. [Guralnick–Larsen–Tiep, published equation (1.1) and Theorem 1.1](https://doi.org/10.1017/fmp.2019.9)

## Boundary theorem

For every prime power $q$ and every $r\in\{2\}\cup\{5,6,\ldots\}$,

$$
Q_r(q)=L_{r,2r}(q)/L_{r,2r-1}(q)\simeq\mathbb Z/(q^2-1)\mathbb Z .
$$

Any column of target rank $r-1$ represents the same generator $x$. The normalized indicator $z_C=|C_{G_r}(g_C)|\mathbf1_C$ of each source class represents $(-1)^{r+1}x$. Proposition 1 identifies the numerator, Proposition 2 detects the order from below, and Lemma 3 supplies the annihilating relation. The two proofs establish generation and the images of all the indicators. [Proof for rank two](rank-two-all-q.md) · [Proof for every rank at least five](high-rank-all-q.md)

**Recovery criterion.** Let $a_C$ be integers indexed by the source classes, and fix $n=2r-1$ in the ranks of the theorem. The following identity holds for every ordinary complex character $\chi$ of $G_r$ with a single choice of integers $b_H$ indexed by target classes if and only if $q^2-1$ divides $\sum_C a_C$:

$$
\sum_C a_C\chi(g_C)=\sum_H b_H(\Theta_{r,n}\chi)(h_H).
$$

Indeed, pairing $z_{C^{-1}}$ against $\overline\chi$ by group average gives $\chi(g_C)$, while the actual Weil columns give the lifted values by the multiplicity formula. Equality for all $\chi$ is equivalent to equality of the underlying class functions since the irreducible characters span that space. Thus recovery is equivalent to membership of $\sum_C a_C z_{C^{-1}}$ in the boundary lattice. Its class is $(-1)^{r+1}(\sum_Ca_C)x$, which gives the criterion. [Weil kernel and character pairing](paper/integral-unitary-recovery.tex)

## Stable lattice

**Proposition 1.** For every $r\ge2$ and $n\ge2r$,

$$
L_{r,n}(q)=S_r=\sum_{j=0}^r L_{r,j}(q).
$$

In particular $Q_r(q)=L_{r,2r}(q)/L_{r,2r-1}(q)$ is the quotient of two lattices of actual Weil columns.

**Proof.** Index target classes by their partitions $\mu_O$ on the orbits $O$ of $a\mapsto a^{-q}$ on the nonzero elements of an algebraic closure. Write $d_O=|O|$ and $|\mu|=\sum_O d_O|\mu_O|$. Use inverse labels for the source, so $\nu_O$ is its partition at $O^{-1}$. The unitary class parametrization gives all types of the prescribed weight. Write $X_O=(-q)^{d_O}$. At matching eigenvalues the fixed tensors are intertwiners between Jordan blocks, with dimension the minimum of their lengths. Thus $c_\mu(\nu)$ is the product of $H_{\mu_O,\nu_O}(X_O)$, where $H_{\lambda,\sigma}(X)=X^{\sum_{i,j}\min(\lambda_i,\sigma_j)}$. [Wall, conjugacy classification](https://doi.org/10.1017/S1446788700027622) · [Thiem–Vinroot, §3](https://www.math.wm.edu/~vinroot/charunitary.pdf)

At a positive prime power $X$, use nilpotent modules over $\mathbb F_X[t]$. Let $B_{\lambda\tau}(X)$ count submodules of type $\tau$ in type $\lambda$, equivalently kernels with quotient type $\tau$ by duality. The subgroup formula gives an integer polynomial with $B_{\lambda\lambda}=1$. Let $I_{\tau,\sigma}$ count injections of type $\tau$ into type $\sigma$. Counting homomorphisms by their kernel gives $H_{\lambda,\sigma}=\sum_{\tau\subseteq\lambda} B_{\lambda\tau}I_{\tau,\sigma}$. Unitriangular inversion defines $I$ over $\mathbb Z[X]$. It vanishes for $\tau\not\subseteq\sigma$, since it does so at every positive prime power. These identities therefore specialize also at the signed parameters $X_O$. [Subgroup formula and triangular inversion](proof.md#reduction-by-the-type-of-the-image)

Write $B_{\mu\tau}$ and $I_\tau(\nu)$ for the corresponding products over the orbits. In $c_\mu=\sum_\tau B_{\mu\tau}I_\tau$ the terms of weight $|\tau|>r$ vanish on $G_r$. Conversely, $I_\tau$ is an integral combination of columns of weights at most $|\tau|$. This proves the second equality in the proposition.

For every $d\ge3$ there is an orbit of length $d$. A primitive root of unity of order $q^d-(-1)^d$ is fixed by the $d$th iterate and no earlier positive iterate, by $0<|(-q)^i-1|<q^d-(-1)^d$ for $1\le i<d$. The same argument works for $d=2$ when $q>2$. A simple type on an orbit longer than the source rank has column $1$. Appending it to a target preserves its column since direct sum gives pointwise multiplication of columns. This places all columns of weights at most $r$ in $L_{r,n}(q)$ for $n>2r$, and all columns of weights below $r$ in $L_{r,2r}(q)$.

At $n=2r$, choose an orbit of length $r$ whenever such an orbit exists. Its simple type $P$ has $c_P-1$ supported on the one matching source class $C$. The target with partition $(2)$ on this orbit has weight $2r$ and the same column as $P$, as the matching source has partition $(1)$. Hence $c_P-1\in L_{r,2r}(q)$. For any weight-$r$ type $h$, the pointwise identity

$$
c_h=c_{h\oplus P}-c_h(C)(c_P-1)
$$

puts $c_h$ in the same lattice. The remaining endpoint is $r=q=2$. There every eigenvalue orbit of length at most two is a scalar. With $u_a=c_{J_1(a)}$ and $v_a=c_{J_2(a)}$, both $u_a$ and $1$ can be padded to rank four, $v_a=c_{J_4(a)}$, and $v_av_b$ is a rank-four column. The functions $v_a,u_a$ differ only on $J_2(a^{-1})$, where they equal $4,-2$, respectively. Consequently $u_a^2=v_a^2-2(v_a-u_a)$ and $u_a u_b=v_av_b-(v_a-u_a)-(v_b-u_b)$ for $a\ne b$. These are all remaining weight-two columns. This proves the endpoint and the proposition. $\square$

## Mean detector

**Proposition 2.** Set $m=q^2-1$. For $r\ge2$ the following homomorphism on $S_r$, with both averages ordinary group averages, vanishes on $L_{r,2r-1}(q)$ and takes the value $1\bmod m$ on every weight-$(r-1)$ column:

$$
\Phi(f)=(-1)^{r-1}\left(\operatorname{avg}_{g\in G_r} f(g)
-\operatorname{avg}_{g\in G_{r-2}} f(g\oplus 1_{G_2})\right)\pmod m .
$$

Here $1_{G_2}$ is the identity element on a Hermitian plane. In particular $\Phi$ gives a surjection $Q_r(q)\twoheadrightarrow\mathbb Z/m\mathbb Z$.

**Proof.** For a target of type $h$ and weight $n$, set $N_i(h)=\sum_{|\tau|=i} B_{h\tau}$, with $N_i=0$ outside $[0,n]$. Submodule duality gives $N_i=N_{n-i}$: locally the sums counting submodules of complementary lengths agree as polynomials, and multiplication of their generating polynomials preserves the symmetry with degrees weighted by $d_O$.

We prove the signed mean formula for the column on a source of rank $j$:

$$
M_j(h)=\sum_{i=0}^j (-1)^i N_i(h).
$$

For a local partition $\sigma$ let $a_\sigma(X)=I_{\sigma,\sigma}(X)$. The signed unitary centralizer formula gives $a_\nu=\prod_O a_{\nu_O}(X_O)=(-1)^{|\nu|}|C_{G_{|\nu|}}(g_\nu)|$, using inverse source labels. In particular, at weight $r$ the function $I_\tau$ is $(-1)^r$ times the centralizer-weighted indicator of its matching source class. [Thiem–Vinroot, Proposition 3.1(b)](https://www.math.wm.edu/~vinroot/charunitary.pdf#page=6)

For one orbit, if $s=|\tau|$ and $k\ge0$, then

$$
\sum_{|\sigma|=s+k}\frac{I_{\tau,\sigma}(X)}{a_\sigma(X)}
=\sum_{|\beta|=k}\frac1{a_\beta(X)}.
$$

Indeed, at a positive prime power $X$, fix a nilpotent operator of type $\tau$ on an $s$-space. Count pairs of a linear injection into an $(s+k)$-space and an intertwining nilpotent operator there, dividing by $|\mathrm{GL}_{s+k}(X)|$. Sorting by the ambient type gives the left side. Each injection admits a quotient operator of any nilpotent type and $X^{sk}$ lifts for a fixed quotient operator. There are $|\mathrm{GL}_{s+k}(X)|/(X^{sk}|\mathrm{GL}_k(X)|)$ injections, which gives the right side. This is a rational-function identity. The denominators remain nonzero at $X_O$ by the automorphism formula. Taking the weight-$j$ coefficient of the product of these identities over the orbits gives, for $j\ge|\tau|$,

$$
\sum_{|\nu|=j} I_\tau(\nu)/a_\nu
=\sum_{|\beta|=j-|\tau|}1/a_\beta=(-1)^{j-|\tau|}.
$$

Only finitely many orbits contribute to that coefficient. The last step is the class equation. Multiplying by $(-1)^j$ gives $\operatorname{avg}_{G_j} I_\tau=(-1)^{|\tau|}$, and the average is zero for $|\tau|>j$. The triangular expansion now gives the claimed formula for $M_j$.

On $c_h$ the second average defining $\Phi$ is $q^{2\dim\ker(h-1)}M_{r-2}(h)$ by direct sum. Thus both averages are integral on $S_r$. The factor is $1\bmod m$, so

$$
\Phi(c_h)=N_{r-1}(h)-N_r(h)\pmod m .
$$

At weight $2r-1$ the two terms agree by symmetry. At weight $r-1$ they are $1$ and $0$. This proves the assertion, including $r=2$, for which $G_{r-2}=G_0$. $\square$

## Rank-two identity

**Lemma 3.** Let $A=\mu_{q+1}$ be the scalar orbits, and let $\mathcal T$ consist of all weight-two types except the scalars $J_1(a)\oplus J_1(a)$. On a source of rank two, with $I_\varnothing=1$,

$$
(q^2-1)I_\varnothing-\sum_{a\in A}I_{J_1(a)}
=\sum_{\beta\in\mathcal T} I_\beta,\qquad |\mathcal T|=q(q+1).
$$

**Proof.** The source labels in the table are inverse labels. Write $P$ for a simple type on a length-two orbit. A length-two orbit consists of a pair from the $q^2-1$ fixed points of the second iterate after excluding the $q+1$ fixed points of the first.

| Source type | Number | $\sum_a I_{J_1(a)}$ | $\sum_{\beta\in\mathcal T} I_\beta$ |
|---|---:|---:|---:|
| $J_2(a)$ | $q+1$ | $-(q+1)$ | $q(q+1)$ |
| $J_1(a)\oplus J_1(a)$ | $q+1$ | $q^2-1$ | $0$ |
| $J_1(a)\oplus J_1(b)$, $a\ne b$ unordered | $q(q+1)/2$ | $-2(q+1)$ | $(q+1)^2$ |
| $P$ | $(q-2)(q+1)/2$ | $0$ | $q^2-1$ |

For the third column use $I_{J_1(a)}=c_{J_1(a)}-1$. A top-weight injection in the last column vanishes off its matching type and there has the centralizer order by the formula in Proposition 2. For the three nonscalar types these orders are respectively $(-q)((-q)-1)$, $((-q)-1)^2$, and $q^2-1$. Each row gives the stated identity. The $P$ row is empty when $q=2$. $\square$
