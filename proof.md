# Integral recovery of character values from finite unitary theta lifts

Let $`G_r=U_r(2)`$ be the isometry group of a nondegenerate Hermitian space over $`\mathbf F_4`$. We include $`G_0=\{1\}`$. For $`g\in G_r`$ and $`h\in G_s`$ write

```math
 K_{r,s}(g,h)=(-1)^{rs}(-2)^{\dim_{\mathbf F_4}\ker(g\otimes h-1)},\qquad
 (\Theta_{r,s}f)(h)=\frac{1}{|G_r|}\sum_{g\in G_r}\overline{f(g)}K_{r,s}(g,h).
```

This is the tensor product action on the two natural modules. For a character $`f`$ the output is the character of its Weil multiplicity space. Guralnick, Larsen and Tiep give the unitary Weil character in equation (1.1) of the published paper. The tensor product action and multiplicity character are defined in their Theorem 1.1. In rank one the Weil character of $`G_1=C_3`$ has values $`2,-1,-1`$, in agreement with the same formula. Rank zero gives the constant kernel $`1`$. [Guralnick, Larsen and Tiep, equation (1.1) and Theorem 1.1](https://www.cambridge.org/core/services/aop-cambridge-core/content/view/77A6CCCB36F94337FD1DAA7F67B40379/S205050861900009Xa.pdf/character_levels_and_character_bounds.pdf#page=3)

## The integral kernel lattice

For a set $`S`$ of nonnegative target ranks, let $`\mathcal L_r(S)`$ be the integer span, in the group of integer-valued class functions on $`G_r`$, of the columns $`K_{r,s}(\,\cdot\,,h)`$ for $`s\in S`$ and $`h\in G_s`$.

**Theorem.** For every $`r\geq 0`$,

```math
 \mathcal L_r(\mathbf Z_{\geq0})=\mathcal L_r(\{0,\ldots,r\}).
```

This lattice contains $`|C_{G_r}(g)|\,\mathbf{1}_{[g]}`$ for every conjugacy class $`[g]`$. It already equals the single-rank lattice $`\mathcal L_r(\{n\})`$ for every $`r\geq1`$ and $`n\geq 2r`$. For $`r=0`$, every rank gives $`\mathbf Z`$.

### Conjugacy data and the kernel

Use the orbits $`O`$ of $`a\mapsto a^{-2}`$ on $`\overline{\mathbf F}_2^\times`$, write $`d_O=|O|`$, and let $`O^{-1}=\{a^{-1}:a\in O\}`$. Wall's classification identifies a class with a family of partitions $`\lambda_O`$ of total weight $`\sum_O d_O|\lambda_O|=r`$. At an eigenvalue $`a\in O`$, the parts of $`\lambda_O`$ are its Jordan block sizes. An odd-length orbit gives one self-dual orbit under $`a\mapsto a^4`$. An even-length orbit gives a pair of such Frobenius orbits interchanged by $`a\mapsto a^{-2}`$. All partition data of the specified weight occur. [Wall, §2](https://www.cambridge.org/core/journals/journal-of-the-australian-mathematical-society/article/on-the-conjugacy-classes-in-the-unitary-symplectic-and-orthogonal-groups/1C32E66782CEE040AC137340C96DEFF7) · [Fulman, unitary cycle index and Theorem 10](https://dornsife.usc.edu/jason-fulman/wp-content/uploads/sites/224/2023/06/cycle2.pdf#page=14)

Let $`\mu_O`$ be the target type of $`h`$. For the source $`g`$, put $`\nu_O=\lambda_{O^{-1}}(g)`$. For partitions set $`e(\mu,\nu)=\sum_{i,j}\min(\mu_i,\nu_j)`$ and $`H_{\mu,\nu}(X)=X^{e(\mu,\nu)}`$. Then

```math
 (-1)^{rs} K_{r,s}(g,h)
 =\prod_O H_{\mu_O,\nu_O}(X_O),\qquad X_O=(-2)^{d_O}.
```

Indeed, the fixed tensors identify with intertwiners from the inverse transpose of $`g`$ to $`h`$. On two Jordan blocks the intertwiner dimension is zero for different eigenvalues and the minimum of their lengths for equal eigenvalues. Every eigenvalue in an orbit gives the same contribution. The factor $`(-1)^{rs}`$ is constant within a column, so it preserves its integer span.

### Reduction by the type of the image

For a prime $`p`$ and a partition $`\mu`$, write $`A_\mu(p)=\bigoplus_i \mathbf Z/p^{\mu_i}\mathbf Z`$. Let $`B_{\mu\tau}(p)`$ count kernels in $`A_\mu(p)`$ for which the quotient has type $`\tau`$. By duality this also counts subgroups of type $`\tau`$ in $`A_\mu(p)`$. It is zero unless $`\tau`$ is contained in $`\mu`$ as a partition, and $`B_{\mu\mu}=1`$. Birkhoff's enumeration expresses it as an integer polynomial in $`p`$. With primes on partitions denoting conjugation and square brackets denoting Gaussian binomials, one form is

```math
 B_{\mu\tau}(X)=\prod_{i\ge1}
 X^{\tau'_{i+1}(\mu'_i-\tau'_i)}
 \begin{bmatrix}\mu'_i-\tau'_{i+1}\\ \tau'_i-\tau'_{i+1}\end{bmatrix}_{X}
 \quad(\tau\subseteq\mu).
```

See [Birkhoff, *Subgroups of Abelian Groups*](https://academic.oup.com/plms/article-abstract/s2-38/1/385/1496307) and [Carnevale, Schein and Voll, §2.2, equation (2-5)](https://msp.org/ant/2024/18-3/ant-v18-n3-p04-s.pdf).

Let $`I_{\tau,\nu}(p)`$ count injections $`A_\tau(p)\hookrightarrow A_\nu(p)`$. Counting homomorphisms by their kernels gives

```math
 H_{\mu,\nu}(p)=\sum_{\tau\subseteq\mu} B_{\mu\tau}(p)\, I_{\tau,\nu}(p).
```

The diagonal coefficient is $`1`$. Recursion on $`|\mu|`$ defines $`I_{\mu,\nu}(X)`$ as an integer polynomial and expresses it as an integer-polynomial combination of $`H_{\sigma,\nu}(X)`$ with $`\sigma\subseteq\mu`$. These coefficients are independent of $`\nu`$. All identities hold at every prime and hence hold as polynomial identities. In particular $`I_{\tau,\nu}`$ is identically zero when $`\tau\not\subseteq\nu`$. This argument permits evaluation at negative integers $`X_O`$.

Expand the product over orbits of the displayed homomorphism identity. In each term with image type $`\tau=(\tau_O)`$ and weight greater than $`r`$, some $`\tau_O\not\subseteq\nu_O`$ for every source of weight $`r`$. Such a term vanishes identically on $`G_r`$. For every term of weight at most $`r`$, expand each injection polynomial back in the $`H`$ basis. The resulting products correspond to target types $`\sigma_O\subseteq\tau_O`$ of total weight at most $`r`$. The expansion coefficients are integers after evaluation at $`X_O`$, independent of the source class. These products give genuine Weil columns up to the uniform column signs. This proves the first lattice equality.

### Recovery of one source class

Fix $`g_0\in G_r`$ and take $`\tau_O=\lambda_{O^{-1}}(g_0)`$. The product $`\prod_O I_{\tau_O,\nu_O}(X_O)`$ lies in the rank-at-most-$`r`$ lattice by the same triangular inversion. Both $`\tau`$ and $`\nu`$ have weight $`r`$. Consequently the product vanishes unless $`\nu=\tau`$, which identifies exactly the conjugacy class of $`g_0`$.

On that class each factor is the specialization of the automorphism count

```math
 I_{\tau,\tau}(X)=X^{\sum_i(\tau'_i)^2}
 \prod_{j\ge1}\prod_{k=1}^{m_j(\tau)}(1-X^{-k}),
```

where $`m_j(\tau)`$ counts the parts of size $`j`$. For positive primes the exponent is the dimension count for all endomorphisms. Invertibility requires an invertible block on the generators of each equal length modulo $`p`$, giving the product of the corresponding general linear proportions. Equivalently, the reduction on $`A_\tau/pA_\tau`$ is block triangular by length, and invertibility there is sufficient. Thus the displayed expression agrees with the polynomial above. At $`X=(-2)^d`$, all factors $`1-X^{-k}`$ are positive and the sign of the power is $`(-1)^{d\sum_i(\tau'_i)^2}=(-1)^{d|\tau|}`$. Wall's centralizer formula gives the absolute value of the product over $`O`$ as $`|C_{G_r}(g_0)|`$. For even $`d`$ this is the general linear factor at $`2^d`$, and for odd $`d`$ it is its unitary counterpart. The signed product formula appears explicitly in [Thiem and Vinroot, author version, Proposition 3.1(b)](https://www.math.wm.edu/~vinroot/charunitary.pdf#page=6). Hence the product on $`G_r`$ is

```math
 (-1)^r\, |C_{G_r}(g_0)|\,\mathbf{1}_{[g_0]}.
```

This proves the class-indicator assertion, including its normalization. [Fulman, Theorem 10 and its proof](https://dornsife.usc.edu/jason-fulman/wp-content/uploads/sites/224/2023/06/cycle2.pdf#page=17)

### Stability at a single target rank

In this part, write $`L_n=\mathcal L_r(\{n\})`$ and $`L_{\rm all}=\mathcal L_r(\mathbf Z_{\ge0})`$. Set

```math
c_h(g)=(-2)^{\dim_{\mathbf F_4}\ker(g\otimes h-I)}.
```

The signed Weil column differs from $`c_h`$ by the constant sign $`(-1)^{r\dim h}`$, so either convention generates the same integer lattice. All products of columns below are coordinatewise, and $`c_{h\oplus h'}=c_hc_{h'}`$.

#### Padding for ranks above the endpoint

Let $`F`$ act on nonzero elements of the algebraic closure of $`\mathbf F_2`$ by $`F(x)=x^{-2}`$. For every $`d\ge3`$ there is an $`F`$-orbit of length $`d`$. Take a root of unity of order $`M=2^d-(-1)^d`$. It is fixed by $`F^d`$, and $`0\lt |(-2)^j-1|\lt M`$ for $`1\le j\lt d`$. By the unitary conjugacy class parametrization, the orbit with partition $`(1)`$ defines a semisimple unitary element of rank $`d`$. An orbit of length $`d\gt r`$ cannot occur on the source side, even after inversion. Its column on $`U_r(2)`$ is therefore the constant $`1`$.

For $`r\ge2`$ and $`n\ge2r+1`$, any column of target rank $`k\le r`$ can be padded to rank $`n`$ by such an element of rank $`n-k\ge r+1\ge3`$. This proves the proposition in that range.

#### The endpoint for source rank at least three

Let $`r\ge3`$. At target rank $`2r`$, columns of rank $`k\lt r`$ are obtained by the same padding since $`2r-k\ge r+1`$. In particular $`1\in L_{2r}`$.

Choose an orbit $`O`$ of length $`r`$. Let $`b\in U_r(2)`$ have this orbit with partition $`(1)`$, and let $`b'\in U_{2r}(2)`$ have the same orbit with partition $`(2)`$. There is exactly one source conjugacy class $`C`$ having the orbit $`O^{-1}`$, since that orbit uses all $`r`$ dimensions. Every element of $`C`$ has partition $`(1)`$ there. A block of length two paired with this source block gives the same fixed-space dimension as a block of length one, namely one for each eigenvalue in the orbit. On the other classes both fixed-space dimensions are zero. Thus

```math
c_{b'}=c_b,\qquad c_b-1=\bigl((-2)^r-1\bigr)\mathbf 1_C\in L_{2r}.
```

Given any rank-$`r`$ target $`h`$, the product $`c_h(c_b-1)`$ equals $`c_h(C)(c_b-1)`$, with an integer scalar $`c_h(C)`$. The identity

```math
c_h=c_{h\oplus b}-c_h(C)(c_b-1)
```

therefore puts $`c_h`$ in $`L_{2r}`$. The finite determination theorem now proves the assertion.

#### Source rank two

Write $`J_s(i)`$ for the unitary conjugacy type with one Jordan block of length $`s`$ at $`i\in\mu_3=\mathbf F_4^\times`$. Write $`u_i=c_{J_1(i)}`$ and $`v_i=c_{J_2(i)}`$. There is no $`F`$-orbit of length two, since every solution of $`x^{(-2)^2-1}=1`$ lies in $`\mu_3`$. Hence the rank-two columns are exactly $`v_i`$, $`u_i^2`$ and $`u_i u_j`$ for $`i\ne j`$.

At target rank four, the constant column and each $`u_i`$ are available by padding with an orbit of length four or three. The column $`v_i`$ is available as $`c_{J_4(i)}`$, because every source block has length at most two. Products $`v_i v_j`$ for all $`i,j`$ are available from rank-four direct sums. The only source class where $`u_i`$ and $`v_i`$ differ is $`J_2(i^{-1})`$. On this class $`u_i=-2`$, $`v_i=4`$, and $`u_j=v_j=1`$ when $`j\ne i`$. Consequently

```math
u_i^2 = v_i^2-2(v_i-u_i),\qquad
u_i u_j = v_i v_j-(v_i-u_i)-(v_j-u_j)\quad(i\ne j).
```

These integer identities give all columns of rank at most two inside $`L_4`$.

#### Source rank one

The source group consists of the three scalars in $`\mu_3`$. Let $`e_i`$ indicate the scalar $`i^{-1}`$. Finite determination gives $`L_{\rm all}`$ generated by $`1`$ and all $`u_i=1-3e_i`$. For every $`n\ge2`$, the target $`J_n(i)`$ realizes $`u_i`$, and $`J_{n-1}(i)\oplus J_1(j)`$ for $`i\ne j`$ realizes $`1-3e_i-3e_j`$. Subtraction gives $`3e_j`$, and adding this to $`u_j`$ yields $`1`$. Thus $`L_n=L_{\rm all}`$ for every $`n\ge2`$. At $`n=1`$ the three columns $`u_i`$ have coordinate sum zero and cannot generate $`1`$.

#### An obstruction at source rank two and target rank three

The bound $`2r-1`$ also fails for the nonabelian source $`U_2(2)`$. Label the three eigenvalues $`a_0,a_1,a_2`$ in any order. Denote the source classes by $`A_i=J_2(a_i^{-1})`$, $`B_i=a_i^{-1}I_2`$, and $`C_{ij}=\operatorname{diag}(a_i^{-1},a_j^{-1})`$ for $`i\lt j`$. Use the coordinate order

```math
A_0,A_1,A_2,B_0,B_1,B_2,C_{01},C_{02},C_{12}.
```

Consider the integer row $`w=(-3,-3,6,-1,-1,8,-2,-2,-2)`$. In this paragraph $`u_i,v_i`$ refer to the eigenvalue $`a_i`$. The vector $`u_i`$ takes value $`-2`$ at $`A_i`$, $`4`$ at $`B_i`$ and $`-2`$ at each $`C_{jk}`$ with $`i\in\{j,k\}`$. It takes value $`1`$ everywhere else. The vector $`v_i`$ differs only in taking value $`4`$ at $`A_i`$. Thus $`w\cdot u_i=18`$ for all $`i`$.

At target rank three, an orbit of length three gives the constant column. Every remaining target consists of blocks on $`\mu_3`$. Their possible products and their values under $`w`$ follow by multiplying the preceding coordinates.

| Rank-three column | Possible $`w\cdot c_h`$ |
| --- | --- |
| $`1`$ or $`u_0u_1u_2`$ | $`0`$ |
| $`v_i`$, $`v_i u_i`$ or $`v_i u_j`$ with $`j\ne i`$ | $`0,54`$ |
| $`u_i^3`$ | $`0,486`$ |
| $`u_i^2 u_j`$ with $`j\ne i`$ | $`0,162`$ |

Here a single block of length three gives $`v_i`$ because the source has rank two. The row $`w`$ annihilates $`L_3`$ modulo $`27`$ but does not annihilate any $`u_i`$ modulo $`27`$. Therefore $`L_3\ne L_{\rm all}`$.

The orbit and Jordan descriptions used here are the unitary case of the classical conjugacy classification. [Wall, *On the conjugacy classes in the unitary, symplectic and orthogonal groups*](https://doi.org/10.1017/S1446788700027622) · [Fulman, *Cycle indices for the finite classical groups*, section 4](https://dornsife.usc.edu/jason-fulman/wp-content/uploads/sites/224/2023/06/cycle2.pdf)

For $`r=0`$, all columns are the constant $`1`$.

## Consequences for lifts

For any complex class function $`f`$, pairing the integral class-indicator expansion with $`\overline f`$ in the normalized group sum shows that $`\overline{f(g_0)}`$ is an integer combination of values of $`\Theta_{r,n}f`$ in the stated range. The cancellation is exact because $`|[g_0]|\,|C_{G_r}(g_0)|=|G_r|`$. In particular this holds for differences of characters. For virtual characters the set of conjugated input values already equals the set of input values, by $`f(g^{-1})=\overline{f(g)}`$.

Let $`\chi,\overline\chi`$ be the order-three characters of $`G_1`$, let $`\zeta=\chi(\alpha)`$ for a generator $`\alpha`$, and put $`\lambda=1-\zeta`$. Start at $`r_0=1`$, take any $`r_1\ge2`$, and take $`r_{i+1}\ge 2r_i`$ for $`i\ge1`$. At each step lift the whole character. The two resulting branches are complex conjugates because the kernels are real. Every value $`F(h)`$ of the first branch lies in $`\mathbf Q(\zeta)`$ by the formula for the lift and in $`\mathbf Z[\zeta]`$ by integrality of character values. For $`F(h)=a+b\zeta`$ its difference from its conjugate is $`b(\zeta-\zeta^2)=b\zeta\lambda`$. Thus the ideal generated by all differences at any stage is contained in $`(\lambda)`$. The recovery theorem gives the opposite inclusion inductively from the initial generator $`\zeta-\zeta^2`$. **The difference ideal is exactly $`(1-\zeta)`$ after every number of steps.** For example one may take ranks $`1,2,4,8,16,\ldots`$. The adjacent-rank tower requires a separate argument for its steps outside this range.
