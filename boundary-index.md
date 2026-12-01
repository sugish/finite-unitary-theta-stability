# The index one rank below stability for finite unitary theta lifts

Let $`G_r=U_r(2)`$ be the full isometry group of a nondegenerate Hermitian space over $`\mathbf F_4`$. For $`h\in G_n`$, use the integer-valued function
```math
 c_h(g)=(-2)^{\dim_{\mathbf F_4}\ker(g\otimes h-1)}\qquad(g\in G_r).
```
The unitary Weil character has the additional constant sign $`(-1)^{rn}`$, which has no effect on the integer span $`L_{r,n}`$ of these columns. The [stability theorem](proof.md) identifies $`L_{r,2r}`$ with the span of all target ranks and with the span of ranks $`0,\ldots,r`$. We calculate the abelian group $`Q_r=L_{r,2r}/L_{r,2r-1}`$.

**Theorem.** The relative quotient for positive source rank is as follows.

| $`r`$ | $`1`$ | $`2`$ | $`3`$ | $`4`$ | every $`r\ge5`$ |
|---|---|---|---|---|---|
| $`Q_r`$ | $`\mathbf Z`$ | $`\mathbf Z/3`$ | $`\mathbf Z/6`$ | $`\mathbf Z/12`$ | $`\mathbf Z/3`$ |

In particular the stable bound $`2r`$ is sharp at every positive rank. The orders $`3,6,12`$ at ranks two through four suggest a doubling law. Already at rank five the order falls to $`3`$, where it stays. The proof for unbounded rank is algebraic. Ranks three and four use exact finite computations described below.

## Which character values can be recovered at the boundary?

**Corollary.** Fix $`r\ge2`$ and take the single target rank $`n=2r-1`$. Write $`D_r=|Q_r|`$ and choose a representative $`g_C`$ of each conjugacy class $`C`$ of $`G_r`$. Given integers $`a_C`$, there are integers $`b_h`$, independent of the input character $`\chi`$, such that

```math
\sum_C a_C\,\chi(g_C)=\sum_{[h]\subset G_n} b_h\,(\Theta_{r,n}\chi)(h)
\quad\text{for every ordinary complex character }\chi\text{ of }G_r
```

if and only if $`D_r`$ divides $`\sum_C a_C`$. The sum on the right takes one $`h`$ from each target conjugacy class.

Thus **every difference** $`\chi(g_C)-\chi(g_{C'})`$ can be recovered with integer coefficients. For any single class $`C`$, the least positive multiplier for which $`m\chi(g_C)`$ can be recovered is $`m=D_r`$. At rank four, for example, the difference of any two class values is recoverable, and the least multiplier for each individual value is 12.

**Proof.** For each source class $`C`$ put $`z_C=|C_{G_r}(g_C)|\mathbf 1_C`$. These vectors all have the same image in $`Q_r`$, and that image generates $`Q_r`$. Indeed, for each $`C`$ the injection function $`I_\tau`$ indexed by the matching type of weight $`r`$ equals $`(-1)^r z_C`$. At $`r\ge4`$, equation (1) sends every such $`I_\tau`$ to $`-x`$, where $`x`$ generates $`Q_r`$. At $`r=2,3`$, the Hall relation calculation gives a surjection $`Q_r\to\mathbf Z/D_r`$ with $`D_2=3`$ and $`D_3=6`$. The map assigns $`-1`$ to every injection function of weight $`r`$, and is an isomorphism by the independently computed full-column indices. Thus in these ranks too the image of $`z_C`$ is a generator independent of $`C`$. [Top-weight injection formula](proof.md#recovery-of-one-source-class) · [Equation (1)](#hall-functions-and-the-three-highest-target-weights) · [Small-rank indices and Hall relation calculation](#small-ranks-and-verification)

Let $`C^{-1}`$ be the class of $`g_C^{-1}`$. Pair a column $`w`$ with a character via $`P_\chi(w)=|G_r|^{-1}\sum_g\overline{\chi(g)}w(g)`$. Since $`|C|\,|C_{G_r}(g_C)|=|G_r|`$ and $`\chi(g^{-1})=\overline{\chi(g)}`$, one has $`P_\chi(z_{C^{-1}})=\chi(g_C)`$. On a Weil column $`K_{r,n}(\cdot,h)`$, the same pairing gives $`(\Theta_{r,n}\chi)(h)`$. Therefore a single choice of the integers $`b_h`$ works for all $`\chi`$ exactly when $`\sum_C a_C z_{C^{-1}}`$ belongs to $`L_{r,n}`$. For necessity, subtract the proposed column combination. If its difference pairs to zero with every irreducible character, it vanishes because the irreducibles form a basis of the complex class functions. Finally, the image of $`\sum_C a_C z_{C^{-1}}`$ in $`Q_r`$ is $`\sum_C a_C`$ times the common generator. Its vanishing is precisely the stated divisibility. [Normalization of the theta lift](proof.md)

## Hall functions and the three highest target weights

Use the conjugacy types of the [stability proof](proof.md#conjugacy-data-and-the-kernel). A type is a partition at each orbit $`O`$ of $`a\mapsto a^{-2}`$, of total weight $`\sum_O |O|\,|\mu_O|`$. Label the source by its inverse eigenvalue orbits so that matching labels pair. Put $`X_O=(-2)^{|O|}`$. Before evaluation at $`X_O`$, the local polynomials $`H_{\mu,\nu}`$, $`I_{\tau,\nu}`$ and $`B_{\mu\tau}`$ count homomorphisms, injections and submodules of type $`\tau`$ in a module of type $`\mu`$ over a finite field with a nilpotent operator. The last number also counts quotient modules of type $`\tau`$ by duality. Use products over orbits for global types. Write $`I_\tau`$ for the resulting function of the source. The elementary factorization by the image gives
```math
 c_\mu=\sum_{\tau\subseteq\mu}B_{\mu\tau} I_\tau,\qquad B_{\mu\mu}=1.
```
In particular the injections and the columns of weights at most $`j`$ have the same integer span. On a source of weight $`r`$, injection functions of weight greater than $`r`$ are zero.

Assume $`r\ge4`$ and write $`d=r-1`$. For every $`k\ge3`$ there exists an orbit of length $`k`$. A primitive root of order $`2^k-(-1)^k`$ has this property. Every column of weight at most $`r-2`$ can therefore be padded to weight $`2r-1`$ with an orbit of length greater than $`r`$, without changing its values. Its class in $`Q_r`$ is zero, as is $`[1]`$.

Choose a simple orbit $`P`$ of length $`r`$. Its column differs from $`1`$ on only one source class. Every column $`c_h`$ of weight $`d`$ equals $`1`$ on that class. Since $`c_h c_P=c_{h\oplus P}`$ has weight $`2r-1`$,
```math
 [c_h]=-[c_P]\quad\text{for all }h\text{ of weight }d.
```
Write $`x`$ for this common class. We will prove
```math
 [I_\tau]=0\ (|\tau|\le r-2),\qquad [I_\tau]=x\ (|\tau|=r-1),\qquad [I_\tau]=-x\ (|\tau|=r),
 \tag{1}
```
where $`|\tau|`$ denotes total weight. Triangularity gives the first two claims.

For the third claim, choose an orbit $`O`$ of length $`d`$. Its simple column is $`1+D J`$, where $`D=(-2)^d-1`$, and $`J`$ indicates the three source classes $`C_a`$ consisting of the matching orbit and a scalar $`a\in\mathbf F_4^\times`$. A size-two Jordan block on $`O`$ gives the same column, because the source cannot contain two copies of this orbit. Appending a scalar of weight one to this block reaches target rank $`2r-1`$. On the support of $`J`$ this scalar column has value $`-2`$ on the matching $`C_a`$ and $`1`$ on the other two. Since its weight-one class vanishes, subtraction shows that $`3D\mathbf1_{C_a}`$ belongs to the stable lattice and has class $`[DJ]=x`$ for each $`a`$.

For a column $`c_h`$ of weight $`r`$, the product $`c_h(1+DJ)`$ has weight $`2r-1`$. Each $`c_h(C_a)`$ is $`1`$ modulo $`3`$. Expanding $`DJc_h`$ in $`DJ`$ and the three functions $`3D\mathbf1_{C_a}`$ gives
```math
 [c_h]=-\frac{\sum_a c_h(C_a)}{3}\,x .
```
Let $`b_a`$ count the Jordan blocks of $`h`$ at scalar $`a`$. If $`h`$ omits $`O`$, the numerator equals $`\sum_a(-2)^{b_a}`$ after permuting the scalar labels. If $`h`$ contains $`O`$, the remainder of $`h`$ is one scalar. Both sums then vanish since $`-2+1+1=0`$.

The sum of $`B_{h\tau}`$ over all $`\tau`$ of weight $`r-1`$ equals $`\sum_a ((-2)^{b_a}-1)/(-3)`$. Indeed, a codimension-one submodule can be chosen at a scalar orbit only, and its local count before specialization is $`(X^{b_a}-1)/(X-1)`$ by counting one-dimensional quotients. Thus $`[c_h]`$ equals this sum times $`x`$, minus $`x`$. Applying the Hall expansion proves the third claim of (1). Finite determination now shows that $`Q_r`$ is generated by $`x`$.

## A uniform upper bound from the two-dimensional complement

Suppose $`r\ge5`$. Fix a simple type $`\rho`$ on an orbit of length $`r-2\ge3`$. On a source of weight $`r`$, $`I_\rho`$ is supported on the types $`\rho\oplus\beta`$ with $`|\beta|=2`$. The supports of $`\rho`$ and $`\beta`$ as orbit types are disjoint. Multiplying the rank-two injection identities by $`I_\rho`$ on these source types extends them by zero to the full source. Each $`I_\sigma`$ in such an identity becomes $`I_{\rho\oplus\sigma}`$, including the empty type.

Here is the needed identity in rank two. Denote a scalar block of length $`j`$ by $`J_j(a)`$. There are three scalar eigenvalues and no length-two orbit. With the last sum over unordered pairs,
```math
 3I_{\varnothing}-\sum_a I_{J_1(a)}
 =\sum_a I_{J_2(a)}+\sum_{\{a,b\},\,a\ne b} I_{J_1(a)\oplus J_1(b)} . \tag{2}
```
The table checks it on all nine classes. On the represented top type the top injection count is its signed centralizer order, positive in rank two.

| Source type | Number of classes | $`\sum_a I_{J_1(a)}`$ | Right side of (2) |
|---|---:|---:|---:|
| $`J_2(a)`$ | 3 | $`-3`$ | $`6`$ |
| $`J_1(a)\oplus J_1(a)`$ | 3 | $`3`$ | $`0`$ |
| $`J_1(a)\oplus J_1(b)`$ with $`a\ne b`$ | 3 | $`-6`$ | $`9`$ |

After multiplying by $`I_\rho`$, equation (1) sends the two sides of (2) to $`-3x`$ and $`-6x`$. Hence $`3x=0`$.

## Detection modulo three at every rank

Let $`N_i(h)=\sum_{|\tau|=i}B_{h\tau}`$, with $`N_i=0`$ outside the possible range. Duality of submodules and quotients gives $`N_i(h)=N_{n-i}(h)`$ for a target of weight $`n`$. This holds as a polynomial identity at each orbit before signed specialization and hence after taking products. Let $`M_j(h)`$ be the mean of $`c_h`$ over source group $`G_j`$, including $`G_0=\{1\}`$. We need the integral formula
```math
 M_j(h)=\sum_{i=0}^j(-1)^iN_i(h). \tag{3}
```

For a local partition $`\nu`$, let $`a_\nu(X)`$ be the automorphism polynomial. For each $`\tau`$ and $`k\ge0`$,
```math
 \sum_{|\nu|=|\tau|+k}\frac{I_{\tau,\nu}(X)}{a_\nu(X)}
 =\sum_{|\beta|=k}\frac1{a_\beta(X)}. \tag{4}
```
To see this, work over $`\mathbf F_q`$ with a fixed nilpotent operator of type $`\tau`$ on an $`s`$-dimensional space. Count pairs of an injection of vector spaces into dimension $`s+k`$ and a nilpotent operator intertwining it. For a fixed injection the operator has the prescribed restriction, an arbitrary nilpotent $`k`$-dimensional quotient, and $`q^{sk}`$ choices of its off-diagonal block. There are $`|\mathrm{GL}_{s+k}|/(q^{sk}|\mathrm{GL}_k|)`$ injections of vector spaces. Dividing the total count by $`|\mathrm{GL}_{s+k}|`$ gives the right side by conjugacy classes of the quotient operator. Sorting first by the full operator gives the left side. This proves a rational-function identity since it holds at every prime power. None of these denominators vanish at the signed specializations.

Multiplying (4) over orbits and extracting weight $`j`$ yields
```math
 \sum_{|\nu|=j}\frac{I_{\tau,\nu}}{a_\nu}
 =\sum_{|\beta|=j-|\tau|}\frac1{a_\beta}=(-1)^{j-|\tau|}\qquad (j\ge|\tau|).
```
Here $`a_\nu=(-1)^j |C_{G_j}(g_\nu)|`$ by the unitary centralizer formula. The reciprocals of the unsigned centralizers sum to $`1`$. Thus the ordinary mean of $`I_\tau`$ is $`(-1)^{|\tau|}`$ for $`|\tau|\le j`$, and zero otherwise. Expanding $`c_h`$ proves (3). [Unitary centralizers, Thiem–Vinroot, Proposition 3.1(b)](https://www.math.wm.edu/~vinroot/charunitary.pdf#page=6)

Fix $`b=1\in G_2`$. For an integer linear combination $`f`$ of stable columns on $`G_r`$, $`r\ge2`$, put
```math
 \Phi(f)=(-1)^{r-1}\left(\operatorname{avg}_{g\in G_r} f(g)
 -\operatorname{avg}_{g\in G_{r-2}} f(g\oplus b)\right)\pmod 3.
```
Both rational averages are integers on the specified lattice. For a column the first is $`M_r(h)`$, and the second is $`c_h(b)M_{r-2}(h)`$ by multiplicativity. Since $`c_h(b)`$ is a power of $`-2`$, it is $`1`$ modulo $`3`$. Equation (3) gives
```math
 \Phi(c_h)=N_{r-1}(h)-N_r(h)\pmod3.
```
For a target of weight $`2r-1`$, the two terms cancel by duality. For a target of weight $`r-1`$, they are $`1`$ and $`0`$. Thus $`\Phi`$ descends to a surjection $`Q_r\to\mathbf Z/3`$. For $`r\ge5`$, this and $`3x=0`$ prove the asserted isomorphism.

## Small ranks and verification

At $`r=1`$ write $`e_a`$ for the three scalar indicators. The stable lattice is generated by $`1`$ and the $`3e_a`$, and $`L_{1,1}`$ by the $`1-3e_a`$. The sum of coordinates divided by three maps the former lattice onto $`\mathbf Z`$. If $`t+3z_a`$ have sum zero then $`t=-\sum_a z_a`$, so the vector lies in the span of the $`1-3e_a`$. This proves the first entry.

The full-column calculation uses finite determination to generate $`L_{r,2r}`$ from weights $`0,\ldots,r`$. It enumerates all columns of weight $`2r-1`$. For each lattice it selects two invertible integer row minors. A common denominator for the entries of a minor's inverse annihilates the ambient lattice quotient. The gcd of the two denominators therefore supplies a finite list of possible index primes. Successive Gaussian eliminations modulo each prime give the exponent of that prime in each absolute index. Dividing the absolute indices gives the relative index over the integers. Here are the sizes before removing duplicate columns.

| Source rank | Source classes | Boundary target classes | Relative index |
|---:|---:|---:|---:|
| 2 | 9 | 24 | 3 |
| 3 | 24 | 141 | 6 |
| 4 | 60 | 717 | 12 |
| 5 | 141 | 3,330 | 3 |
| 6 | 324 | 14,622 | 3 |

An independent calculation uses only weights up to $`r`$. Start with the free abelian group on the types $`\tau`$ of these weights and evaluate its basis by $`I_\tau`$ on all source classes. Let $`\lambda_\tau`$ be $`1,-1,0`$ in weights $`r-1,r,`$ and all lower weights, respectively. If $`\lambda`$ maps the integral kernel of evaluation onto $`g\mathbf Z`$, it induces a map of the stable lattice onto $`\mathbf Z/g\mathbf Z`$. Each boundary column maps to zero since $`N_{r-1}=N_r`$, so this gives a quotient of $`Q_r`$. For $`r\ge4`$, (1) also gives the reverse divisibility, as every relation kills $`\lambda(\mathrm{relation})x`$. Thus the order of $`Q_r`$ equals $`g`$. The program appends $`\lambda`$ to the injection evaluations and computes an integer row Hermite normal form to read off $`g`$. At $`r=2,3`$ this gives independent lower bounds that reach the full-column indices.

Finite abelian groups of orders $`3`$ and $`6`$ are cyclic, and (1) proves cyclicity from rank four onward. The [repository instructions](README.md#reproduce-the-computations) give both computations and the scope of the Lean checks. The general theorem for $`r\ge5`$ follows from (1)–(4) for arbitrarily large $`r`$.

### Integer certificates for the exceptional ranks

Where do the factors of two in $`Q_3`$ and $`Q_4`$ occur? Let $`a_0`$ denote the first scalar orbit in the certificate and take the single target Jordan block $`J_{r-1}(a_0)`$. Its Weil column $`g=c_{J_{r-1}(a_0)}`$ generates the whole quotient in both ranks. In particular $`3g`$ generates the $`2`$-primary subgroup. Its orders at ranks three and four are $`2`$ and $`4`$, respectively.

Treat each evaluated Weil column as a row with one entry per source conjugacy class. Write $`S`$ for the rows from all target types of weights $`0,\ldots,r`$ and $`W`$ for the rows from weight $`2r-1`$. These rows are obtained from the Jordan-block kernel formula. Finite determination identifies the integer span of $`S`$ with $`L_{r,2r}`$. The span of $`W`$ is $`L_{r,2r-1}`$ by definition. [Kernel formula](proof.md#conjugacy-data-and-the-kernel) · [Finite determination and the single-rank equality](proof.md#the-integral-kernel-lattice)

The generator can be located on a single source class. Put $`w=c_{J_{2r-1}(a_0)}\in L_{r,2r-1}`$ and let $`C`$ be the source class of $`J_r(a_0^{-1})`$. On every other source each block of matching eigenvalue has size at most $`r-1`$, so the kernel formula gives $`g=w`$. At $`C`$ the two entries at rank three are $`(-2)^2=4`$ and $`(-2)^3=-8`$. Thus $`g-w=12\mathbf1_C`$. At rank four the same subtraction gives $`g-w=-24\mathbf1_C`$.

The certificate supplies a square basis matrix $`H`$ in the source-class coordinates. For a row $`v`$ in the stable lattice let $`z`$ be its unique integer coordinate row, so $`v=zH`$. The detector is a dot product on **these coordinates** modulo $`D`$, where $`D=6`$ or $`12`$. Its value on $`g`$ is $`1`$ and its value on each row of $`W`$ is $`0`$. Reduction modulo $`2`$ or $`4`$, respectively, gives $`1`$ on $`g-w`$. An extension to all integer class functions would send $`12\mathbf1_C`$ to $`0\bmod2`$, or $`-24\mathbf1_C`$ to $`0\bmod4`$, contradicting that value. The residues of $`3g`$ are $`3\bmod6`$ and $`3\bmod12`$, of orders two and four.

At rank three the following eight rows of $`H`$ suffice to write $`g`$. Indices start at zero, as in the certificate. All its other coefficients are zero.

| Basis row | 0 | 5 | 7 | 9 | 10 | 11 | 18 | 21 |
|---|---:|---:|---:|---:|---:|---:|---:|---:|
| $`g`$ in the stable basis | $`-2`$ | $`1`$ | $`1`$ | $`-1`$ | $`-1`$ | $`1`$ | $`1`$ | $`1`$ |
| Detector coefficient | $`0`$ | $`5`$ | $`1`$ | $`1`$ | $`1`$ | $`1`$ | $`1`$ | $`1`$ |

The dot product is $`7\equiv1\pmod6`$. At rank four the corresponding dot product is $`-23\equiv1\pmod{12}`$.

The verifier proves both lattice equalities needed to conclude $`Q_r\simeq\mathbf Z/D`$. First it solves $`v=zH`$ over the integers for every row of $`S`$. The selected square submatrices of these rows in $`H`$-coordinates have determinants of gcd one, so every row of $`H`$ is in the integer span of $`S`$. At rank three the two determinants are $`-59049`$ and $`4`$.

Write $`f`$ for the detector coefficients and $`j`$ for the last coordinate. Since $`f_j`$ is a unit modulo $`D`$, its kernel has basis $`e_i+k_i e_j`$ for $`i\lt j`$, together with $`De_j`$, where $`k_i\equiv-f_i f_j^{-1}\pmod D`$. Let $`K`$ have these basis rows. Solving $`W=ZH`$ gives the boundary generating matrix $`Z`$ in stable coordinates (`boundary_z` in the verifier). Solving $`Z=UK`$ gives the integer coefficient matrix $`U`$ in the kernel basis. Its selected square minors again have determinants of gcd one. Thus the boundary columns generate the entire kernel. In both steps the verifier reconstructs each basis vector as an integer combination of the original rows using $`\operatorname{adj}(M)M=\det(M)I`$ and a Bézout identity for the selected determinants. Surjectivity follows from the value on $`g`$. The relative Smith factors are $`1`$ with multiplicity $`23`$ and $`6`$ at rank three, and $`1`$ with multiplicity $`59`$ and $`12`$ at rank four.

Run `python -S test/exceptional-boundary.py 3 4` from the repository root to verify both certificates using only the Python standard library. For the [class-value recovery corollary](#which-character-values-can-be-recovered-at-the-boundary), the same command evaluates $`z_C`$ for every source class. With the detector normalized to take the value one on $`g`$, all 24 classes at rank three give residue $`1\bmod 6`$, and all 60 classes at rank four give residue $`11\bmod 12`$. [Integer certificates](test/exceptional-boundary.json) · [Verifier](test/exceptional-boundary.py)
