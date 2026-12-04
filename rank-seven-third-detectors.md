# The two-box coordinates at $U_7(q)\to U_{11}(q)$

Put $q=p^f$, $m=q+1$, $M=q^2-1$ and $B=q^4-1$. At source rank seven the $p$-primary part of the third-boundary quotient is
$$
(\mathbb Z/q)^m\oplus(\mathbb Z/q^2)^{qm-1}.
$$
Relative to rank six exactly one order-$q^2$ direction is lost. It is the common weight-four generator $x$. Its vanishing in the defining characteristic follows by omitting a cubic orbit in a large target. Here we show that all $qm-1$ independent two-box differences still have their full modulus $q^2$. The proof uses a finite certificate of integer polynomial identities independent of the characteristic and extension degree. [Upper relations and the cubic orbit](rank-six-third-upper.md) · [Rank-six comparison](rank-six-third-detectors.md)

## Three types of differences

Write $J_a=J_2(a)$ for a length-two block, $D_a=a\oplus a$, and $ab=a\oplus b$ for distinct scalars. The $qm$ nonscalar weight-two types are the $J_a$, the $ab$ and the degree-two simple orbits $H$. In the following arrays a type denotes its corresponding unit vector. We use three prototypes, at $X=-q$:

| Marked orbits | Array $v$ on weight-two types |
|---|---|
| scalars $a,b$ | $J_a-J_b+(1-X)(D_a-D_b)$ |
| scalars $a,b$ | $ab-J_a-D_a-XD_b$ |
| scalar $a$ and quadratic $H$ | $H-J_a-(1-X)D_a$ |

The double entries implement the same correction as in the [pure two-box transfer](rank-five-third-detectors.md#pure-removal-of-a-submodule-of-weight-two). Define $v(\lambda)=\sum_{\mu} v_\mu B_{\lambda\mu}$ and $V_i(h)=\sum_{|\lambda|=i}B_{h\lambda}v(\lambda)$ using signed Hall subgroup counts.

**Lemma.** For each array in the table, the assignment $c_h\mapsto V_6(h)-V_7(h)\pmod{q^2}$ is realized by an additive homomorphism on the stable rank-seven column lattice. It vanishes on rank-eleven target columns.

Fix the two marked orbits with respective degrees $1,d$, where $d=1$ or $2$. For an orbit of degree $e$ write $H_e(u)$ for the generating series of its empty-target pure source masses, in the signed variable $u=-T$ of the unitary group mean. Modulo $q^2$,
$$
 H_1(u)\equiv(1-u)(1-Xu),\qquad H_2(u)\equiv1-u^2.
$$
These reductions follow from the local nilpotent mass formula. Define the polynomial $L(u)$ modulo $X^2$ as $(1-u^2)H_1(u)H_d(u)$, using these reductions as its representatives. [Mass computation](rank-five-third-local-mark.md#a-local-laurent-identity)

For each $0\le k\le7$ the certificate finds a Laurent polynomial $w_s(X)\in\mathbb Z[X,X^{-1}]$ for every local source type $s$ of total weight $k$. For every two-orbit type $\lambda$ of weight $j\le k$ it verifies
$$
\sum_{|s|=k}w_s(X)I_\lambda(s;X)
  -v(\lambda;X)[u^{k-j}]L(u)\ \in X^2\mathbb Z[X]. \tag{1}
$$
The injections and the subgroup counts on the two orbits have parameters $X,X^d$. All coefficients of negative powers on the left vanish. For $j>k$ both terms are zero. Consequently the triangular Hall expansion proves, for every local target $h_{\rm loc}$,
$$
\sum_{|s|=k} w_s(X)c_{h_{\rm loc}}(s)
 \equiv [u^k]L(u)\sum_\lambda B_{h_{\rm loc},\lambda}v(\lambda)u^{|\lambda|}
 \pmod{X^2}.
$$
In particular the left side is $p$-integral at $X=-q$.

Run the complete construction and verification from the repository root:

~~~sh
python -B -S test/rank-seven-third-marks.py
~~~

| Prototype | Exact identities (1) | Nonzero Laurent coefficients | Largest absolute coefficient |
|---|---:|---:|---:|
| Jordan difference | 530 | 1,007 | 28 |
| Mixed difference | 530 | 804 | 23 |
| Quadratic difference | 202 | 310 | 18 |

The [certificate](test/rank-seven-third-marks.py) substitutes the large integer $1{,}000{,}003$ to search for small coefficients of $X^{k(k-1)/2}w_s$. It then reconstructs integer Laurent polynomials and checks (1) symbolically, using no numerical substitution in the verification. For every injection the verifier expands the products for independent socle images and their lifts. For each subgroup mark it computes the constant and linear terms by the subgroup polynomial. It compares each Laurent coefficient below degree two (including all negative degrees). Repeating those exact comparisons suffices to prove (1) simultaneously for all $q$. The quadratic prototype has no instances at $q=2$.

## From the two orbits to the full source

Define on actual rank-seven functions the rational functional
$$
\mathcal D(F)=\sum_{k=0}^7
\sum_{\substack{|\rho|=7-k\\ \rho\ {\rm avoids\ both\ marked\ orbits}}}
  \frac{(-1)^k}{c(\rho)}
      \sum_{\substack{|s|=k\\s\ {\rm on\ the\ two\ marked\ orbits}}}
         w_s(-q)F(s\oplus\rho),
$$
where $c(\rho)$ is the positive centralizer order. The generating series of the residual column means in $u=-T$ is
$$
\frac{\prod_{O\ {\rm unmarked}} B_{h_O}(u^{|O|})}
     {(1+u)H_1(u)H_d(u)},
\qquad B_{h_O}(v)=\sum_\tau B_{h_O,\tau}v^{|\tau|_{\rm local}} .
$$
This follows from the [full group mean identity](high-rank-second-characteristic.md#local-averages-at-a-scalar) and primary decomposition. The residual series is $p$-integral, since both empty-target factors are $p$-integral with constant coefficient one. On a column $\mathcal D$ is minus the degree-seven coefficient of the product of this series and the local series from (1): the residual change of variable contributes $(-1)^{7-k}$. After reduction the two mass factors cancel and $(1-u^2)/(1+u)=1-u$. Multiplication by the residual subgroup enumerators supplies exactly the unmarked factors in $B_{h\lambda}$. Thus
$$
 \mathcal D(c_h)\equiv -[u^7](1-u)\sum_\lambda B_{h\lambda}v(\lambda)u^{|\lambda|}
   =V_6(h)-V_7(h)\pmod{q^2}.
$$
The rational functional is $p$-integral on the stable lattice because its generating columns have $p$-integral values. When $|h|=11$, first mark a weight-two submodule in each flag. Its quotient has weight nine, and the two remaining submodule weights four and five are complementary. Hence $V_6(h)=V_7(h)$ as integers. This proves the lemma.

## Independence and recovery

Fix a base scalar $b$. On a weight-six target only the top contribution of $V_6$ survives. The three prototypes and their relabelings consequently realize all unit differences $t-J_b$ on the [weight-six witnesses](rank-five-third-detectors.md#independent-coordinates-and-witnesses), with $t$ ranging over the $qm-1$ other nonscalar types. For a mixed pair one can use $ij-J_i$ followed by $J_i-J_b$. The double corrections are invisible on these witnesses. Every two-box coordinate vanishes on weights at most five.

For each scalar the [rank-six restriction argument](rank-six-third-detectors.md#detecting-each-scalar-modulo-q) also gives a modulus-$q$ coordinate here. Take the negative of the difference of the means on $U_4(q)$ with $J_3(a)$ appended and on $U_6(q)$ with $J_1(a)$ appended. On a column its value is $\mathbf1_{h_a=\varnothing}(N_6(h)-N_5(h))$ modulo $q$, by the same parity calculation. It vanishes on the boundary. On $c_{J_5(i)}-c_P$, with $P$ simple of degree five, the $m$ coordinates form the unit vector at $i$. Thus after prescribing the quadratic coordinates one can correct the $m$ scalar residues independently. This gives the claimed lower bound. The upper relations kill $x$ and bound $u,y_a$ by $q$ and $z_\mu$ by $q^2$ in the primary component; after the usual eliminations the orders agree.

In particular the defining-characteristic recovery condition in the retained basis is $q\mid v_u,v_{y_i}$ and $q^2\mid v_{z_\mu}$, with $x$ of order one. Combining with the known prime-to-$q$ group $(\mathbb Z/M)^{m^2-1}\oplus\mathbb Z/B$ gives the rank-seven invariant factors $M$, $qM$ with multiplicity $m$, $q^2M$ with multiplicity $qm-2$, and $q^2B$.
