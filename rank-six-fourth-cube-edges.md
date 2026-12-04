# A direct summand of exponent three in the field size

Let $q=p^f$. The defining-characteristic torsion of $L_{6,12}/L_{6,8}$ has a direct summand
$$
       (\mathbb Z/q^3)^{\binom q2}.
$$
The witnesses are indexed by pairs of scalar labels after reserving one base label. They split off simultaneously with the [cubic-orbit directions](rank-six-fourth-cubic.md) and the [quadratic and scalar directions](rank-six-fourth-quadratic.md). At $q=2$ the separate integer calculation gives three factors of order eight; this construction provides one.

## A source relation with three powers of q

Use $X=-q$, $m=q+1$, $M=q^2-1$, $N=qm$. In the normalized Hall algebra write $v_\lambda$ for a type, with product giving the extension probabilities. Its translation $T v_\lambda=\sum_\tau B_{\lambda\tau}v_\tau$ is multiplicative. A subscript on a homogeneous expression denotes its weight. The ascending transfer with kernel $\alpha$ on an injection $I_\sigma$ has coefficients of $v_\alpha v_\sigma$ in the injection basis. We use this over the rationals, and verify integrality in the specific calculations below. [Hall product and translation](rank-six-fourth-coprime.md#separating-the-orbit-labels) · [Ascending transfer](rank-four-second-presentation.md#two-hall-transfers-from-rank-two)

Write $j$ for a scalar line, $J_j$ for a length-two block, and $D_j$ for two lines at $j$; in products these stand for their $v$ symbols. For $i\ne j$ use the formal weight-four kernel
$$
 A_i=D_i-(1+X)J_i,\qquad
 K_{ij}=A_i J_j-\big(v_{(3,1)_i}-(1+X)v_{(4)_i}\big).
$$
The first product is disjoint. Apply this linear combination of transfers to the rank-two relation
$$
    M I_\varnothing-\sum_k I_k-\sum_{\sigma\in\mathcal T}I_\sigma=0 ,
$$
where $\mathcal T$ consists of the $N$ cyclic planes, mixed scalar pairs and simple quadratic types, excluding the scalar doubles. After multiplying by $q^3$, this is an integral source relation at $p$. Indeed, the dimension of $\operatorname{Hom}(\sigma,\alpha)$ is at most three for every input and each of the four kernels: at a common scalar orbit it is the sum of the minima of block lengths. The maximum three occurs for a mixed scalar input meeting $D_i$ and $J_j$, or a cyclic plane at $(3,1)_i$. A normalized Hall coefficient has denominator bounded at $p$ by this power of $q$. At positive local parameter $Y$, multiplying the coefficient by $Y^{\dim\operatorname{Hom}}$ counts extension classes because $|\operatorname{Ext}^1|=|\operatorname{Hom}|$. The resulting Hall rational function has, apart from a power of $Y$, only denominator factors that are units at $Y=0$. Integrality on arbitrarily large powers of a prime rules out a pole at zero. This proves the stated $p$-integrality also at the signed parameter $X$.

Let $P$ be the [formal marked projection](fourth-boundary-presentation.md). Define $\Omega_{ij}$ by applying $P$ to the unscaled transferred relation, retaining the resulting marked vector. A rational relation can project to a nonzero integral torsion element in this way. We next show that this vector is integral. It then represents a class killed by $q^3$ after localization at $p$.

## Computing the marked vector

Write $E=\sum_k v_k$, $U=\sum_{\sigma\in\mathcal T}v_\sigma$ and $C=TK_{ij}$. The degree-three part of $C$ consists of $A_i v_j$ and terms supported only at $i$. For the lower parts,
$$
 C_0=0,\qquad C_1=-Xv_j,\qquad C_2=-X(J_i+J_j).
$$
Indeed $T A_i=A_i-X$, $T J_j=1+v_j+J_j$. In the scalar type $(3,1)$ the line count is $1+X$, the double count is one and the cyclic plane count is $X$. In $(4)$ the line and cyclic plane counts are one and the double count is zero. These identities give the displayed parts by subtraction.

For a vector of mark coefficients, identify each label with the corresponding Hall symbol. The unmarked entries of $\Omega_{ij}$ are zero. Its $y,v$ entries are both $N C_1$; its $z,t$ entries are respectively
$$
        (M+N)C_2 + m E C_1,\qquad
        M C_3+q E C_2+ U C_1.
$$
For example the rank-four row contributes $M C_2$ to the planes. The top row supplies $N C_2+m E C_1$ there; in degree three subtract $C(m+E)$ from $C(N+mE+U)$. These are the translated scalar and nonscalar plane sums since every scalar is counted $m$ times over $\mathcal T$.

All the displayed coefficients are integers. In $E C_1$, $E C_2$ and $U C_1$ the scalar being appended encounters at most one block of length one or two at that orbit. The two possible coefficients at an overlap are $(X-1)/X$ and $1/X$; the factor $X$ in $C_1,C_2$ clears the denominator. Thus the vector $\Omega_{ij}$ has the required integral representative.

The coefficient on the ordered mixed triple $D_k\oplus l$, $k\ne l$, reduces modulo $q$ to
$$
   -\mathbf1_{(k,l)=(i,j)}-\mathbf1_{k=j}.
$$
The first term is from $M A_i v_j$. The other term is from the planes $j\oplus l$ in $U$, since $-Xv_j^2=(1-X)J_j-D_j$. The term $q E C_2$ vanishes modulo $q$.

## The diagonal pairing

Reserve a scalar $b$. For distinct nonbase labels $k,l$ use the cycle $G_{k,l}+G_{l,b}+G_{b,k}$ from the [order-$q^3$ scalar certificate](test/rank-six-fourth-q3.json). These are homomorphisms modulo $q^3$ on the actual stable quotient. Their values modulo $q$ on marks vanish except on $D_a\oplus c$ with $a\ne c$. On such a mark the value is minus the coefficient of $e_a\wedge e_c$ in
$$
     e_k\wedge e_l+e_l\wedge e_b+e_b\wedge e_k .
$$
This follows from the constant terms of the three affected mark profiles. At the double label alone the value of $G$ is $1$, at the single label alone it is $-1$, and when both occur at the distinguished labels in that order it is $1$. The one-label terms cancel in the cyclic sum. The additional mark polynomials for the small primes do not alter these constants. [Proof and universal certificate](rank-six-fourth-characteristic-third-power.md)

The displayed oriented triangle has total zero on every outgoing row, so the uniform row $-\mathbf1_{k=j}$ in the witness coefficient disappears. Take all ordered representatives $i<j$ among the nonbase labels. The matrix of cycles on the $\Omega_{ij}$ is the identity modulo $q$, hence is invertible modulo $q^3$. The witnesses are killed by $q^3$ at $p$, giving the claimed direct summand. The same cycles vanish modulo $q$ on the previously split cubic and quadratic generators; in fact all their values on those generators vanish modulo $q^3$ because the cyclic sum of a mark involving at most one scalar cancels identically. Conversely the earlier retractions can be used to subtract the cubic and quadratic components of the new witnesses without altering this matrix. This proves simultaneous splitting.

Run `python -B -S test/rank-six-fourth-edges.py 2 3 4 5`. The [checker](test/rank-six-fourth-edges.py) computes the full normalized Hall products on each orbit using the flag basis, checks the transferred relation pointwise on all rank-six sources for a representative pair, and evaluates the certificate on every pair of witnesses.
