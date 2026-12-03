# The rank-two boundary for every finite unitary group

**Theorem.** Let $Q_2(q)=L_{2,4}/L_{2,3}$ for the full isometry groups $U_j(q)$ of Hermitian spaces over $\mathbf F_{q^2}$, where $q$ is a prime power. Then

$$
Q_2(q)\simeq \mathbf Z/(q^2-1)\mathbf Z.
$$

The target column of any scalar of $U_1(q)$ gives the same generator $x$. For each source conjugacy class $C$, the image of $|C_{U_2(q)}(g_C)|\mathbf1_C$ is $-x$.

## Generators in ranks two and four

Use the signless column $c_h(g)=(-q)^{\dim_{\mathbf F_{q^2}}\ker(g\otimes h-1)}$. Pointwise products satisfy $c_h c_k=c_{h\oplus k}$. Label source classes by their inverse eigenvalue orbits, so a source block that matches a target block at $a$ has actual eigenvalue $a^{-1}$. The Hall expansion by the image of a homomorphism gives the stable lattice $S_2$ as the integer span of all columns of weights $0,1,2$. [Hall expansion and stable lattice](boundary-all-q.md#stable-lattice)

Write $J_j(a)$ for one Jordan block of size $j$ at $a\in\mu_{q+1}$, and set $u_a=c_{J_1(a)}$ and $v_a=c_{J_2(a)}$. The degree-one orbits for $z\mapsto z^{-q}$ are precisely these $q+1$ scalar labels. In total weight two the possible targets are $J_2(a)$, $J_1(a)^{\oplus2}$, $J_1(a)\oplus J_1(b)$ for $a\ne b$, and the simple type on **each** degree-two orbit $P$. There are $(q^2-1-(q+1))/2$ such orbits because the square of the orbit map fixes $q^2-1$ nonzero elements. The fourth family is empty when $q=2$.

For clarity, $S_2=L_{2,4}$ can be checked on this list. A simple target on an orbit of degree three or four has constant column $1$ on $U_2(q)$. Such an orbit of degree $d$ is furnished by a root of order $|(-q)^d-1|$, which exceeds $|(-q)^j-1|$ for $1\le j<d$. Thus rank four supplies $1$ and, by adjoining a degree-three target to $J_1(a)$, each $u_a$. The column of $J_4(a)$ equals $v_a$. For every degree-two $P$ a block of size two on $P$ has weight four and column $c_P$, since the only matching source has one simple block there. To obtain the two remaining column families use the function identities

$$
\begin{aligned}
u_a^2&=v_a^2-(q^2-q)(v_a-u_a),\\
u_a u_b&=v_a v_b-(v_a-u_a)-(v_b-u_b) \qquad (a\ne b).
\end{aligned}
$$

Indeed, $v_a-u_a$ is supported only on the source class of $J_2(a^{-1})$, where $v_a=q^2$ and $u_a=-q$. Every $u_b,v_b$ with $b\ne a$ equals $1$ there. The products $v_a^2,v_a v_b$ have weight four. This accounts for all the generators of $S_2$.

## A common generator at the boundary

Let $[f]$ denote the additive class of $f\in S_2$ modulo $L_{2,3}$. A degree-three orbit gives $[1]=0$, and $c_{J_3(a)}=v_a$ gives $[v_a]=0$. The support calculation above yields identities of class functions

$$
u_a u_b=v_a u_b-(v_a-u_a)\quad(a\ne b),\qquad
u_a^2=v_a u_a+q(v_a-u_a).
$$

The products $v_a u_b$ and $v_a u_a$ are columns at rank three. Therefore $[u_a u_b]=[u_a]$ for every $a\ne b$. Interchanging $a,b$ gives $[u_a]=[u_b]$. Call their common class $x$. The second identity gives $[u_a^2]=-q x$. For a degree-two orbit $P$, the function $c_P-1$ is supported on its matching source class, where $u_a=1$. Thus $c_P u_a=c_P+u_a-1$ is another rank-three column and $[c_P]=-x$. All products used here are identities in the class functions on $U_2(q)$. Taking additive classes is the last step in each calculation.

Let $I_\tau$ denote the injection function of type $\tau$ in the Hall expansion, and write $I_a=I_{J_1(a)}=u_a-1$. At weight two, subtracting the lower-weight terms gives the following complete list.

| Target type $\tau$ | $I_\tau$ as a function | $[I_\tau]$ |
|---|---|---|
| $J_2(a)$ | $v_a-1-I_a$ | $-x$ |
| $J_1(a)\oplus J_1(b)$, $a\ne b$ | $u_a u_b-1-I_a-I_b$ | $-x$ |
| $J_1(a)^{\oplus2}$ | $u_a^2-1-(1-q)I_a$ | $-x$ |
| Simple on $P$, $\lvert P\rvert=2$ | $c_P-1$ | $-x$ |

For the third row, the polynomial counting lines in a two-dimensional space is $X+1$ and its unitary specialization at a scalar orbit is $1-q$. The table and $[I_a]=x$ show that $x$ generates $Q_2(q)$. At weight two, $I_\tau$ equals the centralizer order times the indicator of the matching class, since the sign $(-1)^2$ is positive. This proves the assertion about individual class indicators.

## The order of the generator

The [rank-two identity](boundary-all-q.md#rank-two-identity) on $U_2(q)$ is

$$
(q^2-1)I_\varnothing-\sum_{a\in\mu_{q+1}}I_a
  =\sum_{\substack{|\tau|=2\\ \tau\text{ non-scalar}}} I_\tau .
$$

Here $I_\varnothing=1$. The right side includes every weight-two type except the $q+1$ scalar matrices $J_1(a)^{\oplus2}$. Its number of terms is $(q+1)+\binom{q+1}{2}+(q+1)(q-2)/2=q(q+1)$. Taking additive classes gives $-(q+1)x=-q(q+1)x$, so $(q^2-1)x=0$.

For the opposite divisibility, the [difference of means](boundary-all-q.md#mean-detector) at rank two is

$$
\Phi(f)=f(1_{U_2})-\frac{1}{|U_2(q)|}\sum_{g\in U_2(q)}f(g)
  \pmod {q^2-1}.
$$

The mean is integral on $S_2$. For a target $h$ of weight three the mean is $1-N_1(h)+N_2(h)=1$ by complementary-submodule symmetry. Here $N_i$ sums the Hall coefficients over types of weight $i$. The other term is $q^{2\dim\ker(h-1)}\equiv1\bmod(q^2-1)$. Hence $\Phi$ vanishes on $L_{2,3}$. For the weight-one column $u_a$ the mean is $1-1=0$ and the same evaluation at $1_{U_2}$ is congruent to $1$. Thus $\Phi(x)=1$ and the order of $x$ is exactly $q^2-1$.

For $q=2$ this gives order three. The original rank-two calculation gives the same result independently by comparing two full-rank integer row lattices on the nine source conjugacy classes. [Original endpoint proof](proof.md#source-rank-two) · [Original boundary index computation](boundary-index.md#small-ranks-and-verification)
