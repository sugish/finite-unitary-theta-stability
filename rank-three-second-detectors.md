# Independent detectors at the second boundary of source rank three

Let $q$ be any prime power, $G_j=U_j(q)$, $A=\mu_{q+1}$ and $m=q^2-1$. On $G_3$ write $c_h(g)=(-q)^{\dim\ker(g\otimes h-1)}$, and let $S_3=L_{3,6}(q)$ be the stable integer span of these columns. Set $Q=S_3/L_{3,4}(q)$. A label $a\in A$ denotes a target block of size one and $J_k(a)$ a block of size $k$. All source scalars in the formulas below are written as their actual eigenvalues.

**Proposition.** There is a surjection

$$
 Q\longrightarrow \mathbb Z\oplus\bigl(\mathbb Z/(q(q^2-1))\mathbb Z\bigr)^q .
$$

Fix $b\in A$. Any one simple column $c_t$ for $t\in A$ maps to $(-1,0)$. For each $s\in A\setminus\{b\}$ the column $c_{J_2(s)}$ maps to $(0,-e_s)$, where $e_s$ is the corresponding coordinate vector. Thus the $q$ finite factors are detected separately, including their prime powers.

## Two facts about the group mean

Let $M(f)$ denote the ordinary average of a class function over $G_3$. The [Hall mean formula](boundary-all-q.md#mean-detector) gives $M(c_h)=N_0(h)-N_1(h)+N_2(h)-N_3(h)$, where $N_i(h)$ is the sum of the Hall submodule coefficients over all types of weight $i$, and $N_i(h)=0$ outside the possible weights. In particular $M$ is integer-valued on $S_3$. Pointwise products of columns correspond to direct sums of targets.

First, for every target $h$, of any weight,

$$
 M(c_a c_h)\equiv M(c_b c_h)\pmod{q+1}\qquad(a,b\in A). \tag{1}
$$

Indeed, all orbit parameters $(-q)^d$ are congruent to $1$ modulo $q+1$. On an orbit of length $d$ with partition $\lambda$, the specialization at $1$ of the generating polynomial for the total Hall counts is

$$
 \sum_{\tau\subseteq\lambda} B_{\lambda\tau}(1)T^{d|\tau|}
   =\prod_{i=1}^{\ell(\lambda)}(1+T^d+\cdots+T^{d\lambda_i}).
$$

To verify the coefficient, assign to each labeled block of length $\lambda_i$ a truncation length between $0$ and $\lambda_i$. Fix the multiset of positive assigned lengths to be the partition $\tau$. At level $j$, working downwards, choose the $\tau'_j-\tau'_{j+1}$ blocks to be assigned length exactly $j$ from the $\lambda'_j-\tau'_{j+1}$ still eligible. The product of these binomials is precisely the Hall subgroup formula at $1$. Multiplying over orbits shows that appending a simple scalar multiplies the generating polynomial by $1+T$ modulo $q+1$ for every choice of label. Applying the mean formula proves (1).

Second, for $|h|=4$ let $s_a(h)=(-q)^{b_a(h)}$, where $b_a(h)$ counts blocks at the scalar $a$; this is the value of the rank-one source column at $a^{-1}$. Complementary-submodule symmetry at weight five gives $M(c_a c_h)=1-N_1(h\oplus a)$. The only orbits that contribute to $N_1$ are scalars, with local contribution $((-q)^{b_a}-1)/(-q-1)$. Appending a scalar at $a$ increases this expression by $s_a(h)$. Thus

$$
 M(c_a c_h)=1-N_1(h)-s_a(h),\quad
 \sum_{a\in A}s_a(h)=(q+1)(1-N_1(h)). \tag{2}
$$

In particular the sum of the means in (2) is zero. Their difference for labels $a,b$ is $-(s_a(h)-s_b(h))$.

## The free coordinate and the two finite moduli

Define the free coordinate on $S_3$ by

$$
 H(f)=-\frac1{q+1}\sum_{a\in A}M(c_a f).
$$

All means are integers, and (1) shows that the numerator is divisible by $q+1$. By (2) this coordinate vanishes on $L_{3,4}(q)$.

For each $a\ne b$ put $D_{ab}(f)=M((c_a-c_b)f)$. The following two additive coordinates also vanish on $L_{3,4}(q)$:

$$
 \begin{aligned}
 P_a(f)&=D_{ab}(f)+f(J_3(a^{-1}))-f(J_3(b^{-1}))\pmod q,\\[2mm]
 T_a(f)&=\frac{D_{ab}(f)+f(a^{-1}\oplus 1_{G_2})-f(b^{-1}\oplus 1_{G_2})}{q+1}
           \pmod m .
 \end{aligned} \tag{3}
$$

Here $1_{G_2}$ is the identity on a Hermitian plane. The quotient in $T_a$ is taken in the integers before reducing modulo $m$. In fact $q+1$ divides $D_{ab}(f)$ by (1), and the two evaluations of every column are congruent to $1$ modulo $q+1$. Their difference is divisible by $q+1$ on the entire stable lattice.

To check the vanishing in (3), set $f=c_h$ with $|h|=4$. Its value at $J_3(a^{-1})$ and $s_a(h)$ are both $1$ if $a$ is absent from $h$, and both divisible by $q$ if $a$ occurs. Thus (2) gives $P_a(c_h)=0$. For $T_a$ the pointwise direct-sum identity gives

$$
 c_h(a^{-1}\oplus 1_{G_2})=s_a(h)\, q^{2\dim\ker(h-1)}.
$$

Hence the **integer numerator** of $T_a(c_h)$ is $(q^{2\dim\ker(h-1)}-1)(s_a(h)-s_b(h))$. The first factor is divisible by $m$, the second by $q+1$. This proves divisibility by their product, even when the two factors $m$ and $q+1$ share prime divisors.

## Evaluations giving surjectivity

For two simple targets, the total weight is two. The mean equals $2-N_1(a\oplus t)$, which is $q+1$ if $a=t$ and zero otherwise. For $c_a c_{J_2(s)}$ the target has weight three and its mean is zero by complementary-submodule symmetry. Consequently $H(c_t)=-1$ and $H(c_{J_2(s)})=0$.

Write $\delta=\mathbf1_{a=t}-\mathbf1_{b=t}$. For $c_t$, the mean difference is $(q+1)\delta$. Its two regular Jordan evaluations differ by $-(q+1)\delta$, and its two evaluations using the Hermitian plane differ by $-(q+1)\delta\,q^{2\mathbf1_{t=1}}$. This gives $P_a(c_t)=T_a(c_t)=0$.

For $f=c_{J_2(s)}$ put $\epsilon=\mathbf1_{a=s}-\mathbf1_{b=s}$. The mean difference is zero. A matching regular block in the source gives fixed dimension two, so the difference of Jordan evaluations is $(q^2-1)\epsilon$. Thus $P_a(f)=-\epsilon\pmod q$. On a matching source of rank one the fixed dimension is one. The difference using the Hermitian plane is $-(q+1)\epsilon\,q^{2\mathbf1_{s=1}}$, giving $T_a(f)=-\epsilon\pmod m$. Combining these two coordinates by the Chinese remainder theorem gives $-\epsilon\pmod{qm}$, since $\gcd(q,m)=1$. Taking $s\ne b$ yields precisely $-e_s$, proving the proposition.
