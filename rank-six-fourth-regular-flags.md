# Regular scalar kernels give exact square-order summands

For $q=p^f\ge3$ the defining-characteristic torsion of $Q=L_{6,12}/L_{6,8}$ has a direct summand
$$
                 (\mathbb Z/q^2)^{\binom{q+2}{3}} .
$$
It splits off in addition to the [quadratic and scalar summand](rank-six-fourth-quadratic.md). The detectors count three successive scalar subquotients. The upper witnesses use only rank-four kernels with at most one block at any orbit.

## Finite differences of regular kernels

Put $M=q^2-1$, $m=q+1$, $N=qm$ and $X=-q$. Reserve a scalar $b$ and let $T$ be any multiset of size three on the remaining $q$ labels, with multiplicity $k_i$ at $i$. For $S\subseteq\operatorname{supp}T$, form the type with one cyclic block of length $k_i-\mathbf1_{i\in S}$ at each $i$ of positive remaining length, and one of length $1+|S|$ at $b$. Let $K_T$ be the signed sum of these weight-four kernels with coefficients $(-1)^{|S|}$. Write $C$ for its translation, the signed sum of all submodule types as in the [normalized Hall calculation](rank-six-fourth-cube-edges.md#computing-the-marked-vector). Write $J_d(i)$ for the cyclic block of length $d$ at $i$ and $r(T)=\bigoplus_i J_{k_i}(i)$.

Writing $s=|\operatorname{supp}T|$, its parts of weights zero through three are
$$
 C_0=C_1=0,\qquad C_2=-J_2(b),\qquad
 C_3=r(T)-\sum_{i\in\operatorname{supp}T}(J_2(b)\oplus i)+(s-1)J_3(b).
$$
Indeed a subtype with $b$-length at most one is unaffected by the padding condition. Finite differencing in each nonbase label makes its coefficient zero unless it uses the full multiplicity at every such label. This gives just $r(T)$ through degree three. A $b$-length of two excludes the empty subset $S$. Without that exclusion the coefficient vanishes, since fewer than three nonbase boxes are prescribed; subtracting the empty-subset contribution gives $-1$. For $b$-length three the empty set and all singletons are excluded, giving $s-1$.

Transfer the rank-two source identity with kernel $K_T$ and project its rational coefficients to the six marked coordinates. Every kernel has at most one block per orbit, so $\dim\operatorname{Hom}(\sigma,\alpha)\le2$ for each input $\sigma$ of weight at most two. Thus multiplying by $q^2$ gives an actual $p$-integral relation. By the [marked-row calculation](rank-six-fourth-cube-edges.md#computing-the-marked-vector) the unscaled projection $W_T$ has only the following entries:
$$
   z=-(M+N)J_2(b),\qquad t=M C_3-q E J_2(b),\qquad E=\sum_i v_i .
$$
They are integral. At an overlap the two normalized Hall coefficients for $v_bJ_2(b)$ are $(X-1)/X$ and $1/X$. The vector $W_T$ therefore defines a torsion element killed by $q^2$ at $p$.

## Pairing with the scalar flags

For another multiset $S$ of size three on the nonbase labels, apply the [three successive scalar tests](rank-six-fourth-characteristic.md), using the indicated three labels relative to $b$. Concretely these are two simple removal differences followed by the scalar difference coordinate at rank four, defined modulo $q^2$ for *any* three nonbase labels, allowing repetitions. They vanish on the $z$ marks because two removals leave weight at most two there. On a $t$ mark with prescribed scalar multiset of size three, the number of flags in any compatible fixed order is one modulo $q$. Indeed each local line count after a fixed removal reduces to one for exactly one possible quotient, namely the one obtained by shortening a longest block. The total number of flags also follows inductively from the local submodule formula at zero. Incompatible orders have count zero.

The correction $-qE J_2(b)$ gives zero in these flag tests modulo $q$. Its disjoint terms are multiples of $q$; at $b$ its two terms have the same scalar multiset and their coefficients sum to $-q$. Thus after dividing the test matrix by the unit $M$, its reduction modulo $p$ is
$$
    A_{S,T}=\mathbf1_{S=T}+1-
               \sum_{i\in\operatorname{supp}T}(1+n_i(S)),
$$
where $n_i(S)$ counts occurrences. The mixed $b,b,i$ term in $C_3$ has sign $+1$ in the test with two base removals, and the $b,b,b$ term has sign $-1$.

To see invertibility, view $A$ as acting on column vectors of functions of a multiset. The image of $A-I$ consists of affine functions $h(S)=a+\sum_i u_i n_i(S)$. Put $F=\binom{q+2}{3}$. There are $q(q+1)/2$ multisets containing a specified $i$, which is zero modulo $p$ for $q\ge3$. Over all multisets the sum of $n_j$ is $(q+1)(q+2)/2\equiv1\pmod p$. Over those containing $i$, delete a single $i$ and count multiplicities in multisets of size two. The sum of $n_j$ is $q+1$ for $i\ne j$ and $q+1+q(q+1)/2$ for $i=j$, both one modulo $p$. These congruences hold also when $p=2$ because then $4\mid q$.

It follows that on the affine functions $Ah-h=Fa-2\sum_i u_i$ is constant modulo $p$. A constant function is multiplied by $1+F$, which is a unit: $F\equiv0\pmod p$ except at $q=3$, where $F=10$. A vector in the kernel must first be affine, then constant, and hence zero. The original square test matrix is invertible modulo $q^2$. This gives a retraction on the $q^2$-killed vectors $W_T$. Since the scalar triple tests vanish on the quadratic and scalar witnesses, the combined evaluation matrix with the earlier square-order family is block triangular.

The [integer check](test/rank-six-fourth-regular-flags.py) reconstructs the marked vectors from actual Hall products on representatives of the scalar multiplicity patterns and checks the flag matrix for each field supplied. Run `python -B -S test/rank-six-fourth-regular-flags.py 3 4 5 7`.
