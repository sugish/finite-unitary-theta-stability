# Detecting the scalar coordinates in the defining characteristic

Let $q=p^f$, $r\ge5$, and $a,b$ be distinct norm-one scalar labels. We construct a homomorphism

$$
S_r/L_{r,2r-2}\longrightarrow\mathbb Z/q\mathbb Z
$$

that vanishes on the common weight-$(r-2)$ column $x$ and takes $z_s=[c_{J_{r-1}(s)}]$ to $\mathbf1_{a=s}-\mathbf1_{b=s}$. For $r\ge6$ this supplies the full defining-characteristic factor allowed by the [upper bound](rank-five-second-presentation.md). All congruences of rational numbers below take place in $\mathbb Z_{(p)}/q\mathbb Z_{(p)}$, canonically $\mathbb Z/q\mathbb Z$. We prove integrality before reducing.

## Local averages at a scalar

Use inverse source orbit labels so matching labels contribute to the fixed tensor space. For a target type $h$ let

$$
B_{h_O}(u)=\sum_{\mu\subseteq h_O} B_{h_O,\mu}u^{|\mu|}
$$

on an orbit $O$ of degree $d$, where $|\mu|$ is the local partition size and the subgroup polynomial is evaluated at $(-q)^d$. For a source type $\nu$ write $c(\nu)$ for its positive centralizer order, with $c(\varnothing)=1$. Distinct primary components multiply both the centralizer order and the signless Weil column. The [group mean identity](boundary-all-q.md#mean-detector) and the class equation give, as formal power series,

$$
\sum_{j\ge0}\operatorname{avg}_{U_j(q)} c_h\,T^j
=\frac{\prod_O B_{h_O}((-T)^d)}{1-T}.
\tag{1}
$$

For a pure scalar source of dimension $k$ at label $a$, define $A_k(h_a)=\sum_{\lambda\vdash k}c_h(\lambda_a)/c(\lambda_a)$. Put $H(T)=\sum_{k\ge0}A_k(\varnothing)T^k$. Applying (1) with a target supported at $a$ and dividing by the corresponding identity for the empty target cancels every other orbit factor. Thus

$$
\sum_{k\ge0} A_k(h_a)T^k=H(T) B_{h_a}(-T).
\tag{2}
$$

We record two reductions used in (2).

1. $H(T)$ has $p$-integral coefficients and $H(T)\equiv1+T\pmod q$. To see this, first evaluate the ordinary automorphism polynomials $a_\lambda(X)$ at a positive prime power $X$. The Fitting decomposition of an arbitrary $k$-dimensional endomorphism into nilpotent and invertible parts gives
   $$
   \frac{X^{k^2}}{|\mathrm{GL}_k(X)|}=\sum_{i=0}^k\ \sum_{\lambda\vdash i}\frac1{a_\lambda(X)} .
   $$
   The invertible part of each dimension has total mass one by the class equation. Taking the difference in $k$ gives $\sum_{\lambda\vdash k}1/a_\lambda(X)=X^{k(k-1)/2}/\prod_{j=1}^k(X^j-1)$. This rational identity specializes at $X=-q$. Since $a_\lambda(-q)=(-1)^k c(\lambda_a)$, the resulting coefficient of $H$ is $1/(q+1)$ at $k=1$ and is a multiple of $q$ in $\mathbb Z_{(p)}$ at each $k\ge2$.
2. $B_{\alpha}(u)\equiv1+u+\cdots+u^{|\alpha|}\pmod q$. In the subgroup formula the Gaussian binomials have constant term one. The remaining power of $X$ has exponent $\sum_i\mu'_{i+1}(\alpha'_i-\mu'_i)$. This vanishes exactly when the columns of $\mu$ agree with the columns of $\alpha$ up to a possibly shorter last nonempty column of $\mu$. There is one such $\mu$ in every size from zero to $|\alpha|$.

If $n=|h_a|$ counts the total dimension at the scalar $a$, (2) therefore reduces to $1-(-T)^{n+1}$. For any $k\ge1$,

$$
A_k(h_a)\equiv(-1)^{k+1}\mathbf1_{n=k-1}\pmod q .
\tag{3}
$$

This coefficient can also detect any smaller multiplicity at the same source dimension $k$. Multiplication by a fixed column $c_{J_s(a)}$ appends $s$ boxes to the target and replaces $n$ by $n+s$ in (3).

## A functional on the actual rank-$r$ source

On the pure scalar source at $a$ put $V=1-c_{J_1(a)}-c_{J_2(a)}+c_{J_3(a)}$. Its value $V(\lambda)$ is the same on the matching partition at $b$ after simultaneous relabeling. Define a rational functional on source class functions by

$$
\mathcal L_{a,b}(F)=
\sum_{k=0}^r\ \sum_{\substack{\lambda\vdash k,\ |\rho|=r-k\\
                         \rho\ {\rm avoids}\ a,b}}
 \frac{V(\lambda)\big(F(\lambda_a\oplus\rho)-F(\lambda_b\oplus\rho)\big)}
      {c(\lambda_a)c(\rho)} .
\tag{4}
$$

Here $\rho$ may be empty. For a column $F=c_h$ the sum factors by source orbits. On the pure $a$ part the $k$-th coefficient is the combination of four averages in (2) with target sizes $n,n+1,n+2,n+3$, hence is $p$-integral. By (3) its generating series modulo $q$ is

$$
(1+T-T^2-T^3)\big(H(T)B_{h_a}(-T)-1\big).
$$

Indeed shifting the target size by $s$ shifts the positive-degree part of (2) by $(-T)^s$ modulo $q$. The four constant terms cancel. For the residual types avoiding both labels, (1) and the multiplicativity over orbits give the exact series

$$
\frac{\prod_{O\ne a,b}B_{h_O}((-T)^d)}{(1-T)H(T)^2} .
$$

Its coefficients are $p$-integral since $H(0)=1$. Thus (4) is $p$-integral on each generating column and on all of $S_r$, even though individual summands may have a denominator divisible by $p$. In its difference between $a$ and $b$, the two constant terms cancel as well. Using $1+T-T^2-T^3=(1+T)(1-T^2)$ and $H(T)\equiv1+T$, (4) on a column reduces to the coefficient of $T^r$ in

$$
(1+T)\big(B_{h_a}(-T)-B_{h_b}(-T)\big)
              \prod_{O\ne a,b}B_{h_O}((-T)^d).
\tag{5}
$$

## Descent and the values on generators

Let $\beta_a(\tau)=(1-(-q)^{k_a(\tau)})/(q+1)$, where $k_a(\tau)$ counts blocks at $a$, and put

$$
W_j(h)=\sum_{|\tau|=j}B_{h\tau}\big(\beta_a(\tau)-\beta_b(\tau)\big).
$$

Modulo $q$, $\beta_a$ is the indicator that $a$ occurs. Thus in the subgroup enumerator the difference of marked factors is $(B_{h_a}-1)B_{h_b}-B_{h_a}(B_{h_b}-1)=B_{h_a}-B_{h_b}$. Formula (5) gives

$$
(-1)^{r-1}\mathcal L_{a,b}(c_h)\equiv W_{r-1}(h)-W_r(h)\pmod q .
$$

At $|h|=2r-2$, the latter difference is already zero over the integers. Mark a simple submodule at $a$ or $b$ inside $\tau$ first. In its quotient of weight $2r-3$, submodules of weights $r-2$ and $r-1$ have equal totals by duality. This flag count is a Hall polynomial identity. Consequently $(-1)^{r-1}\mathcal L_{a,b}$ modulo $q$ descends to the second boundary. A weight-$(r-2)$ target contributes zero to both weights, and $J_{r-1}(s)$ has just its top term at weight $r-1$ with the prescribed scalar mark. Taking a fixed $b$ and all $a\ne b$ detects $q$ independent coordinates modulo $q$.
