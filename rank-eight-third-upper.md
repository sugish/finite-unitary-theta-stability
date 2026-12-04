# The common generator at rank eight and above

Let $q=p^f$, $X=-q$ and $Q_{r,p}$ be the defining-characteristic part of $S_r/L_{r,2r-3}$. Write $x$ for the common image of the injections of weight $r-3$. Then
$$
 q^2 x=0\quad(r=8),\qquad x=0\quad(r\ge9).
$$
The first bound allows a direction of order $q^2$ to return after it vanishes at rank seven. The second excludes that direction in every later rank. The [transfer relations](rank-six-third-upper.md#transfer-from-the-residual-rank-two) already kill $q(u+x)$, $qy_a$ and $q^2z_\mu$ at every $r\ge6$. Their regular-target relation gives $q^{r-4}x=0$, so $q^{r-4}$ annihilates the entire primary group before the sharper bounds below.

## Rectangular targets and their subgroup series

All series below are truncated after total degree $r$ and their coefficients are taken in $\mathbb Z_{(p)}$ modulo $q^{r-4}$. At an orbit of degree $d$, write $v=t^d$ and $Y=X^d$. A target with $j$ Jordan blocks of length $r$ there has local subgroup series
$$
 L_j(v;Y)=\prod_{i=0}^{j-1}(1-Y^iv)^{-1}.
$$
Indeed, at a positive field size, quotient submodules of a given colength in a free rank-$j$ power series module are counted by triangular bases with diagonal entries of valuations $n_1,\ldots,n_j$. For fixed diagonal there are $Y^{\sum(i-1)n_i}$ choices of the off-diagonal entries. All quotients of length at most $r$ factor through reduction modulo the uniformizer to power $r$. Duality gives the same counts for submodules of each size in the finite rectangle. This polynomial identity specializes at $Y=X^d$.

If one also marks a submodule of type $\tau$ inside the submodule being counted, the series becomes $B_{(r^j),\tau}v^{|\tau|}L_j(v;Y)$ to the required precision in $v$ (here $|\tau|$ is local size). For each initial choice of the mark, its quotient still has $j$ blocks of lengths at least $r-|\tau|$, permitting zero lengths. Thus the remaining submodules up to size $r-|\tau|$ have the same counts as in a free rectangle. This proves the marked formula by counting flags.

We use $N=\binom r2+r$ blocks at each included orbit of degree at most $r$. Write $L_\infty(v;Y)=\prod_{i\ge0}(1-Y^iv)^{-1}$. In the coefficient ring $L_N=L_\infty$. The product of $L_\infty$ over all orbits is $1+t$ through degree $r$. Indeed the product over orbits at fixed $i$ is $(1+X^it)/(1+X^{i+1}t)$ by the unitary orbit-count identity, and these fractions telescope. The empty product at $j=0$ is one. At a scalar the infinite-rectangle mark counts for a line, a Jordan plane $J_a$, and a scalar double $D_a$ are respectively
$$
 1/(1-X),\quad 0,\quad 1/((1-X)(1-X^2)).
$$
Their finite-$j$ versions are $[j]_X=(1-X^j)/(1-X)$, $X^{j-1}[j]_X$ for $j\ge1$ (zero for $j=0$), and the Gaussian coefficient $\left[{j\atop2}\right]_X$. A mixed mark at two scalar orbits has the product of the two line counts. A simple degree-two mark has infinite-rectangle count $1/(1-X^2)$. [Hall subgroup formula](rank-five-third-local-mark.md#a-local-laurent-identity)

An included orbit contributes $X^{Nj_0}$ to the actual column when the matching source uses $j_0$ dimensions there. Thus modulo the localized stable lattice multiplied by $q^{r-4}$, the column of a target with these rectangles on the complement of an orbit set agrees with the indicator of sources supported in that set. Precisely, the difference divided pointwise by each class centralizer is divisible by $q^{r-4}$: the $p$-part of any centralizer divides $q^{\binom r2}$ and each nonzero difference is divisible by $q^N$. Centralizer-weighted indicators belong to the stable lattice. This pointwise argument also applies after multiplying the mask by any integer-valued column polynomial.

## Rank eight

Choose a scalar $a$ and a cubic orbit $P$ (available at every $q$). Form the alternating sum of the four large targets supported on the complements of $\{a,P\},\{a\},\{P\},\varnothing$, with signs $+,-,-,+$. As a function this selects precisely those sources using both $a$ and $P$ and no other orbit, to the precision just described. On these rank-eight sources the scalar dimension can only be two or five. The column $T=c_{J_8(a)}$ takes the value $X^k$ at scalar dimension $k$. Multiply the alternating sum by
$$
 (T-X^2)(T-X^5)=\sum_{j=0}^2 h_jT^j .
$$
The resulting stable function has class zero in $Q_{8,p}$. Its terms are actual columns since multiplying columns concatenates their targets.

Compute the same class by Hall expansion. Relative to the product over all infinite rectangles, the cubic orbit supplies $K_P=L_\infty(t^3;X^3)^{-1}-1$. For the term $T^j$ the scalar supplies $K_j=L_j(t;X)/L_\infty(t;X)-1=\prod_{i\ge j}(1-X^it)-1$. The second term comes from including the large scalar rectangle, whose $N+j$ blocks have the same series as $N$. Hence the total unmarked series is
$$
 F=(1+t)K_P\sum_{j=0}^2 h_j K_j
   \equiv X^2t^4(1+t)\pmod{X^3}.
$$
Here $K_P\equiv-t^3\pmod{X^3}$, $K_2\equiv-X^2t\pmod{X^3}$, $K_1\equiv0\pmod X$, $h_1=-X^2-X^5$ and $h_0=X^7$.

All marks disjoint from $a$ have series equal to a shift of $F$ times their rectangle counts. Marks involving $a$ require only the $j=2$ term modulo $X^2$. In this term the normalized scalar factor for a local mark is $b_2(1+K_2)-b_\infty$, times the mark's degree shift, where $b_j$ denotes its rectangle count. This factor is zero modulo $X^2$ for a line. For $J_a$ it is $X$ and for $D_a$ it is $-X$ modulo $X^2$. In particular a mixed mark meeting $a$ also has zero factor. The two exceptional terms have exactly the same shifted series up to opposite signs. Their contribution is a multiple of $X(z_{J_a}-z_{D_a})$. By the [scalar-double relation](rank-five-third-presentation.md#minimum-generator-count),
$$
 z_{D_a}=(1-X)z_{J_a}-X\sum_{b\ne a}z_{ab}-X(1-X)y_a.
$$
Thus all marked contributions vanish in $Q_{8,p}$, using the bounds on $y,z$.

The [four unmarked rows](rank-five-third-presentation.md) give $(F_5-F_8)x+(F_6-F_7)u$, where $F_i=[t^i]F$. Since $q(u+x)=0$ and all $F_i$ are multiples of $q^2$, this is $-[t^8](1-t+t^2-t^3)F$ times $x$. Its coefficient is $X^2$ modulo $X^3$. The entire class is zero, so this coefficient, which is $q^2$ times a $p$-adic unit, kills $x$.

The [finite-rectangle verification](test/rank-eight-third-upper.py) independently expands the rank-eight relation by the subgroup formula. Running `python -B -S test/rank-eight-third-upper.py` checks the common coefficient and the vanishing of the other coordinates at $q=2,3,4,5,8,9$.

## All ranks from nine

Omit just one orbit of degree $d=r-4\ge5$ from the large target. Since $d$ does not divide $r=d+4$, no rank-$r$ source can be supported there. Its class is zero. Write
$$
 C=1/L_\infty(t^d;X^d),\qquad F=(1+t)C .
$$
All scalar and two-box marks are disjoint from the omitted orbit. Thus they contribute shifts of $F$ times their infinite-rectangle counts. With $m=q+1$ the scalar counts satisfy $\sum_a y_a/m=-(u+x)$, and the two-box counts $w_\mu$ satisfy $\sum w_\mu z_\mu=u+x$ by the scalar-double relation. [Evaluation of the weighted sums](rank-six-third-upper.md#why-the-common-generator-disappears-in-rank-seven)

The unmarked contributions are $(F_{r-3}-F_r)x+(F_{r-2}-F_{r-1})u$. The marked terms add $(F_{r-3}-F_{r-1})(-u-x)+(F_{r-3}-F_{r-2})(u+x)$. Therefore the full class is
$$
 -[t^r](1-t+t^2-t^3)F\,x
 =-[t^r](1-t^4)C\,x .
$$
The coefficient $[t^r]C$ vanishes since $d\nmid r$. The coefficient $[t^{r-4}]C=-1/(1-X^d)$ is a unit at $p$. Hence $x=0$ in every $Q_{r,p}$ for $r\ge9$. At rank eight the proposed omission would have degree four, which divides eight: a source can then be supported entirely on the omitted orbit, as the rank-eight argument must allow.
