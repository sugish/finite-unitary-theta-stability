# Four finite unitary theta lifts at every target rank

Write $U_r=U_r(2)$ for the unitary group of the standard Hermitian form on $\mathbf F_4^r$. Choose $\alpha\in\mathbf F_4^\times$ of order three, $\zeta=\exp(2\pi i/3)$, and $\chi\in\widehat{U_1}$ with $\chi(\alpha)=\zeta$. Use the full multiplicity-space character at every step. Its normalization is

$$
 K_{a,b}(g,h)=(-1)^{ab}(-2)^{\dim_{\mathbf F_4}\ker(g\otimes h-I)},\qquad
 \Theta_{a,b}(f)(h)=|U_a|^{-1}\sum_{g\in U_a}\overline{f(g)}K_{a,b}(g,h).
$$

This is the finite unitary Weil character in Gérardin's normalization. The two scalar matrices $\alpha I$ act identically on the tensor product, so the multiplicity space of an input with central character $\chi$ again has central character $\chi$. The kernel is real, so conjugating the input conjugates the output. [Gérardin](https://doi.org/10.1016/0021-8693(77)90394-5) · [The previous two- and three-lift cases](https://github.com/sugish/cubic-lattice-oscillations/blob/v0.1/finite/README.md)

**Theorem.** Set $\sigma_1=\chi$, $\sigma_{j+1}=\Theta_{j,j+1}(\sigma_j)$ for $j=1,2,3$, and $F_n=\Theta_{4,n}(\sigma_4)$. For every $n\ge5$ the ideal generated in $\mathbf Z[\zeta]$ by $F_n(h)-\overline{F_n(h)}$, over all $h\in U_n$, is exactly $(1-\zeta)$. With $t=(-2)^n$, the dimension and its 3-adic valuation satisfy

$$
 F_n(1)=\frac{(t-1)(t-4)(t^2-14t+64)}{1728},
 \qquad v_3(F_n(1))=v_3(n)+v_3(n-2).
$$

Thus at $n=3^k$, $k\ge2$, the dimension has 3-adic valuation $k$ while the difference ideal stays fixed. The number of lifts throughout this family is four.

## The finite calculation

For $0\le j\le4$, sum $\overline{\sigma_4(g)}$ over the matrices in $U_4$ with $\dim\ker(g-I)=j$, and call the result $S_j$.

| $j$ | 0 | 1 | 2 | 3 | 4 |
|---|---:|---:|---:|---:|---:|
| Matrices | 44,224 | 29,480 | 3,930 | 125 | 1 |
| $S_j$ | 11,520 | −16,920 | 6,210 | −855 | 45 |

At rank five take $h_5=\operatorname{diag}(1,\alpha,B)$, where

$$
 B=\begin{pmatrix}
 \alpha^2&\alpha^2&\alpha^2\\
 \alpha^2&\alpha&1\\
 \alpha^2&1&\alpha
 \end{pmatrix}.
$$

The columns of $B$ are orthonormal over $\mathbf F_4$. Grouping the same summands $\overline{\sigma_4(g)}$ by $j=\dim\ker(g\otimes h_5-I)$ now gives $(1+\zeta)$ times $-3240,-3510,945,5805$ at $j=1,2,3,4$ respectively. The other sums vanish. Multiplication by $(-2)^j$ and division by $|U_4|=77760$ give $F_5(h_5)=1+\zeta$.

Both the fixed-space sums $S_j$ and the value $F_5(h_5)$ were checked by direct finite-field matrix arithmetic and by unitary conjugacy types. To reproduce them directly, enumerate orthonormal bases to obtain the matrices of $U_1,U_2,U_3,U_4$. Starting from $\chi$, apply the displayed kernel at each stage, using Gaussian elimination over $\mathbf F_4$ for the nullity and integer pairs $a,b$ for $a+b\zeta$. In the $U_4$ sum one may evaluate on its 60 conjugacy classes and weight each value by the class size. The first three output dimensions are $1,6,45$.

## Proof for every target rank

At the identity of $U_n$ the tensor fixed-space dimension is $nj$ when $\dim\ker(g-I)=j$. Hence $F_n(1)=\sum_{j=0}^4 S_j t^j/77760$ for every $n\ge1$. Factoring the polynomial gives the displayed dimension formula. In particular $F_1(1)=1$, so the reverse lift $\Theta_{4,1}(\sigma_4)$ is the one-dimensional character $\chi$. For $n\ge5$, lifting the exponent at 3 gives $v_3(t-1)=1+v_3(n)$ and $v_3(t-4)=1+v_3(n-2)$. Since $t\equiv1\bmod3$, the quadratic factor is $6\bmod9$. Subtracting $v_3(1728)=3$ proves the valuation formula.

Every value of $F_n$ belongs to $\mathbf Z[\zeta]$. Indeed the formula gives a value in $\mathbf Q(\zeta)$, and an ordinary character value is an algebraic integer. For a value $a+b\zeta$, its difference from its conjugate is $b(\zeta-\zeta^2)=b\zeta(1-\zeta)$. At $n=5$ the value computed above has $b=1$, so it generates the required difference ideal.

For $n\ge6$, put $m=n-1$. There is a $C\in U_m$ whose eigenvalues all have exact order $N=2^m-(-1)^m$. For odd $m$, use multiplication by an element of order $2^m+1$ on $\mathbf F_{4^m}$ with Hermitian form $\operatorname{Tr}_{\mathbf F_{4^m}/\mathbf F_4}(xy^{2^m})$. For even $m=2s$, multiplication by a primitive element of $\mathbf F_{4^s}$ has matrix $A$ over $\mathbf F_4$. The matrix $\operatorname{diag}(A,(\bar A^T)^{-1})$ preserves the hyperbolic Hermitian form, with $\bar A$ obtained by squaring the entries. Each constructed form is nondegenerate and hence isometric to the standard form.

Every eigenvalue of $g\in U_4$ belongs to an orbit of length $d\le4$ under $x\mapsto x^{-2}$, by the unitary relation $g^{-1}=\bar g^T$. Its order therefore divides $\lvert(-2)^d-1\rvert\le15$. Since $N>15$, the matrix $g\otimes C$ never has eigenvalue $1$. It follows term by term that

$$
 F_n(1\oplus C)=\Theta_{4,1}(\sigma_4)(1)=1.
$$

Multiplying $1\oplus C$ by $\alpha I_n$ gives the character value $\zeta$, whose difference from its conjugate generates $(1-\zeta)$. This proves the theorem. The calculation concerns ordinary characters of finite groups and leaves the depth for an unbounded number of adjacent lifts open.
