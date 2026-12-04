# Detecting one degree-two orbit modulo the characteristic square

Let \(q=p^f>2\), \(P\) be a degree-two orbit, \(b\) a scalar label, \(X=-q\), and \(m=1-X\). Use signed Hall subgroup counts \(B_{\lambda,\tau}\) at parameter \(X^d\) on each degree-\(d\) orbit. Define

\[
 v(\lambda)=B_{\lambda,P}-B_{\lambda,J_2(b)}-mB_{\lambda,b\oplus b},
 \qquad V_i(h)=\sum_{|\lambda|=i}B_{h,\lambda}v(\lambda).
\]

**Proposition.** There is a homomorphism \(S_5/L_{5,7}\to\mathbb Z/q^2\mathbb Z\) taking every column of weight at most five or exactly seven to \(V_4(h)-V_5(h)\pmod{q^2}\). It takes the witness \(Y_P\) to one, all \(Y_Q\) for other degree-two orbits to zero, and all the chosen scalar witnesses to zero.

The finite certificate uses integer polynomial coefficients independent of \(q\). To verify it, run

~~~sh
python -B -S test/rank-five-third-local-mark.py
~~~

It checks 504 local profile/weight identities through degree one in \(X\), including cancellation of every negative power. [Verifier and coefficient tables](test/rank-five-third-local-mark.py)

## A local Laurent identity

Use \(u=-T\), where \(T\) records source dimension in the group mean, and keep terms through \(u^5\). For a target profile \(\alpha=(h_b,h_P)\) of total dimension at most seven, put

\[
 B_b(u)=\sum_\sigma B_{h_b,\sigma}u^{|\sigma|},\qquad
 B_P(u)=\sum_\pi B_{h_P,\pi}u^{2|\pi|}.
\]

Here \(|\sigma|,|\pi|\) are local partition sizes. Let \(C_b,C_P\) be the same polynomials with each term multiplied respectively by \(B_{\sigma,(2)}+(1-X)B_{\sigma,(1,1)}\) at \(b\), and \(B_{\pi,(1)}\) at \(P\). Then \(D_\alpha=B_b C_P-C_b B_P\) is the signed generating polynomial for this mark on these two orbits.

Denote the empty-target series of local centralizer masses by \(H_b(u),H_P(u)\), including sign \((-1)^j\) in source dimension \(j\) because \(u=-T\). They have \(p\)-integral coefficients. For a scalar orbit the coefficient of \(T^k\) is \(q^{k(k-1)/2}/\prod_{j=1}^k(q^j-(-1)^j)\). For the degree-two orbit use the ordinary nilpotent mass at field size \(q^2\) and dimension \(2k\). In particular

\[
 H_b(u)\equiv(1-u)(1-Xu),\qquad H_P(u)\equiv1-u^2\pmod{q^2}.
\]

The coefficient of \(u^2\) at the scalar is \(X\pmod{q^2}\). [Local mass formula](high-rank-second-characteristic.md#local-averages-at-a-scalar)

For a two-orbit source type \(\nu=(\nu_b,\nu_P)\) put

\[
 e(\nu,\alpha)=\sum_{i,j}\min((\nu_b)_i,(h_b)_j)
                  +2\sum_{i,j}\min((\nu_P)_i,(h_P)_j).
\]

The verifier stores weights \(w_\nu(X)\in\mathbb Z[X,X^{-1}]\) such that for \(0\le k\le5\),

\[
 \sum_{|\nu|=k}w_\nu(X)X^{e(\nu,\alpha)}
  -[u^k](1-u^2)^2(1-u)(1-Xu)D_\alpha(u)
        \ \in X^2\mathbb Z[X]. \tag{1}
\]

One factor \(1-u^2\) will pair complementary weights and the other is the degree-two empty-target mass. The verifier enumerates all 84 partition pairs \(\alpha\) of total dimension at most seven. It computes the first sum from the table and independently computes all subgroup counts in \(D_\alpha\) by the subgroup formula. A Gaussian \({n\brack j}_X\) has constant coefficient one and linear coefficient one precisely for \(0<j<n\). The remaining power of the local parameter is \(\sum_i\tau'_{i+1}(\lambda'_i-\tau'_i)\) in \(B_{\lambda,\tau}\). The test checks every exponent of \(X\) from \(-k(k-1)/2\) through one. The table contains no lower powers. This verifies (1) before specialization, including when \(p=2\). For instance, at \(k=2\) the weights on \(((1,1),\varnothing),((2),\varnothing),(\varnothing,(1))\) are \(-X^{-1},1+X^{-1},-1\).

## A functional on the full source

Let \(c(\rho)\) denote the positive centralizer order, with \(c(\varnothing)=1\). Define on class functions on \(U_5(q)\)

\[
 \mathcal D(F)=
 \sum_{\substack{k+|\rho|=5\\\rho\ {\rm avoids}\ b,P}}
  \frac{(-1)^k}{c(\rho)}
   \sum_{\substack{|\nu|=k\\\nu\ {\rm supported\ at}\ b,P}}
                   w_\nu(-q) F(\nu\oplus\rho).
\]

For \(F=c_h\) the value factors over source orbits. The series of residual group means in the signed variable \(u\) is exactly

\[
 G_{\rm res}(u)=\frac{\prod_{O\ne b,P}B_{h_O}(u^{d_O})}
                     {(1+u)H_b(u)H_P(u)}.
\]

This follows from the [mean identity](boundary-all-q.md#mean-detector) and multiplicativity of centralizers after excluding the two orbits. In particular its coefficients are \(p\)-integral. By (1), for \(|h|\le7\) the local weighted sum in each weight is also \(p\)-integral. The functional on that column is the negative of the degree-five coefficient of the product of the local series and \(G_{\rm res}\), since the residual coefficient has sign \((-1)^{5-k}\). Reduce the product and cancel the two empty-target series to obtain

\[
 \mathcal D(c_h)\equiv-[u^5](1-u)D_\alpha(u)
      \prod_{O\ne b,P} B_{h_O}(u^{d_O})
       =V_4(h)-V_5(h)\pmod{q^2}.
\]

The weights at most five generate \(S_5\), so \(\mathcal D\) is \(p\)-integral on \(S_5\). For \(|h|=7\), mark each of the weight-two submodules first. Its quotient has weight five, in which submodules of weights two and three have equal totals. Thus \(V_4=V_5\) as integers. At weight four only the top term contributes. This proves the proposition. [Witnesses and integral two-box transfer](rank-five-third-detectors.md#independent-coordinates-and-witnesses)

For every degree-two orbit \(P\), this coordinate has the same values on the chosen witnesses as the map for \(u=\mathbf1_P-\mathbf1_{J_b}\) reduced modulo \(M=q^2-1\). Their product gives a unit coordinate of order \(q^2M\) on \(Y_P\) by the Chinese remainder theorem and vanishes on all the other chosen witnesses. Combined with the scalar and common coordinates it gives a surjection

\[
 S_5/L_{5,7}\twoheadrightarrow
 \mathbb Z/(q(q^4-1))\ \oplus\
 \left(\mathbb Z/(q^2(q^2-1))\right)^{(q+1)^2-1}.
\]

When \(q=2\) there is no degree-two orbit, and the scalar proof already yields the same bound. This calculation detects the full defining-characteristic part. The extra factor \(q^2-1\) in the order of the whole group comes from the primes dividing \(q^2-1\). [Scalar and common coordinates](rank-five-third-detectors.md) · [Other prime factors in rank five](rank-five-third-presentation.md)
