# The primes of orbit order four, five and six

Let $Q=S_6/L_{6,8}$ and write $m=q+1$. For a prime $\ell\nmid q$, let $d$ be the multiplicative order of $-q$ modulo $\ell$.

**Theorem.** If $d=4$, the $\ell$-primary torsion of $Q$ is $(\mathbf Z/L)^m$, where $L=\ell^{v_\ell(q^2+1)}$. If $d=5$ or $d=6$, the $\ell$-primary torsion vanishes. For a combination $\sum_C n_C\chi(g_C)$ whose free obstruction vanishes, the local recovery test at $d=4$ is
$$
 L\ \bigm|\ \sum_C n_C(1-m B_{\lambda(C),a})\qquad\text{for each scalar }a.
$$
Here $\lambda(C)$ is the inverse matching type. The least $\ell$-power multiplier is $L$ divided by its gcd with all these integers. For example, at $q=2$ the part at $\ell=5$ is $(\mathbf Z/5)^3$, and the parts at $\ell=7,11$ vanish. At $q=3$ the part at $\ell=5$ is $(\mathbf Z/5)^4$.

## The residual source

Work over $\mathcal O=\mathbf Z_\ell$ and test characters of the additive lattice quotient with values in $D=\mathbf Q_\ell/\mathcal O$. Write $c_\rho$ for a positive centralizer order and $J_\rho=(-1)^{|\rho|}I_\rho$ for the positive signed injection, with values $c_\rho B_{\lambda\rho}$. Put $s=6-d$ and initially set $L=\ell^{v_\ell((-q)^d-1)}$. All centralizers through rank three are units since $d\ge4$.

For a source with nonunit centralizer, at a single orbit of degree $b\mid d$ there are $d/b$ equal blocks of length one. Removing this many leaves a unique type of weight $s$. Indeed the automorphism factors at degree $b$ include $(-q)^{bj}-1$ with $j$ at most the multiplicity of some block size. A nonunit requires $d\mid bj$. Since $6<2d$, this is possible only for $bj=d$ and a length-one block, and only one such factor occurs. It gives exactly $L$ as the $\ell$-part of the centralizer. Removing the blocks changes every Weil-column exponent by a multiple of $d$, so evaluations of each column, and hence of each injection, agree modulo $L$ with evaluations on the residual type. Every residual type occurs, for instance by appending a simple degree-$d$ orbit. [Centralizer formula](boundary-all-q.md#stable-lattice) · [Single-packet reduction in rank five](rank-five-third-presentation.md#rank-five-primes-away-from-qm)

Consequently the localized stable lattice modulo the span of the top normalized indicators is the module of functions on the rank-$s$ classes modulo $L$. Reduction has the stated kernel by division by centralizer orders, and the weight-$s$ injections give the residual indicators scaled by units. A functional $\Delta$ vanishing on all normalized indicators can thus be evaluated on each generating injection by its restriction to this residual source. Its outputs are killed by $L$. In particular $\Delta(J_\lambda)=0$ for $|\lambda|>s$.

## Removing the free character

Use the six families $x,u,y_a,v_a,z_\mu,t_\nu$ in the [fourth-boundary presentation](fourth-boundary-presentation.md). For a character $f:Q\to D$, the letters below denote its values on those generators. Subtract a multiple of the [primitive free coordinate](fourth-boundary-detectors.md#an-integral-obstruction-on-the-original-character-values) to arrange $u=0$. This normalization is unique, since the free coordinate is a unit on $u$. The values of $f$ on the top normalized indicators then agree with the pairing against
$$
 V=\sum_{|\rho|\le3} w_\rho J_\rho,\qquad
 w_\varnothing=-x,\quad m w_a=-y_a,\quad c_\mu w_\mu=-z_\mu,\quad c_\nu w_\nu=-t_\nu
$$
at weights zero, one, two and three respectively. This pairing is well-defined on the stable lattice modulo $\mathcal O$: use any lifts of the coefficients and the integral injection Gram matrix. Put $\Delta=f-\langle V,\cdot\rangle_6$. The preceding reduction applies.

Write $W_k=\sum_{|\mu|=k}w_\mu$ and $T_\rho=c_\rho\sum_\mu B_{\mu\rho}w_\mu$. The intersection formula is
$$
 \langle J_\lambda,V\rangle_6
 =\sum_\rho B_{\lambda\rho}c_\rho
   \sum_{\substack{\mu\\|\lambda|+|\mu|-|\rho|\le6}} B_{\mu\rho} w_\mu.
$$
In weights $|\lambda|\le3$ this is the full sum $\sum_\rho B_{\lambda\rho}T_\rho$. The mean of $B_{\lambda\rho}$ over the types of a group $U_j$, weighted by $1/c_\lambda$, is $1/c_\rho$ when $|\rho|\le j$. We perform these auxiliary means only in ranks at most three, where every denominator is a unit. [Signed Gram formula](high-rank-third-marks.md#the-weighted-group-mean)

Put $A=\Delta(1)$, so $T_\varnothing=-A$. Testing on simple types of degrees five and four gives $W_0+W_1=0$ and $W_0+W_1+W_2=0$: such a type meets no nonempty mark and its $\Delta$ vanishes. Hence $W_1=x$, $W_2=0$, and $W_3=-A$. The means of $f(J_\lambda)$ over weight-two and weight-three types are both $x$ by the table: the second is $-\sum_a y_a/m=W_1$. The increase in the Gram mean between these weights equals $\sum_{|\nu|=3}T_\nu/c_\nu=W_3$. The weight-three mean of $\Delta$ vanishes. Its weight-two mean is $A$ when $s=2$, by $\sum_{|\mu|=2}J_\mu/c_\mu=1$ on that residual source, and zero otherwise. Thus $W_3=A$ if $s=2$, and $W_3=0$ otherwise. As $\ell$ is odd, $A=W_3=0$ in all three cases.

Set $a_i=\Delta(J_i)$ for a scalar $i$, so $T_i=-a_i$. A simple cubic type $P_3$ gives $T_{P_3}=0$. For each $i$ set $E_i=m\sum_{|\nu|=3}B_{\nu i}w_\nu$. The two types $P_4\oplus i$ and $P_3\oplus i$ (with $P_j$ simple of degree $j$) both give $v_i$ from the table for positive injections. On the former the Gram formula gives $T_i-E_i$; the empty term is $W_0+W_1=0$. On the latter the empty term through weight two and the cubic term $T_{P_3}$ both vanish, leaving $T_i$. Hence $v_i=T_i$ and $E_i=0$.

In weight five the omitted terms from the full Gram sum are now zero: they are the empty-intersection terms $W_2+W_3$ and the line terms $\sum_i B_{\lambda i}E_i$. Comparing with the table, where $T_\nu=-t_\nu$ in weight three, therefore gives $\sum_{|\mu|=2}B_{\lambda\mu}T_\mu=0$. Taking $\lambda=P_3\oplus\mu$ isolates each $T_\mu$ with coefficient one. On a weight-two type it follows that
$$
 \Delta(J_\mu)=x+\sum_i B_{\mu i}a_i. \tag{1}
$$
If $s<2$, the left side is zero. Taking $\mu=J_2(i)$ for each $i$ and then $\mu=i\oplus j$ for distinct scalars gives $x=a_i=0$. Thus $\Delta$ vanishes on its entire residual source. If $s=2$, averaging (1) gives $x=-\sum_i a_i/m$, and (1) determines $\Delta$ from the $m$ residues $a_i$.

Finally, if $\Delta=0$ then $x=a_i=0$ as just seen and $\sum_i y_i=0$. The untruncated weight-three row gives $T_\nu=-\sum_i B_{\nu i}y_i$. The small Gram identity $\operatorname{avg}_{U_3}(B_{\nu i}B_{\nu j})=(1+m\mathbf1_{i=j})/m^2$ shows that $E_i=-y_i$. Thus all $y_i$ vanish, all $T_\rho$ vanish, and triangularity gives $V=0$. This proves that the torsion character is trivial for $d=5,6$ and for $d=4$ is determined by $m$ parameters killed by $L$.

## Realizing each residue at order four

Suppose $d=4$. Choose any $a_i\in D[L]$ and set $h=\sum_i a_i/m$. Use the same expression $V=h-\sum_i a_i J_i/m$ on ranks six and two. On each generating injection take the difference of the means of $VJ_\lambda$ in the two ranks. The first is a well-defined $\ell$-adic pairing on the stable lattice. The second is a functional on the residual source modulo $L$ by the single-packet reduction. Thus their difference acts on actual rank-six functions in $S_6$.

For weights zero and one, the two Gram sums coincide. At weight two the rank-two sum omits the empty intersection with the line terms and the difference is $-h$. In weights three through five the second mean vanishes and the first is $-\sum_i a_i B_{\lambda i}$. At weight six the first omits the empty intersections with the line terms and its value is $h-\sum_i a_i B_{\lambda i}$. Accounting for $J_\lambda=(-1)^{|\lambda|}I_\lambda$, the six families have values
$$
 (x,u,y_i,v_i,z_\mu,t_\nu)=(-h,0,a_i,-a_i,0,0).
$$
By the complementary-flag identity these functionals descend to $Q$. They prescribe the $m$ residues independently and their top values give precisely the recovery test. This completes the proof.
