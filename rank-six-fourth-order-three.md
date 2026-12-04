# Primes of order three at the fourth boundary

**Theorem.** If $\ell$ is a prime with $\operatorname{ord}_\ell(-q)=3$, the group $Q=S_6/L_{6,8}$ has trivial $\ell$-primary torsion. In particular the factors $q^2-q+1$ at primes of this order give no extra conditions on character-value recovery.

Put $k=\mathbf F_\ell$, $\mathcal O=\mathbf Z_{(\ell)}$, $m=q+1$ and $X=-q$. Here $\ell\ge7$, $m$ is a unit, and $q>2$ since $(-2)^3-1=-9$. Write $c_\tau$ for the positive centralizer order, $e_\tau=(-1)^{|\tau|}c_\tau$, $I_\tau=e_\tau B_{\cdot\tau}$, $J_\tau=(-1)^{|\tau|}I_\tau$ and $\beta_i(\lambda)=B_{\lambda i}$ for a scalar $i$. We prove that every $f:Q\to k$ is a multiple of the [primitive integral free coordinate](fourth-boundary-detectors.md#an-integral-obstruction-on-the-original-character-values). This suffices because the [free rank is one](fourth-boundary-rational.md#rank-six). We use the [six marked rows](fourth-boundary-presentation.md#the-six-families-of-coordinates), writing $x,u,y_i,v_i,z_\mu,t_\nu$ for their values under $f$. The indices $\mu,\nu$ have weights two and three respectively.

## The exceptional coefficients on the top indicators

All centralizers of weights zero through two are units. The only weight-three types with nonunit centralizer are the simple cubic types $P$ and the scalar semisimple triples $S_a=a^{\oplus3}$. Indeed a local automorphism factor $X^{bj}-1$ on an orbit of degree $b$ can be nonunit only when $3\mid bj$, and $j$ is bounded by the multiplicity of an equal block size. At weight three this forces $bj=3$ and block length one. Each such type $A$ has all its nonempty proper marks zero in $k$: for $S_a$ these marks are the two Gaussian coefficients $1+X+X^2$.

We first prove that $t_A$ is constant on these types. For a kernel type $\alpha$ of weight four, transfer the rank-two constant identity $1=\sum_{|\mu|=2} I_\mu/e_\mu$. The [normalized Hall transfer](rank-five-third-presentation.md#all-ranks-primes-away-from-qm) yields
$$
 I_\alpha=\sum_{|\mu|=2}\frac1{e_\mu}
     \sum_{|\lambda|=6} p^{\lambda}_{\mu,\alpha}\,I_\lambda,\qquad
 p^\lambda_{\rho,\kappa}=g^\lambda_{\rho,\kappa}
                 e_\rho e_\kappa/e_\lambda .
$$
The normalized Hall coefficients $p$ are $\ell$-integral, since their denominators divide powers of $q$. The extension identity for a submodule of type $\tau$ is
$$
 \sum_\lambda p^\lambda_{\mu,\alpha} B_{\lambda\tau}
   =\sum_{\rho,\kappa}p^\tau_{\rho,\kappa} B_{\alpha\kappa}B_{\mu\rho}.
 \tag{1}
$$
For ordinary parameters, realize an extension by a block upper triangular endomorphism with fixed diagonal types $\alpha,\mu$ and uniformly chosen upper block. Fix a submodule of type $\kappa$ in $\alpha$ and one of type $\rho$ in $\mu$. A subspace with that intersection and image is specified by a linear map from the latter subspace to $\alpha/\kappa$. For each map, stability fixes the restriction of the upper block modulo $\kappa$, with probability the reciprocal of the number of maps. Conditional on stability the component into $\kappa$ is still uniform, so the induced submodule has type $\tau$ with probability $p^\tau_{\rho,\kappa}$. This proves (1) on each orbit. The Hall identities specialize at the signed parameters and multiply over distinct orbits.

After summing (1) over $\mu$ with weights $1/e_\mu$, the coefficient of $B_{\alpha\tau}$ is one, by the rank-two class equation. Every other term has $|\kappa|<|\tau|$. Compare $\alpha=A\oplus i$ with $P_0\oplus i$ for a fixed cubic $P_0$, choosing $i\ne a$ for a scalar triple. Through weight two their marks agree in $k$. In weight three the difference is the indicator of $A$ minus the indicator of $P_0$, since all proper nonempty marks of the packets vanish. Their weight-four row values are therefore both $v_i$. In the transferred top row formula the only difference is $-t_A+t_{P_0}$, proving the claim. The free coordinate has $t_\nu=\sum_i\beta_i(\nu)-1$, hence $t_A=-1$ for every packet over $k$. Subtract a multiple so that $t_A=0$.

## The Gram equations

Choose $w_\lambda\in k$ through weight three satisfying
$$
 w_0=-x,\qquad mw_i=-y_i,\qquad
 c_\mu w_\mu=-z_\mu,\qquad c_\nu w_\nu=-t_\nu .
$$
The last equation is solvable on the packets by normalization. Set $V=\sum w_\lambda J_\lambda$ and $\Delta=f-\langle V,\cdot\rangle_6$. The pairing is defined by lifting coefficients and reducing the integral injection Gram matrix. It agrees with $f$ on every top indicator because $\langle J_\rho,J_\lambda\rangle_6=c_\rho B_{\lambda\rho}$ at $|\lambda|=6$. Thus $\Delta$ vanishes on the top span. It vanishes also in weights four and five: transfer the constant in residual rank two or one, where all centralizers are units. Put
$$
 W_j=\sum_{|\lambda|=j}w_\lambda,\qquad
 T_\rho=c_\rho\sum_\lambda B_{\lambda\rho} w_\lambda,\qquad
 E_i=m\sum_{|\nu|=3}\beta_i(\nu)w_\nu .
$$
In the [intersection formula](high-rank-third-marks.md#the-weighted-group-mean) for $\langle J_\lambda,V\rangle_6$, a term $B_{\lambda\rho}c_\rho B_{\sigma\rho}w_\sigma$ occurs exactly when $|\lambda|+|\sigma|-|\rho|\le6$. Testing this formula on simple types of degrees five and four gives $W_0+W_1=u$ and $W_0+W_1+W_2=0$. Hence $W_2=-u$. At weight five the empty term is $u$, the line terms have coefficients $T_i-E_i$, and the cubic terms have coefficients $T_\nu=-t_\nu$. Comparing with $f(J_\lambda)=u+\sum_i v_i\beta_i(\lambda)-\sum_\nu t_\nu B_{\lambda\nu}$ gives
$$
 \sum_i(v_i-T_i+E_i)\beta_i(\lambda)=
     \sum_\mu T_\mu B_{\lambda\mu}.
$$
Taking $\lambda=P_4\oplus i$, then $\lambda=P_3\oplus\mu$ for each plane type, gives $v_i=T_i-E_i$ and $T_\mu=0$. Here $P_j$ denotes any simple type of degree $j$. At weight four the empty term is zero and all nonempty terms are present. Comparing with $f(J_\lambda)=\sum_i v_i\beta_i(\lambda)+\sum_\mu z_\mu B_{\lambda\mu}$ gives
$$
 \sum_\nu t_\nu B_{\lambda\nu}+\sum_\mu z_\mu B_{\lambda\mu}
       =\sum_i E_i\beta_i(\lambda).
 \tag{2}
$$
Taking $\lambda=P_3\oplus i$ gives $E_i=0$, since $t_{P_3}=0$.

## The Hall relation and the last two weights

Use the ordinary commutative Hall product at the orbit parameters $X^{|O|}$ over $k$ and write $h_j=\sum_{|\tau|=j}[\tau]$. The left side of (2) is the coefficient of $[\lambda]$ in
$$
 h_1\sum_\nu t_\nu[\nu]+h_2\sum_\mu z_\mu[\mu]=0.
$$
This Hall algebra is polynomial in the semisimple types $[(1^j)_O]$. In one orbit, multiply the classes of the semisimple factors whose dimensions are the successive column lengths of a partition $\lambda$. Any contributing module has radical powers no larger in dimension than those of $\lambda$, since a filtration with those semisimple quotients bounds the dimensions of its radical powers. In type $\lambda$ the radical filtration is the unique such flag, giving coefficient one. The triangular change to partition classes is therefore invertible over $k$. Products over disjoint orbits give the assertion in all weights. The linear polynomial $h_1=\sum_i[i]$ is prime. The independent variable $[P_2]$ of any simple degree-two orbit occurs with coefficient one in $h_2$; such an orbit exists for $q>2$. Consequently $h_1\nmid h_2$. The relation has the form $\sum_\mu z_\mu[\mu]=h_1\sum_i b_i[i]$, $\sum_\nu t_\nu[\nu]=-h_2\sum_i b_i[i]$, or
$$
 z_\mu=\sum_i b_i\beta_i(\mu),\qquad
 t_\nu=-\sum_i b_i\beta_i(\nu).
$$

Lift the $b_i$ to $\mathcal O$. In the choice of $V$, take $w_\nu$ to be the reduction of $\sum_i b_i\beta_i(\nu)/c_\nu$. These fractions are integral at $\ell$: on simple cubics the numerator vanishes, and on $S_a$ the factor $1+X+X^2$ cancels the full $\ell$-part of $c_{S_a}$. This choice preserves $E_i=0$ since $\beta_i$ vanishes on the packets in $k$. The plane coefficients are the reductions of $-\sum_i b_i\beta_i(\mu)/c_\mu$. Over the rationals the first group moment at rank two is $\mathbf E_2\beta_i=1/m$ and the second at rank three is $\mathbf E_3(\beta_i\beta_j)=(1+m\mathbf1_{i=j})/m^2$, by the intersection formula. Summing the integral lifts before reduction gives
$$
 -u=W_2=-\sum_i b_i/m,\qquad
 0=E_i=\sum_j b_j/m+b_i .
$$
Thus $b_i=-u$ for each of the $m$ scalars, whereas their sum is $mu$. Since $2m$ is a unit, $u=b_i=0$ and $z_\mu=t_\nu=0$.

Now take $V=-x-\sum_i y_iJ_i/m$. The preceding weight-four and weight-five comparisons still apply, as this choice preserves the top values. They give $W_0+W_1=0$ and $v_i=T_i=-y_i$. At weights up to five $\langle J_\lambda,V\rangle_6=-\sum_i y_i\beta_i(\lambda)$. Therefore $\Delta$ vanishes in weight three and has value $x+\sum_i y_i\beta_i(\mu)$ on each $J_\mu$ of weight two. In residual rank four, $1+\sum_i I_i/m$ belongs to the localized top span: every nonunit centralizer consists of a single three-dimensional packet and one residual scalar, whose signed line count gives $-m$ modulo the full $\ell$-part of the centralizer. Transferring this identity at a weight-two kernel puts $I_\mu$ in the sum of the top and weight-three spans in rank six. [Residual rank-four identity and transfer](rank-five-third-presentation.md#all-ranks-primes-away-from-qm)

It follows that $x+\sum_i y_i\beta_i(\mu)=0$ for every plane type. Using the single block $J_2(i)$ gives $x+y_i=0$, and using $i\oplus j$ for $i\ne j$ gives $x+y_i+y_j=0$. Hence $x=y_i=v_i=0$. The normalized functional vanishes on all six families. This proves the theorem.
