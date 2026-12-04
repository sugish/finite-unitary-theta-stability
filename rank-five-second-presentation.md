# Upper bounds two ranks before stability in every source rank at least five

Let $G_j=U_j(q)$ be the full Hermitian isometry group over $\mathbf F_{q^2}$, $S_r=L_{r,2r}(q)$ its stable lattice of Weil columns, and $Q=S_r/L_{r,2r-2}(q)$. Put $A=\mu_{q+1}$, $m=q+1$, and $M=q^2-1$. We use inverse orbit labels on the source, so that matching source and target labels contribute to the tensor fixed space. The additive class of a function $f$ is denoted by $[f]$. [Hall injections and the stable lattice](boundary-all-q.md#stable-lattice)

**Proposition.** Let $q$ be any prime power and $r\ge5$. Every weight-$(r-2)$ column has the same class $x$. Put $z_a=[c_{J_{r-1}(a)}]$ for each scalar $a$. These elements generate $Q$ and satisfy

$$
Mx=0,\qquad \sum_{a\in A}z_a=0,\qquad
\begin{cases}
q^2M z_a=0,&r=5,\\
qM z_a=0,&r\ge6 .
\end{cases}
$$

Thus there is a surjection $\mathbf Z/M\mathbf Z\oplus(\mathbf Z/(q^2M)\mathbf Z)^q\to Q$ at $r=5$, and $\mathbf Z/M\mathbf Z\oplus(\mathbf Z/(qM)\mathbf Z)^q\to Q$ at every $r\ge6$. The proof gives upper bounds on orders.

## Images of the top weights

For a type $h$ let $k_b(h)$ count its blocks at the scalar $b$, and put

$$
\beta_b(h)=\frac{(-q)^{k_b(h)}-1}{-q-1},\qquad t_b=z_b-x.
$$

The polynomial before specialization counts simple submodules of type $b$. The expansion $c_h=\sum_\lambda B_{h\lambda}I_\lambda$ is unitriangular. Write $N_i(h)=\sum_{|\lambda|=i}B_{h\lambda}$. We shall show

$$
[I_\lambda]=
\begin{cases}
0,& |\lambda|\le r-3,\\
x,& |\lambda|=r-2,\\
\sum_b\beta_b(\lambda)t_b,&|\lambda|=r-1,\\
-x-\sum_b\beta_b(\lambda)t_b,&|\lambda|=r .
\end{cases} \tag{1}
$$

An orbit of every degree at least three exists for each $q$. Padding a target of weight $j\le r-3$ by a simple orbit of degree $2r-2-j>r$ gives the same column at the boundary. Thus both the columns and injections of weights at most $r-3$ have zero image. If $C$ is simple on a degree-$r$ orbit, $c_C-1$ is supported on its single matching source class, where every weight-$(r-2)$ column is one. Thus $c_{h\oplus C}=c_h+c_C-1$ gives $[c_h]=-[c_C]=x$ for $|h|=r-2$, and then $[I_h]=x$ as well.

Fix a simple type $R$ on an orbit of degree $r-1$, and put $\delta=(-q)^{r-1}-1$. Its column is $1+\delta J$, where $J$ indicates the source classes matching $R$ together with a remaining scalar. Write $C_b$ for the class with remaining inverse label $b$. A block of length two on this orbit gives the same column and has weight $2r-2$. Hence $[\delta J]=0$. The product $c_{J_{r-1}(a)}c_R$ has boundary weight and its first factor is $1-m\mathbf1_{C_a}$ on the support of $J$. Consequently

$$
[m\delta\mathbf1_{C_a}]=z_a,\qquad \sum_a z_a=0,\qquad \sum_a t_a=-mx .
$$

For a weight-$(r-1)$ target $h$ omitting $R$, its column has value $1-m\beta_b(h)$ on $C_b$. Taking classes in the weight-$(2r-2)$ column $c_h c_R$ gives $[c_h]=\sum_b\beta_b(h)z_b$. This also holds when $h=R$, since both sides then vanish. Since $N_{r-2}(h)=N_1(h)=\sum_b\beta_b(h)$ by complementary-submodule duality, subtracting the proper Hall terms gives the weight-$(r-1)$ formula in (1).

For the last weight, choose a simple type $P$ on an orbit of degree $d=r-2\ge3$. A source of weight $r=d+2$ can have at most one local box on this orbit since $2d>r$. Thus $c_P=c_{J_2(P)}$. For every weight-two $\sigma$, the product $c_P c_\sigma$ has the same values as the boundary column $c_{J_2(P)\oplus\sigma}$, so its class vanishes. For a scalar $b$, $[c_P c_b]=z_b$ by the weight-$(r-1)$ column formula above. A type $\sigma$ of weight two is always disjoint from $P$, so

$$
 I_{P\oplus\sigma}=I_P I_\sigma,\qquad
 I_P=c_P-1,\qquad I_\sigma=c_\sigma-1-\sum_b\beta_b(\sigma)I_b.
$$

Here $[I_\sigma]=0$ and $[c_P I_b]=z_b-x=t_b$. This gives $[I_{P\oplus\sigma}]=-x-\sum_b\beta_b(\sigma)t_b$. Every weight-$r$ type containing $P$ is of this form.

Now let $|h|=r$ omit $P$. Multiply its actual Hall expansion by $I_P$. On disjoint orbits injection functions multiply, and $I_{P\oplus\lambda}$ vanishes for $|\lambda|>2$. Since $c_h c_P$ is a boundary column,

$$
[c_h]=-\sum_{|\lambda|\le 2} B_{h\lambda}[I_{P\oplus\lambda}].
$$

The substitutions just proved give coefficient $N_2(h)-1$ on $x$ and coefficient $-\beta_b(h)+\sum_{|\lambda|=2}B_{h\lambda}\beta_b(\lambda)$ on $t_b$. Subtracting the proper Hall terms uses $N_2(h)=N_{r-2}(h)$ and the identity

$$
\sum_{|\lambda|=2}B_{h\lambda}\beta_b(\lambda)
=\sum_{|\lambda|=r-1}B_{h\lambda}\beta_b(\lambda).
$$

Indeed mark a simple submodule at $b$ before counting the rest of the flag. In the quotient of weight $r-1$ the two sides count submodules of weights one and $r-2$, whose totals agree by duality. This applies at the signed parameters by polynomial specialization. It proves (1) for all types. By stable generation this also proves the generator assertion.

## Transferring the rank-two relation

Let $\mathcal T$ be the nonscalar types of weight two. We use [the rank-two identity](boundary-all-q.md#rank-two-identity)

$$
M I_\varnothing-\sum_{b\in A}I_b=\sum_{\sigma\in\mathcal T}I_\sigma.
$$

There are $N=qm$ terms on the right. For each fixed $b$, they give $\sum_{\sigma\in\mathcal T}\beta_b(\sigma)=m$, from $J_2(b)$ and the $q$ distinct scalar pairs containing $b$.

For a kernel type $\alpha$ of weight $r-2$ use [the Hall transfer](rank-three-all-q.md#lifting-the-rank-two-identity) $T_\alpha$. On a source of weight $r$ this sums over submodules of type $\alpha$, evaluates a function on the weight-two quotient, and multiplies by the signed automorphism count $a_\alpha$. For each injection its expansion is

$$
 T_\alpha I_\sigma=\sum_\kappa
       g^\kappa_{\sigma,\alpha}\frac{a_\alpha a_\sigma}{a_\kappa}I_\kappa ,
 \qquad |\kappa|=r-2+|\sigma|.
$$

Here $g^\kappa_{\sigma,\alpha}$ is the specialized Hall number for a submodule of type $\alpha$ with quotient $\sigma$. For each of the choices below and each $\sigma$ in the rank-two identity there is an integer $L$ such that in $L T_\alpha I_\sigma=\sum_\kappa h_\kappa I_\kappa$ one has

$$
h_\kappa\in\mathbf Z,\qquad
\sum_\kappa h_\kappa=L,\qquad
\sum_\kappa h_\kappa\beta_b(\kappa)=L\big(\beta_b(\sigma)+\beta_b(\alpha)\big).
\tag{2}
$$

On disjoint orbits the single coefficient of the unscaled transfer is one on $I_{\alpha\oplus\sigma}$.

* **The common direction in all ranks.** Take $\alpha=P$ of degree $r-2\ge3$. Its support is disjoint from every input of weight at most two, so (2) holds with $L=1$ and every $\beta_b(\alpha)=0$.
* **The scalar direction at $r=5$.** Take $\alpha=J_3(a)$. An input sharing $a$ has one local block $J_k(a)$, $k=1$ or $2$, because the rank-two scalar doubles have been excluded. Formula (2) holds with $L=q^2$.
* **The scalar direction at $r\ge6$.** Take $\alpha=J_1(a)\oplus P'$, where $P'$ is simple of degree $r-3\ge3$. The latter orbit does not overlap any input. The same two input types can meet the chosen scalar. Formula (2) holds already with $L=q$.

For the last two assertions we give the local calculation. At a positive local field size $X$ write $J_\ell=\mathbf F_X[t]/(t^\ell)$. For a local kernel $J_\ell$ and quotient $J_k$, put $j=\min(k,\ell)$. An extension with fixed endpoints is specified by lifting the quotient generator $v$ and writing $t^k v=b e$, where $e$ generates the kernel. Changing the lift changes $b$ by a multiple of $t^k$ in $J_\ell$, so the extension classes are the $X^j$ residues $b\bmod t^j$. With $i=\min(v_t(b),j)$ and $i=j$ for the zero residue, the middle module is $J_{k+\ell-i}\oplus J_i$ (omit $J_0$). This follows by diagonalizing its two relations over $\mathbf F_X[t]$: the first invariant factor is $\gcd(t^\ell,t^k,b)=t^i$ up to a unit.

The coefficient $g^\kappa_{J_k,J_\ell}a_{J_k}a_{J_\ell}/a_\kappa$ is the fraction of the extension classes with this middle type. Indeed the exact sequences with middle module fixed and both ends labeled number $g^\kappa_{J_k,J_\ell}a_{J_k}a_{J_\ell}$. The automorphisms of the middle module act with stabilizer the additive group $\operatorname{Hom}(J_k,J_\ell)$, of order $X^j$. Thus the coefficient for $0\le i<j$ is $(X-1)/X^{i+1}$, and that for $i=j$ is $1/X^j$. In particular the single-block middle type has coefficient $(X-1)/X$, and the two-block types have total coefficient $1/X$. Their line counts at the chosen scalar are $1$ and $1+X$, respectively, so the weighted count is $2=\beta_a(\sigma)+\beta_a(\alpha)$. Counts at all other scalars are unchanged. These rational identities hold at every positive field size and specialize to $X=-q$ without a zero denominator. The maximal $j$ for $\ell=3$ and the stated inputs is two, while for $\ell=1$ it is one. This proves the claimed choices of $L$.

Finally put $V_\alpha=\sum_b\beta_b(\alpha)t_b$ and $T=\sum_b t_b=-mx$. Apply $L T_\alpha$ to the rank-two identity, using (1) and (2) only after the coefficients are integers. Its image is

$$
LMx-L(T+m V_\alpha)=-LNx-L(mT+N V_\alpha).
$$

Since $N-m=M$ and $N=qm$, this gives $LM(x+V_\alpha)=0$. The common kernel has $V_\alpha=0$. Each scalar choice has $V_\alpha=t_a$ and hence $x+V_\alpha=z_a$. These are exactly the relations in the proposition.
