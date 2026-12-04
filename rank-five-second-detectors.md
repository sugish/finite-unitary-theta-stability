# Scalar differences and the first boundary one source rank lower

For the full Hermitian isometry groups $G_j=U_j(q)$ let $S_j$ be the stable lattice of Weil columns, and write $A=\mu_{q+1}$ and $M=q^2-1$. The first boundary is cyclic; let $d_j$ be its order and normalize its coordinate $\psi_j:S_j\to\mathbb Z/d_j\mathbb Z$ by sending columns of weight $j-1$ to one. For $j\ge4$ the images of the Hall injections in weights at most $j-2$, exactly $j-1$, and exactly $j$ are $0,1,-1$. In particular $d_4=q^2M$ and $d_j=M$ for $j\ge5$. [First-boundary theorem](boundary-all-q.md#boundary-theorem) · [Exceptional rank four](rank-four-all-q.md)

**Proposition.** For every prime power $q$ and $r\ge5$, put $Q=S_r/L_{r,2r-2}$. There is a surjection

$$
 Q\longrightarrow \mathbb Z/M\mathbb Z\ \oplus\ (\mathbb Z/d_{r-1}\mathbb Z)^q .
$$

Fix a scalar label $b$. Any column $x$ of weight $r-2$ and the $q$ columns $y_s=c_{J_{r-1}(s)}$, $s\ne b$, map to the standard generators in that order. For $r=5$ this detects $q$ separate factors of order $q^2(q^2-1)$ alongside the common factor of order $q^2-1$. For $r\ge6$ a second family of local averages detects the same scalar coordinates modulo $q$. Combined with the upper relations, the resulting isomorphism has one factor of order $q^2-1$ and $q$ factors of order $q(q^2-1)$. [Local averages in the defining characteristic](high-rank-second-characteristic.md) · [Upper relations](rank-five-second-presentation.md)

## Averaging over extensions by a simple module

Use inverse eigenvalue labels on the source. Write $a_\lambda=I_\lambda(\lambda)$ for the product of local signed automorphism polynomials and $g^\kappa_{\nu,a}$ for the Hall number of submodules of scalar simple type $a$ with quotient $\nu$ in type $\kappa$. For rational class functions $f$ on the types of weight $r$, define a function on the types of weight $r-1$ by

$$
 (D_a f)(\nu)=\sum_{|\kappa|=r}g^\kappa_{\nu,a}\frac{a_\nu a_a}{a_\kappa}f(\kappa),\qquad a_a=-q-1 .
$$

**Simple extension identity.** For each injection column, with terms on the right evaluated on the smaller source,

$$
 D_a I_\lambda=I_\lambda+a_a\sum_\rho g^\lambda_{\rho,a} I_\rho . \tag{1}
$$

Only the orbit $a$ changes, so it suffices to prove the local formula with positive field size $X$ in the category of finite nilpotent $\mathbb F_X[t]$-modules. Use the same letters for modules and their types in this count. For any module $V$, the finite groups $\operatorname{Hom}(V,a)$ and $\operatorname{Ext}^1(V,a)$ have the same order. This follows for $V=\mathbb F_X[t]/t^k$ from its one-step free resolution, and then for all $V$ by direct sum. For an injection $U\hookrightarrow V$, pullback maps $\operatorname{Ext}^1(V,a)$ onto $\operatorname{Ext}^1(U,a)$, since $\operatorname{Ext}^2(V/U,a)=0$ over the polynomial ring in one variable.

An extension with fixed endpoints is $0\to a\to E\to\nu\to0$. Among extension classes with uniformly distributed class in $\operatorname{Ext}^1(\nu,a)$, the probability that $E$ has type $\kappa$ is $g^\kappa_{\nu,a}a_\nu a_a/a_\kappa$. Indeed the choices of maps with this middle term number $g^\kappa_{\nu,a}a_\nu a_a$. Changing the middle term coordinates acts with stabilizer $\operatorname{Hom}(\nu,a)$, by the maps $1+i u\pi$ on the short exact sequence with inclusion $i$ and quotient $\pi$. Divide the resulting orbit count by $|\operatorname{Ext}^1(\nu,a)|=|\operatorname{Hom}(\nu,a)|$.

Now average the number of injections $j:\lambda\hookrightarrow E$. When the image meets $a$ trivially, its projection is an injection $\lambda\hookrightarrow\nu$. For each prescribed such injection, the pulled-back extension splits with probability $1/|\operatorname{Ext}^1(\lambda,a)|$. It then has $|\operatorname{Hom}(\lambda,a)|$ lifts, so its contribution to the average is one. This gives $I_\lambda(\nu)$.

In the other case $j^{-1}(a)$ is a simple submodule $B$ of $\lambda$. Choose it with quotient of type $\rho$, choose an isomorphism $B\to a$, and prescribe the induced injection $\lambda/B\hookrightarrow\nu$. The pullback must now be the extension of $\lambda/B$ by $a$ obtained from $\lambda$ and the chosen isomorphism. Uniform pullback gives probability $1/|\operatorname{Ext}^1(\rho,a)|$ for this prescribed class. When it occurs, the number of endpoint-preserving isomorphisms between the two extensions equals $|\operatorname{Hom}(\rho,a)|$. Each such isomorphism gives one lift $j$. Thus the contribution is $g^\lambda_{\rho,a}a_a I_\rho(\nu)$ for each $\rho$. This proves (1) over every positive finite field. The local identity is rational in $X$ by the Hall and automorphism polynomials, so it specializes also at $X=-q$; those automorphism denominators are nonzero there. Restoring the other orbit factors gives (1) in the stated notation.

## An integral map between two different boundaries

For $a\ne b$ put

$$
 H_{a,b}=(D_a-D_b)/(-q-1).
$$

This is defined on actual class functions. The two unchanged terms $I_\lambda$ in (1) cancel, so $H_{a,b}$ sends $S_r$ integrally to $S_{r-1}$. Its effect on Weil columns is

$$
 H_{a,b}c_h=\sum_\gamma\bigl(g^h_{\gamma,a}-g^h_{\gamma,b}\bigr)c_\gamma,
 \qquad |\gamma|=|h|-1 . \tag{2}
$$

To check this, expand $c_h=\sum_\lambda B_{h\lambda}I_\lambda$. In $\sum_\lambda B_{h\lambda}g^\lambda_{\rho,a}$ one counts flags $a\subseteq\lambda\subseteq h$ with $\lambda/a$ of type $\rho$. Choosing $a$ first and then its submodule quotient in $h/a$ gives $\sum_\gamma g^h_{\gamma,a}B_{\gamma\rho}$. This is a local polynomial identity and remains valid after signed specialization. Terms with $|\lambda|>r$ cause no truncation issue, since their quotient by a simple has weight at least $r$ and its injection vanishes on a source of rank $r-1$.

For a boundary target $|h|=2r-2$, every term in (2) has target weight $2r-3=2(r-1)-1$. Hence the map

$$
 B_{a,b}=\psi_{r-1}\circ H_{a,b}:Q\longrightarrow \mathbb Z/d_{r-1}\mathbb Z
$$

is well defined. It sends every $x$ to zero since its target terms have weight $r-3$. For $y_s$ there is one simple submodule at label $s$, with quotient $J_{r-2}(s)$ whose column maps to one. Thus $B_{a,b}(y_s)=\mathbf1_{a=s}-\mathbf1_{b=s}$.

For the common coordinate take $F_b(f)=\psi_r(c_b f)$, where $c_b$ is the simple column. The product sends weight $2r-2$ to the first boundary $2r-1$. One has $F_b(x)=1$, and $F_b(y_s)=1-(q+1)\mathbf1_{b=s}$ by counting the codimension-one submodules of $J_{r-1}(s)\oplus b$. Since $M\mid d_{r-1}$, the homomorphism

$$
 G_b=F_b-\sum_{a\ne b} B_{a,b}\pmod M
$$

sends $x$ to one and every $y_s$, $s\ne b$, to zero. Together with the $B_{a,b}$ this proves the proposition.

## Values on source evaluations

For a class $C$ in $G_r$ with representative $g_C$, put

$$
 t_a(C)=\frac{1-(-q)^{\dim\ker(g_C-a)}}{q+1},\qquad k(C)=1-\sum_{a\in A}t_a(C).
$$

As usual the column for evaluation at $C$ is the normalized indicator $Z_C=|C_{G_r}(g_C)|\mathbf1_{C^{-1}}$. Its matching top injection is $(-1)^r Z_C$. Every $I_\rho$ in $H_{a,b}I_\lambda$ for $|\lambda|=r$ is a top injection at rank $r-1$ and maps to $-1$ under $\psi_{r-1}$. The total number of signed simple submodules at $a$ inside this inverse-labeled type is $t_a(C)$, the count of lines in its scalar eigenspace before specialization. Hence

$$
 B_{a,b}(Z_C)=(-1)^{r+1}(t_a(C)-t_b(C))\pmod{d_{r-1}}.
$$

Also $c_b$ multiplies $Z_C$ by $(-q)^{\dim\ker(g_C-b)}$, and $\psi_r(Z_C)=(-1)^{r+1}$. Subtracting the scalar coordinates gives

$$
 G_b(Z_C)=(-1)^{r+1} k(C)\pmod M .
$$

For any universally recoverable integral combination with coefficients $n_C$, it follows that $\sum_C n_C k(C)=0\pmod M$ and all the sums $\sum_C n_Ct_a(C)$ agree modulo $d_{r-1}$. The full criterion uses the same scalar formula with modulus $q^2M$ at $r=5$ and $qM$ at $r\ge6$. The additional characteristic coordinate in the latter range evaluates the same marked Hall coefficients, and the upper relations prove sufficiency. [Scalar marks](high-rank-second-characteristic.md#descent-and-the-values-on-generators) · [Upper relations](rank-five-second-presentation.md)
