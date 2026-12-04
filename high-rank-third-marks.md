# A weight-four certificate for every third boundary

Let $q=p^f$, $X=-q$ and $r\ge6$. In the quotient $Q_r=S_r/L_{r,2r-3}$, each of the $q(q+1)-1$ independent differences of nonscalar weight-two marks can be detected modulo $q^2$. The same 94 Laurent polynomial identities suffice for all source ranks and all prime powers.

## The weighted group mean

Use $I_\lambda$ for a signed Hall injection, $B_{\lambda\rho}$ for its subgroup counts, and $e_\lambda=I_\lambda(\lambda)=(-1)^{|\lambda|}|C_{U_{|\lambda|}(q)}(g_\lambda)|$ for the signed automorphism order. The local Hall parameter on an orbit of degree $d$ is $X^d$. In the following group averages, class labels are the inverse matching types as in the [marked presentation](rank-five-third-presentation.md).

**Intersection identity.** The signed generating series of the group means of two injection functions is
$$
 \sum_{j\ge0}(-u)^j\operatorname{avg}_{U_j(q)}(I_\lambda I_\sigma)
 =\frac{u^{|\lambda|}}{1+u}
   \sum_{\rho} B_{\lambda\rho} I_\rho(\sigma)u^{|\sigma|-|\rho|}. \tag{1}
$$
For a pair of injections of modules $A,B$ into the same ambient module, the kernel of the sum map from $A\oplus B$ is the graph of an identification of two submodules, up to the fixed sign on one component. For intersection type $\rho$ there are $B_{A\rho}$ choices of the submodule of $A$, then $I_\rho(B)$ injective identifications into $B$. For each graph, injecting the quotient of $A\oplus B$ by the graph counts the original pairs exactly once. Its dimension is $|A|+|B|-|\rho|$. The group mean of an injection from a type of weight $w$ on $U_j$ is $(-1)^w$ for $w\le j$, and zero for $w>j$, giving the series $u^w/(1+u)$. This argument uses ordinary module counts at positive local parameters. The product coefficients in the injection basis are polynomials, since the unitriangular Hall change of basis carries the homomorphism-column product to direct sum of targets. Thus the identity for their sums at each weight specializes orbit by orbit at $X^d$. This gives (1). [Signed mean identity](boundary-all-q.md#mean-detector) · [Intersection formula at fixed source rank](rank-five-third-presentation.md#rank-five-primes-away-from-qm)

## The correction of weight four

Fix two marked orbits. With $a,b$ distinct scalars, write $J_a$ for the length-two Jordan type at $a$, $D_a=a\oplus a$, $ab=a\oplus b$, and $H$ for a simple degree-two orbit when it exists. With each symbol interpreted as a unit vector, use the arrays $v=(v_\nu)$
$$
 J_a-J_b+(1-X)(D_a-D_b),\quad
 ab-J_a-D_a-XD_b,\quad
 H-J_a-(1-X)D_a .
$$
Define $v(\lambda)=\sum_{|\nu|=2}v_\nu B_{\lambda\nu}$. The [pure-removal cancellation](rank-five-third-detectors.md#pure-removal-of-a-submodule-of-weight-two) gives
$$
 \sum_{|\nu|=2}\frac{v_\nu}{e_\nu} I_\rho(\nu)=
 \begin{cases}v_\rho&|\rho|=2,\\0&|\rho|\ne2.\end{cases} \tag{2}
$$
For instance, a line at $a$ on $J_a,D_a$ has injection counts $X-1,X^2-1$ and the automorphism orders are $X(X-1),X(X-1)^2(X+1)$. These cancel for coefficients $1,1-X$. In top weight the injections are diagonal.

For each array there are Laurent polynomials $d_\sigma(X)$ on types $\sigma$ of **weight four** on the same two orbits for which
$$
 \sum_{|\sigma|=4} d_\sigma(X) I_\rho(\sigma;X)
 -\mathbf1_{|\rho|=2}v_\rho\ \in X^2\mathbb Z[X]. \tag{3}
$$
Interpret the right-hand moment as zero for $|\rho|\ne2$. For $|\rho|>4$, or if $\rho$ meets an unmarked orbit, both sides of the moment comparison vanish. For the remaining types the following finite calculation proves (3) in the Laurent polynomial ring before specialization. The [coefficient table and verifier](test/high-rank-third-marks.py) specify every $d_\sigma$. All have lowest degree at least $-2$.

~~~sh
python -B -S test/high-rank-third-marks.py
~~~

| Array | Nonzero weight-four terms | Injection types checked |
|---|---:|---:|
| $J_a-J_b$ with its scalar-double corrections | 8 | 38 |
| $ab-J_a$ with its corrections | 8 | 38 |
| $H-J_a$ with its correction | 5 | 18 |

For example, the last array uses the following five terms. For a partition at $a$ the quadratic orbit is empty, and conversely.

| Orbit | Partition of its local size | $d_\sigma(X)$ |
|---|---|---:|
| $a$ | $(1,1,1,1)$ | $-2X^{-1}+2-X$ |
| $a$ | $(4)$ | $X^{-1}-1+X$ |
| $a$ | $(3,1)$ | $-X^{-2}+X^{-1}$ |
| $a$ | $(2,2)$ | $X^{-2}$ |
| $H$ | $(1,1)$ | $-1$ |

The verification expands injections by choosing independent socle images of the cyclic summands, then lifting these images. It checks all coefficients below degree two, including the negative powers. At $q=2$ there are no quadratic orbits. The first two arrays use only scalars and their identities still hold.

## Descent and independence in every rank

Define a rational class function, evaluated on whatever source rank is being averaged, by
$$
 W=\sum_{|\nu|=2}\frac{v_\nu}{e_\nu}I_\nu
      -\sum_{|\sigma|=4}d_\sigma(-q)I_\sigma .
$$
Equations (1) and (2) show that the signed mean series after multiplying $I_\lambda$ by the first sum is exactly $u^{|\lambda|}v(\lambda)/(1+u)$. For the second sum, (3) gives the same series times $u^2$ modulo $q^2$, since the surviving intersections have weight two and $|\sigma|-2=2$. All these mean coefficients are in $\mathbb Z_{(p)}$, even when an individual weight in $W$ has a pole at $X=0$. Hence
$$
 \sum_{j\ge0}(-u)^j\operatorname{avg}_{U_j(q)}(I_\lambda W)
  \equiv u^{|\lambda|}(1-u)v(\lambda)\pmod{q^2}.
$$
Taking minus the coefficient of $u^r$ gives an actual rank-$r$ functional $F\mapsto(-1)^{r+1}\operatorname{avg}_{U_r(q)}(F W)$ on the stable lattice. On the injection basis it is $v(\lambda)$ in weight $r-1$, $-v(\lambda)$ in weight $r$, and zero in every other weight.

On an actual target column $c_h$ the value is $V_{r-1}(h)-V_r(h)$ modulo $q^2$, where $V_i=\sum_{|\lambda|=i}B_{h\lambda}v(\lambda)$. For $|h|=2r-3$, first mark a submodule of weight two inside the flag. In its quotient of weight $2r-5$ the remaining weights are $r-3$ and $r-2$. Complementarity gives equality of their total counts, also after signed specialization. Thus the functional descends to $Q_r$.

Fix a scalar $b$. Relabelling and summing the three arrays gives every nonscalar difference $t-J_b$ with its scalar-double correction. On the [explicit weight-$(r-1)$ witnesses](rank-five-third-detectors.md#independent-coordinates-and-witnesses) the scalar doubles are absent and these functionals give the $q(q+1)-1$ unit directions. They vanish in weights at most $r-2$. Consequently their residues can be prescribed independently and then the scalar and common coordinates can be corrected in lower weights. The computation through weight four in (3) is the only finite certificate needed here as $r$ varies.
