# Marked Hall generators four ranks before stability

Let $S_r=L_{r,2r}$ be the stable lattice on the full unitary group $U_r(q)$ and set $n=2r-4$. For every prime power $q$ and $r\ge6$, the quotient $Q=S_r/L_{r,n}$ admits a presentation using source types only. The size of the generating set depends on $q$ alone. In particular, every difference of two normalized class indicators with identical signed counts of submodules of dimensions one, two and three vanishes in $Q$.

## The six families of coordinates

Use inverse source labels, signed Hall injections $I_\lambda$ and signed submodule counts $B_{\lambda\tau}$ with orbit parameters $(-q)^{|O|}$. In particular, $B_{\lambda,\varnothing}=1$. Let $K$ be the integer kernel of the map $e_\lambda\mapsto I_\lambda$ on the free group with basis the types of weight $|\lambda|\le r$, evaluated on the weight-$r$ source. The stable generation and triangular Hall expansion are as in the [stable-lattice theorem](boundary-all-q.md#stable-lattice).

Form the free group $W$ on the rows of the following table, with one generator for every indicated mark $\tau$. A scalar mark has dimension one.

| Mark $\tau$ | First weight $j$ | Paired weight $j'=n+|\tau|-j$ | Generator |
|---|---:|---:|---|
| Empty | $r-4$ | $r$ | $x$ |
| Empty | $r-3$ | $r-1$ | $u$ |
| Scalar $a$ | $r-3$ | $r$ | $y_a$ |
| Scalar $a$ | $r-2$ | $r-1$ | $v_a$ |
| Each type $\mu$ of weight two | $r-2$ | $r$ | $z_\mu$ |
| Each type $\nu$ of weight three | $r-1$ | $r$ | $t_\nu$ |

In $P_\lambda\in W$ the coefficient in a row is $B_{\lambda\tau}$ if $|\lambda|=j$, $-B_{\lambda\tau}$ if $|\lambda|=j'$, and zero otherwise. Extend by linearity to $P$ on the free group of source types. There are $2+2(q+1)+(q+1)^2+\#\{\nu:|\nu|=3\}$ generators before imposing source relations.

**Theorem.** The map $P$ is onto and induces an isomorphism
$$
 Q\simeq W/P(K).
$$
In particular, up to the common sign $(-1)^{r+1}$, the normalized inverse-class indicator at a source of matching type $\lambda$ maps to
$$
 x+\sum_a B_{\lambda a}y_a+\sum_\mu B_{\lambda\mu}z_\mu+
 \sum_\nu B_{\lambda\nu}t_\nu .
$$
Its pairing with an ordinary source character equals the required class value. Adding these elements with the prescribed coefficients treats arbitrary integer combinations, including when the image has infinite order.

## Boundary relations and the middle weights

Let $\mathcal B$ be the integer span of the formal expansions $\sum_{|\lambda|\le r} B_{h\lambda}e_\lambda$ of the weight-$n$ columns. Then $P(\mathcal B)=0$. Indeed, mark a fixed type $\tau$ inside $\lambda$ before counting its extension to a submodule of $h$. In the quotient by the mark, the two submodule sizes $j-|\tau|$ and $j'-|\tau|$ are complementary. Duality gives equality of their totals for each quotient type, first at ordinary finite-field parameters and then by polynomial specialization. This proves the cancellation in each coordinate.

We construct integral representatives of the generators in $Q$ so that the resulting $\phi:W\to Q$ satisfies $\phi(P_\lambda)=[I_\lambda]$. For $|\lambda|\le r-5$ the column can be padded by a simple orbit of degree $n-|\lambda|>r$ without changing its values. Thus these columns and, by triangularity, their injections vanish. An orbit of each degree at least three exists for every $q$. [Orbit construction](high-rank-all-q.md#images-of-the-three-highest-weights)

Treat the four weights $j=r-4,\ldots,r-1$ in increasing order. Put $k=j-r+4$, $d=n-j=r-k$, and fix a simple type $D$ of degree $d\ge3$. The new coordinates at this stage are exactly those indexed by $e=|\tau|\le k$ with $j<d+e$, one for each type $\tau$ of that weight. This describes the six rows above: $j$ is the smaller weight of the new pair and $d+e$ is the larger. All coordinates that occur for a previously treated source weight have already been chosen.

First suppose $2d>r$ and $d>k$. This covers all four stages for $r\ge7$ and the first three stages for $r=6$. Every type of weight $\le k$ omits $D$. On $D\oplus\tau$ all small submodule counts of weights $\le3$ are those of $\tau$, since $d>3$ in these cases. We arrange
$$
 \phi(P_{D\oplus\tau})=[I_{D\oplus\tau}]\qquad (|\tau|\le k).
$$

* If $d+e<j$, the identity is already established.
* If $d+e=j$, use the weight-$n$ column of $J_2(D)\oplus\tau$. Here $J_s(D)$ denotes one block of length $s$. Its only source subtype of weight at least $j$ is $D\oplus\tau$ with coefficient one, since $2d>r$. The previously treated rows and the formal cancellation of this boundary column give the identity.
* If $d+e>j$, the coefficient on the new generator for $\tau$ in $P_{D\oplus\tau}$ is $-1$ and all other marks of weight $e$ vanish. All smaller marks in that row have already been assigned: their complementary weight is $j-(e-e')<j$ for $e'<e$. All larger marks vanish. Use this unit coefficient to define the corresponding generator. This definition also expresses the formal generator as an integer combination of $P$-images, by induction.

If a type $h$ of weight $j$ omits $D$, the boundary column $c_{D\oplus h}$ has expansion equal to that of $c_h$ plus $\sum_{|\tau|\le k} B_{h\tau} I_{D\oplus\tau}$. There is only one box in its $D$-component. The weight-$j$ coefficient on $I_h$ in the expansion of $c_h$ is one and all the other terms there have smaller weight. Substituting the identities just obtained into the actual and formal boundary equations gives $\phi(P_h)=[I_h]$. Every $h$ of weight $j$ meeting $D$ is $D\oplus\tau$ with $d+|\tau|=j$ and has already been treated.

## The cubic orbit in rank six

At $r=6$, the fourth stage has $j=5$, $k=d=3$. A source of weight six can now have two boxes at $D$. Define the generator $t_D$ first using
$$
 P_{J_2(D)}=-x-t_D .
$$
There is precisely one submodule of type $D$ in $J_2(D)$ and no other nonempty submodule of weight at most three. This assignment gives the required actual identity and places $t_D$ in the formal integral image. For $|\tau|=2$ the boundary column of $J_2(D)\oplus\tau$ can contain the additional top subtype $J_2(D)$, with coefficient one. Its row has just been settled, leaving $D\oplus\tau$ with unit coefficient as before. For $|\tau|=0,1$ the rows are already known. For each remaining cubic type $\tau\ne D$, $D\oplus\tau$ has just two weight-three submodule types, $D$ and $\tau$, each with coefficient one. Define $t_\tau$ by its coefficient $-1$ in that row. This treats every new generator. Now use $c_{D\oplus h}$ for $h$ omitting $D$ and the preceding $J_2(D)\oplus\tau$ calculation for $h$ meeting $D$. This argument also works at $q=2$.

## The top weight

The final weight introduces no new coordinates. Fix any scalar $a$. Given a type $\lambda$ of weight $r$, increase its largest block at $a$ by $r-4$ to obtain a boundary type $h$, creating a single block of that length if $a$ is absent. Among weight-$r$ subtypes of $h$, the coefficient on $\lambda$ is one: at $a$ its Young diagram fills exactly the first columns of the enlarged diagram through its original largest part. The Hall subgroup formula for this full truncation gives one. All other orbits are filled completely.

Order the weight-$r$ types by decreasing total dimension at $a$, breaking ties by decreasing largest part there. In any other top subtype either some boxes at a different orbit are missing, forcing larger total dimension at $a$, or all other orbits are filled. In the latter case each part at $a$ except the first is bounded by the corresponding original part. If the first did not increase, equal total size would force the original partition. Hence every other top subtype occurs earlier in this order. Applying the actual and formal equations for $c_h$ solves the required row with coefficient one. This scalar argument avoids any assumption about the availability of a degree-two orbit.

The construction proves both surjectivity of $P$ and $\phi P(e_\lambda)=[I_\lambda]$. The stable-generation identification gives $Q=\mathcal F/(K+\mathcal B)$, where $\mathcal F$ is free on the types through weight $r$. The inclusion $\mathcal B\subseteq\ker P$ and the reverse inclusion $\ker P\subseteq K+\mathcal B$ proved by $\phi P$ show that $P^{-1}(P(K))=K+\mathcal B$. This proves the theorem.
