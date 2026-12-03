# A proof by class functions for the field of size two

For $G_r=U_r(2)$ put $H=L_{3,6}/L_{3,4}$, and use brackets for additive images in $H$. Here $A=\mu_3$ has three scalar labels and there is no degree-two orbit of $z\mapsto z^{-2}$. We give replacements for the two uses of a degree-two orbit in the [general presentation](rank-three-second-presentation.md). They give a proof of the presentation at $q=2$ by seven class types. The [integer Smith calculation](test/rank-three-second.py) provides an independent check.

## The repeated scalar

Let $u_a,v_a,w_a$ be the columns of $J_1(a),J_2(a),J_3(a)$. As in the general presentation, $[1]=0$, $[u_a]=x$ is independent of $a$, $[w_a]=0$, and $[v_a]=y_a$. These facts use orbits of degrees three and four, which exist here. Also $[v_a u_a]=-2y_a$ and $[v_a u_b]=y_a$ for $b\ne a$, since $w_a-v_a$ is supported only on the source $J_3(a^{-1})$. Write $Y=\sum_{a\in A}y_a$.

For distinct labels $a,b,c$, the following reductions require no degree-two orbit:

$$
[u_a u_b]=y_a+y_b,\quad [u_a u_b u_c]=Y-x,\quad
[u_a^2u_b]=2x-y_a-2y_b.
$$

For the first identity, $\delta_a=v_a-u_a$ and $\delta_b=v_b-u_b$ have disjoint supports and $v_a v_b$ is a boundary column. For the three distinct labels, $\delta_a(u_b-1)(u_c-1)=0$ because a matching block of size at least two leaves room for at most one other label. For the repeated product, $u_a\in\{1,-2\}$ on the support of $\delta_b$, so $u_a^2=1-(u_a-1)$ there. Subtracting the boundary column $u_a^2v_b$ now gives the displayed expression. None of these steps uses $[u_a^2]$.

Put $K=(u_a-1)(u_b-1)(u_c-1)$. All three labels must occur for $K$ to be nonzero, so its support is the single type $a\oplus b\oplus c$ in inverse source labels. On that type $u_a=-2$. Thus $(u_a+2)K=0$ pointwise. To see its image, put $s_a=[u_a^2]$. Expansion gives $[K]=2x-Y$ and

$$
\begin{aligned}
[u_aK]
 &= -[u_a^2u_b]-[u_a^2u_c]-[u_au_bu_c]+s_a+[u_au_b]+[u_au_c]-x\\
 &=s_a+y_a+2Y-4x.
\end{aligned}
$$

The omitted leading product has weight four. Therefore $s_a=-y_a$. With this substitution the reduction of $u_a^3$ and the table of [weight-two and weight-three injections](rank-three-second-presentation.md#the-injection-functions-and-the-sum-relation) apply at $q=2$, omitting its degree-two-orbit types. No relation on $Y$ is used in that table. In particular, for $t_a=y_a-x$ and $T=\sum_a t_a=Y-3x$,

$$
[I_\tau]=\sum_a\beta_a(\tau)t_a\ (|\tau|=2),\qquad
[I_\nu]=-x-\sum_a\beta_a(\nu)t_a\ (|\nu|=3),\qquad
\beta_a(\nu)=\frac{1-(-2)^{k_a(\nu)}}3,
$$

where $k_a(\nu)$ counts the blocks at $a$.

## Two coprime relations for the sum

The injection $I_{J_2(a)}$ is supported on just three shapes. On the matching source types $J_3(a)$, $J_2(a)\oplus a$, and $J_2(a)\oplus b$ for $b\ne a$, its values are $6,-12,6$. The signed top injections have values $-12,-72,-18$, respectively. These give the integer identity

$$
6I_{J_2(a)}=-3I_{J_3(a)}+I_{J_2(a)\oplus a}
                    -2\sum_{b\ne a}I_{J_2(a)\oplus b}.
$$

The two images are $6t_a$ and $6x+6t_a+2T$. Thus $2Y=0$.

For a second relation, call a type regular if it has one Jordan block on every occupied orbit. Put

$$
B=9I_\varnothing+\sum_{a\in A}(I_a+I_{J_2(a)})+
                      \sum_{\{a,b\}\subset A} I_{a\oplus b},
$$

where the last sum is over distinct unordered labels. On the source of weight three,

$$
B=-\sum_{\nu\ {\rm regular}} I_\nu .
$$

Here is the class-by-class verification. The final column is the value of the top injection on its matching type. The two degree-three orbits arise from $(2^3+1-3)/3=2$. Letters in the two-label and three-label rows are distinct.

| Source type | Number | $\sum I_a$ | $\sum I_{J_2(a)}$ | $\sum I_{a\oplus b}$ | $B$ | Top value |
|---|---:|---:|---:|---:|---:|---:|
| $J_3(a)$ | 3 | $-3$ | 6 | 0 | 12 | $-12$ |
| $J_2(a)\oplus a$ | 3 | 3 | $-12$ | 0 | 0 | $-72$ |
| $a^{\oplus3}$ | 3 | $-9$ | 0 | 0 | 0 | $-648$ |
| $J_2(a)\oplus b$ | 6 | $-6$ | 6 | 9 | 18 | $-18$ |
| $a^{\oplus2}\oplus b$ | 6 | 0 | 0 | $-9$ | 0 | $-54$ |
| $a\oplus b\oplus c$ | 1 | $-9$ | 0 | 27 | 27 | $-27$ |
| Simple on a degree-three orbit | 2 | 0 | 0 | 0 | 9 | $-9$ |

The three sums follow from $I_a=u_a-1$, $I_{J_2(a)}=v_a-u_a$, and $I_{a\oplus b}=I_a I_b$ for distinct labels. The top values are the negatives of the centralizer orders, by the [signed centralizer formula](boundary-all-q.md#mean-detector). There are twelve regular types. Each fixed label occurs in six of them, once as $J_3(a)$, four times among the mixed Jordan types, and once in the type with all three labels. Its $\beta_a$ is one when it occurs. Thus the identity projects to

$$
 3x+3T=12x+6T,
$$

which gives $3Y=0$. Together with $2Y=0$ this proves $Y=0$.

The [scalar Hall transfer](rank-three-second-presentation.md#the-annihilator) now gives $6y_a=0$ for each $a$. Indeed it uses only the nonscalar weight-two types, here the three Jordan blocks and the three pairs of distinct scalars, and the injection images already established. Taking $q=2$, $m=3$, $M=3$, $N=6$ there gives $6x-2(3t_a+T)=-12x-2(6t_a+3T)$; substitution of $T=-3x$ gives $6y_a=0$. Hence $H$ is a quotient of $\mathbb Z\oplus(\mathbb Z/6\mathbb Z)^2$. The [independent detectors](rank-three-second-detectors.md) send the chosen generators to a basis of that group, up to signs, proving equality.
