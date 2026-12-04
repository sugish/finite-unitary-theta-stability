# The unique missing direction at the fourth boundary

Let $Q_r=S_r/L_{r,2r-4}$ for the full unitary group $G_r=U_r(q)$, with $r\ge6$. The free rank of $Q_6$ is one for every prime power. For $r\ge7$ the group is finite. In every case all torsion primes divide $H=|G_r|$. This also explains why separating a single free coordinate suffices in the [rank-six invariant-factor calculation](fourth-boundary.md).

Work over $\mathbb Q$ or a field $\mathbb F_\ell$ with $\ell\nmid H$. Put $c_\mu=|C_{G_{|\mu|}}(g_\mu)|$, $J_\mu=(-1)^{|\mu|}I_\mu$, and write $B_{\lambda\mu}$ for the signed Hall submodule count. All centralizers through weight $r$ are units in the field. A linear functional $f$ on $Q_r$ can be represented uniquely by the group mean pairing against some class function $V$ on $G_r$. Indeed the stable lattice contains every normalized class indicator. Write $x,u,y_a,v_a,z_\mu,t_\sigma$ for the **values of the functional** on the coordinates of the [marked presentation](fourth-boundary-presentation.md#the-six-families-of-coordinates).

On a normalized top indicator the value is $V(\lambda)$. The top row of the presentation therefore places $V$ in the span of the functions $J_\mu$ for $|\mu|\le3$, since $J_\mu(\lambda)=c_\mu B_{\lambda\mu}$. Write $V=\sum w_\mu J_\mu$, $W_j=\sum_{|\mu|=j}w_\mu$ and $T_\rho=c_\rho\sum_\mu B_{\mu\rho}w_\mu$. When $|\lambda|\le r-3$, counting the intersection of two injections gives
$$
 f(J_\lambda)=\sum_\rho B_{\lambda\rho}T_\rho.
$$
In higher weights the individual terms involving $\mu,\rho$ are included only if $|\lambda|+|\mu|-|\rho|\le r$. In weights at most three the Gram matrix is the product of the unitriangular subgroup matrix, the diagonal matrix of the $c_\rho$, and the transpose of the subgroup matrix. Hence the coefficients $w_\mu$ are unique. [Intersection identity](high-rank-third-marks.md#the-weighted-group-mean)

## Rank six

Write $\beta_a(\tau)=B_{\tau a}$, $m=q+1$ and $N_j(\tau)=\sum_{|\mu|=j} B_{\tau\mu}$. Weights zero and one give $T_\varnothing=T_a=0$. Weight two gives $T_\mu=x$ for every plane type $\mu$. Since $J_\sigma=-I_\sigma$ at weight three and $N_2(\sigma)=N_1(\sigma)=\sum_a\beta_a(\sigma)$, the weight-three row gives
$$
 c_\sigma w_\sigma=T_\sigma=-u-\sum_a (y_a+x)\beta_a(\sigma).
 \tag{1}
$$
Write $P_j$ for a simple orbit of degree $j\ge3$. Since $\sum_j W_j=T_\varnothing=0$, pairing against $J_{P_4}$ yields $-W_3$ by the intersection cutoff. Its marked row gives zero, so $W_3=0$. Pairing against $J_{P_5}$ then yields $-W_2$ and its marked row gives $u$, so $W_2=-u$.

Below, $\mathbb E_j$ denotes the centralizer-weighted group mean on $G_j$. In dimensions two and three the untruncated Gram formula gives
$$
 \mathbb E_j\beta_a=1/m,\qquad
 \mathbb E_j(\beta_a\beta_b)=(1+m\mathbf1_{a=b})/m^2 .
$$
Consequently $\mathbb E_3 N_1=1$ and $\mathbb E_3(N_1\beta_b)=2/m$. Summing (1) and using $W_3=0$ gives $\sum_a(y_a+x)=-mu$. Weight two gives $w_\mu=x/c_\mu-\sum_{\sigma:\,|\sigma|=3} B_{\sigma\mu}w_\sigma$. Sum this over $\mu$, use $N_2=N_1$ in weight three, and substitute (1). The result is $W_2=x-u$, so $x=0$.

It remains to see that the $y_a$ are all forced. Define
$$
 D_a(\sigma)=\sum_{|\mu|=2} B_{\sigma\mu}\beta_a(\mu)-\beta_a(\sigma).
$$
Since $T_a=0$ and $T_\mu=0$ in weight two, $w_a=\sum_{|\sigma|=3}D_a(\sigma)w_\sigma$. We have $\mathbb E_3 D_a=0$. For the mixed moment, the intersection formula gives
$$
 \mathbb E_3(B_{\sigma\mu}\beta_b(\sigma))
   =\frac{1+m\beta_b(\mu)}{mc_\mu}\quad(|\mu|=2).
$$
Multiplying by $\beta_a(\mu)$, summing over $\mu$, and subtracting $\mathbb E_3(\beta_a\beta_b)$ gives $\mathbb E_3(D_a\beta_b)=1/m^2$. Thus (1) gives $w_a=u/m$. Comparing the coefficients of $J_a$ in the top indicator formula gives $w_a=-y_a/m$, so $y_a=-u$ for every $a$. Now (1) and the lower $T_\rho$ determine every $w_\mu$ from $u$. In particular the dimension of the dual is at most one. These computations divide only by units in either field.

The [integral missing character $W_6$](fourth-boundary-detectors.md#an-integral-obstruction-on-the-original-character-values) supplies the matching lower bound. Its value on the normalized indicator of $J_2(P_3)$ is one, and its pairing with the weight-three simple column $c_{P_3}$ is minus one. The latter column represents $u$ in the integral presentation, since its lower Hall terms vanish. Thus the free coordinate is primitive and splits on $u$. On combinations of normalized indicators its vanishing is necessary and sufficient for a positive recovery multiplier to exist.

## Every rank from seven

At $r=7$ all weights through two vanish and $T_\sigma=-x$ for every type of weight three. Thus $W_3=-x$ by the class equation. A simple type $P_5$ has no overlap with any type of weight at most three, and the rank-seven cutoff leaves precisely the terms through weight two in its pairing. Hence $f(J_{P_5})=-W_3=x$. Its marked row gives zero, so $x=0$ and all $T_\rho$ vanish. At $r\ge8$ every weight through three vanishes directly in the presentation. In either case the untruncated small Gram matrix forces $V=0$.

The arguments prove the free-rank assertions over $\mathbb Q$. They give the same dimensions after reduction at every $\ell\nmid H$, proving that these primes contribute no torsion. In particular a class can fail rational recovery at $U_6(q)\to U_8(q)$, whereas every class at each subsequent fourth boundary admits a positive integral recovery multiplier.
