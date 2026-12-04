# A rank-four mean on the rank-eight source

Put \(q=p^f\), \(X=-q\), and \(Q_8=S_8/L_{8,13}\). Write \(M_j(h)\) for the average of the signless Weil column \(c_h\) on \(U_j(q)\).

**Proposition.** There is an additive homomorphism \(Q_8\to\mathbb Z/q^2\) taking \(c_h\) to \(M_4(h)-M_8(h)\) modulo \(q^2\). In the marked presentation its values on \(x,u,y_a,z_\mu\) are \(1,-1,0,0\). In particular the common weight-five generator \(x\) has order divisible by \(q^2\) in the defining characteristic. [Marked presentation](rank-five-third-presentation.md)

The issue is to realize \(M_4\) on functions whose actual domain is \(U_8(q)\). We replace local contributions to the rank-four class equation by weighted evaluations at rank-eight types, increasing the dimension by four. All congruences of evaluated functions are taken in \(\mathbb Z_{(p)}\).

## Local moments

At an orbit of degree \(d\) use \(v\) for local partition size, and let \(H_d(v)=\sum_s v^{|s|}/e_s\), where \(e_s\) is the automorphism polynomial at \(X^d\). At \(X=-q\), \(e_s=(-1)^{d|s|}c(s)\) with \(c(s)\) the positive centralizer order. For the local injection \(I_\kappa\) one has
$$
\sum_{|s|=k}\frac{I_\kappa(s;X^d)}{e_s}
     =[v^{k-|\kappa|}]H_d(v).
$$
Indeed the series of pure-source means of a target column is \(H_d(v)\sum_\kappa B_{h,\kappa}v^{|\kappa|}\). Its triangular Hall expansion in the injections has coefficients \(B_{h,\kappa}\) and diagonal one, giving the displayed identity. A negative coefficient index gives zero. The nilpotent mass formula shows that \(H_d(v)\) has \(p\)-integral coefficients, and modulo \(X^2\) it equals \((1-v)(1-Xv)\) for \(d=1\) and \(1-v\) for \(d\ge2\). In particular a pure-source mean of each fixed size is \(p\)-integral on every column. [Local mass and column identity](high-rank-second-characteristic.md#local-averages-at-a-scalar)

## Padding the local evaluations

Prescribe the nonzero local partition sizes of a rank-four source at its distinct orbit labels. Choose one of the following sets of components and keep the other local averages at their prescribed sizes.

| Selected degrees and sizes \((d,k)\) | Original dimension | Padded dimension |
|---|---:|---:|
| \((1,k)\), \(k=2,3,4\) | \(k\) | \(k+4\) |
| \((2,k)\), \(k=1,2\) | \(2k\) | \(2k+4\) |
| \((4,1)\) | 4 | 8 |
| \((1,1),(1,1)\) at two distinct scalars | 2 | 6 |
| \((1,1),(3,1)\) | 4 | 8 |

The cases cover every degree pattern. If none of the single-component rows applies, either there are four distinct scalars, each of local size one, or there is one cubic orbit and one scalar. In the first case select any two scalars. If several choices apply, use one choice per prescribed distribution. Each rank-four type then contributes to exactly one summand.

For the chosen degrees \(d_i\) and local sizes \(k_i\) there are explicit Laurent weights \(w_s(X)\) on tuples of partitions of total dimension \(\sum d_i k_i+4\). Write \(\bar H_{d_i}\) for the indicated polynomial representative of \(H_{d_i}\) modulo \(X^2\). The finite identities used are
$$
\sum_s w_s(X)\prod_i I_{\kappa_i}(s_i;X^{d_i})
 -\prod_i[v_i^{k_i-|\kappa_i|}]\bar H_{d_i}(v_i)
 \ \in X^2\mathbb Z[X].
$$
Both sides of the moment comparison vanish on injections of larger total dimension than the padded source. Through that dimension one can check each Laurent coefficient of degree below two, including all negative degrees. For example, a single quartic orbit uses only the weight \(-1\) on the partition \((1,1)\). The empty injection then gives \(-1\), and the line injection gives \(-(X^8-1)\equiv1\pmod{X^2}\); injections of larger size have zero residue. The eight sets of weights are recorded in full in the [exact verifier](test/rank-eight-third-mean.py).

~~~sh
python -B -S test/rank-eight-third-mean.py
~~~

It checks respectively \(30,45,67,7,12,4,139,94\) injection tuples, a total of 398 integer Laurent identities. The two-scalar row orders its chosen labels arbitrarily and both choices satisfy the identity. Multiplying by the triangular Hall coefficients gives the claimed congruence on every local target column, with \(p\)-integral value after the Laurent poles cancel.

## The common coordinate

On any rank-eight function \(F\), for each prescribed rank-four size distribution sum the new local evaluations of \(F\) with weights \(w_s(-q)\), averaging on the untouched orbit components with weights \(1/e_\rho\). Thus all evaluations are at actual rank-eight types. On a column these sums factor over the disjoint orbits. Since each untouched local mean is \(p\)-integral, its multiplication preserves the congruence just proved. At total source dimension four the product of the signed centralizer factors has positive sign. Summing the distributions therefore gives a rational linear functional \(E\) which on every column is \(p\)-integral and satisfies \(E(c_h)\equiv M_4(h)\pmod{q^2}\).

Subtract the ordinary mean on \(U_8(q)\). If \(N_j(h)=\sum_{|\lambda|=j}B_{h,\lambda}\), the [group mean formula](boundary-all-q.md#mean-detector) gives
$$
(E-M_8)(c_h)\equiv N_5(h)-N_6(h)+N_7(h)-N_8(h)\pmod{q^2}.
$$
For \(|h|=13\), the pairs \(5,8\) and \(6,7\) are complementary, so both cancel. The functional is \(p\)-integral on the entire stable column lattice and descends to \(Q_8\). On injections at weights five through eight it takes the values \(1,-1,1,-1\), respectively, and it vanishes in lower weights. The marked presentation gives the asserted values. A weight-five column corrects this residue by one and is invisible to the scalar and two-box coordinates first detected in weights six and seven, respectively. Thus this factor is independent of those coordinates.
