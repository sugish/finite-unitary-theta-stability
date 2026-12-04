# Two marked submodules at the third boundary

Let \(q\) be a prime power, \(r\ge5\), \(A=\mu_{q+1}\), \(m=q+1\), and \(M=q^2-1\). Write \(Q^{(3)}_r=S_r/L_{r,2r-3}\) for the quotient of the integral stable lattice of signless Weil columns by the columns on this one target. We use inverse source labels. Put

| Known boundary | Common coordinate | Scalar-difference coordinate |
|---|---:|---:|
| First in rank \(j\ge3\) | \(d_3=qM,\ d_4=q^2M,\ d_{j\ge5}=M\) | |
| Second in rank \(j\ge4\) | \(C_4=q^2M,\ C_{j\ge5}=M\) | \(E_4=E_5=q^2M,\ E_{j\ge6}=qM\) |

The entries denote the orders. Write \(\psi_j\) for the known first-boundary coordinate. For each fixed base scalar \(b\), let \(G_b^{(j)}\) and \(E^{(j)}_{i,b}\) denote the known common and scalar-difference maps on the second boundary. In particular \(E^{(j)}_{i,b}\) on a weight-\((j-1)\) target is the difference of the two signed simple-submodule counts \(\beta_i-\beta_b\). [First boundary](boundary-all-q.md) · [Rank-four second boundary](rank-four-second.md) · [Higher second boundaries](high-rank-second.md)

**Lower bound.** Set \(h=q(q+1)/2\). There is a surjection

\[
 Q^{(3)}_r\twoheadrightarrow
 \mathbb Z/(q^4-1)\ \oplus\ \mathbb Z/d_{r-1}\ \oplus\ (\mathbb Z/C_{r-1})^q\
 \oplus\ (\mathbb Z/E_{r-1})^h\
 \oplus\ (\mathbb Z/d_{r-2})^{h-1}.
\]

There are \(m^2\) displayed factors. In rank five a further calculation below improves the surjection to

\[
 \mathbb Z/(q(q^4-1))\ \oplus\ (\mathbb Z/(q^2M))^{1+2q+h}\
 \oplus\ (\mathbb Z/(qM))^{(q-2)(q+1)/2}.
\]

For \(q>2\) a two-orbit certificate raises all the remaining degree-two factors from \(qM\) to \(q^2M\). For \(q=2\) there are no degree-two orbits, and the resulting nine factors have orders \(30,12,\ldots,12\). The actual group then has a further factor of three in its order. [Single-orbit certificate and strengthened rank-five bound](rank-five-third-local-mark.md)

## Pure removal of a submodule of weight two

Use the specialized Hall numbers \(g^\lambda_{\rho,\tau}\) for submodules of type \(\tau\) with quotient \(\rho\), the signed automorphism counts \(e_\kappa=I_\kappa(\kappa)\), and subgroup counts \(B_{\lambda,\tau}=\sum_\rho g^\lambda_{\rho,\tau}\). For a kernel of type \(\kappa\) define a rational linear map on actual source class functions by

\[
 (D_\kappa F)(\nu)=\sum_{|\lambda|=r}
     g^\lambda_{\nu,\kappa}\frac{e_\nu e_\kappa}{e_\lambda}F(\lambda),
 \qquad |\nu|=r-|\kappa|.
\]

Its effect on signed injection columns is

\[
 D_\kappa I_\lambda=\sum_{\rho,\tau}g^\lambda_{\rho,\tau}
                  I_\tau(\kappa)I_\rho .
\tag{1}
\]

For positive finite field parameters, use the uniform extension of \(\nu\) by \(\kappa\) with fixed ends. The signed coefficients before specialization are its middle-type probabilities by the orbit count in the [simple-kernel proof](rank-five-second-detectors.md#averaging-over-extensions-by-a-simple-module). For each injection of \(\lambda\) into the middle term, choose the submodule \(T\) mapping into \(\kappa\), choose its injection \(T\hookrightarrow\kappa\), and choose an injection \(\rho=\lambda/T\hookrightarrow\nu\). Push the extension \(0\to T\to\lambda\to\rho\to0\) out to \(\kappa\). The pulled-back random extension of \(\rho\) by \(\kappa\) must equal this class, an event of probability \(1/|\operatorname{Ext}^1(\rho,\kappa)|\) because pullback along an injection is surjective. When it does, the endpoint-preserving isomorphisms from the pushout to the pullback number \(|\operatorname{Hom}(\rho,\kappa)|\). They correspond bijectively to the desired lifts by the pushout universal property. Their restrictions to \(\lambda\) are injective since the chosen maps on \(T\) and \(\rho\) are injective. The two group orders agree by the cyclic-block resolutions over the polynomial ring, which also give \(\operatorname{Ext}^2=0\) as needed for surjective pullback. This proves (1), orbit by orbit and then by rational specialization.

Let \(\mathcal K\) be the weight-two types except \(T_i=i\oplus i\), for \(i\in A\). Its elements are \(J_i=J_2(i)\), the mixed pairs \(ij=i\oplus j\), and the degree-two simples \(P\). The respective counts are \(m,\binom m2,(q-2)m/2\), so \(|\mathcal K|=qm=2h\). Take any integers \(u_k\) on \(\mathcal K\) of sum zero. Extend them to all weight-two types by

\[
 v_k=u_k\quad (k\in\mathcal K),\qquad
 v_{T_i}=m u_{J_i}+q\sum_{j\ne i}u_{ij}.
\tag{2}
\]

The weighted average \(R_u=\sum_{|\kappa|=2}v_\kappa D_\kappa/e_\kappa\) satisfies

\[
 R_u I_\lambda=\sum_{|\tau|=2,\rho} v_\tau g^\lambda_{\rho,\tau}I_\rho,
 \qquad
 R_u c_h=\sum_{|\tau|=2,\gamma}v_\tau g^h_{\gamma,\tau}c_\gamma .
\tag{3}
\]

Indeed the centralizers of \(J_i,T_i,ij,P\) are \(qm,qmM,m^2,M\), respectively, with positive sign in weight two. For a simple at \(i\) the corresponding signed line counts are \(1,1-q,1,0\) in the cases containing \(i\), and zero on types omitting it. Thus \(\sum v_\kappa\beta_i(\kappa)/e_\kappa=0\) is equivalent to the second formula of (2). With these equations imposed, \(M\sum v_\kappa/e_\kappa=\sum_{k\in\mathcal K}u_k=0\). In (1) this cancels the empty and all simple terms. For \(|\tau|=2\), \(I_\tau(\kappa)=e_\kappa\mathbf1_{\tau=\kappa}\). This proves the first identity of (3) and integrality on \(S_r\). The second follows by counting flags \(\tau\subseteq\lambda\subseteq h\) with the bottom submodule chosen first. Terms with \(|\lambda|>r\) give quotient weight \(>r-2\), so their injection vanishes. For \(|h|=2r-3\) the new target weight is \(2(r-2)-1\). Hence \(\psi_{r-2}R_u\) descends modulo \(d_{r-2}\).

## Independent coordinates and witnesses

Fix \(b\in A\), order the other labels, and abbreviate the [simple difference transfer](rank-five-second-detectors.md#an-integral-map-between-two-different-boundaries) by \(H_i=H_{i,b}\). This map sends the third boundary in rank \(r\) to the second in rank \(r-1\). Its effect is to remove a scalar simple at \(i\) minus one at \(b\), weighting each quotient by its signed Hall count.

* In weight \(r-3\), the difference of group means on an unrestricted source and a source with a fixed scalar four-space gives \(N_{r-3}(h)-N_{r-2}(h)+N_{r-1}(h)-N_r(h)\) modulo \(q^4-1\), with sign normalized to take the value one on every weight-\((r-3)\) column. The two complementary pairs cancel at the boundary. [Four-space mean and its proof](rank-five-third-presentation.md#an-exact-cyclic-factor-in-rank-five-away-from-qq2-1)
* In weight \(r-2\), the \(q\) maps \(G_b^{(r-1)}H_i\) vanish on lower weights. On \(c_{J_{r-2}(s)}\), \(s\ne b\), they give the unit vectors modulo \(C_{r-1}\). There is a further map \(F_b=\psi_{r-1}\operatorname{res}_b\), where \(\operatorname{res}_b F(g)=F(g\oplus b^{-1})\). On \(c_h\) this multiplies its smaller-rank column by \(1-m\beta_b(h)\). It therefore preserves the target weight, which at \(2r-3\) equals the first boundary for rank \(r-1\). This map kills lower weights. A simple target on an orbit of degree \(r-2\ge3\) maps to one modulo \(d_{r-1}\) while all \(H_i\) vanish on it.
* In weight \(r-1\), take the \(h\) maps \(E_{j,b}^{(r-1)}H_i\) for \(i\le j\), both distinct from \(b\). On this weight they count flags of any two successive simple labels with signed marks \((i-b),(j-b)\), and they vanish on lower weights.

To describe witness columns in this last weight define

\[
\begin{aligned}
 Y_{J_s}&=c_{J_{r-1}(s)},\\
 Y_{st}&=c_{J_{r-2}(s)\oplus t}-c_{J_{r-1}(s)}
                   &&(s\ne t,\ \text{one orientation per pair}),\\
 Y_P&=c_{J_2(P)} &&(r=5),\\
 Y_P&=c_{P\oplus P'} &&(r\ge6),
\end{aligned}
\]

where \(P'\) is simple on an orbit of degree \(r-3\ge3\), which exists for every \(q\). Each \(Y_k\), interpreted by linearity, has one signed submodule of type \(k\) and zero of every other weight-two type. For \(Y_{st}\) the long block has a unique length-two submodule; its scalar simple and the independent \(t\) give the unique mixed submodule. Subtracting the single long block removes the former. Consequently \((\psi_{r-2}R_u)(Y_k)=u_k\).

The \(Y_{J_s}\) with \(s\ne b\) give the diagonal unit vectors of the two-mark maps modulo \(E_{r-1}\), because the type \(J_s\) has a unique simple flag with both labels \(s\). The \(Y_{st}\) with both labels distinct from \(b\) give the off-diagonal units: \(st\) has one flag of each order, and only the chosen order \(i\le j\) is recorded. These are \(h\) witnesses. For each of the other \(h-1\) types \(k\) in \(\mathcal K\setminus\{J_b\}\), take \(u=\mathbf1_k-\mathbf1_{J_b}\) in (2). These maps are zero on the \(h\) witnesses and take the other \(Y_k\)'s to unit vectors modulo \(d_{r-2}\). Together the maps in weight \(r-1\) are onto their product: choose the other \(Y_k\)'s first and correct their two-mark values using the \(h\) witnesses. Then correct the weight-\((r-2)\) coordinates by their own witnesses, on which all weight-\((r-1)\) maps vanish. Finally correct the common coordinate in weight \(r-3\). This proves joint surjectivity without any divisibility assumptions on the different moduli.

## An extra characteristic power on mixed pairs in rank five

First the common weight-two coordinate lifts from modulus \(q^4-1\) to \(q(q^4-1)\). Use the [pure scalar mean](high-rank-second-characteristic.md#local-averages-at-a-scalar) \(A_5^a(F)=\sum_{\lambda\vdash5} F(\lambda_a)/c(\lambda_a)\) and define

\[
 F\longmapsto \operatorname{avg}_{U_5(q)} F-
        \sum_{a\in A} A_5^a(c_{J_4(a)}F) \pmod q .
\]

For every generating column the summands are \(p\)-integral, where \(p\) is the characteristic. The local concentration formula gives \(A_5^a(c_{J_4(a)}c_h)\equiv\mathbf1_{|h_a|=0}\pmod q\). The ordinary rank-one mean \(M_1(h)=m^{-1}\sum_a(-q)^{k_a(h)}\) has the same sum of residues, since \(m\equiv1\pmod q\). The displayed map consequently equals \(M_5(h)-M_1(h)\) on the generating columns modulo \(q\). This has the same four-index expression as the coordinate modulo \(q^4-1\), so it vanishes on weight seven and equals one on every weight-two column. Combine the two by the Chinese remainder theorem.

Work modulo \(D=q^2M\) and set \(B_{it}=E^{(4)}_{t,b}H_i\), for \(i,t\ne b\). This formula is defined for both orders; on weight-four targets its value on the two orders is the same, since for distinct labels the simple factors are disjoint and the two flags have the same total. Define \(F_i=\psi_4\operatorname{res}_i\) as for \(F_b\), and put

\[
 P_i=F_i-F_b+mG_b^{(4)}H_i,\qquad
 U_i=P_i+m\sum_{t\ne i,b}B_{it}.
\]

On a target \(h\) of weight three, \(F_i-F_b=-m(\beta_i(h)-\beta_b(h))\) and \(G_b^{(4)}H_i=\beta_i(h)-\beta_b(h)\); the two-mark maps vanish. Everything vanishes in smaller weights. On weight four, the smaller-rank first-boundary value is \(\sum_s\beta_s(h)-1\), and \(G_b^{(4)}\) vanishes on every weight-three column in rank four. Hence

\[
 P_i(c_h)=-m(\beta_i(h)-\beta_b(h))
                  \left(\sum_s\beta_s(h)-1\right).
\]

This vanishes on the regular single-block witnesses and degree-two witnesses. On \(Y_{st}\) with neither label \(b\), its value is \(-m(\mathbf1_{i=s}+\mathbf1_{i=t})\), which the off-diagonal sum cancels. On \(Y_{sb}\), \(P_i/m=1-\mathbf1_{i=s}\) as an integer expression. The sum of the ordered marks \(B_{it}\) for \(t\ne i,b\) is \(-(q-1)\) if \(i=s\) and \(-1\) otherwise: a flag on \(sb\) orders its two distinct labels, and the mark on label \(b\) contributes \(-1\). Thus \(U_i(Y_{sb})=-M\mathbf1_{i=s}\), and \(U_i\) vanishes on all the other chosen weight-four witnesses. Reducing modulo \(q^2\) and multiplying by \((-M)^{-1}\) gives unit coordinates on these \(q\) mixed types. Combine with the matching map from (2) reduced modulo \(M\) by the Chinese remainder theorem. All remaining witnesses and the triangular argument above are unchanged. The only quadratic directions which keep their smaller modulus in the stated lower bound are the \((q-2)(q+1)/2\) degree-two orbits.

## Necessary conditions for character recovery

For an inverse-labeled type \(\lambda\) matching an actual class \(C\), its normalized inverse-class indicator is \(Z_C=(-1)^r I_\lambda\). Thus a universally recoverable integral combination \(\sum_C n_C\chi(g_C)\) must annihilate each coordinate on \(\sum_C n_C Z_C\). For example the two-box coordinate gives the explicit necessary condition

\[
 \sum_C n_C\sum_{|\tau|=2} v_\tau B_{\lambda(C),\tau}
              \equiv0\pmod{d_{r-2}}
\]

for every array (2). Apply (3) to a top injection and use \(\psi_{r-2}(I_\rho)=-1\) on the matching top weight. The common sign cancels in the congruence. For the two-mark coordinates the same criterion modulo \(E_{r-1}\) uses the signed counts of two-step flags with successive marks \(i-b,j-b\) in \(\lambda(C)\), by the top-injection formula for the second-boundary scalar coordinate. Both tests can distinguish types using their two-dimensional submodules.
