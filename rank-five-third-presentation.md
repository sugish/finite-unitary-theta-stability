# Hall generators three ranks before stability

Let \(G_r=U_r(q)\) be the full Hermitian isometry group. Write \(S_r\) for its stable integral lattice of Weil columns, \(A=\mu_{q+1}\), \(m=q+1\), \(M=q^2-1\), and \(Q=S_r/L_{r,2r-3}\). Use inverse source labels. Write \(c_h\) for an actual column, \([f]\) for the additive class of a stable function, and \(I_\lambda\) for the signed Hall injection. Put \(\beta_a(\lambda)=B_{\lambda a}\), the signed simple-line count at \(a\), and let \(\mathcal P_2\) be the set of all weight-two types. It consists of scalar doubles, scalar Jordan blocks of length two, unordered pairs of distinct scalars, and simple degree-two orbits. Thus \(|\mathcal P_2|=(q+1)^2\). We use the [Hall expansion and stable generation](boundary-all-q.md#stable-lattice).

**Proposition.** Assume \(r\ge6\) and \(q\) is any prime power, or \(r=5\) and \(q>2\). There are classes \(x,u,(y_a)_{a\in A},(z_\mu)_{\mu\in\mathcal P_2}\) generating \(Q\). The images of all the Hall injections in terms of these classes are

| Weight of \(\lambda\) | \([I_\lambda]\) |
|---|---|
| \(\le r-4\) | \(0\) |
| \(r-3\) | \(x\) |
| \(r-2\) | \(u+\sum_a\beta_a(\lambda)y_a\) |
| \(r-1\) | \(-u+\sum_{\mu\in\mathcal P_2} B_{\lambda\mu}z_\mu\) |
| \(r\) | \(-x-\sum_a\beta_a(\lambda)y_a-\sum_{\mu\in\mathcal P_2}B_{\lambda\mu}z_\mu\) |

The generators satisfy the relations

\[
\sum_a y_a=-m(u+x),\qquad
\sum_{\mu\in\mathcal P_2\setminus\{a\oplus a:a\in A\}}z_\mu=m(u+x).
\]

The proposition reduces the source ranks, of arbitrarily large size, to at most \(2+m+m^2\) marked generators, or at most \(m+m^2\) after the two displayed eliminations. It does not determine the orders or independence of the remaining generators. In rank five at \(q=2\) the first four rows and both relations still hold; the degree-two simple used to establish the last row is absent.

## Generation in weights below the source rank

Set \(n=2r-3\). For \(|h|\le r-4\), pad \(h\) by a simple orbit of degree \(n-|h|>r\). Its column is unchanged and has a representative of weight \(n\). Thus these columns and injections vanish in \(Q\), including the constant column. If \(C\) is simple of degree \(r\), then \(c_C-1\) is supported on a single matching class, where every weight-\((r-3)\) target has value one. The product \(c_C c_h=c_C+c_h-1\) has weight \(n\), so all such columns and injections have the same class \(x=-[I_C]\).

Take a simple \(R\) of degree \(r-1\) and a simple \(P\) of degree \(r-2\). Both degrees are at least three. Put \(u=-[I_R]\), \(\delta=(-q)^{r-1}-1\), and denote the source type \(R\oplus a\) by \(C_a\) in inverse labels. Then \(I_R=\delta\sum_a\mathbf1_{C_a}\). A weight-\((r-2)\) column equals \(1-m\beta_a(h)\) on \(C_a\), and \(c_Rc_h\) is a boundary column. In particular \([c_P]=u\). For \(h=J_{r-2}(a)\) the actual identity \(m\delta\mathbf1_{C_a}=c_h+I_R-c_R c_h\) shows that this scaled indicator belongs to the stable lattice. Write \(v_a=[m\delta\mathbf1_{C_a}]\). We obtain

\[
 [c_h]=u+\sum_a\beta_a(h)v_a,\qquad \sum_a v_a=-mu .
\]

Since \(N_{r-3}(h)=N_1(h)=\sum_a\beta_a(h)\), putting \(y_a=v_a-x\) gives the third row and the first relation.

Next, \(2(r-2)>r\), so \(c_P=c_{J_2(P)}\) and \([c_Pc_a]=0\) since \(2(r-2)+1=n\). In particular \([I_P]=u\) and \([I_PI_a]=-u\). For each weight-two type \(\mu\) define

\[
 z_\mu=-[I_P I_\mu]-x-\sum_a\beta_a(\mu)y_a.
\]

The supports of \(P\) and \(\mu\) in the orbit set are disjoint, so the pointwise product is the actual injection \(I_{P\oplus\mu}\). If \(|h|=r-1\) and \(h\) omits \(P\), multiply the Hall expansion of \(c_h\) by \(I_P\). Only terms with \(|\lambda|\le2\) survive, and \(c_P c_h\) has boundary weight. Hence

\[
[c_h]=-u+u\sum_a\beta_a(h)
       -\sum_{|\mu|=2}B_{h\mu}[I_P I_\mu].
\]

This also holds if \(h\) uses \(P\): then \(h=P\oplus a\), both sides vanish, and \(h\) contains no submodule of weight two. Subtract the lower-weight Hall terms. Their weight-\((r-3)\) coefficient is \(N_{r-3}(h)=N_2(h)\). The weight-\((r-2)\) terms contribute \(uN_1(h)\) and, for every \(a\), the coefficient

\[
 \sum_{|\tau|=r-2}B_{h\tau}\beta_a(\tau)
 =\sum_{|\mu|=2}B_{h\mu}\beta_a(\mu)
\]

on \(y_a\). Both sides mark a simple line first and then count complementary submodules of weights \(r-3\) and one in its quotient of weight \(r-2\). This proves the fourth row.

## Why there are no further generators in top weight

Let \(F(\lambda)\) denote the formal expression in the table, now including its claimed last row. For every type \(h\) of boundary weight \(n\) one has, formally in the listed generators,

\[
 \sum_{|\lambda|\le r} B_{h\lambda} F(\lambda)=0 . \tag{1}
\]

The two unmarked coefficients vanish separately by complementary weights \((r-3,r)\) and \((r-2,r-1)\). For \(y_a\) and \(z_\mu\), first mark a submodule of type \(a\) or \(\mu\) in \(\lambda\). With a mark of weight \(e\) inside a boundary target of weight \(n\), the flag sums for weights \(j\) and \(n+e-j\) agree: inside the quotient by the mark the remaining submodule weights are complementary. The pairs are \((r-2,r)\) for \(e=1\) and \((r-1,r)\) for \(e=2\). The identities hold at positive field sizes and hence at the signed Hall parameters. Thus (1) holds without imposing any generator relations.

Choose a simple orbit \(D\) of degree \(d=r-3\). For \(r\ge6\) it exists at every \(q\); for \(r=5\) it exists exactly when \(q>2\). Formal equation (1) and the actual Hall expansion of the same boundary column give identical linear equations for the unknown top injections. All lower weights have already been proved. We now exhibit equations that successively solve the top injections with coefficient one.

1. A weight-\(r\) type can have two boxes at \(D\) only in ranks \(5,6\), since \(2d>r\) thereafter. In those two ranks its residual type \(\eta\) has weight \(e=r-2d=6-r<d\). Take the boundary target \(J_3(D)\oplus\eta\) of weight \(3d+e=n\). Three boxes at \(D\) exceed the source rank. Its only weight-\(r\) submodule type is \(J_2(D)\oplus\eta\), with coefficient one. Next use \((J_2(D)\oplus D)\oplus\eta\). Among weight-\(r\) submodules, \(D^{\oplus2}\oplus\eta\) has coefficient one, because the socle of the local module of partition \((2,1)\) is a single plane. Its only other possible top type, \(J_2(D)\oplus\eta\), is already settled. This gives the last row for both two-box types.
2. For a top type \(D\oplus\sigma\) having one box at \(D\), \(|\sigma|=3\) and \(\sigma\) omits \(D\). Use \(J_2(D)\oplus\sigma\) of weight \(n\). Its one-box top term is exactly \(D\oplus\sigma\) with coefficient one; every two-box top term was treated in step 1, and terms omitting \(D\) have weight at most three.
3. For a weight-\(r\) type \(h\) omitting \(D\), take \(D\oplus h\). The only top term omitting \(D\) is \(h\) with coefficient one. All other top terms are known from step 2.

Subtracting the actual and formal equations at each step gives \([I_\lambda]=F(\lambda)\) for every top type. Since the injections generate the stable lattice, this proves generation as well.

## A presentation using source relations only

Let \(\mathcal F_r=\bigoplus_{|\lambda|\le r}\mathbb Z e_\lambda\) and let \(K_r\) be the exact integer kernel of \(e_\lambda\mapsto I_\lambda\), with the injections evaluated on the source classes of weight \(r\). Let \(W\) be the free abelian group on the \(2+m+m^2\) **formal** generators in the table; impose neither of the displayed sum relations on \(W\). Write \(P_r(e_\lambda)=F(\lambda)\in W\). Then, in the range of the proposition,

\[
 S_r/L_{r,2r-3}\ \simeq\ W/P_r(K_r). \tag{2}
\]

In particular an invariant-factor calculation needs the signed injection matrix on the source and the mark matrix \(P_r\); it does not require enumerating any classes at the large target.

**Proof.** In \(\mathcal F_r\), write \(\mathcal B\) for the span of the actual boundary expansions \(\sum_{|\lambda|\le r} B_{h\lambda}e_\lambda\) for \(|h|=2r-3\). The definition of the lattices and stable generation give \(Q=\mathcal F_r/(K_r+\mathcal B)\). Equation (1) gives \(\mathcal B\subseteq\ker P_r\). Conversely, the explicit integral choices of the classes \(x,u,y_a,z_\mu\) define a map \(\phi:W\to Q\). Every row of the proposition, including its last row proved by unit coefficients, says \(\phi P_r(e_\lambda)=[I_\lambda]\). This proves \(\ker P_r\subseteq K_r+\mathcal B\). Hence \(P_r^{-1}(P_r(K_r))=K_r+\ker P_r=K_r+\mathcal B\).

Finally \(P_r\) is onto \(W\). A weight-\((r-3)\) basis element maps to \(x\), the simple \(P\) of degree \(r-2\) maps to \(u\), and \(e_{J_{r-2}(a)}-e_P\) maps to \(y_a\). Since \(r-2>2\), the sole weight-two submodule of type \(P\oplus\mu\) is \(\mu\), with coefficient one. Thus \(P_r(e_{P\oplus\mu})=-x-\sum_a\beta_a(\mu)y_a-z_\mu\), giving each formal \(z_\mu\) as well. This proves (2). The two sum relations are consequently already included in \(P_r(K_r)\).

For a source class \(C\), take \(g_C\in C\) and \(Z_C=|C_{G_r}(g_C)|\mathbf1_{C^{-1}}\). Its matching top injection is \(I_\lambda=(-1)^r Z_C\) in the inverse-source convention. Its coordinate in (2) is therefore \((-1)^{r+1}(x+\sum_a\beta_a(\lambda)y_a+\sum_\mu B_{\lambda\mu}z_\mu)\). The class of any integral combination is found by addition in \(W/P_r(K_r)\); its order is the least common multiplier allowing integral recovery for all ordinary characters, or no positive multiplier if it has infinite order. This follows by pairing with the irreducible characters, which span the complex class functions.

## A relation from the residual rank-two source

Let \(\mathcal T\) denote the nonscalar types of weight two, omitting only the scalar doubles. On sources contributing to \(I_P\) the part away from \(P\) has weight exactly two. Thus the [rank-two identity](boundary-all-q.md#rank-two-identity) gives the following identity of functions on the rank-\(r\) source:

\[
 M I_P-\sum_a I_P I_a=\sum_{\sigma\in\mathcal T} I_P I_\sigma .
\]

Here \(|\mathcal T|=qm\), and \(\sum_{\sigma\in\mathcal T}\beta_a(\sigma)=m\) for every \(a\). In \(Q\) the left side equals \((M+m)u=qm\,u\). By the definition of \(z_\sigma\) the right side equals \(-qm\,x-m\sum_a y_a-\sum_{\sigma\in\mathcal T}z_\sigma\). Substitution of the first generator relation gives the asserted second relation. This evaluation uses only the lower-weight calculations, so both sum relations hold also when \(r=5,q=2\).

<a id="restriction-and-degree-two-marks"></a>

## Independent restriction and degree-two orbit coordinates

We use the [previously constructed marked coordinates and witnesses](rank-five-third-detectors.md#independent-coordinates-and-witnesses). Write \(d_j\) for the first-boundary modulus in source rank \(j\); \(d_3=qM,\ d_4=q^2M,\ d_{j\ge5}=M\). Write \(C_j,E_j\) for the common and scalar moduli of the second boundary there. Put \(h=q(q+1)/2\), \(k=(q-2)(q+1)/2\) (the number of simple degree-two orbits), and \(l=\max(k-1,0)\). For all \(r\ge5\) there is a surjection onto

\[
 \mathbb Z/(q^4-1)\oplus\mathbb Z/d_{r-1}
 \oplus(\mathbb Z/C_{r-1})^q\oplus(\mathbb Z/E_{r-1})^h
 \oplus(\mathbb Z/d_{r-2})^{h-1-l}
 \oplus\bigl(\mathbb Z/\operatorname{lcm}(d_{r-2},q^2)\bigr)^l .
\]

**Restriction.** For a fixed norm-one scalar \(a\) restrict \(F\) to \(g\mapsto F(g\oplus a^{-1})\) on \(U_{r-1}(q)\). On each column this multiplies the same target column in smaller source rank by \((-q)^{k_a(h)}\), an integer. A boundary target retains its weight \(2r-3=2(r-1)-1\). Composing with the first-boundary coordinate \(\psi_{r-1}\) therefore defines a map to \(\mathbb Z/d_{r-1}\). It sends \(x\) to zero and \(u=[c_P]\), for a simple \(P\) of degree \(r-2\ge3\), to one. Indeed \(P\) has no scalar component and its target weight is one below the smaller source rank. The previously constructed positive-mark coordinates vanish on both \(x\) and \(u\): for \(x\) this follows by weight, and \(u\) has neither scalar nor weight-two submodules to remove. The four-dimensional mean difference in the next section sends \(x\) to a unit. Thus, after fixing the higher marked coordinates, multiples of \(u\) and then \(x\) adjust the two remaining coordinates independently.

**A difference of degree-two marks modulo \(q^2\).** Here \(q=p^f\), and congruences of rational values are in \(\mathbb Z_{(p)}/q^2\mathbb Z_{(p)}\). Let \(H,K\) be distinct simple degree-two orbits and \(V(\lambda)=1-2c_{J_1(H)}(\lambda_H)+c_{J_2(H)}(\lambda_H)\) for a pure source partition at \(H\); its value is the same for the matching partition at \(K\). Let \(s(\nu)\) be the positive centralizer order. For an actual class function on the source take the sum

\[
 \sum_{\substack{2|\lambda|+|\rho|=r\\ \rho\ \mathrm{avoids}\ H,K}}
  \frac{V(\lambda)\big(F(\lambda_H\oplus\rho)-F(\lambda_K\oplus\rho)\big)}
       {s(\lambda_H)s(\rho)} .
\]

We check integrality on generating columns before reducing. For one degree-two orbit, put \(v=T^2\) and let \(A(v)\) be the series of pure-source masses with empty target, indexed by local partition size. At parameter \(X=q^2\) the mass in size \(j\) is \(X^{j(j-1)/2}/\prod_{i=1}^j(X^i-1)\) by the nilpotent mass formula: the Fitting decomposition of all endomorphisms into nilpotent and invertible parts gives this expression by subtracting the total masses at consecutive dimensions. Hence \(A(v)\) is \(p\)-integral and \(A(v)\equiv1-v\pmod{q^2}\). For a local target partition \(\alpha\), let \(B_\alpha(v)=\sum_\mu B_{\alpha\mu}v^{|\mu|}\). The pure-source series on that column is \(A(v)B_\alpha(v)\) by factoring the group-mean series over primary orbits. At \(X=0\) only the type filling successive whole columns of \(\alpha\), followed by at most one partial column, survives in each size. Thus \(B_\alpha(v)\equiv1+v+\cdots+v^{|\alpha|}\), and \(A(v)B_\alpha(v)\equiv1-v^{|\alpha|+1}\).

Multiplying by \(c_{J_j(H)}\) adds \(j\) to the local target size; modulo \(q^2\) this multiplies the positive-degree part of the last series by \(v^j\). The factor \(V\) therefore contributes the polynomial \((1-v)^2\) to the difference of the two pure-source series. The residual sources have exact series \(\prod_{O\ne H,K}B_{h_O}((-T)^{|O|})/((1-T)A(v)^2)\) by the group mean identity, which is \(p\)-integral. After taking the difference and using \(A(v)\equiv1-v\), the sum on a target \(h\) reduces to

\[
 [T^r](1+T)\big(B_{h_H}(T^2)-B_{h_K}(T^2)\big)
                         \prod_{O\ne H,K}B_{h_O}((-T)^{|O|}).
\]

For a type \(\tau\), its simple-line count at \(H\) is \(B_{\tau H}\equiv\mathbf1_{\tau_H\ne\varnothing}\pmod{q^2}\), and similarly for \(K\). Define \(W_i(h)=\sum_{|\tau|=i}B_{h\tau}(B_{\tau H}-B_{\tau K})\). The displayed coefficient, multiplied by \((-1)^{r-1}\), is \(W_{r-1}(h)-W_r(h)\) modulo \(q^2\). At boundary weight \(2r-3\) these flag sums agree integrally, since their remaining submodules inside a quotient by the weight-two mark have complementary weights \(r-3,r-2\) in \(2r-5\). This gives a homomorphism on the actual quotient.

**Compatibility and the joint lower bound.** The pure weight-two transfer for the array \(\mathbf1_H-\mathbf1_K\) in the linked construction has zero scalar-double corrections and gives the very same integer \(W_{r-1}(h)-W_r(h)\) modulo \(d_{r-2}\), by counting the marked submodule first. Thus reducing this integer modulo \(\operatorname{lcm}(d_{r-2},q^2)\) descends to the quotient: every relation gives zero modulo both moduli, which need not be coprime. Each marked witness \(Y_H\) has one weight-two submodule of type \(H\) and no other such type, interpreted by linearity. Keep the original coordinates for mixed and scalar-Jordan marks. Among the previously used residual coordinates indexed by degree-two orbits, keep the row for one \(K\) relative to the old base, and replace the other \(k-1\) rows by the differences \(H-K\), now with the larger modulus. On their witnesses the matrix is triangular with a unit on each diagonal: assign the coordinate at \(K\) first and correct each difference using \(Y_H\). These replacements preserve joint surjectivity with the other marked coordinates, as in the linked witness proof. The restriction and four-dimensional mean coordinates can then be adjusted independently by \(u,x\) as above. This yields the displayed group, which has \((q+1)^2\) cyclic factors.

<a id="rank-five-primes-away-from-qm"></a>

## An exact cyclic factor in rank five away from \(q(q^2-1)\)

**Theorem.** For \(r=5\) and every prime \(\ell\nmid q(q^2-1)\), the \(\ell\)-primary part of \(S_5/L_{5,7}\) is cyclic of order \(\ell^{v_\ell(q^4-1)}\). Together these primes give a cyclic group of order \((q^2+1)/\gcd(2,q^2+1)\). The proof below uses the proposition when \(q>2\). The [direct integer calculation](test/rank-five-third.py) gives the result for \(q=2\).

Let \(C_0=(q^2+1)/\gcd(2,q^2+1)\). The part prime to \(q(q^2-1)\) of the least multiplier for an integral combination of source values with coefficients \(n_C\) is \(C_0/\gcd(C_0,\sum_C n_C)\). In particular every single class requires exactly \(C_0\) at these primes. Indeed the common coordinate below sends every normalized top indicator to one: by triangularity its value on a weight-\(j\) injection is \((-1)^j\) for \(2\le j\le5\), and a positive normalized top indicator is \(-I_\lambda\). The same observation gives the assertion on all combinations for \(q=2\) from the finite invariant factors and the surjectivity of this coordinate.

**A common coordinate for every \(r\ge5\).** For an actual class function \(F\) on \(U_r(q)\), subtract from its group mean the mean of \(F(g\oplus 1_{U_4(q)})\) over \(g\in U_{r-4}(q)\). For a column \(c_h\), the second mean is \(q^{4\dim\ker(h-1)}\operatorname{avg}_{U_{r-4}}c_h\); both means are integers. Modulo \(q^4-1\) their difference is

\[
 \sum_{i=r-3}^r(-1)^i N_i(h).
\]

At boundary weight \(2r-3\) the four terms cancel by complementary weights. Every weight-\((r-3)\) column maps to \((-1)^{r-3}\), so this is onto \(\mathbb Z/(q^4-1)\) and gives the lower bound in the theorem.

**The signed injection pairing.** Write \(J_\lambda=(-1)^{|\lambda|}I_\lambda\) and \(c_\lambda=|I_\lambda(\lambda)|\) for the positive centralizer order; in this paragraph and below \(c_\lambda\) with a partition subscript used as a scalar denotes this integer. Thus \(J_\lambda(\nu)=c_\lambda B_{\nu\lambda}\). Use \(\langle\ ,\ \rangle\) for the group mean of the product of actual functions. On source rank \(r\),

\[
 \langle J_\lambda,J_\mu\rangle
   =\sum_{\substack{\tau\\|\lambda|+|\mu|-|\tau|\le r}}
         B_{\lambda\tau} B_{\mu\tau}c_\tau . \tag{3}
\]

At positive field sizes, a pair of injections is specified by the two submodules of intersection type \(\tau\) in their domains, an isomorphism between them, and an injection of the module obtained by identifying these submodules. Its weight is \(|\lambda|+|\mu|-|\tau|\). The total coefficient of injections of that weight in the product is consequently the sum of \(B_{\lambda\tau}B_{\mu\tau}I_\tau(\tau)\) with that intersection weight. The product coefficients are polynomials by the unitriangular changes of basis between injections and homomorphism columns, whose products append direct summands. Hence the equality of the aggregated coefficients specializes at the signed parameters. On taking a mean, an injection of weight \(k\le r\) contributes \((-1)^k\) and a larger injection contributes zero. The three signs in the product change \(I_\tau(\tau)\) to \(c_\tau\), proving (3).

**Which source classes have nonunit centralizer?** Work over \(\mathcal O=\mathbb Z_\ell\), and use \(\mathbb Q_\ell/\mathcal O\) as the target for additive characters. Let \(d\) be the order of \(-q\) modulo \(\ell\). It is at least three, since \(\ell\nmid qM\). If \(d>5\), every rank-five centralizer is a unit. Otherwise \(d=3,4,5\); put \(L=\ell^{v_\ell((-q)^d-1)}\). For a nonunit centralizer, the type consists of \(d/s\) copies of a simple on one orbit of degree \(s\mid d\), together with a residual type \(\rho\) of weight \(5-d\). Indeed a nonunit factor \((-q)^{sj}-1\) in the automorphism formula requires \(d\mid sj\), where \(j\) is at most the multiplicity of equal blocks at that orbit. As \(5<2d\), necessarily \(sj=d\), these repeated blocks have length one, and there is only one such factor. Its \(\ell\)-part is \(L\). The orbit supplying these blocks is unique, even when \(\rho\) contains extra blocks there. Removing the prescribed number leaves a unique residual type.

The removed blocks contribute a multiple of \(d\) to the exponent in every Weil column, so every column on such a source is congruent modulo \(L\) to its value on the residual source. The same is true of each injection by unitriangular inversion. Let \(\mathcal T_5\subset S_5\otimes\mathcal O\) be the lattice spanned by the normalized indicators \(J_\nu\) of the top types. In the case \(3\le d\le5\), its quotient in \(S_5\otimes\mathcal O\) has exponent dividing \(L\) and is generated by the images of the injections of weight \(5-d\). All injections of larger weight are zero in this quotient. To see this, reduce source values at the nonunit centralizers modulo \(L\); the kernel on the stable lattice is exactly \(\mathcal T_5\). These residues depend only on \(\rho\), and every \(\rho\) occurs by adjoining a simple degree-\(d\) orbit. The injections of weight \(5-d\) on the residual sources give their normalized indicators, whose centralizers are units. When \(d>5\), \(\mathcal T_5=S_5\otimes\mathcal O\).

**The upper bound.** Let \(\chi\) be a character of \(Q\) into \(\mathbb Q_\ell/\mathcal O\). In the rest of the proof let \(x,u,y_a,z_\mu\) denote its values on the named generators. Its values on normalized rank-five indicators, by the last row of the table, agree with pairing against the function

\[
 W=xJ_\varnothing+\sum_a\frac{y_a}{m}J_a+
                  \sum_{|\mu|=2}\frac{z_\mu}{c_\mu}J_\mu.
\]

Choose arbitrary \(\mathbb Q_\ell\)-lifts of these coefficients. All \(m,c_\mu\) in the denominators are units, and (3) shows that changing lifts leaves the pairing modulo \(\mathcal O\) unchanged on the stable lattice. Write \(\Delta=\chi-\langle W,\cdot\rangle\) modulo \(\mathcal O\). It kills the normalized indicators, so the preceding paragraph completely controls the weights where it can contribute.

Put
\[
 P=\sum_{|\mu|=2}z_\mu/c_\mu,\qquad
 T_0=x+\sum_a y_a/m+P,\qquad
 T_a=y_a+m\sum_{|\mu|=2}\beta_a(\mu)z_\mu/c_\mu .
\]
For \(|\lambda|=3,4\) one has \(\Delta(J_\lambda)=0\). At weight three (3) is untruncated, giving
\(T_0+\sum_a\beta_a(\lambda)T_a+\sum_\mu B_{\lambda\mu}z_\mu=-u-\sum_a\beta_a(\lambda)y_a\).
Taking a simple degree-three orbit yields \(T_0=-u\). At weight four the only terms dropped from (3) have a weight-two input and empty intersection, contributing \(P\). Consequently
\[
 T_0-P+\sum_a\beta_a(\lambda)T_a+\sum_\mu B_{\lambda\mu}z_\mu
     =-u+\sum_\mu B_{\lambda\mu}z_\mu .
\]
Take a simple degree-four orbit, and then \(J_4(a)\) at each scalar, to obtain \(P=0\) and every \(T_a=0\).

At weight three it remains that \(\sum_\mu B_{\lambda\mu}z_\mu=-\sum_a\beta_a(\lambda)y_a\). For \(q>2\), there is a simple degree-two orbit \(H\). Taking \(H\oplus b\) shows that every \(y_b\) has a common value \(y\) and \(z_H=-y\) for every such orbit. The choices \(J_3(a)\), \(J_2(a)\oplus b\) with \(b\ne a\), and \(J_2(a)\oplus a\), successively give \(z_{J_2(a)}=z_{a\oplus b}=z_{a\oplus a}=-y\). For the last step, at the scalar parameter \(X=-q\) the two-box counts are \(X\) for \(J_2(a)\) and one for \(a\oplus a\), and the line count is \(1+X\). The rank-two class equation gives \(P=-y\sum_{\mu}1/c_\mu=-y\). Hence all the \(y_a,z_\mu\) vanish, \(W=x\) is constant, and \(u=-x\). A character is therefore determined by \(x\).

If \(d>5\), then \(\Delta=0\) and the constant column, killed by \(\chi\), gives \(x=0\). If \(d=5\), then \(\Delta\) kills the weight-one injections, on which \(\chi\) vanishes and \(\langle x,J_a\rangle=x\); again \(x=0\). If \(d=3\), then \(\chi(J_\lambda)=x=\langle x,J_\lambda\rangle\) for every weight-two type. The images of those injections generate the residual quotient, so \(\Delta=0\) and the constant column gives \(x=0\). In the remaining case \(d=4\), \(L\Delta=0\); evaluation at the constant column gives \(Lx=0\). The common coordinate modulo \(q^4-1\) attains this bound. Thus the \(\ell\)-primary character group is cyclic of exactly the asserted order, and so is the \(\ell\)-primary part of the quotient.
