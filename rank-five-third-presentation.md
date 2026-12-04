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

The proposition gives \(2+m+m^2\) marked generators before eliminations. In rank five at \(q=2\) the argument below proves the first four rows and both relations. The [direct certificate](test/rank-five-third.py) supplies the last row on all 141 classes in this case, where the degree-two simple used in the general proof is absent. The [minimal-generator corollary](#minimum-generator-count) gives the exact count \(m^2\) and the [rank-five classification](rank-five-third-classification.md) gives their invariant factors.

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

<a id="minimum-generator-count"></a>

### The exact minimum number of generators

**Corollary.** The least number of generators of \(S_r/L_{r,2r-3}\) is exactly \((q+1)^2\) for every \(r\ge5\). For each prime \(\ell\mid q^2-1\), its reduction modulo \(\ell\) has dimension \((q+1)^2\). At \(r=5\) this dimension holds also in the defining characteristic.

Put \(A_\mu=[I_P I_\mu]=-x-\sum_a\beta_a(\mu)y_a-z_\mu\). For every \(a\) there is an additional integral identity on the rank-two source,

\[
 qm I_a=-m I_{J_2(a)}+I_{a\oplus a}
                     -q\sum_{b\ne a} I_{a\oplus b}.
\]

At a top type \(\mu\) the required coefficient is \(qm(-m)\beta_a(\mu)/I_\mu(\mu)\). It vanishes outside the three displayed families. Their positive centralizer orders are \(qm,\ qmM,\ m^2\), respectively, and their simple-line counts are \(1,\ 1-q,\ 1\). These give exactly the displayed coefficients. Multiply this identity by \(I_P\), whose support has a residual source of rank two, and use \([I_P I_a]=-u\). This gives

\[
 A_{a\oplus a}=-qm\,u+m A_{J_2(a)}
                         +q\sum_{b\ne a}A_{a\oplus b}.
\]

Thus each \(z_{a\oplus a}\) is eliminated integrally with coefficient one. Neither of the two original sum relations involves any of these double indices. They eliminate one \(y_a\) and one of the remaining \(z_\mu\), leaving \(2+m+m^2-m-2=m^2\) generators. At \(r=5,q=2\) the [direct calculation](test/rank-five-third.py) supplies the same upper bound. Conversely, the [independent marked coordinates and the two unmarked coordinates](rank-five-third-detectors.md) give \(m^2\) cyclic factors, all of order divisible by \(M\), in a quotient. Reducing this surjection modulo any prime dividing \(M\) proves both optimality and the dimension assertion. In rank five the strengthened lower bound there has all \(m^2\) orders divisible by \(q\), so it gives the defining-characteristic dimension as well.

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

**Compatibility and the joint lower bound.** The pure weight-two transfer for the array \(\mathbf1_H-\mathbf1_K\) in the linked construction has zero scalar-double corrections and gives the very same integer \(W_{r-1}(h)-W_r(h)\) modulo \(d_{r-2}\), by counting the marked submodule first. Thus reducing this integer modulo \(\operatorname{lcm}(d_{r-2},q^2)\) descends to the quotient: every relation gives zero modulo both moduli, which need not be coprime. Each marked witness \(Y_H\) has one weight-two submodule of type \(H\) and no other such type, interpreted by linearity. Keep the original coordinates for mixed and scalar-Jordan marks. If \(k>0\), among the previously used residual coordinates indexed by degree-two orbits keep the row for one \(K\) relative to the old base, and replace the other \(k-1\) rows by the differences \(H-K\), now with the larger modulus. At \(q=2\) there are no such orbits and this replacement is empty. On the new witnesses the matrix is triangular with a unit on each diagonal: assign the coordinate at \(K\) first and correct each difference using \(Y_H\). These replacements preserve joint surjectivity with the other marked coordinates, as in the linked witness proof. The restriction and four-dimensional mean coordinates can then be adjusted independently by \(u,x\) as above. This yields the displayed group, which has \((q+1)^2\) cyclic factors. The same replacements apply to the stronger rank-five surjection in the linked note, preserving its modulus \(q(q^4-1)\) and its enhanced mixed-pair coordinates.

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

<a id="all-ranks-primes-away-from-qm"></a>

## The same cyclic factor in every higher rank

**Theorem.** In every rank \(r\ge6\), the part of \(S_r/L_{r,2r-3}\) at primes \(\ell\nmid qM\) is the same cyclic group of order \(C_0=(q^2+1)/\gcd(2,q^2+1)\) as in rank five. Each positive normalized source indicator is a generator of this cyclic group; in the four-dimensional mean coordinate they all have value one. Thus the part of the least multiplier prime to \(qM\) equals \(C_0/\gcd(C_0,\sum_C n_C)\) in these ranks as well.

**A transfer with kernel \(\lambda\).** Let \(k=r-|\lambda|\). Use the normalized Hall transfer from functions on the rank-\(k\) source to functions on the rank-\(r\) source, with

\[
 (T_\lambda f)(\nu)=a_\lambda\sum_\gamma g^\nu_{\gamma,\lambda} f(\gamma),
 \qquad
 T_\lambda I_\sigma=\sum_\kappa
 g^\kappa_{\sigma,\lambda}\frac{a_\sigma a_\lambda}{a_\kappa}I_\kappa,
 \qquad a_\lambda=I_\lambda(\lambda).
\]

Indeed one first chooses the preimage of an injection into the quotient by a submodule of type \(\lambda\). This gives the second formula before signed specialization. Its coefficients are \(\ell\)-integral for \(\ell\nmid q\). At a positive local field size \(X\) the Riedtmann counting argument gives

\[
 X^{\dim\operatorname{Hom}(\sigma,\lambda)}
 g^\kappa_{\sigma,\lambda}(X)
        \frac{a_\sigma(X)a_\lambda(X)}{a_\kappa(X)}
 =\#\big\{\text{extension classes of }\sigma\text{ by }\lambda
                      \text{ with middle type }\kappa\big\}.
\]

In fact there are \(g^\kappa_{\sigma,\lambda}a_\sigma a_\lambda\) labeled exact sequences with this middle term, and changing middle coordinates has stabilizer \(\operatorname{Hom}(\sigma,\lambda)\). On the left the numerator is an integer polynomial and \(a_\kappa(X)\) is monic. Polynomial division leaves a proper fraction tending to zero at arbitrarily large positive prime powers. The fraction is an integer there by the count, so its numerator is identically zero. Specialization thus introduces only powers of the orbit parameter in the denominator. Products over all orbits prove the assertion. In addition \(T_\lambda1=I_\lambda\), and \(T_\lambda\) sends a weight-\(j\) injection to a combination of injections of weight \(r-k+j\).

Let \(\mathcal T_r\) denote the \(\mathbb Z_\ell\)-span of the normalized top indicators. Use \(d=\operatorname{ord}_\ell(-q)\ge3\). We need three consequences of the transfer:

1. If \(k<d\), then \(I_\lambda\in\mathcal T_r\). In rank \(k\) every centralizer is an \(\ell\)-unit, so the constant function belongs to \(\mathcal T_k\). Transfer it.
2. If \(k=d=4\) and \(L=\ell^{v_\ell(q^4-1)}\), then \(L I_\lambda\in\mathcal T_r\). In rank four every centralizer has \(\ell\)-part dividing \(L\), by the automorphism formula, so \(L\cdot1\in\mathcal T_4\).
3. If \(k=4,d=3\), then \(I_\lambda\) belongs to the sum of \(\mathcal T_r\) and the \(\mathbb Z_\ell\)-span of the injections of weight \(r-3\). Indeed on the rank-four source
   \[
   1+\frac1m\sum_{a\in A}I_a\ \in\ \mathcal T_4.
   \]
   The only nonunit centralizers contain one packet of three dimensions as in the preceding rank-five proof. Their \(\ell\)-part is exactly \(\ell^{v_\ell((-q)^3-1)}\). Remove the packet; the remaining scalar \(b\) contributes \(I_b=-m\) and all other \(I_a=0\) modulo that power. Since \(m\) is a unit, the displayed function is divisible on each class by the \(\ell\)-part of its centralizer. Transfer this relation.

**The character calculation.** Normalize the generator values by the common sign \((-1)^{r+1}\); thus \(x,u,y_a,z_\mu\) in this calculation are that sign times the character on the four families. With \(W,\Delta,T_0,T_a,P\) as in the rank-five proof, the top injection row again says that \(\Delta\) kills \(\mathcal T_r\). By point 1 it vanishes on injections of weights \(r-2,r-1\). At the former weight the Gram sum (3) is untruncated, and at the latter it drops only the empty intersection with a weight-two input. The desired values of \(\chi(J_\lambda)\) in those weights are respectively \(-u-\sum_a\beta_a(\lambda)y_a\) and \(-u+\sum_\mu B_{\lambda\mu}z_\mu\). The same equations as before give \(T_0=-u,\ P=T_a=0\) (use a simple of each weight and \(J_{r-1}(a)\)), and

\[
 \sum_{|\mu|=2} B_{\lambda\mu}z_\mu=-\sum_a\beta_a(\lambda)y_a
                      \qquad (|\lambda|=r-2).
\]

Take \(\lambda\) to be a simple of degree \(r-3\) plus \(a\). It has just one scalar line and no weight-two submodule, proving \(y_a=0\). If \(r\ge7\), adjoining a simple of degree \(r-4\ge3\) to each \(\mu\) gives \(z_\mu=0\). In rank six take \(J_4(a)\), then \(J_3(a)\oplus b\) (\(b\ne a\)), then \(J_3(a)\oplus a\); these successively force the coordinates for \(J_2(a),a\oplus b,a^{\oplus2}\) to vanish. In the third test the semisimple plane is unique. Finally \(H\oplus a^{\oplus2}\) kills the coordinate for any simple degree-two orbit \(H\); at \(q=2\) this set is empty. Consequently \(W=x\), \(u=-x\), and the character is determined by \(x\).

For \(|\lambda|=r-3\), \(\chi(J_\lambda)=x=\langle x,J_\lambda\rangle\), so \(\Delta(J_\lambda)=0\). In weight \(r-4\) the desired value is zero, whereas the constant pairing is \(x\). Point 1 therefore forces \(x=0\) if \(d>4\); point 3 forces the same conclusion for \(d=3\). Point 2 forces \(Lx=0\) if \(d=4\). The surjective four-dimensional mean coordinate realizes the remaining bound. Its value on a normalized top indicator is one by triangularity, proving also the assertion for integral combinations of class values.

<a id="rank-five-defining-upper"></a>

## The defining-characteristic group in rank five

**Theorem.** Let \(q=p^f\). The \(p\)-primary part of \(S_5/L_{5,7}\) is isomorphic to
\[
 \mathbb Z/q\ \oplus\ (\mathbb Z/q^2)^{m^2-1}.
\]
The image of \(x\) in the \(p\)-primary part has order \(q\). For \(q=2\) the [integer verification](test/rank-five-third.py) gives the result. For \(q>2\), the [marked lower bound](rank-five-third-detectors.md) and its [single-orbit certificate](rank-five-third-local-mark.md) give a quotient with the stated \(p\)-primary factors: one factor comes from the modulus \(q(q^4-1)\) and each of the other \(m^2-1\) moduli is \(q^2M\). It remains to prove the matching upper bound; equality of orders then gives the isomorphism.

**Transferring the rank-two identity.** Use the transfer just defined, now with a kernel \(\alpha\) of weight three. For its application to \(I_\sigma\) let \(\mathcal E_{\alpha,\sigma}\) denote summation against the transfer coefficients on middle types \(\kappa\). The coefficients sum to one. Their marked sums are
\[
\begin{aligned}
 \mathcal E_{\alpha,\sigma}\beta_b(\kappa)&=\beta_b(\alpha)+\beta_b(\sigma),\\
 \mathcal E_{\alpha,\sigma} B_{\kappa\mu}
 &=B_{\alpha\mu}+B_{\sigma\mu}
   +\sum_{b,c\in A} H^\mu_{bc}\beta_b(\alpha)\beta_c(\sigma),
 \qquad
 H^\mu_{bc}=m^2g^\mu_{c,b}/a_\mu .
\end{aligned}
\]
Here \(|\mu|=2\), and \(g^\mu_{c,b}\) is the Hall polynomial for a simple submodule \(b\) with simple quotient \(c\). These follow from the [extension-average formula](rank-five-third-detectors.md#pure-removal-of-a-submodule-of-weight-two): divide its formula on \(I_\mu\) by \(a_\mu\). At positive field size it counts an embedding into the middle term by the kernel of its projection, the resulting embedding into the quotient, and the lifts along a uniformly chosen extension. It applies equally when the kernel and the marked input have a common orbit. For fixed \(b\), the only nonzero coefficients \(q\sum_c H^\mu_{bc}\) are \(m\) for \(J_2(b)\), \(-1\) for \(b^{\oplus2}\), and \(q\) for each mixed type \(b\oplus c\), \(c\ne b\). Indeed the relevant Hall numbers are one, \(1-q\), and one and the centralizers are \(qm,qmM,m^2\).

Take \(\alpha=J_3(a)\), \(J_2(a)\oplus b\) with \(b\ne a\), or \(H\oplus b\) with \(H\) simple of degree two. On each input of the rank-two identity
\(M I_\varnothing-\sum_c I_c=\sum_{\sigma\in\mathcal T} I_\sigma\),
the transfer denominator divides \(q^2\). Indeed the weighted dimension \(\sum_O |O|\dim\operatorname{Hom}(\sigma_O,\alpha_O)\) is at most two on these inputs. At a scalar, a cyclic block pair contributes the smaller length; a mixed scalar input meeting both components contributes one at each. For \(H\oplus b\) the input \(H\) contributes two on its degree-two orbit, and every scalar input contributes at most one. A repeated scalar double is absent from the input set. The counting-polynomial argument for the transfer, before specializing, proves that multiplication by \(q^2\) clears these denominators, prime by prime.

We record the arithmetic of the projection. Write \(N=|\mathcal T|=qm\). The unmarked contributions after transferring and taking the left side minus the right side, before the common scale \(q^2\), are \(N(u+x)\). The simple marks contribute \((M+N)\sum_b\beta_b(\alpha)y_b+m\sum_b y_b\). For each \(\mu\) the two-box coefficient is
\[
 (N-m)B_{\alpha\mu}+\mathbf1_{\mu\in\mathcal T}
               +q\sum_b\beta_b(\alpha)\sum_c H^\mu_{bc}.
\]
Here \(\sum_{\sigma\in\mathcal T}\beta_c(\sigma)=m\), whereas \(\sum_{a\in A}\beta_c(a)=1\). The constant terms cancel by \(\sum y_b=-m(u+x)\) and \(\sum_{\mathcal T}z_\mu=m(u+x)\). Expanding the scalar-double elimination above and substituting \(\sum y_b=-m(u+x)\) gives
\[
 m z_{J_2(b)}-z_{b^{\oplus2}}+q\sum_{c\ne b}z_{b\oplus c}=-N y_b .
\]
Hence \(N-m=M\) and the weighted transfer gives an exact relation in \(Q\):
\[
 q^2 M\left(\sum_b\beta_b(\alpha)y_b
                       +\sum_{|\mu|=2}B_{\alpha\mu}z_\mu\right)=0. \tag{4}
\]
All projected coefficients in (4) are obtained after applying the integral multiple of the transfer to the pointwise rank-two identity.

Localize at \(p\), where \(m,M\) are units, and temporarily divide the group by its subgroup killed by \(q^2\). For \(J_3(a)\) equation (4) gives \(z_{J_2(a)}=-y_a\). For \(J_2(a)\oplus b\) it now gives \(z_{a\oplus b}=-y_b\). Reversing the two labels proves that every \(y_a\) has one common value \(y\). Finally \(H\oplus b\) gives \(z_H=-y\). These are all \(N\) nonscalar types. Their sum relation is \(-Ny=-my\); as \(N-m=M\) is a unit, \(y=0\). The double eliminations dispose of the remaining \(z_\mu\), and the first sum relation gives \(u+x=0\) in this temporary quotient. We have proved in the actual localized group that \(q^2 y_a=q^2z_\mu=q^2(u+x)=0\).

**One long block on each orbit.** Take a target \(K\) having one block of length five on each orbit of degree at most five. This is a finite target. On every rank-five source its fixed tensor dimension is exactly five, so its column is the constant \((-q)^5\); in particular \([c_K]=0\). In its Hall expansion, \(B_{K\lambda}=1\) for types having at most one block per orbit and zero otherwise. Call such types regular. The number \(R_j\) of regular types of weight \(1\le j\le5\) is \(m q^{j-1}\), and \(R_0=1\). Indeed
\[
 \prod_O(1-T^{|O|})^{-1}=\frac{1+T}{1-qT}:
\]
the logarithmic coefficients count the \(q^k-(-1)^k\) fixed points of the \(k\)-th power of \(v\mapsto v^{-q}\), divided by \(k\). The choices in \(K\) suffice through weight five.

On the regular types of weight \(j\), the sum of \(\beta_a\) is \(R_{j-1}\), since removing a box at \(a\) is a bijection from those containing it to all regular types of weight \(j-1\). For each \(\mu\in\mathcal T\) the sum of \(B_{\lambda\mu}\) is similarly \(R_{j-2}\): remove two boxes on one scalar block, one at each of two scalar blocks, or one degree-two box. The scalar double never occurs inside a regular type. In the relation \([c_K]=0\) the four coefficients of \(x,u,\sum y_a,\sum_{\mathcal T}z_\mu\) from the table are thus \(R_2-R_5,\ R_3-R_4,\ R_2-R_4,\ R_2-R_3\). Substitution of the sum relations gives
\[
 \big(R_2-R_5+m(R_4-R_3)\big)x+(m-1)(R_4-R_3)u=0,
 \qquad\text{i.e.}\quad qM(x-q^2u)=0 . \tag{5}
\]
In the localized group, \(qx=q^3u=-q^3x\), and \(1+q^2\) is a unit. Consequently \(qx=0\) and \(q^2u=0\). The elimination down to \(m^2\) generators retains \(x\), establishing the claimed upper bound.

<a id="rank-five-primes-dividing-m"></a>

## Rank five at primes dividing \(M=q^2-1\)

**Proposition.** Let \(\ell\mid M\). The first \(m^2-1\) invariant factors of the \(\ell\)-primary part of \(S_5/L_{5,7}\) are exactly \(\ell^{v_\ell(M)}\). The last divides \(\ell^{v_\ell(M(q^4-1))}\). The argument below proves the upper bound for this last factor; the four-dimensional mean gives a lower bound of \(\ell^{v_\ell(q^4-1)}\). At \(q=2\) the [integer calculation](test/rank-five-third.py) determines all the factors.

Suppose \(q>2\) and work in the \(\ell\)-primary group. Here \(q\) is a unit. Write \(v=Mu\), \(w=Mx\). Apply (4) directly to \(My_a,Mz_\mu\). As above the three kernel choices show that all \(My_a\) are equal to a single \(y\), and \(Mz_\mu=-y\) for \(\mu\in\mathcal T\). This time the sum relation gives \(My=0\); we cannot cancel \(M\). The scalar-double elimination gives \(Mz_{a^{\oplus2}}=-y\) as well, since \(N-m-q^2=-1\). Equation (5) gives \(w=q^2v\).

It remains to relate \(y\) and \(v\) without dividing by \(m\). Choose a simple degree-two orbit \(H\), and add one simple there to the long target \(K\) in the proof of (5). The column of \(K\oplus H\) is \((-q)^5 c_H\), with \([c_H]=x\). Let \(G(t)=\sum_jR_jt^j\), working only through degree five. The generating function for submodule totals of \(K\oplus H\) in these weights is \(G'(t)=(1+q^2t^2)G(t)\). Indeed write \(v_0=t^2\) and \(S=q^2\) for the local size variable and field parameter. In a local target with partition \((5,1)\) the line count is \(1+S\); in size two the cyclic plane count is \(S\), and the semisimple plane count is one. These are all the required local sizes. Thus, through \(t^5\), its subgroup series is \((1+S v_0)/(1-v_0)\), replacing \(1/(1-v_0)\). The weighted simple-\(H\) mark has local coefficients \(1+S\) at size one and \(1+2S\) at size two: the cyclic plane contributes \(S\) lines in total and the unique semisimple plane contributes \(1+S\). Consequently its global marked series is \(t^2 G'(t)+q^2t^2G(t)\). Every other mark in the table retains its previous rule with \(G\) replaced by \(G'\), since it is on disjoint orbits.

For any sequence \(F(t)=\sum F_jt^j\) with shifted marked series \(tF,t^2F\) on the simple and nonscalar weight-two types, and zero on doubles, the sum relations give the formal contribution
\[
 A(F)=\big(F_2-F_5+m(F_4-F_3)\big)x+q(F_4-F_3)u .
\]
In particular \(A(G)=0\) by (5), and \(A(t^2G)=-qx+qM u\). The extra \(H\)-mark contributes \(q^2(R_2-R_3)z_H=-q^3M z_H\). The actual column identity therefore gives
\[
 q^2(-qx+qM u)-q^3M z_H=(-q)^5x,
 \qquad q^3M(x+u-z_H)=0 .
\]
Thus \(w+v+y=0\). In particular \(MQ_\ell\) is generated by \(v\), with \(M(1+q^2)v=0\). This yields the claimed upper bound for the largest invariant factor. All other factors divide the \(\ell\)-part of \(M\), because \(MQ_\ell\) is cyclic. The independent \(m^2\) lower coordinates of orders divisible by \(M\) give equality for these \(m^2-1\) factors.
