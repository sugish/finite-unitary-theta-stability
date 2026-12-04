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
