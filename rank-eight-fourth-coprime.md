# The prime-to-characteristic quotient for the lift from rank eight to twelve

Let $q=p^f$, $m=q+1$, $M=q^2-1$, $A=q^2+1$, $B=MA$, and $K=q^3+2q^2+3q+2$. Write $Q=L_{8,16}/L_{8,12}$ for the stable Weil-column lattice modulo the columns at the single target $U_{12}(q)$.

**Theorem.** For every prime power the prime-to-$p$ part of $Q$ is
$$
  (\mathbb Z/M)^{K-q-1}\ \oplus\ (\mathbb Z/B)^q\ \oplus\ \mathbb Z/(mB).
$$
Every individual character value has the same prime-to-$p$ recovery multiplier $mB$, including both a simple degree-eight orbit and a scalar Jordan block of length eight. Signed combinations can have smaller multipliers. For every $\ell\mid m$, a signed combination $\sum n_\lambda\chi(g_\lambda)$ reaches the full $\ell$-part of $mB$ precisely when $\sum n_\lambda\not\equiv0\pmod\ell$.

## Four fixed matrices

The normalized Hall algebra over $\mathbb Z[1/q]$ splits both row spans by the monomials in the translation-invariant alphabets. The retained series are the reference scalar alphabet $D$ and the product $G(t)=\prod_O h_O(t^{\deg O})$ of all cyclic alphabets. A monomial of invariant weight $k$ leaves source $s=8-k$ and target $s+4$. For $s\le4$ this target is already stable. The remaining four relative presentations use the following fixed matrices, independent in size of the field. [Hall basis change](rank-six-fourth-coprime.md#separating-the-orbit-labels) · [Matrix construction](tools/fourth-boundary-core.py)

| $s$ | Ambient dimension | Nonunit invariant factors away from $p$ | Remaining columns at $q\equiv\pm1$ |
|---:|---:|---|---|
| 5 | 36 | $M$ | $1,0$ |
| 6 | 65 | $M$ twice | $2,0$ |
| 7 | 110 | $M$ four times, $B$ once | $5,1,0$ |
| 8 | 185 | $M$ eight times, $B$, $mB$ | $10,2,1,0$ |

The stable row basis is obtained by polynomial echelon reduction over $\mathbb Z[Y,Y^{-1}]$. Express the boundary rows in this basis by exact division and remove all available monomial unit pivots. For $\ell\mid M$ put $Y=\sigma+2t$ for $\sigma=\pm1$ with $q\equiv\sigma\pmod\ell$. At $\ell=2$ choose $q\equiv\sigma\pmod4$. Thus $t=(q-\sigma)/2$ has positive $\ell$-valuation, including for even $q$ and odd $\ell$. Work modulo $t^8$. Integer row combinations and column additions give pivot entries with constant coefficient $\pm1$, which have integral inverses in this ring. The last column of the table gives the residual widths, initially and after successive divisions by $M$, then $A$ if needed, then $m$ if needed. Each division is checked coefficient by coefficient. If the divisor begins in degree $h$, the quotient is known modulo $t^{L-h}$ at current precision $L$.

These finite Taylor calculations retain enough precision to determine the actual Smith exponents. Viewed back at original scale, every discarded multiple of $t^{L-h}$ is multiplied by the current and preceding divisors, restoring precision through $t^8$. For odd $\ell$, write $a=v_\ell(t)$. Then $v_\ell(mB)\le2a$. At $\ell=2$, $v_2(q-\sigma)=a+1$, $v_2(q+\sigma)=1$ and $v_2(A)=1$, so $v_2(mB)\le2a+4<8a$ for every $a\ge1$. The local presentations therefore agree modulo an $\ell$-power strictly greater than the largest claimed exponent. Their invertible transformations give the same Smith valuations over $\mathbb Z_\ell$.

For $\ell\nmid qM$ every possible torsion prime divides $|U_8(q)|$, hence $d=\operatorname{ord}_\ell(-q)$ lies between 3 and 8. With $F$ the monic associate of $\Phi_d(-Y)$, use the ring $R[Y]/(F)$, or $R[Y]/(F^2)$ when $d=4$, where $R=\mathbb Z[1/d!]$. Since $d\mid\ell-1$ the denominators are local units. In the ordinary power basis the checker includes each relation and its products by all basis powers of $Y$. Selected full-rank integer minors have gcd a unit in $R$. Modular pivot searches only select the minors; their determinants and gcd are computed in $\mathbb Z$. At $d\ne4$ the columns span the full module. At $d=4$ exact rational null vectors give the matching rank bound on **all** rows and show that $F$ times each standard ring generator belongs to their rational span. The gcd check implies saturation over $R$, so $F$ annihilates the quotient. The quotient is torsion-free over $R$, thus also over the principal ideal domain $R[i]$ (a nonzero Gaussian element divides its nonzero norm). Its $R$-rank gives free $R[i]$-ranks $0,0,1,2$ at $s=5,6,7,8$. Specializing the thickened calculation modulo $\ell^{2v_\ell(A)}$ gives valuation exactly $v_\ell(A)$ on each remaining factor. [Restriction on torsion primes](fourth-boundary-rational.md#every-rank-from-seven) · [Symbolic verifier](test/rank-eight-fourth-core.py)

If $e_k$ counts the invariant monomials of weight $k$, then $e_0=1$, $e_1=q-1$, and the degree-three Hall dimension is $K=10+5e_1+2e_2+e_3$. The table supplies $8+4e_1+2e_2+e_3=K-q-1$ copies of $M$, $1+e_1=q$ copies of $B$, and one of $mB$. This proves the group formula. The preceding rank has largest factor $MB$, which is larger by $q-1$. [Rank-seven comparison](rank-seven-fourth-coprime.md)

## Why every single class reaches the exponent

Multiplication by a scalar Weil column sends the weight-twelve target lattice into the weight-thirteen target lattice, since products of columns correspond to direct sums of targets. It preserves the stable source lattice. On a normalized class indicator it is multiplication by $(-q)^{k_a}$, a unit away from $p$, where $k_a$ is the number of blocks at the chosen scalar. Every rank-eight class indicator already has order divisible by $B$ in the third boundary. Hence $B$ divides its prime-to-$p$ order in the fourth boundary. [Third-boundary recovery](high-rank-third.md#recovery-on-any-combination-of-classes)

It remains to test the unique longest factor at $\ell\mid m$. In the weight-zero invariant summand, follow the 185 top-degree monomials in the retained generators $D_i,G_j$ through the same unit pivots as the relations. Dividing all remaining relations by a common scalar preserves the coordinate projection on these test vectors. Immediately before the final division by $m$, only one column remains. At $Y=-1$ its residue on the top monomials, up to one common sign, is $1$ on every monomial in $D$ alone and $0$ on every monomial containing a positive coefficient $G_j$. At $Y=1$ the same statement holds modulo 2. The verifier checks all 185 entries at both expansion points. Thus, on the top polynomial of a class symbol, the residual coordinate modulo $\ell$ is the specialization $D_i\mapsto 1$, $G_j\mapsto0$ ($i,j>0$), with all positive invariant variables set to zero.

Under this specialization a cyclic generator from every orbit has value one. Indeed each Adams operation on the reference alphabet sends the single variable $1$ to $1$, and setting the invariant alphabets to zero assigns $h_O(z)=(1-z)^{-1}$ to every orbit except the eliminated scalar. For that scalar $c$, solving for its series from $G(t)=1$ gives
$$
 h_c(t)=\frac{1-qt}{(1+t)(1-t)}\equiv\frac1{1-t}\pmod\ell,
$$
using the orbit product $\prod_O(1-t^{\deg O})^{-1}=(1+t)/(1-qt)$. Sending every class symbol $v_\lambda$ to one is a homomorphism of the normalized Hall algebra: the coefficients in a product sum to one as extension probabilities, an identity that specializes to the signed parameters. It agrees on all cyclic generators with the preceding specialization. Consequently every normalized indicator has residue one up to the common sign. Every other cyclic factor has strictly smaller $\ell$-exponent. This proves both the single-value multiplier and the signed residue criterion.

## Exact multiplier of any signed combination

Expand the input indicators in the cyclic basis by their flag counts. After changing the alphabets, add terms with the same invariant monomial and take the order of that coefficient in its relative matrix. The least common multiple of their prime-to-$p$ orders is the exact prime-to-$p$ multiplier. The four matrices above suffice for every field and every signed input. This method gives all valuations even when the sum of the coefficients is divisible by a prime of $m$. [Recovery algorithm](rank-six-fourth-coprime.md#least-multiplier-of-a-combination) · [Calculator](tools/rank-six-fourth-coprime.py)

```sh
python -B -S test/rank-eight-fourth-core.py
python -B -S tools/rank-six-fourth-coprime.py 3 --rank 8 --term 1 8.0:1
python -B -S tools/rank-six-fourth-coprime.py 3 --rank 8 --term 1 1.0:8
python -B -S test/rank-six-fourth-coprime.py 2 3 --rank 8 --limit 128
```

The two indicators at $q=3$ both give $320$. The last command compares the fixed-core calculation with the original labelled relative lattice, including 24 signed combinations per field and different choices of the two distinguished scalar labels.
