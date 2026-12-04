# Character recovery from four local tests on the classes in a combination

Put $q=p^f$, $m=q+1$. Use the inverse matching class types $\lambda$ and let $S=\sum n_\lambda Z_\lambda$ be a signed combination of normalized rank-six indicators. First check the integer free coordinate [given by the missing character](fourth-boundary.md#the-missing-character). If it is nonzero, no positive multiplier exists. Suppose henceforth it vanishes. Write $w_\tau=\sum n_\lambda B_{\lambda\tau}$ for the signed subgroup counts with $|\tau|\le3$, including $w_\varnothing=\sum n_\lambda$. Fix one scalar $b$ and write $o(h,E)=h/\gcd(h,E)$, with the gcd taken over all entries of the list $E$.

**Theorem.** For every prime power $q$, let $d_j$ be the order of $S$ in the family at level $j$ below. Then $\operatorname{lcm}(d_1,d_2,d_3,d_4)$ is its exact defining-characteristic recovery multiplier. The [rank-six classification](rank-six-fourth-classification.md) gives the defining-characteristic factors
$$
 q^{[n_3+1]},\quad
 (q^2)^{[k_3-n_3-1-e-q]},\quad
 (q^3)^{[e]},\quad (q^4)^{[q]} .
$$
Brackets denote multiplicity. Here $k_3=q^3+2q^2+3q+2$, $n_3=(q^3-q)/3$, $e=\binom q2$ for $q\ge3$ and $e=3$ for $q=2$. The list has a separate [exact Smith check](rank-six-fourth-characteristic.md) at $q=2,3,4,5,7,8$. Multiplying the defining-characteristic multiplier by its [known coprime part](rank-six-fourth-coprime.md#least-multiplier-of-a-combination) gives the least positive integer recovering the prescribed combination for every ordinary character.

## First level

Take $d_1=o(q,E_1)$ with entries $w_P$ for every simple cubic orbit $P$, and one further entry
$$
 \sum_{\lambda\, :\, |\lambda_b|\ge3} n_\lambda ,
$$
where $|\lambda_b|$ is the number of boxes in the local partition at $b$. The cubic marks are the [individual cubic functionals](rank-six-fourth-cubic.md). For the extra entry use the adjusted pure-removal functional on the [additional order-$q$ witness](rank-six-fourth-cubic.md#one-additional-summand-from-regular-types). After subtracting its cubic component, its three coefficients at the partitions $(3),(2,1),(1,1,1)$ of the one scalar $b$ all reduce to one modulo $q$. Indeed $c_{(3)}=q^2m$, $c_{(2,1)}=q^3m^2$, $c_{(1,1,1)}=q^3 m(q^2-1)(q^3+1)$ in the displayed array there. The sum of their subgroup counts is one modulo $q$ exactly when the partition at $b$ has size at least three, by the local subgroup series at zero. A common sign on the top indicators does not affect any order.

## Second level

Use the following three families of genuine maps. Compute $d_2$ as the lcm of the three resulting orders. These formulas specify all lifts of the rows needed for the [second-layer spanning proof](rank-six-fourth-second-layer.md).

1. For each scalar $a\ne b$, replace each input class by the formal rank-five list of its quotients by a line at $a$, minus those by a line at $b$. Apply the full **defining-characteristic** part of the [rank-five third-boundary formula](rank-five-third-classification.md#closed-recovery-test). For a line of label $a$ shortening one block of length $h$ in $\lambda_a$, with $s$ blocks of that length and $t$ longer blocks, the multiplicity is $(-q)^t(1+(-q)+\cdots+(-q)^{s-1})$. These are precisely the signed multiplicities of the simple-removal transfer.
2. For each scalar $a$ multiply each $n_\lambda$ by $(-q)^{k_a(\lambda)}$, where $k_a$ counts the blocks at $a$. On the resulting class list take the defining-characteristic part of the [rank-six third-boundary formula](rank-six-third-classification.md#closed-recovery-test). Multiplication of functions by the scalar column $c_a$ gives exactly those weights on normalized indicators and sends the boundary target to weight nine.
3. Use all pure-plane removals followed by the common coordinate at the second boundary in rank four. Put
   $$
   A_\mu=w_\mu-m\sum_{|\nu|=3}w_\nu\,g^\nu_{\mu,b}.
   $$
   The Hall coefficient counts a line at $b$ with quotient $\mu$ by the shortening formula above. Duality of finite modules interchanges the two marks in this coefficient. For a cyclic plane $J_i$, scalar double $D_i$, two distinct scalars $ij$, or quadratic simple $H$, set
   $$
   a_{J_i}=A_{J_i}+mA_{D_i},\qquad
   a_{ij}=A_{ij}+q(A_{D_i}+A_{D_j}),\qquad a_H=A_H.
   $$
   Take $o(q^2,(a_\mu-a_{J_b})_{\mu})$ over the types $J_i,ij,H$. In fact a pure-plane array has arbitrary integers $u_\mu$ of sum zero on those types and value $m u_{J_i}+q\sum_{j\ne i}u_{ij}$ on $D_i$. Its marked triple array is $-m\sum u_\mu g^\nu_{b,\mu}$ with the **extended** plane array. Thus eliminating the double types gives exactly the differences just stated. [Integral plane arrays and triple marks](rank-six-fourth-split-primes.md#pure-submodule-removal)

## Third and fourth levels

On a top indicator evaluate the signed marks in each of the two small integer polynomial tables. Use the merged `marks` and the applicable `additional_marks`, evaluated at the given $q$. Exchange of the two distinguished labels changes the sign. The combined entries on $S$, up to one common sign, are the corresponding table values on scalar, plane and triple marks weighted by $w_\tau$. In the notation of the [three-power](rank-six-fourth-characteristic-third-power.md) and [fourth-power](rank-six-fourth-characteristic-fourth-power.md) proofs, take
$$
 d_3=o(q^3,(G_{i,j}+G_{j,b}+G_{b,i})(S)_{i<j,\ i,j\ne b}),\qquad
 d_4=o(q^4,(F_{i,b}(S))_{i\ne b}).
$$
At $q=2$ additionally include in the third-level list the three coordinates modulo eight of the finite rank-six Smith calculation. The calculator extracts these from the fixed labelled source matrix at that one field. Thus it includes the two scalar directions not supplied there by the triangle argument. [Cubic mark table](test/rank-six-fourth-q3.json) · [Fourth-power mark table](test/rank-six-fourth-q4.json)

## Why the four tests suffice

Write $T$ for the $p$-primary torsion. A homomorphism to $\mathbb Z/q^j$, reduced modulo $p$, vanishes on all cyclic generators of order at most $q^{j-1}$. Under the stated list of factors the dimension available to such reductions is exactly the number of factors of order at least $q^j$. The $q$ fourth-level rows reach this dimension at $j=4$. The [joint triangle and fourth-power pairing](rank-six-fourth-characteristic-third-power.md#keeping-all-the-fourth-power-coordinates) reaches it at $j=3$. At $q=2$ the three independent modulus-eight Smith projections on the order-eight summands, together with the two fourth-level rows, reach the dimension five. At $j=2$ the [labelled Hall span](rank-six-fourth-second-layer.md#dimension-of-the-span) gives exactly $k_3-n_3-1$ independent reductions from the second-level rows and the triangle rows. The first-level functionals have independent pairings on the $n_3+1$ specified witnesses of order $q$, on which the reductions of the higher-level tests vanish.

Consequently one can retain $q$ fourth-level rows, then $e$ third-level rows, then $k_3-n_3-1-e-q$ square-level coordinates and the $n_3+1$ first-level rows so that the reductions of all the chosen coordinates are independent. The lifts in the square family here include the longer coordinates of the two preceding third-boundary formulas. The lower-order coordinates from those same formulas can be omitted in this spanning argument. The joint map onto the corresponding product of cyclic groups is surjective modulo $p$, hence surjective. Its target has the order of $T$, so it is injective as well. The order in all tests is therefore the order of the element itself.

## An exact multiplier on a swapped pair of blocks

For every $q$ and any two distinct scalar labels $i,j$, the least uniform recovery multiplier of
$$
 \chi(J_4(i)\oplus J_2(j))-\chi(J_2(i)\oplus J_4(j))
$$
is **$q^4(q^2-1)^2$**. This statement holds independently of any remaining multiplicity question. The two types have the same free value. Their difference equals, up to sign, $t_{J_3(i)}-t_{J_3(j)}$ in the marked presentation, and its defining-characteristic order is exactly $q^4$ by the [scalar-difference splitting](rank-six-fourth-q4-split.md#matching-the-upper-bound-and-splitting).

Put $M=q^2-1$, $A=q^2+1$ and $B=MA$. For $q\ge3$ use the [two-alphabet decomposition](rank-six-fourth-coprime.md#separating-the-orbit-labels), taking the base scalar $b$ and the eliminated scalar distinct from each other and from $i,j$. Write $D_h$ for the length-$h$ cyclic symbol at $b$. Each of $h_i(z),h_j(z)$ is $D(z)$ times its own invariant series $U(z)$. In $h_{i,4}h_{j,2}-h_{i,2}h_{j,4}$ the invariant degree-zero term vanishes. The degree-one term is
$$
   (U_{i,1}-U_{j,1})(D_3D_2-D_1D_4).
$$
Its two coefficients belong to the source-five, target-seven core, the invariant-degree-zero direct summand in the same decomposition of the rank-five third boundary. The normalized Hall translation of $D_3D_2-D_1D_4$, through degree two, is just $D_2$. In fact $T D_n=1+D_1+\cdots+D_n$: the two constant terms, the two linear terms and the $D_1^2$ terms cancel, leaving one copy of $D_2$. Thus the rank-five marked image, up to a common sign, is $z_{J_2(b)}$. Use a different base label in the [rank-five recovery formula](rank-five-third-classification.md#closed-recovery-test). The reduced plane coordinate is one and the long coordinate is $A$ modulo $MB$, so the prime-to-$p$ order of this element is $\operatorname{lcm}(M,MB/A)=M^2$.

At primes dividing $M$, higher invariant degrees contribute core exponents dividing $M$ by the [core Smith table](rank-six-fourth-coprime.md#fixed-polynomial-matrices). At primes away from $qM$ the two classes have identical scalar block counts at every orbit, so all [remaining order-four prime tests](rank-six-fourth-large-primes.md) vanish on their difference. This covers the full two-part when $q$ is odd. For $q=2$ there is no fourth scalar: the fixed source computation `python -B -S tools/fourth-boundary.py 2 --term 1 1.0:4,1.1:2 --term -1 1.0:2,1.1:4` returns free coordinate zero and full multiplier $144=2^4\cdot3^2$.

## Reproduction

The [local calculator](tools/rank-six-fourth-local-tests.py) only uses the orbits in the supplied input together with the base and up to two absent scalar labels. Permutations of unused labels preserve every value on an input, with at most a sign when reversing a pair. Two representatives therefore suffice. Unoccupied quadratic orbit labels are handled by one additional zero coefficient in the plane gcd.

~~~sh
python -B -S tools/rank-six-fourth-local-tests.py 125 --term 1 1.0:4,1.1:2
python -B -S test/rank-six-fourth-local-tests.py 2 3
~~~

The first command evaluates the four tests as $125,15625,1,244140625$. The last order is $125^4$. The [independent source-lattice comparison](test/rank-six-fourth-local-tests.py) checks all 324, 1,888 and 7,900 classes at $q=2,3,4$ and each class after its free component is removed, together with 100 signed combinations per field. Append `4` to the second command to include the last field.
