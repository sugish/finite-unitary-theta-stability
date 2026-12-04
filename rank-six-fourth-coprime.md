# The full torsion prime to the defining characteristic at rank six

Write \(q=p^f\), \(m=q+1\), \(M=q^2-1\), \(B=q^4-1\), and let \(k_3=q^3+2q^2+3q+2\) be the number of conjugacy types of \(U_3(q)\). Let \(T\) be the torsion subgroup of \(L_{6,12}/L_{6,8}\). For every prime power,
\[
 T_{p'}\ \simeq\
 (\mathbb Z/M)^{\,k_3-q-2}\ \oplus\ \mathbb Z/(mB)\
 \oplus\ (\mathbb Z/(MB))^{\,q}.
\]
The three orders are in divisibility order. The formula includes the full 2-primary group when \(q\) is odd. In particular \(q=3\) gives 51 copies of order 8, one of order 320 and three of order 640. The quotient also has the previously identified [free summand](fourth-boundary-rational.md).

## Separating the orbit labels

Work over \(\mathbb Z[1/q]\) and put \(X=-q\). In the free graded module on the symbols \(v_\lambda\) for all unitary class types, use the product of normalized Hall extension counts
\[
 v_\rho v_\tau=\sum_\lambda
       g^\lambda_{\rho,\tau}\frac{e_\rho e_\tau}{e_\lambda}v_\lambda ,
 \qquad e_\lambda=(-1)^{|\lambda|}|C(g_\lambda)|.
\]
At positive local field size the coefficient is the probability of the middle type in a uniform extension with fixed ends. Its denominator is a power of the field size. For each orbit \(O\) of degree \(d\), set \(h_{O,i}=v_{J_i(O)}\) for a single length-\(i\) block, \(h_{O,0}=1\). The \(h_{O,i}\) are independent polynomial generators after inverting \(q\). Indeed the term on the direct sum in a product of cyclic blocks has coefficient a power of the local parameter: a split extension has probability \(1/|\operatorname{Ext}^1|\). Equality of the middle partition with the direct-sum partition implies splitting, since equality in all the dimensions of the kernels of the powers of the nilpotent endomorphism lets each cyclic generator of the quotient lift with its own length. Every other middle partition strictly dominates the direct-sum partition. This gives an invertible triangular basis change in each degree, also at the signed parameters. Disjoint orbits multiply by juxtaposition. [Extension counts and specialization](rank-five-second-detectors.md#averaging-over-extensions-by-a-simple-module)

Define \(T v_\lambda=\sum_\tau B_{\lambda\tau}v_\tau\), including the empty submodule. This is an algebra homomorphism. For a fixed submodule of the lower end of an extension and a fixed submodule of the quotient, average over all possible lifts. For each graph of a linear map into the quotient by the lower submodule, the inverse of the number of graphs is the probability of stability. The remaining extension between the two prescribed submodules is uniform. Summing gives the multiplication rule on the right side of \(T(v_\rho v_\tau)=(Tv_\rho)(Tv_\tau)\). This is also the Hall coproduct followed by specialization of one alphabet at a single variable of value one. In particular \(T h_O(z)=h_O(z)/(1-z)\), with \(h_O(z)=\sum_i h_{O,i}z^i\). [Flag identity (1)](rank-six-fourth-order-three.md#the-exceptional-coefficients-on-the-top-indicators)

Introduce the series \(H(t)=\sum_\lambda v_\lambda t^{|\lambda|}/e_\lambda\) over the rationals. Identify a source function \(F\) in rank \(r\) with \(\sum_{|\nu|=r}F(\nu)v_\nu/e_\nu\), in inverse matching labels. Its injection generator \(I_\lambda\) is the degree-\(r\) part of \(H v_\lambda\), and an actual target column of type \(\eta\) is the degree-\(r\) part of \(H T v_\eta\). These statements follow from the product above and the triangular expansion of the column. Throughout, multiplying by \(H\) and taking one homogeneous part uses the coefficient with the unique missing weight.

Put \(G(t)=\prod_O h_O(t^{|O|})\). Then \(H(Xt)=G(t)H(t)\). In the coefficient of type \(\lambda\) the assertion reduces, on each orbit, to summing over every cyclic submodule the number of its generators, including the zero element. This counts all elements of the module; the identity specializes polynomially. Moreover
\[
 {TG(t)\over G(t)}=\prod_O(1-t^{|O|})^{-1}={1+t\over1-qt}.
\]
The logarithmic derivative counts the \(q^j-(-1)^j\) fixed points of the \(j\)-th power of the unitary orbit map.

Choose two distinct scalar labels \(b,c\). Keep the two alphabet series \(D(t)=h_b(t)\) and \(G(t)\). For each other orbit \(O\ne b,c\) of degree \(d\), take as new variables the positive coefficients of
\[
 U_O(z)=h_O(z)/h_{\psi_d D}(z).
\]
Here \(h_{\psi_d D}\) takes the complete symmetric functions in \(D\) after raising each variable to its \(d\)-th power. They have integer coefficients in the complete symmetric functions by the fundamental theorem of symmetric functions. Adding a variable of value one commutes with this operation, so every coefficient of \(U_O\) is fixed by \(T\). Its \(j\)-th coefficient has total degree \(dj\). These and the two retained alphabets freely generate the same ring: recover \(h_O\) by multiplication, and recover \(h_c(t)\) by dividing \(G(t)\) by all the other factors in its definition. All the series inverted have constant term one.

Thus the two lattice spans split as direct sums indexed by monomials in the \(U_O\). A monomial of weight \(k\) leaves a two-alphabet calculation with source \(s=6-k\) and target \(s+2=8-k\). Its stable span is generated by the degree-\(s\) parts of \(H f\) for all two-alphabet monomials \(f\) of weights at most \(s\); the target span uses \(H T f\) at weight \(s+2\). Terms with \(k>6\) have zero image. For \(s=0,1,2\) the two spans coincide: the target is stable in these ranks, and projection onto the constant monomial in the independent \(U_O\) variables preserves equality. Rank zero is immediate. The stable-range statement includes rank one at target three. [Stable lattice](boundary-all-q.md#stable-lattice)

## Fixed polynomial matrices

To write integral matrices in a common rational ambient basis, use variables \(a_j=[t^j]H(t)\) and the positive coefficients of \(D(t)\). These are rational polynomial coordinates since
\[
 G_j=(X^j-1)a_j-\sum_{i=1}^{j-1}G_i a_{j-i}.
\]
The symbol \(D_i\) has translation \(\sum_{j=0}^i D_j\). Translation of \(G_i\) gives \(G_i+\sum_{j<i}(q+1)q^{i-j-1}G_j\). Expand each monomial for the appropriate span using these rules, then multiply its term of degree \(j\) by \(a_{s-j}\). Both row lattices are in the common degree-\(s\) two-alphabet basis. The matrices have 10, 20, 36 and 65 columns for \(s=3,4,5,6\), independently of \(q\). [Matrix construction](tools/fourth-boundary-core.py)

For primes \(\ell\mid M\), the following table gives the symbolic Smith reductions in that basis. Each entry is the number of columns left after removing all unit pivots at that stage. Strip the indicated common polynomial factor from every remaining entry before the next elimination. The last column(s) left after all divisions have zero relations.

| \(s\) | Initial nonunit columns | After dividing by \(M\) | Further divisions and remaining columns |
|---:|---:|---:|---|
| 3 | 1 | 0 | |
| 4 | 2 | 0 | |
| 5 | 5 | 1 | \(B\) leaves 0 |
| 6 | 10 | 3 | \(m(q^2+1)\) leaves 2, then \(q-1\) leaves 1 |

The [polynomial certificate](test/fourth-boundary-core-identity.py) verifies the table over the integers in a polynomial variable before specializing. First it constructs a basis of the stable row span using integer polynomial row subtractions, row swaps, and removal of common powers of \(q\) from rows. Each target row is divided exactly into this basis. In the relative matrix one can remove unit pivots \(\pm q^a\) by row and column operations. For each sign \(\epsilon=\pm1\) the verifier then works in the localization inverting polynomials with value \(\pm1\) at \(\epsilon\). An integer Bézout combination of projected rows whose pivot has value one at \(\epsilon\) supplies a unit. Adjoining such a row preserves the span. Projecting the other rows along it sends an entry to the corresponding two-by-two minor, up to a unit. Each division by a previous pivot is exact. These operations split off one unit and preserve the remaining quotient. The divisions by \(M\) and the subsequent nonunits accumulate multiplicatively in the Smith factors. Each \(\ell\mid M\) has \(q\equiv\epsilon\bmod\ell\) for at least one sign. Either computation applies at \(\ell=2\) for odd \(q\), with the full valuations in all factors.

Writing \(e_k\) for the number of weight-\(k\) invariant monomials, one has \(e_0=1\), \(e_1=m-2\), \(e_2=m^2-2m-1\), and \(k_3=10+5e_1+2e_2+e_3\). These follow by counting the full weight-one, two and three types in the new polynomial variables: the two retained alphabets have 1, 2, 5 and 10 monomials in weights zero through three. In the full quotient there are \(7+4e_1+2e_2+e_3=k_3-q-2\) copies of the local part of \(M\), one of \(mB\), and \(1+e_1=q\) of \(MB\). Finally, at primes away from \(qM\) the previously proved group is \(m\) copies of the odd part of \(q^2+1\). These are exactly the components contributed by \(mB\) and the \(q\) copies of \(MB\). This proves the stated prime-to-\(p\) group. [Primes of order three](rank-six-fourth-order-three.md) · [Primes of orders four through six](rank-six-fourth-large-primes.md)

Run the universal certificate from the repository root with Python's standard library:

~~~sh
python -B -S test/fourth-boundary-core-identity.py
python -B -S tools/fourth-boundary-core.py 19
~~~

The second command computes the rank-six two-alphabet quotient at \(q=19\). It gives seven copies of order 360, one of order 2,606,400, one of order 46,915,200 and one free generator.

## Least multiplier of a combination

First test the [free coordinate](fourth-boundary.md#the-missing-character). When it is zero, expand each normalized rank-six indicator as its \(v_\lambda\), using the same integer coefficients as in the given combination. To express a local \(v_\lambda\) in cyclic generators \(h_j\), take the symmetric function whose coefficient at the monomial symmetric function \(m_\alpha\) counts flags in \(\lambda\) with successive dimensions \(\alpha\). Iterating the submodule coproduct gives precisely these coefficients; a cyclic block of length \(j\) gives \(h_j\) since every flag with the prescribed dimensions is unique. The change from monomial to complete symmetric functions is integral. Substitute the two retained and the invariant alphabets as above. For each invariant monomial of weight \(k\le3\), take the order of its coefficient in the fixed core at \(s=6-k\), omitting its \(p\)-part. The **least common multiple of these orders** is the prime-to-\(p\) part of the least recovery multiplier by the direct-sum decomposition. The higher invariant weights contribute one.

The [calculator](tools/rank-six-fourth-coprime.py) computes the four fixed Smith coordinate maps and reuses them for all input terms. In expanding the eliminated scalar, an invariant monomial of weight at most three involves at most \(\lfloor3/d\rfloor\) previously unused labels of degree \(d\). The other choices give equal coefficient tests by relabelling. For instance, the single simple degree-six class at \(q=125\) needs prime-to-\(p\) multiplier 30,761,718,624. A difference on two length-two cubic Jordan blocks at distinct orbits needs 10,200 at \(q=101\). [Comparison with the full source lattice](test/rank-six-fourth-coprime.py)

~~~sh
python -B -S tools/rank-six-fourth-coprime.py 125 --term 1 6.0:1
python -B -S tools/rank-six-fourth-coprime.py 101 --term 1 3.0:2 --term -1 3.1:2
python -B -S test/rank-six-fourth-coprime.py 2 3 --limit 1888
~~~
