# The two lower recovery tests in characteristic $p$

Let $q=p^f$, $m=q+1$ and $S=\sum_\lambda n_\lambda Z_\lambda$ on $U_7(q)$. Write $w_\tau=\sum_\lambda n_\lambda B_{\lambda\tau}$ for its signed submodule marks, where the class labels are the inverse matching types. The [first two layer theorem](rank-seven-fourth-layers.md) constructs one order-$q$ summand and $k_3-2$ independent reductions of functions defined modulo $q^2$. The following formulas give the orders of $S$ in the corresponding families. They use a fixed reference scalar $b$. Replacing every residue of a given function by its negative leaves the resulting order unchanged.

## Order in the short coordinate

For $j=3,4,5,6$ set
$$
 E_j(S)=\sum_{\lambda\, :\, J_{7-j}(b)\text{ occurs as a block}}
   n_\lambda\frac{c_\lambda}{c_{\lambda\setminus J_{7-j}(b)}}.
$$
Here $c_\lambda$ is the positive centralizer order. A repeated block contributes once: the restricted-mean variable ranges over one conjugacy class of the residual type. The order is $q/\gcd(q,E_4-E_3-E_6+E_5)$. This is the [restricted mean on the short summand](rank-seven-fourth-layers.md#the-split-factor-of-order-q).

## Order in the square-level families

Take the least common multiple of the following orders.

1. Use $q^2/\gcd(q^2,(w_i-w_b)_i)$ for the scalar line removals. Indeed the common third-boundary coordinate on every normalized rank-six indicator equals $-1$ modulo $q^2$, so summing over quotients by a line of the specified label retains only the signed count of lines. [Common rank-six coordinate](rank-six-third-classification.md#closed-recovery-test)
2. For each scalar $a$, replace $n_\lambda$ by $(-q)^{k_a(\lambda)}n_\lambda$, where $k_a$ is the number of blocks at $a$. Evaluate the defining-characteristic part of the [rank-seven third-boundary recovery formula](rank-six-third-classification.md#what-changes-in-rank-seven) on that new combination. Multiplying a class function by $c_a$ gives these coefficients on normalized indicators, and the rank-ten boundary is sent to target eleven. The complete preceding formula includes the plane functionals used for the square-level lower bound.
3. For a weight-three type $\nu$ let $c_\nu$ now denote its centralizer in $U_3(q)$. Set $H=|U_3(q)|$. Form rows indexed by $\nu$ whose first entries are $H B_{\nu\sigma}/c_\nu$ over types $|\sigma|<3$, appending $w_\nu$ as the last entry. In the **integer row span**, take the nonnegative generator $h$ of the last coordinates of vectors zero in all earlier entries. A missing final pivot gives $h=0$. The order in this family is $q^2/\gcd(q^2,h)$. In fact the required zero-coordinate constraints are exactly the equations of the [integral pure cubic lattice](rank-six-fourth-split-primes.md#pure-submodule-removal). Composing removal with the rank-four first boundary assigns the value of that array to each triple mark, up to the common top sign. Thus the final-coordinate ideal measures the values of all such functionals at once.

## Reducing the pure cubic calculation

If the square order is already $q^2$, no remaining order can increase it. If all triple entries are zero modulo $q^2$, the third calculation has order one. The difference of the unit arrays on any two simple cubic orbits is pure, since their centralizers agree and the only proper subtype of either orbit is empty. It can certify the largest order compatible with the gcd of all the triple entries.

For the remaining cases, cubic and quadratic labels absent from the input admit exact simplifications. All absent simple cubics have the same constraint row, with last entry zero. For an unused quadratic $H_i$ the only weight-three types containing it are $H_i\oplus a$ for scalar $a$. Their centralizers are independent of $i$, and the only proper marks are the empty type, the scalar $a$ and $H_i$. Their last entry is zero. Merge all unused quadratic labels into one by adding the multiplicities in each $H_i\oplus a$ for fixed $a$. A family satisfying all original equations satisfies the one merged quadratic equation. Any solution after merging is a solution before merging by placing its multiplicities at one unused quadratic label and zero at the others. Hence the last-coordinate ideal is preserved integrally.

It is also possible to reduce the number of unused scalar labels. Partition them into batches of size at most $p-1$ and permute each batch independently. This group has order prime to $p$, so over $\mathbb Z_{(p)}$ averaging preserves the full set of pairings with the invariant vector $w$. For an ambient orbit $O$ let $v_O$ be the common entry of the averaged array; use $|O|v_O$ as the coefficient variable, an invertible local change. For each lower orbit $S'$ sum its constraints. The entry of the compressed matrix is then $H\sum_{\sigma\in S'} B_{\nu\sigma}/c_\nu$ for a single representative $\nu$ of $O$. Division by $|S'|$ is permitted at $p$, so these equations suffice. The appended entry is $w_\nu$. At most three distinct scalar labels per batch occur in a profile. Integer row elimination on this smaller matrix therefore gives the same gcd with $q^2$ as the full matrix. In characteristic two the scalar batches are singletons.

The [standard-library implementation](tools/rank-seven-fourth-local-tests.py) evaluates all three square-level families on signed input. For the simple septic orbit the two lower orders are $1,1$, while on $J_7(a)$ at $q=101$ they are $1,10201$.

~~~sh
python -B -S tools/rank-seven-fourth-local-tests.py 2 --term 1 7.0:1
python -B -S tools/rank-seven-fourth-local-tests.py 101 --term 1 1.0:7
python -B -S test/rank-seven-fourth-low-recovery.py 2 3 4 5 7 8
~~~
