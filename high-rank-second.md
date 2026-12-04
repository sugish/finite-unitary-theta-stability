# Character recovery two ranks before stability in ranks five and above

For the finite unitary theta lift $U_5(q)\to U_8(q)$, which character values can one recover with integer coefficients independent of the source character? For example, at $q=3$ a class with no scalar eigenvalue requires multiplier 8, a class with just one scalar label requires 72, and the difference of two distinct classes with the same scalar eigenspace dimensions requires only 1.

[Paper with proofs (PDF)](paper/high-rank-second.pdf) · [LaTeX source](paper/high-rank-second.tex)

## The quotient

Let $G_r=U_r(q)$ be the full isometry group over $\mathbb F_{q^2}$ for any prime power $q$. Let $L_{r,n}$ be the integer span on $G_r$ of the columns $c_h(g)=(-q)^{\dim\ker(g\otimes h-1)}$ with $h$ in the **single** target $G_n$. Write $S_r=L_{r,2r}$ for the stable lattice, $A=\mu_{q+1}$ and $M=q^2-1$.

| Source and target | Common factor | Each of the $q$ scalar factors |
|---|---:|---:|
| $U_5(q)\to U_8(q)$ | $M$ | $q^2 M$ |
| $U_r(q)\to U_{2r-2}(q)$, every $r\ge6$ | $M$ | $qM$ |

**Theorem.** If $E$ denotes the last entry of the corresponding row, then

$$
S_r/L_{r,2r-2}\simeq(\mathbb Z/M\mathbb Z)x
  \ \oplus\ \big((\mathbb Z/E\mathbb Z)^A/\langle(1,\ldots,1)\rangle\big)
  \simeq \mathbb Z/M\mathbb Z\oplus(\mathbb Z/E\mathbb Z)^q .
$$

Any column of weight $r-2$ represents $x$. A single Jordan block $J_{r-1}(a)$ represents the scalar generator $z_a$, with $\sum_a z_a=0$. Omitting any one scalar leaves $q$ independent generators of order $E$. The normalized indicators of individual classes belong to $S_r$, so all character values can be recovered rationally.

The change at rank six comes from two different uses of a scalar label. For the upper bound a simple scalar block and an orbit of degree $r-3$ now fit in a transfer with no overlap at the long orbit. This reduces the power needed to clear denominators from $q^2$ to $q$. For the lower bound, at rank five a marked simple submodule takes the problem to the known first boundary for $U_4(q)$, detecting the full $q^2M$. At ranks six and above this argument recovers $M$. A difference of two restricted group averages detects the remaining factor $q$, including when $q$ is a proper prime power. These bounds agree on the same generators. [Upper presentation](rank-five-second-presentation.md) · [Transfer to the first boundary](rank-five-second-detectors.md) · [Defining-characteristic detector](high-rank-second-characteristic.md)

## Which values are recoverable?

For a conjugacy class $C$ choose $g_C\in C$. For every $a\in A$ define

$$
d_a(C)=\dim_{\mathbb F_{q^2}}\ker(g_C-a),\qquad
t_a(C)=\frac{1-(-q)^{d_a(C)}}{q+1},\qquad k(C)=1-\sum_a t_a(C).
$$

Given integer coefficients $n_C$, put $K=\sum_C n_C k(C)$ and $T_a=\sum_C n_C t_a(C)$. Then $\sum_C n_C\chi(g_C)$ is an integer combination of values of the lift, uniformly for all ordinary characters $\chi$, exactly when

$$
K\equiv0\pmod M,\qquad T_a\equiv T_b\pmod E\quad (a,b\in A).
$$

Indeed $Z_C=|C_{G_r}(g_C)|\mathbf1_{C^{-1}}$ paired against $\overline\chi$ by group average gives $\chi(g_C)$. The class of $Z_C$ in the quotient is $(-1)^{r+1}(k(C)x+\sum_a t_a(C)z_a)$ by the top Hall injection formula. All irreducible characters together detect equality of class functions. For any fixed $b$, the least positive multiplier is therefore

$$
\operatorname{lcm}\left(\frac{M}{\gcd(M,K)},
              \frac{E}{\gcd(E,(T_a-T_b)_{a\ne b})}\right).
$$

In particular, differences on distinct classes with identical scalar eigenspace dimensions are integrally recoverable. Examples in every rank here are $J_{r-1}(a)\oplus b$ and $a\oplus J_{r-1}(b)$ for $a\ne b$.

### A single conjugacy class

Write $E=q^hM$, so $h=2$ at rank five and $h=1$ thereafter. Every class requires the full prime-to-$q$ factor $M$. To see this, suppose a prime $\ell\mid M$ divides $k(C)$ and all scalar differences. If $\ell\mid q+1$ then $k(C)\equiv1-(q+1)t_b(C)\equiv1$. Otherwise $q\equiv1\bmod\ell$ and $t_a(C)$ is congruent to zero or one according to the parity of $d_a(C)$. If the common value is zero then $k(C)\equiv1$, and if it is one then $k(C)\equiv-q$. Both are nonzero modulo $\ell$.

If all the $d_a(C)$ are equal, the exact multiplier is $M$. Otherwise it is

$$
M q^{\max(0,h-\min_a d_a(C))}.
$$

In fact for $d>e$ the scalar difference is $(-q)^e(1-(-q)^{d-e})/(q+1)$, whose last factor is a unit at the prime dividing $q$. Thus in every rank $r\ge6$ a class requires $qM$ precisely when **some but not all** norm-one scalars occur as eigenvalues. Every other class requires $M$. In rank five, at $q=3$ the profile $(2,1,1,1)$ gives the intermediate multiplier $24$.

## Reproduce the results

All commands run from the repository root with the Python standard library.

~~~sh
python -B -S test/rank-five-second.py --rank-six --rank-seven
python -B -S test/rank-five-characteristic.py
python -B -S tools/second-boundary-recovery.py 5 3 --term 1 none
python -B -S tools/second-boundary-recovery.py 5 3 --term 1 a=2,b=1,c=1,d=1
python -B -S tools/second-boundary-recovery.py 6 3 --term 1 a=1
~~~

The last three commands return 8, 24 and 24. Use a separate term for each class with a common set of scalar labels across terms. The input describes eigenspaces of actual classes.

| $(r,q)$ | Source classes | Target rank $2r-2$ | Nontrivial invariant factors |
|---|---:|---:|---|
| $(5,2)$ | 141 | 8 | $3,12,12$ |
| $(5,3)$ | 600 | 8 | $8,72,72,72$ |
| $(6,2)$ | 324 | 10 | $3,6,6$ |
| $(7,2)$ | 717 | 12 | $3,6,6$ |

The first verifier works with actual Weil columns. It checks the spans using representatives under equal-degree relabeling, computes the relative index and the orders of the proposed generators, and tests the normalized indicator of each class against the boundary lattice. The second verifier evaluates the new rational functional directly using positive centralizer orders. Its six cases include $(5,4)$, testing reduction modulo 4 in characteristic two. It covers 347,951 boundary types by 32,677 representatives and checks 5,605 class indicators. These finite calculations are independent checks on the uniform arguments. [Integer lattice computation](test/rank-five-second.py) · [Rational functional computation](test/rank-five-characteristic.py) · [Multiplier calculator](tools/second-boundary-recovery.py)
