# Character recovery from $U_4(q)$ to $U_6(q)$

Let $G_j=U_j(q)$ be the full isometry group of a Hermitian space of dimension $j$ over $\mathbb F_{q^2}$. Write $L_{4,n}$ for the integer span on $G_4$ of the Weil columns $c_h(g)=(-q)^{\dim\ker(g\otimes h-1)}$, with $h$ in the single target $G_n$. The stable lattice is $S_4=L_{4,8}$. Put $A=\mu_{q+1}$ and $D=q^2(q^2-1)$.

**Theorem.** For every prime power $q$,

$$
S_4/L_{4,6}\ \simeq\
 (\mathbb Z/D\mathbb Z)x\ \oplus\
 \left((\mathbb Z/D\mathbb Z)^A/\langle(1,\ldots,1)\rangle\right)
 \ \simeq\ (\mathbb Z/D\mathbb Z)^{q+1}.
$$

Every weight-two column represents $x$. For each norm-one scalar $a$ the column of a single Jordan block $J_3(a)$ represents the $a$-th coordinate vector $z_a$ in the second summand. In particular $\sum_a z_a=0$ and $x$ together with any $q$ of the $z_a$ is a basis over $\mathbb Z/D\mathbb Z$.

| Target for the same source $U_4(q)$ | Quotient relative to $S_4$ |
|---|---|
| $U_8(q)$ or higher | Trivial |
| $U_7(q)$ | One cyclic group of order $D$ |
| $U_6(q)$ | $q+1$ cyclic groups of order $D$ |

Thus the last two quotients have the same exponent. At rank six there are $q$ more independent congruences. Since the rank-six quotient is finite, the Weil columns span the full space of rational-valued class functions over $\mathbb Q$; the stable lattice contains all centralizer-normalized class indicators. Consequently the lift on complex class functions has zero kernel. For the neighboring source $U_3(q)$, the rank-four lift instead has a one-dimensional kernel. [Stable range](boundary-all-q.md#stable-lattice) · [First boundary in rank four](rank-four-all-q.md) · [Rank-three second boundary](rank-three-second.md)

## Why the presentation is exact

For $q>2$, a degree-four orbit identifies the weight-two generators. A degree-three orbit with a remaining scalar gives $\sum_a z_a=0$. A degree-two orbit and complementary counts in a three-dimensional quotient reduce all top-weight injections. Two transfers of the same rank-two identity give $D x=0$ and $D z_a=0$. This constructs the map from the displayed presentation onto the actual quotient. [Upper bound and Hall coefficient table](rank-four-second-presentation.md)

For the opposite direction multiply a stable class function by a scalar column and apply the known rank-seven quotient. This detects $x$ modulo $D$ and the separate scalar differences modulo $q^2$. To recover those differences also modulo $q^2-1$, subtract two integer group averages and divide by $q+1$ **before** reducing. A Hermitian plane with a third scalar label makes the divisibility valid even at primes shared by $q+1$ and $q^2-1$. The resulting coordinates take $x$ and any $q$ scalar generators to a basis. This proves independence for every $q$. At $q=2$ there is no degree-two orbit. Computing the integer lattice from its 324 weight-six targets gives index $12^3$ inside the stable lattice. The independent surjection onto $(\mathbb Z/12\mathbb Z)^3$ has this same order, proving equality also at $q=2$. [Independent detectors](rank-four-second-detectors.md) · [Exact integer verification](test/rank-four-second.py)

## Recovery test and least multiplier

For each actual source class $C$ choose $g_C\in C$. Define

$$
d_a(C)=\dim_{\mathbb F_{q^2}}\ker(g_C-a),\qquad
t_a(C)=\frac{1-(-q)^{d_a(C)}}{q+1},\qquad
k(C)=1-\sum_{a\in A}t_a(C).
$$

Given integers $n_C$, put $K=\sum_C n_C k(C)$ and $T_a=\sum_C n_C t_a(C)$. The combination $\sum_C n_C\chi(g_C)$ is an integer combination of the values of $\Theta_{4,6}\chi$, with one choice of coefficients for **all ordinary characters** $\chi$, precisely when

$$
 K\equiv 0\pmod D,\qquad T_a\equiv T_b\pmod D\quad\text{for all }a,b\in A .
$$

Fix any reference label $b$. The least positive multiplier that gives uniform integral recovery is

$$
\frac{D}{\gcd\bigl(D,K,(T_a-T_b)_{a\ne b}\bigr)} .
$$

Indeed the function to test for $C$ is $Z=|C_{G_4}(g_C)|\mathbf1_{C^{-1}}$. Averaging $Z\overline\chi$ gives $\chi(g_C)$. The irreducible characters span all complex class functions, so one choice of integer coefficients works for all characters precisely when $\sum_C n_C Z$ lies in the target lattice. In the coordinates of the theorem,

$$
[Z]=-k(C)x-\sum_a t_a(C)z_a .
$$

For $q>2$ this also follows directly from the top injection formula, since the rank is even. For every $q$ the mean and scalar detectors give the same formula, with inverse labels accounting for the eigenvalues of the actual $g_C$. The two congruences and the least-multiplier formula follow by taking the order in the displayed presentation. [Evaluation on inverse-class indicators](rank-four-second-detectors.md#values-on-individual-conjugacy-classes)

### How much does a single value cost?

If a scalar label is missing, its coefficient $t_a$ is zero. Any divisor common to $D$, $k(C)$ and all differences $t_a-t_b$ would then divide every $t_a$, hence also $k(C)+\sum_a t_a=1$. The exact multiplier is therefore $D$. For $q\ge4$ there are at least five scalar labels and the source dimension is four, so **every single class has exact multiplier $D$**.

For $q=3$, a class containing all four labels has four one-dimensional eigenspaces. Its multiplier is $72/3=24$. For $q=2$, if all three labels occur, the dimensions are $(1,1,1)$ or a permutation of $(2,1,1)$. Substitution gives $12/2=6$ in both cases. All other individual classes in these two fields require the full multiplier. The criterion still distinguishes combinations: for distinct labels $a,b$, $J_3(a)\oplus b$ and $a\oplus J_3(b)$ have identical scalar eigenspace dimensions, so their character-value difference is recovered with multiplier one.

## Reproduce the finite checks

The exceptional multiplier occurs on six of the 60 classes over $q=2$ and one of the 188 over $q=3$. In the former case, choose the repeated scalar in three ways and its Jordan partition in two ways. In the latter case all four scalars are distinct.

Run `python -B -S test/rank-four-second.py` from the repository root. Only the Python standard library is required. To restrict the check to the field needed in the proof and print all its class images, use `python -B -S test/rank-four-second.py 2 --classes`.

| $q$ | Source classes | Target types at ranks six and eight | Index | Nontrivial Smith factors |
|---|---:|---:|---:|---|
| 2 | 60 | 324 and 1,560 | 1,728 | $12,12,12$ |
| 3 | 188 | 1,888 and 17,784 | 26,873,856 | $72,72,72,72$ |
| 4 | 470 | 7,900 and 128,290 | 796,262,400,000 | $240,240,240,240,240$ |

The program constructs bases of the two integral column lattices, uses symmetries of equal-degree labels to check the full target spans, and computes the relative index. It verifies that the proposed generators span modulo the boundary and have orders dividing $D$. The index $D^{q+1}$ then identifies all the invariant factors. For each source class it also tests the predicted normalized indicator against the actual boundary lattice. The case $q=2$ supplies a finite part of the proof. The cases $q=3,4$ check both the general presentation and the class formula independently. [Integer verifier](test/rank-four-second.py)

## Apply the criterion

The calculator takes one term per source class, with an integer coefficient and the dimensions of its scalar eigenspaces. Use the same labels across terms. Write `none` for a class with no scalar eigenvalues. For example, these commands give least multipliers 24, 240 and 1, respectively.

```sh
python -B -S tools/second-boundary-recovery.py 4 3 --term 1 a=1,b=1,c=1,d=1
python -B -S tools/second-boundary-recovery.py 4 4 --term 1 none
python -B -S tools/second-boundary-recovery.py 4 3 --term 1 a=1,b=1 --term -1 a=1,b=1
```

The last line applies to the difference between the two distinct classes in the example above. The program takes eigenspace dimensions as input and assumes each profile comes from an actual class. The integer verifier compares the calculator with the Weil-column lattice for all 718 source classes above and three combinations per field. It tests the reported multiplier for membership and divides it by each of its prime factors to check minimality. [Recovery calculator](tools/second-boundary-recovery.py)
