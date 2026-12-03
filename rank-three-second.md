# Which character values survive the lift from $U_3(q)$ to $U_4(q)$?

Let $q$ be a prime power. Write $G_j=U_j(q)$ for the full isometry group of a Hermitian space over $\mathbb F_{q^2}$, $A=\{a\in\mathbb F_{q^2}^{\times}:a^{q+1}=1\}$ and $D=q(q^2-1)$. Write $L_{3,n}$ for the integer span on $G_3$ of the Weil columns with one fixed target rank $n$. The signless columns $c_h(g)=(-q)^{\dim\ker(g\otimes h-1)}$ give the same lattice. Its stable value is $S_3=L_{3,6}$.

**Theorem.** For every $q$,

$$
S_3/L_{3,4}\ \simeq\ \mathbb Z x\ \oplus\
\left((\mathbb Z/D\mathbb Z)^A/\langle(1,\ldots,1)\rangle\right)
\ \simeq\ \mathbb Z\oplus(\mathbb Z/D\mathbb Z)^q .
$$

Every simple scalar column represents $x$. The column for one Jordan block $J_2(a)$ represents the coordinate vector $y_a$ at $a$. Thus $\sum_a y_a=0$. The symmetric presentation records exactly which classes form the $q$ finite factors. By comparison, $S_3/L_{3,5}$ is cyclic of order $D$ and $L_{3,6}=S_3$. All three assertions compare the indicated target with the same stable lattice. [First boundary and stable range](rank-three-all-q.md)

For $q>2$, the [upper-bound proof](rank-three-second-presentation.md) reduces the stable Hall generators to $x,y_a$ and proves $\sum_a y_a=0$ and $D y_a=0$. For $q=2$, where there is no degree-two orbit, a [seven-type calculation on paper](rank-three-second-q2.md) gives the same relations. The [independent lower-bound proof](rank-three-second-detectors.md) constructs a free coordinate and $q$ residue coordinates. Fixing $b\in A$, they send $x$ to $(-1,0)$ and $y_s$, $s\ne b$, to $(0,-e_s)$. The two maps in succession act by minus the identity in these bases. This proves the theorem. The [follow-up paper](paper/rank-three-second.pdf) also gives a lower bound by evaluating integral relations on scalar matrices, and the [integer verifier](test/rank-three-second.py) checks the result directly from the two lattices.

## A test using only scalar eigenspaces

For a conjugacy class $C$ of $G_3$, choose $g_C\in C$. For each $a\in A$ set

$$
d_a(C)=\dim_{\mathbb F_{q^2}}\ker(g_C-a),\qquad
t_a(C)=\frac{1-(-q)^{d_a(C)}}{q+1},\qquad k(C)=1-\sum_{a\in A}t_a(C).
$$

For dimensions $0,1,2,3$ the respective $t_a$ are $0,1,1-q,q^2-q+1$. Let $m_C$ be any integers. Then $\sum_C m_C\chi(g_C)$ is recoverable as an integer combination of the values of $\Theta_{3,4}\chi$, with one choice of coefficients valid for **every** ordinary complex character $\chi$, exactly when

1. $\sum_C m_C k(C)=0$ in $\mathbb Z$, and
2. the $q+1$ integers $\sum_C m_C t_a(C)$ are all congruent to one another modulo $D$.

One may fix any label $b$ and compare each other entry with the entry at $b$. For $q=3$ this gives three congruences modulo 24; for $q=4$ it gives four modulo 60.

**Proof.** Denote the normalized indicator of a source class $E$ by $z_E=|C_{G_3}(g_E)|\mathbf 1_E$. All $z_E$ belong to the stable lattice. The class function to test is $z_{C^{-1}}$: the group average of $z_{C^{-1}}\overline\chi$ is $\chi(g_C)$. The irreducible characters span all complex class functions, so simultaneous recovery for every character is equivalent to membership of $\sum_C m_Cz_{C^{-1}}$ in $L_{3,4}$.

Evaluate the three coordinates of the [lower-bound proof, equations (1)–(3)](rank-three-second-detectors.md#the-free-coordinate-and-the-two-finite-moduli) on $f=z_{C^{-1}}$. The mean of $c_a f$ is $c_a(g_C^{-1})=(-q)^{d_a(C)}$. Thus the free coordinate is $-k(C)$. In the coordinate modulo $q$, the extra evaluations at the regular blocks make zero contribution: their centralizer orders are $q^2(q+1)$. In the coordinate modulo $q^2-1$, each plane evaluation also disappears after division by $q+1$. The centralizer of $a^{-1}\oplus 1_{G_2}$ for $a\ne1$ has order $(q+1)|G_2|=q(q+1)^2(q^2-1)$. For $a=1$ it has order $|G_3|=q^3(q+1)(q^2-1)(q^3+1)$. Both orders are divisible by $(q+1)(q^2-1)$. The surviving differences are $-(t_a-t_b)$ in both residues: modulo $q$ use $q+1\equiv1$, and modulo $q^2-1$ divide the difference of means by $q+1$ first. Chinese remaindering therefore gives

$$
[z_{C^{-1}}]=k(C)x+\sum_{a\in A}t_a(C)y_a .
$$

The presentation in the theorem gives the two conditions.

## Three examples

* **A value lost over the rationals.** If $g_C$ has a single irreducible orbit of degree three, every $d_a(C)$ is zero and $k(C)=1$. No positive multiple of $\chi(g_C)$ is uniformly recoverable.
* **A value with exact denominator.** For $g_C=J_3(a)$ one has $k(C)=0$ and $t_a(C)=1$, with all other entries zero. The smallest positive multiplier that works for every character is $D$. For example it is 24 over $q=3$.
* **A difference recovered integrally.** For distinct $a,b\in A$, the classes of $J_2(a)\oplus b$ and $a\oplus J_2(b)$ have the same scalar eigenspace dimensions at every label. Their character-value difference is recoverable with multiplier one. In contrast, the difference between $J_3(a)$ and $J_3(b)$ requires multiplier $D$: a third scalar label has coefficient zero, so the torsion vector has order $D$ even when $D$ is even.

More generally, put $K=\sum_C m_C k(C)$ and $T_a=\sum_C m_Ct_a(C)$. If $K\ne0$, no positive multiplier suffices. If $K=0$, the least such multiplier is $D/\gcd(D,(T_a-T_b)_{a\ne b})$, including multiplier one when every difference is zero.

For a **single** class, the scalar eigenspace dimensions have sum at most three. Substituting the four possible local values of $t_a$ shows that $k(C)=0$ precisely when there is one scalar eigenvalue with one Jordan block and no other scalar eigenvalue. The possibilities are a single block of length three or one scalar block of length one together with a degree-two orbit. In both cases the least positive multiplier is $D$. The latter type occurs only for $q>2$.

### Apply the criterion

The [recovery calculator](tools/rank-three-recovery.py) accepts any prime power. Give the integer coefficient and the dimensions of the scalar eigenspaces of each actual source class. Reuse a label whenever it denotes the same eigenvalue, and write `none` for a class without scalar eigenvalues. These three examples give least positive multipliers 24, 1, and none, respectively:

~~~sh
python -B -S tools/rank-three-recovery.py 3 --term 1 a=1 --term -1 b=1
python -B -S tools/rank-three-recovery.py 4 --term 1 a=1,b=1 --term -1 a=1,b=1
python -B -S tools/rank-three-recovery.py 8 --term 1 none
~~~

## Reproduce the finite checks

The [paper](paper/rank-three-second.pdf) can be rebuilt from the repository root with `tectonic paper/rank-three-second.tex`. The proof for $q=2$ is in §3.3.

From the repository root, run:

~~~sh
python -B -S test/rank-three-second.py
python -B -S test/rank-three-second.py 3 --classes
~~~

The first command uses integral row and column operations on the actual Weil columns. It checks both inclusions identifying the stable lattice at rank six, computes the relative Smith form at rank four, tests the scalar generators, and compares the displayed recovery formula with the computed image of every normalized class indicator. It checks the calculator against 1,146 single-class or signed-combination orders and eight further cases covering the empty sum and a common nonzero residue. The second command prints the coordinates of the 56 source classes for $q=3$. [Exact verifier](test/rank-three-second.py)

| $q$ | Source classes | Rank-four targets | Rank-six targets | Free rank | Nontrivial finite factors |
|---:|---:|---:|---:|---:|---|
| 2 | 24 | 60 | 324 | 1 | $6,6$ |
| 3 | 56 | 188 | 1,888 | 1 | $24,24,24$ |
| 4 | 110 | 470 | 7,900 | 1 | $60,60,60,60$ |
| 5 | 192 | 1,002 | 25,704 | 1 | $120,120,120,120,120$ |

## The missing character and earlier work

The actual Weil character on $G_3\times G_1$ has columns $-c_a$. Its $G_1$-invariants form a representation of $G_3$ with character $W=-(q+1)^{-1}\sum_a c_a$. The degree is $(q^3-q)/(q+1)=q(q-1)$. The average of $c_a c_b$ is $q+1$ for $a=b$ and zero otherwise, so $\langle W,W\rangle=1$ and $W$ is irreducible. For every weight-four column $c_h$ one has $\langle W,c_h\rangle=0$ by equation (2) of the detector proof. It follows that $\Theta_{3,4}W=0$. Conversely the theorem gives codimension one over $\mathbb Q$ and over $\mathbb C$, so **every complex class function in the kernel of this lift belongs to the line spanned by $W$**. Here the lift acts conjugate-linearly on complex class functions through the usual character pairing.

Classical first occurrence accounts for a missing cuspidal unipotent representation: in unitary rank three its first targets in the two Witt towers have dimensions one and six. The integral quotient above also determines the orders, multiplicities and scalar-indexed recovery conditions in the directions visible over $\mathbb Q$. The sources compared here treat first occurrence and constituents. Priority for this integral quotient is open. [Adams–Moy, original theorem](https://doi.org/10.2307/2154558) · [Ma–Qiu–Zou, §5.5](https://arxiv.org/html/2208.00431#S5.SS5)
