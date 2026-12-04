# The integral quotient from $U_6(q)$ to $U_9(q)$

Every individual source character value needs the same multiplier, $q^2(q^4-1)$. Differences between two values can cost much less. At $q=3$, the four classes in the example below each need 720, while their successive differences need 24, 72 and 1.

Let $G_r=U_r(q)$ be the full unitary group over $\mathbb F_{q^2}$, $S_r=L_{r,2r}$ the stable lattice of Weil columns, and $L_{r,n}$ the integer span of the columns at the single target of rank $n$. Put $m=q+1$, $M=q^2-1$ and $B=q^4-1$. Recovery means using the same integer linear combination of lifted character values for every ordinary source character.

**Theorem.** For every prime power $q$,
$$
S_6/L_{6,9}\ \cong\
 (\mathbb Z/(qM))^{m}\ \oplus\
 (\mathbb Z/(q^2M))^{qm-1}\ \oplus\
 \mathbb Z/(q^2B).
$$
These are the invariant factors in divisibility order. In particular there are $m^2$ nontrivial factors. A single value on **any** conjugacy class attains the exponent $q^2B$.

## Why the factors have these orders

Use the [marked Hall presentation](rank-five-third-presentation.md). Its generators are $x,u$, the simple scalar marks $y_i$ and the two-dimensional marks $z_\mu$. Here $x$ is the common image of a weight-three column. Let $\mathcal T$ consist of all nonscalar weight-two types: the Jordan types $J_i=J_2(i)$, the unordered distinct scalar pairs $ij$, and the simple degree-two types $H$. There are $qm$ such types. The omitted types are the scalar doubles $D_i=i\oplus i$.

Fix a base scalar $b$. The integral sum relations eliminate all $z_{D_i}$, one $y_b$, and one $z_{J_b}$. Use $u+x$ in place of $u$ in the resulting generating set. In this basis the two independent parts of the proof give the following exact orders.

| Retained generators | Number | Order in characteristic $p$, $q=p^f$ | Order prime to $p$ |
|---|---:|---:|---:|
| $u+x$ and $y_i$ for $i\ne b$ | $m$ | $q$ | $M$ |
| $z_\mu$ for $\mu\in\mathcal T\setminus\{J_b\}$ | $qm-1$ | $q^2$ | $M$ |
| $x$ | 1 | $q^2$ | $B$ |

For the upper bounds, transferring the rank-two identity with a kernel on a scalar and a simple cubic orbit kills $qM y_i$. Kernels carrying a specified two-box type kill $q^2M z_\mu$. A target with one long block on each orbit gives $q^2M(x-q^2u)=0$. Appending a simple cubic orbit supplies a second relation. Together these bound $x$ by $q^2$ at the defining prime and $B$ at the other primes. The four-space mean detects the factor $B$. At primes outside $qM$ this mean is the only coordinate and kills $u+x$ and the marks. [Upper relations](rank-six-third-upper.md) · [Primes outside $qM$](rank-five-third-presentation.md#all-ranks-primes-away-from-qm)

For the characteristic lower bound, the rank-two group mean can be evaluated modulo $q^2$ using actual rank-six classes. The difference from the rank-six mean detects $x$ with value one modulo $q^2$. Two restrictions with a specified scalar detect the $m$ independent residues modulo $q$. Removing a marked plane and applying the known first-boundary result in rank four detects the $qm-1$ remaining residues modulo $q^2$. Witnesses in successive weights three, four and five establish joint surjectivity. The product of the upper bounds equals this lower order, so the retained generators are independent with the displayed orders. The same order comparison applies away from $p$. Combining the primary parts proves the theorem in the indicated basis. [Lower bounds and witnesses](rank-six-third-detectors.md) · [Rank-four first boundary](rank-four-all-q.md)

## Closed recovery test

Consider arbitrary integers $n_C$ and the functional $\sum_C n_C\chi(g_C)$. Put $n=\sum_C n_C$. For each mark $\tau$ write
$$
w_\tau=\sum_C n_C B_{\lambda(C),\tau},
$$
where $\lambda(C)$ is the inverse-labelled matching type and $B_{\lambda,\tau}$ is the signed Hall count (orbit parameter $(-q)^d$ at degree $d$). Compute
$$
\begin{aligned}
s_i &= w_i+qm w_{D_i},\\
t_{J_i} &= w_{J_i}+m w_{D_i},\\
t_{ij} &= w_{ij}+q(w_{D_i}+w_{D_j}) \quad(i\ne j),\\
t_H &= w_H.
\end{aligned}
$$
The combination is integrally recoverable exactly when all three tests hold:

1. $q^2B$ divides $n$.
2. $qM$ divides $m(t_{J_b}-s_b)$ and every $s_i-s_b$.
3. $q^2M$ divides every $t_\mu-t_{J_b}$, $\mu\in\mathcal T$.

For a list $V$ let $o(d,V)=d/\gcd(d,V)$, taking the gcd with every entry in the list. The least positive recovery multiplier is
$$
\operatorname{lcm}\!\left(
 o(q^2B,[n]),\
 o(qM,[m(t_{J_b}-s_b),(s_i-s_b)_{i\ne b}]),\
 o(q^2M,[(t_\mu-t_{J_b})_{\mu\ne J_b}])
\right).
$$
The calculator uses only the Jordan blocks in the supplied classes. [Calculator](tools/rank-six-third-recovery.py)

**Proof of the test.** Up to one common minus sign, the sum of normalized inverse-class indicators has marked expression $n x+\sum_i w_i y_i+\sum_\mu w_\mu z_\mu$. Pairing it against a source character recovers the prescribed functional. Eliminate the scalar doubles using $z_{D_i}=m z_{J_i}+q\sum_{j\ne i}z_{ij}+qm y_i$, giving $s_i,t_\mu$. Now substitute $\sum_i y_i=-m(u+x)$ and $\sum_{\mu\in\mathcal T}z_\mu=m(u+x)$. The coefficient on $x$ is exactly $n$ in the basis containing $u+x$. The other coefficients are precisely the lists in tests 2 and 3. The order of an element in the direct sum in the theorem gives the formula, for any choice of $b$. For a single class $n=1$, and both smaller moduli divide $q^2B$.

**Four classes.** Write $P_d$ for a simple orbit of degree $d$ and use a scalar $a\ne b$. All four classes below exist for every $q$. Each needs $q^2B$ individually.

| Class | Mark(s) newly present compared with the preceding class | Multiplier for the difference |
|---|---|---:|
| $P_6$ | No scalar or two-box mark | — |
| $P_5\oplus a$ | One simple line at $a$ | $qM$ |
| $P_4\oplus J_2(a)$ | One cyclic plane $J_2(a)$ | $q^2M$ |
| $J_6(a)$ | Identical marks to the preceding class | 1 |

## What changes in rank seven?

The simple degree-six class in rank six and the simple degree-seven class in rank seven each represent their respective common generator $x$ up to sign. Their least multipliers are **$q^2B$ and $B$**, respectively, for every $q$. Thus there is a rank change even when all the small marked counts vanish. The part prime to $p$ is identical in both ranks; in fact it has the same description in every rank $r\ge6$.

The characteristic difference can be seen on a cubic orbit. Rank six admits a source supported entirely on that orbit ($6=2\cdot3$). Rank seven always has source dimension outside it. Use a target with many long blocks at every orbit except that cubic one. All its rank-seven column entries then contain sufficiently high powers of $q$ to make its localized class zero. Its signed Hall expansion gives $-x$ in the characteristic component. In rank six the rank-two mean constructed above instead takes a unit value on $x$ modulo $q^2$. [Proof of the disappearance in rank seven](rank-six-third-upper.md#why-the-common-generator-disappears-in-rank-seven) · [Independent rank-seven examples](third-boundary.md#reproduce-the-results)

## Reproduce the calculation

From the repository root, using Python 3.10 or newer with its standard library:

~~~sh
python -B -S tools/rank-six-third-recovery.py 3 --term 1 6.0:1
python -B -S tools/rank-six-third-recovery.py 3 --term 1 1.1:6 --term -1 1.1:2,4.0:1
python -B -S test/rank-six-third-mean.py
python -B -S test/third-boundary-recovery.py --rank 6
~~~

The first two commands give 720 and 1. The third checks the rank-two mean lift symbolically through weight nine. The last independently rebuilds the quotient from integer source relations and compares the closed test on individual values and signed combinations at $q=2,3,4,5$. Blocks in the calculator are written as **degree.label:length**. Use the same zero-based orbit labels throughout a combination.

For a check starting from actual rank-nine Weil columns, run the following commands:

~~~sh
python -B -S test/rank-six-third-check.py 2
python -B -S test/rank-six-third-check.py 3
python -B -S test/rank-six-third-check.py 4
~~~

These cover 3,330, 53,948 and 514,540 target classes, respectively, by grouping columns under orbit relabellings that fix specified labels. Each projection also quotients by the proved exponent times the stable lattice, so its image gives a lower bound. The combined image has the same invariant factors as the independent source presentation. The check also compares the multiplier of every single source class (324, 1,888 and 7,900 classes) and 35 signed combinations per field. At $q=5$ the source-relation check above covers all 25,704 source classes.
