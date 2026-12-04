# The integral quotient from $U_5(q)$ to $U_7(q)$

Let $q$ be a prime power, $G_j=U_j(q)$ the full Hermitian isometry group, and $S_5$ the stable integral lattice of Weil columns on $G_5$. Let $L_{5,7}$ be the lattice generated at the single target $G_7$. Put $m=q+1,\ M=q^2-1,\ A=q^2+1,\ B=q^4-1=MA$.

**Theorem.** For every prime power $q$,
$$
 \frac{S_5}{L_{5,7}}
 \ \simeq\ \mathbb Z/(qM)
 \ \oplus\ \bigl(\mathbb Z/(q^2M)\bigr)^{m^2-2}
 \ \oplus\ \mathbb Z/(q^2 M B).
$$
The group has $m^2$ nontrivial invariant factors. The least positive integer recovering all source character values at this target is $q^2(q^2-1)(q^4-1)$. A source class with a single scalar Jordan block of length five already requires this multiplier.

[Closed recovery test for any signed combination](#closed-recovery-test) · [Calculator](tools/rank-five-third-recovery.py) · [Independent checks and higher ranks](third-boundary.md)

We use the [Hall presentation and signs](rank-five-third-presentation.md). It gives a common weight-two generator $x$, a generator $u$ represented by a simple degree-three target, and marked generators $y_a,z_\mu$ for scalars $a\in\mu_{q+1}$ and weight-two types $\mu$. Two sum identities and the scalar-double identities eliminate all but $m^2$ generators. When $q=2$, [direct integer verification](test/rank-five-third.py) gives invariant factors $6,12,12,12,12,12,12,12,180$. The remaining proof applies to $q>2$.

At the defining prime the group is $\mathbb Z/q\oplus(\mathbb Z/q^2)^{m^2-1}$. Away from $qM$, its primary factors form the cyclic group of order $(q^2+1)/\gcd(2,q^2+1)$. At primes $\ell\mid M$, all $m^2$ factors are multiples of the $\ell$-part of $M$, only one can exceed it, and that one divides the $\ell$-part of $MB$. These results use the [defining-characteristic proof](rank-five-third-presentation.md#rank-five-defining-upper), the [prime-to-$qM$ calculation](rank-five-third-presentation.md#rank-five-primes-away-from-qm), and the [upper bound at primes dividing $M$](rank-five-third-presentation.md#rank-five-primes-dividing-m). We now construct an actual character of the lattice quotient that takes the unit value $1\bmod MB$ on $u$. This establishes the last invariant factor at every $\ell\mid M$.

## The largest prime-to-$q$ coordinate

Fix a scalar $b$. Write $J=J_2(b)$ for the length-two block and $D=b^{\oplus2}$ for the scalar double. For any type $\lambda$ let
$$
 h_b(\lambda)=B_{\lambda J}+m B_{\lambda D},
 \qquad d_\mu=\mathbf1_{\mu=J}+m\mathbf1_{\mu=D}.
$$
Here $B_{\lambda\mu}$ is the signed Hall submodule count; in $B_{\lambda\mu}$ the first letter denotes a Hall polynomial, whereas the unindexed $B=q^4-1$ is the integer modulus factor. For the *formal* Hall presentation assign
$$
 x=q^2,\qquad u=1,\qquad y_a=-A,\qquad z_\mu=A-Bd_\mu .
 \tag{1}
$$
Evaluating this assignment on the low-weight injection table kills the expansion of every weight-seven boundary target by the complementary flag identity. The remaining issue is that all relations between the actual source functions must also be respected modulo $MB$. We construct a rational linear functional on the source which is integer-valued on the stable lattice and agrees with (1) modulo $MB$.

### A group mean and its discrepancy

Put $J_\lambda^+=(-1)^{|\lambda|}I_\lambda$ and $s_\lambda=|I_\lambda(\lambda)|$; thus $J_\lambda^+(\nu)=s_\lambda B_{\nu\lambda}$. For source rank five define
$$
 W=q^2J_\varnothing^+-\frac A m\sum_a J_a^+
        +\sum_{|\mu|=2}\frac{A-Bd_\mu}{s_\mu}J_\mu^+ .
$$
The functional associated to $W$ is the rank-five group mean $\langle W,F\rangle$ of its product with $F$. We verify integrality on each $J_\lambda^+$. In the [signed injection Gram identity](rank-five-third-presentation.md#rank-five-primes-away-from-qm), the empty-intersection contribution from just the weight-two inputs is
$$
 P=\sum_{|\mu|=2}\frac{A-Bd_\mu}{s_\mu}
    =A-B\left(\frac1{qm}+\frac m{qmM}\right)=0 .
$$
Here $s_J=qm,\ s_D=qmM$, and $\sum_{\mu}1/s_\mu=1$ by the rank-two class equation. The empty-intersection coefficient from all the inputs is $T_0=q^2-A+P=-1$. The total coefficient for a simple intersection at $a$ is zero:
$$
 T_a=-A+m\sum_{\mu}\beta_a(\mu)(A-Bd_\mu)/s_\mu=0,
 \qquad \beta_a(\mu)=B_{\mu a}.
$$
Indeed the mean of $J_a^+$ at rank two gives $\sum_\mu\beta_a(\mu)/s_\mu=1/m$, and $\sum_\mu d_\mu\beta_a(\mu)/s_\mu=0$. For $a=b$ its two terms are $1/(qm)$ and $m(1-q)/(qmM)$; for $a\ne b$ they both vanish.

At weights $j=0,1$ the mean on $J_\lambda^+$ is therefore $-1$. At weights $j=2,3$ it is $-1+\sum_\mu B_{\lambda\mu}z_\mu=-1+A N_2(\lambda)-B h_b(\lambda)$. At weight four the same expression holds, because only the already vanishing contribution $P$ is lost to the dimension cutoff. In top weight the normalized indicator samples the actual integer $W(\lambda)=q^2-A\sum_a\beta_a(\lambda)+\sum_\mu B_{\lambda\mu}z_\mu$. This proves integrality on the stable lattice. Comparing with (1), using $N_2(\lambda)=N_1(\lambda)$ in weight three, the desired value on $J_\lambda^+$ minus this mean is
$$
 \begin{cases}
 1,&|\lambda|\le1,\\
 B h_b(\lambda),&|\lambda|=2,3,\\
 0,&|\lambda|=4,5 .
 \end{cases} \tag{2}
$$

### Realizing the discrepancy on actual rank-five functions

For a target $h$ put $M_1(h)=\operatorname{avg}_{G_1}c_h$ and
$$
 H_i(h)=\sum_{|\lambda|=i} B_{h\lambda}h_b(\lambda).
$$
By the triangular Hall expansion, (2) on signless columns means $M_1(h)+B(H_2(h)-H_3(h))$. A restriction from $G_5$ to $G_j$ in what follows appends scalar blocks at the actual source eigenvalue $b^{-1}$; we write $b$ on those blocks in inverse source labels. Write $k=k_b(h)$ for the number of scalar blocks at $b$ in the target.

Let $D_\kappa$ denote the [normalized extension average](rank-five-third-detectors.md#pure-removal-of-a-submodule-of-weight-two) for a kernel of weight two, from functions on $G_3$ to functions on $G_1$. Use the actual rational linear map
$$
 R=\frac{D_J}{s_J}+m\frac{D_D}{s_D}.
$$
In its action on an injection $I_\lambda$, the contribution from zero intersection with the kernel is $I_\lambda/M$, since $1/s_J+m/s_D=1/M$. The simple-intersection terms cancel: both have label $b$, and their total coefficient is $(-m)/(qm)+m(-m)(1-q)/(qmM)=0$. At weight two, $I_\mu(\kappa)=s_\kappa\mathbf1_{\mu=\kappa}$ on that source. Thus the remaining terms remove a submodule of type $J$ with weight one or of type $D$ with weight $m$. Averaging the resulting functions on $G_1$ gives
$$
 \operatorname{avg}_{G_1}(R c_h)
  =M_1(h)/M+H_2(h)-H_3(h).
$$
For the last two terms, mark the submodule inside $\lambda$ before counting the quotient. The quotient injections of weights zero and one have means $1,-1$ on $G_1$, and larger ones vanish there.

Define a rational linear functional on functions on $G_3$ by
$$
 V(F)=\operatorname{avg}_{G_1}(RF)
          -\frac1M\operatorname{avg}_{g\in G_1} F(g\oplus b^{\oplus2}).
$$
It is integer-valued on every stable column, with
$$
 V(c_h)=H_2(h)-H_3(h)
                -\frac{q^{2k}-1}{M}\,M_1(h)
 \equiv H_2(h)-H_3(h)-kM_1(h)\pmod M. \tag{3}
$$
The last quotient is the sum of $k$ powers of $q^2$, including the empty sum when $k=0$.

For a function $F$ on $G_5$ set $(\mathrm{res}\,F)(g)=F(g\oplus b^{\oplus2})$ on $G_3$, and put
$$
 \Delta(F)=\operatorname{avg}_{g\in G_1}F(g\oplus b^{\oplus4})
                                      +B\, V(\mathrm{res}\,F).
$$
On a column the first term is $q^{4k}M_1(h)$, and $\mathrm{res}\,c_h=q^{2k}c_h$. As $M\mid B$, $q^{4k}=(1+B)^k\equiv1+Bk\pmod{MB}$. Also $q^{2k}\equiv1\pmod M$. Equation (3) gives
$$
 \Delta(c_h)\equiv M_1(h)+B\big(H_2(h)-H_3(h)\big)\pmod{MB}.
$$
In particular this is an integer-valued functional on the stable lattice. It has exactly the discrepancy (2) on its injection generators modulo $MB$, by unitriangular inversion in weights up to five.

Therefore $F\mapsto\langle W,F\rangle+\Delta(F)\pmod{MB}$ realizes (1) on actual source functions. It kills the boundary by the complementary flag identity and sends $u$ to $1$, giving a surjection onto $\mathbb Z/(MB)$. This proves the matching lower bound on the largest $\ell$-factor at each $\ell\mid M$. Combining all three prime ranges gives the invariant factors in the theorem.

To see the exponent on an individual class, note that in the coordinate (1) a positive normalized indicator at $C$ has value
$$
 q^2-A\sum_a\beta_a(\lambda)+\sum_{|\mu|=2}
             (A-Bd_\mu)B_{\lambda\mu}\pmod{MB},
$$
where $\lambda$ is the inverse-labeled matching type. Take $\lambda=J_5(s)$, choosing the base $b\ne s$. The only simple submodule is at $s$, the sole weight-two type is $J_2(s)$, and $h_b(\lambda)=0$. The displayed value is $q^2$, a unit at every prime dividing $MB$. At the defining prime, remove the marked scalar at $s$ minus the one at $b$ using the normalized simple difference transfer; on $I_{J_5(s)}$ this leaves $I_{J_4(s)}$ on rank four. The rank-four second-boundary scalar coordinate there is a unit modulo $q^2$, by its value on normalized top indicators. Thus this one class attains the entire exponent. Pairing normalized inverse-class indicators with ordinary characters proves the assertion on recovery.


## Closed recovery test

Let $f(\chi)=\sum_C n_C\chi(g_C)$, with arbitrary signed integer coefficients. Use the inverse orbit labels of each matching source type $\lambda(C)$. Write $J_i$ for the scalar Jordan block of length two, $D_i=i\oplus i$, and $\mathcal T$ for the weight-two types other than the $D_i$. Choose any one base scalar $b$. In the marked presentation start with the formal vector
$$
\sum_C n_C\left(x+\sum_i B_{\lambda(C),i}y_i+
                     \sum_{|\mu|=2}B_{\lambda(C),\mu}z_\mu\right).
$$
This is the sum of the normalized inverse-class indicators. Use the following substitutions on the **generators** (or distribute their coefficients in this order):
$$
\begin{aligned}
 z_{D_i}&=m z_{J_i}+q\sum_{j\ne i}z_{i\oplus j}+qm\,y_i,\\
 y_b&=-m(u+x)-\sum_{i\ne b}y_i,\\
 z_{J_b}&=m(u+x)-\sum_{\mu\in\mathcal T,\ \mu\ne J_b}z_\mu .
\end{aligned}
$$
Call the resulting integer vector $v$, on $x,u$, the $y_i$ with $i\ne b$, and the $z_\mu$ with $\mu\in\mathcal T\setminus\{J_b\}$. Let $g$ be the nonnegative gcd of all coordinates except $v_x$ (zero when these all vanish). Write
$$
 t=q^2 v_x+v_u-A\sum_{i\ne b}v_{y_i}
          +A\sum_{\mu\in\mathcal T\setminus\{J_b\}}v_{z_\mu}.
$$
The **least positive integer** $k$ such that $k f(\chi)$ is integrally recoverable for every ordinary character is
$$
 k=\operatorname{lcm}\left(
 \frac q{\gcd(q,v_x)},\
 \frac{q^2}{\gcd(q^2,g)},\
 \frac M{\gcd(M,v_x,g)},\
 \frac{MB}{\gcd(MB,t)}\right).
$$
In particular, $f$ itself is recoverable precisely when $q\mid v_x$, $q^2\mid g$, $M\mid v_x,g$, and $MB\mid t$. Only the scalar and weight-two subgroup counts of the classes occurring in $f$ enter the test.

**Proof.** The substitutions are the [scalar-double identities and the two sum relations](rank-five-third-presentation.md#minimum-generator-count). They retain $x$ in a minimal generating set. In the defining-characteristic group, $x$ has order $q$ and each remaining generator has order dividing $q^2$. The product of these upper bounds is the order of the group by the defining-characteristic theorem. The natural surjection from the direct sum of the indicated cyclic groups is therefore an isomorphism in these same coordinates, giving the first two terms.

Let $Q'$ be the part of the quotient prime to $q$. The classification gives $Q'/M Q'\simeq(\mathbb Z/M)^{m^2}$. The $m^2$ retained generators map onto it, so this reduction is an isomorphism on the coordinate vectors modulo $M$. Thus $v$ lies in $M Q'$ exactly when all its coordinates are multiples of $M$. The coordinate (1) takes the value $t$ after the substitutions. On $M Q'$ it maps onto $M(\mathbb Z/(MB))$: already $Mx$ maps to $Mq^2$, with $\gcd(q,B)=1$. Both groups have order $B$, proving injectivity there. The last two terms follow. At $q=2$ the group used here is given by the direct certificate, the defining-characteristic generator bound is verified there, and the construction of coordinate (1) still applies: all its rank-two identities and averages use scalar $b$ only. This proves the formula also for that field.

A simple degree-five class has empty marks, hence $v_x=1$, all other coordinates zero and $t=q^2$. Its value needs multiplier $qMB$. For $J_5(s)$, choose $b\ne s$. Its simple and Jordan marks at $s$ both equal one, giving $g=1$ and $t=q^2$. Its value needs $q^2MB$. At every field size $J_2(s)\oplus P_3$, with $P_3$ a simple degree-three orbit, has those same two marks. The difference of the values on these two distinct classes is integrally recoverable.

The calculator accepts blocks in the form **degree.label:length** with zero-based labels within each orbit degree. Use the same inverse labels in each term. These two commands at $q=4$ return 61,200 and 1, respectively.

~~~sh
python -B -S tools/rank-five-third-recovery.py 4 --term 1 1.0:5
python -B -S tools/rank-five-third-recovery.py 4 --term 1 1.0:5 --term -1 1.0:2,3.0:1
python -B -S test/third-boundary-recovery.py
~~~

The last command compares the formula against independent integer source relations on all 7,764 classes at $q=2,3,4,5$, and on 256 signed combinations, empty sums and cancelling terms. Direct target-side checks are described separately. [Target-side computations](third-boundary.md#reproduce-the-results)
