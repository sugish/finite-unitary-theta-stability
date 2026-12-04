# Independent scalar detectors at the second boundary in rank four

Let $q$ be a prime power, $G_j=U_j(q)$, $A=\mu_{q+1}$, $m=q+1$, $M=q^2-1$ and $D=q^2M$. Write $c_h(g)=(-q)^{\dim\ker(g\otimes h-1)}$ for the signless Weil column and $S_4=L_{4,8}$ for the stable lattice. For $a\in A$, write $c_a$ for the column of a simple target at $a$. Let $Q=S_4/L_{4,6}$. Fix a reference label $b\in A$.

**Proposition.** There is a surjection $Q\to(\mathbb Z/D\mathbb Z)^{q+1}$. One may take a column $x=c_{h_0}$ for any fixed weight-two target $h_0$, and $y_s=c_{J_3(s)}$ for each $s\ne b$, as preimages of a basis after an integral change of coordinates. Here $J_3(s)$ denotes a single Jordan block of size three. The proof treats the complete modulus $D$, including its even part when $q$ is odd.

## The defining characteristic and the base coordinate

Identify the first boundary $S_4/L_{4,7}$ with $\mathbb Z/D\mathbb Z$ by sending its weight-three generator to one. The resulting homomorphism $\psi$ has values $0,1,-1$ on Hall injections of weight at most two, exactly three and exactly four, respectively. For a target of any weight it gives

$$
 \psi(c_h)= N_3(h)-N_4(h)\pmod D,
$$

where $N_i$ is the sum of the weight-$i$ coefficients of the target's Hall expansion. This uses the stable generation and the full integral first-boundary result. [Weight images and first-boundary order](rank-four-all-q.md#the-three-highest-weights-in-rank-four)

For each $a\in A$ set $F_a(f)=\psi(c_a f)$. The pointwise product with $c_a$ preserves $S_4$ since columns multiply on target direct sums. It takes weight-six columns to weight-seven columns, so $F_a$ descends to $Q$. The Hall formula gives

$$
 F_a(x)=1,\qquad F_a(y_s)=1-m\mathbf 1_{a=s}\pmod D. \tag{1}
$$

Indeed the target for $c_a x$ has weight three. For $c_a y_s$ the target has weight four and $N_4=1$. Its codimension-one coefficient $N_3$ is $2$ at distinct scalar labels, and the signed count of head lines $1-q$ at the repeated label. We use $F_b$ as one coordinate modulo $D$. For the other $q$ coordinates put

$$
 P_a(f)=m^{-1}(F_a(f)-F_b(f))\pmod{q^2},\qquad a\ne b,
$$

where the inverse exists since $\gcd(m,q)=1$. These give $P_a(x)=0$ and $P_a(y_s)=-\mathbf 1_{a=s}$ for $s\ne b$.

## Dividing scalar differences away from the defining characteristic

Write $M_j(h)$ for the ordinary mean of the column $c_h$ on $G_j$. We use the following two identities for all target types:

$$
 M_j(h)=\sum_{i=0}^{j}(-1)^i N_i(h),\qquad
 M_j(h\oplus a)\equiv M_j(h\oplus b)\pmod m . \tag{2}
$$

For the congruence, specialize the Hall subgroup polynomials modulo $m$. Every orbit parameter $(-q)^d$ becomes $1$. A Jordan block of length $k$ on an orbit of size $d$ contributes the factor $1+T^d+\cdots+T^{kd}$ to the generating polynomial for $N_i$ there. In particular a new simple at any scalar contributes $1+T$. This proves the congruence coefficientwise. [Integral mean formula](boundary-all-q.md#mean-detector) · [Hall formula at parameter one](rank-three-second-detectors.md#two-facts-about-the-group-mean)

Fix $a\ne b$ and choose $z\in A\setminus\{a,b\}$, possible even for $q=2$. Use the scalar plane $z^{-1}1_{G_2}$. For $u=a,b$ define an integral functional on stable columns and their span by

$$
 E_u^z(f)=-\operatorname{avg}_{g\in G_4}(c_u f)(g)
            +\operatorname{avg}_{g\in G_2}(c_u f)(g\oplus z^{-1}1_{G_2}).
$$

For $f=c_h$, put $k=q^{2\dim\ker(h-z)}$. The new simple label $u$ has no fixed tensors against the chosen plane, so the factor $k$ is common to $u=a,b$. The rank-two mean is integral by (2), and the actual integer value is

$$
 E_u^z(c_h)=N_3(h\oplus u)-N_4(h\oplus u)+(k-1)M_2(h\oplus u). \tag{3}
$$

Define

$$
 T_a(f)=\frac{E_a^z(f)-E_b^z(f)}m\pmod M . \tag{4}
$$

The numerator is divisible by $m$ on all stable columns by (2), applied to the means of ranks four and two. At weight six the enlarged target has weight seven, and complementary-submodule symmetry gives $N_3=N_4$ as integers. The numerator then equals $(k-1)(M_2(h\oplus a)-M_2(h\oplus b))$, which is divisible by $Mm$. This verifies descent even at primes dividing both $M$ and $m$. For arbitrary $h$ this product is still divisible by $Mm$, so (3) also proves that $T_a$ is independent of the auxiliary $z$. It gives $T_a(x)=0$ and $T_a(y_s)=-\mathbf1_{a=s}$ for $s\ne b$, by the same integer Hall coefficients as in (1).

Combine $(P_a,T_a)$ by the Chinese remainder theorem to obtain $C_a\bmod D$, since $\gcd(q^2,M)=1$. The map $(F_b,(C_a)_{a\ne b})$ sends $x$ to $(1,0)$ and $y_s$ to $(1,-e_s)$ for $s\ne b$. These form a basis, proving the lower bound.

## Values on individual conjugacy classes

Let $C$ be a conjugacy class of $G_4$, with representative $g_C$. Define

$$
 d_a(C)=\dim\ker(g_C-a),\qquad s_a(C)=(-q)^{d_a(C)},\qquad
 t_a(C)=\frac{1-s_a(C)}m,\qquad K(C)=1-\sum_{a\in A}t_a(C).
$$

To recover the value of a character at $g_C$, the stable column to test is $Z=|C_{G_4}(g_C)|\mathbf 1_{C^{-1}}$. It pairs with $\overline\chi$ to give $\chi(g_C)$. It is the matching top injection since the rank is even, so $\psi(Z)=-1$. On its support $c_a=s_a(C)$, hence $F_a(Z)=-s_a(C)$. This already gives $P_a(Z)=t_a(C)-t_b(C)\pmod{q^2}$.

For (4) the first means give $-(s_a-s_b)$. The difference of the restricted means is $(s_a-s_b)R$, where $R=\operatorname{avg}_{g\in G_2}Z(g\oplus z^{-1}1_{G_2})$. If a source type of that shape belongs to $C^{-1}$, removing the two specified simple blocks leaves a unique type in $G_2$, represented by $g'$. Then $R=|C_{G_4}(g_C)|/|C_{G_2}(g')|$. There is a block-diagonal subgroup $C_{G_2}(g')\times G_2$ in that $G_4$ centralizer. Thus $|G_2|=q(q+1)(q^2-1)$ divides $R$; in the absence of such a class $R=0$. Dividing by $m$ gives $T_a(Z)=t_a-t_b\pmod M$ as well. The combined coordinates are therefore

$$
 F_b(Z)=-s_b(C),\qquad C_a(Z)=t_a(C)-t_b(C)\pmod D.
$$

Consequently an integral combination $\sum_C n_C\chi(g_C)$ uniformly recoverable from the rank-six lift must satisfy the two tests

$$
 \sum_C n_C K(C)\equiv0\pmod D,
 \qquad \sum_C n_C t_a(C)\text{ is independent of }a\pmod D.
$$

Indeed, once the second test holds, the sum of $m$ equal residues is $m$ times the residue at $b$, giving the first congruence from $F_b$. The tests are sufficient whenever the upper presentation has the $q+1$ generators displayed in the proposition with exponent dividing $D$.
