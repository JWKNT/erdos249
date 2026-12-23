# Three columns and the cost of an odd pairing

Let $S=\sum_{n\ge1}\varphi(n)2^{-n}$, $a_n=\varphi(n)/2$ for $n\ge3$.
Take a prime $P\equiv3\bmod4$, $P\ge7$, and **start at depth**
$d=P-1$. For width $h$ use
$$
 V_i=\sum_{j=1}^d2^{d-j}a_{d+i+j},\qquad
 F_0(y)=\sum_{0\le i<h} y_i a_{d+i}.
$$
Write $H_h(d)$ for the minimum of $\|y\|_\infty$ over integer
vectors satisfying
$$
 \sum_{i<h}y_iV_i=0,\qquad F_0(y)\text{ odd}.
 \tag{1}
$$
We use logarithms to base two below.

**Theorem.** Every width $h\ge3$ is feasible. For $3\le h\le d$,
$$
 H_h(d)\le H_3(d)\ll d^2 2^h H_h(d).
 \tag{2}
$$
In particular adding $o(d)$ columns after the third never changes
the exponential rate. The following holds along the specified primes.

* If $S$ is rational, $H_3(d)=2^{d+O(\log d)}$.
* If $S$ is irrational, there are infinitely many such depths with
  $H_3(d)=2^{d/2+o(d)}$. At those depths **every nonzero relation**
  among the three columns has height at least $2^{d/2-o(d)}$,
  even without a parity condition. The whole integer kernel has
  a basis of height at most $2^{d/2+o(d)}$.

Thus the irrationality question is equivalent to whether infinitely
many of these three-column problems have $H_3(d)\le2^{3d/4}$.
One can replace $3/4$ by any fixed number strictly between $1/2$
and $1$. The same equivalence holds at any prescribed widths
$3\le h=o(d)$. We have no proof of the required infinite sequence.

## 1. The matrix with odd determinant

Write a vector of length $h$ uniquely as
$$
 y=U e_0+\sum_{i=1}^{h-1} c_i(e_i-2e_{i-1}),\qquad
 U=\sum_{i<h}2^i y_i,\qquad c_i=\sum_{k=i}^{h-1}2^{k-i}y_k.
$$
Set
$$
 A=\sum_{i=1}^{h-1}a_{d+i}c_i,\qquad
 B=\sum_{i=1}^{h-1}a_{2d+i}c_i.
$$
The identity $V_i-2V_{i-1}=-2^d a_{d+i}+a_{2d+i}$ shows that
(1) is equivalent to
$$
 B=2^d A-UV_0,\qquad a_d U + A\text{ odd}.
 \tag{3}
$$
At width three, $(A,B)$ is obtained from $(c_1,c_2)$ by
$$
 M=\begin{pmatrix}a_P&a_{P+1}\\ a_{2P-1}&a_P\end{pmatrix},
 \qquad \Delta=\det M .
$$
Here $a_{2P}=a_P$ is odd, and $a_{P+1}$ is even since $P+1$
is a multiple of four greater than four. Indeed a multiple of
eight supplies at least two factors of two in the totient, and
a multiple of four with a nontrivial odd part also does.
Thus $\Delta$ is odd. There is no restriction on the parity of $a_d$.

Given **any** integers $U,A$ satisfying the parity condition in
(3), define $B$ by that equation. Replace $(U,A,B)$ by
$\Delta(U,A,B)$ and take
$$
 (c_1,c_2)^{\mathsf T}=\operatorname{adj}(M)(A,B)^{\mathsf T}
$$
using the original pair on the right. The resulting three-column
vector solves (1), since multiplication by $\Delta$ preserves oddness.
For example take $U=0$, $A=1$. There is even a solution on just
columns 1 and 2, namely $(0,V_2,-V_1)$ since $V_2$ is odd.

Starting instead with a solution of height $H$ on $h\le d$ columns,
$|U|\le 2^hH$ and $|A|+|B|\ll d2^h H$. The adjugate entries are
$O(d)$ and $|\Delta|\ll d^2$, proving (2).

## 2. A planar lattice with a parity condition

Put $t_n=\sum_{j\ge1}2^{-j}a_{n+j}$. We have
$$
 V_0=2^d t_d-t_{2d},\qquad
 a_d+t_d\equiv 2^{d-1}S\pmod 2,\qquad
 t_n\le(n+2)/2.
$$
In the congruence all earlier summands contribute even integers,
including the two initial totients at this depth. Define
$$
 x_d=2^{d-1}S,\qquad
 N_d(U,p)=\max\{|U|,2^d|Ux_d-p|\},\qquad
 R_d=\min_{U,p\in\mathbb Z,\ p\ {\rm odd}}N_d(U,p).
$$
For absolute implicit constants,
$$
 \boxed{\quad R_d/d\ll H_3(d)\ll d^2 R_d.\quad}
 \tag{4}
$$
Indeed put $p=A+U(x_d-t_d)$, an integer of parity $A+Ua_d$.
Then
$$
 B=U t_{2d}-2^d(Ux_d-p).
$$
For a minimizing solution at width three, $|U|\ll H_3$ and $|B|\ll d H_3$
by Section 1. This proves the first inequality. Conversely take
the minimizing $(U,p)$, recover $A,B$, and use $|A|+|B|\ll dR_d$
in Section 1. The same bounds work without parity if the zero vector
is excluded, since the invertible matrix makes the map to $(U,p)$
injective on the kernel.

If $S$ is rational with odd denominator part $b$, then $b x_d$
is an even integer for all large $d$. Hence $R_d\ge2^d/b$, while
$U=0,p=1$ gives $R_d\le2^d$. This proves the rational assertion.

## 3. Infinitely many balanced lattices under irrationality

Write $r_d$ for the minimum of $N_d$ over nonzero pairs without
parity restrictions. In the Euclidean plane the vectors
$$
 (U,2^d(Ux_d-p)),\qquad U,p\in\mathbb Z
$$
form a lattice of area $2^d$. Its shortest Euclidean length $s$
is between $r_d$ and $\sqrt2 r_d$. A shortest vector is primitive.
Complete it to an integer basis and reduce the second vector along
the first until its parallel component has magnitude at most $s/2$.
Its perpendicular length is $2^d/s$. Since it is at least as long
as the first vector, $s^2\ll 2^d$ and both basis lengths are
$O(2^d/r_d)$. At least one has $p$ odd. Thus
$$
 r_d\le R_d\ll 2^d/r_d .
 \tag{5}
$$

Suppose $S$ is irrational. For every fixed $\epsilon>0$ there are
infinitely many permitted $d$ with
$$
 r_d\ge2^{(1/2-\epsilon)d}.
 \tag{6}
$$
Otherwise choose a shorter nonzero pair $(U,p)$ at every large
permitted $d$. Necessarily $U\ne0$. At the next permitted depth
$d'=d+j$ write the corresponding pair as $(U',p')$. We have
$j=o(d)$ by the [prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html).
Since $x_{d'}=2^j x_d$,
$$
 |2^j pU'-p'U|
 \le 2^j |U'|\,2^{-(1/2+\epsilon)d}
       + |U|\,2^{-(1/2+\epsilon)d'}=o(1).
$$
The integer on the left must vanish, making $p/(2^{d-1}U)$
eventually constant. It tends to $S$, a contradiction.

Taking a sequence in (6) with $\epsilon\to0$, (4) and (5) give
the claimed heights, including the lower bound without parity.
For the basis assertion apply the construction of Section 1 to
both planar basis vectors just obtained, ignoring parity.
They give two independent relations of height $2^{d/2+o(d)}$.
They may only span a sublattice. In the full kernel take a shortest
Euclidean vector and complete and reduce as above. The perpendicular
length of the second basis vector is at most the length of any
relation independent of the first, since every such projection
is a nonzero integer multiple of that perpendicular component.
At least one of the two constructed relations is independent.
This proves the full basis assertion.

The argument is reversible in another form. Under rationality, the
pair $(b,b x_d)$ produces a nonzero relation of height $O_b(d^2)$
by the same adjugate construction, necessarily with even pairing
for large $d$. Thus to prove irrationality it also suffices to
exclude **all** nonzero relations of height at most $d^3$ at
unbounded permitted depths.

## 4. The full range of widths

At each $3\le h\le d$ define a second height $E_h(d)$ by keeping
the equality in (1) but requiring **even** $F_0$ and **odd** $y_0$.
Write $L=d-h$. The following tradeoff holds unconditionally and
uniformly in $h$:
$$
 \boxed{\displaystyle
 \min\{L,\log H_h(d)\}+\min\{L,\log E_h(d)\}
 = L+O(\log d).}
 \tag{7}
$$
Also, for any $3\le h\le k\le d$,
$$
 H_h(d)\ll d^4 2^{k-h} H_k(d),\qquad
 E_h(d)\ll d^4 2^{k-h} E_k(d).
 \tag{8}
$$

To see this replace $N_d$ by
$$
 N_{d,h}(U,p)=\max\{2^{-h}|U|,2^d|Ux_d-p|\}.
$$
Let $R$ be its minimum for odd $p$ and $T$ its minimum for even
$p$ with odd $U$. For $(H,Z)=(H_h,R)$ or $(E_h,T)$ we claim
$$
 \max(1,Z/(Cdh))\le H\le C d^2\max(1,Z)
 \tag{9}
$$
for an absolute $C$. In the forward direction $|U|\le2^h H$ and
$$
 2^d(Ux_d-p)=\sum_{i<h} y_i t_{2d+i}
$$
by the equality, so $Z\ll dhH$. We used $U\equiv y_0\bmod 2$.

Conversely take a minimizing $(U,p)$ and define $A,B$ as before.
Use a real digit vector $w$ supported on its last position with
$w_{h-1}=2^{1-h}U$. Its norm is at most $2Z$. Let $c_i^*,A_w,B_w$
be the corresponding real quantities from Section 1. Then
$$
 A-A_w=\sum_{i<h}w_i t_{d+i}-(Ux_d-p),\qquad
 B-B_w=\sum_{i<h}w_i t_{2d+i}-2^d(Ux_d-p).
$$
Both discrepancies are $O(dZ)$. Round the $c_i^*$, $3\le i<h$,
to integers $c_i'$ within one while changing their two aggregate
sums by $O(d)$. Indeed constrain each to stay between its floor and
ceiling, and move the fractional coordinates along a real dependence
of their two-component columns until another coordinate becomes
integral. When at most two remain, round them arbitrarily.

Keep $U$ fixed and solve for $c_1',c_2'$ over the reals so that
the two sums are exactly $A,B$. Their differences from $c_1^*,c_2^*$
are $O(d^2(1+Z)/|\Delta|)$ by the inverse of $M$. Multiplying
everything by $\Delta$ gives integer coefficients of the desired
parity since $A,B$ are integers and $\Delta$ is odd. In the digit
formula of Section 1 each coordinate sees at most two changes to
the $c_i$. Thus the final height is $O(d^2(1+Z))$, proving (9).

Both planar minima increase by at most a factor $2^{k-h}$ when
the width decreases from $k$ to $h$. This gives (8).
Moreover
$$
 RT\asymp 2^L .
 \tag{10}
$$
Indeed the two minimizing vectors have odd determinant in $(U,p)$
coordinates. In scaled coordinates their determinant has magnitude
at least the lattice area $2^L$, giving $2RT\ge2^L$.
Conversely the shortest Euclidean vector is primitive, so it
belongs to one of the two parity classes. Complete and reduce it
as in Section 3. The second basis vector, or its sum with the first,
belongs to the other class, since the two basis vectors span modulo
two. The product of these lengths is $O(2^L)$ as before. This
proves (10). Clipping $\log R$ and $\log T$ to $[0,L]$ therefore
leaves their sum $L+O(1)$, and (9) gives (7).

## 5. The predicted slope and its hypotheses

Suppose $3\le h=h(d)\le d$ and $h/d\to\alpha\in[0,1]$.

* For rational $S$ we have $\log H_h=d+O(\log d)$ and
  $\log E_h=O(\log d)$ at all sufficiently large permitted depths.
* For irrational $S$, along an unbounded sequence of permitted
  depths **both** logarithms are $(d-h)/2+o(d)$.
* For algebraic irrational $S$ this last estimate holds at **all**
  sufficiently large permitted depths, uniformly in $3\le h\le d$.

The rational statement follows from (9) as in Section 2, taking
$(U,p)=(b,bx_d)$ for $E_h$. For the second assertion repeat (6).
A nonzero pair shorter than $2^{(d-h)/2-\epsilon d}$ must have
$$
 0< |U|<2^{(d+h)/2-\epsilon d},\qquad
 |Ux_d-p|<2^{-(d+h)/2-\epsilon d}.
 \tag{11}
$$
At the next depth $d'=d+o(d)$ we have $h(d')=h(d)+o(d)$.
Thus if there were such a pair at every large permitted depth,
the same integer determinant would vanish eventually. This proves
the required lower bound on an unbounded sequence, with
$\epsilon\to0$. Apply (10) and (9) to conclude.

Finally if (11) holds, change signs if needed and put
$Q=2^{d-1}U>0$. Then $Q\le2^{2d}$ and
$$
 |Q|_2\,|S-p/Q|
 \le \frac{2^{-d+1-(d+h)/2-\epsilon d}}{Q}
 <\frac{2^{-2\epsilon d}}{Q^2}\le Q^{-2-\epsilon}
$$
where $|Q|_2=2^{-v_2(Q)}$. Reduction of the fraction increases
the left side by at most the removed factor, and the right side
by its power $2+\epsilon$. Infinitely many such depths would
give infinitely many distinct rational approximations to an
irrational $S$. For algebraic $S$ this contradicts
[Ridout's theorem, Adamczewski and Bell, Theorem 4.7](https://adamczewski.perso.math.cnrs.fr/Chapter25.pdf#page=14)
with prime set $\{2\}$. This proves the uniform assertion.
No algebraicity or irrationality assumption is needed in (7)–(10).
