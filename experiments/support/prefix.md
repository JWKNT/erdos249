# Prime anchors on an initial interval of precisions

Write $s=\log_2 X$, $L=\ln X$, $a_i=\varphi(i)/2$ and
$$
         A_e(m)=\sum_{j=0}^{m-1}2^j a_{e-j}\pmod {2^m}.
$$
For $X\le K\le1.05X$ and $2.2X<e<2.8X$ the column $e-K$ is
allowed with $W_K(e-K)\equiv A_e(m)\pmod{2^m}$ for $m\le K$.
A prime anchor is a positive term at a prime $3\bmod4$. Call a
column $n$ even when $a_n$ is even. Set $d=\lfloor c\sqrt s\rfloor$
and $\theta=0.4736$, $b=13/30$.

* For $0<c<\sqrt{2\theta b}=0.64066\ldots$, at **every** sufficiently
  large $K$, every residue modulo $2^d$ occurs as a single even
  column. Thus every prescribed prime anchor works simultaneously
  for all midpoints through $d$ with one further positive even column.
* For $0<c<\sqrt{2\theta\cdot55/82}=0.79706\ldots$, at all but
  $o(X)$ depths at least $X^{1-c^2/2-o(1)}$ prime anchors work
  simultaneously for all midpoints through $d$ with one further
  positive even column. The list of further columns works with
  all these anchors. Starting at a constant precision the list is
  consecutive in increasing order.

Both results allow adding a fixed third positive even term. See
[the higher-bit variant](branches.md) for simultaneous coverage
including much larger precisions with gaps.

## 1. Every residue

Use [prime centers with prescribed words](../../prime-bits.md#2-constructing-the-progressions)
with the [Harman prime pools](../../harman.md#2-replacing-the-auxiliary-pools).
For target $z$ take a prime $E\equiv1+2z\bmod2^{d+1}$ and impose
$2^{d+1-j}\mid\varphi(E-j)$ for $1\le j<d$. This gives $A_E(d)=z$.
Place $E-1$ in an interior dyadic subinterval of $(2.2X,2.8X)$
by prescribing a bounded number of leading bits. Such a subinterval
exists uniformly since the interval is of proportional length.
The cost of the shifts is $d^2/2+O(d)$, so $c^2/(2\theta)<b$
ensures (4) in the Harman note with a fixed margin.

Set $k=\lfloor\sqrt s\rfloor$. Reserve two distinct primes
$r_1,r_2\in(k^5,2k^5]$ avoiding $K$ and the deleted odd factors of
exceptional conductors in the prime-center proof. There are
$\gg k^5/\ln k$ candidates and the forbidden counts are $O(s)$
and $k^{o(1)}$. Omit both primes from the slot pools and add
$E\equiv K\bmod r_1 r_2$. The class remains a unit, and each
problematic conductor having an odd factor still has one factor
excluded from the modulus. The additional $O(\ln k)$ modulus bits
fit in the margin. Thus even a single enlarged progression of
modulus $R\le X^{b-\epsilon}$ gives $\gg X/(R\ln X)$ primes by
the same proof. Two distinct odd prime divisors of $E-K$ ensure
evenness. This count allows avoiding any $O(s)$ positions, and
adding fixed terms just changes the target.

## 2. Consecutive companions

Take $\alpha>1/\theta$ with $2/(\alpha c^2)>82/55$. For fixed
$C$ large enough, seek $2.60X<E<2.65X$ satisfying
$$
   2^{C+2}\mid\varphi(E+h)\quad(-C-1\le h<0),\qquad
   2^{h+C+2}\mid\varphi(E+h)\quad(1\le h\le d).
$$
For each request of $t$ bits use a distinct prime
$P_h\equiv1+q_h/2\bmod q_h$ with
$q_h=2^{\lceil16\log_2 d\rceil+t+1}$ and
$q_h^\alpha/(\ln(q_h^\alpha))^2<P_h\le q_h^\alpha$.
The cited Harman bound gives $\gg q_h^{\alpha-1}/\ln q_h$
choices. Set $E\equiv-h\bmod P_h$, a unit class modulo
$Q=\prod P_h$. Then $\ln X/\ln Q\to2/(\alpha c^2)$, the biggest
prime factor is $Q^{o(1)}$, and $\sum_{p\mid Q}1/p=o(1)$.
Use the [rough endpoint sieve](../../rough-endpoint.md#2-a-sieve-in-one-residue-class)
to take $E$ with $v_2(\varphi(E))\le C$. Indeed with $Y=2X$
the subinterval is inside $[5Y/4,7Y/4]$. Restricting the lower
sieve to it only changes its main term by a fixed factor and the
upper losses still hold by inclusion, so one can increase the
fixed $C$ as in the [one-block proof](../../experiments/bounded_pairs/README.md).
The exponent ratio stays in a fixed compact subinterval of
$(82/55,\infty)$ independent of $C$.

The negative shifts force $v_2(A_E(d+1))=v=v_2(\varphi(E))-1$.
The recurrence and positive shifts then give
$$
          v_2(A_{E+j}(d+1))=v+j\qquad(0\le j\le d-v).
$$
Hence $E+m-1-v$ works for all $v+1\le m\le d$ with a zero anchor.
The finitely many earlier midpoints can each use a separate fixed
endpoint by Section 1 at a smaller cutoff without the current
constraint. Also reserve an endpoint with zero label at $d$ in
$(2.45X,2.50X)$ by the triangular CRT below, for an optional
third term. Each of these $O(d)$ fixed endpoints $f$ has odd
$a_{f-K}$ at $O(X/\ln X)$ values of $K$ by
[the parity classification](../../seven.md#1-prime-endpoints-with-even-current-entries).
The total loss is $o(X)$.

## 3. Zero anchors at almost every depth

This part works all the way up to $c<\sqrt{2\theta}$. Take
$\alpha>1/\theta$ with $\alpha c^2/2<1$. On $I=(2.25X,2.35X]$
request $2^{d+1-j}\mid\varphi(E-j)$ for $0\le j<d$, giving
$A_E(d)=0$. Use the pools of Section 2, now disjoint by distinct
exponents. For each assignment $\omega$ write $Q_\omega$ for the
prime product and $T_\omega$ for the integers in $I$ satisfying
$E\equiv j\bmod P_{-j}$. The zero shift is allowed here.
We have $Q_\omega=X^{\alpha c^2/2+o(1)}\le X^{1-\epsilon}$ uniformly.
Sample assignments with probability proportional to $1/Q_\omega$,
then sample uniformly from $T_\omega$. The resulting probability
$\nu$ satisfies
$$
                    \max_E\nu(E)\le X^{-1+c^2/2+o(1)}.
$$
Indeed each point has probability $O(1/(X\sum_\omega Q_\omega^{-1}))$
per occurrence, the sum of inverse moduli is at least
$2^{-d^2/2-O(d\ln d)}$ by the pool counts, and an integer belongs to
at most $(O(\ln X))^d=X^{o(1)}$ assignments by divisor counting.

Let $\nu_0$ be uniform on $I\cap\mathbb Z$. We claim
$\sup_\xi|\widehat\nu(\xi)-\widehat\nu_0(\xi)|\ll L^{-5}$ for
$\widehat\nu(\xi)=\sum_E\nu(E)\exp(2\pi i\xi E)$.
As in [the center proof](../../centers.md#3-locating-large-fourier-coefficients-of-the-centers),
if $|\widehat\nu|>2L^{-5}$ at least $L^{-5}$ of the assignment
weight has progression average exceeding $L^{-5}$ in magnitude.
For each such good assignment the geometric series gives
$\|\xi Q_\omega\|\ll L^5Q_\omega/X$, so $\xi$ is within
$O(L^5/X)$ of a rational of denominator dividing $Q_\omega$.
There is a good assignment allowing every prime individually to be
replaced by another in its pool while retaining goodness. In fact
the largest conditional probability within a pool is
$O((\ln q_h)^3q_h^{1-\alpha})\ll(\ln d)^3d^{-16(\alpha-1)}$
by the pool count and ratio of extreme primes. Summing over the
$d$ slots, fibers having only one good choice therefore have
total good weight $o(L^{-5})$.

For this assignment the rational is unchanged by each good
replacement since the least common multiple of the two moduli
is at most $X^{1-\epsilon+o(1)}$. Its denominator thus divides
every replacement modulus and must be one. Outside
$\|\xi\|\le C_1L^5/X$ for a sufficiently large fixed $C_1$,
both transforms are consequently $O(L^{-5})$. Inside, each
progression average and the uniform integer average differ
from $|I|^{-1}\int_I\exp(2\pi i\xi t)\,dt$ by
$O((1+L^5)X^{-\epsilon})$ with the representative nearest zero.
This proves the claim.

Convolve with the reflection of the indicator of primes $3\bmod4$
in $[X,2X]$. By Parseval the actual mass of endpoints with $E-K$
such a prime differs from the one with $\nu_0$ by a sequence of
squared norm $O(XL^{-10})$. The uniform mass is $\gg1/L$ by the
prime number theorem in the fixed progression. Thus outside
$o(X)$ depths the desired mass is $\gg1/L$, and the point mass
bound gives the stated number of distinct prime anchors.
