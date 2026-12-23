# The larger odd weight on the odd endpoint

In the [gap-one scan](experiments/adjacent/odd_weights/README.md)
every minimum-height winner in the free test put $+w$ on the
odd endpoint and $-(w-2)$ on the even one. In nine cases the
odd endpoint was later. In six it was earlier. We can reproduce
all fifteen triples of weights, orientation and precision infinitely
often, with a weaker real error estimate.

Write $a_i=\varphi(i)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$,
$A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod 2^m$.
Take $p$ prime and let $t=bp$ be the later endpoint. Write
$i$ for the odd member of $\{t-1,t\}$ and $f$ for the even one.
Here are the exact ranges of odd $w\ge3$ for which
$w s_i-(w-2)s_f=o(t)$ is possible along a sequence of such primes.

| Later endpoint | Positive position | Allowed odd $w$ |
|---|---|---|
| $p$ | later | $3,5,7$ |
| $3p$ | later | $3\le w\le69$ |
| $6p$ | earlier | $w\ge7$ |

The first row is the [prime endpoint theorem](prime-odd.md).
For each fixed $w$ in either of the last two rows, take
$d=\lfloor c\sqrt{\ln X}\rfloor$ with $c>0$ sufficiently small.
For every sufficiently large $X$, any prescribed $2\le m\le d$
and either strict sign, at least $X^{0.99}$ primes with
$2.45X\le t\le2.65X$ satisfy
$$
 \begin{aligned}
  w A_m(i)-(w-2)A_m(f)&\equiv2^{m-1}\pmod{2^m},\\
          0<|w s_i-(w-2)s_f|&\le t2^{-d}
 \end{aligned}                                                 \tag{1}
$$
with the given sign. We can put the **positive** current entry
at a prime $3\bmod4$ with the other current half-totient even.
For $3p$ take $t-K$ prime $11\bmod20$. For $6p$ take $t-1-K$
prime $3\bmod4$ so $4\mid t-K$. The prime number theorem in
fixed progressions gives $\gg X/\ln X$ choices of $K\in[X,1.05X]$
in each case. These are legal adjacent positions and both weights
are odd, so the current pairing is odd.

Every free winner in the scan has $m\ge2$ and falls in the
second or third range. We reproduce the coefficients and order
of the positions, without restricting the numerical winners
themselves to be multiples of three. We do **not** recover
their error $<2^m/\log_2 X$. For instance the winner at
$X=2^{25}$ has $+11,-9$ on the later and earlier positions
respectively, $m=5$, and normalized error below $0.008102$.
The upper bound in (1) still grows with $X$ at fixed $m$.

## 1. Computing the two thresholds

Put $V=2s_t/t$ and $F=\varphi(t)/t=(\varphi(b)/b)(1-1/p)$.
By $2s_{t-1}=s_t+a_t$,
$$
 \frac4t\bigl(w s_i-(w-2)s_f\bigr)=
 \begin{cases}
   (w+2)V-(w-2)F & (b=3),\\
   (4-w)V+wF     & (b=6).
 \end{cases}                                                  \tag{2}
$$
For $b=6,w=3$ this is bounded away from zero. Otherwise the
required limiting target for $V$ is
$$
       \rho=\frac{2(w-2)}{3(w+2)}\quad (b=3),
       \qquad \rho=\frac{w}{3(w-4)}\quad (b=6).
$$

Take $Q=2\cdot3\cdot5\cdot7\cdot11\cdot13=30030$. For each
unit class $u\bmod Q$ compute
$$
 Z_b(u)=\sum_{j=1}^{12}2^{-j}
         \prod_{\substack{r\mid Q,\ r\ {\rm prime}\\
                           r\mid bu+j}}(1-1/r).
$$
Let $C_b=\max_u Z_b(u)$. The
[integer calculation](experiments/adjacent/odd_weights/prime_ranges.py)
sums in units of $1/(2^{12}Q)$ over all $5760$ unit classes.

| $b$ | Maximizing $u$ | $2^{12}Q C_b$ |
|---:|---:|---:|
| 3 | 20809 | 77415670 |
| 6 | 24191 | 96048300 |

Dropping factors beyond 13 can only increase the products.
Bounding the remaining shifts by a geometric sum and accounting
for the factor $(t+j)/t$ gives
$V\le C_b+2^{-12}+2/t$. The strict comparisons are
$$
 \frac{2\cdot67}{3\cdot71}<C_3<C_3+2^{-12}
           <\frac{2\cdot69}{3\cdot73},\qquad
                     \frac79<C_6 .
$$
Thus $w=69$ in the second row has target below $C_3$ and
$w\ge71$ has target strictly above the upper bound in the limit.
For the third row $w=5$ would require $5/3$, impossible, and
all $w\ge7$ have target at most $7/9$. It remains to show that
every target in $(0,C_b)$ can be attained with the required
local precision.

## 2. Reaching the targets and forcing the labels

Apply the [prime endpoint construction](prime-odd.md#2-including-the-prime-in-the-joint-law)
with a single coordinate $bp$ and scale $X/b$. At each odd prime
$r\nmid b$ multiplication by $b$ permutes the nonzero residues.
At $r\mid b$ the argument $bp+j$ is divisible by $r$ exactly
when $r\mid j$. The factor at two is deterministic as well.
Thus the same proof works with independent uniform nonzero
residues $U_r\bmod r$ and the scalar model
$$
         Z=\sum_{j\ge1}2^{-j}
               \prod_{r:\,bU_r=-j\bmod r}(1-1/r).
$$
In detail, prescribe $p\equiv1+2^{m-1}\bmod 2^d$ and
$bp\equiv j\bmod r_j$ for $1\le j\le d$ with the large
auxiliary primes $r_j\equiv1\bmod 2^{d+1}$ from that construction.
This gives $A_d(t-1)=0$ and
$a_t=\varphi(b)a_p=p-1\equiv2^{m-1}\bmod2^m$.
Either odd coefficient on $t$ yields (1). The progression
estimate is unchanged since all $r_j$ are coprime to $b$.
In the characteristic function argument omit the fixed primes
dividing $2b$ from the record group. At the other primes the
reduced residues for hits are $-j/b$ and the marking step has
only one coordinate. This yields the same integrable decay
through frequency $2^{2d}$, and decay for the model at all
frequencies, also under the finite modifications used below.

The event that the first twelve terms of $Z$ have sum greater
than $\rho$ has positive probability. Choose the maximizing
class through 13. At every prime $r\ge17$ through a large fixed
cutoff, choose a nonzero residue avoiding all twelve shifts.
This is possible since $r-1>12$. The remaining expected loss
tends to zero as the cutoff increases, by the convergent sum
of $1/(r(r-1))$.

Choose a fixed $J\ge12$ with $2^{-J}<\rho$. Placing one common
multiplier $z\in[0,1]$ on the first $J$ products now moves the
sum linearly from below to above $\rho$ on this event. As in
[the positive density argument](prime-odd.md#3-simultaneous-positivity),
averaging over $z$ yields a fixed interior multiplier giving
positive density at $\rho$. Realize it separately at each of
the $J$ shifts by prescribing hits in disjoint intervals of
large primes, using $U_r=-j/b\bmod r$. The intervals have
bounded total reciprocal sum. The uniform characteristic function
bound gives convergence of densities and hence positive density
for the original law at $\rho$.

Finally use the [shrinking box estimate](doubling.md#5-shrinking-the-box)
on the required side of $\rho$, with distances between
$2^{-d}/(2(w+2))$ and $2^{-d}/(w+2)$. For $b=6$ the sign in
(2) is reversed. The correction from $1/p$ is $o(2^{-d})$,
and the count $\gg 2^{-d}(X/b)^{399/400}/\ln X$ exceeds
$X^{0.99}$ for large $X$, proving (1).

## 3. A separate proof for fixed weights and precision

For the fifteen experimental triples one can bypass all growing
frequency estimates if one only asks for $o(t)$ error. We give
the proof because it isolates the role of multiplicativity.

Fix $w,m$ as in either of the last two rows and take any open
interval $(a,b')$ contained in $(0,C_b)$. We show that $V$ lies
there with the midpoint at $m$ on a positive proportion of the
primes under consideration. The proportion can depend on this
interval. Taking intervals converging to the target from either
side gives the assertion by a diagonal choice.

Pick an interior target $z$ and a margin $\epsilon>0$ such
that $[z-5\epsilon,z+5\epsilon]\subset(a,b')$.
Choose $J\ge12$ with $2^{-J}<\epsilon$.
Fix $p$ in the maximizing class modulo $Q$ and impose the same
power-of-two condition as in Section 2 at $d=m$. These are
compatible because the factor of two in $Q$ just requires oddness.
Through a fixed large $Y>2(J+m+13)$ choose the remaining
residues avoiding the first twelve shifts. The resulting weighted
sum over the first $J$ shifts with Euler factors through $Y$ is
$W\ge C_b$.

For each $1\le j\le J$ separately take a disjoint interval of
primes above $Y$ with product of $1-1/r$ within $\epsilon$
of $z/W$. This is possible by divergence of the reciprocal
prime sum and $1/Y<\epsilon$. Prescribe $bp\equiv-j\bmod r$
there. Each such prime hits only its designated shift among
the first $J$. Next take $m$ other primes above $Y$ with
$r_j\equiv1\bmod2^{m+1}$ and impose $bp\equiv j\bmod r_j$,
$1\le j\le m$. These hit no future shift up to $J$ and force
the required zero past label. Multiplicativity now gives the
midpoint and puts the weighted sum through shift $J$ with
all prescribed factors within $\epsilon$ of $z$.

All congruences together give a fixed reduced class modulo
some $D$. On primes in this class in the desired interval,
unprescribed factors above $Y$ decrease the truncated weighted
sum by $O(1/Y)+o(1)$ on average with an absolute implied constant.
Indeed for $Y<r\le X^{1/3}$, $r\nmid D$, the conditional
proportion hitting any one shift is $O(1/(r-1))$ by
[Brun–Titchmarsh](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
at modulus $Dr$ and the prime number theorem at the fixed
modulus $D$. Here $X$ tends to infinity after $D$ is fixed.
Sum with weight $1/r$. Primes above $X^{1/3}$ cost
$O(X^{-1/3}\ln X)$ per shift simply by counting prime divisors.
Taking $Y$ large enough at the outset gives loss below
$\epsilon$ on at least half of the class. The geometric tail
and the $O(1/t)$ correction from linear numerators leave $V$
inside $(a,b')$, as claimed.
