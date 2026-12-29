# Exact rotations through a longer block of genuine proper divisors

An initial block of $\asymp\sqrt{m/\ln m}$ slots of the original
comparisons can contribute exactly half a turn at both references,
with small true omissions at many of the same places. This holds for every
legal gap and step. We leave the intervening sum unresolved.

## 1. Statement

Use [Early rotations §1](paired-intact-early-rotation.md#1-notation-and-results),
including its cells $X\le x\le(1+10^{-6})X$, original odd pairing,
$B=\ln m$, $P=m/10$, $H=2\prod_{p\le P}p$, legal gap $F$, step
$h=p_*H$, $N=\lfloor x^{.8}\rfloor$, and $L_0=\min_x L_x$.
In particular
$$
 V(y)=\sum_{\substack{1<d<y,\ d\mid y\\ (y/d,H)=1}}\varphi(d),
 \qquad Z_j(t)=\sum_{l=1}^j 2^{-l}\Delta_F V(t+l),\qquad
 P^j_{r,i}(t)=\Delta_h\big(Z_j(t+2rh)-Z_j(t+ih)\big).
$$
Here $i=0,1$ and $N\le r<2N$. Write $\rho=\exp(-1/(8\ln2))$.

**Theorem.** Fix $0<\epsilon<1/10$. For suitable $c,\delta>0$ put
$$
 K=\lfloor c\sqrt{m/B}\rfloor,\quad w=\lfloor\delta\sqrt B\rfloor,
 \quad J_0=L_0-w,\quad D=\exp(B^{1/5}).
$$
In every sufficiently late cell, prescribe any legal gap, any
legal step and any set of at most $D$ rows occurring in the cell.
There are common integers $1\le k\le B^{.45}$ and odd $b$, and
at least $X^{1-\epsilon}$ centers $u\in[2.58X,2.61X]$ with the
following properties throughout the cell.

For each center, on all but $N m^{-1+o(1)}$ rows, simultaneously at
$$
     t=u+ah-s,\qquad a=-1,-2r,-2r-1,\qquad 0\le s\le w,
$$
one has, for $1\le j\le K$,
$$
   P^j_{r,i}(t)\equiv
     \mathbf1_{j\ge k+s}\,\theta_{a,i,s}\pmod1,\qquad
   \theta_{a,i,s}=\frac b{2^{s+1}}
   \begin{cases}
         (-1)^i & a=-1,\\
         1 & a=-2r,\\
         -1 & a=-2r-1.
   \end{cases}                                                 \tag{1}
$$
At least $(\rho-\epsilon)N$ rows satisfy (1) and
$$
    |Z_j(t+vh)-Z_\infty(t+vh)|\le e^{-w}
           \qquad(j\ge J_0,\ v=0,1,2,2r,2r+1)                 \tag{2}
$$
for every $s$ at $a=-1$. At least $(\rho^3-\epsilon)N$ satisfy
both at all three placements. **Every prescribed row** satisfies
both at all three placements whenever it is present.

Compared with Theorem B of Early rotations the rotation word $b$
is obtained in the proof, and a small proportion of rows may miss
the exact prefix. The [gain bounds (5) and (6) there](paired-intact-early-rotation.md#2-consequences-for-the-intact-comparison)
apply directly with this longer $K$, using (1)–(2). Also at $t=u-h$,
if $g_i^{>K}$ denotes the gain after subtracting $P^K_{r,i}$ from
both actual and complete angles, then
$$
                     g_i(t)+g_i^{>K}(t)=2\rho+o(1).
$$
Indeed the omitted angle stays fixed and the actual cosines cancel
on the good rows. Use the [true omission mean](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation).
These statements allow exact compensation by the middle.

## 2. Congruences at the inactive slots

Let $\mathcal P$ be the primes in $(P/2,P]$. At most one $|j|\le K$
has $F+j$ divisible by more than half of $\mathcal P$ since $2K<P/2$.
Put $\sigma=-1$ if this exceptional offset exists and is positive,
and $\sigma=1$ otherwise. For $F'=\sigma F$ the exceptional offset
$j_*$ is now nonpositive whenever present. Put $f=(1-\sigma)F/2$.
We seek
$$
       n\in[2.585X,2.605X]+f,\qquad u=n-f-k,
                      \qquad k=1+v_2(\varphi(n)).
$$
The two sides at binary slot $l$ are the sites
$$
       n+dh+\nu F'+j,\qquad \nu=0,1,\quad
       d\in\{a,a+1,a+2,a+2r,a+2r+1\},\qquad j=l-k-s .
$$
Orientation only chooses the side containing $n$. We retain the
original sign of $\Delta_F$.

Reserve $j=0$ on side 0 and $j=j_*$ on side 1 if present. At every
other offset $|j|\le K$ on either side assign $K$ fresh primes from
$\mathcal P$ avoiding all divisors of $\nu F'+j$. Require each to
divide $n+\nu F'+j$. These are reduced classes for $n$ and force
$2^K$ to divide the totient at every translate $dh$. This is possible
greedily as $(4K+2)K<\#\mathcal P/2$ for small $c$. The modulus has
logarithm at most $(4c^2+o(1))m$.

Include at least one prescribed row, adding one if necessary. At
every reserved site for those rows except $n$ itself require
divisibility by $\lceil B^{.45}\rceil+w$ fresh primes in
$[m^5,2m^5]$. Avoid the prime factors of the site's difference from
$n$, which is nonzero by legality. There is ample supply by the
prime number theorem since each difference has logarithm $O(m)$.
This adds $O(D B^{3/2})=o(m)$ to the logarithmic cost.
Taking $4c^2<\min(1/50,\epsilon\ln 2/8)$, we have a reduced class
modulo an odd $M_0\le X^{\epsilon/4}$.

## 3. Selecting the central valuation

Write $z=X^{1/D^2}$, $T_0=.02X/M_0+O(1)$ for the progression
length. Require $p\nmid n$ at every $p\le z$. Also allow up to
$O(D\sqrt B)$ extra forbidden classes per prime at $P<p<m^2$ with
total extra reciprocal mass $O(D)$. These primes are outside $M_0$.
Write $\mathfrak S$ for the product of the survival fractions on
the progression. Then $\mathfrak S\ge e^{-O(D)}/\ln z$ and the
survivor count is $(1+o(1))T_0\mathfrak S$. A further class at a
prime $P<q\le\sqrt{T_0}$ outside $M_0$ has probability $O(1/q)$.
Indeed use the odd and even inclusion-exclusion bounds at orders
near $D^{3/2}$, omitting $q$ for the upper bound in the last claim.
The reciprocal tails are $\le\exp(-D^{3/2})$ by total mass $O(D)$,
and rounding costs $(z m)^{O(D^{3/2})}=X^{o(1)}$.

Almost all survivors have $k\le B^{.45}$. First the expected number
of prime divisors from $z$ to $\sqrt{T_0}$ is $O(\ln D)$ by the
conditional bound and Mertens' theorem. There are at most two
larger prime factors. Thus almost all survivors have
$\le B^{.22}$ distinct prime factors. Put
$\Lambda=2^{\lceil10\log_2 D\rceil}$. Among the smaller prime
divisors the probability of any $p\equiv1\pmod\Lambda$ is
$O(D^4/\Lambda)$. Indeed in each dyadic interval $[Y,2Y]$,
$Y\ge z$, sieve integers in this class by odd primes through
$X^{1/D^4}$, leaving $\ll YD^4/(\Lambda\ln X)$ candidates.
The same truncation orders work since rounding is $o(\sqrt z)$.
Sum reciprocal weights over $O(m)$ intervals.

For a larger such prime write $n=l p$, $l\le3X/\sqrt{T_0}$.
The integer $l$ is free of primes through $z$ and the variable
$p$ lies in one class modulo $M_0\Lambda$. Sieve $p$ by the
conditions on $lp$ through $z$, including the extra classes.
The same survival product applies up to a factor two for the
prime 2, since $l$ is invertible at all these primes. This gives
$$
                \ll T_0\mathfrak S/(l\Lambda)+X^{o(1)}
$$
candidates per $l$. Sum using
$\sum_l1/l\le\prod_{z<p\le3X}(1-1/p)^{-1}\ll D^2$ on this set.
The errors sum to $o(T_0\mathfrak S)$. Thus for almost all survivors
$k\le1+B^{.22}\log_2\Lambda\le B^{.45}$ by the totient formula
for odd $n$.

## 4. The rows and signs

For the fixed indices $d=-1,0,1$ and on the prescribed rows the
reserved totients other than at $n$ already have valuation at least
$k+w$. For each remaining variable index $d=\pm2r+O(1)$ count the
distinct prime factors of a reserved argument in
$m^5<p\le N^{1/B^2}$. If their number is $v$, then
$$
          \mathbb E_r B^{-v}
            \le\prod_p(1-(1-1/B)/p)+o(m^{-10})=m^{-1+o(1)}.
$$
Each prime gives one row class since $p\nmid2h$. Apply Bonferroni
through even order near $100B$ to hits independently retained with
probability $1-1/B$. The reciprocal mass is $B-O(\ln B)$ and the
normalized rounding cost is $N^{-1+o(1)}$. As $B^{k+w}=m^{o(1)}$,
the required valuation fails on at most $N m^{-1+o(1)}$ rows.
Here the orientation matters since the slot of the second reserved
site never exceeds $k+s$.

By [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation)
$V(y)+\varphi(y)$ is affine along the step, hence disappears in
the comparison at each slot. Every totient except at $n$ vanishes
modulo the slot denominator by the preceding bounds. The signs of
the central term give precisely (1) with
$b=-\sigma\varphi(n)/2^{k-1}\bmod 2^{w+1}$.

## 5. True terminal tails

Put $W_l=X2^{-J_0-l}$ and $Y_l=e^{3w}W_l$. For the prescribed
rows on all placements impose
$$
       p\nmid n+dh+\nu F'+J_0+l-v,\qquad
       P<p\le Y_l,\quad l\ge1,\quad 1\le v\le B^{.45}+w .     \tag{3}
$$
Since $\ln(Y_1/P)=O(\sqrt B)$ there are just $O(\sqrt B)$
distinct offsets $l-v$ per vertex. The total reciprocal cost is
$O(D\sqrt B\sum_{P<p\le Y_1}1/p)=O(D)$ by partial summation, so
§3 applies.

For a vertex and fixed $v$ bound every tail after $j\ge J_0$ by
the whole nonnegative tail after $J_0$. Use
$0\le V(y)\le y\sum_{p>P,p\mid y}1/p$. The part $l>3m$ is
negligible, and primes above $m^4$ cost $O(W_1 m/m^4)$.
Primes between $P$ and $m^4$ are outside $M_0$. Among survivors
the remaining expectation is
$$
      \ll\sum_l W_l\sum_{p>\max(P,Y_l)}p^{-2}
      \ll\sum_l\frac{W_l}{B\max(P,Y_l)}
      \ll e^{-3w}/\sqrt B .                                 \tag{4}
$$
Summing over $O(D\sqrt B)$ choices still gives $o(e^{-w})$.
Markov gives (2) on all prescribed rows simultaneously for almost
all survivors. Restrict also to the valuation bound and pigeonhole
over the $X^{o(1)}$ pairs $k,b$. This leaves $\ge X^{1-\epsilon}$
centers. In particular the fixed vertices $d=-1,0,1$ satisfy
the tail estimate at all those centers.

Finally vary the row at any such center, imposing (3) at the
variable vertices with $k\le v\le k+w$. There are four such
vertices at $a=-1$, twelve for all placements together. Each prime
is below $m^2$ and so $p\nmid2h$. With
$C=1/4+(3+\ln2)\delta$, the reciprocal cost per vertex is at most
$$
 \sum_{P<p\le Y_1}
       \frac{1+w+\ln(Y_1/p)/\ln2}{p}
       =\delta C+\frac{C^2}{2\ln2}+o(1).
$$
This follows by partial summation from the prime number theorem
since $\ln(Y_1/P)=C\sqrt B+O(1)$ and $\ln P\sim B$. The sum
of squares of the excluded fractions is $o(1)$. Thus by the
same inclusion-exclusion argument on the row interval the surviving
proportions exceed $\rho-\epsilon/2$ and $\rho^3-\epsilon/2$ for
sufficiently small fixed $\delta$. A further row class at a prime
$P<q\le m^4$ other than $p_*$ again costs $O(1/q)$ conditionally.
The step prime contributes $O(W_1/p_*)$ deterministically.
Consequently (4) and Markov give (2) after deleting $o(N)$ rows,
also removing the exceptions in §4. These counts apply to each
scale with the same centers and cuts, as required.
