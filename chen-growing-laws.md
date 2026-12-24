# One comparison with a growing range of prime dilations

The [near-full comparison](near-full.md) distinguishes imposing a
growing list of prime identities separately at each scale from imposing
identities on one sequence. Here is one sequence on which **every
fixed coprime prime-power dilation holds eventually**. It has a dyadic
binary sum, gives the true low bits through nearly full precision and
preserves the strict edges used in [the common-depth test](chen-one-depth.md).
For each small prime the only exceptions permitted to the full prime
law occur very far up that prime's powers. Removing the exception at
just one prime restores rigidity.

## 1. The estimates

Fix
$$
  0<\alpha<1/3,\qquad 0<\beta<1-\alpha,\qquad
  \max(3\alpha,\alpha+\beta)<\gamma<1.
$$
Write $L_n=\ln n$. There exists a positive integer function $f$
agreeing with $\varphi$ at all prime powers and up to any prescribed
finite cutoff, with $\varphi(n)\le f(n)\le n$ everywhere and
$$
          S_f=\sum_{n\ge1}2^{-n}f(n)\quad\text{dyadic},
              \qquad S_f>S_\varphi.
$$
At every large $n$ we have
$$
 \begin{split}
 0\le f(n)-\varphi(n)&\le n\exp(-L_n^\gamma),\\
 f(n)&\equiv\varphi(n)\pmod{2^{\lfloor\log_2 n-C L_n^\gamma\rfloor}},
 \\
 f(n)&\equiv\varphi(n)\pmod{\operatorname{lcm}(1,\ldots,
                                            \lfloor L_n^\gamma\rfloor)}
 \end{split}                                                   \tag{1}
$$
for an absolute constant $C$. The number of changes in $[X,2X]$
is $O(X\ln\ln X/(\ln X)^\gamma)$. Every change requires a prime
factor of $n$ between $3L_n^\alpha$ and $12L_n^\alpha$.

The prime identity
$$
          f(pn)=(p-1+\mathbf1_{p\mid n})f(n)                    \tag{2}
$$
holds for every prime $p\le L_n^\alpha$ satisfying
$$
             p^{v_p(n)+1}\le \exp(L_n^\beta).                  \tag{3}
$$
In particular it holds whenever $p\nmid n$ in that range for large
$n$. For any fixed positive $t$, $f(tn)=\varphi(t)f(n)$ eventually
for $(t,n)=1$. At all but
$O(X\exp(-\tfrac12(\ln X)^\beta))$ inputs in $[X,2X]$ the prime
identity holds simultaneously for every $p\le L_n^\alpha$.
Indeed a failure of (3) requires a divisor $p^a$ of $n$ exceeding
$\exp((\ln X)^\beta)/(\ln(2X))^\alpha$. For each prime count
multiples of the least such power, then sum over primes.

These are identities with the true factors $\varphi(t)$. Full
multiplicativity of $f$ is not asserted. The first congruence of
(1) preserves valuations below the displayed precision. It need
not preserve larger valuations. In fact, up to $X$ at most $X^{o(1)}$
valuations can differ. Here is an elementary check. For
$n\in[X,2X]$ such a discrepancy implies that the odd part of
$\varphi(n)$ is at most $\exp(O((\ln X)^\gamma))=U$, by (1).
The odd part of $n/\operatorname{rad}(n)$ has at most $U$ choices,
and $v_2(n)$ has $O(\ln X)$ choices. Write the distinct odd
primes of $n$ as $1+2^e b$ with $b$ odd, so $\prod b\le U$.
Those with $b=1$ have $e$ a power of two by factorization, giving
$O(\ln\ln X)$ possible primes. For $b>1$ there are $O(\ln U)$
slots, with $O(\ln X)$ choices of $e$ per slot and $O(U^2)$
ordered lists of the $b$'s in total. For the last estimate sum
$U^2/\prod b^2$ over all lists, using $\sum_{b\ge3}b^{-2}<1$.
The total cost $\exp(O((\ln X)^\gamma\ln\ln X))$ suffices on
summing over dyadic ranges.

## 2. Finite sets of copies at each root

At each sufficiently large integer $x$ take a prime $q$ in
$(5L_x^\alpha,10L_x^\alpha)$. By
[Iwaniec's bound, as recorded by Hagedorn in (1.1)](https://hagedorn.pages.tcnj.edu/files/2022/08/Jacobsthal.pdf#page=2)
and $\pi(q)\ll q/\ln q$, every interval of $O(q^2)$ consecutive
integers, with a sufficiently large implied constant, contains a
number coprime to all primes through $q$. Apply this to the quotients
of multiples of $q$ starting at $x$, as in
[the uniform gap argument](comparison.md#uniform-gaps).
We obtain an integer
$$
     r\in[x,x+O(L_x^{3\alpha})],\qquad
     r=qv,\qquad v>1,\quad p\mid v\implies p>q
$$
where $p$ denotes primes. In particular the least prime of $r$
is between $4L_r^\alpha$ and $11L_r^\alpha$. Start sufficiently
late and after each such root $r$ restart at
$x=r+\lceil L_r^\gamma\rceil$. Successive gaps are
$(1+o(1))L_r^\gamma$.

Freeze a separate finite list for each root. Use all copies $rt$
where each prime power $p^a\Vert t$ satisfies
$$
            p\le 2L_r^\alpha,\qquad p^a\le\exp(2L_r^\beta).
$$
Include $t=1$. We have $(r,t)=1$ and
$\ln t\ll L_r^{\alpha+\beta}=o(L_r^\gamma)$ uniformly. Thus
for $n=rt$ its prime factors through $3L_n^\alpha$, taken with
multiplicity, recover $t$ exactly. In particular no copy belongs
to two roots. Also the prime $q\mid r$ is in the asserted
range for $n$. In $[X,2X]$ the copies have
$t\le\exp(O((\ln X)^{\alpha+\beta}))$ and all their primes
at most $2(\ln(2X))^\alpha$. For each such $t$ the root count
is $O(X/(t(\ln X)^\gamma))$ by spacing. Summation using
$\prod_{p\le 2(\ln(2X))^\alpha}(1-1/p)^{-1}\ll\ln\ln X$
gives the claimed count.

A change $b_r$ at $r$ is copied as $\varphi(t)b_r$ at $rt$.
For (2) under (3), if $n=rt$ is a copy then $p$ is below every
prime of $r$ and $tp$ still meets both frozen bounds, since
$L_n=(1+o(1))L_r$. Conversely if $pn$ is a copy, $p$ is
again below every prime of its root, so division by $p$ stays
in the same list. Thus the changes satisfy (2) identically
and the true coefficients do as well. All copies are divisible
by at least two distinct primes.

## 3. Making the sum dyadic

Set
$$
 H_r=2^{\lfloor\log_2 r-12 L_r^\gamma\rfloor}
       \operatorname{lcm}(1,\ldots,\lceil 2 L_r^\gamma\rceil),
 \qquad w_r=H_r\sum_{t\text{ in the list}}\varphi(t)2^{-rt}.
$$
As $\varphi(t)\le t$, we have
$H_r2^{-r}\le w_r\le 2H_r2^{-r}$. By the prime number theorem
the log of the lcm is $(2+o(1))L_r^\gamma$.
Take any dyadic $D$ strictly between $S_\varphi$ and
$S_\varphi+w_{r_1}$, with $r_1$ the first root. At each root
decrease the remaining difference to $D$ by the largest
nonnegative integer multiple $c_rw_r$ strictly below it.
The remainder is positive and at most $w_r\to0$, so there are
infinitely many nonzero changes. Put $b_r=c_r H_r$
in the copying rule. The sum is then precisely $D$.

For successive roots $r,r'$ the remainder bound gives
$$
       b_{r'}\le 2^{1+r'-r}H_r\le r'\exp(-4L_{r'}^\gamma)
$$
eventually, since $11\ln2-2>4$. The first change is zero.
Because $r'-\varphi(r')\ge r'/q'$ for its distinguished prime
$q'$, the changes preserve the upper bound $f(n)\le n$ on all
copies. On a copy $n=rt$, use $\ln t=o(L_r^\gamma)$ to get
(1), for example with $C=14$, increasing the initial cutoff as
needed. This finishes the construction.

## 4. Consequences for the strict pairs

Write $a_i^f=f(i)/2$ for $i\ge3$, $P_2^f=0$,
$P_i^f=2P_{i-1}^f+a_i^f$ and
$T_i^f=\sum_{j\ge0}2^{-1-j}a_{i+j}^f$.
Choose the original edges of
[the common-depth test](chen-one-depth.md#2-a-distribution-and-a-sparse-sample)
at scale $X$, and put $L=\ln X$, $B=\ln L$.
Each of $n,v,n+1,v+1$ is unchanged. Indeed their only possible
prime factors below $L^{100}$ are two and the extra prime in
$(B^{20},2B^{20})$, by
[the multiplier construction](chen-fixed-walk.md#1-setup).
Neither is in $[3L_i^\alpha,12L_i^\alpha]$ at these indices.
All half-totient parities everywhere are unchanged by (1)
and the initial cutoff.

For each $i\in[2X,3X]$ we have
$$
   P_{i-1}^f\equiv P_{i-1}\pmod{2^{\lfloor\log_2 X-16L^\gamma\rfloor}},
   \qquad |T_i^f-T_i|\ll X\exp(-L^\gamma).
$$
For the first assertion only the last $O(L)$ terms matter,
and for the second we apply (1) up to $4X$ and then the
linear size bound. Thus the prefix differences still vanish
modulo $2^{R_0}$ for $R_0=\lfloor2B-B^{4/5}\rfloor$.
The actual increment and two-term equality are unchanged, and
the real lower bound $|T_n-T_v|>X/(4L)$ ensures the modified
difference is nonzero for large $X$.

Since $S_f$ is dyadic, $T_i^f$ is an integer eventually and
$$
              P_{i-1}^f+T_i^f=2^{i-2}(S_f-3/4)
$$
is divisible by $2^{\lfloor i/2\rfloor}$ eventually. Thus the
modified entering level is $1+v_2(T_n^f-T_v^f)\le\log_2 X+O(1)$.
The same physical positions exhibit a visible strict drop with
exact recovery, and every translated observation late enough
has integral tail difference. Whenever the prefix difference is
even, the difference of tails is an **even integer**. At any
visible split of level $m$ with $m\le\lfloor\min(n,v)/2\rfloor$,
the normalized absolute error $|T_n^f-T_v^f|/2^m$ is at least
$1/2$. These conclusions hold on the same list at all large
scales. They do not identify the true entering level with the
modified one above the precision of (1).

## 5. Why an exponent restriction matters

Suppose $f$ agrees with $\varphi$ on prime powers and satisfies
the coprime identity $f(tn)=\varphi(t)f(n)$ eventually for each
fixed prime power $t$. If (2) holds at even one fixed prime $p$
for **every** sufficiently large $n$, then $f=\varphi$ eventually.
Indeed take any such $n=p^a m$ with $p\nmid m$, and multiply it
by $p^j$ for large $j$. Iterating (2) preserves $f(n)/\varphi(n)$.
On the other hand, at $p^{a+j}m$ remove all the distinct
prime-power components of the fixed $m$ one after another by
the eventual coprime identities. Each remaining argument is
at least $p^{a+j}$, so a sufficiently large $j$ works throughout.
This leaves the ratio at a prime power, which is one.

The comparison therefore has infinitely many exceptions to (2)
at **every** fixed prime despite the sparse bound in Section 1.
This is a limitation on arguments using the indicated growing
range of dilation identities. It gives no exception to the full
identities for the actual totients.

## 6. Opposite roundings on the very same lists

Fix once and for all any choice of the original lists in
[the common-depth test](chen-one-depth.md#2-a-distribution-and-a-sparse-sample),
one at each sufficiently large integer scale.
There is another function $f'$ satisfying all the same arithmetic
and size estimates of Section 1 whose binary sum is irrational.
Both functions preserve the original sites, strict drops and
recoveries as in Section 4. For $f'$ the following hold for some
absolute $\xi>0$ at **every sufficiently large integer scale**.

* At least $X^\xi$ of the original pairs give a difference of tails
  within $X^{-\xi}$ of an odd integer, with even prefix difference.
* For every integer $M\equiv1\pmod4$ in $[2.74X,2.80X]$,
  at least $X^\xi$ distinct gaps $g$ of the list do the same at
  $M+g,M$. The physical positions and common depth
  $M-1-u$ are as in that test.

Indeed Section 3 works for **every** target $D$ in that open
interval. We show these assertions for almost every $D$.
Use uniform binary digits of $\theta=D-3/4\bmod1$ for the
proof on the unit interval, since all the conditions on the
phase below are periodic of period one. Full measure then
applies on the required interval too.

First the entering level of each original pair is visible.
Put $m_*=\lceil6\log_2 X\rceil$. If the entering prefix
difference for $f'$ vanishes modulo $2^{m_*}$, then
$$
 \big\|(2^{n-2-m_*}-2^{v-2-m_*})\theta\big\|\le 2X2^{-m_*}
$$
by the identity in Section 4 and the linear bound. The multiplier
is a nonzero integer. The probability for any $2X\le v<n\le3X$
at this scale is $O(X^3 2^{-m_*})$ by a union bound, summable
over $X$. Thus almost surely each original pair has entering
level at most $m_*$ eventually. All the other claims of Section 4
about preservation of the strict drop and recovery used only
(1) and exact agreement at the four sites.

Write $K$ for the fixed convolution order of the common-depth test.
Take $0<\xi<\min(.01,1/(10K))$ and $b=\lceil2\xi\log_2 X\rceil$.
For two sites $i>j$ with even prefix difference the desired odd
rounding follows from
$$
       \big\|(2^{i-3}-2^{j-3})\theta-1/2\big\|\le X^{-\xi}/2.
$$
A sufficient condition is that the first $b$ fractional bits
of $2^{i-3}\theta$ and $2^{j-3}\theta$ agree except for the first
bit, which must be opposite. This gives error at most $2^{-b}$
on the circle. On disjoint digit windows this event costs exactly
$2^{-b}$ in probability, even with one window already given.

Each original pair has even prefix difference, and the two
sites are farther apart than $b$ by the individual gap lower
bound. Since all original sites are disjoint, greedy selection
leaves $\gg X^{.05}/b$ pairs with all digit windows disjoint.
The matches are independent on this selection. For the translated
pairs first keep only $g\equiv0\pmod4$. These have total mass
$\gg1$ by (2) of the common-depth test. Also
$\mu(g)^{2K}\le C/N$, by retaining the term $Kg$ in the
convolution energy, where $N=\lfloor X/(\ln\ln X)^{20}\rfloor$.
So there are $\gg N^{1/(2K)}$ distinct such gaps. Greedily
select $\gg N^{1/(2K)}/b$ at mutual distance at least $b$.
At each indicated $M$ the two prefixes end at large multiples
of four, so both half-totients there are even. The separated
windows for $M+g$ are independent given that at $M$.

In each experiment the expected number of matches exceeds
$X^{2\xi}$ eventually. The elementary binomial lower-tail bound
gives failure probability $O(\exp(-cX^{2\xi}))$ for obtaining
$X^\xi$ matches. This is summable even after the union over $M$.
Borel–Cantelli proves both statements. These two outcomes concern
modified coefficients. The actual odd roundings of the original
totients remain open.

## 7. Persistence of the zero cycle

For the dyadic function in Section 3 even the
[physical cycles](chen-odd-chain.md#6-closing-the-chain-with-a-further-strict-return)
can be retained, with zero [cycle integer](chen-odd-chain.md#7-an-integer-calculated-around-the-cycle)
at every sufficiently large scale. Here retain the same centers,
physical positions and depths, and compute the new integer using
the new rounded values. The levels can change above the precision
in (1).

In fact, in the cycle sample the extra prime has size
$B^a$ for a fixed $a$, still smaller than $L^\alpha$ eventually.
All remaining odd prime factors of the centers and their
successors exceed $L^{100}$. This also holds for the closing
pair by the [short interval construction](chen-interval.md#4-the-shortened-collision-count),
which needs no extra prime. Thus all two-term weighted
identities and increments persist. The links have the strict
drop by Section 4. The closing edge has a prescribed lower
bound $\gg B^2/\ln B$ on its entering level and a strictly
smaller middle level than that prescribed cutoff. Both the
prefix congruence at the cutoff and the middle increment
persist. Its real difference was at least
$X\exp(-O(B^2/\ln B))$ in magnitude, so the bound on
the change from Section 4 again guarantees a nonzero
difference. Dyadicity now gives visibility, even integral
roundings and $D=0$ by telescoping. The current parities
are unchanged throughout.

In particular, the rarity of exceptions to the local
multiplication laws in this example would not suffice to
prove that the cycle integer is nonzero. The full identities
at high prime powers remain available for the genuine totients.
