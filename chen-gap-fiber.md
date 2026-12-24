# Fewer than a square root of the centers at any fixed gap

Write $a_n=\varphi(n)/2$ and $W(n)=2a_n+a_{n+1}$. For
$n>v$ put $g=n-v$ and $A=a_n-a_v$. In both the
[repeated-gap construction](chen-repeated.md) and the
[dense construction](chen-frequency.md), there is a fixed
$\eta>0$ such that **at most $X^{1/2-\eta}$ pairs with equal
$W$ have any one prescribed gap**. The same bound holds for
any one prescribed increment $A$. These estimates apply before
matching. They also cover coincident choices of the smaller prime
in two semiprimes.

In particular the repeated-gap theorem can have at least
$X^{1/2+\eta}$ distinct gaps, each with the stated multiplicity
and the extra precision in its last paragraph, after decreasing
$\eta$. We give the counting argument for a wider family of
linear expressions. It uses just the sizes and factorizations of
the individual centers.

## 1. The centers and the uniform estimate

Use the [factor ranges of the short-gap proof](chen-short.md#2-large-primes-in-the-chen-multipliers)
or [those of the local count](chen-local-count.md#3-the-count-per-multiplier-choice).
A center in $[2.4X,2.7X]$ has
$$
 n=cp,\qquad n+1=dz_1z_2z_3w,\qquad
 c,d\le 2X^{2\epsilon_0},\qquad
 X^{\epsilon_i}\le z_i\le X^{2\epsilon_i}.
$$
Here $c,d$ are squarefree and coprime, $p,z_1,z_2,z_3$ are
primes, and $w$ is prime or a product of two distinct primes,
with all its factors above $X^{.09}$. In the latter case the
smaller factor is at most $X^{1/2-\delta}$ for a fixed
$0<\delta<.01$. The squarefreeness and coprimality hold both
for the [slot products](chen-short.md#1-a-larger-pool-of-primes)
and for the [two small products](chen-frequency.md#2-using-both-small-prime-choices)
appended to the [large products](chen-dense.md#2-sampling-the-multipliers).
No coprimality of a multiplier with its own totient is required.

Take the usual fixed positive exponents, each sufficiently small
compared to the next, with $\epsilon_3$ sufficiently small after
$\delta$. In addition to the requirements there, take
$$
 64\epsilon_2<\epsilon_3,\qquad
 80\epsilon_3<.09,\qquad 40\epsilon_3<\delta/4 .
$$
We use the notation
$$
 n+1=utq,\qquad
 (u,t,q)=
 \begin{cases}
   (dz_1z_2,z_3,w)& w\ \text{prime},\\
   (dz_1z_2z_3,t,q)& w=tq,\quad t<q .
 \end{cases}
$$
The second line uses $t,q$ for the two primes in increasing
order. Thus $u$ is squarefree and coprime to $c$, and $t,q$
are distinct primes larger than $u,c$. Also $p>c$.
Use primes on symbols for the data of $v$.

For all integers $0\le\alpha,\beta\le X^{\epsilon_0}$, not both
zero, and all integers $m$ we claim
$$
 \#\{(n,v):n>v,\ W(n)=W(v),\ \alpha g+\beta A=m\}
                      \le X^{1/2-\delta/2}.                    \tag{1}
$$
Both centers may come from the entire indicated pool. In
particular we do not sum estimates obtained separately for
the gcd groups or for the subclasses of the dense construction.

## 2. Fixing just one of the two smaller primes

When the types differ put the semiprime type first, interchanging
$n,v$ and negating $m$ if needed. Thus $n-v$ in this calculation
may have either sign, but is nonzero. Take
$$
 Y=\begin{cases}
      X^{8\epsilon_2}&\text{both prime type},\\
      X^{10\epsilon_3}&\text{otherwise}.
    \end{cases}
$$
Then $c,u,c',u',\alpha,\beta\le Y$ and
$Y^8<t\le X^{1/2-\delta}$. Fix the two types and $c,u,c',u',t$.
There is no need to specify $t'$ yet.

Put $r=\varphi(c)/c$, $s=\varphi(u)/u$, with $r',s'$ defined
similarly. Multiplicativity and $n+1=utq$ give
$$
 \begin{aligned}
  2a_n&=r(n+1)-B_c,\qquad B_c=\varphi(c)(1+1/c),\\
  2W(n)&=L_t(n+1)-F_t,\\
  L_t&=2r+s(1-1/t),\qquad F_t=2B_c+\varphi(u)(t-1).
 \end{aligned}
$$
The expression for the first increment yields
$$
 n+1=\lambda(v+1)+\mu,\qquad
 \lambda=\frac{2\alpha+\beta r'}{2\alpha+\beta r},\qquad
 \mu=\frac{2m+\beta(B_c-B_{c'})}{2\alpha+\beta r}.             \tag{2}
$$
For the other side keep the two primes symmetric, using
$$
 2W(v)=(2r'+s')(v+1)-\varphi(u')(t'+q')-2B_{c'}+\varphi(u').
$$
On substituting (2), equality of weights is exactly
$$
 \begin{aligned}
 t'+q'&=D t'q'+E,\\
 D&=\frac{u'}{\varphi(u')}(2r'+s'-\lambda L_t),\\
 E&=\frac{F_t-2B_{c'}+\varphi(u')-L_t\mu}{\varphi(u')}.
 \end{aligned}                                                 \tag{3}
$$
In particular when prescribing only the gap, $\lambda=1$
and $\mu=n-v$.

The numerator and denominator of $\lambda$ before reduction can
be taken to be positive integers at most $3Y^3$ by multiplying
both parts by $cc'$. Thus $\lambda$ is a unit at $t$. Since
$t>Y^8$, we have $v_t(L_t)=-1$ from the term $-s/t$ and
all other quantities $r,s,r',s'$ are units at $t$. It follows
that $v_t(D)=-1$, in particular $D\ne0$.

## 3. Excluding the degenerate product

Equation (3) gives
$$
               (Dt'-1)(Dq'-1)=1-DE .                           \tag{4}
$$
If the right side vanishes and a solution exists, one of
$t',q'$ equals $1/D$. This is a prime and $v_t(D)=-1$, so
the prime is $t$ itself. We show this cannot happen for
distinct centers.

From $D=1/t$ we get
$$
       (2r'+s'-\lambda(2r+s))t=s'-\lambda s .
$$
The expression in parentheses is integral at $t$. The numerator
of the right side on clearing denominators by $uu'$ times the
denominator of $\lambda$ has magnitude $\le6Y^5<t$.
Being divisible by $t$, it must vanish. Thus $s'=\lambda s$
and $r'=\lambda r$.

Now $r/s=r'/s'$ determines $c=c'$ and $u=u'$. Indeed in
$\varphi(c)u/(c\varphi(u))$ each prime $\ell$ supplies
$((\ell-1)/\ell)^{e_\ell}$ with $e_\ell=1$ for $\ell\mid c$,
$-1$ for $\ell\mid u$, and zero otherwise. If the two lists
differ, at the largest differing prime the valuation of the
quotient is the nonzero negative difference of the exponents.
This contradicts equality. Squarefreeness now gives equality
of the multipliers themselves.

Since one of $t',q'$ equals $t$, we may write the second weight
as $2W(v)=L_t(v+1)-F_t$ with the very same constants as for
$n$. Equality forces $n=v$ since $L_t>0$. This contradiction
excludes the vanishing right side in (4), without assuming
$t\ne t'$.

## 4. Counting the solutions

It suffices to count $|m|\le X^{O(1)}$, as larger values do not
occur. Thus we can write $D=d_0/h$, $E=e_0/h$ with a common
positive denominator and integers of size $X^{O(1)}$, by the
bounded number of rational operations in (2) and (3).
Equation (4) becomes
$$
          (d_0t'-h)(d_0q'-h)=h^2-d_0e_0\ne0.
$$
By the elementary divisor bound the right side has $X^{o(1)}$
ordered factorizations including signs, uniformly in all these
choices. Each fixes $t',q'$ since $d_0\ne0$. Then $v+1=u't'q'$
and (2) fix both centers.

There are $O(Y^4 X^{1/2-\delta})$ choices of the fixed data,
including the orientations and types. Consequently the total is
at most
$$
               X^{1/2-\delta+40\epsilon_3+o(1)}
                      \le X^{1/2-\delta/2},
$$
as claimed. When both sides are prime type the same argument
gives the much smaller upper bound
$X^{32\epsilon_2+2\epsilon_3+o(1)}$ by counting $t=z_3$ directly.

One may also use signed $\alpha,\beta$ of the same size if
$2\alpha+\beta r$ never vanishes on the pool. This assures
both numerator and denominator of $\lambda$ are nonzero
and the same height bounds apply. In the slot construction
this holds automatically for signed $|\alpha|,|\beta|\le
X^{\epsilon_0/2}$ not both zero, since the reduced denominator
of $r$ is $c\ge X^{\epsilon_0}$. Indeed $(c,\varphi(c)/G)=1$
there and the common divisor $G$ has prime factors smaller
than every slot prime.

## 5. Consequences for many copies

Take $\eta=\delta/4$. In the
[repeated-gap matching](chen-repeated.md#4-counting-at-a-fixed-gap)
there are $X^{1-o(1)}$ pairs. In its notation $L=\ln X$,
$B=\ln L$ and $S_0=\sqrt{B\ln B}$. Discard gaps with fewer than
$2^{3b}\exp(cL/S_0)$ copies where $b=\lfloor cL/(10S_0)\rfloor$
and $c$ now denotes the interval constant there. This costs
$o(1)$ of the matching by the gap bound there. Apply (1) with
$(\alpha,\beta)=(1,0)$ to the remaining pairs. At least
$X^{1/2+\eta}$ gaps remain. The same $2^{3b}$ colors then give
$\exp(cL/S_0)$ copies at each such gap with the extra prefix
and tail precisions. This works also with the
[separation of increments](chen-separation.md). Independently,
(1) with $(0,1)$ shows that the full surviving matching has
at least $X^{1/2+\eta}$ distinct increments.

For the [translated parity tests](chen-shift-rank.md#1-statement),
(1) holds for any matching within the pool at a single offset.
Across the entire list there are at most $X^{o(1)}$ offsets,
so even counted with repetition each projected value occurs
at most $X^{1/2-\delta/2+o(1)}\le X^{1/2-\eta}$ times.
This includes all the tests selected on arbitrary subsets.
In particular a set of $X^{1-o(1)}$ tests sees at least
$X^{1/2+\eta}$ gaps, using the stronger exponent before
rounding down to $\eta$.

More generally assign nonnegative weights $w_e$ to the tests,
and write $w(g)$ for their sum at gap $g$. Cauchy–Schwarz
within each gap gives
$$
             \sum_g w(g)^2\le X^{1/2-\eta}\sum_e w_e^2.
$$
The same holds for any projection in (1).
For example, for a phase $\theta$ let $w_e$ indicate membership
in the minority parity class at its gap and offset, breaking
ties consistently. The total weight is $M D_X(\theta)$ in
[the parity comparison](chen-shift-rank.md#6-a-quantitative-comparison-with-other-phases).
Thus at least $M D_X(\theta)X^{-1/2+\eta}$ different gaps
have a parity split at some offset. This counts consequences of
splits and does not establish one for the actual phase.
