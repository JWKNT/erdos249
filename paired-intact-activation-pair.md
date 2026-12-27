# One whole slot below .413 on the original rows

Removing one slot in all columns gives an ordinary first harmonic
of modulus below **$.413$** at almost every start for almost every
strict pair in the family below. All legal steps work at the same
starts. The bound applies to the finite and complete comparisons,
with their full references and with all rows retained.

The proof uses two positions of the **same column**. If a side has
exactly one active address at a position, we first specify which of
its two columns contains that address. This makes the distance to
the active address at the second position independent of the step.
On the part where both inputs have a prime above $X^{.6001}$ we
can then prove cancellation against the entire opposite side of the
gap. A count of smaller prime factors controls the remaining part
without assuming independence of the two largest prime factors.

## 1. Statement

Use the [disjoint trial](paired-disjoint.md#1-the-statistic) with
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad
 P=m/10,\quad \Pi=\prod_{q\le P}q,\quad M=m^3,\qquad e(z)=e^{2\pi iz},\\
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor.
 \end{gathered}
$$
Products indexed by $q$ here run over primes. Use the family of
strict center pairs in the [gap majorant §3](paired-gap-correlation.md#3-a-majorant-for-strict-gaps),
counted with multiplicity. There are at least $X m^{-O(1)}$ of them.
For their gap $G$ let $p$ be any prime in $[M,2M]$ dividing none
of $G+b$ for $|b|\le3m$. Set $h=2p\Pi$ and $x=t+2rh$. The start
$t$ runs over the consecutive scan of $3a-3+j_0$ with $4\mid a$,
$.852X\le a\le.878X$ and $0\le j_0\le11$. The row $r$ is uniform
on the integers $N\le r<2N$.

For $\Delta_b f(z)=f(z+b)-f(z)$ put
$$
 \begin{aligned}
 V(y)&=\sum_{\substack{1<d<y,\ d\mid y\\(y/d,\Pi)=1}}\varphi(d),
 & Z_K^S(z)&=\sum_{\substack{1\le l\le K\\l\notin S}}2^{-l}V(z+l),\\
 A_i^S&=\Delta_h\Delta_G Z_L^S(x)-\Delta_h\Delta_G Z_m^S(t+ih),
 & F_i^S&=\Delta_h\Delta_G Z_\infty^S(x)-\Delta_h\Delta_G Z_\infty^S(t+ih).
 \end{aligned}
$$
The true omissions $U_i=A_i^S-F_i^S$ for $i=0,1$ are unchanged
for all $S\subset[1,L]$.

Take $\alpha=.363$ and let $\mathcal J$ be any interval of
$J\to\infty$ consecutive indices with $J=o(\sqrt B)$ and
$$
         j=2B+\Phi^{-1}(\alpha)\sqrt{6B}+o(\sqrt B)
                           \qquad(j\in\mathcal J),
$$
where $\Phi$ is the standard normal distribution function.

**Theorem.** Outside a vanishing proportion of the strict pairs,
$$
 \boxed{\displaystyle
 \mathbb E_t\max_p\frac1J\#\left\{j\in\mathcal J:
    \max_{i=0,1}\max\big(
     |\mathbb E_r e(A_i^{\{j\}})|,\ |\mathbb E_r e(F_i^{\{j\}})|
                              \big)\ge .413\right\}=o(1).}       \tag{1}
$$
Thus at all but $o(X)$ starts every legal step has at most $o(J)$
exceptional indices, uniformly in the step. Their locations may
depend on the step. At the remaining indices the two finite cosine
means beat their true omitted means by more than $.421$, by
[the omission estimate](paired-intact-activation.md#1-the-masks-and-bounds).
The conclusion concerns a nonempty deletion. It requires no bound
on the unmodified first harmonic.

## 2. Activity and a two-position estimate

For $u,v\in\{0,1\}$ write $y_{j,u,v}=x+uh+vG+j$. A side is
specified by $v$ and a column by $(u,v)$. The remote multiplier
for deleting $j$ is
$$
       W_j=e\left(2^{-j}\sum_{u,v}(-1)^{u+v}
                                      \varphi(y_{j,u,v})\right).
$$
Indeed [activation §2](paired-intact-activation.md#2-when-a-totient-term-can-contribute)
gives, for $Y_i=A_i$ or $F_i$,
$$
        e(Y_i^{\{j\}})=\zeta_{i,j}(t)\,e(Y_i^\varnothing) W_j,
                \qquad |\zeta_{i,j}(t)|=1 .                    \tag{2}
$$
The reference rotation is independent of $r$. The identity follows
from $V(y)=y\prod_{q\le P,\ q\mid y}(1-1/q)
-\mathbf1_{(y,\Pi)=1}-\varphi(y)$ since the first two terms make
the same contribution remotely and at the reference.

Set $Y=X^{1/B^5}$ and
$$
 S_y=\sum_{\substack{m^{10}<q\le Y\\q\mid y}} v_2(q-1).
$$
The input $y$ at slot $j$ is active if $S_y<j$. Otherwise
$2^{-j}\varphi(y)$ is integral. By the score law in activation §2,
any fixed number of distinct addresses have independent Bernoulli
activity indicators of parameter $\alpha$ up to $o(1)$ in total
variation, uniformly at each start and step. A pattern specifies all
four indicators at one position. Its signature records only the
numbers active on the two sides.

We will use the following estimate. Fix a column $(u,v)$ and for
$j\ne k$ write
$$
 y=y_{j,u,v},\quad y'=y_{k,u,v},\quad d=k-j,\quad
 \sigma=.200001,\qquad \gamma=.6001,\qquad \lambda=1-\gamma=.3999 .
$$
Write $P^+(y)$ for the largest prime factor of $y$. Consider either
of the two functions
$$
 \begin{aligned}
 f_1(y)&=\mathbf1_{S_y<j,\ P^+(y)>X^\sigma}\,
                         e(\epsilon_1 2^{-j}\varphi(y)),\\
 f_2(y)&=\mathbf1_{S_y<j,\ S_{y'}<k,\ \min(P^+(y),P^+(y'))>X^\gamma}\,
                  e(\epsilon_1 2^{-j}\varphi(y)
                       +\epsilon_2 2^{-k}\varphi(y')) ,
 \end{aligned}
$$
where $\epsilon_1,\epsilon_2\in\{-1,1\}$ are fixed. In the second
line both largest primes must exceed $X^\gamma$. Allow a multiplier
$a_{p,j,k}(y)$ of modulus at most one determined by the four activity
statuses on the tested side at $j,k$. Also allow an arbitrary
function $b_{p,j,k}(x+(1-v)G)$ of modulus at most one on the other
side. The functions are prescribed before the gap and start are
chosen. Their only dependence on these variables is through the
displayed arguments.

**Two-position estimate.** For almost every strict pair and
$\ell=1,2$,
$$
 \mathbb E_{t,j\ne k}\max_p
   \left|\mathbb E_r a_{p,j,k}(y) f_\ell(y)
                      b_{p,j,k}(x+(1-v)G)\right|=o(1).          \tag{3}
$$
The positions are uniform ordered distinct elements of $\mathcal J$.
Any fixed finite number of choices can be used together.
Sections 5–10 prove (3). We first show how it controls the original
deletion.

## 3. How often can large factors be absent?

We need the second moment, over rows, of the proportion of positions
where the large factor test in $f_2$ fails. First we record the
one-position laws used to bound it.

### The largest factor and the activity pattern

Let $\mathcal D$ be the Dickman function, one on $[0,1]$ with
$x\mathcal D'(x)=-\mathcal D(x-1)$ for $x>1$. For an individual
pattern $\pi$ let $b_\pi$ be its limiting probability and put
$I_j^\pi=\mathbf1_{\{\text{pattern at }j=\pi\}}$.
At each of the four addresses $y$ at position $j$ we have
$$
 \begin{aligned}
  \mathbb E_r I_j^\pi\mathbf1_{P^+(y)\le X^z}
           &=b_\pi\mathcal D(1/z)+o(1)
                       &&(z=\sigma,\lambda),\\
  \mathbb E_r I_j^\pi\mathbf1_{P^+(y)>X^\gamma}
                   f(\log_X P^+(y))
           &=b_\pi\int_\gamma^1 f(u)\frac{du}{u}+o(1) .
 \end{aligned}                                                   \tag{4}
$$
Here $f$ is any fixed continuous function on $[\gamma,2]$.
The errors are uniform over the steps and positions outside $o(X)$
starts, for each gap.

For the proof, first ensure $g=(y,2h)\le \exp(\sqrt m)$ simultaneously
for these inputs. For one of them, averaging the start gives
$\mathbb E_t g^{1/B}\ll m^{O(1)}$ by summing
$e_0^{1/B}(1/e_0+O(1/X))$ over $e_0\mid 2h$. Indeed the product
over the prime divisors of $2h$ is polynomial in $m$. Markov and
a union bound cost $o(X)$ starts. The input divided by $g$ has
logarithm to base $X$ equal to $1+o(1)$.

We explain why the [large-factor law §§2–5](paired-intact-large-factor.md)
can be multiplied by the score pattern. The expansion of activation
§2 replaces its indicator by a sum of row class tests with moduli
and total absolute coefficient $X^{o(1)}$. Its common positive error
bound has mean $o(1)$ on the original rows. For each fixed small
$\epsilon>0$ count ordered tuples of distinct prime factors above
$X^\sigma$ with product at most $X^{1-\epsilon}$. The number of
such tuples per row is bounded, so this error is paid only a bounded
number of times. On each expanded class the extra gcd divides its
modulus. Thus the reduced size exponent is still $1+o(1)$ and
(4) of the large-factor proof applies with at least $\epsilon/2$
margin. The proof of that estimate allows the fixed product
cut $X^{1-\epsilon}$ throughout, since the free cofactor still
has size $\gg X^{\epsilon/2}$. The power saving absorbs the
entire expansion. Each class gives the same reciprocal main sum
multiplied by the proportion of rows in that class. The discarded tuples cost
$o_{\epsilon\downarrow0}(1)+o_X(1)$ **before expanding the pattern**,
by the missing-prime argument of §5 there. In fact their cofactor
is at most $5X^\epsilon$, precluding a prime between $X^{2\epsilon}$
and $X^{.09}$ in the input. This exclusion costs a vanishing fraction
as $\epsilon$ decreases by the first two moments of the count of
these primes. Inclusion and exclusion now give the first line of (4).
For the second line at most one prime can exceed $X^\gamma$.
Use reciprocal prime summation and approximation by step functions.

### An empirical log count

Fix any positive-density subset $\mathcal I\subset\mathcal J$, any
fixed column, and use $y_j$ for its input. Put
$$
              L_j=\sum_{\substack{Y<q\le X^\lambda\\q\mid y_j}}
                                                       \log_X q .
$$
Uniformly over such subsets at the given start and step, in row $L^2$,
$$
 \mathbb E_{j\in\mathcal I} I_j^\pi=b_\pi+o(1),\qquad
 \mathbb E_{j\in\mathcal I} I_j^\pi L_j=b_\pi\lambda+o(1).        \tag{5}
$$
The first assertion follows by the two-position score law.
For the second take first and second moments. For $j\ne k$,
distinct primes in the two sums prescribe a single row class
modulo their product. This leaves $\gg X^{.8-2\lambda}$ rows.
The step on this class is a unit at each score prime, so the
score law still holds uniformly by the same CRT expansion.
One prime cannot divide both inputs as $0<|j-k|<Y$. The lost
reciprocal squares total $o(1)$, and the total rounding error is
$O(X^{2\lambda+o(1)}/N)=o(1)$. Use
$\sum_{Y<q\le X^\lambda}(\log_X q)/q=\lambda+o(1)$ and the
bound $L_j\le1+o(1)$ on the diagonal.

### The second moment

At a row, among the indices of pattern $\pi$ in $\mathcal I$,
write $H$ for the proportion with $P^+(y_j)>X^\gamma$ and $T_0$
for the proportion with $P^+(y_j)\le X^\lambda$. Use zero for
empty samples, which have probability $o(1)$ by (5). In the first
group put $z_j=\log_X P^+(y_j)-\gamma$ and let $Z$ be its mean,
again zero if empty. We have $0\le Z\le\lambda+o(1)$.
On this group $L_j\le\lambda-z_j+o(1)$. On the second group use
$L_j\le1+o(1)$, and on all other indices $L_j\le1-\lambda+o(1)$
by removing the prime above $X^\lambda$. By (5) the mean of $L_j$
within the pattern tends to $\lambda$ in row $L^1$. Therefore,
writing $A_0=1-2\lambda$,
$$
             HZ\le A_0(1-H)+(\gamma-A_0)T_0+o_{L^1}(1).
$$
It follows that
$$
 H(1-H)\ge H\frac{Z}{\gamma+Z}
                 +\frac{\lambda}{\gamma}(HZ-\gamma T_0)
                 -o_{L^1}(1).                                 \tag{6}
$$
Indeed subtract the first term to get $H[(1-H)\gamma-HZ]/(\gamma+Z)$.
For $H\le A_0/(A_0+Z)$ this is at least
$HZ(\gamma-A_0)/((A_0+Z)(\gamma+Z))$. Otherwise the preceding
bound on $HZ$ gives
$$
 (1-H)\gamma-HZ\ge
       (\gamma-A_0)(HZ-\gamma T_0)/A_0-o_{L^1}(1).
$$
The left side is also nonnegative up to this error since $T_0\le1-H$.
Use $(\gamma-A_0)/((A_0+Z)(\gamma+Z))\ge\lambda/\gamma-o(1)$
in either case.

The function $z/(\gamma+z)$ is concave. Thus the first term on the
right of (6) bounds from above the average of $z_j/(\gamma+z_j)$
within the pattern, counting zero outside the first group.
In each such average we can replace the pattern frequency in the
denominator by $b_\pi$ in row $L^1$ by (5), since the summands
are bounded. Applying (4) with $p_0=-\ln\gamma$ gives
$$
 \begin{aligned}
 \mathbb E_r H&=p_0+o(1),&
 \mathbb E_r HZ&=\lambda-\gamma p_0+o(1),&
 \mathbb E_r T_0&=\mathcal D(1/\lambda)+o(1),\\
 \mathbb E_r H\frac{Z}{\gamma+Z}&\ge
        \int_\gamma^1(1-\gamma/u)\frac{du}{u}-o(1)
                       =p_0-\lambda-o(1).
 \end{aligned}
$$
Since $(1-H)^2=1-H-H(1-H)$, we obtain
$$
 \mathbb E_r(1-H)^2\le
  1-2p_0+\lambda-\frac{\lambda}{\gamma}
       \big(\lambda-\gamma p_0-\gamma\mathcal D(1/\lambda)\big)
                      +o(1)<.3685.                            \tag{7}
$$

## 4. From the two-position estimate to the deletion

The two coordinates of the signature $s_j$ have limiting masses
$$
       a=(1-\alpha)^2,\qquad b=2\alpha(1-\alpha),\qquad c=\alpha^2
$$
at $0,1,2$ respectively. Denote the product mass at signature $s$
by $p_s$. On a side with exactly one active address call that
address the winner. Replace $W_j$ by $\widetilde W_j$, setting it
to zero if **any** winner has largest prime at most $X^\sigma$.
By (4) the row $L^1$ cost at each position is at most
$$
                    4\cdot .0004\alpha(1-\alpha)+o(1).          \tag{8}
$$

Fix unit rotations $\eta_j$ constant in the row. On any
positive-density subset $\mathcal I$ form the vectors in row $L^2$
$$
      Z_s=p_s^{-1}\mathbb E_{j\in\mathcal I}
                  \eta_j\mathbf1_{s_j=s}\widetilde W_j .
$$
By (5) their norms are at most $1+o(1)$. We give two improvements
at almost every strict pair and then at all but $o(X)$ starts,
uniformly over steps, subsets of any fixed positive lower density
and rotations.

* If some coordinate of $s+s'$ equals one, then
  $\langle Z_s,Z_{s'}\rangle=o(1)$. Expand the inner product,
  dropping the diagonal at cost $O(1/|\mathcal I|)$. Split into
  the finitely many individual patterns of the two positions.
  The indicated side has just one active address among the four.
  Its signed factor, with the required large prime, is $f_1$ in
  (3), interchanging the positions if necessary. Its other terms
  are integral. All other tests on this side are activity statuses.
  Put the full opposite product with its statuses and cutoffs
  into the function $b_{p,j,k}$.
* If some coordinate of $s$ equals one, then
  $\|Z_s\|_2^2\le .3685+o(1)$. First split by individual pattern
  $\pi$, normalizing each vector by $b_\pi$ and combining by the
  triangle inequality with weights $b_\pi/p_s$. The winner on
  the chosen side is now in a **fixed column**. The part of this
  vector with $P^+(y_j)>X^\gamma$ has norm $o(1)$. To see this,
  square the norm. Off the diagonal the two winners in that column
  have displacement $k-j$ for every step. They give $f_2$ in (3)
  with opposite signs, and both already pass the cutoff in (8).
  All remaining factors are handled as for $f_1$. The rest of the
  vector has modulus bounded pointwise by
  $(1-H)\mathbb E_{j\in\mathcal I}I_j^\pi/b_\pi$.
  Equations (5) and (7) give the claimed bound.

In both arguments the opposite function is prescribed before
the gap and start. Indeed all its inputs are fixed translates of
$x+(1-v)G$ with offsets depending only on the step and positions.
Apply Markov to (3) for the finitely many choices. Restricting the
nonnegative average of absolute correlations to $\mathcal I^2$
costs at most the reciprocal squared density, so the stated
uniformity holds.

Partition the signatures into
$$
     \{0,1\}^2,\qquad \{2\}\times\{0,1\},\qquad
     \{0,1\}\times\{2\},\qquad \{(2,2)\}.
$$
Within each part distinct vectors are orthogonal up to $o(1)$.
Use the triangle inequality between parts. With $R_* = .3685$,
$$
 \left\|\sum_s p_s Z_s\right\|_2\le
 \sqrt{a^4+R_*(2a^2b^2+b^4)}
       +2c\sqrt{a^2+R_*b^2}+c^2+o(1).
$$
Adding (8) gives less than $.4122$ eventually. Therefore for
**any** common factor $|Z(r)|\le1$,
$$
         \mathbb E_{j\in\mathcal I}
                       |\mathbb E_r Z(r)W_j|<.4122 .
$$
Choose the rotations to make each correlation nonnegative real
and apply Cauchy before restoring (8). If a positive proportion
of positions violated (1) for one reading, take those positions
as $\mathcal I$ and use $Z=e(Y_i^\varnothing)$ in (2). The
contradiction proves (1), subject to (3).

### Numerical certificate

The integer recurrence below encloses $\mathcal D$ on a mesh.
The integrand $\mathcal D(x-1)/x$ is nonincreasing for $x\ge1$,
so left and right rectangles with outward rounding enclose the
decrement. At an intermediate point the preceding mesh value gives
an upper bound. Also $p_0=1-\mathcal D(1/\gamma)$.
The last checks use rational upper bounds on both square roots.

```python
from fractions import Fraction as Q
from math import isqrt

n, D = 100000, 10**15
lo, hi = [D]*(n+1), [D]*(n+1)
for i in range(n, 5*n):
    lo.append(lo[-1] - (hi[i-n]+i-1)//i)
    hi.append(hi[-1] - lo[i+1-n]//(i+1))

def upper(t):
    return Q(hi[(1000000*n)//t], D)

def root_upper(x):
    return Q(1 + isqrt(x.numerator * D**2 // x.denominator), D)

g, l = Q(6001, 10000), Q(3999, 10000)
p0, R = 1 - upper(600100), Q(3685, 10000)
assert upper(200001) < Q(4, 10000)
assert 1-2*p0+l-l/g*(l-g*p0-g*upper(399900)) < R
x = Q(363, 1000)
a, b, c = (1-x)**2, 2*x*(1-x), x**2
bound = (root_upper(a**4 + R*(2*a*a*b*b + b**4))
         + 2*c*root_upper(a*a + R*b*b) + c*c
         + 4*Q(4, 10000)*x*(1-x))
assert bound < Q(4122, 10000)
```

## 5. Common blocks for all step primes

We prove (3). Work at fixed $d=k-j$ with $0<|d|<J$, inserting
a zero test for $j$ with $j+d\notin\mathcal J$. Each estimate uses
the normalization $1/J$ and is uniform in $d$. Summing over $d$
and dividing by $J-1$ will give the stated average.

Write
$$
                  D=4\Pi,\qquad T=MN,\qquad 2h=Dp .
$$
Tile $[2X,4X]$ on each residue modulo $D$ by blocks
$$
                 y=y_0+Dn,\qquad 0\le n<T ,
$$
extending the last if necessary. Both $y$ and $y+d$ stay in
$[X,5X]$. The trial inputs lie in the tiled range. On a block
a row sequence for step $p$ runs along one class $n\bmod p$,
whose full length in the block is between $N/2-O(1)$ and $N+1$.
It meets at most three blocks. All functions on this side will
be constructed in the coordinate $y$, independently of $G,t$.

### Counting starts which choose a step

To bound an average of maxima choose one step for each $t,j$,
with the other parameters fixed. For any block and any class
$a\bmod p$ let $w_{j,p}(a)$ be the number of starts choosing $p$
and meeting the block on this class, divided by $N$.
Each weight is $O(1)$ since the starts are in a single class
modulo $Dp$ on an interval of length $O(DT)$. For fixed $j$
all these starts are in a single class modulo $D$, since
$uh=uDp/2$ is independent of $p$ modulo $D$. They all lie in
one interval of length $O(DT)$, including when $v=1$ since
$vG$ is a common translation. Each start chooses just one
prime, so there are $O(T)$ such starts. Consequently after
division by a fixed constant we have
$$
         0\le w_{j,p}(a)\le1,\qquad
                 \sum_{p,a} w_{j,p}(a)/p\le 1 .               \tag{9}
$$
We allow arbitrary weights satisfying (9), writing $w_{j,p}$
for their values at $n\bmod p$ and $W_j^*=\sum_p w_{j,p}$.
Here and in §§6–9 averages in $n$ are uniform over a full block.
All fixed moments of $W_j^*$ are bounded uniformly. Expand each
moment, group repeated primes, and count simultaneous classes
by CRT, since each fixed product of step primes is $o(T)$.

If the error charged for an input is $E_{p,j}(n)\ge0$, extend
each sum on the selected progression segment to the full class.
The mean error over the scan and positions is at most a constant
times
$$
       \frac{T}{X}\sum_{\text{blocks}}
               \mathbb E_{n,j}\sum_p w_{j,p}E_{p,j}(n).         \tag{10}
$$
The block count is $O(X/T)$, since $DT=o(X)$. In particular an
exceptional set independent of $p$ of vanishing relative size in
the union of the blocks, averaged over $j$, has vanishing cost
by Cauchy and the second moment of $W_j^*$.

### Restrictions kept in the true sum

Set $g=(y_0,D)$, $g'=(y_0+d,D)$, $R=D/g$, $R'=D/g'$ and
$\rho(l)=\varphi(l)/l$. Fix a large constant $K_0$ and small
$0<\theta<.001$. Put
$$
   (\Gamma,\beta)=
       \begin{cases}
          (\sigma,0)&\text{for }f_1,\\
          (\gamma,\lambda)&\text{for }f_2 .
       \end{cases}
       \qquad \Gamma>.2+\beta .                                \tag{11}
$$
For the respective test we retain the prime factorizations
$$
 \begin{gathered}
 y=gA q_1\cdots q_l,\qquad (A,R)=1,\quad A\le X^{.005},
 \quad 2\le l\le 2/\theta,\quad q_1>X^\Gamma ,\\
 y+d=g'C q',\qquad (C,R')=1,\quad C\le 5X^\beta
                                           \quad(f_2\text{ only}).
 \end{gathered}
$$
Here the $q_i$ are all prime factors of $y/g$ above $X^\theta$,
required simple, with the largest first. For $f_2$ take $q'$ to
be the unique prime above $X^\gamma$ in $y+d$. For $f_1$ set
$C=1$ and omit $q'$ and $P'_*$ everywhere. Beyond the large-prime
conditions already in the tests, the cost for $A,l$ and simplicity
is $O(\theta+1/\ln(1/\theta))+o(1)$ on each block by
[activation §5](paired-intact-activation.md#5-a-fixed-input-and-two-large-factors),
using its progression counts with length $T$.

Require $A,C$ free of every step prime in $[M,2M]$, and
$\omega(A),\omega(C)\le B^{5/2}$, where $\omega$ counts distinct
prime factors. The first cost is $O(1/\ln M)+o(1)$ by summing
reciprocal primes on the block. The second is $o(1)$ since the
mean count on each reduced progression is $O(B)$, by counting
primes through $X^{.2}$ and bounding the number of larger ones.
Require also
$$
           F=(A,C)\le K_0,\qquad
       1/\rho(g),\ 1/\rho(g')\le K_0 .
$$
Their cost on the union of the blocks tends to zero as $K_0$
increases. Indeed $F\mid d$ and $|d|<J<P$, so every prime of
$F$ divides $D$ and $y$, hence $g$. Thus $F\operatorname{rad}(F)\mid y$.
Sum $O(1/(f\operatorname{rad}(f)))$ over $f>K_0$ using the
convergent Euler product. For the other restrictions use the
bounded mean of $l/\varphi(l)$ on intervals of length $\asymp X$
in $[X,5X]$, obtained by expanding its product over prime divisors.

All these restrictions, including the large-prime conditions in
$f_1$ or $f_2$, give **one common indicator** $I(n)$ at fixed
block and $d$, independent of both $j$ and $p$. We also impose
$v_2(\varphi(y))<j-1$ separately, at cost $o(1)$ on active rows
averaged over the blocks by (4) of activation §2. The proof there
uses ordinary integer counts on an interval of length $\asymp X$,
as applies here. This restriction depends on $j$ but is still
independent of $p$. All discarded costs are therefore controlled
by (10). We keep $\theta,K_0$ fixed until the end.

## 6. Integer tuples with a centered residue test

We need an upper count on which two dyadic residues can be
resampled while leaving the ordinary integer $n$ fixed in the
ensuing moment bound. We give the details for both tests together.

At fixed allowed $A,C$ replace the $q_i$ by integer variables in
dyadic intervals, intersected with $q_i>X^\theta$, $q_1>X^\Gamma$
and the product window $0\le n<T$. Write $z=\prod_i q_i$.
The second divisibility condition, if present, fixes $n\bmod C$
since $(C,R')=1$. Then $Az$ is prescribed modulo $RC$. Since
$(A,RC)=F$, we get one class
$$
                 z\equiv z_0\pmod Q,\qquad Q=RC/F,              \tag{12}
$$
or an incompatible pair, which we omit. Keep only unit classes.
On genuine tuples every $q_i$ is coprime to $R$ and any $q_i\mid C$
would divide $d$, impossible since $|d|<J$. Put
$$
   n=(Az-y_0/g)/R,\qquad q'=\big((y_0+d)/g'+R'n\big)/C
                                                \quad(f_2).
$$
On this integer population drop the primality and ordering
conditions and all size restrictions on $q'$.
For the original totients use the polynomials
$$
     P_*=\varphi(gA)\prod_i(q_i-1),\qquad
     P'_*=\varphi(g'C)(q'-1)\quad(f_2).
$$
The first identity on prime tuples uses simplicity, and the
second follows from $q'>X^\gamma$ with $\gamma>1/2$.

### Counting on a residue class

Let $\mathcal V$ be the volume of a box cut by the product window,
allowing any subinterval of $0\le n<T$. It is $O_l(RT/A)$ by
integrating first in $q_1$. For an integer $E\le X^\chi$ draw
$Q_i$ independently uniform modulo $QE$, then condition their
product to satisfy (12). Denote expectation by $\mathbb E_*$.
The product modulo $QE$ determines $n,q'$ modulo $E$ because
$A Q/R=AC/F$ is a multiple of $C$. For any test $|\Psi|\le1$
of $q_i,n,q'$ modulo $E$, summing over these integer tuples gives
$$
 \sum \Psi=\frac{\mathcal V}{Q}\rho(Q)^{l-1}\mathbb E_*\Psi
          +O_{\theta,K_0}\left(\frac{T}{AC}X^{-\eta}\right).    \tag{13}
$$
Here $\eta>0$ and $\chi>0$ are sufficiently small fixed constants.
The bound is uniform in the subinterval.

Indeed fix the other factors, all units modulo $Q$. Then $q_1$
occupies a progression of step $Q$ and the test has period $E$
in its index. The respective increments in $n,q'$ are
$AC\prod_{i>1}q_i/F$ and $R'A\prod_{i>1}q_i/F$. Replace the
sum on $q_1$ by its interval length divided by $Q$ times its
period average. There are $O_l(X/(g A X^\Gamma))$ choices of
the other factors in the box, so the total rounding error is
$$
       O_l(EX/(g A X^\Gamma))
               \ll_l (T/(AC))E X^{.2+\beta-\Gamma}.
$$
This saves a power by (11).

For the remaining factors the period average depends only on
their residues modulo $E$ and the unit condition modulo $Q$.
To see this at primes of $Q$, when the other factors change
within their prescribed residues, multiply the first lift by
the inverse ratio of the other products to preserve the product
modulo the corresponding part of $QE$. Its residue modulo the
corresponding part of $E$ is unchanged. Elsewhere keep the first
residue unchanged. These operations biject the $E$ possible lifts.

In the integral in $q_1$ change variable to the product $z$.
For each fixed $z$ the remaining sums carry reciprocal weights.
With all other variables fixed, the cut on any one variable is
an interval. The unit condition modulo $Q$ and a given class
modulo $E$ have the model density with absolute interval error
$O(2^{\omega(Q)})=X^{o(1)}$ by inclusion and exclusion. Partial
summation therefore replaces each remaining reciprocal sum
by its integral times this density at cost $X^{-\theta+o(1)}$
per class. Summing the errors costs
$O_l((TF/(AC)) E^l X^{-\theta+o(1)})$.
The unit densities of the $l-1$ remaining factors give the
factor $\rho(Q)^{l-1}$. The remaining distribution is exactly
the conditional law above, proving (13).

### Centering at every additive frequency

On odd $q_i$ let $\mathcal R$ replace the first two dyadic
residues by a uniform odd pair at their fixed product, to
precision $2^{v_2(QE)}$. In a test $\mathcal R\Psi$ means
expectation over this replacement. Preserve the residues at
all odd primes and all the other factors. Tests here vanish
unless the $q_i$ are odd and $E$ is taken divisible by the
required power of two. The operation preserves $n,q'$ modulo
$E$ and in particular the second totient polynomial to that
precision. Its output on the digits used is unchanged if the
modulus is enlarged. In (13) the conditional law is invariant
under $\mathcal R$, so $\Psi-\mathcal R\Psi$ has zero model mean.

There exist $\chi,\delta>0$, decreasing $\chi$ if needed, such
that for each real $\xi$
$$
         \sum e(\xi n)(\Psi-\mathcal R\Psi)
                           \ll_{\theta,K_0} T X^{-\delta}.      \tag{14}
$$
Here the sum includes all $A,C$ and boxes for a fixed $l$.
The tests and moduli $E\le X^\chi$ may vary with these parameters.
The frequency is common to the sum. This uniformity allows
expanding a short trigonometric polynomial in $n$ later.

Choose $\eta_0>0$ much smaller than $\theta,\Gamma-.2-\beta$
and the original modulus and saving exponents in (13).
If $\xi=a/b+\zeta$ with $1\le b\le X^{4\eta_0}$ and
$|\zeta|T\le X^{4\eta_0}$, include $n\bmod b$ in the test by
multiplying $E$ by $b$. Use (13) and partial summation for
$e(\zeta n)$, with cost $O(X^{4\eta_0})$. The main term vanishes.
The harmonic sums in $A,C$ and box counts cost only powers of $m$.

Otherwise, for fixed $E$ put $w=AC\prod_{i>1}q_i/F$.
As $q_1$ varies along its progression, $n$ has step $w$ and
the centered test still has period $E$. Splitting by its
period gives the bound
$$
             O\big(E\min(T/w+1,\,1/\|\xi w E\|)\big)
$$
where $\|\,\cdot\,\|$ denotes distance to the nearest integer.
Each $w$ has $X^{o(1)}$ representations by the divisor bound
since $F\le K_0$. Moreover
$$
                 X^\theta\ll w\ll X^{1+\beta-\Gamma}.
$$
Use a Dirichlet approximant to $\xi E$ of reduced denominator
$b\le\lfloor T/X^{\eta_0}\rfloor$. We must have $b\ge X^{2\eta_0}$
or the preceding rational case applies to $\xi$. On intervals
of $\lfloor b/2\rfloor$ consecutive $w$ the points $\xi E w$
are separated by at least $1/(2b)$ modulo one. Thus the sum of
the minima on a dyadic interval $w\asymp W$ costs
$$
     O((W/b+1)(T/W+b\ln(2b)))\ll T X^{-\eta_0+o(1)}.
$$
This absorbs the factor $E$ and summation over all $E\le X^\chi$
on choosing $\chi$ small enough. This proves (14).

## 7. A positive weight common to the steps

On the tuples of §6 impose oddness of all $q_i$. We upper bound
the prime tuples by a single Selberg square on
$Z_*=\prod_i q_i$ in the first case and $Z_*=q'\prod_i q_i$
in the second. Put $s=l$ or $l+1$ respectively. Use squarefree
indices through $X^\tau$ with $\tau<\theta$ sufficiently small
after (13) and (14), excluding primes of $2DACd$ and all step
primes in $[M,2M]$. At each allowed prime $w$, in the model of
(13) the probability $\nu(w)$ of $w\mid Z_*$ is
$$
  1-(1-1/w)^l+
       \mathbf1_{\ell=2}\,(1-1/w)^l/(w-1)=s/w+O_l(w^{-2}).
$$
Here $\ell$ indexes the two functions of §2. Indeed the residues
of $q_i$ are independent uniform, and conditional on all being
units the extra root for $q'$ is one specified nonzero product,
by $g'Cq'=gAz+d$. The tests are independent across these primes.

For clarity extend $\nu$ multiplicatively on the support, put
$v(e)=\prod_{w\mid e}\nu(w)/(1-\nu(w))$ and set
$$
 G_*=\sum_e v(e),\qquad
 \lambda_e=\frac{\mu_{\rm M}(e)v(e)}{\nu(e)G_*}
          \sum_{\substack{j\le X^\tau/e\\(j,e)=1}}v(j),
 \qquad S_*=\left(\sum_{e\mid Z_*}\lambda_e\right)^2
$$
with the same restrictions on indices and with $\mu_{\rm M}$
the Möbius function. Then $\lambda_1=1$, $|\lambda_e|\le1$
by including all divisors of $e$ paired with each $j$ in $G_*$.
The square is one on the required prime tuples. In the residue
model its mean is $1/G_*$, since
$$
 \sum_{e,f}\lambda_e\lambda_f\nu([e,f])
   =\sum_b v(b)^{-1}\left(\sum_{b\mid e}\lambda_e\nu(e)\right)^2,
 \qquad
 \sum_{b\mid e}\lambda_e\nu(e)=\mu_{\rm M}(b)v(b)/G_* .
$$
The second identity follows by grouping the products $ej$ and
summing the Möbius function over divisors. Also
$\mathbb E_* S_*^2\le\prod_{w\le X^\tau}(1+O_l(1/w))=m^{O_l(1)}$
by expanding four sums. These model moments mean the consistent CRT
averages on all participating primes. In (13) we expand first so
that each modulus is small.

We have $G_*\gg_\theta(m/B)^s$. Indeed take the full product
through $X^{\tau/(4s)}$. Its mean log index is at most
$(\tau/4+o(1))\ln X$, so truncating at $X^\tau$ retains a fixed
fraction. By Mertens' estimate the unrestricted product is
$\asymp_\theta m^s$. The excluded primes of $2DACd$ cost a factor
$O_l(B^s)$ by separating primes at $m^2$ and using
$\ln|2DACd|=O(m)$. The step primes cost a bounded factor.

### The tuple weight

Let $U(n)$ be the sum of $S_*$ over all allowed integer tuples
at $n$, summed over $l,A,C$ and boxes. In particular $U(n)\ge1$
on $I(n)=1$. The weight is common to every $p,j$ in the block.
Its mean is bounded uniformly on every class $n\equiv a\bmod p$.
To verify this, first omit the class condition. The number of
boxes per $A,C$ is $O_l(m^{l-1})$ since the product window
determines one final scale up to a bounded number of choices.
By (13) their main contribution to the mean is at most
$$
            O_l\left(\frac{F m^{l-1}\rho(Q)^{l-1}}
                                {AC G_*}\right).
$$
We have $\rho(Q)\le\rho(R)\ll K_0/B$ and the same upper bound
on $\rho(R')$, by Mertens and the restrictions on $g,g'$.
The harmonic sum on $A$ coprime to $R$ is $O(m\rho(R))$ by
the Euler product through $5X$, and the sum on $C$ is
$O(m\rho(R'))$ when present. They give $O_{\theta,K_0}(1)$
after summation in either case. At the class prime $p$ the
sieve uses no condition and $p\nmid QA$. A product of $l$
uniform residues modulo $p$ has every point mass at most
$l/p$. Thus adjoining the class costs $O_l(1/p)$ in this
upper bound before normalizing by its frequency. The sieve
expansion costs at most $X^{2\tau}$ in total absolute coefficient
and modulus per tuple specification, so all errors in (13)
remain power small on taking $\tau$ sufficiently small.

### The score errors

The score tests on this block only use primes $m^{10}<w\le Y$
and at most four classes per prime. For each tested record $e$
let $u_e(n)$ count its hit primes, merging repeated classes.
The subset expansion in activation §2, truncated at
$H_0=\lceil B^3\rceil$, has positive error bound
$$
        E_e(n)=2\cdot 3^{H_0+1}\binom{u_e(n)}{H_0+1}.
$$
The expansion of a bounded test and that of its error have
total absolute coefficient and moduli $X^{o(1)}$. Take the
union of the $m^{O(1)}$ records required on the block over all
steps and positions. Define
$$
             \mu(n)=(1+U(n))\left(1+\sum_e E_e(n)^2\right).
$$
We claim
$$
   1\le\mu(n)\le\exp(O_{\theta,K_0}(m/B)),\qquad
   \mathbb E_{n\bmod p=a}\mu(n)\ll_{\theta,K_0}1 .              \tag{15}
$$
The subscript denotes normalized average over that class within
the block. Pointwise the number of tuples and their divisor
sums are bounded by fixed powers of divisor counts of integers
$X^{O(1)}$, giving the exponential bound. Also $u_e=O(m)$
since hits divide one of four inputs of size $O(X)$, so
$\ln(1+E_e)=O(B^4)$.

For the means without $U$ use CRT rounding on each class as in
activation §2. With $U$ use (13). Primes of $AC$ may force hits,
but there are at most $2B^{5/2}$ of them. At any other score
prime the model law of $n$ has point masses at most $l/w$
by the product formula, since score primes exceed the primes
of $D$ and the step prime. The coordinates are independent
before sieve weighting. Thus
$\mathbb E_*512^{u_e}\le\exp(O_l(B+B^{5/2}))$ uniformly.
Since $E_e$ vanishes through $H_0$ and $E_e\le2\cdot4^{u_e}$
on the rest, its fourth moment is $\exp(-\Omega(B^3))$ or
smaller. Cauchy with the second sieve moment absorbs all powers
of $m$ in the box, harmonic and record sums. The expansions
still fit (13), proving (15).

## 8. The Fourier projection on each class

Fix a block. Let $a_{p,j}$ abbreviate the bounded score test
of §2, including the required active indicators and zero if
$j+d\notin\mathcal J$. Write
$$
  F_{p,j}(n)= I(n)\,a_{p,j}(n)\,
       \mathbf1_{v_2(\varphi(y))<j-1}
        e\left(\epsilon_1 2^{-j}\varphi(y)
           +\mathbf1_{\ell=2}\epsilon_2 2^{-j-d}\varphi(y+d)\right).
$$
All its ingredients are independent of the gap and start in
the coordinate $y$. Put $\delta_X=\exp(-m/\sqrt B)$.
On each class $n\bmod p=a$, construct a trigonometric polynomial
$P_{p,j,a}$ and a residual $R_{p,j,a}$ with
$$
 F_{p,j}=\mu P_{p,j,a}+R_{p,j,a},\qquad
      \sup_\xi|\mathbb E_a R_{p,j,a}(n)e(\xi n)|\le\delta_X,     \tag{16}
$$
where $\mathbb E_a$ denotes the class average. Use the inner
product weighted by $1/\mu$. If the bound fails, subtract
the orthogonal projection of the current residual onto
$\mu e(-\xi n)$. By (15) the squared norm decreases by
$\gg_{\theta,K_0}\delta_X^2$. Thus each polynomial has at most
$O_{\theta,K_0}(\delta_X^{-2})$ terms, all coefficients bounded
by one by Cauchy and $\mathbb E_a\mu\ge1$. The final residual
has weighted squared norm at most the initial one, so
$$
   \mathbb E_a\mu|P_{p,j,a}|^2\le4,\qquad
   \mathbb E_a\mu|P_{p,j,a}|^2\le
                 2\Re\mathbb E_a F_{p,j}\overline{P_{p,j,a}},
   \qquad
   \mathbb E_a|R_{p,j,a}|^2\le\max\mu .                         \tag{17}
$$

As functions of $n$ write $P_{p,j},R_{p,j}$ using the class of
$n$. For arbitrary weights as in (9) we will prove, uniformly
in the block and $d$,
$$
             \mathbb E_{n,j}\sum_p w_{j,p}\mu|P_{p,j}|^2=o(1).   \tag{18}
$$
With (15) and Cauchy this also gives the same estimate with
$|P_{p,j}|$ in place of $|P_{p,j}|^2$. Equation (10) then makes
the projected contributions negligible even under step selection.

### Bounding the overlap of classes

The weights can overlap at one $n$. We use a polynomial to handle
this without a supremum bound on the projected parts.
Put $V_0=c_0m/B$ with $c_0>0$ a sufficiently small constant.
Then $\Pr_n(W_j^*>V_0)\le X^{-\Omega(1)}$. Indeed set
$k_0=\lfloor V_0/2\rfloor$. Products of $k_0$ step primes
are below $T$. The elementary symmetric polynomial of this
degree in the weights has mean $\le2/k_0!$ by (9) and CRT.
On the indicated event it is at least
$(V_0-k_0)^{k_0}/k_0!$, by successive choices of distinct
summands, each of size at most one. This proves the claim.

For fixed small $\varepsilon>0$ put $K=\lceil\varepsilon\sqrt{V_0}\rceil$
and use the Chebyshev polynomials $T_l(\cos x)=\cos(lx)$ to set
$$
    C_0(w)=K^{-1}\sum_{l=0}^{K-1}T_l(1-2w/V_0).
$$
On $0\le w\le V_0$ we have
$$
 |C_0(w)|\le1,\qquad w|C_0(w)|^2\ll\varepsilon^{-2},
 \qquad |1-C_0(w)|\ll\varepsilon^2 w
$$
for large $X$, by the geometric sum and
$1-\cos(lx)\le l^2(1-\cos x)$. Its expansion on the class indicators
has total absolute coefficient, number of terms and moduli
$\le m^{O(K)}=X^{o(1)}$ by the Chebyshev recurrence. This also
bounds its absolute value on the rare tail. All polynomial
factors in (15)–(17) are bounded by $X^{o(1)}$ pointwise.
Thus terms on that tail cost $o(1)$.

By (17) it suffices to bound twice the real part of
$$
     \mathbb E_{n,j} C_0(W_j^*)\sum_p
                   w_{j,p}F_{p,j}\overline{P_{p,j}} .            \tag{19}
$$
The cost of insertion is $O(\varepsilon^2)+o(1)$ by Cauchy
using the bounded third moment of $W_j^*$ and
$\mathbb E_{n,j}\sum_p w_{j,p}\mu|P_{p,j}|^2=O(1)$ from (9),
(17). Replace each score coefficient by its truncated expansion
$a_{p,j}^*$. The cost is $o(1)$ by the unweighted second moment
of its error polynomial in §7 and Cauchy with (17), even after
summing the polynomial number of tests. On every $n$ we have
$|a_{p,j}^*|\le1+E_e(n)$ for the corresponding record.

## 9. The square and the independent binary digit

Keep the common indicator $I(n)$ in (19) and apply Cauchy in
$n$ to the entire average over $j,p$. On each retained $n$ the
same factorization works at every $j,p$. Thus the squared
modulus, up to $o(1)$, is bounded by the sum over the integer
tuples of §6, with weight $S_*/T$ and with the nonnegative test
$$
 \left|\frac1J\sum_{j\in\mathcal J} C_j
         \mathbf1_{v_2(P_*)<j-1}\,e(\epsilon_1 2^{-j} P_*)\right|^2,
 \qquad
 C_j=C_0(W_j^*)\sum_p w_{j,p}\overline{P_{p,j}}\,a_{p,j}^*
          e(\mathbf1_{\ell=2}\epsilon_2 2^{-j-d}P'_*).          \tag{20}
$$
Omit the last exponential in the first case. This inequality
uses one genuine tuple of weight one when $I(n)=1$. Having
squared, we can now drop the indicator and include all the
extra tuples from the positive count. In particular no primality
indicator that varies with a step or position remains in the
sum.

Expand the square. Equation (14) replaces (20) by its
$\mathcal R$-average, **on the same integer tuples**, at total
cost $o(1)$ after normalization. Indeed the frequencies from
the sparse polynomials are independent of $A,C$ and the boxes.
Class indicators, weights, score expansions and the overlap
polynomial together have $X^{o(1)}$ cost in coefficient sum
and modulus. The two totient polynomials are tested modulo
$2^{J_*}$ with $J_*=\max\mathcal J$, also $X^{o(1)}$.
The expanded sieve adds at most $X^{2\tau}$ to the
multiplicative cost in each bound, which fits (14) on taking
$\tau$ small enough. More explicitly its divisor indices can
be summed over the full support range, with zero coefficients
when unsupported for the current tuple specification.
All its conditions are at odd primes and are preserved in
resampling. The second polynomial in (20) is fixed to the
required precision because the product is fixed. Therefore
**each $C_j$ stays fixed** in this average.

For the moment calculation write
$$
      P_* = C_*(q_1-1)(q_2-1),\qquad
      C_*=\varphi(gA)\prod_{i\ge3}(q_i-1),\qquad
      \nu=\min(J_*,v_2(C_*)).
$$
Under $\mathcal R$ the first factor is uniform odd and the second
is determined by their product. For any fixed integer $b\ge3$,
the event $v_2(q_1-q_2)>b$ costs $O(2^{-b})$ since an odd square
has at most four roots modulo $2^{b+1}$. Off this event the
law of $P_*\bmod 2^{J_*}$ is bounded by $O(2^b)$ times uniform
measure on the multiples of $2^\nu$. In fact its value specifies
$q_1+q_2\bmod 2^{J_*-\nu}$, so any other first component $z$
satisfies
$$
              (z-q_1)(z-q_2)\equiv0\pmod{2^{J_*-\nu}}.
$$
At least one factor has valuation at most $b$. This bounds the
number of first residues by $2^{1+\nu+b}$ modulo $2^{J_*}$.

For a uniform multiple of $2^\nu$, the $j$th summand of (20)
vanishes when $\nu\ge j-1$. Otherwise its valuation cutoff
uses only the digits below the bit of weight $2^{j-1}$, and
the exponential changes sign when this fair bit changes.
The summands are therefore orthogonal in increasing order of
$j$, as in [activation §9](paired-intact-activation.md#9-the-fresh-binary-digit).
On the exceptional event use Cauchy alone. Altogether the
resampled test is bounded by
$$
          O(2^b/J+2^{-b})\,\frac1J\sum_j |C_j|^2 .
$$
The factors $P_{p,j}$ in this bound are evaluated at the
original $n$. On $W_j^*\le V_0$,
$$
 U(n)|C_j|^2\ll \varepsilon^{-2}\mu(n)
                                   \sum_p w_{j,p}|P_{p,j}|^2 .
$$
This follows from weighted Cauchy, the overlap polynomial
estimate and $|a_{p,j}^*|^2\le 2(1+\sum_e E_e^2)$.
Here $|C_j|$ is independent of which tuple at $n$ is used.
The right side has mean $O(\varepsilon^{-2})$ by (17).
The remaining tail costs $o(1)$ as in §8. Taking the scale
limit first, then $b$ large and then $\varepsilon$ small
proves (18).

## 10. Residuals and the strict gaps

It remains to estimate the residuals of (16) against the
prescribed opposite functions. For each fixed choice of
parameters join the residuals into a function $f(y)$ on the
union of the blocks, extending by zero elsewhere. Each
progression modulo $Dp$ has class segments of length between
$N/2-O(1)$ and $N+1$. On any segment of $N$ progression
positions, including zero padding, we have
$$
 \sup_\xi\left|\sum_{r=1}^N f(z+Dpr)e(\xi r)\right|
       \ll Nm\delta_X,\qquad
        \frac1N\sum_{r=1}^N |f(z+Dpr)|^2\le
                      A_*=\exp(O_{\theta,K_0}(m/B)).
$$
Indeed a bounded number of class segments suffice. Restriction
to a subinterval costs $O(\ln N)$ in (16) by the Fourier
coefficient sum of an interval on the class. The second bound
follows from (17).

We detail the extension of the [strict-row transfer §6](paired-intact-strict-rows.md#6-a-strict-gap-transfer-for-sparse-row-progressions)
to this mean square bound. Work on the cyclic group of order
$16X$ with normalized averages, and write $\Lambda$ for the
positive measure of the [gap majorant §3](paired-gap-correlation.md#3-a-majorant-for-strict-gaps).
For either choice of sign and a prescribed opposite function
$|b|\le1$ we claim
$$
 \sum_G\Lambda(G)\mathbb E_z
    \left|\mathbb E_{N\le r<2N}
                  f(z+Dpr)b(z+Dpr\pm G)\right|^2
                                     \ll \delta_X^{1/10}.       \tag{21}
$$
The offset of $y$ from the base of the tested side depends
only on $p,j,u$ and can be incorporated into $b$ in advance.
For the reflected orientation translate the starting variable
by $G$. Since we bound a nonnegative square by extending the
start average to the whole group, this translation is harmless.

Expand the square and translate $z$. For $|l|<N$ put
$\Delta_l^* f(z)=f(z+Dpl)\overline{f(z)}$. The inner average
is a sum with weights at most $1/N$ of
$\mathbb E_z\Delta_l^* f(z)\Delta_l^* b(z\pm G)$.
Fourier expand in $z$ and use (3) of the gap majorant with
$T_*=\delta_X^{-1/4}$, within its allowed range. All but
$O(T_*^2)$ frequencies cost at most
$m^{O(1)}T_*^{-1/2}O(A_*)$ in total by Parseval and Cauchy.
Indeed $N^{-1}\sum_{|l|<N}\|\Delta_l^* f\|_2^2\ll A_*^2$ by
the local second moment and its global average. The support
in $[X,5X]$ and $NDp=o(X)$ prevent wraparound in nonzero terms.

For each exceptional frequency $\xi$ one has
$$
    \frac1N\sum_{|l|<N}
        |\widehat{\Delta_l^* f}(\xi)|^2
                       \ll m^2\delta_X^2 A_* .
$$
Indeed split each progression into length-$N$ blocks. A block
meets only itself and its two neighbors at these lags. For a
block pair, the unnormalized correlation sequence in $l$ has
squared norm at most $O(N^3m^2\delta_X^2 A_*)$ by Plancherel
on the circle, putting the Fourier supremum bound on one
sequence and the second moment bound on the other. The
additive twist on one sequence only translates its frequency.
Sum the norms over $O(X/N)$ block pairs and normalize the
Fourier coefficient by $16X$. This gives the displayed bound.
Cauchy in $l$ and the total mass $m^{O(1)}$ of $\Lambda$
now bound the exceptional contribution by
$m^{O(1)}T_*^2\delta_X\sqrt{A_*}$. Since
$A_*=\delta_X^{-o(1)}$, both estimates give (21).

The measure gives mass at least $1/X$ per strict occurrence
and the family has size at least $X m^{-O(1)}$. The saving in
(21) absorbs this loss and summation over all the step primes,
positions and pattern tests. Thus for almost every strict pair
the residuals contribute $o(1)$ to (3) by Cauchy and Markov.
The projected parts cost $o(1)$ by (10) and (18), independently
of the gap. Finally let $K_0$ increase and $\theta$ decrease
to remove the common restrictions of §5. Equivalently, take
these limits sufficiently slowly with $X$. This proves (3)
and completes the proof of (1).
