# A sublinear word of the proper-divisor sum given the entire totient residue

At one prescribed remote input of the [disjoint trial](paired-disjoint.md),
give the observer the entire residue of $\varphi(z)$ modulo $2^n$.
Even with this information, **any $o(m)$ leading bits of
$V(z)\bmod 2^n$** are asymptotically fair and independent in mean
conditional total variation. Here $m$ is the bit length of $X$ and
$.001m\le n\le .04m$. The result holds at every physical start,
using all the original rows.

The two parts of the proof use different sources of cancellation.
When $z$ has a very large prime factor, the sum over that prime
reduces to multiplicative character sums. We prove that the
resulting tests for different cofactors are nearly orthogonal,
even if each cofactor chooses its own character. On the remaining
rows we count pairs of factors that agree in both their own
residues and their totient residues.

The cofactor of the very large prime stays hidden in this theorem.
The [word estimate with cofactor disclosure](paired-intact-slot-word.md)
gives a different range and a transition for that extra observation.

## 1. Statement

Write $m=\lfloor\log_2 X\rfloor+1$, $P=m/10$,
$\Pi=\prod_{p\le P}p$ and $N=\lfloor X^{.8}\rfloor$.
Take $r$ uniformly on the integers $N\le r<2N$. We use any
prescribed input $z=z_*+d_0r$ in $[X,5X]$ with the original
stride $d_0=4p_*\Pi$, where $m^3\le p_*\le 2m^3$ is prime.
Put
$$
 \begin{gathered}
  g=(z_*,d_0),\quad H=d_0/g,\quad x=z_*/g,\quad W=z/g=x+Hr,
    \qquad \tau=d_0N/X,\\
  C=g\prod_{p\le P,\ p\mid g}(1-1/p),\qquad
  \chi_0(g)=\mathbf1_{(g,\Pi)=1},\qquad e(t)=\exp(2\pi i t).
 \end{gathered}
$$
We have $(x,H)=1$, $v_2(H)\le3$, $g\le d_0\le X^{.145}$,
$\tau=X^{-.055730\ldots+o(1)}$ and $\tau/H=gN/X$.
The odd part $H_o$ of $H$ is squarefree with prime factors
at most $2m^3$. The original eligible proper divisors give
$$
 V(z)=\sum_{\substack{d\mid z,\ 1<d<z\\(z/d,\Pi)=1}}\varphi(d)
                      =CW-\varphi(z)-\chi_0(g).               \tag{1}
$$
Indeed all primes through $P$ dividing $z$ divide $g$.
Summing first with the endpoints included forces the full
part of $z$ on these primes into $d$, giving $CW$ by the
divisor sum for $\varphi$. Removing the endpoints gives (1).
The integer $C$ satisfies $v_2(C)=o(m)$ and also
$v_2(\varphi(g))=o(m)$. To see this, count
$v_2(p-1)$ at odd primes through $P$ by levels $j\ge1$.
At the first $\lceil2\log_2\ln m\rceil$ levels use $\pi(P)$
per level and above them use $P/2^j$. The extra prime
$p_*$ costs $O(\ln m)$ and the power of two in $g$ is bounded.

**Theorem.** Fix any $0<\kappa\le .04$ and take
$\kappa m\le n\le .04m$. Let $k,w\ge0$ be integers with
$k+w=o(m)$. Give the following observations jointly as
$\mathcal D$.

* Give $\varphi(z)\bmod 2^{n+w}$.
* Give $r$ modulo any prescribed integer $M_0=X^{o(1)}$
  and its interval in any prescribed partition of the rows
  into $X^{o(1)}$ intervals.
* At each prime $p\le Y$ give the valuations at $p$ of
  at most $s$ prescribed integer affine forms in $r$, with
  arbitrary finite caps. The forms and caps may vary by prime.
  Require $(s+1)\ln(2Y)=o(m)$, with $Y\ge2$.

One may include the indicator of
$P^+(W)>X^{.735}/g^3$, where $P^+$ denotes the largest
prime factor and $P^+(1)=1$. For any prescribed odd integer
$l$, even varying with the scale, and any function $\theta$
of the observations, put
$$
                U=\left\lfloor2^k
                   \left\{lV(z)/2^n+\theta(\mathcal D)\right\}
                           \right\rfloor .
$$
Then
$$
 \boxed{\displaystyle
   \mathbb E_{\mathcal D}
   \left\|\mathcal L(U\mid\mathcal D)
          -\operatorname{Unif}\{0,\ldots,2^k-1\}\right\|_{\rm TV}
                                 =o(1).}                       \tag{2}
$$
The bounds are uniform along all sequences satisfying the
stated growth conditions. One may replace $V(z)$ by $CW$,
$W$ or $r$ in the word. The conclusion concerns each choice
separately. In particular the observer may know both
$r\bmod 2^{o(m)}$ and the complete $n$-bit totient residue.

For example, the valuations can include the initial and
terminal records of the [slot estimate](paired-intact-slot-rank.md#7-preserving-the-spectral-estimate)
through $2^J$ for $\ln m=o(J)$, $J^2=o(m)$. They determine
the initial low contributions and predict the genuine omitted
angle to $o(2^{-J/4})$ as proved there. The theorem estimates
one input. It leaves the full comparison with the other
upper contributions open.

## 2. The exponential sum and the retained rows

Fix a loss tolerance $\delta>0$. We will construct a subset
$\mathcal T$ of the original rows of probability $>1-\delta$
for all large $X$, independent of the frequency and the
observations, with the following property.
Write $Q=2^d$ with $\kappa m\le d\le .04m+o(m)$ and
$v_2(L)=o(m)$ for a nonzero integer $L$. For some
$c=c(\kappa,\delta)>0$ and any $|f|\le1$ on residues
modulo $Q$,
$$
 \frac1N\left|\sum_{r\in\mathcal T}
      e(L W/Q) f(\varphi(z)\bmod Q)\right|\ll X^{-c}.         \tag{3}
$$
The same bound holds on inserting a row interval, a prescribed
class of $r$ modulo any $S=X^{o(1)}$, and the indicator of
either branch in the factorization below. The function $f$
is common to the rows of the sum. Section 7 deduces (2)
from this estimate.

Choose $0<\eta<.004$ sufficiently small for the tolerance
and take $\epsilon=\eta^2<\kappa/10$. We use a prime
$$
               X^\epsilon<p_0\le X^\eta,
                       \qquad p_0\equiv3\pmod4.               \tag{4}
$$
Require such a prime in $W$ and forbid any square at a prime
above $X^\epsilon$. The mean count in (4) tends to
$\tfrac12\ln(1/\eta)$ by reciprocal prime summation in the
two odd classes. The variance is at most the mean plus
$o(1)$, since each prime or prime pair imposes one class on
$r$ and the total rounding is $O(X^{2\eta}/N)$. The cost of
no such prime is $O(1/\ln(1/\eta))$ by Chebyshev. Squares
cost $O(X^{-\epsilon}+\sqrt X/N)$. These are estimates on
the original rows.

Use the two branches of the [slot factorization](paired-intact-slot-rank.md#4-separated-factorizations-in-the-remaining-range).
Here are details of a choice with a single ordering of the primes.

* If $p=P^+(W)>X^{.735}/g^3$, take $W=u p$. The threshold
  exceeds $X^{.300}$ for large $X$. In this branch the
  prime $p$ is simple and $p>P^+(u)$. At fixed $u$ these
  prime cutoffs and the input interval are interval conditions.
* Otherwise multiply the primes of $W$ above $X^\eta$ in
  decreasing order through the first crossing of $X^{.25}$,
  giving $v$, and set $u=W/v$. Failure to cross costs
  $\le10\eta+o(1)$. Indeed the part of $W$ supported through
  $X^\eta$ then exceeds $X^{.1}$, and its expected logarithm
  is at most $(\eta+o(1))\ln X$. For this expectation sum
  $(\ln p)(p^{-j}+1/N)$ over powers $p^j\le 5X$ of primes
  through $X^\eta$, using the weighted reciprocal prime sum.
  In the retained factorizations
  $$
                u\gg X^{.265},\qquad v\ge X^{.25}.            \tag{5}
  $$
  If one prime suffices, $u\ge X^{.265}g^2$. Otherwise
  $v\le X^{.5}$ and $u\ge X^{.5}/g$.

In either branch the prime (4) belongs to $u$. Impose also
$$
                   v_2(u),\quad v_2(\varphi(gu))\le B,        \tag{6}
$$
where $B=o(m)$ is a deterministic bound chosen sufficiently
large. This costs $o(1)$ since $u\mid W$,
$\varphi(gu)\mid\varphi(gW)$ and
[the valuation estimate](paired-intact-early.md#3-uniform-valuation-control)
bounds $v_2(\varphi(gW))-v_2(\varphi(g))$ by $(\ln m)^2$
outside $o(1)$ mass. The power of two in $W$ has a geometric
tail by counting in its unit progression. These conditions
are imposed on $u$ itself. In the first branch they leave
the large prime unrestricted inside its interval and class.
This completes the definition of $\mathcal T$.

In the second branch $(gu,v)=1$ and
$\varphi(z)=\varphi(gu)\varphi(v)$. The ordering requires
$P^+(u)<P^-(v)$, where $P^-$ is the least prime factor.
All other restrictions apart from product interval and
congruence are separate conditions. In particular the test
on $v$ requires $P^-(v)>X^\eta$,
$v/P^-(v)<X^{.25}\le v$, and squarefreeness. Together these
conditions give exactly one factorization of each retained
input.

## 3. A character estimate with two dyadic factors

We need a variant of
[the marked-factor estimate](paired-intact-early.md#2-a-short-sum-for-a-marked-factor).
Here a character on the integer itself can have a large dyadic
conductor. Put $b=\lfloor\epsilon m/100\rfloor$ and $K=2^b$.
Let $\chi$ be any multiplicative character modulo $H_o2^a$
with $0\le a\le .05m$ and $\psi$ a character modulo $K$ with
conductor $2^\beta>\sqrt K$. For
$X^\epsilon/2\le P'\le X^\eta$,
$|\lambda|\le X^{.06}$ and any subinterval $I$ of
$[P',2P']$, we claim
$$
 \left|\sum_{\substack{t\in I\\t\equiv3\bmod4}}
    \chi(t)\psi((t-1)/2)t^{i\lambda}\right|
                        \ll_\epsilon P' X^{-c_0}               \tag{7}
$$
for some $c_0=c_0(\epsilon)>0$. The sum is over integers.

### Differencing and a root count

Write $U_0=P'$ and $k_0=\lceil200/\epsilon\rceil$.
Split $H_o$ greedily into $k_0$ coprime factors
$d_j\le X^{\epsilon/100}$, padding by ones. Each finished
block apart from the last can be taken above
$X^{\epsilon/200}$ since the individual primes have
polynomial size in $m$. For integers $t_j\ge2$ use
independent shifts
$$
     s_j=2^{t_j}d_j h_j,\qquad
        1\le h_j\le M_j=\lfloor D/(2^{t_j}d_j)\rfloor,
                   \qquad D\le U_0 .
$$
By inequality (D) in [the marked-factor estimate](paired-intact-early.md#differencing),
the $2^{k_0}$-th power of the sum normalized by $U_0$ is
bounded up to a constant depending on $k_0$ by
$\sum_j 1/M_j$ plus the mean absolute normalized final
difference sum. Indeed each step removes a common periodic
weight by Cauchy on translates, then differences the remaining
factors. The odd local characters have periods dividing the
chosen shifts, including their zero values at nonunits.
The argument leaves all shifted variables in $I$.
The congruence $t\equiv3\bmod4$ is preserved.
Write $s_E=\sum_{j\in E}s_j$, $\sigma_E=(-1)^{|E|}$ for
subsets of the indices, allowing conjugation of the entire
sum.

We use the following elementary bound. A polynomial of
degree at most $D_1\ge1$ with dyadically integral rational
coefficients, some coefficient of valuation at most $A$,
has all its roots modulo $2^l$ in at most $D_1$ classes
modulo $2^{\lfloor(l-A-1)/D_1\rfloor}$ when $l>A+1$.
Indeed if there were $D_1+1$ distinct such classes,
interpolate at a root in each. Every Lagrange denominator
has valuation at most $l-A-1$, so every coefficient would
be divisible by $2^{A+1}$. Here $A$ is integral.

### Smaller dyadic conductor on the integer

First set $\lambda=0$ and $D=U_0$. Write $2^\alpha$
for the conductor of the dyadic part of $\chi$.
Suppose $\alpha\le\epsilon m/8$ and take $t_j=2$ for
every $j$. For sufficiently small fixed $\nu>0$, except
on a fraction $O_{k_0}(X^{-\nu})$ of the choices, the
subset sums $s_E$ are distinct modulo $2^{\lfloor\nu m\rfloor}$.
For each collision fix all variables but one with nonzero
coefficient, then count one class of that variable modulo
$2^{\lfloor\nu m\rfloor-2}$.

The differenced summand is periodic of period $2^R$ with
$R=\max(\alpha,\beta+1)$. In a complete period group
$t$ under translations $t\mapsto t+2^h j$ where
$h=\lceil R/2\rceil+1$. On $1+2^v u$ for $v\ge2$ and
$2v\ge r_1$, a character of conductor $2^{r_1}$ equals
$e(A 2^v u/2^{r_1})$, with $A$ odd if $v<r_1$.
This follows from multiplication and primitivity. In
the trivial restriction one may take $A=0$.
Apply this fact with $v=h$ for the first character and
$v=h-1$ for the second. The translated sum vanishes unless
$$
 A2^{R-\alpha}\sum_E \frac{\sigma_E}{t+s_E}
  +B'2^{R-\beta}\sum_E \frac{\sigma_E}{t+s_E-1}
                      \equiv0\pmod {2^{R-h}}.                 \tag{8}
$$
The second denominators have valuation one. The coefficient
$A$ is odd if $R=\alpha$, and $B'$ is odd if $R=\beta+1$.

Clearing all denominators gives a polynomial of degree
at most $D_1=2^{k_0+1}$. Some coefficient has valuation
at most $1+D_1\lfloor\nu m\rfloor$. To see this, evaluate
at a pole from the first family if $R=\alpha$, and from
the second otherwise. The distances to the other family
are odd and all same-family distances have valuation
at most $\lfloor\nu m\rfloor$. Thus the root bound, with
$\nu$ sufficiently small in terms of $\epsilon,D_1$, gives
a power saving in the proportion satisfying (8), since
$R>\epsilon m/201$ for large $X$. The remainder after
complete periods costs $O(2^R/U_0)$ after normalization.

### Larger dyadic conductor on the integer

If $\alpha>\epsilon m/8$, put $r_1=\lfloor\epsilon m/16\rfloor$
and choose
$$
     \sum_j t_j=\alpha-r_1,\qquad t_1=b+1,\qquad
              c_1(\epsilon)m\le t_j\le\epsilon m/40
$$
for some $c_1(\epsilon)>0$. Distribute the remainder nearly
equally among the other $k_0-1$ indices. The first shift
removes $\psi$. The remaining character acts on
$$
                     G(t)=\prod_E(t+s_E)^{\sigma_E}.
$$
Set $T=\sum_j v_2(s_j)$. Except on a fraction
$O_\epsilon(X^{-c_2})$ for some $c_2>0$, we have
$T\le\alpha-r_1+r_1/4$ by the geometric tails for the
$h_j$. On odd arguments $G(t)-1$ is $2^T$ times a rational
function with integral coefficients and odd denominator.
Indeed its numerator vanishes when any formal shift is
set to zero, so is divisible by the product of the shifts.
Also
$$
    G'(t)/G(t)=\sum_E\frac{\sigma_E}{t+s_E}
       \equiv k_0!\,t^{-k_0-1}\prod_j s_j
                         \pmod {2^{T+\min t_j}} .
$$
Expand the reciprocals in powers of the shifts. Only terms
using every shift survive, and the displayed term is the
one of least degree. Thus the derivative ratio has valuation
exactly $T+v_2(k_0!)$ for large $X$.

The character of $G(t)$ has period $2^{r_1}$ since
$T+r_1\ge\alpha$. Group a complete period by translations
of size $2^h$, $h=\lceil r_1/2\rceil$. We have
$$
       G(t+2^h j)/G(t)
             \equiv1+2^h j G'(t)/G(t)\pmod{2^\alpha}
$$
because $T+2h\ge\alpha$. As $h+T+v_2(k_0!)<\alpha$,
primitivity gives a nontrivial linear character of $j$.
It sums to zero. Again the period remainder saves a power.

### The real frequency

The estimates for zero real frequency hold on every
subinterval and hence by partial summation persist for
$|\lambda|\le X^\zeta$ with some $0<\zeta<\epsilon/100$.
For larger $|\lambda|$, take
$t_j=\lceil\epsilon m/50\rceil$ and
$$
                 D=U_0(X^{\zeta/2}/|\lambda|)^{1/k_0}.
$$
All $M_j\gg X^{\epsilon/2}$. The character $\psi$ cancels
and $G(t)\equiv1\bmod 2^a$ by the shift product divisibility.
Except on a fraction $O_{k_0}(X^{-\zeta/(4k_0)})$ all shifts
exceed $D X^{-\zeta/(4k_0)}$. The real phase left is
$\lambda\sum_E\sigma_E\ln(t+s_E)$. Its derivative is
monotone of constant sign and has absolute value comparable
to $|\lambda|\prod_j s_j/U_0^{k_0+1}$ by iterated integration.
This lies between constant multiples of $X^{\zeta/4}/U_0$
and $X^{\zeta/2}/U_0$. The first derivative estimate on
the progression $3\bmod4$, as in
[the real-frequency argument](paired-intact-early.md#larger-real-frequencies),
bounds the sum by $O_{k_0}(U_0 X^{-\zeta/4})$. This
completes (7).

## 4. Counting simultaneous residues

Consider the second branch of §2. In one dyadic range
$A\le u<2A$, subdivide the $u$ interval by a geometric grid
of ratio $1+\tau$. Call its pieces boxes. Let $E_u$ count
ordered pairs $u,u'$ in the same box, over all boxes of
this range, satisfying the separate restrictions on $u$
and the three congruences
$$
    u\equiv u'\pmod H,\quad u\equiv u'\pmod Q,\quad
           \varphi(gu)\equiv\varphi(gu')\pmod Q .
$$
Include $(u,H)=1$. We claim for some $c_3=c_3(\eta)>0$,
$$
                   E_u\ll \frac{\tau A^2}{H Q} X^{-c_3}.      \tag{9}
$$
This is a power saving over just counting the first
two congruences.

Choose one prime (4) in each $u$ by a deterministic rule.
Split each collision class by $e_0=v_2(u)$,
$f_0=v_2(\varphi(gu))$ and the dyadic range
$[P',2P')$ of this prime $p_0$. The cost by Cauchy is
polynomial in $m$ since at most polynomially many groups
occur. Write $u=2^{e_0}a p_0$ within a group. We have
$f_0\ge1$ and
$$
          \frac{\varphi(gu)}{2^{f_0}}
          =\frac{\varphi(g2^{e_0}a)}{2^{f_0-1}}
                 \frac{p_0-1}2 .
$$
A collision imposes equality of the odd products $a p_0$
modulo $L'=H_o2^{d-e_0}$, and of the displayed odd parts
modulo $K$, since $d-f_0\ge b$ by (6).

In this positive count replace each $p_0$ by any integer
$t\in[P',2P')$ with $t\equiv3\bmod4$ and $(t,H_o)=1$.
Keep the factor $(t-1)/2$ in the second product even for
composite $t$. Allow every $a$ in $[A_0/2,2A_0]$ with
$(a,L')=1$ and $v_2(\varphi(g2^{e_0}a))=f_0-1$, where
$$
        A_0=A/(2^{e_0}P')\gg X^{.26-o(1)}
$$
by (5). No pair from the original count is lost.

To sum across boxes put $R=\lfloor1/\tau\rfloor$ and
$$
  F_R(t)=\left|R^{-1}\sum_{j=0}^{R-1}e(jt)\right|^2
         =\sum_{|j|<R}\omega_j e(jt),\qquad
                  \omega_j=R^{-1}(1-|j|/R).
$$
Two original products in the same box have
$|\ln(at/a't')|\le\tau$, so
$F_R(\ln(at/a't')/8)\ge4/\pi^2$ by the geometric sum.
Each original pair is counted in only one box.
Apply character orthogonality to the two product congruences
and expand this nonnegative majorant. Up to an absolute
constant the bound for the group is
$$
  \frac1{\varphi(L')\varphi(K)}
    \sum_{\chi\bmod L',\ \psi\bmod K}\sum_{|j|<R}\omega_j
     \left|P_{\chi,\psi}(\lambda_j)
                   B_{\chi,\psi}(\lambda_j)\right|^2 ,
                   \qquad \lambda_j=2\pi j/8 .
$$
Here $P_{\chi,\psi}$ is the sum in (7), and
$$
 B_{\chi,\psi}(\lambda)=
     \sum_a\chi(a)\psi(\varphi(g2^{e_0}a)/2^{f_0-1})a^{i\lambda}
$$
on the indicated set of $a$. The frequencies are below
$X^{.06}$ in absolute value. For each $\psi$,
$$
 \begin{aligned}
 \frac1{\varphi(L')}\sum_{\chi,j}\omega_j
                 |B_{\chi,\psi}(\lambda_j)|^2
 &\le\sum_{\substack{a,a'\in[A_0/2,2A_0]\\a\equiv a'\bmod L'}}
               F_R(\ln(a/a')/8)\\
 &\ll A_0\left(1+\sum_{h\ge1}
               \min(1,(A_0/(R L'h))^2)\right)
    \ll \frac{\tau A_0^2}{L'} .
 \end{aligned}
$$
Indeed $|\ln(a/a')|/8<1/2$ and $R L'\ll X^{.245}\ll A_0$.
In the $P$ factor apply (7) at conductors of $\psi$ above
$\sqrt K$, and use $O(P')$ for the other $O(\sqrt K)$
characters. The resulting bound is
$$
     \ll \frac{\tau A_0^2(P')^2}{L'}
                        (X^{-2c_0}+K^{-1/2}).
$$
Since $A_0 P'=A/2^{e_0}$ and $H/H_o\le8$, this proves
(9) after absorbing all polynomial factors.

## 5. The sum on balanced products

Continue in the same dyadic range. Put $A'=X/(gA)$.
For each box of $u$ all possible $v$ lie in a common
interval of length $O(\tau A')$, since the product window
has relative width $O(\tau)$. We can keep the exact
product constraints inside this rectangle. At each $u$
the required $v$ form an interval, including any extra
interval condition on $r$. Expand this interval indicator
on a cyclic group of size $O(X)$ large enough to contain
the variables. At signed frequency $j$ the normalized
coefficient is $O((1+|j|)^{-1})$ uniformly in the endpoints.
Thus this expansion costs $O(m)$ in total absolute weight,
with the two variables separated. The condition
$P^+(u)<P^-(v)$ has the same expansion in the integer
difference of the two prime factors. This leaves bounded
separate weights on rows and columns. All the expansions
are taken only after defining the original sum on the
rectangle, so the extended formula for a summand need
only be correct on the original support.

Choose a unit class for $u\bmod H$, which fixes the unit
class of $v$ by $uv\equiv x\bmod H$. An extra condition
on $r\bmod S$ is enforced by further splitting both
classes modulo $HS$, costing at most $S^2=X^{o(1)}$
refinements. In each pair of classes group the $u$ by
$D=\varphi(gu)\bmod Q$. Then $f(D\varphi(v)\bmod Q)$ is
a bounded column weight. Group the remaining arguments
$u,v$ by residue modulo $Q$. The matrix with entries
$e(Lij/Q)$ on these residues has counting operator norm
$\sqrt{Q(L,Q)}$ by orthogonality. The squared norm of
each grouped vector is bounded by the count of ordered
collisions in its residue classes, since every weight
has modulus at most one.

Sum by Cauchy over the boxes, compatible classes and tags
$D$ for each refinement and separated term. The total row
collision count is bounded by (9). On the column side a
single class and box has at most
$$
                       O((\tau A'/H)^2/Q)
$$
collisions, by spacing modulo $[H,Q]$, since $(H,Q)\le8$
and $\tau A'/H\gg X^{.05}$ by (5). There are
$O(1/\tau)$ boxes, at most $H$ compatible classes and
at most $Q$ tags. Consequently the entire range costs
$$
   X^{o(1)}\sqrt{Q(L,Q)}
      \left(\frac{\tau A^2}{H Q} X^{-c_3}
                   \frac{\tau (A')^2}{H}\right)^{1/2}
                 \le N X^{-c_3/2+o(1)}
$$
since $\tau AA'/H=N$ and $(L,Q)=X^{o(1)}$. The $O(m)$
dyadic ranges preserve a power saving. This proves (3)
in the second branch.

## 6. The sum with one very large prime

Here $W=u p$, $p>X^{.735}/g^3$, $p>P^+(u)$, and
$\varphi(z)=\varphi(gu)(p-1)$. For fixed $u$ put
$$
 M_u=\varphi(gu),\qquad Y'=X/(gu),\qquad
 R'=\tau Y'/H=N/u,\qquad U_1=\lfloor X^{.245}/g\rfloor .
$$
The primes lie in an interval in $[Y',5Y']$ of length
$O(\tau Y')$ in the class $x/u\bmod H$. A prescribed class
of $r$ modulo $S$ further splits this into at most $S$
classes modulo $HS$. Nonunit classes have no primes of this size.

### Reduction to complete multiplicative character sums

For this $u$ define
$$
 \mathcal K_u=\max_{\chi\bmod Q}
   \left|\mathbb E_{t\bmod Q,\ t\ \mathrm{odd}}
          \chi(t)e(L u t/Q) f(M_u(t-1)\bmod Q)\right|,       \tag{10}
$$
where the characters are multiplicative. We claim that the
signed sum over primes in (3) at fixed $u$, for any of the
intervals and classes above, has absolute value at most
$$
                      R' X^{o(1)}(X^{-.003}+\mathcal K_u).    \tag{11}
$$
This is an unnormalized sum. The same function $f$ occurs
for all $u$ and all the classes.

Keep the odd part $H'$ of $HS$ as the progression modulus
and include the two-part condition on the prime inside the
kernel $e(Lut/Q) f(M_u(t-1)\bmod Q)$ on the units modulo $Q$.
Indeed the required power of two divides $Q$, and the
indicator of an odd class modulo this power is a coset
indicator on the units. Its multiplicative Fourier coefficients
have absolute sum one by orthogonality on the quotient.
Every multiplicative Fourier coefficient of the modified
kernel is therefore bounded by $\mathcal K_u$.
Extend the kernel by zero on even integers.

Use the von Mangoldt weight first, extending the same kernel
to all odd integers in the convolution. Vaughan's identity is
$$
 \Lambda=\mu_{\le U_1}*\log-\mu_{\le U_1}*\Lambda_{\le U_1}*1
             +\Lambda_{\le U_1}+\mu_{>U_1}*\Lambda_{>U_1}*1 ,
$$
where $*$ is Dirichlet convolution and the subscripts
restrict the argument. This follows from $\Lambda*1=\log$
and $\mu*1=\mathbf1_{\{1\}}$. The isolated short term
misses the interval. In each of the first two terms fix
the short index $a\le U_1^2$, necessarily odd and coprime
to $H'$. Its coefficient is at most $1+\ln a$ in absolute
value by $\sum_{d'\mid a}\Lambda(d')=\ln a$. The remaining
variable is in a progression of step $H'$ with at most
$O(R'/a+1)$ terms. On every complete period of length $Q$
in the index, the average of the kernel is at most
$\mathcal K_u$ in absolute value since the step and the
fixed multiplier are odd. The remainders cost at most
$O(U_1^2 Q)$ in total apart from powers of $m$. Here
$$
           R'\gg X^{.535}/g^2,\qquad
           U_1^2 Q\le X^{.53+o(1)}/g^2 .
$$
The first term's logarithmic weight is harmless by partial
summation since these estimates hold on every subinterval.

In the last term write the argument as $a b'$ with both
factors above $U_1$. The separate coefficients are
$\mu(a)$ and $\sum_{d'\mid b',\ d'>U_1}\Lambda(d')$,
bounded in modulus by $O(m)$. In dyadic ranges $a\asymp A$,
$b'\asymp A'$ with $AA'\asymp Y'$, split the first range
into $O(1/\tau)$ intervals of length $O(\tau A)$.
Each requires $b'$ in a common interval of length
$O(\tau A')$. Keep the exact product window by the
separated interval expansion of §5. At fixed compatible
classes modulo $H'$ the index lengths have upper parameters
$$
           T_1=\tau A/H',\qquad T_2=\tau A'/H',
                 \qquad T_i\gg X^{.045-o(1)} .
$$
Only odd factors contribute. On the units modulo $Q$ the
matrix of the modified kernel at the product of the two
residues has counting operator norm at most $Q\mathcal K_u$.
Indeed inverting one input turns it into a convolution,
diagonalized by the multiplicative characters. Grouping
terms by residue modulo $Q$ gives vectors of norms
$O(T_i/\sqrt Q)$ for bounded separated coefficients, by
spacing since $H'$ is odd and the length parameters exceed
$Q$. Thus each separated term costs $O(T_1T_2\mathcal K_u)$.
Summing over at most $H'$ compatible classes and all boxes
costs $O(R'\mathcal K_u)$ per dyadic pair apart from logs.

Removing prime powers costs $O(m^2\sqrt{Y'})$, with
$\sqrt{Y'}/R'\ll X^{-.1675}g^{1/2}$.
Partial summation removes the log weight at primes.
These bounds prove (11).

### Comparing the maximizing characters across cofactors

Group the $u$ by $s_0=v_2(M_u)\le B$ and put
$h_u=M_u/2^{s_0}$, an odd integer. For each $u$ choose a
maximizer $\chi_u$ in (10). Change variables
$y=h_u(t-1)\bmod Q$. This is a bijection from the units
to the even residues. The common bounded test in the
group is now $f(2^{s_0}y\bmod Q)$. Up to a constant
of modulus one the vector being tested is
$$
          K_u(y)=\chi_u(h_u+y)e(L u h_u^{-1}y/Q),
$$
where inverses are modulo $Q$. For two indices in this
group put $a=L(u/h_u-u'/h_{u'})$. If $v_2(a)\le d/4$,
then, independently of the two maximizing characters,
$$
 \left|\mathbb E_{y\bmod Q,\ y\ \mathrm{even}}
                     K_u(y)\overline{K_{u'}(y)}\right|
                                    \ll 2^{-d/10}.             \tag{12}
$$
Indeed group by translations of size $2^{\lceil d/2\rceil}$.
As in (8) the characters restrict to additive ones on
the corresponding multiplicative subgroup. A nonzero
average requires
$$
              a+\frac{b_1}{h_u+y}-\frac{b_2}{h_{u'}+y}
                         \equiv0\pmod{2^{\lfloor d/2\rfloor}}
$$
for fixed coefficients determined by the characters.
Clearing the two odd denominators gives a quadratic with
leading coefficient $a$. By the root bound in §3 all
solutions lie in at most two classes modulo
$2^{d/8-O(1)}$. This proves (12).

For each fixed $u'$ the total harmonic mass $\sum 1/u$
of exceptional $u$ in the group is $O(X^{-c_4})$ for
some $c_4>0$. Indeed $v_2(L)=o(m)$, so exceptionality
implies
$$
           u/h_u\equiv u'/h_{u'}\pmod {2^{\lfloor d/8\rfloor}} .
$$
Choose one prime $p_0$ of (4) and write $u=b_0 p_0$.
Then $s_0\ge1$ and
$$
             h_u=h_0(p_0-1)/2,\quad
            h_0=\varphi(g b_0)/2^{s_0-1}\quad\text{odd}.
$$
At fixed $b_0$ put $e_0=v_2(b_0)\le B$. Dividing the
congruence by $2^{e_0}$ fixes $p_0/((p_0-1)/2)$ modulo
$2^{\lfloor d/8\rfloor-e_0}$ if compatible. This fixes
$(p_0-1)/2$ itself, since the ratio is two plus the
inverse of that odd number. In each dyadic range
$P_0\le p_0<2P_0$ the harmonic mass is at most
$O(1/P_0+2^{-\lfloor d/8\rfloor+e_0})$ by integer counting.
Sum over $P_0\gg X^\epsilon$ and over $b_0$ with weight
$1/b_0$ to obtain the claim.

Choose phases making the tested inner products nonnegative.
Cauchy against the common bounded test gives
$$
 \left(\sum_{u:\ v_2(M_u)=s_0}\frac{\mathcal K_u}{u}\right)^2
 \le\sum_{u,u'\ \mathrm{in\ group}}
                \frac{|\langle K_u,K_{u'}\rangle|}{u u'}
       \ll m^2 2^{-d/10}+m X^{-c_4}.
$$
There are only $O(m)$ groups. Since $R'=N/u$, summing
(11) gives a power saving even after summing the
$X^{o(1)}$ progression refinements. This completes (3).

## 7. Returning to the conditional word

For each possible observation $\mathcal D$ choose any subset
of the $2^k$ words. We bound the probability of membership
minus its conditional uniform target, averaged over the
observations. Taking the maximizing subset at each observation
gives exactly the left side of (2).

### An exact Fourier expansion on the dyadic grid

By (1), translating by the known totient and constant terms
reduces the test to the word of $lCW/2^n$ with a rotation
depending on the data. For a residue $t\bmod 2^n$, let
$F(t,\mathcal D)$ be the chosen membership indicator at
$t/2^n+\theta'(\mathcal D)$ minus the fraction of words
chosen. It has modulus at most one and its mean over $t$
is exactly zero. Indeed each word corresponds to a cyclic
interval of exactly $2^{n-k}$ consecutive grid points,
including with the rotation and the half-open convention.
Its normalized Fourier coefficients satisfy
$$
   \widehat F(h,\mathcal D)=0\quad(2^k\mid h),\qquad
   |\widehat F(h,\mathcal D)|\le
         \min(1,2^k/|h|)\quad(0<|h|\le2^{n-1}) .             \tag{13}
$$
For nonzero frequencies both claims follow by the geometric
sum on a single interval and summation over the chosen words.
The zero coefficient vanishes by centering. In particular
the **sum of the individual suprema** is $O(m2^k)=X^{o(1)}$,
and every contributing frequency has $v_2(h)<k=o(m)$.
The case $k=0$ is immediate.

### Supplying the prime valuations

We approximate this bounded test in its valuation coordinates
before expanding the frequencies. Here $t$ and every other
observation are parameters. The resulting approximation is a
sum of $X^{o(1)}$ terms, each depending on the valuation
coordinates only through a class of $r$ modulo some
$M=X^{o(1)}$. Its mean absolute error on the original rows
is $o(1)$, uniformly even when the other parameters vary with
the row. We include the details to ensure this error is paid
only once.

At each prime remove the deterministic digits of each form.
For a nonzero slope $A$ with $p^u\parallel A$, if the
intercept is divisible by $p^u$ the additional levels after
division by $p^u$ have a unit slope. Otherwise the valuation
is fixed. Constant forms give fixed data. A hit at additional
depth $i\ge1$ among all the forms thus uses at most $s$
classes modulo $p^i$. Apply the
[prime-block expansion](paired-intact-slot-rank.md#6-truncating-the-record-at-odd-primes),
now also at 2. In block $j\ge0$ use
$$
          Y^{2^{-j-1}}<p\le Y^{2^{-j}},\qquad
          R_j=\lceil C_0(s+a+j)\rceil ,
$$
stopping when the upper endpoint is below two. Choose
$a\to\infty$ so slowly that $(s+a)\ln(2Y)=o(m)$.

At each prime evaluate first at zero additional levels,
then telescope by increasing the simultaneous cap one level
at a time, respecting all original caps. In each block
retain terms with total additional depth less than $R_j$.
The omitted part is bounded on tests of supremum norm one by
$$
 E_j=\sum_{\sum i_p=R_j}\prod_{p:\ i_p>0}
       2\mathbf1_{\{\text{some form hits depth }i_p\}} .
$$
Indeed order the primes and telescope the first coordinate
that takes the depth to or past the threshold from its first
excluded level to its full cap, leaving the later coordinates
exact. The block differences before it and this telescoped
difference each cost at most two and require the indicated
hits. For all blocks together the positive error bound is
$\prod_j(1+E_j)-1$, by expanding each truncated operator
about the exact evaluation.

Under independent uniform residues at the primes,
$$
 \mathbb E E_j
   \le (3/2)^{-R_j}\prod_{p\ \mathrm{in\ block}}
       \left(1+2s\sum_{i\ge1}(3/(2p))^i\right)
   \le (3/2)^{-R_j}\exp(O(s)).
$$
This uses bounded reciprocal prime mass in each block,
and works at two. For $C_0$ large the mean total error
is $o(1)$ by independence across blocks. The modulus of
each term in both expansions is at most
$$
     \prod_j Y^{2^{-j}R_j}
          =\exp(O((s+a+1)\ln(2Y)))=X^{o(1)}.
$$
The list of depths is determined by its modulus. At a
fixed modulus $M$ one can use at most $M$ residue classes,
and each mixed difference costs at most
$2^{\omega(M)}\le M$ evaluations with signs. Thus the
number of terms including all these choices is $X^{o(1)}$.
Counting each class on the original interval with one
rounding unit transfers the mean positive error bound
with additional cost $X^{o(1)}/N$. This proves the asserted
approximation. At hypothetical records use any fixed
extension by the same kind of centered word test.

### Completion

Discard the complement of $\mathcal T$ at cost at most
$\delta$ in the centered test. Use the valuation approximation
on the retained rows at cost $o(1)$. In each evaluation
split also by the given interval, branch and class modulo
$M_0$. The number of choices and the resulting row modulus
are still $X^{o(1)}$. Each Fourier coefficient in (13)
is now a function only of $\varphi(z)\bmod 2^{n+w}$.
After dividing by its uniform bound in (13) this function
is an allowed $f$ in (3). In particular it is fixed before
splitting the large prime into its compatible classes.

For $t=lCW\bmod 2^n$ take $d=n+w$ and $L=2^w h l C$
in (3). Its valuation is $o(m)$, by (13) and the estimate
of $v_2(C)$. The total retained contribution is therefore
$X^{-c+o(1)}$ after summing all terms and frequencies.
The same proof uses $C=1$ for the word of $W$.
For the word of $r$ write $H=2^{a_0}H_o$ and take an odd
inverse $b_0$ of $H_o$ modulo $2^n$. Then
$$
                r/2^n\equiv b_0(W-x)/2^{n+a_0}\pmod1 .
$$
Use $d=n+w+a_0$ and $L=2^w h l b_0$, absorbing the
constant rotation. The smaller totient residue is still
known as a function of the residue modulo $2^d$.

The limsup of the conditional total variation is thus at
most $\delta$ for every fixed $\delta>0$, proving (2).
The power in (3) depends on the loss tolerance, so this
argument does not give vanishing error for a fixed positive
fraction of $m$ bits.

## 8. Sharpness without cofactor disclosure

The restriction $k=o(m)$ in (2) is sharp in order. If
$k\ge cm$ for any fixed $c>0$, knowledge of just
$\varphi(z)\bmod 2^n$ already obstructs the conclusion
on a positive proportion of physical starts. A related
obstruction applies to the joint law of two words even
when no information is supplied.

Keep $n$ in the range of §1, with $cm\le k\le n$.
Fix the step, gap, remote column and trial offset of the
[disjoint trial](paired-disjoint.md#1-the-statistic).
Write $\mathbb E_{\rm start}$ for the average over the
allowed initial multiples of four in $[.852X,.878X]$.
At each such start use the original uniform rows. Let
$D_1$ denote the left side of (2), allowing any of the
observations in §1 provided the $n$-bit totient residue
is supplied. Let $D_2$ be the total variation distance of
$$
   \left(\left\lfloor2^k\{V(z)/2^n\}\right\rfloor,
         \left\lfloor2^k\{\varphi(z)/2^n\}\right\rfloor\right)
$$
from two independent uniform words, without conditioning
on any observations. Then
$$
 \liminf_{X\to\infty}\mathbb E_{\rm start} D_1
          \ge -\ln(1-c),\qquad
 \liminf_{X\to\infty}\mathbb E_{\rm start} D_2
          \ge -\ln(1-c/2).                                  \tag{14}
$$
The first bound allows every multiplier and rotation in §1
and also holds for the words of $CW$, $W$ and $r$.

For fixed $0<\beta<\rho<1/2$ let $E$ be the event
$$
       z=a p,\qquad p\text{ prime},\qquad
                X^{1-\rho}<p\le X^{1-\beta}.
$$
Here $a\le5X^\rho$, $p$ is unique and $(p,a)=1$.
At each fixed row, varying the start gives $z$ in a
progression of length $\asymp X$ and step 12. All primes
in the indicated range are coprime to 12, so reciprocal
prime summation with total rounding error $O(X^{-\beta})$
gives
$$
          \Pr_{\rm start,\,r}(E)
                    =\ln\frac{1-\beta}{1-\rho}+o(1).
$$
Put $C_a=a\prod_{q\le P,\ q\mid a}(1-1/q)$, with the
product over primes. This is an integer in $[1,a]$. On
$E$, formula (1) gives
$$
        \varphi(z)=\varphi(a)(p-1),\qquad
        V(z)=C_a p-\chi_0(a)-\varphi(a)(p-1).                 \tag{15}
$$

For $D_1$ take $\rho<c$ and restrict to
$v_2(\varphi(z))\le B_1=\lceil(\ln m)^2\rceil$ at cost
$o(1)$ in the start average. Indeed at each row the
average of this valuation over starts is $O(\ln m)$.
Enlarge the sum to all $z\le5X$ and use the bounded
mean of $v_2(z)$ and the
[weighted reciprocal prime bound](paired-intact-early.md#3-uniform-valuation-control)
for $\sum_{q\mid z,\ q\text{ odd prime}} v_2(q-1)$.

Given the totient residue, each candidate $a\le5X^\rho$
with $v_2(\varphi(a))\le B_1$ permits at most $2^{B_1}$
residues $p\bmod2^n$ by (15). Each determines $V(z)$
and $z$ modulo $2^n$. For the other words, a residue
of $z$ permits at most eight residues of $r$ modulo
$2^n$, since $v_2(d_0)=3$. These determine $W$ and $CW$
at the same precision. Thus after the prescribed
multiplication and rotation there is an observable set
of $O(X^\rho 2^{B_1})=o(2^k)$ possible words covering
the entire restricted event. Take its conditional
probability minus its uniform probability and average.
This gives the first bound in (14) on letting
$\beta\downarrow0$ and $\rho\uparrow c$.

For $D_2$ take $\rho<c/2$. Writing $v=V(z)/2^n$ and
$t=\varphi(z)/2^n$, eliminate $p$ from (15) to get
$$
        \varphi(a)v-(C_a-\varphi(a))t
                 =\varphi(a)(C_a-\chi_0(a))/2^n .
$$
The two words specify the left side modulo one to within
$2a\,2^{-k}$ by using the left endpoints of their cells.
For each candidate $a$ the probability of this test under
independent uniform words is $O(a2^{-k})$. Indeed choose
independent uniform points in the two cells. This changes
the left side by at most a further $2a\,2^{-k}$ and gives
a uniform angle modulo one since $\varphi(a)\ne0$.
The union over $a\le5X^\rho$ has uniform probability
$O(X^{2\rho}2^{-k})=o(1)$ and actual probability at least
$\Pr(E)$ in the start average. Let $\beta\downarrow0$ and
$\rho\uparrow c/2$ to conclude. Both tests use the union
over candidate cofactors, so neither needs the actual
cofactor as an observation.
