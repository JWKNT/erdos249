# Replacing a pair by a signed sum at two nearby ranges of multipliers

There is a tradeoff in the [earlier-bit test](narrow-prime-collisions.md).
If we allow a pair to be replaced by a signed collection
of disjoint pairs, the required earlier length can be **any power**
$X^\epsilon$ with bounded support, or a **power of $\ln X$**
with $O(\ln X/\ln\ln X)$ pairs. The two ranges of centers can
be much farther apart than the earlier length. A two by two
determinant removes one range.

All constituent pairs have equal incoming totients and a common
prime in the two adjacent slots. One or three pairs on each side,
called pivots, supply the first split and odd pairing. The two
sides of each comparison have **disjoint supports**. Only the
pivots need prime predecessors. This does not settle
the test for two disjoint single pairs.

## 1. Statement

Use integer scales $X$, $L=\ln X$ and set
$$
 h=\lfloor\log_2 L\rfloor,\quad A=2^h,\quad
 D=\lceil\log_2(8X)\rceil,\quad d=D+1+h,\qquad
 N=\lfloor 2.5X\rfloor.
$$
For an ordered pair $e=(n,n')$ write
$$
 R(e)=P_{n+D}-P_{n'+D},\quad H(e)=s_{n+D}-s_{n'+D},
 \qquad B(e)=P_{n-1}-P_{n'-1},
$$
where $a_i=\varphi(i)/2$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$
and $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$. Extend the functionals
linearly to signed sums of pairs. Use either
$$
 Y=\lfloor X^\epsilon\rfloor\quad(0<\epsilon<1\text{ fixed}),
 \qquad\text{or}\qquad Y=\lfloor L^C\rfloor
$$
for a sufficiently large absolute constant $C$. Take
$T=10Y$ and $t=\lceil 6L/\ln Y\rceil$.

At every large scale, for $\gg X/L$ depths $K\in[X,1.03X]$
there are two disjoint sums $E_1,E_2$ of one or three pivots
each, and two nonzero signed corrections $Z_1,Z_2$, each using
at most $2t$ pairs with coefficients $\pm1$. For a fixed depth
all centers in these four expressions are distinct, in
$[2.4X,2.7X]$. Every constituent pair satisfies
$$
 \varphi(n)=\varphi(n'),\quad
 |n-n'|\le X/A^{.1},\quad
 p\mid n+D+1,\quad p\mid n'+D+2
$$
for a common prime $p\in(e^{500h},e^{2000h}]$.
Every fixed integer eventually divides each gap.

Compare $E_1\pm Z_1$ with $E_2\pm Z_2$ for all four choices of
signs. Each signed sum has odd current pairing at $K$ using the
positions $n-1-K,n'-1-K$. Each has the same first
split at some $h/4<m\le h$ at depth $K$, moving to $m+1$ at
$K+1$, with exact doubling of both the label and tail differences.
The signed sums agree in both early labels modulo $A$ and in
$R$ modulo $2^d$. In particular their earlier fractions agree as in
[the power-sized comparison](power-block-collisions.md#1-the-theorem).

**Test.** The series $S=\sum_{j\ge1}2^{-j}\varphi(j)$ is irrational
if and only if at unbounded scales at least one comparison splits
by bit $T$, that is,
$$
      2^T\nmid R(E_1+\sigma Z_1)-R(E_2+\tau Z_2)                \tag{1}
$$
for some $\sigma,\tau\in\{-1,1\}$. At the witnessing scales in the
irrational direction at least two of the four comparisons split,
for every selection by the construction below.
Only the $T$ entries ending at each delayed endpoint are needed
to check (1). We do not know how to force (1) unconditionally.

## 2. Small multipliers with prime placements fixed in advance

Take a fixed $k$ large enough for two hits in
[Maynard, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3)
with the small exponent parameter chosen below. Here one can
use $k$ independent of how small this parameter is taken.
Indeed the [proof on page 12](https://arxiv.org/pdf/1405.2593#page=12)
uses level $1/30$ minus that parameter, so we can keep a
fixed smaller level $1/100$ for all parameters below $1/100$,
and coefficient exponent one in Theorem 3.1. For the full-length
interval used here the slopes and intercepts will be bounded by
fixed powers of $L$.

We construct distinct odd $c_1,\ldots,c_k\le L^{C_1}$ for an
absolute constant $C_1$. They have a common totient, largest
to smallest ratio at most $1+A^{-.2}$, all prime factors
$\gg_k h^{3.25}$ and $h^{O_k(1)}$, and
$$
  c_i\equiv c_j\pmod{2^{\lceil h/4\rceil}},\qquad
  c_i\not\equiv c_j\pmod A\quad(i\ne j).
$$
For each $i<j$ a distinct prime $p_{ij}$ in the indicated band
will satisfy
$$
               c_i\equiv D+1,\quad c_j\equiv D+2\pmod{p_{ij}},
                                                               \tag{2}
$$
with all other $c_l$ congruent to one there.

Here are the residue details. Put $r=\binom k2$, $R_0=e^{501h}$.
Use the two independent product chains of
[the adjacent-prime construction, Section 2](adjacent-prime-collisions.md#2-a-set-of-multipliers-with-a-uniform-sieve-bound),
with initial budget $\ln A$ and last budget the first one exceeding
$4r\ln(2R_0)$. No excluded conductors are needed in these chains.
As in that proof, each block of budget $w$ uses primes in
$(w^{3.25},2w^{3.25}]$, with a common-totient class of at least
$e^{.68w}$ products through $e^w$. There are boundedly many blocks
and $w\asymp_k h$ throughout. Their products form a set $\mathcal C$
of size $N_0$ and common totient, with the claimed prime factors
and size bound $L^{C_1}$. Each class modulo $A$ has at most
$N_0 A^{-.68}$ members by fixing all blocks but the first.

Choose a nonnegative smooth bump $g\le1$ on the log scale
supported in an interval of length $A^{-.2}/2$, with
$$
                   \sum_{c\in\mathcal C}g(\ln c)
                                 \gg N_0 A^{-.2}/h .
$$
A translated and rescaled fixed bump suffices by partitioning
$[0,C_1\ln L]$ into intervals of half the support length.
Its Fourier transform has bounded $L^1$ norm by scaling.
For a character $\psi\bmod A$ put
$$
 S_g(\chi,\psi)=N_0^{-1}\sum_{c\in\mathcal C}
                         g(\ln c)\chi(c)\psi(c).
$$
For $R_0\le Q\le 2(2R_0)^r$,
$$
        \sum_{q\le Q}^{\rm sf}\sum_{\chi\bmod q}^{*}
                |S_g(\chi,\psi)|\ll Q^{.672}.                  \tag{3}
$$
Indeed the [two-prefix bound (5)](adjacent-prime-collisions.md#2-a-set-of-multipliers-with-a-uniform-sieve-bound)
holds unchanged with the additional completely multiplicative
weight $c^{i\theta}$ of modulus one. Each chain reaches budget
$2\ln Q$, so the first prefix reaching it costs at most
$2.10\ln Q$. Apply Fourier inversion and the integral norm bound.

Choose $r$ primes in $[R_0,2R_0]$ uniformly without replacement
and let $M$ be their product. Every squarefree product $q$ of
primes in this interval satisfies
$\Pr(q\mid M)\le q^{-.95}$ for large $X$, by the prime number
theorem. Every nonprincipal character on $M$ induces one term
of conductor $q>1$ dividing $M$, and all $c$ are units at $M$.
By (3), summed dyadically, we can choose $M$ with
$$
     \sum_{\psi\bmod A}\sum_{\chi\bmod M,\ \chi\ne1}
                    |S_g(\chi,\psi)|\ll A R_0^{-.278}<e^{-100h}.
$$
Label the primes $p_{ij}$. Character inversion now shows that
for any class $b\bmod A$ of positive weight at least $N_0 e^{-2h}$
and any unit class modulo $M$, the intersection is nonempty.
In fact the principal term at $M$ gives that weight divided
by $\varphi(M)$ and the error is at most $N_0e^{-100h}/\varphi(M)$.
Classes of smaller weight cost at most $A N_0e^{-2h}$.
Thus at least $\gg A^{.48}/h$ classes remain by the bound on
a single class. Choose $k$ distinct ones with common reduction
modulo $2^{\lceil h/4\rceil}$ and prescribe (2) separately on
each. Their members in the bump have the required ratio.

## 3. Pivots with prime predecessors

Let $z=\lfloor\ln h\rfloor$ and $W$ be the odd part of
$\operatorname{lcm}(1,\ldots,z)$. Take $v\equiv2\bmod4$,
$v\equiv0\bmod W$, $v\equiv-1\bmod M$.
At each prime dividing some $c_i$ require that $v$ and every
$c_jv-1$ are units. This omits at most $k+1$ classes and these
primes exceed $z,k+1$ and are smaller than the primes in $M$.
The other conditions also keep the forms units, since at the
marker primes their values are $-(D+2),-(D+3)$ or $-2$.
Fix one resulting progression $v=v_0+Bw$ with
$B=4WM\operatorname{rad}(\prod_i c_i)=L^{O_k(1)}$.
The forms $c_i v-1$ are admissible since outside $B$ every prime
exceeds $k$.

Use a fixed proportional interval for $w$ on which all $c_i v$
are in $[2.55X,2.58X]$, possible by the ratio bound. Its length
$J$ is $X/L^{O_k(1)}$. Maynard's theorem applies by taking its
exponent parameter small enough for these fixed powers of $L$.
As in [Section 2 of the local cluster argument](local-equal-clusters.md#2-choosing-the-multipliers),
the positive summands give $\gg J/L^k$ parameters with at least
two primes and all $k$ forms rough through $X^\rho$ for some fixed
$\rho>0$.

We can insist simultaneously that
$$
      2^h\mid a_{c_i v-j}\qquad(1\le i\le k,\ 2\le j\le h+1).
                                                               \tag{4}
$$
Use [the additional-root argument](local-equal-clusters.md#4-the-other-positions-have-high-valuations)
with $F=c_i v-j$. No such form is proportional to a prime
candidate since $j\ge2$ and all the $c_i$ have ratio below two.
All determinants and slopes are $L^{O_k(1)}$. Thus above
$L^{C_2}$ for a sufficiently large constant the extra root is
distinct. For the original $k$ forbidden roots drop only primes
through $k+1$ and divisors of the nonzero slopes and pairwise
determinants. Their product apart from the fixed small primes
is at most $L^{O_k(1)}$, so the upper sieve loses a factor
$(\ln L)^{O_k(1)}$ at most by Mertens' theorem. More explicitly,
with $w_q=\min(J_1,v_2(q-1))$ at odd primes, the number of rough
parameters failing one condition is at most
$$
   \ll (\ln L)^{O_k(1)}\frac J{L^k}
   \exp\left(\alpha h-
         \sum_{L^{C_2}<q\le X^\eta}
                          \frac{1-e^{-\alpha w_q}}q\right)
$$
for small fixed $\eta>0$ below $\rho$, by the same randomized
upper sieve. The fixed-progression prime number theorem gives
the sum as
$(\sum_{b=1}^{J_1}2^{1-b}\alpha+O_{J_1}(\alpha^2)+o(1))\ln L$.
Choose $J_1$ large and $\alpha>0$ small since
$1/\ln2<2$. This saves a fixed power of $L$ even after summing
over $O_k(h)$ conditions, proving (4).

Fix hitting indices $i<j$ on a positive fraction of the
parameters. Put $a=c_i$, $b=c_j$, $p=p_{ij}$. Each pivot
$(av,bv)$ has equal incoming totients by coprimality. By (4)
$$
 P_{av-1}\equiv av/2-1,\qquad P_{bv-1}\equiv bv/2-1\pmod A .
$$
Thus $m=1+v_2(a-b)$ is the first split and lies in the required
range. The factor $W$ and the dyadic divisibility of $a-b$
give the gap assertion. Equation (2) places the prime.

Keep $X^{1-o(1)}$ disjoint pivots with the same two early labels
modulo $A$. This is possible by pigeonholing, since there are
only $A^2$ choices, and a center occurs on at most two pivots.
For each pivot there are $\gg X/L$ depths $K\in[X,1.03X]$
with $av-1-K$ prime $3\bmod4$ and $a_{bv-1-K}$ even by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
Thus $\gg X/L$ depths each retain $X^{1-o(1)}$ pivots, by double
counting and retaining at least a small constant times the mean.
All these depths are $2\bmod4$ since $av\equiv2\bmod4$.

At each such depth, if two pivots have equal $R\bmod 2^d$ take
them individually as $E_1,E_2$. Otherwise all $R$ are distinct
modulo $2^d$. Among the unordered triples of distinct pivots
some sum of $R$ occurs at least $X^{2-o(1)}$ times modulo $2^d$.
Of these triples only $O(X)$ can contain a given pivot, since
choosing one more determines the third. Thus two disjoint
triples exist. Use their sums for $E_1,E_2$. In either case
the two pivot sums agree in $R\bmod 2^d$ and both early labels.
Their common odd number of terms preserves the split and parity.

## 4. Two corrections

Use $u$ divisible by $4W$, congruent to $-1$ modulo $p$ and
to one modulo $\operatorname{rad}(ab)$. This progression has
step $L^{O_k(1)}$. Put $N'=\lfloor bN/a\rfloor$. Choose
multipliers in each of the two ranges
$$
    N+Y/10\le au\le N+2Y/10,\qquad
    N+3Y/10\le au\le N+4Y/10 .
$$
The corresponding $bu$ lie in $[N',N'+Y]$. Both bands lie
in $[2.4X,2.54X]$ and are disjoint since
$|N'-N|\ge N/a-1\gg X/L^{C_1}$. Each pair $(au,bu)$ has
the asserted arithmetic properties by construction. Take $C$
sufficiently large that each range supplies at least $Y^{3/4}$
parameters even for the logarithmic choice of $Y$.

In each range separately take all subsets of $t$ parameters.
Their number exceeds $X^3$ for large $X$, since
$\binom{\lfloor Y^{3/4}\rfloor}{t}\ge
(\lfloor Y^{3/4}\rfloor/t)^t$ and we may assume $C\ge20$.
Record for each subset the sums of
$$
          P_{au-1}\bmod A,\qquad P_{bu-1}\bmod A,\qquad
          R(au,bu)\bmod 2^d .
$$
There are only $X^{1+o(1)}$ records. Take the difference of
two distinct masks with the same record. This gives $Z_i$ in
range $i$ with
$$
       Z_i=\sum_{u} z_{i,u}(au,bu),\qquad
       z_{i,u}\in\{0,1,-1\},\qquad 2^d\mid R(Z_i).
$$
The corrections do not change either early label.
At the selected depths $K\equiv2\bmod4$,
both $au-1-K$ and $bu-1-K$ are $1\bmod4$. An integer in
this class with odd half-totient must be an even power of a
prime $3\bmod4$, by multiplicativity. In particular it is a
square. Fix the two corrections independently of the depth
and remove depths giving a square at any of their positions.
There are $O(t\sqrt X)=o(X/L)$ such depths in total.
At every remaining depth both correction positions in each
pair have even half-totient.
All positions are between $K+3$ and $2K+2$ with room for one
step. The low $K$ bits are the actual finite column labels.
The incoming equalities double both differences exactly by
the prefix and tail recurrences.

## 5. Removing the distant band

Write $Z=E_1+\sigma Z_1-E_2-\tau Z_2$. If $S$ is rational
with odd denominator part $q$, then
$q(R(Z)+H(Z))\in2^T\mathbb Z$ eventually by the prefix
identity and $T=o(X)$. As $|qH(Z)|=O_q(tX)=o(2^d)$
and $2^d\mid R(Z)$, we get $H(Z)=0$, then
$2^T\mid R(Z)$.

For the converse take $e=N-T$, $f=N'-T$ and put
$$
        U_i=\sum_u z_{i,u}2^{au-N},\qquad
        V_i=\sum_u z_{i,u}2^{bu-N'} .
$$
If any three comparisons fail to split by bit $T$, they
include one change of each sign separately, giving
$2^{T-1}\mid R(Z_i)$ for both $i$.
The identity
$P_j+s_j=2^{j-1}(S-3/4)$ gives
$$
      \|2^D(U_i2^e-V_i2^f)S\|\ll tX2^{-T}\quad(i=1,2).
$$
The determinant $U_1V_2-U_2V_1$ is nonzero. In fact if $u_i$
is the smallest index of nonzero coefficient in each range,
the two product valuations differ by $(a-b)(u_1-u_2)\ne0$.
Multiplying the two estimates by $V_2,V_1$ and subtracting gives
$$
        \|w2^e S\|\le 2^{-8Y},\qquad
        w=2^D|U_1V_2-U_2V_1|\le 2^{3Y}
$$
for large $X$, since $|U_i|,|V_i|\le2^{Y+1}$.
The exponent $e$ changes by $O(1)$ at successive integer scales.
If this happens at every large scale, the fractions
$z/(2^e w)$ approximating $S$ to within $2^{-8Y-e}/w$
must eventually agree. Indeed distinct successive fractions have
separation at least $2^{-\max(e,e')}/(ww')$, and either error
divided by this is $2^{-5Y+o(Y)}$ at most. Here $Y'/Y\to1$,
and there is no restriction on how $f$ changes. The common limit
is rational. This proves the claimed equivalence.
