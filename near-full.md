# A comparison preserving all but the top few endpoint bits

At a dyadic scale $X=2^j$ put $I_X=[2.4X,2.7X]\cap\mathbb Z$.
For a positive integer function $f$ agreeing with $\varphi$ modulo four,
write
$$
 a_i^f=f(i)/2\quad(i\ge3),\qquad
 A_i^f(m)=\sum_{t=0}^{m-1} 2^t a^f_{i-t}\pmod {2^m},\qquad
 S_f=\sum_{n\ge1} 2^{-n}f(n).
$$
We only use $m\le i-2$. At endpoint $i=K+n$, this label is
$W_K^f(n)\bmod 2^m$ for $m\le K$. Superscript-free quantities use
$\varphi$. Let
$$
             m_*=1+\lceil\log_2(X\ln\ln X)\rceil.
$$

The [first-bit experiment](experiments/adjacent/first_bit.md)
asks for a difference of two labels at precision $m_*$ equal to
$2^{m_*-1}$ modulo $2^{m_*}$, with odd pairing. Here are limitations
on forcing this from low bits, multiplicative laws and parity.
The irrationality question for the full totient function remains open.

1. There is **one** $f$ with dyadic $S_f$, $\varphi(n)\le f(n)\le n$,
   the true parity of $a_n$ everywhere, the true values at all prime
   powers and on any prescribed finite prefix, and the full law
   $f(2n)=(1+\mathbf1_{2\mid n})f(n)$. At every sufficiently large
   dyadic scale and **every** $i\in I_X$,
   $$
                   A_i^f(j-14)=A_i(j-14).                      \tag{1}
   $$
   Yet no midpoint difference exists on $I_X$ at any
   $j+2\le m\le1.05X$, including $m_*$. Thus all the lower bits
   except $15+\lceil\log_2\ln\ln X\rceil$ of the tested word can be
   correct everywhere, with no success at the tested bit.
2. The single comparison cannot also respect even **one odd prime**
   law at all arguments unless $f=\varphi$. This remains true if
   (1) is weakened to any $d_j\to\infty$ in place of $j-14$.
3. In a **scale-dependent** comparison let $h=h(j)\to\infty$ be
   integral with $h\le j/2$. One can preserve all $j-h$ low bits
   everywhere, and all prime laws through a cutoff tending to
   infinity. In $[1,4X]$ only $O(X/h)$ coefficients can differ,
   each by $O(X2^{-3h/4})$. All coefficients up to $2.3X$ are
   unchanged, including **all current entries** in the experiment.
   There is still no midpoint on $I_X$ at any
   $j+2\le m\le X/16$. The bounds and exactness at prime powers
   in assertion 1 hold in this construction too.
4. [Section 5](#5-a-single-sequence-with-the-same-lower-bits-and-almost-every-depth-success)
   gives a second single function with **the same** data as in assertion
   1 through all $j-14$ low bits. Its series is irrational, and almost
   every depth at every large dyadic scale admits $\gg X/\ln X$ disjoint
   first-bit pairs with the required prime and parity.

The distinction between the assertions matters. Statement 3 does
not furnish one sequence satisfying progressively more prime laws
at every large scale. For comparison, the
[grid example](grid-comparison.md) retains many prime laws in
one sequence and much smaller errors in the coefficients, but only
sublogarithmically many bits outside an exceptional set.

## 1. Two elementary facts

Suppose $0<f(n)\le n$ and $2^b S_f\in\mathbb Z$. Then
$$
 A_i^f(m)\equiv -s_i^f\pmod{2^m},\qquad
 s_i^f=\sum_{t\ge1}2^{-t}a_{i+t}^f,\qquad
                 0<s_i^f\le(i+2)/2                         \tag{2}
$$
whenever $i-m\ge b+1$ and $b\ge2$. Indeed $s_{i-m}^f$ is integral,
since $2^{i-m-1}S_f$ is integral and all terms in the subtracted
prefix are integral, including those at $1,2$ for $i-m\ge3$.
We take $b\ge2$ throughout. Now
$2^m s_{i-m}^f-s_i^f$ is the defining finite sum.
For $i\in I_X$ the upper bound is $1.35X+1<2X$. Thus the difference
of any two tails has magnitude $<2X$, excluding a midpoint whenever
$m\ge j+2$ and the integrality condition applies at both endpoints.

We use the digit construction of the
[fixed-prime comparison](comparison.md#proof-of-the-two-limitations).
For a fixed finite set of primes call an integer smooth if supported
on that set, and rough if coprime to every member. Take distinct
increasing rough numbers $r_i$, positive nondecreasing powers of two
$g_i$ divisible by four, and
$$
 u_i=g_i\sum_{s\ \mathrm{smooth}}\varphi(s)2^{-s r_i},\qquad
                g_i2^{-r_i}\le u_i\le2g_i2^{-r_i}.
$$
The bound follows from $\varphi(s)\le s$ and $r_i\ge2$. Assume
$u_i\to0$. Choose a dyadic $D\in(S_\varphi,S_\varphi+u_1)$,
and from $z_0=D-S_\varphi$ recursively set
$c_i=\lfloor z_{i-1}/u_i\rfloor$, $z_i=z_{i-1}-c_i u_i$.
Then $0\le z_i<u_i$, $c_1=0$, and for $i>1$,
$$
               0\le c_i< u_{i-1}/u_i\le 2^{1+r_i-r_{i-1}}.    \tag{3}
$$
Set $f(sr_i)=\varphi(sr_i)+c_i g_i\varphi(s)$ for smooth $s$,
and leave all other entries as before. Unique factorization gives
disjoint sets of indices and all the prescribed prime laws
$$
           f(pn)=(p-1+\mathbf1_{p\mid n})f(n).
$$
The digit identity gives $S_f=D$ exactly. It suffices to check
$c_i g_i\le r_i-\varphi(r_i)$ to obtain $f(n)\le n$ everywhere.

## 2. One sequence with the full law at two

Take only 2 as a smooth prime. Enumerate all odd multiples of 3 or
5 beyond a sufficiently large fixed threshold, omitting prime powers.
Successive gaps are at most 10. Indeed five consecutive odd numbers
contain a multiple of 3 and a multiple of 5. If these coincide the
common multiple works. Otherwise both could fail to work only if
$0<|3^a-5^b|\le8$. There are finitely many such pairs by the
[unit equation theorem as used here](smooth.md). For each nonzero
difference $c$ divide $3^a-5^b=c$ by $c$, obtaining a two-term sum
equal to 1 in the group generated by $-1,2,3,5,7$, with both terms
nonzero. Alternatively, omitting 5 and using the gap 12 between
consecutive candidates around a power of 3 proves (1) with $j-15$
by elementary means alone. In that variant take exponent $-14$
below instead of $-13$ and use $u_{i-1}/u_i\le(1+o(1))2^{12}$,
since $\sum_{s\ge2}s2^{-s r}=O(2^{-2r})$.

Set
$$
                 g_i=2^{\lfloor\log_2 r_i\rfloor-13}.
$$
We have $u_{i-1}/u_i\le(1+o(1))2^{10}$ uniformly as the initial
threshold increases, by the same geometric bound. Thus
$c_i g_i\le (1+o(1))r_i/8\le r_i/5\le r_i-\varphi(r_i)$.
All modified entries have at least two distinct prime factors.
At such an argument $n=2^a r_i$,
$$
 v_2\big((f(n)-\varphi(n))/2\big)
 \ \ge\ \lfloor\log_2 r_i\rfloor-14+\max(0,a-1)
 \ \ge\ \lfloor\log_2 n\rfloor-15.                            \tag{4}
$$
For every $i\in I_X$, every term of $A_i(j-14)$ has argument
$n\in[2X,4X)$ for large $X$. Thus (4) gives (1) at every endpoint.
Since $D$ is fixed, (2) applies for all $m\le1.05X$ once $X$ is
large, proving the failure at every stated precision.

## 3. An odd prime recovers every coefficient from the low words

Suppose a single $f$ respects the law at an odd prime $p$, and
for all sufficiently large $j$ its labels agree with the true ones
at every endpoint in $I_X$ through $d_j\to\infty$ bits. Truncate
$d_j$ to $\min(d_j,j)$ so all words exist. Subtract twice the
preceding word. At $n,n-1\in I_X$ this gives
$$
                           2^{d_j+1}\mid f(n)-\varphi(n).     \tag{5}
$$
Fix any positive integer $t$. The sequence $\log_2 t+a\log_2 p$
modulo one is dense, since $\log_2 p$ is irrational. Hence for
infinitely many positive $a$ there is a $j\to\infty$ with
$2.45X<p^a t<2.65X$. On this subsequence (5) applies to $n=p^a t$.
But
$$
  f(p^a t)-\varphi(p^a t)=
  p^{a-1}(p-1+\mathbf1_{p\mid t}) (f(t)-\varphi(t)).
$$
If $f(t)\ne\varphi(t)$ the valuation on the right is fixed,
a contradiction. This proves assertion 2. It only needs word
agreement at both members of the indicated consecutive pairs.

The recovery can be made finite for each coefficient if $f(t)\le t$:
one such observation with $2^{d_j+1}>t2^{v_2(p-1)}$ suffices.
In particular recording the low words at the powers of 3 times
each argument, and also their immediate predecessors, already
distinguishes the true coefficients among sequences respecting
the law at 3.

## 4. A growing number of exact laws at any single scale

Fix any integer $w\ge1$. In assertion 3 one can keep all arguments
with at most $w$ distinct prime factors exact, and all prime laws at
$$
                    p\le P=\lfloor c_w h^{1/(w+2)}\rfloor
$$
for some $c_w>0$. Take $X$ sufficiently large. Let $q_1<\cdots<q_w$
be the first $w$ primes larger than $P$, and put $R=\prod_i q_i$.
Use candidates $r=Rt$ with $t>1$ coprime to every prime up to
$q_w$. This ensures the required number of distinct factors and
roughness for the smooth prime set $p\le P$.

As in the [uniform gap estimate](comparison.md#uniform-gaps),
Iwaniec's bound for Jacobsthal's function gives a candidate in
every interval above $2.3X$ of length $O_w(P^{w+2})$. Indeed
$q_w=O_w(P)$, $R=O_w(P^w)$ and $O(q_w^2)$ successive quotients
$t$ suffice. Take $c_w$ small so this gap is at most $h/16$.
Start with the first candidate above $2.3X$ and at each step take
the first candidate at distance at least $\lceil h/8\rceil$.
All gaps are between $h/8$ and $h/4$ for large $h$.

Now take $g_i=2^{j-h+1}$ throughout. By (3)
$$
       c_i g_i\le4X 2^{-3h/4}\le r_i/q_1\le r_i-\varphi(r_i)
$$
for large $h$. Choose $D$ with $2^{r_1}D$ integral, possible because
$u_1>2^{-r_1}$. Thus $b=r_1\le2.31X$ for large $X$, which makes
(2) valid for $m\le X/16$. Every altered coefficient agrees after
halving through $j-h$ bits, proving the word agreement. In $[1,4X]$
an altered argument can only be $r_i$ itself, since $2r_i>4X$.
The gap lower bound gives the count and the preceding estimate gives
the size of each perturbation. This proves assertion 3.

There is also an elementary version in which **both** the cutoff and
the number of distinct factors preserved tend to infinity. Set
$P=w=\lfloor\ln h/(10\ln\ln h)\rfloor$, and choose $w+1$ distinct
primes in $(P,(P+1)^2]$. There are enough by the elementary lower bound
$\pi(y)\gg y/\ln y$, obtained by comparing
$4^n/(2n+1)\le\binom{2n}{n}\le(2n)^{\pi(2n)}$ at $n=\lfloor y/2\rfloor$.
For the upper bound each prime contributes at most $2n$ since the
valuation is a sum of at most $\lfloor\log_p(2n)\rfloor$ zeros and ones.
Use $R$ equal to the product of these $w+1$ primes and the progression
$$
            r\equiv R\pmod{R\prod_{p\le P}p}.
$$
Its step is at most $(P+1)^{2(w+1)}P^P\le h^{1/3}$ eventually,
and $r-\varphi(r)\ge r/(P+1)^2$. The same thinning and proof apply.

## 5. A single sequence with the same lower bits and almost-every-depth success

There is one $f_+$ satisfying the **same** bounds
$\varphi(n)\le f_+(n)\le n$, prime-power agreement, prescribed finite
prefix, law at two, current parity everywhere and **every** low word
in (1), for which at **every sufficiently large dyadic scale** all
but $o(X)$ depths in $[X,1.05X]$ have $\gg X/\ln X$ disjoint
midpoint pairs at $m_*$, each with one prime $3\bmod4$ and one
even current entry. Necessarily $S_{f_+}$ is irrational. Indeed
under rationality the congruence in (2) holds after multiplying
both sides by the fixed odd denominator part, for all large scales.
The multiplied tails are then $O(X)$ whereas the midpoint is
unchanged modulo $2^{m_*}$ and the midpoint divided by $X$ tends to
infinity.

### 5.1. Free choices of increments

Start with the function from Section 2 using multiples of 3 or 5.
Process all sufficiently large dyadic scales in increasing order.
At each scale put
$$
    m=m_*,\quad L=\ln\ln X,\quad L'=\ln\ln(2X),\quad
    k=\lfloor 2L'-20\sqrt{2L'\ln L'}\rfloor-1.
$$
Call $i\in I_X$ good if $A_i(k)=0$. All but $o(X)$ endpoints are
good by the [common divisor estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block)
at scale $2X$ and center $i+1$, using the last $k$ terms.
On good endpoints of an array agreeing with (1), for large $X$
the number of possible words of length $m-1$ is at most
$$
        J=2^{m-1-k}=X/(\ln X)^{2\ln 2-o(1)}.                    \tag{6}
$$

Choose six pairwise separated closed intervals of positive length
inside $(2.4,2.7)$, indexed by $c=0,\ldots,5$, and multiply them
by $X$ to give intervals $I_c$. For $i\in I_c$ put
$$
    h_i=\lceil\log_2 L\rceil+4+c,\qquad r=i-h_i.
$$
Use candidates with $77\mid r$ and $(r,30)=1$, and let $E$
consist of the good candidates. We have $N=|E|\gg X$.
All the $r$ are distinct and odd, with at least two distinct
prime factors. They are untouched by the construction in Section 2
and by previous stages, since earlier odd starting points are
smaller and proper dilations by powers of two are even.

For each $i\in E$ allow the free choice of adding to $f(r)$
either zero or
$$
                         2^{m-h_i}=X/2^{3+c},
$$
propagating the addition to $2^a r$ with factor $\varphi(2^a)$
for every $a\ge1$. This respects all the bounds because
$r-\varphi(r)\ge r/7>X/8$ and $\varphi(2^a)\le 2^a$.
It preserves parity and also the low words at all scales.
Indeed the nonzero added amount in the half-coefficient at
$n=2^a r$ has valuation
$j-4-c+\max(0,a-1)\ge\lfloor\log_2 n\rfloor-11$.
This suffices by (4), including for all descendants. In particular
previous choices do not change which endpoints are good. At the
present scale the descendants all lie above $I_X$, and future
stages have no effect here.

### 5.2. Balancing the top bits

Let $P$ be the largest number of disjoint midpoint pairs in $E$
at precision $m$ after making these choices. Then
$$
  \#\{\text{assignments with }P\le t\}
        \le 2^J\sum_{a=0}^t\binom Na.                         \tag{7}
$$
Indeed for a word with lower $m-1$ bits $x$, predict the top bit
by a table $G(x)\in\{0,1\}$. A majority vote at each $x$ makes
exactly $P$ mistakes. Both quantities are the sum, over $x$, of
the smaller of the two top-bit populations. Given the table and
the mistake locations, one can reconstruct all choices, in
**decreasing endpoint order**. The increment at $r=i-h_i$ in the
half-coefficient is $2^{m-1-h_i}$. It flips the top bit at $i$,
and has no effect at any later endpoint since the power of two
multiplying its unit value then has exponent at least $m$.
Thus at $i$ the lower word is already determined and the table
with its mistake flag fixes the increment uniquely. This proves (7).

For $\eta=(\ln X)^{-1/4}$ the fraction of choices with
$P<N/2-\eta N$ is at most $2^J\exp(-2\eta^2 N)$ by the
binomial tail bound, which tends to zero by (6). Choose an
assignment giving $P=N/2-o(X)$ and proceed to the next scale.
This defines the required single function.

### 5.3. Prime marks and disjoint odd pairings

Group $E$ by the lower $m-1$ bits of the final labels at this
scale. In each class discard the excess of the more common top bit.
We retain $2P=N-o(X)$ endpoints in balanced classes with side sizes
$b_x$ for the lower word $x$. The total number of discarded candidates,
including those that failed goodness, is $o(X)$.

Before discards, for **every** $K$ there are $\gg X/\ln X$
candidates with $i-K$ prime $3\bmod4$. In fact choose $c$ for which
$K-h_i$ is even and not divisible by 7 or 11. Of the three
possible choices of the right parity, at most one is lost to each
of these primes. Then $i-K=r+h_i-K$ is a unit at both these primes.
Take $r\equiv0\bmod77$, choose a nonzero class for $r$ at 3 and 5
avoiding $K-h_i$, and impose $r\equiv K-h_i+3\bmod4$.
This puts $i-K$ in a single reduced class modulo $4\cdot3\cdot5\cdot77$.
The [prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html)
on the proportional interval gives the assertion uniformly in $K$.
Each discard loses only $O(X/\ln X)$ such incidences over all $K$.
Thus at all but $o(X)$ depths there are still $\gg X/\ln X$ marked
endpoints.

In class $x$ let $t_{x,K}$ be the number of marks and $o_{x,K}$
the number with odd current entry, counting both sides. The
[two-position sieve](halfway.md#2-two-positions-within-42k-of-the-target)
bounds the number of depths with a given mark and a different
given odd current entry by $o(X/\ln X)$ uniformly. The current
parity is unchanged. Separating coincident and distinct indices,
$$
 \sum_K\sum_{x:b_x>0}\frac{t_{x,K}o_{x,K}}{b_x}
   \ \le\ O(JX/\ln X)+o(X/\ln X)\sum_x 4b_x
   \ =\ o(X^2/\ln X).
$$
Consequently at all but $o(X)$ depths, ignoring classes with
$o_{x,K}>b_x/2$ costs $o(X/\ln X)$ marks. Elsewhere each side
has at least $b_x/2$ even entries, and the two sides together
have at most $b_x/2$ marks. Match every mark to a distinct even
entry on the opposite side. The difference is the midpoint,
and subtracting $K$ gives the required disjoint signed columns.
Indeed $1.35X\le i-K\le1.7X$ lies in $[K+3,2K+2]$ and $m\le K$
for all large $X$.

Thus even the nearly optimal number of disjoint successes at
almost all depths is compatible with exactly the same low words
and multiplicative laws as complete failure. The construction
does not preserve the odd prime laws of the actual totients.
