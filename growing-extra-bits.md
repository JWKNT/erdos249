# A gain proportional to the double logarithm

The [fixed gain construction](extra-bits.md) first chooses the
gain and then obtains infinitely many examples. The following
version relates the gain to the size of the center. The saving
comes from handling the **whole preceding block** in the prime
count, without a separate large modulus for each of its entries.

## 1. Result

Use the notation and both parities of
[the fixed gain theorem](extra-bits.md#1-statement). There are
absolute $c>0$ and $C>1$ with the following property. Fix
$|x|,|y|\le1/8$ and $\epsilon>0$. At every sufficiently large
scale $X$ put
$$
       L=\ln X,\qquad B=\ln L,\qquad G=\lfloor c B\rfloor .
$$
There are $\gg X/L^k$ distinct centers $X\le n\le X L^4$ of
either prescribed parity, for an absolute $k$, at which all of
(1) of that theorem hold with a common $m$ satisfying
$$
                       G\le m\le C G .                           \tag{1}
$$
The common $m$ can depend on $X$ and the prescribed parity.
The two pairs therefore have exact midpoints at $m,m+G$ and
odd pairing at $\gg n/\ln n$ common legal depths. The threshold
for $X$ may depend on the real windows. The constants $c,C,k$
are independent of those windows.

In particular choose $x,y$ of either sign with equal nonzero
magnitudes tending to zero, and tolerance one quarter of that
magnitude. Along a diagonal sequence,
$$
  D_n,D_{n+1}=o(n),\qquad
  \frac{|D_{n+1}|/2^{m+G}}{|D_n|/2^m}
        \asymp 2^{-G}\asymp(\ln n)^{-c\ln2}.                   \tag{2}
$$
This controls the ratio between the two errors. Section 7 shows
why comparable real magnitudes in this construction cannot yield
vanishing error after division by the modulus.

## 2. Keep the real conditions at fixed primes

Start with the construction in
[Sections 2–6](extra-bits.md#2-the-real-and-modular-targets)
for the required parity and fixed real targets. Use initial gain
one and lower bit threshold one, with tolerance
$\tau<\min(1/1000,\epsilon/1000)$. Choose $k$ sufficiently large
for the prime sample in Section 5 below. In the fixed construction
we can skip imposing divisibility of the backward terms in
Section 5 of that note. We use only its finite local data.

Fix a cutoff $P$ above every prime used there, including all gap
divisors. Assign every remaining prime through $P$ as in the start
of Section 7 there. We may enlarge $P$ by any fixed amount this
way. Retain the offsets, multipliers and residue of $t$ locally at
these primes. More precisely, for each $p\le P$ keep the old $h_i$
and $t$ modulo $p^{1+\max_j v_p(d_j)}$, with the $d_j$ here
the old multipliers. This preserves all gap valuations there.
It also preserves divisibility by $p$ of every forward argument
$(t+h_j)/g+l$ through the fixed cutoff $J$ since one extra
power beyond $v_p(g)$ is kept. At two the old residue of $t$
is zero at the retained precision.

Let $b_*>0$ be the old minimum of $f(d_j/g)$ over the pairs.
Choose a fixed $0<\xi<\tau b_*/100$. We will only introduce
new primes above $P$ into the multipliers with total reciprocal
sum below $\xi$, counting each distinct prime once. This keeps
the products $f(d_i/g),f(d_j/g)$ within relative error $\xi$
of the old ones. It allows a small loss even if all these primes
also hit a forward argument.

## 3. Changing the gain without large multipliers

Here and below bounds $\exp(O_k(G))$ have constants depending
only on $k$ once $X$ is sufficiently large for the fixed data.
For each pair adjoin two new distinct primes $q,q'$ to its old
reserved products $A,B'$ respectively, writing $B'$ to distinguish
the second product from $B=\ln L$. Let $U$ be the old 2-adic
unit of (3) of the fixed proof, with the modification there for
even centers. Require
$$
 q'\equiv3\bmod 2^{G+2},\qquad
 f(q)\equiv(-1+2^G)U^{-1} f(q')\bmod 2^{G+2}.
$$
Both primes have $v_2(q-1)=v_2(q'-1)=1$, and the ratio
$U f(q)/f(q')$ is now exactly the prescribed class modulo
$2^{G+1}$. Both primes can be chosen in $(2^{10G},2^{10G+1}]$
by [Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4).
Indeed at $Y=2^{10G}$ the expected weighted count
$Y/2^{G+1}$ exceeds $Y^{17/30+1/10}$, and higher prime powers
cost $O(\sqrt Y\ln^2Y)$. We use distinct primes across all pairs.

At each new prime impose the offset prescriptions of
[Section 3](extra-bits.md#3-which-factors-survive-division-by-the-gap),
including the lifts modulo its square. Together with the retained
classes through $P$ this gives a modulus $M_0=\exp(O_k(G))$.
Choose the offsets by the same independent sampling argument
with $T=M_0^2$. With probability $1-O_k(1/P+1/M_0)$ no
unassigned prime above $P$ divides two gaps. Also the expected
sum of reciprocals of unassigned primes above $P$ dividing any
gap is at most
$$
 \binom k2\sum_{P<p\le 3kM_0 T}\frac1p\left(\frac1p+\frac1T\right)
                    \ll_k 1/P+\ln(M_0 T)/T .
$$
Choose $P$ large enough in terms of $k,\xi$ at the outset.
Markov's inequality gives a choice satisfying the noncollision
condition and reciprocal sum below $\xi/2$. All offsets and
gaps are $\exp(O_k(G))$ or smaller.

## 4. Balancing and extending the classes

Use the old prime powers in $d_i$ through $P$. Above $P$ use
the incident gap factors and the extra copies of $q,q'$ from
the new reserved products exactly as in the fixed proof. The
gcd and correction formulas (4) there hold with the new gaps
and products. To ensure $d_i>h_i$ add a fresh prime to each
multiplier, between $Z$ and $2Z$ for
$Z=10k M_0 T$, by the prime number theorem. These intermediate
multipliers $d_i'$ are $\exp(O_k(G))$ or smaller. In the
notation of [the balancing step](extra-bits.md#4-equalizing-the-factors-at-the-individual-indices),
$$
       e_i=v_2(h_i/d_i'-1)=O_k(G),\qquad
       c_i=v_2(\varphi(d_i'))=O_k(G).
$$
This follows by bounding the nonzero integer $h_i-d_i'$ and
the totient in absolute value. All valuation shifts in the
formula for $m_{ij}$ are also $O_k(G)$.

Choose the common $V=O_k(G)$ large enough for the inequalities
of that step, including $m_{ij}\ge G$. The final adjusting
primes $r_i$ need classes modulo $2^{O_k(G)}$. Use the same
prime-power progression estimate in $(2^{D_0G},2^{D_0G+1}]$
for a sufficiently large constant $D_0=D_0(k)$ so the modulus
is below the tenth root of the interval length and the primes
exceed all previous multipliers and offsets. The sum of the
reciprocals of all newly prescribed primes above $P$ is $o(1)$,
giving the required total below $\xi$ together with the random
gap factors. The final multipliers are $\exp(O_k(G))$ or smaller.
The balancing congruence (5) of the fixed proof follows with
$t$ divisible by $2^{O_k(G)}$, choosing its exponent sufficiently
large. Therefore whenever both forms in a pair are large primes,
$$
  v_2(a_n)=v_2(a_{n+1})=m_{ij}-1,\qquad
  v_2(a_n+a_{n+1})=m_{ij}+G-1,\qquad G\le m_{ij}\le C G          \tag{3}
$$
with an absolute $C$.

Impose $d_i\mid t+h_i$, preserving all old classes through $P$
and the stronger divisibility at two. For new multiplier primes
choose the extra lifts ensuring unit values of all the forms,
as in the fixed construction. At old primes this unit condition
persists since the valuations of the $d_i$ are unchanged there.
At every unassigned prime through $B$ avoid all vertices and
the finitely many forward offsets. The modulus $W$ of the
resulting class satisfies
$$
               \ln W\le (1+o(1))B+O_k(G).
$$
This follows from the prime number theorem for primes through
$B$ and the size bounds on all the multipliers and lifts.
Take $c$ sufficiently small that $W\le L^2$ and $h_i\le L^2$.
All implied constants determining this choice depend only on $k$.

## 5. Enough prime hits with the preceding block divisible

Write $t=Wv+t_0$ with $0<t_0\le W$. For $X\le v\le2X$
the forms $p_i=(t+h_i)/d_i$ have positive slopes and constants
$O(L^2)$. They are admissible since all are units at the
primes of $W$ and there is at most one root per form at
each other prime, which exceeds $k$. Thus there are
$\gg X/L^k$ values with at least two prime hits and with
every form free of prime factors below $X^\delta$ for some
fixed $\delta>0$. This is the
[rough prime sample calculation](scales-and-depths.md#3-sampling-prime-hits)
applied directly to these forms, with no further change of
variable. In [Maynard's proof, (6.2)](https://arxiv.org/pdf/1405.2593#page=8)
use the paper's $B=1$ and the full primes. The hypotheses
for the full interval follow there as in the linked calculation
by Bombieri–Vinogradov with moduli multiplied by the slope
$O(L^2)$. Positive summands force the stated roughness.

Set $M=G+\max m_{ij}$, decreasing $c$ further so that
$M\le B/10$. We show that all but $o(X/L^k)$ members of the
sample have
$$
              2^M\mid a_{n-l}\qquad(1\le l\le M)               \tag{4}
$$
for all pairs, even those without two hits. Fix a pair and
one such $l$. For every prime
$$
                   L^{10}<p\le Y=X^{1/B^2}
$$
the $k$ forms and $n-l$ have $k+1$ distinct roots in $v$.
Indeed the numerators have offsets $h_s$ and $h_i-l g$,
all distinct by the reserved primes, and their differences
have absolute value below $L^{10}$. All slopes are units
there. No form in the sample vanishes at these primes.

Give each prime a local weight zero at a form root, $1/2$
at the root of $n-l$ and one elsewhere. If (4) fails at the
chosen shift, the number of these primes dividing $n-l$ is
at most $M$, by multiplicativity. On such sample members the
product of weights is therefore at least $2^{-M}$.
Over **all** $v$ in the interval the sum of the products is
$$
     \ll X\exp\big(-(k+1/2)B+O_k(\ln B)\big).                   \tag{5}
$$
To verify this, write each weight as $1-u_p$ with
$0\le u_p\le1$. Use upper Bonferroni through the least even
order $J'$ above $C_k B$ for a sufficiently large constant
$C_k$. The inequality for fractional weights follows by
independent Bernoulli trials of probabilities $u_p$.
The CRT rounding cost is at most
$O((J'+1)((k+1)Y)^{J'})=X^{o(1)}$. In the independent model
the sum of the means of $u_p$ is
$$
             \mu=(k+1/2)\sum_{L^{10}<p\le Y}1/p
                     =(k+1/2)B+O_k(\ln B).
$$
The model product has mean at most $e^{-\mu}$ and the truncation
cost is at most $\mu^{J'+1}/(J'+1)!\le e^{-(k+2)B}$. This
proves (5). Multiplying by $2^M$ and summing over $O_k(B)$
tests still gives $o(X/L^k)$. Hence $2^M\mid P_{n-1}$ as
needed to convert (3) to exact midpoint bits.

## 6. Finishing the real estimates

For every pair $X\le n\le X L^4$ since $g\mid W$, and the
same upper bound holds for its fixed forward list when $X$ is
large. Use the [exponential moment estimate](extra-bits.md#7-passing-to-actual-integers)
with cutoff $B$ and parameter $A>(k+6)/\xi$. By injectivity
in $v$ of each argument, at most
$O_A(X L^4 e^{-A B\xi})=o(X/L^k)$ values have any forward
argument with reciprocal sum above $\xi$ from primes above $B$.

For a remaining prime pair, the ratios $f(d_i/g),f(d_j/g)$
differ from their old values by relative error at most $\xi$.
The large primes $p_i,p_j$ themselves cost $o(1)$. Thus
$a_n/a_{n+1}$ differs from $R$ by at most $10\tau$ for large
$X$ by the real calculation after (6) of the fixed proof.
Each forward product through the old cutoff $P$ is exactly as
before. Additional factors cost at most $2\xi$ per product,
including those from the new multipliers. The geometric
truncation and the old targets therefore give
$$
          |V_{n+1}-S_0 f(n+1)|\le 6\tau b_*,
                  \qquad f(n+1)\ge b_*/2
$$
for large $X$. The identities of Section 2 of the fixed proof
give the prescribed real windows. Some pair of indices accounts
for $\gg X/L^k$ surviving values of $v$, corresponding to
distinct $n$ at a single $m=m_{ij}$. Finally
$\ln\ln n=B+o(1)$ on this range, giving (2).

## 7. Why the two errors need to separate

The prime pairs in this proof also give a lower bound. Write
$u=d_i/g$ and $v'=d_j/g$, so $n=u p_i$ and $n+1=v'p_j$.
We have $\gcd(u,v')=1$, one multiplier is even, and
$uv'\mid W$. Then
$$
                 |f(u)-f(v')|\ge 1/(uv').
$$
Indeed the reduced denominators divide coprime integers, so
equality of the two fractions would require both to be integers.
The even multiplier excludes this. By multiplicativity
$$
  2a_n=f(u)(n-u),\qquad
  2a_{n+1}=f(v')(n+1-v').
$$
It follows, uniformly on these prime hits, that
$$
  3\max(|D_n|,|D_{n+1}|)
  \ \ge\ |2D_n-D_{n+1}|=|a_{n+1}-a_n|
  \ \ge\ \frac{n}{2L^2}-O(L^2).
$$
Since $2^{m+G}\le 2^{B/10}<L$, **both** normalized errors
in the comparable windows of (2) are $\gg n/L^3$.
This is a restriction on the prime-multiplier construction,
not on arbitrary adjacent midpoints. To pursue the higher bit
here one should instead target just
$$
       |s_{n+1}-a_{n+1}|=o(2^{m+G})
$$
while allowing $D_n$ to have size comparable to
$|a_{n+1}-a_n|$. Indeed the quantity on the left is
$2|D_{n+1}|$. The proof controls it in windows proportional
to $a_{n+1}$, still much too wide.
