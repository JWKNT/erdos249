# Several algebraic ties and a power saving in every real increment

We extend [exact recovery on two positions](tie-forms.md).
There is an arithmetic restriction on repeating a complete
cancellation, proved in Section 6. We can nevertheless arrange
**five ties determined by exact proportionalities** on the
same two positions. The first has complete cancellation and the
other four have explicit nonzero remainders. The real comparison
has a power saving in every increment, including the entries
involved in the ties.

## 1. Statement

Use $P_i,a_i,s_i,\Delta f_j,M_j$ as in the linked proof. Take
$(a,r)=(495,3)$ or $(8448255,5)$ and put
$$
 b=a+1,\quad H=rb,\quad L=\ln X,\quad h=\lfloor c\sqrt L\rfloor,
 \qquad \delta=e^{-h/200}.
$$
Given $\eta>0$, take $c,\epsilon>0$ sufficiently small in
terms of $\eta,a$. At each sufficiently large scale there are
$\gg X/L$ depths $K\in[X,1.03X]$, each with at least
$X^{1-\eta}$ disjoint pairs $n=au,v=bu$ in $[2.4X,2.7X]$.
The half-totients at $n-1-K,v-1-K$ have odd difference.
Use $+1,-1$ on these positions at depths $K+1+j$ for
$-1\le j\le H$. The incoming totients agree, giving exact
doubling at $j=0$. All levels are common across the pairs and
obey
$$
 \begin{aligned}
 M_{-1}&=8h+O(1),\\
 M_{at}&=(6-t)h+O(1) &&(1\le t\le r),\\
 M_b&=M_{-1}+b+1,\\
 M_{bt}&=M_{bt-1}+1+g_t &&(2\le t\le r),
 \end{aligned}
$$
with $M_j=M_{j-1}+1$ at every other $0\le j\le H$. Here
$(g_2,g_3)=(2,2)$ for $r=3$ and
$(g_2,g_3,g_4,g_5)=(4,2,1,1)$ for $r=5$.
All implied constants may depend on $a,\eta$.

We have simultaneously
$$
 \begin{aligned}
 |\Delta a_j|&\ll X^{1-\epsilon} &&(1\le j\le H),\\
 |\Delta s_j-2^{j+1}\Delta s_{-1}|&\ll X^{1-\epsilon}
                                     &&(0\le j\le H),\\
 \Delta s_H&=(1+o(1))u\delta/4 .
 \end{aligned}                                                    \tag{1}
$$
The second line uses the recurrence and the fact that $H$ is
fixed. The same proof gives $\Delta s_H\ll Xe^{-h/100}$ by
replacing $\delta$ by zero in the construction. There is still
a common tail beyond this finite block. We obtain no power
saving on this last error or on the individual $\Delta s_j$.

The bounds (1) also apply directly to the original cases
$(a,b)=(3,4),(15,16)$ with $H=b$ and the original level formula,
improving its additive valuation errors to $O(1)$. We explain
the change of targets at the end of Section 3.

## 2. Congruences and gains

The factorizations are
$$
 \begin{aligned}
 495&=3^2\cdot5\cdot11,&496&=2^4\cdot31,\\
 8448255&=3^2\cdot5\cdot19\cdot41\cdot241,&
 8448256&=2^8\cdot61\cdot541.
 \end{aligned}
$$
They give $\varphi(a)=\varphi(b)$ in each row, respectively
$240$ and $4147200$. Take $u$ odd. For the odd primes of
$ab$ in increasing order, take the residues of $-u$ modulo
those primes to be
$$
       (2,3,2,4)\quad(r=3),\qquad
       (2,3,2,5,6,4,6)\quad(r=5).
$$
Consequently $(u,ab)=1$ and $\varphi(n)=\varphi(v)$. For
$1\le t\le r$ use
$$
 R_t=\frac{\varphi(v+bt)}{2^t\varphi(n+at)}
 =2^{(t\bmod2)-t}
   \prod_{\substack{p\mid a\\p\mid u+t}}(1-1/p)
   \prod_{\substack{p\mid b,\ p>2\\p\mid u+t}}(1-1/p)^{-1}.
$$
These lists are respectively
$$
             (1,5/33,1/5),\qquad (1,3/19,1/5,15/241,5/123).
$$
In particular $R_t$ is a ratio of odd integers, and
$g_t=v_2(1-R_t)$ for $t>1$.

At both slopes use all offsets $-12h\le j\le-1$ and
$1\le j\le H$. Group proportional forms, precisely the pairs
of offsets $(at,bt)$ when both occur. For each group impose
one distinct prime $Q\in[e^{50h},2e^{50h}]$ dividing its
entries, with $v_2(Q-1)$ prescribed as follows.
Use $8h$ at $n-1$, $(6-t)h$ at $n+at,v+bt$ for $1\le t\le r$
and $12h$ elsewhere. This is possible as in
[Section 5 of the recovery argument](tie-forms.md#5-forcing-the-valuations-and-excluding-unwanted-primes)
since $2^{12h+1}<(e^{50h})^{1/3}$. Nonzero determinants are
$O_a(h)$ and the assigned primes hit no unrelated entries,
even when the positive range is enlarged to $h$.

Section 5 below ensures that at $n-1,n+at$ the actual
totient valuations exceed the prescribed ones by $O(1)$.
Given this, all assertions about levels follow directly.
In the interval from $at$ to $bt$ there are no other tagged
low entries. At $at$ the new valuation is strictly lower
than that from the previous level. At $bt$ we have
$$
 \Delta P_{bt}
  \equiv 2^{t+1}\Delta P_{at-1}
             +2^t a_{n+at}(1-R_t)\pmod {2^{12h-1}} .             \tag{2}
$$
For $t=1$ the last term vanishes identically. For $t>1$ it
has valuation $M_{at}-1+t+g_t$, lower than that of the first
term by the spacing of the prescribed values. Before their
combination the two contributions $2\Delta P_{bt-1}$ and
$\Delta a_{bt}$ have equal valuation $M_{at}-1+t$.
The initial level follows from the $12h-1$ high entries
before the predecessors, as in the linked proof.

## 3. A power saving for the finitely many increments

Use
$$
  J=(r+1)a-1,\quad \kappa=\min(\eta,.04),\quad
  R=\kappa L/100,\quad Y=e^h,\quad Z=X^{3\epsilon}.
$$
All offsets through $J$ are fixed as $X$ grows. Require $u=1$
modulo a fixed power of two greater than $4(a+r+1)$ and
initially take $u=1$ at primes through $R$ outside $2ab$.
For $c_0=a,b$ at a positive offset $j$ the model value is
$c_0$ times the product of the Euler factors at the prescribed
prime divisors of $c_0u+j$. This includes the factors from the
large assigned $Q$ in Section 2. In Section 4 we exclude all
unprescribed hits through $Z$ at offsets $1,\ldots,J$ and
through $Y$ at the remaining offsets up to $h$.

Initially each model value through $J$ is bounded below by
$1/100$ for sufficiently large $X$. Indeed outside $ab$ the
small prime product is bounded below by $1/(c_0+j)$, and
the product at divisors of $ab$ is at least
$\varphi(a)\varphi(b)/(ab)>1/5$. The assigned large prime
costs a factor $1-o(1)$. The only proportional pairs up to
$J$ are $(at,bt)$ for $1\le t\le r$. Reduce both model
values in each such pair below $1/1000$ by assigning a fixed
finite set of primes above $100b^2$ to $u=-t$ for that pair.
This is possible by divergence of the prime reciprocal sum.
Use disjoint sets. Their primes eventually lie below $R$.
They affect no other form through $J$ or $n-1$ by the
determinants. Leave these proportional forms alone henceforth.

At each $j\le J$ the two model values on the two slopes
are to become equal, except for a small adjustment at $H+1$.
If one form belongs to a proportional pair, its unchanged
model value is the target on both slopes. At all other
slots use $1/500$ for both targets initially. Put
$$
     T=\sum_{j=J+1}^{h}2^{H+1-j}(F_{a,j}-F_{b,j}),
$$
where $F$ denotes current model values. Change just the
target at $v+H+1$ to $1/500+T-\delta$. This is a singleton
since $r+1<a$, and $|T|\le b2^{H+1-J}<10^{-4}$.
Every required reduction now has log size bounded above and
below by positive constants depending only on $a$. This
includes the adjustments opposite the fixed proportional pairs.

We detail how to implement the targets without changing $T$
uncontrollably or paying too much for congruences. First use
the two initial stages of
[the Euler product adjustment](tie-forms.md#4-selecting-the-euler-factors).
Write $z=(\ln L)^2$. At distinct primes $z<p\le L^{.1}$ set the
desired form equal to zero until its remaining log decrease
lies in $[2/z,4/z]$. The reciprocal sum diverges in that range.
Only that form is affected through $J$, since every adjusted
form is a singleton. At larger offsets a changed Euler factor
requires $j\gg_a z$ by the same nonzero determinant argument
as in the linked proof. Thus $T$ changes by $o(1/z)$.
Recompute it and the one target depending on it. Every
remaining log decrease lies in $[1/z,5/z]$. Next use distinct
primes in $[N,2N)$ for $N=1000bh$ until the log remainders
are at most $2/N$ without overshoot. This takes $O_a(h/z+1)$
primes, available by the prime number theorem. These primes
and all further ones assigned to adjusted slots cause no
change at any other positive offset through $h$ or at $n-1$.
Indeed the adjusted offsets on either slope are not multiples
of that slope and all nonzero determinants are below $N$.
Also $2N<R$ eventually.

For the final stage we use the
[short prime interval argument](both-sides.md#2-approximating-a-real-product-with-a-bounded-cost-in-bits).
For each remaining log deficit $y>X^{-2\epsilon}$ put $w=1/y$
and choose a fresh prime in $[w+w^{4/5},w+2w^{4/5}]$. There
are $\gg w^{4/5}/\ln w$ choices by the cited short interval
bound. At the first call $w\ge N/2$. To avoid any issue with
previously used primes from $[N,2N)$, reserve one
cyclic half of the primes specifically for this final stage,
using the other half in $[N,2N)$. The short interval count
retains half up to rounding. All final primes exceed $N/2$,
still larger than the determinants and the positive arguments
$c_0+j$ through $h$. Exclude the $O_a(h)$ assigned primes
from Section 2, which lie at scale $e^{50h}$, and the
$O_a(\ln L)$ earlier final choices. These exclusions are
negligible in each relevant interval. As in the cited proof,
subtracting $-\ln(1-1/p)$ leaves a positive deficit at most
$y^{11/10}$. Thus the number of final primes is $O_a(\ln L)$
and the sum of their logarithms is $O_a(\epsilon L)$ by
geometric growth of $\ln w$. All are below $Z$.
The targets are met to $O_a(X^{-2\epsilon})$.

After sifting, primes above $Z$ contribute $O(L/Z)$ at slots
through $J$, and those above $Y$ contribute $O(L/Y)$ through
$h$, whether or not a factor was already prescribed.
Replacing the numerator $c_0 u+j$ by $c_0 u$ costs $O_a(h/X)$
in $2a_{c_0u+j}/u$. This proves the first bound of (1).
The definition of $T$ gives
$$
  4\Delta s_H/u=\delta+
      O_a(X^{-2\epsilon}+L/Y+2^{-h})
$$
by summing through $h$ and bounding the rest geometrically.
This proves the remaining claims on real errors.

For the two original cases take $J=b+1$, prescribe $u=1$
modulo $4a$ and use the original valuations $4h,h,8h$ for
the assigned primes at $n-1$, the proportional pair, and
the remaining slots, respectively. Use the
[original targets](tie-forms.md#3-real-targets-at-the-first-few-entries)
with each starting value including its assigned prime when
present and with $T_0$ truncated at $h$. The table and the
strict comparisons are stable under these $O_a(e^{-50h}+2^{-h})$
perturbations. If the unperturbed values at any slot were
equal, one can instead reduce both to half that value.
The two proportional forms are untouched as in the original
proof. The only adjustment to a later sum is again at $v+b+1$.
All remaining steps work unchanged, including the fixed
power of two above $4(a+r+1)$ at $r=1$.

## 4. Two sieve ranges

Let $W$ be the full progression modulus. We have
$\ln W\le (1+o(1))R+O_a(h^2+\epsilon L)$ and may take
$W\le X^{\kappa/8}$. Use $u=u_0+Ww$ with
$2.44X\le au\le 2.46X$ for $a=495,8448255$. For the two original
cases use $u\in[.71X,.72X]$ for $a=3$ and $u\in[.164X,.166X]$
for $a=15$. The parameter interval has length
$x\asymp_a X/W$. For primes $p>R$ outside $W$ forbid the roots
of $n-1$ and all positive offsets on both slopes up to $h$
if $p\le Y$, or up to $J$ if $Y<p\le Z$. Write $\nu_p$ for
the number of forbidden classes and $V=\prod(1-\nu_p/p)$.
Then $V=X^{-o(1)}$ since $\nu_p\ll h$.

On any progression of $w$ with step coprime to the sieve primes
and with $x'\ge X^{.3}$ terms in the interval, the survivor
count is between $x'V/2$ and $2x'V$. For the first range
use [the band proof](tie-forms.md#5-forcing-the-valuations-and-excluding-unwanted-primes)
with even orders $O(h)$ giving relative error $o(1)$ in
the independent model. For the second range use bands
$$
          2^{-i-1}\ln Z<\ln p\le2^{-i}\ln Z,\qquad i\ge0,
$$
cut off at $Y$. The sum of local hit probabilities in each
is $O_a(1)$ by Mertens and survival is bounded below in
terms of $a$. Use even Bonferroni order $m_i$ just above
$C_a(i+1)$ and the preceding odd order. Their expected
difference is at most $(O_a(1)/m_i)^{m_i}$, hence at most
$2^{-i-10}$ times the survival probability for large $C_a$.
The product of the upper bounds and the sum of single
differences times all other upper bounds therefore give
a majorant and an error bound with relative model error
below $1/10$ by independence and telescoping. The log
modulus of every monomial is
$$
       O(h^2)+\sum_i m_i2^{-i}\ln Z=O_a(h^2+\epsilon L),
$$
so we may take every modulus at most $X^{.01}$. As in the
linked proof, each squarefree modulus $d$ costs at most
$O(d\ln L)$ in rounding errors by counting the residue classes.
Their total $O(X^{.02}\ln L)$ is negligible. This proves
the asserted uniform count.

## 5. Bounded variations in the levels

Let $A=n-1$ or $n+at$, $1\le t\le r$. At the primes dividing
$F=aW$ its totient receives the assigned valuation and
$O_a(1)$ further bits. Indeed only fixed primes and its own
assigned large prime can divide $A$ there. The exact power
of two dividing $A$ is fixed by the initial progression.
All remaining prime divisors exceed $Z$ so their number is
bounded in terms of $\epsilon$. We check that all their
$p-1$ valuations can also be kept bounded.

On the surviving parameters the probability of a given prime
$p\nmid F$, $Z<p\le\sqrt X$, dividing $A$ is $O(1/p)$ by
Section 4. For a sufficiently large fixed integer $D$ the
sum of these bounds over $p=1\bmod 2^D$ is $O_\epsilon(2^{-D})$
by the prime number theorem in this fixed progression and
partial summation. For $p>\sqrt X$ in that class write $A=pl$.
With $g=(A,F)$ independent of $w$ we have $(l,F)=g$ and
$A=l\bmod 2^D l$. This selects at most one progression in
$w$ of step $2^D l/(2^D l,F)$, coprime to the sieve primes
since none divides $l$. Its length if consistent exceeds
$X^{.3}$ since $l\le3\sqrt X$. The probability for this $l$
is thus $O_a(2^{-D}g/l)$, using $v_2(F)=O_a(1)$.
In summing, all prime divisors of $l/g$ are fixed primes
from a bounded set, the one large prime assigned to $A$,
or primes in $(Z,3X]$. Hence
$$
                 \sum_l g/l\ll_a
                 \prod_{Z<p\le3X}(1-1/p)^{-1}\ll_{a,\epsilon}1
$$
by Mertens. Taking $D$ large proves the required upper bounds
simultaneously for a positive fraction of the sifted parameters.

There are $\gg_a xV$ such parameters. Pigeonholing the bounded
level variations and retaining disjoint pairs costs only a
constant. The [prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ choices of $K\in[X,1.03X]$ per pair making
$n-1-K$ prime $3\bmod4$ and the other current half-totient
even. All positions are legal through the fixed offset $H$
since $2.13X\le n<v\le2.88X$ in all four ranges. The depths exceed all levels,
so the actual column labels give the stated midpoints.
Counting incidences as in the original argument finishes.

## 6. An obstruction to two complete cancellations

Suppose the centers are $n=au,v=bu$ with any coprime
$a<b$. The only offset pairs giving proportional affine
forms in $u$ have offsets $at,bt$. Suppose also
$\varphi(au)=\varphi(bu)$. Then for $t>0$ a complete
cancellation would require
$$
 \frac{\varphi(b(u+t))}{\varphi(a(u+t))}
  \frac{\varphi(au)}{\varphi(bu)}=2^{(b-a)t}.
$$
By multiplicativity the left hand side is a product
$\prod_{p\mid ab}(1-1/p)^{e_p}$ with $e_p\in\{-1,0,1\}$
since $a,b$ are coprime. If any odd prime has nonzero
exponent, the largest such prime cannot cancel in the
product. Thus the only positive power of two possible
is two itself. This forces $b-a=t=1$. The other algebraic
ties in Section 2 necessarily retain nonzero remainders.
The obstruction concerns proportional forms and says
nothing about accidental equalities at nonproportional ones.

### How long can the proportional ties continue?

In fact the two lists in Section 2 are **maximal at their
respective slopes** if the first cancellation is complete.
Suppose the terms from $a(u+t),b(u+t)$ tie with their
binary weights for every $1\le t\le r$, $r\ge2$. In the
setting above $b=a+1$. We claim
$$
 \left\lfloor r^2/2\right\rfloor
 \ \le\
 \sum_{\substack{p\mid a\\p>2}}
 \left(1+\left\lfloor\frac{r-2}{p}\right\rfloor\right)v_2(p-1).
                                                            \tag{3}
$$
Indeed the complete cancellation at $t=1$ forces every odd
prime dividing $ab$ to divide neither $u$ nor $u+1$. Otherwise
its Euler factor would occur with nonzero exponent as these
arguments are coprime. The prime two must contribute a factor
of two for odd $t$ and one for even $t$. Hence the tie condition
at $t$ is precisely
$$
 2\lfloor t/2\rfloor =
 \sum_{\substack{p\mid (a,u+t)\\p>2}}v_2(p-1)
 -
 \sum_{\substack{p\mid (b,u+t)\\p>2}}v_2(p-1).
$$
Sum for $2\le t\le r$, discard the second sum and count the
possible occurrences of each $p$ to obtain (3).

For $a=495$ the right side is $4$ at $r=3,4$, ruling out
a fourth tie. For $a=8448255$ it is $12$ at $r=5,6$, ruling
out a sixth. The [integer check](experiments/adjacent/check_proportional.py)
also verifies the exact ratios by direct evaluation at CRT
representatives. In general the right side is at most
$\log_2 a+O(r\ln r)$, since
$\sum_{p\le r} p^{-1}\log p=O(\ln r)$ by Mertens' estimate.
Thus this way of producing $r$ consecutive proportional ties
requires $\log_2 a\ge r^2/2-O(r\ln r)$. This bound concerns
the offset pairs $(at,bt)$, with no restriction on jumps
from unrelated shifts.

## 7. A limit of extending the fixed-offset sieve to the full tail

Here is a limitation specific to the roughness step of Section 4.
Suppose we try to continue the exclusions for $m$ additional
forward offsets using primes up to $e^m$, where $m\to\infty$
and $\sqrt L\ll m\le L$. Allow any $O_a(L)$ primes to be removed
in advance, for example all primes already assigned in a
progression of polynomial size. Consider even just the remaining
primes
$$
                     e^{m/4}<p\le e^{m/2}.
$$
At each prime let the allowed residues of $u$ be those surviving
the conditions at $n-1$ and both slopes at the first $J$ offsets.
Start with the independent uniform residue model on these allowed
sets. We ask for no new hits even just on the first slope at
offsets $J+1,\ldots,J+m$.

For some absolute $c_1>0$ there is another probability measure
with exactly the same distribution modulo **every** squarefree
product of these primes through $\exp(c_1m^2)$, in which such
avoidance never happens. Thus no lower bound on avoidance can
follow solely from those marginal distributions, even if known
exactly. In particular when $m/\sqrt L\to\infty$ this covers
every fixed polynomial cutoff in $X$. This does not rule out
using actual arithmetic in addition to such marginals, or real
cancellation without excluding the new prime factors.

To prove this, for large $m$ each prime has between $m-O_a(1)$
and $m$ new forbidden residues within its allowed set. Indeed
the first slope alone gives $m$ distinct roots, and only
$O_a(1)$ old residues were excluded. Let $\pi_p$ be its
conditional hit probability. By Mertens and the negligible cost
$O_a(L e^{-m/4})$ in reciprocal sum of the removed primes,
$$
                 \sum_p\pi_p=(\ln2+o(1))m,\qquad
                 \max_p\pi_p=o(1).
$$
Group the primes greedily into disjoint blocks by stopping
each time the sum of hit probabilities reaches one. Ignore any
incomplete last block. There are at least $m/2$ full blocks.
In block $i$ the probability $p_i$ of no hit is at most $e^{-1}$.
Define $g_i$ to be one on no hit, and $-p_i/(1-p_i)$ otherwise.
It has mean zero and modulus at most one. Multiply the product
measure by
$$
                             1-\prod_i g_i .
$$
The density is nonnegative and vanishes under full avoidance.
Its conditional mean given any set of primes missing one full
block is one by independence. Every product meeting all blocks
is at least $\exp(m^2/8)$, so $c_1=1/10$ suffices. Independent
extra primes and any already fixed residues may be retained
unchanged in both measures.

This proves an order-of-magnitude obstruction for the avoidance
step itself. The broader [small conductor argument](transfer-limit.md)
addresses small real windows for a different pair of shifts.
