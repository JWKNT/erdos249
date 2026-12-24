# How far back must one read to find a split?

In [the example with 37](experiments/adjacent/prime_37.md), two
pairs have the same residue through bit 26 and different residues
on bit 27. We give an equivalence using the same comparison
and a **sublinear** number of earlier terms. It keeps a common
prime in the two adjacent slots, the equal incoming totients,
and a common depth with odd pairing. Each comparison uses two
disjoint signed pairs. We have no proof yet of a split at
unbounded scales.

## 1. An exact test

Use the notation of [the adjacent prime construction](adjacent-prime-collisions.md#1-the-result).
Take integer $X$, $L=\ln X$, $h=\lfloor\kappa\sqrt L\rfloor$,
and put
$$
 N=\lfloor 2.5X\rfloor,\qquad
 Y=\left\lfloor X\exp(-.02\kappa\sqrt L)\right\rfloor,\qquad
 T=Y+\lceil 10\log_2 X\rceil .
$$
Here $\kappa>0$ is a sufficiently small absolute constant.
The entire conclusion of that construction holds in **the
prescribed interval** $[N,N+Y]$ with $X^{.022}$ disjoint
pairs per list in place of $X^{.05}$. In particular, at each
of $\gg X/L$ common depths $K$ there are at least $e^h$ lists.
The prime $p$, the delay $D$, the level $m$ and the two early
labels are common. Within each list the values
$$
              R(n,n')=P_{n+D}-P_{n'+D}
$$
agree modulo $2^d$ with $d=D+1+h$. Use the usual base delay
$D_0=\lceil\log_2(8X)\rceil$ here.

**Equivalence.** The series $S$ is irrational if and only if
at unbounded integer scales two pairs in one such list have
different $R$ modulo $2^T$. The lists may be chosen by any
rule satisfying the stated conclusion. In the irrational case,
on unbounded scales **every two pairs** within any one of these
lists have different $R$ modulo $2^T$, simultaneously for
all choices. Thus no search for a special pair inside the list
is needed in that direction. Computing $P_j\bmod 2^T$ uses
only the $T$ half-totients ending at $j$.

In the rational case write the reduced denominator as $2^a q$
with $q$ odd. For two pairs let $E$ be the difference of their
$R$ values and $F$ the corresponding difference of their
$H_D=s_{n+D}-s_{n'+D}$ values. At each sufficiently large
scale
$$
   q(E+F)\in 2^T\mathbb Z,\qquad 2^d\mid E,\qquad
                     |qF|\le 2.8qX<2^d .
$$
The first follows from $P_j+s_j=2^{j-1}(S-3/4)$ and
$N+D-1-T>a+2$. The last follows from $h\to\infty$ and the
base delay. Hence $F=0$ and $2^T\mid E$. This argument even
dispenses with the requirement that the gaps eventually be
multiples of each fixed integer.

For the converse put $b_X=N-1-T$, $Q_X=2^{Y+\lceil2\log_2 X\rceil}$
and $\epsilon_X=2^{-Y-\lceil5\log_2 X\rceil}$.
If $S$ is irrational there are arbitrarily large scales with
$$
           \min_{1\le v\le Q_X}\|v2^{b_X}S\|\ge\epsilon_X,      \tag{1}
$$
where the norm is distance to the nearest integer. Otherwise
for every large $X$ one has an approximant $z/(v2^{b_X})$
to $S$ with error less than $\epsilon_X/(v2^{b_X})$.
Distinct approximants at successive scales differ by at least
$1/(vv'2^{\max(b_X,b_{X+1})})$. Here $Y$, $T$ and $b_X$
change by $O(1)$ at a step, so both errors divided by this
lower bound are $O(X^{-3})$. The approximants must eventually
be identical, giving a rational limit.

At a scale satisfying (1), write the two pairs as $(n,n')$
and $(w,w')$ and take
$$
       v=2^D\left|2^{n-N}-2^{n'-N}-2^{w-N}+2^{w'-N}\right|.
$$
This is nonzero by the least power of two present, since all
four centers are distinct. It is at most $2^{D+Y+2}\le Q_X$
for large $X$. If $2^T\mid E$, then
$$
     \|v2^{b_X} S\|\le |F|/2^T\le 2.8X/2^T<\epsilon_X .
$$
This contradicts (1) and proves the equivalence once the
localized construction is established.

## 2. Getting prime predecessors in the shorter interval

We give the changes in the prime count because a lower bound
on a fixed proportional interval need not give one on a
prescribed shrinking interval. For $Q=X^{.18}$ there is a
set of $O(1)$ exceptional conductors, each having an odd prime
divisor, such that every modulus $f\le Q$ divisible by none
of them satisfies
$$
   \#\{p\text{ prime}: N\le p+1\le N+Y,\ p\equiv a\bmod f\}
            \gg \frac{Y}{\varphi(f)L} \qquad ((a,f)=1).        \tag{2}
$$

To see this, smooth inside the interval using a fixed
nonnegative smooth bump of integral one supported in $(0,1)$
in the coordinate $(p+1-N)/Y$. Use the
[short interval explicit formula](fixed-unit.md#7-shorter-intervals-of-centers)
at scale $X$, $\tau=Y/X=X^{-o(1)}$, height $T_0=X^{.01}$,
with the weight $\tau^{-1}$ times that bump and normalization
$1/X$. Equivalently, sum the original bump against $\ln p$
and normalize by $Y$. The principal pole contributes one. Summed over all primitive characters
of conductor at most $Q$, the errors from prime powers, the
new contour, residues at zero and zeros with $\Re\rho<1/2$
are $O(Q^2X^{-1/2}\tau^{-1}L^2)=o(1)$. The higher zeros above
$T_0$ cost $O(Q^2T_0 L(\tau T_0)^{-60})=o(1)$ by smoothness.

For $\Re\rho\ge1/2$, $|\Im\rho|\le T_0$, group by
$j\le(1-\Re\rho)L<j+1$. By
[Klurman, Mangerel and Teräväinen, Lemma 7.3](https://arxiv.org/pdf/1909.12280#page=17)
with exponent $5/2$, each group has size at most
$$
  O\big((Q^2T_0)^{(5/2)(j+1)/L}\big)=O(e^{.925(j+1)}).
$$
Each zero contributes $O(e^{-j})$. Choose a fixed $J_0$
large enough that the sum over $j\ge J_0$ is below $1/4$.
Exclude all conductors represented in the preceding groups.
Their number is bounded. No power of two, including one,
is excluded for large $X$ by the
[Iwaniec region in Thorner and Zaman (3.1)](https://arxiv.org/pdf/2108.10878v2#page=6)
applied at modulus a power of two. The width is
$\gg (L\ln L)^{-3/4}$ in this range. The possible real
exception has primitive conductor dividing eight, a fixed
finite set with no zero at one. Every primitive character
of conductor dividing $f$ induces just one character on $f$,
with unchanged values on the sampled primes since $p>f$.
Orthogonality therefore leaves at least half the principal
main term in the weighted progression count. Bounding the
bump above gives (2).

## 3. Counts after localization

Here are details checking the losses in
[Sections 2–6 of the construction](adjacent-prime-collisions.md#2-a-set-of-multipliers-with-a-uniform-sieve-bound).
Avoid one odd prime from each exceptional conductor in (2).
Stop the two independent product chains at the last budget
$W_b\le .084L$ in each. Then $W_b>.080L$, so before reducing
modulo $M$ the count is at least $X^{.1088}$ and each product
$c$ is at most $X^{.168}$. Require $M\le X^{.0002}$, automatic
for small enough $\kappa$ since $\ln M\le h(10h+\ln 2)$.

The two-prefix character bound there is needed only up to
$X^{.035}$ in place of $X^{.08}$. Each chain still reaches
twice the logarithm of this cutoff. All conductors used in
the truncated sieve, including the dyadic enlargement, remain
in range since $2M\exp(400000h^2)\le X^{.035}$ for sufficiently
small $\kappa$. Thus the uniform sieve and the maximum early
label bound are unchanged. In the notation of that proof
$$
          N'=|C'|\ge X^{.108},\qquad
          U=X/(MZ)\ge X^{.831},\qquad 4Mc<X^{.18}.
$$

For each $c\in C''$ the same reduced progression for $cu-1$
now gives $\gg U\tau/L$ choices of $u$ by (2). Removing
$(u,c)>1$ costs $O(U\tau\sum_{p\mid c}1/p+L)=o(U\tau/L)$,
using the actual length of the interval for $u$.
Consequently $\gg U\tau/L$ multipliers each have
$\gg N'\tau/L^2$ eligible vertices. The bad-pair deletion
in [equations (10)–(11)](adjacent-prime-collisions.md#4-avoiding-prescribed-values-of-the-delayed-differences)
uses the whole longer progression. Its exceptional set is
$O(Uh\exp(25000h-w/3))=o(U\tau/L)$, since $w\ge10^6h$.
After grouping, a largest group still has at least
$$
   N'\tau L^{-2} A^{-.35-o(1)}\gg N'e^{-.4h},
       \qquad A=2^h,
$$
up to an absolute constant on the left, since
$.02+.35\ln 2<.4$. Hence the simultaneous choice of a
prime and two different early labels works without change.

Finally take the heavy class threshold $\lceil X^{.023}\rceil$.
The heavy case yields $X^{.023-o(1)}$ disjoint pairs. In
the light case we have at least
$X^{.831+2\cdot.108-o(1)}=X^{1.047-o(1)}$ good occurrences.
Fixing the common data and late residue costs $X^{1+o(1)}$
choices and greedy matching loses at most $X^{.023+o(1)}$.
This gives $X^{.024-o(1)}$ disjoint pairs in that case.
The remaining interval, list and depth selections lose only
$X^{o(1)}$ per list, proving the claimed $X^{.022}$ bound.

The length $T$ is still vastly larger than the one additional
bit in the finite example. The open step can be stated without
estimating real tails. It suffices to show that two of the
equal low residues extend differently at any bit up to $T$
on unbounded scales.
