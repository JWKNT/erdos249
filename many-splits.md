# One prime at more than half the logarithmic levels

Take $J=[2.4Y,2.7Y]\cap\mathbb Z$, $L=\ln Y$,
$s=\log_2 Y$, $D=\lceil s\rceil$,
$a_n=\varphi(n)/2$ for $n\ge3$ and
$$
 A_i(m)=\sum_{j=0}^{m-1}2^j a_{i-j}\pmod{2^m},\qquad
 W_K(n)=\sum_{j=1}^K2^{K-j}a_{n+j}.
$$

**Theorem.** There are absolute constants $\delta>0$, $C_0,C>1$.
For every large $X$ there is an integer $Y\in[X,C_0 X]$ with the
following property. Fix $1/15<\gamma<1$. In **every** interval of
$h\ge Y^\gamma$ consecutive depths inside $[Y,1.05Y]$, at
$\gg_\gamma h$ depths there are at least $Y/L^C$ primes
$p\equiv3\bmod4$ with $K+p\in J$ satisfying the following.

For each such $p$ there are at least $(1/2+\delta)s$ different
precisions $1\le m\le D$. At **each** of them there are at least
$Y^\delta$ distinct positions $n$ with $K+n\in J$ and
$$
   a_n\text{ even},\qquad W_K(p)-W_K(n)\equiv2^{m-1}\pmod{2^m}.
                                                               \tag{1}
$$
These are two coefficients $+1,-1$ with odd current pairing.
Both positions are in $[K+3,2K+2]$. The same prime also works for
every $m\le\lfloor0.64066\sqrt s\rfloor$.

In particular at least $(\delta/2)s-O(1)$ of the levels lie
**above** $(1/2+\delta/2)s$. This improves the
[earlier count of levels](experiments/support/branches.md)
on a sequence of scales with bounded ratios. The levels may
have gaps. Even $D$ falls short of
$1+\lceil\log_2(Y\ln\ln Y)\rceil$, the
[first-bit target](experiments/adjacent/first_bit.md).

## 1. A family spread among small residue classes

Use [the construction of consecutive centers](consecutive-growth.md#1-a-supply-of-consecutive-integers)
with its fixed admissible tuple $f_i(t)=(F/b_i)t+1$ of size $k$.
Write $B_0=\ln\ln X$, $W=\prod_{\ell\le B_0}\ell$ over primes.
For each class $r\bmod W$ on which none of the forms vanish
at any prime dividing $W$, apply
[Maynard, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3)
to $f_i(Wv+r)$ separately, taking $0\le r<W$.
At primes dividing $W$ all values are units, and at other primes
the change of variables is bijective. Since $W=(\ln X)^{1+o(1)}$,
the slopes are within the theorem's allowance with its parameter
$\epsilon=1/10$. The constants are positive and $O(W)$. On
$4X\le Wv+r\le4.04X$ the interval length is proportional to
$X/W$. There are uniformly $\gg X/(W(\ln X)^k)$ choices with
at least two prime hits in **each** such class.

Retain the same number of these choices per class, the integer
part of a sufficiently small constant times that lower bound.
The number of classes is
$\gg W/(\ln B_0)^k$ by admissibility and Mertens' theorem,
since at most $k$ residues are excluded per prime. Choose a
most frequent pair of prime hits among the retained choices,
discarding the others. As in the linked construction this gives
$Y\asymp X$ in the stated range, and centers
$$
        j=\lambda t+u,\qquad j-1,j,j+1\in J,
        \qquad a_{j+1}/a_j=r_0/s_0
$$
for fixed positive integers $\lambda,u,r_0,s_0$ from a finite
list. Indeed $j$ and $j+1$ are fixed multipliers times the two
primes. Multiplicativity makes both half-totients linear in $t$.
The number retained is $\gg Y/L^{k+1}$. On **every** subset of
these centers the number of centers and number $N$ of distinct
labels $A_i(D)$ across the three slots satisfy
$$
                   \#\{\text{centers in subset}\}\ll N^{2-\nu} .      \tag{2}
$$
Here $\nu>0$ is absolute by the
[projection estimate](consecutive-growth.md#3-applying-the-projection-bound)
with $2^D\ge Y$.

## 2. Counting levels with many choices

Take $\delta>0$ so small that
$$
               (1/2+4\delta)(2-\nu)<1 .
$$
Form the tree of **distinct** $A_i(D)$ for $i\in J$, reading
the bits starting at the least significant. On the path to a
leaf call a level rich if the other child contains at least
$T=\lceil Y^{2\delta}\rceil$ leaves. Every leaf there supplies
a different alternative endpoint $i'$ with
$A_i(m)-A_{i'}(m)=2^{m-1}\bmod 2^m$ at this level $m$.

For integer $w\ge0$, at most $2T(D+1)2^w$ leaves have at most
$w$ rich levels. To see this, follow the unique child of size
at least $T$ whenever exactly one exists. Each step sets aside
fewer than $T$ leaves. At a node with neither child large the
whole subtree has fewer than $2T$ leaves. If both are large,
each remaining path scores one and we recurse in each child
with budget $w-1$. In the latter case the bound follows also
by direct induction on the height, as the two subtrees at a
binary split of height $D$ together cost at most $2TD2^w$,
and a one-child continuation costs at most $T+2TD2^w$.

With $w=\lceil(1/2+\delta)s\rceil$ these leaves use at most
$Y^{1/2+3\delta+o(1)}$ labels. By (2) the centers for which
**all three slots** use such labels number at most $Y^{1-\epsilon_0}$
for some fixed $\epsilon_0>0$. For each other center choose
one rich path with more than $w$ rich levels. Retain a most
frequent slot $i=j+a$, $a\in\{-1,0,1\}$. Let $\mathcal F$
be the resulting set of endpoints, $P=|\mathcal F|$.
Thus $P\gg Y/L^{k+1}$, and the remaining $t$ comprise a fixed
positive fraction of the original equal-size samples taken
over the allowed classes. Fix $T$ distinct alternatives per
rich level of every selected endpoint before choosing $K$.

## 3. An average for the two-prime sieve

Write
$$
        G(b)=\prod_{\ell\mid b,\ \ell>2}(1-2/\ell)^{-1}
$$
for nonzero integers $b$, taking only prime factors. We claim
$$
              \sum_{i,i'\in\mathcal F,\ i\ne i'}G(i-i')
                          \ll P^2.                            \tag{3}
$$
The factors dividing the fixed $\lambda$ cost a constant, so
use $t-t'$ for $i-i'$. Split $G$ at $B_0$ and apply Cauchy–Schwarz.

For the part up to $B_0$, we may average its square over two
independent original choices before deletions, including the
diagonal with every small prime factor present. This only costs
a constant by the retained fraction. The $t$ classes are uniform
on the allowed residues and independent across primes by the
Chinese remainder theorem. Thus the chance of local equality
is at most $1/(\ell-k)$ for $\ell>k$. The finitely many smaller
primes cost a constant, and the other local factors in the mean
square are $1+O_k(1/\ell^2)$, proving a bounded mean square.

For $G_>$, the part above $B_0$, let $b_0=\lceil B_0\rceil$.
For fixed $t'$,
$$
 \sum_{1\le |n|\le 5X}G_>(n)^{2b_0}
 \ll X\prod_{\ell>B_0}
       \left(1+\frac{(1-2/\ell)^{-2b_0}-1}{\ell}\right)
 \ll X .
$$
Indeed expand the nonnegative product and count multiples.
The exponent in the product bound is
$O(\sum_{\ell>B_0} b_0/\ell^2)=O(1)$.
Using $n=t-t'\ne0$, the average of $G_>(t-t')^2$ over
the selected $t$ is $O((X/P)^{1/b_0})=O(1)$ by Hölder.
This proves (3).

## 4. One marked endpoint for the whole list

In the given block of $h$ depths write $Z(K)$ for the number
of $i\in\mathcal F$ with $p=i-K$ prime $3\bmod4$.
By [Koukoulopoulos, Theorem 1.3](https://dms.umontreal.ca/~koukoulo/documents/publications/shortaps.pdf#page=3)
as in the [short block argument](short-blocks.md#1-the-sample-and-the-prime-marks),
all but $O_{A,\gamma}(Y/L^A)$ endpoints of $J$ have
$\gg_\gamma h/L$ marks. Here $x=3Y$, $Q=4$ and the initial
points $i-\max K-1$ are distinct. Take $A>k+2$. Then
$$
             \sum_K Z(K)\gg_\gamma hP/L .
$$
For two distinct endpoints an upper sieve on $K$ gives at most
$O_\gamma(hG(i-i')/L^2)$ simultaneous marks. For example,
use [the progression sieve](odd-valuations.md#11-a-sieve-in-one-progression)
with the interval length $h$, excluding two classes at each odd
prime up to $h^\sigma$ for sufficiently small fixed $\sigma>0$,
except divisors of $i-i'$. The proof there applies to all odd
primes, using $2/\ell<1$, and only the interval length enters
the counts in residue classes. The primes
being detected exceed the cutoff and $\ln h\asymp_\gamma L$.
The diagonal contributes at most $hP$. Thus (3) gives
$$
               \sum_K Z(K)^2\ll_\gamma hP^2/L^2 .
$$
Discard depths with $Z(K)$ below a sufficiently small multiple
of $P/L$. Cauchy–Schwarz on the remaining first moment gives
$\gg_\gamma h$ retained depths.

We finally check current parity for all selected lists at once.
For any fixed list of $T$ endpoints the probability, at a
uniform depth in the block, that more than $T/4$ give primes or
twice primes is $O_{A,\gamma}(L^{-A})$ for every fixed $A>0$.
Use the [short block moment bound](prime-pair-candidates.md#2-uniform-control-in-the-depth-block)
with $j=\lceil\ln L\rceil$ and threshold $T/4$.
For a single endpoint, prime powers of exponent at least two
or twice such powers occur at $O(\sqrt h\,L)$ depths. Indeed
for each exponent $b\ge2$ there are $O(1+h^{1/b})$ powers
in an interval of length $h$, and there are $O(L)$ exponents.
Hence by Markov the probability that more than $T/4$ entries
come from such powers is $O(L/\sqrt h)$. By the
[parity classification](seven.md#1-prime-endpoints-with-even-current-entries)
this accounts for all remaining odd entries.

Each endpoint has at most $D=O(L)$ lists. Summing these bounds
and applying Markov again shows that, outside $o(h)$ depths,
at most $P/L^2$ endpoints have even one list with fewer than
$T/2$ even alternatives. Removing them still leaves
$\gg_\gamma P/L$ marked endpoints at $\gg_\gamma h$ depths.
For each surviving mark the other endpoints give positions
$n=i'-K$ satisfying (1) since $W_K(i'-K)\equiv A_{i'}(m)$.
Here $T/2\ge Y^\delta$ eventually. Companions at different
levels are automatically distinct, as a pair has only one
first differing bit. One may take $C=k+3$.

The assertion at all the lowest precisions follows from
[the every-residue proof](experiments/support/prefix.md#1-every-residue).
Use its construction inside $[2.4Y,2.7Y]$, which still contains
an interior dyadic subinterval of proportional length. For each
$m$ ask for the even column with label $W_K(p)-2^{m-1}$
modulo $2^m$, lifting that target arbitrarily to the full
prefix precision. The enlarged progression there gives
$\gg Y^{1-13/30}/L$ choices, more than $Y^\delta$
after decreasing $\delta$ if necessary.
