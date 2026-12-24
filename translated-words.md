# Many exact translations from a low upper precision

This gives a version of [the periodicity test](periodic.md)
at much shorter word lengths. At polynomial lengths, or even
at $\exp(C(\ln\ln X)^2)$, the copies can be far apart. We get
many distinct translations of the **same** word, simultaneously
at all these lengths off a single exceptional set. The test
counts actual binary digits, including possible carries at the
end of a word.

## 1. Statement

Use the notation of [common slopes](common-slopes.md). Put
$$
 S=\sum_{j\ge1}2^{-j}\varphi(j),\quad
 a_i=\varphi(i)/2,\quad s_i=\sum_{j\ge1}2^{-j}a_{i+j},\quad
 A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\pmod{2^m}.
$$
Number fractional binary digits starting at one and take the
terminating convention. Fix large integer $X$ and set
$$
 \begin{gathered}
 J=[2.4X,2.7X]\cap\mathbb Z,\qquad I=[2.45X,2.65X]\cap\mathbb Z,\qquad
 L=\ln X,\quad B=\ln L,\\
 k=\lfloor 2B\rfloor,\quad E=2^k/B,\quad N=\lceil X/E\rceil,\quad
 G=k\lceil B^{18}\exp(\kappa\sqrt B)\rceil
 \end{gathered}
$$
with $\kappa$ as in [the endpoint calculation](rare-pairs.md).
For a positive integer $D\le X/100$, let $\nu$ be the maximum number of
vertex-disjoint pairs $e,f\in J$ with
$$
 A_k(e)=A_k(f)=0,\qquad |s_e-s_f|<E,\qquad A_D(e)\ne A_D(f).       \tag{1}
$$

**Claim.** There are absolute constants $c>0$ and $C>0$ with
the following property. Forbid any list of at most $\exp(c\sqrt L)$
positive distances, even one selected from the data.
Then outside a single set of
$$
                  O\big(G(N+\nu)+X/L^5\big)                     \tag{2}
$$
positions $z\in I$, the following holds for every integer
$$
              \exp(CB^2)\le H\le D/4.
$$
The binary word of $S$ on $[z,z+H)$ occurs at
$\ge \exp(c\sqrt{\ln H})$ other starts in $[2X,3X]$,
all at allowed distances from $z$. The exceptional set may depend on
the list but is independent of $H$. In particular we may forbid
every distance up to $\exp(c\sqrt L)$, which can greatly exceed $H$.
Furthermore, with $T=\lfloor\exp(c\sqrt{\ln H}/4)\rfloor$,
either the word has a period at most $H/T$, or at least $T$
of these other occurrences can be chosen pairwise disjoint
and disjoint from the original.

In particular take $D=\lceil 4\exp(CB^2)\rceil+4$, or take
$D=\lfloor X^\theta\rfloor$ for any fixed $0<\theta<1$.
If a positive proportion of starts violate the claim, even with
different choices of length for each start, then $\nu\gg X/G$.
Each pair in (1) gives at the first differing bit
$$
 k<m\le D,\qquad A_m(e)-A_m(f)\equiv2^{m-1}\pmod{2^m},
 \qquad |s_e-s_f|/2^m<1/(2B).
$$
As in [the two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
it has odd current pairing at $\gg X/L$ depths in $[X,1.05X]$.
Under rationality $\nu=0$ eventually by the
[tail congruence](forward-windows.md#1-a-common-starting-point),
giving an exceptional bound $X L^{-2\ln2+o(1)}$ in (2).
A violation in excess of this bound at unbounded scales would
prove irrationality. We have no proof of such violations.

## 2. A local estimate from multiplicativity

Uniformly for the stated $H$, every interval of at most $3H$
integers and each fixed nonzero signed $g$, the number of $e$
in the interval with $e,e+g\in J$ and
$|s_e-s_{e+g}|<E$ is
$$
               O(H e^{-t/2}),\qquad
               t=\lfloor c_1\sqrt{\ln H}\rfloor .               \tag{3}
$$
Here $c_1>0$ is sufficiently small and $C$ sufficiently large
in terms of $c_1$. Choose them so $t\ge 2B$.
To check this extension of
[the local affine bound](common-slopes.md#2-a-single-gap-on-shorter-intervals),
interchange endpoints to take $g>0$. In that proof take $Y=H$,
$m=180t$, $Z=e^{128t}$. We record all changes to the ranges.

* The loss from classes shorter than $H^{9/10}$ is
  $O(e^{220t}H^{9/10})=o(H e^{-t/2})$. The error from ignoring
  prime factors above $Z$ is $O(L/Z)$, still $o(e^{-105t})$
  since $L=e^B$. The other errors there and $E/X$ are also
  $o(e^{-105t})$.
* For a remaining class of length $n\ge H^{9/10}$,
  $2m\ln Z\le a\ln n$ and $\ln n/(8\ln Z)\ge t$ by the choice
  of $c_1$, with $a$ the absolute constant of the
  [one-sided sieve comparison](tradeoff.md#1-an-upper-comparison-for-prime-divisibility-records).
  Also $\prod_{p\le 2m}p\le n^{1/100}$ eventually.
* Excluding the prime divisors of differences of the shifts
  still costs only $O(m^2 L e^{-8t})=o(1)$ in reciprocal sum in
  the band $(e^{8t}, e^{16t}]$. Thus in the independent model
  the probability of no isolated hit on the chosen $t$ shifts is
  at most $e^{-t/2}$. Erasing a hit and reinserting one prime
  changes a single Euler factor. Exactly as in the linked proof,
  the possible values are separated by $\gg e^{-36t}/t$ and the
  successful reinsertions have probability $O(te^{-8t})$.

This gives (3) after comparison. The lower limit on $H$ ensures
that even a difference $g$ chosen from the data cannot consume
the useful prime band.

## 3. Translations with both signs of the tail difference

Delete the endpoints of a maximum matching from (1). Delete also
both endpoints of every pair in $J$ at a forbidden distance with
$|s_e-s_f|<E$. Taking $c$ small enough costs $o(N)$ indices
by the [global affine estimate](affine-pairs.md), since its
distance allowance is $\exp(\lfloor c_0\sqrt L\rfloor/6)$
and $E<X\exp(-100\lfloor c_0\sqrt L\rfloor)$ for its fixed $c_0$.
Among the survivors with $A_k=0$ use bins $\lfloor s_i/E\rfloor$.
All indices of one bin agree at precision $D$ by maximality.
Order each bin by the real tail, breaking ties arbitrarily.
Mark its first and last indices as unusable sources, keeping
them as possible targets. There are $O(N)$ such indices by
$s_i\le(i+2)/2$. Every usable source $e$ has two distinct
possible targets other than itself, one on each side in tail
order, allowing equality.

Except at $O(X/L^5+G(N+\nu))$ integers $i\in J$, some
$e\in[i-G,i)$ is usable. Indeed use the
[gap estimate](jump-predictions.md#3-how-many-entries-are-needed)
and charge each deleted or unusable index at most $G$ times,
also excluding the first $G$ indices of $J$.
Denote this exceptional set by $F$.
Discard all $z\in I$ at which some interval $[z,z+4H)$
in the stated range has at least $H/2$ elements of $F$.
This costs $O(|F|)$ starts simultaneously. Greedily take a
longest remaining interval and remove every intersecting one.
Its triple covers them and the selected intervals are disjoint,
each having at least one eighth of its length in $F$.

At a surviving $z$, at least $H/2$ integers $i\in[z+2H,z+3H)$
are outside $F$. Thus there are $\ge H/(2G)$ usable sources
$z+2H-G\le e<z+3H$. For each choose a target $f$ from the
same bin, with the sign chosen below. Set $g=f-e$. Writing
$P_i=\sum_{v=3}^i 2^{i-v}a_v$, the exact identity
$2^{i-1}S=P_i+s_i+3\cdot2^{i-3}$ gives
$$
 2^{z+g-1}S-2^{z-1}S\equiv 2^{z-e}(s_f-s_e)\pmod1 .
$$
Indeed $2^D\mid P_f-P_e$ and $0\le e-z<D$.
The right side has magnitude below $E2^{-2H+G}<2^{-H-1}$.
Of the two possible directions from the fractional part of
$2^{z-1}S$ in its half-open grid cell of length $2^{-H}$,
one has room at least $2^{-H-1}$. Choose the target on that
side. This proves exact agreement of the $H$ digits even
when the source lies on a grid boundary. Both word starts
are in the asserted range since $|g|\le0.3X$.

By (3) each translation can have come from only
$O(H e^{-t/2})$ of these sources. Thus there are
$\gg e^{t/2}/G\ge\exp(c\sqrt{\ln H})$ distinct nonzero
translations, since $\ln G=o(t)$. If the word has no period
at most $H/T$, all starts including the original are separated
by more than $H/T$ by overlapping equal words. Greedily keeping
the original and then taking disjoint copies excludes at most
$2T+1$ starts per choice. Since the initial count is at least
$T^4$, this proves the claim.

## 4. Disjoint copies without a period exception

There is a consequence even for words too short to use (3)
directly. Write $M=\lfloor D/4\rfloor\ge\exp(CB^2)$ and
$T=\lfloor\exp(c\sqrt{\ln M}/4)\rfloor$. Outside (2), each
prefix of length $1\le h\le\lfloor M/(4T)\rfloor$ of the
length-$M$ word has at least $T$ disjoint copies, also disjoint
from the original prefix. Here we take no forbidden distances.
The same copies work for all such $h$.

Take $h_*=\lfloor M/(4T)\rfloor$. Use the $T^4$ or more other
starts given by Section 1, together with the original. If all
are separated by at least $h_*$ they already suffice. Otherwise
the distance between two closer starts gives a period $p<h_*$
of the length-$M$ word. Inside the original word, space copies
of the prefix by $p\lceil h_*/p\rceil\le2h_*$. This gives at
least $T$ additional copies.

One may retain prescribed exclusions for the disjoint copies
if $M\le\exp(c\sqrt L/3)$ and the original list has at most
$\exp(c\sqrt L/3)$ positive distances. Before using Section 1,
adjoin zero to that list and exclude every positive distance
within $M$ of a listed number. There are at most
$(2M+1)(1+\exp(c\sqrt L/3))\le\exp(c\sqrt L)$ such distances
for large $X$. If the other starts are separated by at least
$h_*$, shorten their words as before. Otherwise use the period
below $h_*$ inside **one of the other occurrences**. Its whole
interval is disjoint from the original prefix and all the new
starts are at allowed distances. As in Section 1 the enlarged
list is fixed before discarding the exceptional sources.
