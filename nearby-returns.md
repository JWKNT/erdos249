# Choosing the signs on both sides of an equal-totient step

We can place an equal-totient step near a chosen offset on a
pair with a nonconstant two-term cancellation. Around that step
we can prescribe the signs of **all** the signed errors for
$\asymp\sqrt{\ln X}$ consecutive depths, subject to agreement
at the doubling itself. Every level in this interval is visible.
The construction works in any fixed number of windows on the
same two positions with odd pairing.

This strengthens [the spaced returns result](spaced-returns.md)
in three respects. The location error is smaller than $X/(\ln X)^A$
for every fixed $A$. The guaranteed levels grow at least as fast
as $\sqrt{\ln X}$. The real differences in these windows have
size comparable to $X\exp(-c\sqrt{\ln X})$. This still leaves
a gap to the irrationality criterion.

## 1. Statement

Put $a_j=\varphi(j)/2$ for $j\ge3$, $P_2=0$,
$P_j=2P_{j-1}+a_j$ and $s_j=\sum_{l\ge1}2^{-l}a_{j+l}$.
For $n>v$ write
$$
 \Delta f_j=f_{n+j}-f_{v+j},\qquad
 M_j=1+v_2(\Delta P_j),\qquad e_j=\Delta s_j/2^{M_j}.
$$
Take
$$
 L=\ln X,\quad B=\ln L,\quad F=\exp(B^{1.32}),\quad
 \omega=F^{-.01},\quad T=c\sqrt L,\quad m=\lfloor T\rfloor.
$$
For every fixed positive integer $b$ there are $c>0,C>1$ such
that the following holds for every sufficiently large $X$.
Specify $b$ requests. Each consists of an offset $z$ with
$|z|\le .02X$ and signs $\sigma_d\in\{-1,1\}$ for $-m\le d\le m$
with $\sigma_{-1}=\sigma_0$. Both the offsets and the signs can
depend on $X$.

At each of $\gg X/L$ common depths $K\in[X,1.03X]$ there are
at least $X^{.71}$ disjoint pairs $n>v$ in $[2.4X,2.7X]$ with
$$
 \begin{gathered}
 X^{.002}\le n-v\le X^{.998},\qquad
           a_{n-1-K}\text{ odd},\quad a_{v-1-K}\text{ even},\\
  2\Delta a_0+\Delta a_1=0,\quad \Delta a_0\ne0,\qquad
  \Delta P_1=4\Delta P_{-1},\quad \Delta s_1=4\Delta s_{-1},\\
          e_1=e_{-1},\qquad
          \max_{-1\le j\le1}|\Delta s_j|\le X^{.9}.
 \end{gathered}                                                   \tag{1}
$$
Some $-1\le j\le1$ satisfies $.001\log_2 X\le M_j\le.51\log_2 X$.

For **each** request and each such pair there are at least
$X^{.0001}$ integers $u$ satisfying
$$
 \begin{gathered}
 |u-z|\le CX\omega,\qquad
 \varphi(n+u)=\varphi(v+u),\\
 \Delta P_u=2\Delta P_{u-1},\quad
 \Delta s_u=2\Delta s_{u-1},\quad
 M_u=M_{u-1}+1,\quad e_u=e_{u-1}.
 \end{gathered}                                                   \tag{2}
$$
For every $-m\le d\le m$ we simultaneously have
$$
 \begin{gathered}
 m+1\le M_{u+d}\le X^{1-.0001},\qquad
 \operatorname{sgn}(e_{u+d})=\sigma_d,\qquad
 C^{-1}Xe^{-3T}\le|\Delta s_{u+d}|\le CXe^{-3T}.
 \end{gathered}                                                   \tag{3}
$$
In fact for some $A\asymp Xe^{-3T}$ depending on the offset,
$\Delta s_{u+d}/A$ is within $.01$ of $\sigma_d$ for $d\ne-1$
and within $.01$ of $\sigma_{-1}/2$ for $d=-1$.

The two signed positions $n-1-K,v-1-K$ stay fixed. At depth
$K+1+j$ their weighted difference is exactly $2^{M_j-1}$
modulo $2^{M_j}$ at every slot with a stated upper level bound.
This is an unconditional assertion. It does not force a strict
drop at the center of (1) or an equality immediately before it.

For example use two requests with $z=\pm X\sqrt\omega$.
Then the equalities occur on both sides at distances
$$
               (1+o(1))X\exp(-.005(\ln\ln X)^{1.32}).
$$
One window can have constant positive sign and the other
alternating signs except at the forced agreement.

## 2. Fitting the gaps

Use [the grouping and separation argument](spaced-returns.md#2-finding-a-well-spaced-tuple)
with its same constants, including $H=\lfloor .001L\rfloor$,
$V=\operatorname{lcm}(1,\ldots,H+1)$. In a group with at least
$X^{.005}$ remaining centers we can choose any fixed number $k$
of them with
$$
 \begin{gathered}
  n_1<\cdots<n_k,\qquad D=n_k-n_1\le X^{.998},\\
  g=n_j-n_i\ge\max(X^{.002},\lambda D),\qquad V^2\mid g
                                                \quad(i<j)
 \end{gathered}
$$
for some fixed $\lambda>0$. All pairs in the group already have
the return, tail and level assertions of (1). Take $\eta=.001$,
choose $r$ as in [the sieve lemma](return-sieve.md#1-uniform-hypotheses),
then take $k$ large enough that any coloring of its edges in
$b$ colors has a monochromatic clique of size $r$.

Use the [smooth grid lemma](smooth-spacing.md) with $T$ there
equal to $F$ here, targets $(n_i-n_1)/D$ and the possible
exceptional prime $p_*$ of the sieve lemma. It exceeds $2k$
eventually. When absent take any prime above $2k$. We get
$$
 h_i=F(1+(n_i-n_1)/D)+O(F\omega),\qquad Q=\prod_i h_i.
$$
Each $h_i$ and $h_j-h_i$ divides $\operatorname{lcm}(1,\ldots,H)$
and avoids $p_*$. Thus for each edge
$$
 U=\frac{g}{h_j-h_i}=\frac D F(1+O_\lambda(\omega)),\qquad V\mid U.
$$
In particular the ratios between the $U$ are $1+o(L^{-1/2})$,
as required to place the prime divisors. We have $U\ge X^{.001}$
and $\ln Q=O_k(B^{1.32})$.

For a request with offset $z$, use the prime forms and interval
$$
 f_i(t)=(Q/h_i)t+1,\qquad x_0=\frac{F(n_1+z)}{DQ},\qquad
                 x_0\le t<x_0+x_0\omega .
$$
Then $X^{.002-o(1)}\le x_0\le 4X$. The arguments on each edge
$$
                  a=U(Qt+h_i),\qquad a'=U(Qt+h_j)
$$
satisfy $a'-a=g$ and
$$
        u=a-n_i=a'-n_j=z+O_\lambda(X\omega+D)=z+O_\lambda(X\omega)
$$
since $Uh_i=O(D)$ and $D=o(X\omega)$. All size and slope
hypotheses of the sieve lemma hold with $R=1/\omega$.

## 3. One pair for all requests

For each request apply the sieve lemma with $\delta=.01$ and
$\tau_d=\sigma_d$ except $\tau_{-1}=\sigma_{-1}/2$.
For any $r$ vertices there are at least $x_0X^{-.0001}$
parameters giving two prime hits within them and the conclusions
of that lemma. Thus some edge in those vertices has at least
$X^{.0008}$ good parameters for this request by pigeonholing.
Here a good parameter on an edge gives (2), the lower level
bounds, the sign and the approximation in (3), with
$A=(j-i)a e^{-3T}/2$. The identities in (2) follow directly
from equality of the two totients.

There is one edge with this many good parameters for every
request. Otherwise color each edge by a request on which it
fails. A monochromatic clique of size $r$ is impossible by the
preceding paragraph. Keep that edge and set $n=n_j,v=n_i$.

## 4. Visibility on the whole interval

For each request the offsets $u$ for this edge are spaced by
at least $UQ\ge X^{.001}$. Fix one $d$ with $|d|\le m$.
Partition the offsets into intervals of length
$Z=\lfloor X^{1-.0003}\rfloor$. At most one $u$ per interval
has $M_{u+d}>2Z$. Indeed, if two such offsets have difference
$h>0$, at $j=u+d$ for the first one
$$
 \Delta P_{j+h}-2^h\Delta P_j
    =\sum_{l=1}^h2^{h-l}\Delta a_{j+l}
    =2^h\Delta s_j-\Delta s_{j+h}.
$$
This integer is divisible by $2^{2Z}$ and has magnitude
$O(X2^Z)<2^{2Z}$. Its vanishing contradicts $h\ge X^{.001}$
and the two-sided real bounds in (3). Thus even after summing
over all $d$ we discard only $O(mX^{.0003})=o(X^{.0008})$
offsets. All the others have every level at most $2Z$.

Remove the pair and repeat. As in [the previous selection](spaced-returns.md#6-selecting-the-pair-and-making-the-levels-visible)
there are $X^{1-2(.499)/3.51-o(1)}$ or more disjoint pairs.
For each pair the [prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ depths with the required parity. Counting incidences
gives the stated number of common depths since $1-2(.499)/3.51>.71$.
For each claimed depth $K'=K+1+j$ we have $|j|\le .03X$
eventually, so both positions lie in $[K'+3,2K'+2]$.
The omitted prefix in each finite weighted column is a multiple
of $2^{K'}$. All the indicated upper bounds on levels are smaller
than $K'$, proving the finite midpoint claims.

## 5. The missing inequality

For rational $S=\sum_{l\ge1}\varphi(l)2^{-l}$ with odd denominator
part $q$, use $P_i+s_i=2^{i-1}(S-3/4)$. At every slot in (3)
we would have
$$
  q\Delta s_j\equiv-q\Delta P_j\pmod{2^{M_j}},\qquad
  |e_j|\ge 1/(2q),\qquad
  M_j\le\log_2 X-3T/\ln 2+O_q(1).
$$
The last upper bound uses the real estimate of (3). Beating
$\log_2 X-3T/\ln 2$ by an unbounded amount even at one selected
slot along a sequence of scales would prove irrationality.
The lower bound here is only $\lfloor T\rfloor+1$.

## 6. How many different patterns occur on a single pair?

For fixed length the answer is all patterns consistent with the
doubling. Include each of them as its own request at the same $z$,
extending them arbitrarily to the longer intervals. One can
likewise do this on both sides of the return.

There is a quantitative version even for growing lengths. Keep
the same constants for $b$ requests. For each request $i$ take
a probability distribution $\mu_i$ on its allowed sign words
of length $2m+1$. There are pairs in the same quantities as in
Section 1 such that, **for each request**, the words realized
at least $X^{.0001}$ times on that pair have $\mu_i$-mass at
least $1/\binom r2$. All the bounds (1)–(3) still apply.

Indeed keep the same tuple of $k$ centers throughout the argument
in Section 3. For each $r$-subset, the union over its edges of
the sets of words with at least $X^{.0008}$ good parameters
is the full set, by the uniformity of the sieve lemma. One edge
therefore covers mass at least $1/\binom r2$. Apply the coloring
argument to this property for each request. Section 4 removes
too few offsets to lose any of these words, even when applied
separately to each word. The parity selection uses only the pair.

In particular take uniform distributions. On each selected pair
we get at least $2^{2m}/\binom r2$ distinct words per request.
Moreover some set of at least $m-O_r(\sqrt m)$ slots per request
admits **every assignment of signs** on that pair. Delete the
duplicate coordinate $-1$ and view a word as the subset of the
$2m$ slots carrying a positive sign. A family with no set of
$t$ slots supporting all assignments has size at most
$\sum_{j<t}\binom{2m}j$. To see this, split on the last coordinate
and use induction on the union and intersection of the two
projected families. The union cannot support all assignments on
$t$ slots, and the intersection cannot do so on $t-1$ slots.
The sum bound now follows by Pascal's identity, starting with
the empty family for $t=0$. For $t=\lfloor m-C_r\sqrt m\rfloor$
that sum is strictly less than $2^{2m}/\binom r2$ by Chebyshev's
inequality for a binomial variable of variance $m/2$, taking
$C_r$ large enough. These freely assignable slots need not be
consecutive.

## 7. Finite checks

The [saved examples](experiments/adjacent/returns/signs.tsv)
include a strict drop with $n=2650208$, $v=2648018$, $K=1135193$.
The levels are $18,4,20$ and $|e_{-1}|=|e_1|<.02113$.
All sixteen possible sign words of length five occur at
equal-totient steps before the return, and all sixteen occur
again after it. A second pair with $n=2285251$, $v=2285131$,
$K=979364$ gives all 64 words of length seven counting the
two sides together. The [checker](experiments/adjacent/returns/check.py)
bounds each tail remainder and checks every level and the
original odd pairing. These examples check sign coverage and
strict drops. They do not test the asymptotic constants.
