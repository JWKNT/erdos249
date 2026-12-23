# Prime spacing, bounded clusters and sparse binary expansions

Use the prime-label notation of
[Four signed columns, Section 6](four-count.md#6-a-quantitative-gain-from-separated-prime-labels).
At $K$ let $M_K=2^{\lfloor2\log_2 K\rfloor}$. We take no exclusions.
Labels are the residues $W_K(p)\bmod M_K$ for primes
$p\equiv3\bmod4$ in $I_K=[K+3,2K+2]$. For a nonempty subset of
**distinct** labels, let $R$ be its cardinality and $C$ the number
of ordered pairs at circular distance $\le2K$, including equal
pairs. Put $L=\ln X$, $B=\ln\ln X$ at integer scale $X$.

We distinguish three questions.

* Can one choose subsets with $C/R^2\to0$ at unbounded depths?
  This is equivalent to irrationality of $S$.
* Can one simultaneously secure $R/(\ln K(\ln\ln K)^6)\to\infty$?
  Failure at all unbounded sequences would force the binary digits
  into the sparse periodic description of Section 2. The
  [four-column growth theorem](four-growth.md) avoids needing
  this simultaneous property.
* Does $C/R^2\to0$ along a sequence for the **whole** set of
  prime labels? This remains open under irrationality. Section 3
  gives an obstruction for very sparse expansions.

## 1. Choosing the subset

Rationality forces $C/R^2\ge1/q$ for every subset at all large
depths, where $q$ is the odd denominator part, by the
[prime spacing criterion](four-count.md#6-a-quantitative-gain-from-separated-prime-labels).

If $S$ is irrational, use the unbounded scales $X$ of
[the separated interval argument](four-growth.md#1-a-separated-interval)
with $\gamma=0$. It gives $H\asymp\ln X$ consecutive endpoints
beginning at $b=\lfloor2.2X\rfloor$ whose labels have pairwise
distances greater than $10X$ for **all** depths in $[X,1.05X]$.
Indeed the proof uses the common lower dyadic precision $m(X)$,
and circular distances cannot decrease upon lifting.

Fix $r$. For all large $X$ there are $r$ primes $3\bmod4$
in $[1.16X,1.19X]$ of diameter bounded in terms of $r$.
Use [Maynard, *Dense clusters of primes in subsets*, Theorem 3.4](https://arxiv.org/pdf/1405.2593#page=3)
with fixed $\epsilon=1/10$, $m=r$, its resulting tuple length
$k_0$, $x=1.16X/4$ and $y=0.02X/4$. The $k_0$ forms
$4n+3+jD$ with $0\le j<k_0$ and
$D=4\prod_{p\le k_0}p$ are admissible. At primes dividing $D$
there is at most one forbidden residue, and at all other primes
there are fewer forbidden residues than the prime. The coefficients
are fixed, the interval length is proportional to $x$, and the
fixed shifts fit in the extra $0.01X$ for large $X$.

Set $K=b-p_{\min}$ for the least such prime. For large $X$ this
lies in $[X,1.05X]$, and all $r$ primes fall into the separated
interval after adding $K$. Thus we can take $R=r$ and $C=r$.
Letting $r$ grow by diagonal selection proves the equivalence.
It gives no rate sufficient for the diagonal term in the
four-column bound.

## 2. A sparse periodic description under failure for large subsets

Suppose there is **no** sequence of depths $K\to\infty$ with
subsets satisfying both
$$
       C/R^2\to0,\qquad R/(\ln K(\ln\ln K)^6)\to\infty.
                                                                  \tag{1}
$$
Then for some $c>0$ and all large $X$ the following hold.

1. There are $O(L^2 B^6)$ different length-$\lfloor\log_2 X\rfloor$
   binary words starting at positions in the digit interval
   $[2.3X,2.7X]$ of $S$. Outside at most
   $X\exp(-c L/B)$ starting positions there are only $O(B^2)$
   such words.
2. On that interval the digits agree with periodic strings of periods
   $O(B^2)$ on disjoint consecutive segments. The number of segments
   and the number of uncovered digits are both at most
   $X\exp(-c L/B)$, decreasing $c$ if needed. Consequently for
   fixed implicit constants the number of possible strings on the
   interval is at most $2^{X\exp(-c' L/B)}$ for some $c'>0$.
3. In fact a fixed period works on all the segments after modifying
   the constant in the error bound. The digits violate this period
   only on a sparse set as quantified in (3) below.

Here the first binary digit after the point has position one and
dyadic rationals use terminating expansions.

### Sampling labels at different depths

Take $m=\lfloor2\log_2 X\rfloor$, $M_0=2^m$,
$k=\lfloor\log_2 X\rfloor$, $T=2^k$, and $w=M_0/T\asymp X$.
The endpoints $e\in[2.2X,2.8X]$ give fixed labels
$$
 A_e=\sum_{j=0}^{m-1}2^j a_{e-j}\pmod{M_0}
$$
for every depth $X\le K\le1.05X$, at positions $e-K$.
Partition the circle of order $M_0$ into $T$ successive bins
of width $w$. For a given $K$ mark an endpoint if $e-K$ is
prime $3\bmod4$. Labels from marked endpoints lift to prime labels
modulo $M_K$.

At any such $K$, the marked labels occupy $O(L B^6)$ bins.
Otherwise, taking one label per bin along a sequence violating
this bound gives (1): each projected label can have close
neighbors in only $O(1)$ bins. Likewise there are only $O(1)$
bins with at least $d=\lceil L B^6\rceil$ distinct marked labels.
Otherwise along a sequence one could select $d$ per such bin,
giving $C\ll d R$ and again (1). Both statements use that a
close pair upstairs must be close after projection, while
different labels downstairs remain different.

Choose $K$ uniformly in the depth interval. Every endpoint has
mark probability $\asymp 1/L$ by the prime number theorem in fixed
progressions. Two distinct endpoints have joint probability
$O(B^2/L^2)$ by the
[prime-pair sieve](seven.md#1-prime-endpoints-with-even-current-entries).
Taking one endpoint in each bin occupied **before** marking shows
by expectation that there are $O(L^2 B^6)$ occupied bins altogether.

Call a bin rich if it contains at least $D=\lceil L^3 B^6\rceil$
distinct labels before marking. Choose $D$ different label
representatives there. Their mark count $Z$ has mean $\gg D/L$
and second moment $\ll B^2(D/L)^2$. Since $d=o(D/L)$,
Cauchy–Schwarz gives $\Pr(Z\ge d)\gg B^{-2}$. The bound on
bins containing $d$ marked labels then shows that before marking
there are $O(B^2)$ rich bins.

### From label counts to actual words

The total number of different labels outside rich bins is
$O(L^5 B^{12})$. For $e$ and $e-1$ both outside rich bins,
$$
                  a_e\equiv A_e-2A_{e-1}\pmod{M_0}
$$
therefore has just $O(L^{10}B^{24})$ possible integer values
as $a_e<M_0$.

By the [elementary inverse totient estimate](middle-entropy.md#1-an-elementary-estimate-for-the-inverse-of-the-totient)
the number of these $e$ is $\ll X\exp(-c L/B)$ for some $c>0$.
Indeed take the next dyadic scale $Y\in[X,2X)$ in that estimate,
and $u=\eta L/B$ with a small fixed $\eta>0$. Its exceptional
set has size $O(Xe^{-u})$ and the multiplicity of each remaining
value is at most $\exp(O(\eta L))\le X^{1/2}$ for sufficiently
small $\eta$, since its function $B(u)$ is $O(u\ln\ln Y)$ here.

By the [tail identity](four-growth.md#1-a-separated-interval),
$$
      M_0\{2^{e-m-1}S\}\equiv A_e+s_e\pmod{M_0},
             \qquad 0<s_e\le(e+2)/2=O(w).
$$
Thus the length-$k$ word starting at digit $e-m$ belongs to
one of $O(1)$ possibilities per bin of $A_e$, by taking the
integer part after division by $w$. If $A_{e-1}$ lies in a
rich bin, $A_e=2A_{e-1}+a_e$ also belongs to one of $O(1)$
bins per rich bin. This proves the first assertion since all
needed $e,e-1$ lie in the endpoint interval.

### Periodic segments

Let $r=O(B^2)$ be the number of words outside the exceptional
starts. In any run of nonexceptional starts, each $r+1$
successive starts include a repeated word of length $k$.
The repetition makes the digits from the earlier copy through
the end of the later copy periodic of period at most $r$.
For consecutive windows of $r+1$ starts these periodic stretches
overlap in at least $k-r-1>2r$ digits. Their two-sided extensions
therefore coincide, since periods $p,q$ and agreement on $p+q$
digits imply agreement everywhere. A run loses at most $O(r)$
starts at its boundaries, also allowing short runs to be discarded.
The number of runs is at most one plus the number of exceptions.
This proves the segment bounds after shrinking $c$. To encode
the result use $O(L+r)$ bits per segment for endpoints, period
and seed, and one bit per uncovered digit, proving the count.


### Bounding the periods by an absolute constant relative to the hypothesis

In fact the periods can be bounded independently of $X$.
Write $E=X\exp(-c L/B)$ for a common upper bound on the
exception counts and segment count so far, including the
exceptional set in the inverse totient estimate, decreasing $c$
as needed. Retain segments of length at least
$U=\exp(c L/(3B))$, dropping at most $O(EU)$ digits.
Consider starts whose length-$k$ word lies inside one retained
segment. This removes at most a further $k E$ starts.
Group the segments by their two-sided periodic extensions
up to translation, taking the least period $p\le r$ in each
group. There are at most $2^{O(r)}$ groups, so groups with fewer
than $X\exp(-c L/(4B))$ starts in total can all be discarded
within the same type of exceptional bound.

Fix a remaining group. Each of its $p$ phases has a different
length-$k$ word. For a phase let $F$ be the set of corresponding
endpoints $e$ (start plus $m$), and $n=|F|$. The set $F$ is a
disjoint union of progressions of step $p$ and length at least
$U/(2p)$. Thus
$$
       n\ge X\exp(-c L/(4B))/(2p)\gg E,\qquad n=X^{1-o(1)}.
$$
Among $e\in F$, at least $n/3$ endpoints can be selected with
a common offset $j\in\{0,1\}$ such that every $A_{e-j}$
selected has multiplicity at most $n^{7/8}$ within that offset.
Indeed each offset has at most $n^{1/8}$ higher-multiplicity
labels. Where both labels have high multiplicity, the identity
for $a_e$ allows at most $n^{1/4}$ values. This costs
$O(E)+n^{1/4}X^{1/2}=o(n)$ positions by the inverse totient
estimate. Pigeonhole the offset among the rest.

For nonzero $v$ put
$G(v)=\prod_{\ell\mid v,\ \ell>2}(1-2/\ell)^{-1}$
over primes. We have
$$
               \sum_{e\ne f\in F} G(e-f)\ll G(p)n^2.          \tag{2}
$$
In fact for fixed $e$, take out all primes dividing $p$ from
the product at cost $G(p)$, and expand the rest over odd
squarefree divisors $d\le4X$ prime to $p$ with coefficients
$g(d)=\prod_{\ell\mid d}2/(\ell-2)$. In one progression of
length $N$ in $F$, the number of $f$ congruent to $e$ modulo
$d$ is at most $N/d+1$. The weighted sum is $O(N+L^2)=O(N)$,
by convergence of $\sum g(d)/d$ and the Euler product bound
$\sum_{d\le4X}g(d)\ll L^2$. This proves (2).

Mark the selected endpoints at offset $j$, meaning $e-j-K$
is prime $3\bmod4$. The mark count has mean $\gg n/L$ and
second moment $\ll G(p)(n/L)^2$ by (2) and the prime-pair
sieve with its actual factor $G(e-f)$.
With probability $\gg1/G(p)$ there are $\gg n/L$ marks and
therefore $\gg n^{1/8}/L$ distinct marked labels. All those
labels lie in $O(1)$ bins determined by the phase word. For
$j=0$ this is the tail identity. For $j=1$ use
$2A_{e-1}=A_e-a_e$, so there are at most two arcs of width
$O(w)$. At least one of these bins then has $\ge d$ distinct
marked labels, using $d=\lceil LB^6\rceil$ as before.

Conversely each such bin can serve only $O(1)$ phases across
all groups. It gives $O(1)$ possible words by the same identities,
and a length-$k$ word determines its periodic extension uniquely
among periods at most $r$ since $k>2r$. At each depth there
are only $O(1)$ bins with $d$ distinct marked labels.
Taking expectations and summing over the $p$ phases of each
group proves
$$
                     \sum_{\rm groups}\frac p{G(p)}\ll 1.
$$
As $G(p)\ll(\ln\ln(10p))^2$, this bounds all retained periods
and the number of groups by a constant independent of $X$.

Consequently some fixed $D\ge1$ works on every sufficiently
large scale, by taking the least common multiple of the bounded
periods. If $b_n$ are the binary digits of $S$, then for some
$c'>0$
$$
 \#\{1\le n\le Y:b_{n+D}\ne b_n\}
       \ll Y\exp(-c'\ln Y/\ln\ln Y).                        \tag{3}
$$
Indeed the only exceptions in the digit interval are the discarded
positions and the last $D$ digits of each retained segment.
Cover $[\sqrt Y,Y]$ by $O(\ln Y)$ overlapping intervals
$[2.3X,2.7X]$ with $X$ in a geometric sequence of ratio $1.1$
rounded to integers. This gives (3) after decreasing $c'$.
Equivalently $(2^D-1)S$ has, up to an integer, the signed
binary expansion $\sum_{n\ge1}(b_{n+D}-b_n)2^{-n}$ with
the sparse support bound (3).

## 3. The whole prime set

If at every sufficiently large $K$ the whole set has $C/R^2\ge\delta$
for some $\delta>0$, then for each sufficiently large $X$ at least
one length-$\lfloor\log_2 X\rfloor$ binary word of $S$ occurs
$\gg_\delta \sqrt X/(\ln X)^{3/2}$ times with starts in
$[1.9X,3.2X]$. Indeed among endpoints $e,e-1$ from the primes
$e\in[2.4X,2.7X]$, the projected labels above include
$\gg\sqrt{X/\ln X}$ different values, since the pairs determine
$(e-1)/2$. One representative per value and averaging the mark
event gives a depth with $R\gg\sqrt X/(\ln X)^{3/2}$. Some
arc of length $4K$ then contains at least $\delta R$ different
prime labels. Project to $M_0$ and apply the tail identity to the
corresponding distinct endpoints. The arc meets just $O(1)$ bins,
giving the assertion, with the wider interval covering every prime
position at this depth.

The whole-set condition cannot be deduced from irrationality of
an arbitrary binary input and the known low residues alone. For
example, in the [comparison keeping the actual low bits](experiments/support/anchor-phase.md)
take $k_0=\lfloor1.9\ln\ln K\rfloor$ low bits and
$x=\sum_{j\ge1}2^{-2^j}$, irrational by its unbounded gaps.
The model labels satisfy
$$
 W_x(p)\equiv M_K\{2^{e-m_K-1}x\}-s_e+O(2^{k_0})\pmod{M_K},
       \qquad e=K+p,\quad m_K=\log_2 M_K,
$$
by the rounding formula there. For all but $O(\ln K)$ endpoints
in the entire window the first $\lceil\log_2 K\rceil+4$ digits
of the displayed fractional part are zero. In fact only a bounded
number of powers of two occur in the enlarged window. At all
other endpoints $M_K\{2^{e-m_K-1}x\}\le K/16$ and
$0<s_e\le1.5K+2$. Hence all but $O(\ln K)$ positions have
labels in a common arc of length $2K$. There are
$R\gg(\ln K)^{1.1}$ distinct prime labels by the
[low-bit bound](four-count.md#1-many-different-odd-anchors-already-in-the-low-bits),
so $C/R^2\to1$ for the full set, and even for every subset with
$R/\ln K\to\infty$. This example concerns the comparison
input, whose labels need not satisfy the exact neighboring column
identities. If the actual digits had this sparsity, the same arc
conclusion would follow from their exact tail identity.
