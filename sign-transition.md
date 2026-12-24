# The signs below the one-residue threshold

Use $a_n=\varphi(n)/2$, $s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and the
[one-residue test](one-residue.md). For a positive integer $q$, define
$$
 M_d=2^d+1,\qquad
 r_{n,d}\equiv q\sum_{j=1}^d2^{d-j}a_{n+j}\pmod{M_d},
 \qquad -M_d/2<r_{n,d}<M_d/2 .
$$
There is a distinction between obtaining positive signs and obtaining
them at the required lengths. **At a bounded distance below the
threshold almost every start already admits positive signs**, in
the sense of a bound depending on the exceptional fraction. We prove
a distribution result, including for lengths selected to have the
same large odd divisor. It holds without an assumption on $S$.

## 1. Statements

Let $X$ be a large integer, $L=\ln X$, $B=\ln L$,
$1\le q\le L^{10}$, $s=\lfloor\log_2(qX)\rfloor$ and
$w=\lfloor c\sqrt L\rfloor$ for a sufficiently small absolute $c>0$.
Select **any** set $\mathcal D$ of $J\ge1$ distinct integers in
$[s-w,s]$, fixed while sampling $X\le n<2X$. Let $\Delta_n$ be the
interval discrepancy on the circle of the $J$ points
$r_{n,d}/M_d\bmod1$ for $d\in\mathcal D$. Thus it is the supremum
over arcs of the absolute difference between their empirical mass
and their length. Then
$$
                 \mathbb E_n\Delta_n\ll\frac{\ln(2J)}{\sqrt J}.
                                                                  \tag{1}
$$
In particular any $J\to\infty$, however slowly, gives proportions
$1/2+o(1)$ and $3/8+o(1)$ in $[0,1/2)$ and $(1/8,1/2)$ at
almost every start. For any fixed exceptional fraction, taking a
sufficiently large **constant** $J$ and the last $J$ lengths up to
$s$ gives a hit in $(1/8,1/2)$ except on at most that fraction.

For $A>0$ we also have
$$
       \Delta_n\ll_A\frac{B\ln(2J)}{\sqrt J}
           \qquad\text{except at }O_A(X/L^A)\text{ starts}.       \tag{2}
$$
This bound holds within each given progression modulo $m\le X^{1/3}$
with $O_A(X/(mL^A))$ exceptions. In particular the unconditional
dyadic estimate covers all but a vanishing fraction of the prime
starts whenever $B\ln(2J)=o(\sqrt J)$.

**Common odd residue.** For example take
$$
 H=\lfloor L^{2/5}\rfloor,\qquad t=\lceil B^{1/3}\rceil,
 \qquad m=3^t,\qquad v_3(q)\le B^{1/5}.
$$
At almost all $n$ every length satisfying
$$
                |d-s|\le H,\qquad d\equiv 3^{t-1}\pmod{2\cdot3^{t-1}}
                                                                  \tag{3}
$$
has $m\mid M_d$ and the **same nonzero value of $r_{n,d}\bmod m$**
for this $n$. Yet on the part $d\le s$ of (3) the normalized residues
have discrepancy $o(1)$ for almost all $n$. On the part $d\ge s+4$,
if $S$ is rational and $q$ includes its odd denominator part, all
signs must be negative. Thus there is a genuine limitation to using
just this common odd class and the success at shorter lengths. The
sign distribution at the longer lengths is not decided here.

## 2. Removing the unknown phase

The key for varying lengths is the exact identity
$$
    \frac{r_{n,d}}{M_d}\equiv q s_n-
           \frac{q(s_n+s_{n+d})}{M_d}\pmod1 .                    \tag{4}
$$
The first term is a common translation. It can even be chosen
adversarially after observing the second terms without changing
the discrepancy. By contrast, a single sign above the threshold
can depend on precisely this term.

Here are details of a simultaneous finite comparison for the
second terms. Put $T=2^w$, $N=12w$, $Y=T^{44}$. In a model take
$U$ uniform on $[1,2)$ and independent of prime residues $U_p$
for $p\le Y$. In the full interval these residues are independent
uniforms. In a given progression fix the residues for $p\mid m$
as prescribed and use independent uniforms at the other primes.
Write
$$
 f_v=\prod_{p\le Y,\ U_p=-v\bmod p}(1-1/p),\qquad
 F_b=\sum_{j=1}^N2^{-j}f_{b+j},\qquad
 \gamma_d=\frac{qX}{2M_d}(F_0+F_d).
$$
There is a coupling such that, except with probability $O(T^{-8})$,
$$
       \max_{d\in\mathcal D}
       \left|\frac{q(s_n+s_{n+d})}{M_d}-U\gamma_d\right|
               \ll T^{-10}.                                    \tag{5}
$$

In fact only the shifts $[1,N]$ and $[s-w+1,s+N]$ are needed.
Together they contain $25w$ shifts. Apply the
[finite record comparison (10)](carry-density.md#4-transferring-the-truncated-model-to-consecutive-integers)
with parameter $T$ and $A=40$, so its shift budget is $44w$.
For clarity, the comparison holds for these two intervals of
shifts even if a prime has coincident classes. Record complete
residues through $2\cdot44w$. At larger primes use one hit class
among the **distinct** forbidden classes, or a blank. The hit
probability is at most $44w/p$ and the number of possible hit
labels at most $44w$. These are the upper bounds used in the
blockwise Bonferroni argument, with the no-hit probability at
least $1-44w/p$. Each prescribed hit still costs one prime
congruence in the Chinese remainder count. Fixed primes dividing
the progression modulus are omitted from all lists. No bound on
their sizes is needed for this comparison of records.

Divide $[1,2)$ into $T^{12}$ equal intervals and apply the
comparison on each slice of $n/X$. There are
$X/(m T^{12})+O(1)$ sample points per slice, using $m=1$
for the full interval. The total variation error on each slice
is $O(T^{-41})+O(m T^{12}\exp(C(\ln T)^2)/X)=O(T^{-8})$
by choice of $c$. The law of the slice index differs from
uniform by $O(mT^{12}/X)$. We can therefore match the slice
and records except with the asserted probability and use a
uniform real $U$ inside the model slice. In each true totient
the Euler factors above $Y$ cost $O(L/Y)$ uniformly, including
on the progression. Truncating at $N$ costs $O(T^{-12})$ in
$s_{n+b}/X$ for $b=0$ or $b\in\mathcal D$, and replacing
$(n+b+j)/X$ by $U$ costs $O(T^{-12}+L/X)$. Since $qX/M_d\ll T$,
this proves (5).

## 3. A second moment for arbitrary sets of lengths

Put $e(x)=\exp(2\pi i x)$. In the full interval the model satisfies
$$
       \mathbb E(1/F_0)\le2\mathbb E(1/f_1)
       =2\prod_{p\le Y}\left(1+\frac1{p(p-1)}\right)\ll 1 .
$$
For $d<d'$ write $g=d'-d$. Since $F_d,F_{d'}\le1$,
$$
 \frac{\gamma_d}{\gamma_{d'}}\ge 2^{g-2} F_0,\qquad
 \gamma_d\gg 2^g F_0 .
$$
Except with probability $O(2^{-g})$ we have $F_0\ge8\cdot 2^{-g}$
and hence $\gamma_d\ge2\gamma_{d'}$. On this event integration
in $U$ gives
$$
 \left|\int_1^2 e(h u(\gamma_d-\gamma_{d'}))\,du\right|
                  \ll 2^{-g}/F_0
$$
for every nonzero integer $h$. Averaging, every cross term costs
$O(2^{-g})$. The gaps from any one length are distinct on either
side. Consequently
$$
 \mathbb E\left|\frac1J\sum_{d\in\mathcal D}e(h U\gamma_d)\right|^2
                  \ll J^{-1}.
$$
Use the following elementary discrepancy inequality for points
$x_1,\ldots,x_J$ on the circle.
$$
 \Delta\ll J^{-1/2}+\sum_{h=1}^J\frac1h
          \left|\frac1J\sum_{j=1}^J e(hx_j)\right|.
$$
Indeed add independent noise with the Fejér density
$J^{-1}|\sum_{a=0}^{J-1}e(ax)|^2$. Its mass at distance
greater than $J^{-1/2}$ from zero is $O(J^{-1/2})$ by the
geometric sum estimate. The Fourier series of the smoothed
measure stops before $J$, with the original Fourier coefficients
multiplied by numbers in $[0,1]$. Integrating on any arc bounds
its discrepancy by the frequency sum shown. Enlarging or
shrinking that arc by $J^{-1/2}$ at either end bounds the
original discrepancy as claimed. By Cauchy–Schwarz this proves
(1) in the model. Moving all points by at most $\eta$ changes discrepancy
by at most $2\eta$ by enlarging or shrinking the test arcs.
Thus (4) and (5) give (1) for the actual residues.

## 4. A small exceptional set

We give the argument also for a prescribed progression. For every
model record, $F_0\gg 1/\ln Y\gg L^{-1/2}$ by the elementary
[prime product bound](carry-density.md#2-an-exponential-sum-over-primes).
Take $K=\lceil 2\log_2 L\rceil+10$. Drop the last $K$ possible
lengths $d>s-K$ and order the remainder from largest to smallest.
Separate the ordered list into $K$ sublists by its index modulo
$K$. Within a sublist, the frequencies $\gamma_d$ are at least
one and increase by a factor at least four for large $X$, by
the estimates of Section 3. The sizes differ by at most one.

We recall the elementary bound used here. For
$1\le\xi_1<\cdots<\xi_a$ with $\xi_{j+1}\ge4\xi_j$ and
$0<\delta\le1$,
$$
 \Pr_U\left(\left|\sum_{j=1}^a e(\xi_j U)\right|>\delta a\right)
                 \ll \exp(-c_0\delta^2 a)                       \tag{6}
$$
for some absolute $c_0>0$. For $0\le\lambda\le1/2$ and
$x\in[-1,1]$, $e^{\lambda x}\le(1+\lambda x)e^{2\lambda^2}$.
Take $x_j$ to be the real parts, the imaginary parts, or their
negatives. In expanding $\prod_j(1+\lambda x_j)$, terms with
last nonconstant index $j$ have total absolute coefficient at
most $\lambda(1+\lambda)^{j-1}$. Their frequencies have modulus
at least $2\xi_j/3$ by the ratio bound, so integration on
$[1,2]$ gives a bounded sum independent of $a$. The exponential
moment is therefore $O(\exp(2a\lambda^2))$. Applying Markov's
inequality to the four choices with $\lambda=\delta/8$ gives (6).

We may assume $J\gg_A B^2$ with a sufficiently large implied
constant since otherwise (2) is trivial. Then each sublist has
size $\gg J/K$. Conditional on the records, use (6) for the
frequencies $h\gamma_d$ at all $1\le h\le J$ and all sublists
with $\delta=C_A B/\sqrt J$. If $\delta\ge1$ the bound (2) is
again trivial. Otherwise the failure probability after a union
bound is $O_A(L^{-A})$ since $K\ll B$ and $J\ll\sqrt L$.
The discarded lengths cost $O(K/J)$ in each normalized sum.
The same discrepancy inequality and (5) now prove (2).

## 5. The common odd class

For (3), $2^{3^{t-1}}\equiv-1\pmod{3^t}$ by induction by cubing.
Let $d_0$ be the least permitted length. Since $d_0\asymp L$,
the [odd valuation transition](odd-valuations.md#4-a-transition-for-the-actual-weighted-columns)
with $p=3$ gives $v_3(\sum_{j=1}^{d_0}2^{d_0-j}a_{n+j})\le B^{1/5}$
except at $o(X)$ starts. At almost every start we also have
$$
         3^t\mid a_{n+j}\qquad (d_0<j\le s+H).
$$
Indeed the [one-position estimate (4) and (9)](odd-valuations.md#1-simultaneous-bounds-at-all-levels)
bounds the proportion of exceptions per shift by
$O(\exp(-B/2+t\ln B))=L^{-1/2+o(1)}$.
Sum over $O(L^{2/5})$ shifts. Thus extension from $d_0$ to
any permitted length multiplies the block by $2^{d-d_0}$
modulo $m$, equal to one there. Since $m\mid M_d$, centering
does not change the residue. The initial valuation after
multiplication by $q$ is at most $2B^{1/5}<t$.

There are $L^{2/5-o(1)}$ permitted lengths up to $s$ and the
discrepancy claim follows from (1). Finally for $d\ge s+4$
we have $0<q(s_n+s_{n+d})/M_d<1/2$ for large $X$ by
$s_j\le(j+2)/2$. If $q s_n$ is integral, (4) then forces a
negative centered residue. In the rational case this holds at
all large starts when $q$ contains the odd denominator part.
We have no proof that the common class prevents this sign
restriction above the threshold.
