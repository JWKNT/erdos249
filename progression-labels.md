# Testing strict returns on arithmetic progressions

Write $a_n=\varphi(n)/2$, $P_2=0$, $P_n=2P_{n-1}+a_n$,
$W(n)=2a_n+a_{n+1}$ and $I=[2.4X,2.7X]$. We seek
$$
 W(n)=W(v),\qquad v_2(a_n-a_v)<v_2(P_{n-1}-P_{v-1}) .            \tag{1}
$$
Use $v_2(0)=+\infty$. The signs are $+1,-1$.
The [prime translate argument](pair-split.md#4-obtaining-the-odd-pairing)
gives odd current pairing at $\gg X/\ln X$ depths in $[X,1.03X]$
for every distinct pair. There is an exact recovery of both
prefix and tail differences by a factor of four after two steps.
The strict drop in (1) concerns the intervening step.

We use [Pascadi's Proposition 6.3](https://arxiv.org/pdf/2505.00653#page=37)
and assume the [smooth shifted-prime input](equal-fibers.md)
stated in Section 3. No prime-tuple conjecture is used. Compared
with [prediction from low bits](return-criterion.md#4-a-quantitative-prediction-under-no-drops),
here the two small cofactors determine a progression with a positive
power of $X$ points. Without drops we can predict in the opposite
direction, from the cofactors to the low prefix bits, with a list
of size $X^{o(1)}$.

The [two-position proof via Chen’s sieve](two-unit-return.md)
achieves strict drops in a different sample. The progressions
below give a separate question about the prefix residues.

## 1. A test using only the entering prefixes

Take $k=\lfloor (3/8)\log_2 X\rfloor$. For coprime positive $u,w$
put
$$
 \mathcal A(u,w)=\{n\in I:u\mid n,\ w\mid n+1\},\qquad
 H_k(u,w)=\max_b\#\{n\in\mathcal A(u,w):P_{n-1}=b\bmod 2^k\}.
$$
At every large scale at least one of the following holds.

* There are $X^{1-o(1)}$ **disjoint** pairs satisfying (1).
  The middle level is at most $(3/8+o(1))\log_2 X$.
* For $X^{3/4-o(1)}$ different ordered coprime pairs
  $u,w=X^{3/8+o(1)}$ we have
  $$
                         H_k(u,w)\ge X^{1/4-o(1)} .             \tag{2}
  $$
  These progressions have only $X^{1/4+o(1)}$ points each.
  Within each repetition in (2) we can even require one
  common value of $(a_n,a_{n+1})$ depending on the progression.
  The sets of points so obtained can be taken disjoint across
  the chosen progressions.

Thus a power saving over the trivial bound for the total of the
$H_k$ on a sufficiently narrow exponent range would suffice.
Suppose for some fixed $\eta,\epsilon>0$ and unbounded scales,
$$
 \sum_{\substack{X^{3/8-\epsilon}\le u,w\le X^{3/8+\epsilon}\\(u,w)=1}}
                   H_k(u,w)\ \le X^{1-\eta}.                  \tag{3}
$$
Then on those scales the first alternative holds. The same test
works with any smaller positive precision exponent in place of
$3/8$, since shortening the word can only increase $H_k$.
The test (3) need not verify any equalities of weighted sums.

A second version uses only differences on close translates. For
any fixed $\epsilon>0$ restrict $u,w$ as in (3) and count
$$
 \begin{gathered}
  n,\ n+juw\in\mathcal A(u,w),\quad 1\le j\le X^\epsilon,\\
          P_{n-1}\equiv P_{n+juw-1}\pmod{2^k}.                  \tag{4}
 \end{gathered}
$$
The second alternative forces $X^{1-o(1)}$ distinct starting
points $n$ in (4), even at **one common** $j=X^{o(1)}$.
Indeed in each progression order the selected points. At most
$X^{1/4-\epsilon/2+o(1)}$ consecutive gaps exceed $X^{\epsilon/2}$
in units of $uw$. Take the cutoff to be $X^{o(1)}$ by choosing
the exponent tending to zero sufficiently slowly and pigeonhole
$j$. A power saving in (4) would also yield the first alternative.
No such saving is proved here.

## 2. Why a repeated label is necessary

Sections 3 and 4 give a set $\mathcal E\subset I$ of size
$X^{1-o(1)}$ with a common odd divisor $G=X^{5/8+o(1)}$ of
$a_n,a_{n+1}$. Each center is assigned one factorization
$$
                   n=c u,\qquad n+1=d w,                       \tag{5}
$$
with $u,w=X^{3/8+o(1)}$. For each given pair $(a_n,a_{n+1})$
only $X^{o(1)}$ cofactor pairs $(u,w)$ are possible.

Take a maximal matching of strict pairs (1) within $\mathcal E$.
If it covers at least half the centers the first outcome follows.
Indeed for $D=a_n-a_v\ne0$, $G\mid D$, so
$$
            1+v_2(D)\le1+\log_2(2X/G).
$$
This is exactly the middle level for a strict pair. The two
outer levels need not be visible without additional information.

Otherwise remove the matched centers and write
$l=\lceil\log_2(8X/G)\rceil$. In the remaining set the key
$$
                       (W(n),P_{n-1}\bmod 2^l)
$$
determines the two entries exactly. A different first entry
at the same key would give (1) by the bound on $D$, and the
second follows from the weighted sum. There are
$O(X/G)$ possibilities for $W$ by divisibility, so at most
$X^{3/4+o(1)}$ keys. Refine each by $(u,w)$ and by
$P_{n-1}\bmod2^k$ at a further cost $X^{o(1)}$, since
$|l-k|=o(\ln X)$.

Each refined class has size at most $X^{1/4+o(1)}$ by (5)
and CRT. Discard classes below $X^{1/4-o(1)}$ while retaining
at least half the remaining centers by choosing the loss in
the exponent larger than the combined losses in the set and
key bounds. This leaves at least $X^{3/4-o(1)}$ classes.
For a fixed progression at most $X^{o(1)}$ retained classes
can occur, again by its length. Select one per progression.

There is also an explicit list interpretation. Count the
different residues $P_{n-1}\bmod2^k$ at each cofactor pair
among unmatched centers. The sum of these counts is
$\le X^{3/4+o(1)}$ by the key bound. For fixed $\alpha>0$
the pairs with more than $X^\alpha$ residues thus contain at
most $X^{1-\alpha+o(1)}$ centers. Under no strict drops, this
applies to the whole sample.

## 3. Two multipliers with one totient

Use a small fixed $\xi\in(0,.01)$ tending to zero later. The
exponents for the three convolution factors and modulus are
those of [the two-neighbor count](double-fiber-count.md#1-parameters-for-the-triple-convolution),
$$
 \mu=3/8+\xi,\quad \nu=1/4-\xi,\quad \lambda=3/8,\quad
 r=5/8-3\xi/2,\qquad t=\xi/2.
$$
Thus $r=(\nu-t)+\lambda$. Choose the small parameter
$\epsilon_0<\xi/100$ in Pascadi's proposition and a resulting
saving $\delta_0>0$. Its inequalities have strict margins, so
one can also enlarge the modulus exponent by up to $\kappa$
for sufficiently small fixed $\kappa<\min(\delta_0/10,\xi/10)$.
The numerator and denominator of the target residue here are
$-1,1$ throughout.

We assume that for every fixed $\beta>0$ at least $y^{1-o(1)}$
primes in $(2y,5y]$ have all prime factors of their predecessors
at most $y^\beta$. This is the statement used from
[the smooth prime preprint](equal-fibers.md), whose proof we have
not independently verified. Put $y=(\ln X)^A$ for sufficiently
large fixed $A$, take $\beta=1/(2A)$ and omit primes with
$2^{v_2(p-1)}>y^{o(1)}$, choosing the exponent tending to zero
sufficiently slowly. Indeed the number removed at cutoff $y^\alpha$
is $O(y^{1-\alpha}+1)$ even counting all integers. Split the
remaining pool into two disjoint parts of comparable size.

For the first part take the exponent $z=\nu-t$, and for the
second take $z=\lambda$. In each part use
[the product and deletion argument](power-returns.md#2-coprime-products-in-a-single-totient-class)
with two coprime products. Take squarefree products of
$\lfloor z\ln X/\ln(5y)\rfloor$ different pool primes.
There are at least $X^{z(1-1/A)-o(1)}$ products by the binomial
coefficient, with only $X^{o(1)}$ possible totients by counting
exponents on primes below $\sqrt{\ln X}$. Retain one totient.
If a prime divides at least a fraction $1/(4s)$ of the current
family, where $s$ is the initial number of factors, restrict
to its multiples and divide it out. Each operation keeps a
single totient. Only $o(s)$ steps are possible by the binomial
ratio bound in the linked argument. Thus we still have
$X^{z(1-1/A)-o(1)}$ or more products of size $X^{z+o(1)}$,
and at least half the ordered pairs are coprime.

Color the primes independently red or blue with equal probability.
The expected number of pairs with first product red and second
blue is at least $2^{-2s-1}$ times the squared family size.
Fix a coloring attaining this lower bound. The red and blue
subfamilies are each still of size at least $X^{z(1-1/A)-o(1)}$.
In each choose a subinterval of endpoint ratio $1.01$ by geometric
partition at a further $X^{o(1)}$ cost.

Let $c$ be the product of one red member of each part and
$d$ the product of one blue member of each. These products
have unique representations by the disjoint pools, $(c,d)=1$
for **all** choices and
$$
      \varphi(c)=\varphi(d)=F,\qquad G=F/2^{v_2(F)}=X^{r+o(1)}.
$$
The last estimate follows from the two-part cutoff and
$\prod_{p\mid c}(1-1/p)=1-o(1)$.

## 4. Counting the progressions with many points

Write $c=b l$ with the two red factors in intervals of ratio
$1.01$ starting at $B,D$ respectively. Let $\mathcal C,\mathcal D$
denote the possible $c,d$. Take
$$
 H=X^t,\quad M=2.5X/(HBD),\qquad
       M<m\le1.01M,\quad H<h\le1.01H,\qquad u=mh.
$$
Thus $M=X^{\mu+o(1)}$, $HB=X^{\nu+o(1)}$, $D=X^{\lambda+o(1)}$,
and $n=m(hb)l\in I$. Count tuples $(c,d,m,h)$ with
$m(hb)l\equiv-1\bmod d$. Their number is
$$
   (1+o(1))Z,\qquad
   Z=.01^2 MH|\mathcal C|\sum_{d\in\mathcal D}\frac1d
                \ \ge X^{1-2r/A-o(1)}.                         \tag{6}
$$
Apply Pascadi's estimate in
[the form used here](double-fiber-count.md#1-parameters-for-the-triple-convolution)
to $m,hb,l$ and the moduli $d$. The coefficient of $hb$ is
bounded by the divisor function, so the total error after
scaling is $O(X^{1-\delta_0+o(1)})$. At conductor one, the free
variables $m,h$ are each counted on units modulo $d$ by
multiplying the interval length by $\varphi(d)/d$ and adding
$O(\tau(d))$ via inclusion-exclusion. Since $c$ is a unit and
$\varphi(d)/d=1-o(1)$ uniformly, division by $\varphi(d)$
gives the stated main term. The nonprincipal characters of
conductor $f\le (M H B D)^{\epsilon_0}$ cost
$O(f\tau(d))$ in the $m$ sum by complete periods, with at
most $X^{\epsilon_0+o(1)}$ characters per modulus. This costs
at most $ZX^{2\epsilon_0-\mu+o(1)}$ in total.
Take $A$ so large that $2r/A<\delta_0/4$.

We may retain a positive fraction of the tuples with
$\omega(u)+\omega(w)=O_\kappa(\ln\ln X)$ where $w=(n+1)/d$.
Indeed for a prime $p\le X^\kappa$, the test $p\mid w$ just
changes the modulus to $dp$. This puts the moduli in an
allowed range by Section 3. Multipliers $c$ sharing a prime
with $dp$ contribute zero to the main terms. The principal
terms cost $O(Z/p)$ by counting units and using
$dp/\varphi(dp)\ll1$. To test $p\mid u$, restrict $m$ or $h$
to multiples of $p$. The principal terms cost $O(Z/p)$ again,
and the small conductor bound on $m$ is unchanged since either
$p$ is a unit in the modulus or the term vanishes. All errors
summed over these prime tests are $o(Z)$ by the choices of
$\kappa,\epsilon_0,A$. Sum $1/p$ by Mertens' bound, count
larger prime factors trivially and apply Markov's inequality.

For fixed $\varphi(n)$ there are now $X^{o(1)}$ possible $u$.
In fact
$$
       \varphi(n)/F=u\prod_{p\mid u,\ p\nmid c}(1-1/p).
$$
This is a product of a remaining integer and at most
$O_\kappa(\ln\ln X)$ factors $p-1$. The
[ordered factorization bound](double-fiber-count.md#3-counting-and-keeping-the-middle-argument-simple)
allows only $X^{o(1)}$ lists. Each list recovers $u$ by
replacing the designated $p-1$ by $p$. The same holds for $w$.
In particular $G$ divides both half-totients, even when a prime
is shared between a multiplier and its cofactor.

Each $n$ occurs only $X^{o(1)}$ times by the divisor bound.
Choose one tuple per $n$ and let $\xi$ decrease to zero,
taking $A$ sufficiently large at each step. This gives the
sample in Section 2 by diagonalization. Even without any
assumption on drops the sample has $X^{3/4-o(1)}$ distinct
ordered pairs of consecutive totients, since a given pair
can occur at most $X^{1/4+o(1)}$ times by (5).

## 5. A finite check of the two statistics

The [scan](experiments/adjacent/returns/progressions.cpp) takes
$L=\lfloor X^{3/8}\rfloor$ and **only** $L\le u,w<2L$. For
each precision the [table](experiments/adjacent/returns/progressions.tsv)
counts nonempty progressions and their points with multiplicity.
At $X=2^{24}$ the box contains 159,260 nonempty progressions
and 1,470,453 points. There are 1,311,193 comparisons with
$j=1$. For context the last column below compares two uniformly
chosen distinct starting points in $I$ without divisibility conditions.

| Bits | Sum of peaks | Progressions with any repeat | Matches at $j=1$ | Global match rate |
|---:|---:|---:|---:|---:|
| 9 | 191,249 | 31,235 | 6,896 (0.526%) | 0.660% |
| 13 | 161,499 | 2,238 | 475 (0.0362%) | 0.0413% |
| 17 | 159,401 | 141 | 20 (0.00153%) | 0.00258% |

At these sizes most progressions are short. The sum of peaks
is always at least the number of nonempty progressions. A match
at any positive step contributes to the repeat count, while
the one-step statistic can miss every repetition at larger steps.
Neither the exponent range in (3) nor the range of $j$ in (4)
is covered by these observations.

Run from the repository root. The [independent check](experiments/adjacent/returns/check_progressions.py)
uses the divisor-sum identity for $\varphi$ and groups divisors
of consecutive integers for the first three scales.

```sh
cd experiments/adjacent/returns
c++ -std=c++17 -O3 progressions.cpp -o /tmp/erdos249-progressions
/tmp/erdos249-progressions | diff -u progressions.tsv -
python3 -B check_progressions.py
```
