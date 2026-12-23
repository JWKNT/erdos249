# Optimizing the divisibility cutoff in the six-position test

Use $S=\sum_{n\ge1}\varphi(n)/2^n$ and
$A_e(m)=\sum_{j=0}^{m-1}2^j\varphi(e-j)/2\bmod 2^m$ at endpoints
with $e-m\ge2$. Put $L=\ln\ln X$, let $\Phi$ be the standard normal
distribution function, and define
$$
 \begin{aligned}
  \kappa(a)&=-\sqrt6\int_{-a/\sqrt6}^{\infty}\ln\Phi(t)\,dt,\\
  a_*&=-\sqrt6\,\Phi^{-1}(2^{-1/3})=-2.006937\ldots,\\
  \beta&=\frac{3\kappa(a_*)-a_*\ln2}{4}=0.574673\ldots .
 \end{aligned}
$$
For large integers $X$ use
$$
 \begin{aligned}
   r&=\lceil\log_2(XL)\rceil,\qquad M=2^r,\\
   H&=\left\lceil L^{30}X^{1/4}
      (\ln X)^{-(2\ln2-1)/4}\exp(\beta\sqrt L)\right\rceil,\\
   D&=r+H,\qquad b=2X+3+D,\qquad
   I=[b,b+H-1],\quad J=[2.4X,2.7X].
 \end{aligned}
$$

**Theorem.** Irrationality is equivalent to existence at unbounded
$X$ of a balanced signed sum on at most six distinct endpoints
of $I\cup J$ equal to $2^{m-1}\bmod 2^m$ for some $r<m\le D$.
One may require that the positions $e-K$ at a common depth
$.97X\le K\le X$ have odd current pairing
$\sum_e y_e\varphi(e-K)/2$. At most four endpoints are from
$I$ and at most two are from $J$.

This sharpens the upper precision of the
[paired records](paired-records.md), replacing the loss
$\exp(O(\sqrt{L\ln L}))$ by $\exp(\beta\sqrt L+O(\ln L))$.
Only the second row of the records needs a divisibility condition.
We evaluate a sufficient pattern for each of its three entries.
The optimization is within this family of bounds. The proof
does not establish existence of the midpoint unconditionally.

## 1. A block of growing length at a prime

Put $a=a_*$ and $k=\lfloor2L+a\sqrt L\rfloor$.
In each of the following two samples the event
$$
             v_2(\varphi(e-j))\ge k+1-j\quad(0\le j<k)       \tag{1}
$$
has probability at least
$$
                   \delta=L^{-20}\exp(-\kappa(a)\sqrt L).
$$

* Sample $e$ uniformly in any interval of at least $X^{1/5}$
  consecutive integers in $[X,4X]$.
* Take $e=p-1$ for a uniform prime $p$ with $p,p-1\in J$.

Use auxiliary primes $Z<q\le W$ and weights
$$
 Z=\exp(L^4),\qquad W=X^{1/L^5},\qquad
 w_q=\min\big(v_2(q-1),\lfloor\log_2 L\rfloor\big).
$$
Record $j$ if $q\mid e-j$ and a blank if there is no such $j$.
For the integer sample compare with independent records, each $j$
having probability $1/q$. For the prime sample use probability
$1/(q-1)$ per $j$ since the classes $p\equiv1+j\bmod q$ are
distinct units. Denote these two probabilities by $1/g_q$.

The total variation error of this comparison is $O(e^{-L^2})$
in both cases. We give details for the growing number of shifts,
where a fixed logarithmic error before summation would be inadequate.
Truncate exact-set inclusion-exclusion at $B=\lceil100 L^2\rceil$
hits as in the [integer argument](rare-pairs.md#11-comparing-all-the-small-prime-records).
In the independent model the sum of probabilities of prescribing
$B$ hits is at most $(3e_{\rm nat}L^2/B)^B$ by the factorial
moment bound, with $e_{\rm nat}=\exp(1)$. Each prescription of
at most $B$ hits occurs at most $2^B$ times when summing over
specified exact sets. The total error is therefore bounded by
a constant times $2^B$ times the sum of this factorial bound
and the absolute errors of all prescriptions through order $B$.
For integers the error sum is at most
$(B+1)(kW)^B X^{-1/5}=X^{-1/5+o(1)}$.

For primes let $P$ be the number of sampled primes. For odd
squarefree $d\le W^B\le X^{1/8}$ with all prime factors $>Z$, let
$$
 E(d)=\max_{(c,d)=1}
   \left|\#\{p\text{ sampled}:p\equiv c\bmod d\}
                    -P/\varphi(d)\right|.
$$
We have
$$
                        \sum_d E(d)\ll P e^{-L^4/2}.          \tag{2}
$$
Indeed use the [primitive-character mean value, Baier–Zhao,
Lemma 5](https://www.impan.pl/shop/en/publication/transaction/download/product/82297#page=5)
with $x=3X$, $Q_0=Z$ and $Q=X^{1/8}$. It gives
$$
  \sum_{Z<s\le X^{1/8}}\frac1{\varphi(s)}
    \sum_{\chi\bmod s}^{*}\max_{y\le3X}|\psi(y,\chi)|
       \ll (X/Z+X^{5/6}\ln X+X^{5/8})(\ln X)^4 ,
$$
where the star restricts to primitive characters and
$\psi(y,\chi)=\sum_{n\le y}\Lambda(n)\chi(n)$ with $\Lambda$
the von Mangoldt function. Only nonprincipal primitive characters
occur here. By orthogonality the principal character in the sample
gives exactly $P/\varphi(d)$. Every other character has conductor
$s\mid d$, $s>Z$, and agrees with its primitive character on the
sample primes. Removing prime powers and partial summation bound
each primitive prime sum by a constant times the displayed maximum
plus $O(\sqrt X\ln^2 X)$. The latter costs $O(X^{5/8}\ln^2 X)$
over the moduli after the $1/\varphi(d)$ weights. A conductor $s$
gets total weight
$$
          \sum_{d:s\mid d}1/\varphi(d)
                       \ll (\ln X)^2/\varphi(s)
$$
by summing over multiples. This proves (2) since $P\asymp X/\ln X$.
At most $k^B$ prescriptions give a given modulus, so the summed
normalized error, even multiplied by $2^B$, is $o(e^{-L^2})$.
This proves the comparison.

## 2. Cost of the decreasing valuation thresholds

By the totient formula the weighted hits at $j$ lower bound
$v_2(\varphi(e-j))$. Replace each independent record by $k$
independent Poisson variables of mean $1/g_q$, one per shift.
The total variation cost is $O(\sum_{q>Z} k^2/q^2)=O(k^2/Z)$
by conditioning on the total being zero or one. The resulting
weighted sums are independent copies of
$$
         T=\sum_{Z<q\le W}w_q N_q,\qquad
                        N_q\sim\operatorname{Poisson}(1/g_q).
$$
The [progression and normal estimates](rare-pairs.md#12-the-product-of-the-tail-probabilities)
give
$$
 \mu=\mathbb E T=2L-18\ln L+O(1),\qquad
 \sigma^2=\operatorname{Var}T=6L+O(\ln L),\qquad
                \sum_q w_q^3/g_q=O(L).
$$
Indeed the prime reciprocal sum in class one modulo $2^j$ for
$1\le j\le\lfloor\log_2 L\rfloor$ now has main term
$2^{1-j}(L-9\ln L)$ and error $O(L^{-6})$ by the same partial
summation. Switching between $1/q$ and $1/(q-1)$ is negligible.

For completeness put $d=k-\mu=a\sqrt L+18\ln L+O(1)$.
Splitting all Poisson intensities evenly into $\lfloor L\rfloor$
independent copies gives the Berry–Esseen error $O(L^{-1/2})$
as in the linked calculation. For $0\le j\le20\sqrt{L\ln L}$
we therefore have
$$
        \Pr(T\ge k+1-j)=\Phi((j-d)/\sigma)+O(L^{-1/2}).
$$
These probabilities are bounded away from zero. Beyond this
range the lower-tail estimate $\Pr(T\le\mu-t)\le
\exp(-t^2/(2\sigma^2))$ and the Gaussian tail bound give $o(1)$
in the sum of logarithms. Integration of the monotone logarithm
then gives
$$
 \begin{aligned}
 \sum_{j<k,\ j\ge0}\ln\Pr(T\ge k+1-j)
 &=\sigma\int_{-d/\sigma}^\infty\ln\Phi(t)\,dt
                                               +O(\sqrt{\ln L})\\
 &=-\kappa(a)\sqrt L-18\kappa'(a)\ln L+O(\sqrt{\ln L}).
 \end{aligned}
$$
Here $\kappa'(a)=-\ln\Phi(-a/\sqrt6)=(\ln2)/3$. This proves
the lower bound $\delta$ for (1) after the two total variation
errors. In particular (1) ensures $2^k\mid A_e(r)$.

## 3. The two rows

Split $I$ into two successive halves $I_0,I_1$ and omit the last
position in each half. Keep all of $I_0$. In $I_1$ retain the
endpoints satisfying (1), and among primes $p$ with $p,p-1\in J$
retain those with (1)
at $p-1$. There are $\gg H$, $\gg H\delta$ and
$\gg X\delta/\ln X$ choices respectively.

For a prime and two-element subsets $F,G$ of the retained first
and second halves record
$$
       \left(A_p(d)+\sum_{i\in F}A_i(d),\
             A_{p-1}(d)+\sum_{i\in G}A_i(d)\right)\bmod 2^d .
$$
At $d=r$ there are at most $M^2/2^k$ possible records since
the second coordinate is divisible by $2^k$. But the number of
choices divided by this upper bound is
$$
        \gg \frac{XH^4 \delta^3 2^k}{(\ln X) M^2}
        \gg L^{58}\to\infty .
$$
The exponential terms in $\sqrt L$ cancel because
$4\beta=3\kappa(a)-a\ln2$. The function
$3\kappa(a)-a\ln2$ is strictly convex, and its derivative vanishes
exactly at the displayed $a_*$. This explains the cutoff.

Under irrationality the [high-precision argument](paired-records.md#2-recovering-the-choices-at-higher-precision)
applies unchanged. The unrounded $H$ has derivative $O(H/X)=o(1)$,
and at unbounded scales all the records are distinct at $d=D$.
In detail, subtracting twice the second coordinate recovers a
separated multiple of $2^D 2^{2X+2}S$ with error $O(X)$.
The multiplier
$$
             \sum_{i\in F}2^{i-b}-\sum_{i\in G}2^{i+1-b}
$$
determines both subsets by their disjoint bit ranges. For the
same subsets the remaining prime contribution $(p-1)/2$
determines $p$. Thus any collision at $r$ splits in at least
one row by $D$. Its first differing bit gives the midpoint
on at most six distinct positions after cancellation.

The [fixed-support sieve](dilated-split.md#4-adjacent-depths-with-exactly-the-same-vector)
makes any specified surviving position prime $3\bmod4$ with
the other current entries even at $\gg X/\ln X$ depths in the
stated range. Conversely rationality with odd denominator part
$q$ would bound $2^{m-1}$ by $12qX$ as in the paired proof,
while $2^{m-1}\ge M\ge XL$. This completes the equivalence.
