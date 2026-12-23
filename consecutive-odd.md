# Two consecutive odd weights at precision $O(\ln\ln X)$

Write
$$
 S=\sum_{n\ge1}2^{-n}\varphi(n),\qquad
 a_i=\varphi(i)/2\ (i\ge3),\qquad
 s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\bmod 2^m .
$$
The test uses just two coefficients $+n,-(n-2)$ with $n$ odd.
Its low precision is paid for by a potentially large height $n$.

Take a large integer $X$, $L=\ln X$, $B=\ln L$,
$N=\lceil2.4X\rceil$ and $I=[N,N+H)\cap\mathbb Z$.
Use either row of the following table.

| Sample | $H$ | $k$ | $V$ |
| --- | --- | --- | --- |
| Typical | $\lfloor X/(10L^\gamma)\rfloor$ | $\lfloor a\log_2 L\rfloor$ | $\lfloor3B\rfloor$ |
| Rare | $\lceil X2^{-2B}e^{\kappa\sqrt B}B^{20}\rceil$ | $\lfloor2B\rfloor$ | $\lfloor20B\rfloor$ |

Here $0\le\gamma<a<2\ln2$ are fixed and
$\kappa=-\sqrt6\int_0^\infty\ln\Phi(t)\,dt$ with $\Phi$ the standard
normal distribution function. Set $E=2^k/B$.

**Unconditional alternative.** At every sufficiently large scale
there are disjoint pairs covering all but $o(H)$ endpoints in the
typical sample, or $\gg XB^5/2^k$ disjoint pairs in the
rare sample. In each pair there is a $v\in[k,V]$ such that at
$m=v+2$ the labels agree and have valuation $v$. For any height
budget $T\ge3$ each pair satisfies at least one of the following.

* After ordering the pair, some odd $3\le n\le T$ gives
  $$
   n A_m(i)-(n-2)A_m(j)\equiv2^{m-1}\pmod{2^m},\qquad
   |n s_i-(n-2)s_j|\le E.                                  \tag{1}
  $$
* The unweighted tails satisfy
  $$
                          |s_i-s_j|\le 4X/(T-1).           \tag{2}
  $$

The pairs can be chosen independently of $T$.
For instance $T=1+4X^{1+c}$ for fixed $c>0$ makes the second
error $X^{-c}$. Taking $T=1+4X^2/E$ makes it $E/X$.
In (1) the absolute error divided by $2^m$ is at most $1/(4B)$.

**Equivalent criterion.** Take
$$
                         T_*=256X2^{H-k}.
$$
Irrationality is equivalent to finding (1) for one pair in $I$
with $k+2\le m\le V+2$ and $n\le T_*$ at unbounded scales.
In fact under irrationality all the chosen pairs satisfy (1)
simultaneously at unbounded scales. Under rationality the
unweighted tails in every chosen pair eventually agree exactly.

In the rare sample the bit length of the height budget is
$$
 \log_2 T_*=H+O(\ln X)
      =\frac{X}{(\ln X)^{2\ln2}}\,
             \exp(\kappa\sqrt{\ln\ln X}+O(\ln\ln\ln X)).
$$
The proof gives no polynomial bound for this height in the
equivalence. At polynomial height it leaves open the possibility
of uniformly tiny spacings (2).

## 1. Turning a real spacing into a midpoint

Retain any endpoints satisfying
$$
                   k\le v_2(A_{V+2}(i))\le V,                 \tag{3}
$$
with $v_2(0)=\infty$. Partition by this valuation $v$, the odd
part of the label modulo four, and the half-open bin of length
$E$ containing $s_i$. There are $O(BX/E)$ classes since
$0<s_i\le(i+2)/2<2X$. Within each class the labels agree at
precision $m=v+2$ and have valuation $v$.

Take two elements with $x=s_i\le y=s_j$ and $\delta=y-x$.
If $\delta>0$, choose $n$ to be an odd integer nearest to
$2y/\delta$. Since $y>\delta$, we have
$$
             3\le n\le 2y/\delta+1<4X/\delta+1.
$$
The congruence in (1) follows immediately, since its left side
reduces to $2A_m(j)$. Also
$$
          |nx-(n-2)y|=|2y-n\delta|\le\delta<E .
$$
Thus spacing above $4X/(T-1)$ suffices for a success at height
$T$. Conversely a success with this ordering requires
$\delta\ge(2y-E)/T$ by the same identity. If $\delta=0$
the second alternative always applies.

This proves the alternative on **every** pair within each class.
In particular if (1) never occurs at a given budget, the entire
range of the tails in each class has diameter at most (2).
For the matching, pair arbitrarily inside each class, leaving
at most one endpoint per class.

## 2. Counts and the rare sample

In the typical sample, condition (3) holds outside $o(H)$ positions
by the [typical valuation proof](prime-weight-matching.md#1-the-valuation-of-a-typical-label).
That proof uses only $a<2\ln2$ and $H=X/(\ln X)^{O(1)}$ up to
rounding and constant factors. In particular the choice of a
multiplier pool in the later sections there imposes no restriction
on $\gamma$ here. The number of classes is
$O(XB^2/2^k)=o(H)$ by $a>\gamma$.

For the rare sample, use the first $H-1$ positions of $I$.
The estimate in [rare pairs, §1](rare-pairs.md#1-selecting-endpoints)
gives
$$
                 \gg H e^{-\kappa\sqrt B}B^{-15}
                  \gg XB^5/2^k                              \tag{4}
$$
positions with $2^{k-j}\mid a_{i-j}$ for $0\le j<k$.
We require also $2^k\mid a_{i+1}$. The same lower bound holds
with this extra condition. Here are the changes to the argument.

* Add the shift $i+1$ to the recorded list for primes between
  $\exp(B^2)$ and $X^{1/B^4}$. All the shifts are still distinct
  modulo every recorded prime. The inclusion-exclusion estimates
  there replace $k$ by $k+1$ in the number of coordinates and use
  $H-1\ge X^{1/2}$ as the sample length. The bound on the total
  variation error after Poisson replacement remains
  $O(e^{-B^2/2})$.
* Require the additional independent model coordinate to have
  weight at least $k+1$ for $\varphi(i+1)$, exactly the threshold
  at shift zero. Its probability tends to $1/2$ by the normal
  approximation there. Thus the lower bound for the product of
  probabilities loses at most a constant factor, and the
  whole-record error is still negligible.

We may discard positions with $v_2(a_{i+1})>V$. Indeed let $z=2^{1/4}$ and put $f(t)=z^{v_2(\varphi(t))}$.
This multiplicative function has nonnegative increments on prime
powers. Expanding it as a divisor sum with these increments and
counting multiples gives
$$
 \sum_{t\le4X}f(t)\ll X\exp\!\left(
        \sum_{2<p\le4X}\frac{z^{v_2(p-1)}-1}{p}\right).
$$
The factor at two is bounded since $z<2$, and for odd $p$ only
the first increment is nonzero. Summing the
[prime estimate](prime-poisson.md#1-weighted-prime-sums) with
weights $z^h-z^{h-1}$ over $h\ge1$ gives an exponent of
$2B(z-1)/(2-z)+O(1)<B$. Replacing $1/(p-1)$ by $1/p$ costs
$O(1)$ since $z^{v_2(p-1)}\le p^{1/4}$. So the discarded count
is $\ll Xe^B z^{-V}=o(X2^{-k})$.

Each remaining $i$ has $A_k(i)=0$. If $A_{V+2}(i)$ has
valuation above $V$, use $i+1$ instead. Indeed
$$
          A_{V+2}(i+1)\equiv 2A_{V+2}(i)+a_{i+1}
                              \pmod{2^{V+2}}
$$
then has valuation $v_2(a_{i+1})\in[k,V]$. This substitution
loses at most a factor of two by duplication. Thus (3) holds
at $\gg XB^5/2^k$ distinct endpoints in $I$.
The $O(XB^2/2^k)$ classes leave a negligible remainder when paired.
In both samples the same count shows that all but a vanishing
fraction of the retained endpoints lie in classes of size at
least $B^2$.

## 3. Transferring to and from irrationality

For $i-m\ge3$ the identities
$$
 A_m(i)\equiv 2^m s_{i-m}-s_i\pmod{2^m},\qquad
 s_u\equiv2^{u-1}S\pmod1\quad(u\ge3)
$$
follow by separating the first terms of the series. In the
second identity the term $\varphi(u)/2$ is integral for $u\ge3$.
Under rationality with odd denominator part $q$, all large $qs_i$
are integral and $qA_m(i)\equiv-qs_i\pmod{2^m}$ for our
precisions. Multiplying the midpoint in (1) by $q$ would give
$q|ns_i-(n-2)s_j|\ge2^{m-1}$, impossible since $qE<2^k$
eventually. Also $q(s_i-s_j)$ is a multiple of $2^m$ within each
class and has magnitude below $qE$. This forces exact repetitions.

Suppose $S$ irrational. At unbounded integer scales,
$$
        \min_{1\le u\le2^H}\|u2^{N-k-1} S\|
                         \ge 1/(32\cdot2^H),                 \tag{5}
$$
where the norm denotes distance to an integer. Indeed
$d=N-k-1$ increases by one to three per step and $H$ increases
by zero or one eventually. For the rare sample the expression
inside the ceiling defining $H$ is eventually increasing with
derivative $O(H/X)=o(1)$. If there were violations
$|u2^d S-p|<1/(32\cdot2^H)$ at all large scales, then at
successive scales the integer $2^{d'-d}pu'-p'u$ would have
absolute value below $(8\cdot2+1)/32<1$. Hence the fractions
$p/(u2^d)$ would be identical and converge to $S$.

Apply (5) to $u=|2^{i-N}-2^{j-N}|$ for any two endpoints in a
class. Their common labels through $k$ and the two tail identities
give
$$
        \frac{|s_i-s_j|}{2^k}
          \ge\left\|\frac{s_i-s_j}{2^k}\right\|
          =\|u2^{N-k-1} S\|
          \ge 1/(32\cdot2^H).
$$
This rules out (2) at $T_*$ and proves the criterion.

## 4. Odd current pairing and finite checks

At any $X\le K\le1.05X$ put the coefficients at $i-K,j-K$.
Both positions lie in $[K+3,2K+2]$ for large $X$, and $m<K$.
The weighted sum $W_K(i-K)=\sum_{t=1}^K2^{K-t}a_{i-K+t}$
reduces to $A_m(i)$ modulo $2^m$, and likewise for $j$.
Both coefficients are odd. At $\gg X/\ln X$ depths
$i-K$ is a prime congruent to three modulo four while
$a_{j-K}$ is even, by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
Thus each success gives an odd current pairing at all these depths.
Double counting gives one common depth for a proportion
$\gg1/\ln X$ of any disjoint collection of successes.

One may implement the equivalence using finite tail sums.
For example use bins of length $E/2$ on tails truncated after
$J=H+\lceil4\log_2 X\rceil$ terms. The tail error per endpoint
is $2^{-J}s_{i+J}=O(2^{-H}X^{-3})$. Thus the resulting classes
have true diameters below $E$ and their count has the same bound.
At the scales (5) the truncated differences are still at least
$2^{k-H}/64$ in absolute value. The nearest odd choice using
the truncated tails is at most $192X2^{H-k}+1<T_*$ since the
larger truncated tail is below $1.5X$. Its truncated
weighted error is at most $E/2$. Conversely any such finite
success gives true error at most $E/2+O(T_*2^{-H}X^{-3})<E$
for large $X$. This avoids deciding equalities between infinite
real tails.
