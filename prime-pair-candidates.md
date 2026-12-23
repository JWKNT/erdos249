# Two positions with odd pairing through the penultimate bit

Let $L=\ln X$, $B=\ln L$, $J=[2.4X,2.7X]\cap\mathbb Z$,
$r=\lceil\log_2(XB)\rceil$ and $a_j=\varphi(j)/2$ for $j\ge3$.
Use $A_i(d)=\sum_{v=0}^{d-1}2^v a_{i-v}\pmod{2^d}$.
At $X\le K\le1.05X$, the position $i-K$ for $i\in J$ is
allowed and $W_K(i-K)\equiv A_i(d)\pmod{2^d}$ for $d\le K$.
The [first-bit experiment](experiments/adjacent/first_bit.md)
requires agreement at $r$ and disagreement at $r+1$.

**Theorem.** Fix $0<\gamma<1$ and $C>0$. In any block of
$h\ge X^\gamma$ consecutive depths in $[X,1.05X]$, outside
$O_{\gamma,C}(h/L^C)$ exceptional depths, the following hold.

* All but $o(X/L)$ primes $p\equiv3\bmod4$ with $K+p\in J$
  have at least $L^{2\ln2-o(1)}$ different partners $n$ with
  $K+n\in J$ and
  $$
             a_n\text{ even},\qquad W_K(p)-W_K(n)\equiv0\pmod{2^r}.
                                                               \tag{1}
  $$
  In particular there are at least $X L^{2\ln2-1-o(1)}$ such
  ordered pairs at each of these depths.
* One may give every retained prime $L^{1-o(1)}$ partners
  **without reusing any position across primes**.
  Each individual pair has coefficients $+1,-1$ and odd current
  pairing.

In (1) the residue modulo $2^{r+1}$ is either zero or the
desired midpoint. The lower bounds count both alternatives
together. The result neither forces the midpoint nor assumes
irrationality.

## 1. Large classes from multiplicativity

Take $k=\lfloor2B-20\sqrt{2B\ln B}\rfloor-1$.
At all but $O(X B^{-30})$ endpoints $i\in J$ we have
$2^k\mid A_i(r)$. Indeed the
[common two-power estimate](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
applied at each of the $k$ offsets gives the bound after a union
bound. The estimate counts prime factors $p$ of each $i-v$
with weights from $v_2(p-1)$, using
$\varphi(n)=\prod_{p^b\parallel n}p^{b-1}(p-1)$.
One can use the same parameters on $J$ since the progression
counts in that argument are $|J|/d+O(1)$ for each modulus $d$.

Group the retained endpoints by $A_i(r)$. There are at most
$R=2^{r-k}$ classes. Put $t=\lfloor 2^k/B^{14}\rfloor$.
Divide each class arbitrarily into packets of size $t$, discarding
the remainder. The entire discarded set $F$ has size
$$
                |F|\ll X B^{-30}+Rt\ll X/B^{13}.
$$
The packets and deletions depend only on $X$ and the low bits.
In particular $t=L^{2\ln2-o(1)}$, larger than $L$ by a fixed power.

## 2. Uniform control in the depth block

For distinct endpoints $i_1,\ldots,i_j$, $j\le\lceil B\rceil$,
at a uniform random depth in the specified block the probability
that all $i_\nu-K$ are primes or twice primes is at most
$$
                     (C_0 B^4/L)^j.                         \tag{2}
$$
Use [the simultaneous sieve](exceptional-depths.md#1-simultaneous-marks)
unchanged except that the rounding error now has denominator $h$.
Indeed the truncated inclusion-exclusion has at most
$(1+jX^{1/B^3})^{100B^2+2}=X^{o(1)}$ individual residue
conditions, so this error is $X^{-\gamma+o(1)}$. The underlying
primes exceed $X/10$.

For any fixed set of $N$ endpoints let $Z$ count those events.
At $j=\lceil B\rceil$ and $T\ge2j$ the falling factorial moment
from (2) yields
$$
                 \Pr(Z\ge T)\le(2C_0NB^4/(LT))^j.           \tag{3}
$$
Apply this first to $F$ with $T=X/(LB)$, then to each packet
with $T=tB^6/L$. The first probability and each individual
packet probability are $O_D(L^{-D})$ for every fixed $D$.
The expected total number of endpoints in packets failing this
test is $O_D(X/L^D)$. By Markov's inequality, except on a
fraction $O_C(L^{-C})$ of depths, those packets together contain
at most $X/(LB)$ endpoints, and $F$ contains at most $X/(LB)$
marks.

For each depth also discard the packets containing a current
prime power of exponent at least two or twice such a power.
This costs $O(t\sqrt X L)=o(X/(LB))$ endpoints deterministically.
By the parity classification in
[the two-form sieve](seven.md#1-prime-endpoints-with-even-current-entries),
at the remaining depths and in each remaining packet there are
at most $tB^6/L$ odd current entries.

## 3. Assigning partners

By the prime number theorem for $3\bmod4$ there are
$\asymp X/L$ possible prime anchors, uniformly in the depth.
Only $O(X/(LB))$ of them have been lost at a nonexceptional
depth. For each remaining prime there are at least $t/2$ even
partners in its own packet. To obtain disjoint lists give
$\lfloor L/(2B^6)\rfloor$ partners to each prime there. The
number requested is at most $t/2$, and the packets are disjoint.
Every one of these choices satisfies (1).

The same proof works when $2^r\asymp X L^\beta$ for any fixed
$\beta<2\ln2-1$, replacing $t$ by
$\lfloor X/(2^{r-k}B^{13})\rfloor$. The individual count
then has exponent $2\ln2-\beta-o(1)$. The threshold here
ensures $tB^6/L\gg B$.
