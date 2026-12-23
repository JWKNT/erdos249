# Pairing almost every endpoint using prime or unit coefficients

Put $a_i=\varphi(i)/2$, $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$,
$A_m(i)=\sum_{j=0}^{m-1}2^ja_{i-j}\bmod2^m$ and
$S=\sum_{n\ge1}2^{-n}\varphi(n)$. For a pair of endpoints $i,j$
and weights $p,q$ we ask for
$$
             p A_m(i)-q A_m(j)\equiv2^{m-1}\pmod{2^m}.         \tag{1}
$$
Use $+p,-q$ on the corresponding current positions.

Fix an integer $r\ge1$ and constants
$0\le\gamma$, $1+\gamma<b<a<2\ln2$. At integer scale $X$
take $L=\ln X$, $B=\ln L$ and put
$$
 \begin{aligned}
 H&=\lfloor X/(10L^\gamma)\rfloor,\qquad N=\lceil2.4X\rceil,
                  \qquad I=[N,N+H)\cap\mathbb Z,\\
 k&=\lfloor a\log_2 L\rfloor,\qquad E=L^b,\qquad T=64rX^{1/r}L,\\
 M&=\lceil(1-1/r)\log_2 X+(2r+7)\log_2 L\rceil,\qquad D=H+6.
 \end{aligned}
$$

**Unconditional matching.** For every sufficiently large $X$,
disjoint pairs cover all but $o(H)$ endpoints of $I$.
Each pair satisfies $A_k(i)=A_k(j)=0$ and one of the following.

1. **Prime weights.** Distinct primes $p,q\in[T/2,T]$ give (1)
   with $k<m\le M$ and $|p s_i-q s_j|\le E$.
2. **Unit weights.** With $p=q=1$ the tails satisfy
   $|s_i-s_j|\le2E/T$. The midpoint is left open here.

Each pair has $\gg X/L$ legal depths with odd current pairing
by the [two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
since the weights are odd. Double counting over $K\in[X,1.05X]$
gives a single depth with $\gg H/L$ such disjoint pairs.

**Equivalent test.** Irrationality is equivalent to obtaining
these matchings at unbounded $X$ with (1) required **also for the
unit pairs**, at some $k<m\le D$ per pair. In fact one successful
pair of either kind at unbounded scales suffices. The same holds
if any particular matching from the unconditional construction
is specified at each scale and we require every unit pair to
split through $D$ on the successful scales.

For example $r=2$ gives a choice between prime weights at height
$128\sqrt X\ln X$ and precision at most $\tfrac12\log_2 X+O(\ln\ln X)$,
or unit weights with absolute error $X^{-1/2+o(1)}$ and a larger
precision allowance. Taking $r=1$ makes the first precision cap
$O(\ln\ln X)$ and the second error $X^{-1+o(1)}$ at the cost of
height $64X\ln X$ in the first alternative.

**What failure forces.** If there is no midpoint of either kind
through $M$ under the respective error bounds, then for every
fixed $0<\eta<b-1-\gamma$, all but $o(H)$ endpoints $i$ have
at least $L^\eta$ distinct partners $j$ with
$$
               |s_i-s_j|\le 2E/T,\qquad A_M(i)=A_M(j).        \tag{2}
$$
Under rationality these would be exact repetitions. The argument
does not exclude such repetitions for the actual totients.

## 1. The valuation of a typical label

All but $o(H)$ endpoints satisfy
$$
             k\le v_2(A_M(i))\le 3B,                           \tag{3}
$$
where $v_2(0)=\infty$. The lower bound follows from the
[common divisor estimate](pair-split.md#1-why-a-pair-always-exists).
Its proof works on this interval since the rounding error
$O(X^{1/2})$ is still $o(H e^{-10B})$, and $a<2\ln2$.

For the upper bound put $w_p=v_2(p-1)$ at odd primes. By
[the weighted prime sum](prime-poisson.md#1-weighted-prime-sums),
summed over levels with weights $1$ or $2j-1$,
$$
 \sum_{2<p\le y}w_p/p=2\ln\ln y+O(1),\qquad
 \sum_{2<p\le y}w_p^2/p\ll1+\ln\ln y.
$$
Changing $1/(p-1)$ to $1/p$ costs $O(1)$ since $w_p\le\log_2 p$.

For uniform $i\in I$ and two fixed distinct shifts $i-j_1,i-j_2$,
record divisibility by primes $B^2<p\le Y=X^{1/B^3}$. For each
prime the model hits each shift with probability $1/p$, mutually
exclusively, independently across the primes. The total variation
error tends to zero. Indeed, put $l=\lceil B^2\rceil$ and expand
each exact hit pattern of size $<l$ by inclusion-exclusion through
total order $l-1$. The error is bounded by summing prescriptions
of $l$ hits extending that pattern. Each prescription occurs
at most $2^l$ times and also bounds its contribution to the
tail of $\ge l$ hits. The model sum at order $l$ is at most
$(C B)^l/l!$. Each compatible prescription transfers by CRT
with error $O(1/H)$, giving total error
$O(2^l(CB)^l/l!+(5Y)^l/H)=o(1)$.

The recorded weight at one shift has model mean $2B+O(\ln B)$
and variance $O(B)$. The omitted contribution from odd primes
through $H$ has expectation $O(\ln B)$ by the same prime sums
since each prime occurs with probability $O(1/p)$. The power
of two has bounded expected contribution. A factor $p>H$ is
unique if present. Writing $i-j_u=vp$ gives $v\le3X/H$.
The count with $2^t\mid p-1$ is at most
$$
          \sum_{v\le3X/H}\left(H/(v2^t)+1\right)
                           \ll HB/2^t+X/H.
$$
Hence the whole omitted weight is $o(B^{1/3})$ in probability,
and $v_2(a_{i-j_u})\le3B$ with probability tending to one.

The difference of the two recorded weights has probability $o(1)$
in any interval of length $B^{1/3}$. In the model, condition on
which primes hit either shift. With probability tending to one
there are $\gg B$ hits by Mertens' theorem and Chebyshev's
inequality. Their signs are independent and fair. For any fixed
sum the subsets with positive signs form an antichain since the
weights are positive. Sperner's bound gives point mass
$O(B^{-1/2})$. This proves the assertion and thus rules out ties
among $v_2(a_{i-j})+j$ for any fixed list of shifts outside an
exceptional set of size $o(H)$.

If two labels of valuation above $3B$ are a fixed distance $g$
apart, the intervening sum $\sum_{j=0}^{g-1}2^ja_{i-j}$ at
the later endpoint also has valuation above $3B$. This requires
a tie at the minimum or $v_2(a_i)>3B$, costing $o(H)$ pairs.
For each fixed $R$ delete the exceptions for $1\le g\le R$.
The remaining high labels are spaced more than $R$ apart.
Letting $R\to\infty$ gives (3).

## 2. Distinct prime factors along paths

Consider a subset of endpoints satisfying (3) with no pair
of either type. Its tails are pairwise more than $2E/T$ apart.
We show this subset has size $O_r(XL/E)=o(H)$.

Take $r$ disjoint pools of $P=\lceil4X^{1/r}\rceil$ primes
in $[T/2,T]$ by the prime number theorem. For any selection of
the endpoints and any one pool, bin the products $p s_i$
in half-open intervals of width $E$. There are $O(TX/E)$ bins.
No two products in a bin can have the same prime by separation,
or the same endpoint since $s_i\gg X/B$ by Mertens' product
bound. Indeed for $a_{i+1}$ the factors at primes through $L$
give $\gg1/B$ and larger prime divisors have reciprocal sum
$O(1/B)$. All but $O(TX/(PE))$ endpoints thus have at least
$P/2$ choices of an outgoing prime $p$ with a partner $q s_j$
in the same bin, since each singleton bin costs just one product.
For each choice keep one edge $i\to j$. Absence of a prime pair
forces
$$
                  p A_M(i)\equiv q A_M(j)\pmod{2^M}            \tag{4}
$$
because the first differing bit would be above $k$ by (3).

Starting with the subset as layer $r$, use pool $l$ on layer
$l$ and keep the good endpoints as layer $l-1$ for
$l=r,r-1,\ldots,1$. A survivor in layer zero would start
at least $(P/2)^r>X$ paths through the successive layers.
Two different paths from it end at the same vertex.
Write $U,V$ for the products of the outgoing and partner primes
on one path, and $U',V'$ on the other. By (4) and (3),
$UV'-U'V$ is divisible by $2^{M-\lfloor3B\rfloor}$.

On each edge $p/q=s_j/s_i+O(BE/(TX))$. Each ratio is bounded
by three for large $X$, so telescoping products from the same
start to the same end give
$$
  |UV'-U'V|\ll_r BE\,T^{2r-1}/X
      \ll_r X^{1-1/r}B L^{2r-1+b}
      <2^{M-\lfloor3B\rfloor}
$$
eventually by the stated constants. Thus $U/V=U'/V'$.
The fractions are reduced because each pool is used once and
$p\ne q$. Factoring the numerator identifies the outgoing prime
at each step and so determines the path, a contradiction.
Layer zero was empty, proving the bound by summing the losses.

A maximal disjoint collection of pairs of either type among
the endpoints satisfying (3) now leaves only $O_r(XL/E)$ of
them uncovered. This proves the unconditional matching.

If neither kind of midpoint occurs through $M$, all pairs among
these endpoints within real distance $2E/T$ must satisfy (2),
by taking the first differing bit otherwise. On the subset with
fewer than $L^\eta$ such partners, take a maximal subset with
tails separated by more than $2E/T$. It has size $O_r(XL/E)$
by the same argument. Its neighborhoods cover the subset of low
degree, which therefore has size $O_r((1+L^\eta)XL/E)=o(H)$.

## 3. Why the larger precision suffices under irrationality

Take $d=N-D-1$ and $Q=2^H$. At successive integer scales, $d$
increases by at most three and at least one, and $Q$ stays
fixed or doubles. As in [the unit pair argument](close-units.md#3-the-missing-bit),
irrationality implies at unbounded scales
$$
             \min_{1\le u\le Q}\|u2^dS\|\ge 1/(32Q).
$$
The corresponding integer determinant has magnitude at most
$(8\cdot2+1)/32<1$ in the case of two consecutive violations.
For any unit pair, equality of the two labels through $D$
would give a violation with $u=|2^{i-N}-2^{j-N}|$ since
$|s_i-s_j|/2^D\le 2E/(64TQ)<1/(32Q)$ for large $X$.
Thus all unit pairs split, with no need to change the matching.

Conversely, rationality with odd denominator part $q_0$ would
eventually force $q_0|p s_i-q s_j|\ge2^{m-1}$ for every
midpoint in (1) through $D$ by the
[tail identity](pair-split.md#2-when-the-equality-persists).
Both bounds are at most $E$, and $q_0 E<2^k$ eventually.
Hence only the unit alternative without a split would remain,
with $s_i=s_j$ exactly since $q_0s_i,q_0s_j$ are integers
and $2q_0 E/T<1$.
