# Pairing through a precision below the logarithm with sublinear weights

Use $a_i=\varphi(i)/2$,
$P_i=\sum_{j=3}^i2^{i-j}a_j$,
$A_m(i)=P_i\bmod 2^m$ and
$s_i=\sum_{j\ge1}2^{-j}a_{i+j}$.
This refines the alternative between
[weighted midpoints and close unit pairs](prime-weight-matching.md)
when the coefficient bound is near linear. We allow composite
coefficients. The idea is to compare a whole group of close
tails to the **same** slightly larger tail. Distinct rational
approximations from that group must then have a large common
divisor in every two-by-two determinant.

## 1. Statement

Write $L=\ln X$, $B=\ln L$, $d=2\ln 2$. Fix real constants
$$
  0\le b<d,\qquad (d+b)/2<a<d,\qquad
  0\le\gamma<2a-d-b .
$$
At every sufficiently large integer $X$ put
$$
  k=\lfloor 2B-B^{2/3}\rfloor,\quad
  M=\lceil\log_2(X/L^b)\rceil,\qquad
  T=\lfloor X/L^a\rfloor,\qquad
  \sigma=X^{-1} L^{d+b+\gamma}\exp(2B^{2/3}).
$$
Take any interval $I$ of $H=\lfloor X/(10L^\gamma)\rfloor$
consecutive integers contained in $[2.4X,2.7X]$.
Disjoint pairs cover all but $o(H)$ endpoints. Both endpoints
of each pair have $A_k(i)=A_k(j)=0$ and satisfy (3) below. Each pair is of one
of these types.

* There are coprime positive $u,v\le T$ with
  $$
    uA_m(i)-vA_m(j)\equiv2^{m-1}\pmod{2^m},
    \quad k<m\le M,\qquad |u s_i-v s_j|\le 40X/T .             \tag{1}
  $$
  The normalized error is at most $L^{a-d+o(1)}=o(1)$.
* The unit pair satisfies
  $$
           A_M(i)=A_M(j),\qquad |s_i-s_j|\le\sigma .           \tag{2}
  $$

The first alternative already suffices for irrationality if
it occurs at unbounded scales. The second leaves the first
different bit open. For instance, with $\gamma=0$ and $b$
arbitrarily close to $d$, we can simultaneously save almost
$2\ln2$ powers of the logarithm in both the maximum coefficient
and $2^M$ relative to $X$, while asking for unit error
$X^{-1+o(1)}$ in (2).

If there is **no** pair satisfying (1), then for each fixed
$0<\eta<2a-d-b-\gamma$ all but $o(H)$ endpoints have at least
$L^\eta$ partners satisfying (2) with a relaxed tolerance
$\sigma L^\eta$ and the same low zeros. There is no assertion
that (1) must occur.

Each selected pair admits $\gg X/L$ legal depths with odd
current pairing. At one common depth $\gg H/L$ of the
disjoint pairs work simultaneously. Indeed apply the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing)
with the prime current position placed at an odd coefficient
and the other entry even. All required precisions are below
the depth. Double counting proves the common-depth claim.

## 2. A spacing estimate for rational approximations

By [the first-bit law](midpoint-law.md#1-statement-and-the-two-position-test),
apart from $o(H)$ endpoints we have
$$
         k\le v_2(P_i)\le k'=\lceil 2B+B^{2/3}\rceil .         \tag{3}
$$
The center in that law is $2B-O(\sqrt{B\ln B})$ and its
scale is $O(\sqrt{B/\ln B})$. Apply its cumulative law at
fixed standardized cutoffs $-C,C$, then let $C\to\infty$.

For finite implementation take
$$
 J=\lceil\log_2(X^2/L^{d+b+\gamma})\rceil,\qquad
 x_i=\sum_{l=1}^{J}2^{-l}a_{i+l}.
$$
Then $0\le s_i-x_i=O(X^{-1}L^{d+b+\gamma})=o(\sigma)$.
Multiplying by $T$ still gives $o(X/T)$ since
$d+b+\gamma<2a$.
We have $cX/B\le x_i\le 2X$ for a constant $c>0$.
For the lower bound keep the first term. The product of
$1-1/p$ through $L$ is $\gg1/B$ by Mertens' theorem,
and primes above $L$ dividing $i+1$ have reciprocal sum
$O(1/B)$ since there are $O(L/B)$ of them.

Consider any subset $\mathcal U$ of the retained endpoints
such that whenever $i,j$ are different members and
$1\le u,v\le T$ are coprime with
$$
              |u x_i-v x_j|\le 8\max(x_i,x_j)/T,               \tag{4}
$$
we have
$$
                      u A_M(i)=v A_M(j)\pmod{2^M}.             \tag{5}
$$
Failure of (5) would give (1) by taking the first different
bit, using (3) and the truncation error.

For every $\rho>0$, any subset of $\mathcal U$ with $x_i$
pairwise more than $\rho$ apart has size
$$
   O\left(\tau T\ln B+\frac{\tau X}{T\rho}\right),
   \qquad \tau=1+T2^{k'-M}.                                    \tag{6}
$$
It suffices to prove the bound when $\mathcal U$ itself
has this separation.

First connect $x\le y$ in the set if $(y-x)/y\le 8/T$.
Their labels agree through $M$, by (4)–(5) with unit
coefficients. In fact $(y-x)/y<2/T$. Otherwise take
$u$ nearest to $y/(y-x)$ and $v=u-1$. They are positive,
coprime and at most $T$, with
$$
                     |u x-v y|\le (y-x)/2 .
$$
This would give (5) again, forcing the common label to be
zero, impossible by (3). The connection is therefore
transitive since two links give a relative gap below $4/T$.
Its classes are consecutive blocks in increasing real order.
They number $O(T\ln B)$ since successive minima differ by a
factor at least $(1-8/T)^{-1}$ and the total ratio is $O(B)$.

For each block except the last let $x_*$ be its minimum,
let $y$ be the next block's minimum and put $r=y-x_*$.
For each $x$ in the block use Dirichlet approximation to
$x/y$ to choose a reduced fraction $v/u$ with
$$
          1\le u,v\le T,\qquad |u x-v y|\le y/T.
$$
The numerator is positive since $x/y\gg1/B$. It satisfies
$v<u$ since $(y-x)/y>8/T$. Therefore
$$
               u r\ge u(y-x)\ge y(1-1/T).                      \tag{7}
$$
If $C$ is the block's common label and $C'$ the label of
$y$, then $u C=v C'\bmod 2^M$. For two choices the
determinant $u v'-u'v$ therefore vanishes modulo
$2^{M-k'}$ by (3). Distinct fractions are separated by
at least $2^{M-k'}/T^2$. They all lie in an interval
of length at most $4/T$ by the relative diameter of the
block and the approximation bound. Thus there are
$O(\tau)$ different fractions.

The points giving the same reduced fraction have diameter
at most $2y/(Tu)\le 3r/T$ by (7). They number at most
$1+3r/(T\rho)$ by separation. Sum over blocks and use
$\sum r\le 2X$. The last block has diameter at most $4X/T$
on its own, proving (6).

## 3. Consequences of the bound

At $\rho=\sigma/2$ the first term of (6) is
$X L^{d+b-2a+o(1)}=o(H)$. For the second use
$$
      \frac{\tau}{T}=\frac1T+2^{k'-M}
            \ll X^{-1}L^{d+b}\exp(B^{2/3}).
$$
This makes that term $O(H\exp(-B^{2/3}))=o(H)$.

Take a maximal disjoint matching of the screened endpoints
using as edges all failures of (5) subject to (4) and all
pairs with equal labels at $M$ and $|x_i-x_j|\le\sigma/2$.
The unmatched set satisfies (4)–(5) as an implication,
and is separated by more than $\sigma/2$, since smaller
distances automatically satisfy (4) with unit coefficients.
Thus only $o(H)$ endpoints remain. Truncation changes the
unit error by $o(\sigma)$, proving (1)–(2).

If there is no (1), apply (6) to a maximal separated subset
of the screened endpoints having fewer than $L^\eta$ partners
as specified in Section 1. Use separation
$\rho=\sigma L^\eta/2$. Each representative covers at most
$1+L^\eta$ of these endpoints, again by (4)–(5) for unit
coefficients. The first term times this factor remains
$o(H)$ by the restriction on $\eta$. The second still
contributes only $O(H\exp(-B^{2/3}))$.

## 4. The remaining bit

If $S=\sum_{i\ge1}2^{-i}\varphi(i)$ is rational, with odd
part $q$ of its reduced denominator, then eventually
$q s_i\equiv-qP_i\pmod{2^m}$ here for every $m\le X$.
Thus the minimum normalized error in (1) is at least
$1/(2q)$, excluding (1). Every match in (2) then has
$s_i=s_j$ exactly, since $q\sigma<1$.

Conversely, choose $I$ starting at $N=\lceil2.4X\rceil$.
The [simultaneous separation](prime-weight-matching.md#3-why-the-larger-precision-suffices-under-irrationality)
under irrationality applies to this same $H$, at unbounded
scales, with $D=H+6$. Therefore, at those scales **every**
unit pair in (2) splits by precision $D$. Each first split
has normalized error at most $\sigma/2^{M+1}$.
Requiring a split for these unit pairs as well, at unbounded
scales, is an equivalent test. This does not furnish the split
at logarithmic precision.

There is also a way to keep the short precision on these
**same** unit pairs if one allows much larger weights.
Order them by their actual tails $x\le y$.
When $x<y$ choose $u$ nearest to $y/(y-x)$ and $v=u-1$.
Then the new midpoint is at the common first level
$m=1+v_2(P_i)\le k'+1<M$ since the labels agree at $M$.
The absolute error is at most $(y-x)/2\le\sigma/2$.
Under irrationality one can ensure
$$
                         y-x\ge 2^M/(32\cdot 2^H)
$$
for every pair in (2) at unbounded scales, so these weights
are $O(2^H L^b)$. Indeed apply the same simultaneous
separation argument with $d_X=N-M-1$ in place of $N-D-1$.
Successive $d_X$ increments lie between one and three,
and $2^H$ stays constant or doubles, as before. For each
pair take the multiplier $|2^{i-N}-2^{j-N}|<2^H$.
By the label equality at $M$ the resulting distance to the
integers is $(y-x)/2^M$, proving the bound. This last trade
of weight for precision uses the full real tails.
