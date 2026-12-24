# A saving from the absence of strict drops

Write $a_n=\varphi(n)/2$, $P_2=0$, $P_n=2P_{n-1}+a_n$,
$s_n=\sum_{j\ge1}2^{-j}a_{n+j}$ and
$S=\sum_{j\ge1}\varphi(j)2^{-j}$. A two-step return at $n>v$
means
$$
 W(n)=W(v),\quad W(n)=2a_n+a_{n+1},\quad d=a_n-a_v\ne0 .
$$
Put $p=P_{n-1}-P_{v-1}$ and $t=s_{n-1}-s_{v-1}$. A strict
interior drop means $v_2(2p+d)<v_2(p)$, equivalently
$v_2(d)<v_2(p)$. The absence of this drop saves the entire
cost of grouping by the interior label in the following test.

## 1. A weighted test on the same return

Let $X$ be a large integer and put
$$
 Y=\lceil X^{.9998}\rceil,\qquad I=[\lfloor2.5X\rfloor,
                      \lfloor2.5X\rfloor+Y].
$$
Use $n,v\in I$ and consider the label and error
$$
          Z=up+wd,\qquad E=ut-wd
$$
for coprime integers $u,w$, $u\ne0$. This uses four positions
at depth $K$, with opposite signs on the two adjacent pairs
$$
 (n-1-K,n-K),\quad(v-1-K,v-K),
             \qquad (u-2w,w),\quad -(u-2w,w).
$$
Indeed $P_n-2P_{n-1}=a_n$ and $s_n-2s_{n-1}=-a_n$.
Zeros in these weights are allowed. A successful test has
$$
 \begin{gathered}
    n-v\ge 2,\qquad Z\not\equiv0\pmod{2^{4Y}},\qquad
    m=1+v_2(Z)>b\log_2 X,\\
            |E|/2^m\le X^{-.0001},\qquad
          \max(|u-2w|,|w|)\le 12X^{1-b+.0001}.
 \end{gathered}                                                   \tag{1}
$$
As in [the pair test](pair-split.md#4-obtaining-the-odd-pairing)
there are $\gg X/\ln X$ depths $K\in[X,1.03X]$ giving an odd
current pairing. Choose one position with odd coefficient to
be prime $3\bmod4$, and exclude odd half-totients at each
of the three other positions by the translated-prime upper
sieve. All positions are legal, and $m\le4Y<K$ makes this
a midpoint of the actual weighted columns.

* At $b=.1076$ (height exponent $.8925$), existence of even
  one success on unbounded scales is equivalent to irrationality.
  Under irrationality there are $X^{.715}$ disjoint returning
  pairs on unbounded scales giving successes.
* At $b=.2152$ (height exponent $.7849$), if $S$ is irrational
  then at unbounded scales there are either $X^{.715}$ disjoint
  returning pairs with strict drops or $X^{.715}$ disjoint
  successful pairs. In the first alternative all the original
  splits, including the drop and recovery, are visible. Either
  alternative can have odd current pairing, using the ordinary
  two positions in the drop case. In particular the stronger
  test is an equivalence if there are no strict drops eventually.

Here disjoint refers to the centers. By requiring the centers
to have one parity throughout, even the adjacent pairs do not
overlap across tests.

## 2. Preparing the returns

In either case put $l=\lfloor b\log_2 X\rfloor$.
Use [the common odd divisor construction](power-returns.md#2-coprime-products-in-a-single-totient-class)
with $h=2$, $A=3.516$ and $\delta=.4998$. The prime condition
$15/(32\sqrt{\mathrm e})<1/A$ holds. The argument applies on
$I$ with $\gg Y/\prod c_i$ progression points for each tuple.
Indeed $Y/X^{2\delta}\ge X^{.0002}$, so one can count small
prime divisibility through $X^{.0001}$ with rounding loss
$O(X^{-.0001})$ per tuple in the summed proportions. The
exclusion of shared prime factors of cofactors with their
prescribed divisors still costs $o(1)$ in proportion.
All multiplicity bounds there apply without change. Thus
there are at least
$$
        X^{.9998-2\delta/A-o(1)}\ge X^{.71549}
$$
centers with the ordered pairs $(a_n,a_{n+1})$ distinct.
All half-totients here are multiples of a common odd integer
$G=X^{\delta+o(1)}$. The number of possible $W$ is at most
$X^{1-\delta+o(1)}$.

Keep a larger parity class of centers, losing at most half,
and group by $W$ and $P_{n-1}\bmod 2^l$.
For $b=.1076$ also group by $a_n\bmod2^l$. In both cases
the number of groups is at most
$$
           X^{1-\delta+.2152+o(1)}=X^{.7154+o(1)}.
$$
Any two distinct centers within a group have $d\ne0$ by joint
injectivity. At $b=.2152$ first extract a maximal matching
of strict drops within groups. Either this already covers
at least half the sample, or any pair among the remaining
centers in a group satisfies $v_2(d)\ge v_2(p)\ge l$.
Consequently, except in the strict-drop alternative, one can
match at least $X^{.715}$ disjoint pairs satisfying
$$
                  2^l\mid p,\qquad 2^l G\mid d\ne0 .           \tag{2}
$$
At $b=.1076$ this follows by the extra grouping without
any condition on drops.

## 3. A common separation scale

If $S$ is irrational then there are unbounded integer scales
with
$$
    \|j2^{N-1-4Y}S\|\ge 2^{-2Y}/C
      \qquad(1\le j< 2^{2Y}),\qquad N=\lfloor 2.5X\rfloor-1,   \tag{3}
$$
for some absolute $C$. This follows by the
[successive-scale determinant](pair-split.md#3-simultaneous-separation-at-unbounded-scales).
Indeed the exponent $N-1-4Y$ changes by at most four, and
$2^{2Y}$ changes by at most a factor four. If there were
violations at every large scale, writing the approximating
integer as $h$, the rationals $h/(j2^{N-1-4Y})$ would be
identical at consecutive scales. After clearing the difference,
the integer determinant has magnitude at most $128/C$ by
these ratio bounds. Taking $C=256$ forces equality and the
common value converges to $S$.

For each pair in (2), take $Q=\lfloor4X^{1-b+.0001}\rfloor$.
Dirichlet approximation to the ratio of the smaller to the
larger of $|t|,|d|$ gives coprime $|u|,|w|\le Q$, with signs
chosen so that
$$
                |ut-wd|\le 2X/Q\le X^{b-.0001}.
$$
The case $t=0$ allows $(u,w)=(1,0)$, and $u=0$ is impossible by
(2). For (3) we have
$$
  0<|u|(2^{n-1-N}-2^{v-1-N})< 2^{2Y}.
$$
By $P_z+s_z=2^{z-1}(S-3/4)$, divisibility of $Z$ by $2^{4Y}$
would contradict (3), since $Z+E=u(p+t)$ and
$|E|2^{-4Y}\ll X2^{-4Y}$. Hence $l<m\le4Y$ and (1) follows.
The same separation, with $u=1$ and each endpoint shifted by
$0,1,2$, proves visibility for the strict-drop alternative. Indeed
the integer multiplier is still at most $2^{Y+2}<2^{2Y}$, and
the real difference at each of those slots is $O(X)$.

Conversely, if $S$ is rational with odd denominator part $q$,
then $qE\equiv-qZ\pmod{2^m}$ for all large scales. It follows
that $|E|/2^m\ge1/(2q)$, as required.

There is still exact recovery in the weighted calculation.
Writing $\Delta f_j=f_{n+j}-f_{v+j}$ one has
$$
  4Z=4w\Delta P_0+(u-2w)\Delta P_1,\qquad
  4E=4w\Delta s_0+(u-2w)\Delta s_1.
$$
This uses the same positions at depth $K+1$ with weights
$(4w,u-2w)$ and their negatives. Both normalized errors
are identical. These latter weights need not have odd pairing
at the original depth choice, and only the first test needs it.

## 4. A quantitative prediction under no drops

Here is a separate consequence for the two original positions.
Use any sample of $N_0$ centers in $[2.4X,2.7X]$ with distinct pairs
$(a_n,a_{n+1})$, both entries divisible by the same odd $G$,
and no strict drop in any $W$ class. Put $U=\lceil 8X/G\rceil$,
$x_n=a_n/G$, $W'_n=W(n)/G$ and $Y_n=P_{n-1}$.
Then for every $l$ the pair
$$
                     (W'_n,\ Y_n\bmod 2^l)
$$
determines $x_n\bmod 2^l$. Indeed a disagreement would be a
strict drop, since $G$ is odd. This is unchanged if the
prefix is replaced throughout by $Y_n+2F(x_n)$ for **any**
integer function $F$ preserving every congruence modulo a
power of two. In a $W$ class the difference of the added terms
has strictly higher valuation than the original prefix difference.
All these projections therefore split at exactly the same levels.

In particular the table above uses at most one of the possible
answers at each key. The answers must also carry significant
entropy. Let $n$ be uniform on the sample and take
$0\le j<l\le\lfloor\log_2 U\rfloor$. Give the observer
$W'_n$, $Y_n\bmod 2^j$ and any further data taking at most
$D$ values. For **any** prediction of $x_n\bmod 2^l$ the
probability of success is at most
$$
                  \frac{2D U^2}{N_0\,2^{l-j}}.                 \tag{4}
$$
Indeed there are at most $D U2^j$ possible inputs. At any one
input and one answer there are at most $2U/2^l$ possible
$x_n$, each specifying at most one center by injectivity.
Thus the same answer becomes completely predictable upon
supplying the next $l-j$ prefix bits, even if one uses none
of the extra data.

With the smooth-predecessor input of
[the power return construction](power-returns.md#1-results),
one can take $N_0=X^{1-o(1)}$, $U=X^{1/2+o(1)}$ by diagonalization
if strict drops are absent. The same applies after removing
a matching of drops covering at most half the sample, provided
the matching is maximal. For every fixed positive-length fraction
of the available bits, (4) then gives success at most
$2^{-(l-j)+o(\log X)}$ for $D=X^{o(1)}$. Under rationality,
$Y_n\bmod2^l$ is recoverable from the **forward** data
$q s_{n+1}\bmod 2^{l+2}$ and $W(n)$ by
$$
       -q s_{n+1}\equiv q(4Y_n+W(n))\pmod{2^{l+2}}.
$$
The shorter input is likewise interchangeable with the
correspondingly shorter forward word. Thus in this regime,
absence of strict drops and rationality together would require
an exact prediction of the earlier coefficient modulo $2^l$
from a forward word that loses exponentially in success probability upon
omitting a positive fraction of the word. This consequence
does not establish that either assumption fails.
