# Three positions and a smaller exponent than one quarter

Let $S=\sum_{n\ge1}\varphi(n)/2^n$. We use
[the positive growth notation](positive-growth.md) with two
fixed signs $\epsilon_1,\epsilon_2$. Thus $N_\epsilon(K,m)$
counts the different residues modulo $2^m$ of
$$
                W_K(p)+\epsilon_1 W_K(u)+\epsilon_2 W_K(v)
$$
on three distinct positions in $[K+3,2K+2]$, where $p$ is
prime $3\bmod4$ and $\varphi(u)/2,\varphi(v)/2$ are even.
The coefficients have height one and the current pairing is odd.

Set $c=16$ when both signs are positive and $c=12$ otherwise.
For fixed $0<\alpha<1$ put
$$
 \begin{aligned}
 H(X)&=\lceil X^\alpha\rceil,\quad r(X)=\lceil\log_2(X\ln\ln X)\rceil,
       \quad D(X)=r(X)+H(X),\\
 \theta_c&=\frac{c}{4c+2}
     =\begin{cases}8/33&\text{all positive},\\6/25&\text{mixed signs}.
                    \end{cases}
 \end{aligned}
$$

**Theorem.** Fix $\alpha>\theta_c$. Then $S$ is irrational if
and only if $N_\epsilon(K,D(K))/K$ is unbounded. Under irrationality,
at unbounded scales $X$ there are $\gg X/(\ln\ln X)^2$ depths
$K\in[X,1.05X]$ with
$$
         N_\epsilon(K,m)\ge K^{1+\lambda-o(1)},\qquad
         \lambda=\frac{2c+1}{c+1}(\alpha-\theta_c)>0         \tag{1}
$$
simultaneously for $D(K)\le m\le K$.

[Placing the prime in the short interval](short-prime.md) gives
the same bound for almost every depth in those intervals for
$+,+,+$ and $+,+,-$.

**Six signed positions.** If $\alpha>6/25$, irrationality is
also equivalent to existence at unbounded integer $X$ of
$K\in[X,1.05X]$, $r(X)<m\le D(X)$ and a balanced vector
$y_n\in\{-1,0,1\}$ on at most six of the original positions with
$$
             \sum_n y_n W_K(n)\equiv 2^{m-1}\pmod{2^m},
             \qquad \sum_n y_n\varphi(n)/2\text{ odd}.       \tag{2}
$$
The upper precision improves by a fixed power over the
[optimized divisibility argument](tilted-records.md) when
$6/25<\alpha<1/4$. These are criteria. The existence claim in
(2) remains open without the assumption on $S$.

## 1. Expansion by the separated positions

Use $X$ large and abbreviate $H=H(X)$, $r=r(X)$, $D=D(X)$.
Write $b=\lfloor2.2X\rfloor$, $I=[b,b+H-1]$ and
$J=[2.4X,2.7X]$. For endpoints $i$ in these two intervals put
$$
                A_i=\sum_{j=0}^{D-1}2^j\varphi(i-j)/2
                                            \pmod{2^D}.
$$
These are the labels on $i-K$ at precision $D$ for **every**
depth in the depth interval.

Suppose $S$ irrational. The [separation argument](positive-growth.md#1-two-families-of-endpoints)
gives unbounded scales with
$$
      \|u2^{b-D-1}S\|\ge1/(100\cdot 2^H)
                    \qquad (1\le u<2^H).
$$
Indeed $H$ increases by at most one at each step eventually.
At these scales let $U$ be the sums of either one or two labels
from $I$, with a specified sign for each slot. For two slots
use one endpoint from each consecutive half. Write $t=1,2$ for
the number of slots.

For any nonempty set $T\subset\mathbb Z/2^D\mathbb Z$ of
cardinality at most $X^2$,
$$
                 |T+U|\ge |T|H^t X^{-o(1)} .                 \tag{3}
$$
In fact put $l=\lfloor\sqrt{\ln\ln X}\rfloor$. The $l$-fold
sumset $lU$ has at least $(H/(3l))^{tl}$ elements. Take $l$
distinct endpoints per slot. The signed sums of the powers
$2^{i-b}$ determine all the subsets, as each bit has a fixed sign,
and their pairwise differences have magnitude below $2^H$.
By the tail formula in the linked argument, distinct choices have
leading parts separated by $2^r/100$ on the circle. The total
tail error $O(lX)$ is smaller. The binomial bound proves the count.

The [minimal growth lemma](six.md#2-an-upper-bound-for-translates-by-kt)
gives a nonempty $E\subseteq T$ with
$|E+lU|\le (|T+U|/|T|)^l |E|$. Thus
$|T+U|\ge |T|^{1-1/l}|lU|^{1/l}$, proving (3).

## 2. How to allocate the three positions

Put $A=\{A_i:i\in J\}$, $R=|A|$, and let $P$ count the
distinct outputs on three distinct endpoints in $I\cup J$ with
our signs, temporarily ignoring current parity.

* Use one positive term in $J$ and both other terms in $I$.
  By (3) this gives $P\ge RH^2 X^{-o(1)}$.
* Use two terms in $J$ and one in $I$. In the all-positive case
  use the sumset $A+A$. In the mixed case put one positive
  and one negative term in $J$, using $A-A$. The
  [weighted pair bound (3)](neighbor-energy.md#4-what-this-gives-for-the-columns)
  gives at least $X^{1+c/2-o(1)}/R^c$ pair outputs.
  Distinct positions retain at least a constant fraction by
  [the distinct-position argument](joint-edges.md#4-sums-and-the-odd-pairing).
  Now (3) gives $P\ge H X^{1+c/2-o(1)}/R^c$.

Take the $c$th power of the first lower bound and multiply
by the second. This eliminates the unknown individual count,
giving
$$
         P^{c+1}\ge H^{2c+1}X^{1+c/2-o(1)}.
$$
This is $P\ge X^{1+\lambda-o(1)}$ with $\lambda$ as in (1).

## 3. Parity, signs and overlaps

For (1) let $V$ be the distinct-position pair set in the second
construction. Use the first construction if $RH\ge |V|$, and the
second otherwise. Taking the larger of $RH^2$ and $|V|H$ gives the
same exponent as above. Take one triple for each of the $Q$
different outputs of the chosen construction and designate the
first positive endpoint in $J$ to become a prime after shifting
by $-K$. The maximum multiplicity $f$ of a designated endpoint
satisfies
$$
    f/Q\le
    \begin{cases}
      H^2/(RH^2) \cdot X^{o(1)}&\text{first construction},\\
      RH/(|V|H) \cdot X^{o(1)}&\text{second construction}.
    \end{cases}
$$
Indeed with the first endpoint fixed, only the other two labels
can vary. Both ratios are $o(1/\ln X)$ since $R\ge X^{1/2-o(1)}$
by the injective edges, and $H\ge X^\alpha$.

Choose $K$ uniformly in the depth interval. Each triple works
with probability $\gg1/\ln X$ by the
[fixed-support sieve](dilated-split.md#4-adjacent-depths-with-exactly-the-same-vector).
The probability of the required prime at one endpoint is
$O(1/\ln X)$. For different designated endpoints the
[two-prime bound](seven.md#1-prime-endpoints-with-even-current-entries)
gives probability $O((\ln\ln X)^2/(\ln X)^2)$ of both marks.
For the number $Z$ of working triples this yields
$$
 \mathbb E Z\gg Q/\ln X,\qquad
 \mathbb E Z^2\ll Qf/\ln X+(\ln\ln X)^2(Q/\ln X)^2.
$$
Cauchy–Schwarz on $Z\ge\mathbb E Z/2$ now gives (1), since
the outputs are distinct already at $D(X)$ and remain so for
all $D(K)\le m\le K$.

For (2) take signs $+,+,-$ including the first positive position.
One cannot directly subtract arbitrary triples if a position may
occur with opposite signs. Instead independently give each endpoint
in $I\cup J$ a uniform random sign. Keep a triple only if all its
signs agree with the assigned ones. Each has probability $1/8$
of retention, so some assignment keeps at least $P/8$ triples.
This exceeds $2^r$ for large $X$ because $\lambda>0$.
Two triples give equal residues at $r$ and different residues
at $D$. Their difference at the first differing bit $m$ is the
midpoint. Every shared position cancels, so all surviving
coefficients have absolute value one and the vector is balanced.
Apply the fixed-support sieve afresh to these surviving positions
to obtain the odd pairing. The triples need no prior parity
restriction for this argument.

Finally if $S$ is rational with odd denominator part $q$, multiplying
the labels in the original window by $q$ gives representatives
of size at most $2qK$ for every $m\le K$ at large depths, by the
[tail identity](positive-growth.md#1-two-families-of-endpoints).
This gives $N_\epsilon(K,m)=O_q(K)$ and forces
$2^{m-1}\le12qK$ in (2), impossible since
$2^{m-1}\ge X\ln\ln X$. This proves both converses.

## 4. More positions

The same growth criterion works for any fixed $t\ge2$ auxiliary
positions with prescribed signs as in
[positive growth](positive-growth.md). Set $c=16$ if all signs are
positive and $c=12$ if there is a negative sign. The threshold
and exponent in (1) become
$$
 \theta_{c,t}=\frac{c}{2((c+1)t-1)},\qquad
 \lambda=\left(t-\frac{1}{c+1}\right)(\alpha-\theta_{c,t}).
$$
For the first construction split $I$ into $t$ successive nearly
equal parts, and for the second split it into $t-1$ parts.
Choose a negative sign to pair with the first positive term
when available. With $j$ parts, the lower bound for $|lU|$
becomes $(H/(2jl))^{jl}$ and (3) uses $H^j$. The error
$O_t(lX)$ still fits the separation bound. The two counts before
parity are at least $RH^t X^{-o(1)}$ and $|V|H^{t-1} X^{-o(1)}$.
Taking their weighted geometric mean gives the formula above.
The bound for $f/Q$ is unchanged because the extra $t-2$ slots
contribute the same power of $H$ to numerator and denominator.
The fixed-support sieve applies with constants depending on $t$,
and the rational bound is still $O_{t,q}(K)$.
