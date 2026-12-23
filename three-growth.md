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

Set $c=38$ when both signs are positive and $c=26$ otherwise.
For fixed $0<\alpha<1$ put
$$
 \begin{aligned}
 H(X)&=\lceil X^\alpha\rceil,\quad r(X)=\lceil\log_2(X\ln\ln X)\rceil,
       \quad D(X)=r(X)+H(X),\\
 \theta_c&=\frac{c}{4c+2}
     =\begin{cases}19/77&\text{all positive},\\13/53&\text{mixed signs}.
                    \end{cases}
 \end{aligned}
$$

**Theorem.** Fix $\alpha>\theta_c$. Then $S$ is irrational if
and only if $N_\epsilon(K,D(K))/K$ is unbounded. Under irrationality,
at unbounded scales $X$ there are $\gg X/\ln X$ depths
$K\in[X,1.05X]$ with
$$
         N_\epsilon(K,m)\ge K^{1+\lambda-o(1)},\qquad
         \lambda=\frac{2c+1}{c+1}(\alpha-\theta_c)>0         \tag{1}
$$
simultaneously for $D(K)\le m\le K$.

**Six signed positions.** If $\alpha>13/53$, irrationality is
also equivalent to existence at unbounded integer $X$ of
$K\in[X,1.05X]$, $r(X)<m\le D(X)$ and a balanced vector
$y_n\in\{-1,0,1\}$ on at most six of the original positions with
$$
             \sum_n y_n W_K(n)\equiv 2^{m-1}\pmod{2^m},
             \qquad \sum_n y_n\varphi(n)/2\text{ odd}.       \tag{2}
$$
The upper precision improves by a fixed power over the
[optimized divisibility argument](tilted-records.md) when
$13/53<\alpha<1/4$. These are criteria. The existence claim in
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
  [adjacent prime factor bound (2)](joint-edges.md)
  gives at least $X^{1+c/2-o(1)}/R^c$ pair outputs.
  Distinct positions retain at least a constant fraction by
  [Section 4 there](joint-edges.md#4-sums-and-the-odd-pairing).
  Now (3) gives $P\ge H X^{1+c/2-o(1)}/R^c$.

Take the $c$th power of the first lower bound and multiply
by the second. This eliminates the unknown individual count,
giving
$$
         P^{c+1}\ge H^{2c+1}X^{1+c/2-o(1)}.
$$
This is $P\ge X^{1+\lambda-o(1)}$ with $\lambda$ as in (1).

## 3. Parity, signs and overlaps

For (1) take one triple per output. At each triple designate
one positive position. By the
[fixed-support sieve](dilated-split.md#4-adjacent-depths-with-exactly-the-same-vector),
there are $\gg X/\ln X$ depths at which it is a prime $3\bmod4$
and the other two current entries are even. Summing over the list
gives $\gg X/\ln X$ depths at which at least a constant times
$1/\ln X$ of the list works. The outputs are distinct already at
$D(X)$, and distinctness persists for all $D(K)\le m\le K$.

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
