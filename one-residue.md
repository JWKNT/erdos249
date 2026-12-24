# One centered residue of a positive block

The [two-modulus sign test](odd-sign.md) can be reduced to
one residue at each integer scale, without any low prefix
computation. The block moves back a few places each time
the multiplier increases. This overlap lets us track the
change of multiplier without using both moduli.

## 1. Test

Write $a_n=\varphi(n)/2$ for $n\ge3$ and
$S=\sum_{n\ge1}\varphi(n)/2^n$. At each large integer $X$ set
$$
 j=\left\lfloor\sqrt{\ln\ln\ln X}\right\rfloor,\qquad
 Q=j!,\quad h=X-j^2,\quad
 d=\lceil\log_2(64(j+1)Q X)\rceil,\quad M=2^d+1 .
$$
Take the centered residue
$$
      r_X\equiv Q\sum_{l=1}^d 2^{d-l}a_{h+l}\pmod M,\qquad
                          -M/2<r_X<M/2 .                        \tag{1}
$$
The following are equivalent.

1. $S$ is irrational.
2. At unbounded integer scales $r_X\ge0$.
3. At unbounded integer scales $r_X>M/(16(j+1))$.

Only $d=\log_2 X+O(j\ln(2j))$ consecutive totients enter.
The extra length above $\log_2 X$ can tend to infinity
arbitrarily slowly. Indeed one may choose any slower schedule
for $j$ with successive values increasing by zero or one, as
long as $j\to\infty$ and the block of scales at value $j$ has
length $\ge 4j+10$ eventually.

The criterion by itself does not prove a sign change.
It would suffice to prove it for the fixed multiplier version
in Section 3 for every positive integer multiplier.

## 2. Why one sign suffices

Let $s_n=\sum_{t\ge1}2^{-t}a_{n+t}$. Then
$s_n\equiv 2^{n-1}(S-3/4)\pmod1$ and
$0<s_n\le(n+2)/2$. If $f_X=\{Q s_h\}$, then exactly
$$
 \frac{r_X}{M}\equiv f_X-\epsilon_X\pmod1,\qquad
 \epsilon_X=\frac{Q(s_h+s_{h+d})}M,\qquad
                 0<\epsilon_X<\frac1{32(j+1)}.                \tag{2}
$$
Indeed the integer block before multiplication in (1) is
$2^d s_h-s_{h+d}$. For rational $S$, eventually $Q$ contains
the entire odd denominator part and $f_X=0$, so $r_X<0$.

Suppose the third condition fails. By (2), at every
sufficiently large scale,
$$
         f_X\le 1/(8(j+1))\qquad\text{or}\qquad f_X>1/2 .
                                                                    \tag{3}
$$
Call these values small and large respectively. While $j$ stays
constant, $h$ runs through consecutive integers and each $f$
is followed by $\{2f\}$. Once small it stays small within this
block of scales, doubling without reduction.

At a change $j\to j+1$, let $b$ be the last index $h$ of the
old block. The new block starts at $b-2j$ and extends beyond
$b$. Thus both blocks test all indices $b-2j,\ldots,b$,
the new fractional parts being the old ones multiplied by
$j+1$ modulo one.

If the old block ends small, the new value at $b$ is at most
$1/8$, so is small by (3). Thus every subsequent block also
ends small. From one last index to the next the value multiplies
by $j+1$ and then by a positive power of two, with no reduction.
This forces zero and hence rationality of $S$.

Otherwise, from some point all blocks end large, and so every
value in them is large. Then $1-f$ doubles exactly within each
block. At $b-2j$ the old deficit $1-f$ is less than
$2^{-2j-1}$, so the new one equals exactly $j+1$ times the old
one there. Both double through the overlap. Consequently the
deficit at the last index of each block also grows by at least
$j+1$ from block to block. This is impossible for positive
deficits bounded by $1/2$. This finishes the equivalence.

## 3. A fixed multiplier and a fixed fraction

For each fixed positive integer $q$, instead take $h=X$,
$Q=q$, $d=\lceil\log_2(32qX)\rceil$. Irrationality is equivalent
to the following condition for **every** such $q$.
$$
            M/8<r_X<M/2\quad\text{at unbounded scales}.         \tag{4}
$$
Indeed for rational $S$ take $q$ equal to its odd denominator
part, so eventually the residue is negative. For irrational $S$
the binary expansion of $q(S-3/4)$ has infinitely many occurrences
of the word $01$. Hence infinitely many fractional parts
$\{q s_X\}$ lie in $[1/4,1/2)$. Formula (2) with the new parameters
gives (4), since the subtracted quantity is below $1/8$.
The scale can depend on $q$.

An [integer check](experiments/adjacent/returns/odd_sign.py)
computes these residues directly, with no evaluation of $S$.

For every $1\le q\le100000$ there is an $X$ between $1048576$
and $1048593$ inclusive satisfying (4). The latest first witness
in this scan, taking the largest $q$ in a tie, has $q=38786$,
$d=41$, $r_X=824792869901$. This is one finite interval, whereas
(4) requires unbounded successes for each fixed multiplier.

    python3 -B experiments/adjacent/returns/odd_sign.py
