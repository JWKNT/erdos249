# Two signs at the original strict return

Start with the [two unit coefficients](two-unit-return.md).
We keep both physical positions, the depth of the strict return
and the odd pairing. There is no extra multiplier on the forward
difference. Take two finite sums with their rectangular ranges
interchanged. Rationality forces opposite signs. Irrationality
forces equal signs simultaneously on **every** pair in a whole
interval of centers at unbounded scales.

The main arithmetic observation is
$$
             \varphi(2s)=\varphi(s),\qquad \mu(2s)=-\mu(s)
             \quad(s\text{ odd and squarefree}).
$$
It makes the first omitted terms of the rectangles equal and
opposite. The two signs require only $\mu,\varphi$ through
$2s-1=O(\sqrt X)$ once the centers are specified. Finding and
verifying the strict return can use larger indices. Determining
a sign can require high precision.

## 1. The test

Put $S=\sum_{i\ge1}\varphi(i)2^{-i}$. At integer scale $X$ let
$L=\ln X$, $B=\ln L$ and use centers $2.4X\le v<n\le2.7X$.
Define
$$
 \begin{aligned}
 U_D&=\sum_{d\le D}\frac{\mu(d)2^d}{(2^d-1)^2},&
 B(A,D)&=\sum_{a\le A,\ d\le D}\frac{\varphi(a)\mu(d)}{2^{ad}-1},\\
 H&=2^{n-2}-2^{v-2},&
 Z(A,D)&=\langle H(U_D-B(A,D))\rangle .
 \end{aligned}
$$
Here $\langle x\rangle=x-\lfloor x+1/2\rfloor$. Take the least
odd squarefree $s$ with $2s^2>3.01X$, or any such $s\le2\sqrt X$.
There are $\asymp\sqrt X$ choices by the positive density of odd
squarefree integers. Indeed summing $\sum_{k^2\mid j}\mu(k)$
over odd $j\le x$ gives $x\prod_{p>2}(1-1/p^2)/2+O(\sqrt x)$.
A **hit** means
$$
                 Z(2s-1,s-1)\, Z(s-1,2s-1)>0.                 \tag{1}
$$

Either of the following choices of pairs works independently.

* Use any [rounded strict returns](chen-rounding.md#1-one-pair).
  The relevant guarantee is that $T_n-T_v$ is within $o(1)$
  of an integer, where $T_i=\sum_{j\ge0}2^{-j-1}a_{i+j}$ and
  $a_i=\varphi(i)/2$ for $i\ge3$.
* Use the strict returns of Section 2 with
  $Q_X=\lfloor\sqrt B\rfloor!$ dividing $n-v$. This selection
  requires no near-integer condition on the forward difference.

**Claim.** With either choice, one hit per scale at unbounded
scales is equivalent to irrationality. One may fix just one pair
and one $s$ in advance at each sufficiently large integer scale,
by any rule. In fact, under irrationality there are arbitrarily
large $X$ such that for every integer scale in $[X,1.002X]$
all pairs in the full center interval at that scale give hits
for every allowed $s$. This last assertion even dispenses with
the restrictions on the pairs. The rational case uses them.

## 2. Prescribing the gap divisor and the odd position

Here is a strengthening of [the equal-totient construction](two-unit-return.md#1-result).
Fix $\delta>0,\eta>0$ with $\delta+\eta<1/56$.
For any prescribed positive $Q\le L^\eta$, we can partition
at least $X/L^{34/7+o(1)}$ centers into groups of
$\lfloor L^\delta\rfloor$ members. Within each group **every**
pair has gap divisible by $Q$ and satisfies (1) of that result.
In particular
$$
        2(a_n-a_v)+a_{n+1}-a_{v+1}=0,\qquad a_n\ne a_v .
$$
With $P_2=0$, $P_i=2P_{i-1}+a_i$, write
$P=P_{n-1}-P_{v-1}$. The three levels are $m,r,m+2$ with
$m=1+v_2(P)>r=1+v_2(a_n-a_v)$. The factorial in Section 1 is
$L^{o(1)}$, so it is admissible.

Indeed make both [deletions before pairing](two-unit-return.md#4-removing-every-bad-match).
Use the same intervals of length $R=X/L^{1/24}$ for the center,
first half-totient and exiting tail, with the same exact value
of $2a_n+a_{n+1}$. Append $n\bmod Q$ to the key. First remove
all larger endpoints of hidden matches with $m>3R$ in these
keys. The [visibility argument](two-unit-return.md#5-pairing-and-visibility)
bounds the span of **all distinct larger endpoints** in each
center interval by $O(L^{1/5})$, before using disjointness.
This costs $O(L^{1/24}(1+L^{1/5}))$ centers. Split each key
arbitrarily into groups and drop its remainder. The total cost
of the remainders is at most
$$
       X L^{-5+3/24+\eta+\delta+o(1)}=o(X L^{-34/7-o(1)})
$$
by $1/7-3/24=1/56$. All within-group comparisons now work.

Choose any one member $i$ as the odd position. At $\gg X/L$
depths $K\in[X,1.03X]$, $i-1-K$ is prime $3\bmod4$ and every
other $j-1-K$ in the group has even half-totient. Indeed the
[translated prime estimate](pair-split.md#4-obtaining-the-odd-pairing)
costs $O(XL^{-2+o(1)})$ per nonzero shift for primes and twice
primes, by the two-form upper sieve with local loss
$\ll\prod_{p\mid 2(i-j)}(1+O(1/p))=L^{o(1)}$.
Higher prime powers and their doubles cost $O(\sqrt X L)$ per
shift. These losses summed over $L^\delta$ shifts are $o(X/L)$.
This gives the same odd position for all its comparisons, each
with coefficients $+1,-1$ at $n-1-K,v-1-K$. The three original
depths are $K,K+1,K+2$. The sign test uses the first of them.

## 3. Opposite errors

The [two strip identities](mersenne-square.md#1-two-finite-strips)
give
$$
 S= U_D+\sum_{a\le A}\varphi(a)2^{-a}-B(A,D)+E(A,D),
 \qquad E(A,D)=\sum_{a>A,\ d>D}\frac{\varphi(a)\mu(d)}{2^{ad}-1}.
$$
Since $v-2\ge A$, the dyadic strip vanishes modulo one after
multiplication by $H$. Write $E_1,E_2$ for the omitted parts
in the order in (1). Uniformly,
$$
  (E_1,E_2)=2^{-2s^2}
     \left(\mu(s)\varphi(s)(1,-1)+O(s2^{-s})\right).           \tag{2}
$$
In the first rectangle the first omitted pair is $(2s,s)$ and
in the second it is $(s,2s)$. Use the two multiplicative identities
at the start. On increasing these coordinates by $i,j\ge0$ the
product rises by at least $s(i+j)$. Bounding $\varphi(a)\le a$
and summing the geometric series proves the remainder bound,
including the correction from replacing $1/(2^{2s^2}-1)$ by
$2^{-2s^2}$.

Thus the test reads the two centered residues of $HS-HE_i$, with
opposite nonzero corrections of magnitude at most
$$
           O(\sqrt X\,2^{2.7X-2s^2})<2^{-.309X}                 \tag{3}
$$
eventually. The exact relation
$$
                  H(S-3/4)=P+T_n-T_v
$$
identifies the observed difference. In particular no translated
tails or common denominator multiplier enter (1).

If $S$ is rational with odd denominator part $q$, the rounded
choice gives $T_n-T_v\in q^{-1}\mathbb Z$ eventually and hence
$T_n-T_v\in\mathbb Z$ by the vanishing tolerance. For the second
choice, the order of two modulo $q$ divides $Q_X$ eventually
(use order one for $q=1$). Then $q\mid 2^{n-v}-1$ while $2^{v-2}$
absorbs the dyadic denominator. Thus $HS$ is an integer in either
case. The signs in (1) are exactly $-\mu(s),\mu(s)$ eventually.

## 4. Simultaneous signs

For the reverse direction even allow arbitrary centers. Failure
of (1) puts $HS$ within $2^{-.309X}$ of an integer **or a
half-integer**, by (3). The second possibility accounts for
the jump of the centered residue. Consequently with
$b=\lceil2.4X\rceil$, $j=2^{n-b}-2^{v-b}$, $A_X=b-1$ we have
$$
       \|j2^{A_X}S\|\le 2^{1-.309X},\qquad 1\le j\le 2^{.3X}, \tag{4}
$$
where the norm is distance to an integer.

Suppose every sufficiently late $[X,1.002X]$ contains a failure.
For each failing scale choose one witness and round in (4) to
obtain a rational approximation with denominator $j2^{A_X}$.
Consecutive failing scales $X<Y$ satisfy $Y\le1.002(X+1)$.
Use a prime on $j$ for the second witness. The difference of
the approximants times $jj'2^{A_Y}$ is integral and at most
$$
          j'2^{A_Y-A_X+1-.309X}+j2^{1-.309Y}=o(1)
$$
in absolute value, since $.3(1.002)+2.4(.002)=.3054<.309$.
The approximants agree eventually and tend to $S$. This proves
the claim.

## 5. Checks past the first valuation prediction

The [integer verifier](experiments/strict_rectangles.py) checks
seven examples chosen to have $v_2(J)=m-1$ and
$d=v_2(P+J)>m$, where $J$ is the integer nearest $T_n-T_v$.
Thus the first [valuation test](chen-rounding.md#4-what-the-rounded-integer-must-predict)
does not distinguish these examples. The last column gives $k$
with $1/(k+1)<|T_n-T_v-J|<1/k$.

| $\log_2 X$ | $n$ | $v$ | $K$ | levels | $J$ | $d$ | $s$ | signs | $k$ |
|---:|---:|---:|---:|:---:|---:|---:|---:|:---:|---:|
| 16 | 168767 | 168407 | 65583 | 4,3,6 | −40 | 5 | 317 | ++ | 214 |
| 17 | 323176 | 315916 | 131089 | 3,2,5 | 364 | 7 | 445 | ++ | 106 |
| 18 | 675372 | 656748 | 262164 | 4,3,6 | −1016 | 8 | 629 | ++ | 273 |
| 19 | 1309013 | 1296593 | 524289 | 4,2,6 | 2968 | 12 | 889 | −− | 479 |
| 20 | 2629796 | 2617736 | 1048581 | 6,5,8 | −928 | 8 | 1257 | ++ | 169 |
| 21 | 5241251 | 5225243 | 2097156 | 7,3,9 | 55232 | 8 | 1777 | −− | 157 |
| 22 | 10826222 | 10822538 | 4194314 | 6,2,8 | 24992 | 7 | 2513 | ++ | 215 |

For each sign we truncate the positive geometric series for
$2^{i-2}/(2^m-1)$ modulo one to 104 binary places. The discarded
part lies between zero and $2^{-104}$ inclusive. The calculation
of $U_D$ instead uses modular powers at $(2^d-1)^2$. We propagate
the errors with absolute weights and compare the resulting intervals
to a separate direct tail computation. Fifteen small cases are also
checked against exact fractions.

These examples illustrate the calculation. They cannot establish
unbounded hits. In particular the sign agreement for a given pair
is automatic once its true distance from the nearest half-integer
or integer exceeds both errors in (3). The remaining issue is to
force that separation, or the signs directly, at arbitrarily large
scales using the arithmetic of the centers.
