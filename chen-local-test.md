# A two-site test at a nearby translate of each strict pair

The [short interval result](chen-interval.md) supplies strict
rounded pairs inside any prescribed interval of length
$H=X\exp(-c_*\ln X/\ln\ln X)+O(1)$. We use that localization
to give a finite two-site criterion with arbitrarily small error.
For instance, coefficients of magnitude at most $2G$ suffice for
error $2/G$, with any integer $G$ tending to infinity as slowly
as desired. The translated sites can have coefficients $+1,-1$
up to a common odd factor and a possible doubling of one site.

The original two sites have the exact return. We can retain it
by using a larger common odd factor of bit length $O(H)$.
This refines [the translate tests](chen-translates.md) in the
distance to search. Neither version proves that the tests succeed
at unbounded scales.

## 1. Simultaneous successes

Write $S=\sum_{i\ge1}2^{-i}\varphi(i)$, $a_i=\varphi(i)/2$
for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$,
$T_i=\sum_{j\ge0}2^{-1-j}a_{i+j}$. At each sufficiently large
integer $X$ put
$$
  H=H_X=\lfloor X\exp(-c_*\ln X/\ln\ln X)\rfloor,\quad
  b_X=\lceil 2.5X\rceil,\quad I_X=[b_X,b_X+H].
$$
Use any fixed parameters in the
[interval theorem](chen-interval.md#1-statement). Consider all
its pairs $n>v$ in $I_X$ with $4\mid n-v$, as in its construction.
In particular they have
$$
 P=P_{n-1}-P_{v-1},\qquad T=T_n-T_v,\qquad
 P+T=(2^{n-2}-2^{v-2})(S-3/4),
$$
and some integer $J$ with
$$
        2^R\mid P,\quad 2^h\mid J,\quad |T-J|\le 2^{-\beta B},
 \qquad B=\ln\ln X,\quad h=\lfloor\alpha B\rfloor,\quad
            R\asymp B^2/\ln B .                                \tag{1}
$$

**Theorem.** Suppose $S$ is irrational. At unbounded $X$ the
following assertion holds at every integer scale from $X$ through
$X+H_X$, using each scale's own parameters.

For **every** listed pair and **every** integer $2\le G\le 2^H$
there are an odd positive $k\le G$, an integer $H\le t\le9H$
and an odd integer $N$ such that
$$
                     |k2^t T-N|\le 1/(G+1).                   \tag{2}
$$
Conversely even one success per scale with any such $G$ at
unbounded scales implies irrationality. Indeed under rationality
$T=J$ eventually by [the rounded prediction](chen-rounding.md#4-what-the-rounded-integer-must-predict).
Then $k2^t T$ is an even integer.

### Proof

Fix a pair and $G$. Among the $G+1$ points
$\{l2^{8H}T\}$ on the circle, $0\le l\le G$, two have distance
at most $1/(G+1)$. Thus there are integers $1\le l\le G$ and
$N_0$ with $|l2^{8H}T-N_0|\le 1/(G+1)$.
If $2^{7H}\nmid N_0$, write $l=2^a k$, $N_0=2^d N$ with
$k,N$ odd. Then $a\le H$, $d<7H$. Dividing by $2^d$ proves
(2) with $t=8H+a-d$.

Otherwise $\|l2^H T\|\le 2^{-7H}$, where the norm is distance
to the nearest integer. Therefore at every scale where even one
pair and $G$ fail, we have
$$
 \begin{aligned}
  \|q_X2^{A_X}(S-3/4)\|&\le2^{-7H_X},\\
  q_X&=l(2^{n-b_X}-2^{v-b_X})\in[1,2^{2H_X}],\qquad
             A_X=b_X-2+H_X .                                   \tag{3}
 \end{aligned}
$$
Assume every sufficiently large interval of scales $[X,X+H_X]$
contains such a failure. Let $X<Y$ be consecutive failing scales.
Then $Y-X\le1+H_{X+1}$, $H_Y=(1+o(1))H_X$, and
$0\le A_Y-A_X\le(2.5+o(1))H_X$. These follow since the unfloored
function defining $H_X$ is increasing with derivative $o(1)$.

The approximating fractions from (3), with denominators
$q_X2^{A_X}$ and $q_Y2^{A_Y}$, must be identical. If distinct,
their distance is at least $1/(q_X q_Y 2^{A_Y})$. After multiplying
by its reciprocal the sum of the error bounds is at most
$$
        q_Y2^{A_Y-A_X-7H_X}+q_X2^{-7H_Y}=o(1).
$$
Thus the fractions on all sufficiently large failing scales
coincide. Passing to the limit gives rationality, proving the
assertion by contraposition.

## 2. Keeping the original pair

Take $G=X$ in (2) and choose any integer $0\le j<h$. With the
same $k,t,N$ for all $j$, form
$$
           M_j=1+k2^{t+j},\qquad J_j=J+2^jN.
$$
Then
$$
 |M_jT-J_j|\le 2^{-\beta B}+2^j/(X+1)=o(1),\qquad
           v_2(J_j)=j<h<R\le v_2(M_jP).
$$
Thus every early valuation can be prescribed on rounding. The
same two sites with coefficients $+M_j,-M_j$ retain the three
levels, the equality of $W=2a_i+a_{i+1}$ and the original odd
pairing, since $M_j$ is odd. Their coefficient bit length is at
most $9H+O(\log X)$. No success on this family has been proved
without the irrationality hypothesis.

## 3. Two translated sites and a finite test

Put $i=n+t$, $l=v+t$ and start with $[i]-[l]$, using
prefix and tail labels $P_{i-1},T_i$ at each $[i]$. If
$a_{i-1}-a_{l-1}$ is odd, replace the site $[z]$ whose preceding
$a_{z-1}$ is odd by $2[z-1]$ with the same sign. The two sites
stay distinct since $n-v\ge2$. In all cases the resulting row
has even prefix. It has unchanged sum of prefix and tail by
$$
           2P_{z-2}=P_{z-1}-a_{z-1},\qquad
           2T_{z-1}=T_z+a_{z-1}.
$$
Call the new tail difference $U$. The sum of its labels is
$2^t(P+T)$, so
$$
                  kU\equiv k2^t T\pmod{2}.
$$
Consequently (2) means exactly that $kU$ is within $1/(G+1)$
of an odd integer. This gives two translated sites with coefficients
of magnitude at most $2G$. At least one coefficient is odd.
The [translated-prime estimates](parity-packing.md#1-a-bound-for-a-neighborhood-of-a-binary-subspace)
give odd pairing at $\gg X/\ln X$ legal depths, by making a
chosen odd-coefficient position odd and the other position even.
The translated comparison need not satisfy the exact return.

A finite test uses only the preceding parity check and the
first
$$
                  d=\lceil\log_2(XG^2)\rceil+6
$$
terms at each resulting site. Denote the truncated difference by
$U_d$. Test
$$
             \operatorname{dist}(k U_d,2\mathbb Z+1)
                              \le \frac{3}{2(G+1)} .            \tag{4}
$$
Each omitted tail at $z$ is bounded by $(z+d+1)2^{-d-1}$
since $a_i\le i/2$. Here $z+d+1\le4X$ eventually even for
$G=2^H$, since $H=o(X)$. Thus
$$
         |k(U_d-U)|\le 6GX\,2^{-d}<1/(2(G+1)).
$$
A success in (2) therefore passes (4), and if $S$ is rational
the exact value $kU$ is eventually even, excluding (4).
The finite test is equivalent at unbounded scales even when
one fixes in advance any one listed pair and any permitted
$G$ per scale, searching over just $t$ and odd $k$. For
$G=X$ it reads $3\log_2 X+O(1)$ terms at each translated site.

## 4. Just the two original signs at a fixed tolerance

One can retain **both unit signs** at a larger fixed tolerance,
with no site adjustment. If $S$ is irrational, at unbounded
scales, for every listed pair there is a translate $H\le t\le9H$
with
$$
 n+t-1\equiv v+t-1\equiv0\bmod 4,\qquad
 \operatorname{dist}(T_{n+t}-T_{v+t},2\mathbb Z+1)\le 15/17.   \tag{5}
$$
Both individual translated prefixes are even. Indeed $a_i$
is even when $4\mid i$ and $i>4$ by multiplicativity, so
the tail difference in (5) agrees with $2^tT$ modulo two.
Under rationality the former is therefore exactly even at
all eligible translates eventually.

To prove the assertion, take the first eligible $t_0\ge H$
and then step by four. If (5) fails throughout, the centered
representatives of $2^{t-1}T$ have absolute value $<1/17$.
They multiply by 16 without reduction since $17\cdot(1/17)=1$
and the bound is strict. Thus
$$
            \|2^{t_0-1}T\|\le 2^{-8H+6}/17.
$$
This gives (3) with $l=1$ and $A_X=b_X-2+t_0-1$, a change of
at most two from its former value. The same consecutive failure
proof applies. In fact (5) and (2) hold on the same unbounded
runs of scales, allowing either failure when applying that proof.
The odd pairing follows at $\gg X/\ln X$ depths for the unit
signs. This comparison does not impose $W(n+t)=W(v+t)$.

For a finite version use $\lceil\log_2 X\rceil+8$ terms at
each site and tolerance $9/10$. The truncation error is at
most $4/256<9/10-15/17$, sufficient in both directions.

## 5. Finite checks

The [integer verifier](experiments/adjacent/returns/translated_pair.py)
uses the [five original pairs](chen-rounding.md#5-five-finite-checks)
and a test width $H=8$. For each pair and every $2\le G\le256$
it certifies (2) by bounding both omitted tails, checks (4)
and finds a depth giving odd pairing. At $G=256$ it gives the
following translates and signed coefficients, in the order
of the original table.

| $n$ | $v$ | $t$ | coefficients | $K$ |
|---:|---:|---:|:---:|---:|
| 10929739 | 10924037 | 65 | $73,-73$ | 4194310 |
| 10908057 | 10574877 | 65 | $67,-67$ | 4194342 |
| 10808366 | 10648599 | 65 | $99,-198$ | 4194307 |
| 10798791 | 10605748 | 62 | $107,-107$ | 4194307 |
| 11202904 | 11088490 | 65 | $85,-85$ | 4194343 |

The third row moves the second site back one position.
The examples concern the arithmetic of Sections 1 and 3
only. They do not require the short interval hypothesis,
the multiple-of-four gap or the asymptotic value of $H$.

The same verifier also checks two **unit-sign** examples from
the original pair $10908057,10574877$, whose gap is divisible by
four. At $t=36$ the difference exceeds $-96729$ by between
$1/9$ and $1/8$. A separate scan with test width $24000$ gives
$t=168884$. Here
$$
    \frac1{100000}<T_{11076941}-T_{10743761}-541025
                               <\frac1{96000}.
$$
The two individual translated prefix valuations are $4,2$,
and that of their difference is $2$. The rounded integer is
odd. At $K=4194318$ the current half-totients are $1720655$
and $1637360$. The signed pairing is odd as well.
These translates do not have equal $W$. The bounds come from
96 terms and the nonnegative remainder estimate of Section 3.
