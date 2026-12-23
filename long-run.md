# One ternary vector over a long run of depths

For integers $n\ge3$ write $a_n=\varphi(n)/2$. For a finitely
supported ternary vector $y=(y_n)_{n\ge3}$ use
$$
      F_j(y)=\sum_n y_n a_{n+j},\qquad
      W_h(y)=\sum_{j=1}^h2^{h-j}F_j(y),\qquad
      S=\sum_{n\ge1}2^{-n}\varphi(n).
$$
The support stays fixed in absolute column numbers when the
depth changes.

**Theorem.** Put $d_K=\lfloor K/(250\log_2 K)\rfloor$.
The following are equivalent.

1. $S$ is irrational.
2. At unbounded depths $K$ there are an integer
   $K/250<m\le K$ and a ternary vector $y$ with $F_0(y)$ odd
   satisfying
   $$
   \begin{aligned}
       &\operatorname{supp}y\subset [K+j+3,2(K+j)+2]
                                  &&(0\le j\le d_K),\\
       &W_K(y)\equiv2^{m-1}\pmod{2^m},\\
       &W_{K+j}(y)=2^jW_K(y)       &&(0\le j\le d_K).
   \end{aligned}                                                   \tag{1}
   $$
3. At unbounded $K$ a single $m$ in this range works in (1)
   for at least $2^{K/250}$ different vectors with odd $F_0$.

The last equality in (1) is equivalent to the $d_K$ exact
cancellations $F_{K+1}=\cdots=F_{K+d_K}=0$. It gives the
halfway residue $2^{m+j-1}$ modulo $2^{m+j}$ at every depth
in the run. The proof groups binary masks as in
[the finite tail selection](near-masks.md) and counts the
multiplicity of low matches. If many matches persist, their
binary moments give approximations with the same reduced
fraction. Their number improves the approximation enough to
bridge the gaps between the special scales used for odd pairing.

## 1. Two sizes of sampling window

Let $v$ run in increasing order through
$$
                    3^a,\quad 2\cdot3^a \qquad(a\ge1).
$$
For large $v$ set
$$
 \begin{aligned}
 H&=\begin{cases}
       \lfloor v/8\rfloor & (v=3^a),\\
       \lfloor v/56\rfloor & (v=2\cdot3^a),
      \end{cases}\\
 n&=\lceil\log_2 v\rceil,\quad
 d=\lfloor v/(240n)\rfloor,\quad r=\lfloor v/240\rfloor,\\
 C&=\lfloor v/78\rfloor,\qquad b=2v-d-C-4,\qquad D=b-v-2H .
 \end{aligned}                                                    \tag{2}
$$
Here $C<H$ and $D\ge 7v/10$ eventually. Use the $H$ endpoints
$b+i$ for $0\le i<H$. Define the backward labels
$$
         A_i(l)=\sum_{t=0}^{l-1}2^t a_{b+i-t}\pmod{2^l}
                     \qquad (1\le l\le D).
$$
For each binary mask $\epsilon$ record
$$
    \sum_i\epsilon_i A_i(r)\pmod{2^r},\qquad
    \left(\sum_i\epsilon_i a_{b+i+j}\right)_{1\le j\le d}.    \tag{3}
$$
Sums over $i$ here use $0\le i<H$. Each sum in the second
field takes at most $3v^2$ integer values since $a_j\le j/2$,
$b+H+d\le 3v$ and $H\le v/8$. The number of classes is at most
$$
             2^r(3v^2)^d\le 2^{v/80+o(v)} .
$$

By Cauchy–Schwarz at least $2^{2H-v/80-o(v)}$ ordered pairs
agree in (3). Of these at most $2^{2H-C}$ agree also in their
first $C$ individual digits. We discard such pairs at negligible
cost since $C-v/80=v/3120+O(1)$. In each remaining unordered
pair take the ternary difference $z=\epsilon-\epsilon'$ in
the orientation giving
$$
               U=\sum_i2^i z_i>0.
$$
This is possible by binary uniqueness. The least occupied
index $l$ of $z$ satisfies $l<C$. Fixing $U$ and one mask
determines the other, so any one $U$ accounts for at most
$2^H$ pairs in this orientation. There are at least
$2^{H-v/80-o(v)}$ **distinct** positive moments.
Retain one difference for each such moment.

## 2. Many persistent matches give one strong approximation

Put
$$
          s_j=\sum_{t\ge1}2^{-t}a_{j+t},\qquad
          c=b-D-1=v+2H-1,\qquad x=2^c S.
$$
Call a retained difference persistent if
$\sum_i z_i A_i(D)\equiv0\bmod 2^D$. Since
$A_i(D)\equiv 2^D s_{b+i-D}-s_{b+i}\pmod{2^D}$ and
$s_j\equiv2^{j-1}S\pmod1$ for $j\ge3$, persistence implies
$$
      \|Ux\|\le 2^{-D}\left|\sum_i z_i s_{b+i}\right|
                 \le v^2 2^{-D},                           \tag{4}
$$
using $0<s_j\le(j+2)/2$ and $H\le v/8$. The norm denotes
distance to the nearest integer.

Suppose at least $2^{H-C}$ distinct moments are persistent.
Choose integers $p_U$ realizing (4). All $p_U/U$ coincide since
$$
       |p_U U'-p_{U'}U|\le 2^{H+1}v^2 2^{-D}<1
$$
for any two such moments, by $D\ge7v/10$. Write the common
rational in reduced form $p/V$, $V>0$. The $U$ are distinct
positive multiples of $V$ below $2^H$, so $V\le 2^C$ and some
$U/V$ is at least $2^{H-C}$. Dividing its estimate (4) by
$U/V$ gives
$$
             |Vx-p|\le v^2 2^{-D-H+C}.                    \tag{5}
$$
The additional $H-C$ bits matter at the gaps from $3^a$ to
$2\cdot3^a$.

## 3. Bridging the gaps

Assume (5) holds with $1\le V\le 2^C$ at every sufficiently
large scale in our list. Primes on symbols denote data at the
next scale. Since $c'>c$ and $x'=2^{c'-c}x$, the integer
$2^{c'-c}p V'-p'V$ has magnitude at most
$$
       v^2 2^{c'-c-D-H+C+C'}
              +(v')^2 2^{-D'-H'+C'+C}.                    \tag{6}
$$
The second term tends to zero by $D'\ge7v'/10$ and $C'<H'$.
The first exponent equals
$$
       v'-2v+d+2C+4+2H'+C'-H .
$$
When $v'=2v$ the shorter window at $v'$ gives
$$
       \left(\frac4{78}+\frac4{56}-\frac18\right)v+o(v)
          =-\frac5{2184}v+o(v).
$$
When $v'=3v/2$ the exponent is
$$
       \left(-\frac12+\frac7{156}+\frac38-\frac1{56}\right)v+o(v)
          =-\frac{107}{1092}v+o(v).
$$
Thus (6) is less than one eventually. The resulting zero
determinant makes $p/(2^c V)$ eventually constant with limit
$S$, proving rationality.

Consequently, if $S$ is irrational then at unbounded $v$ fewer
than $2^{H-C}$ retained moments are persistent. At least
$2^{H-C}$ other moments remain at those scales for large $v$,
since $C-v/80$ grows linearly in $v$. Each has a first
differing precision $r<m\le D$, with
$$
              \sum_i z_i A_i(m)\equiv 2^{m-1}\pmod{2^m}.
$$

## 4. The odd pairing on the exact interval

Fix such a difference $z$, let $l,u$ be its first and last
occupied indices and put $h=u-l$. We may choose any integer
$B$ with
$$
           v-l\le B\le v-l+2h,\qquad K=b-B .
$$
Place coefficient $z_i$ at column $B+i$, giving $y$. Thus all
occupied positions lie in $[v,v+3h]$. Since $l<C$ we have
$D\le K\le v-d-4$. For every $0\le j\le d$ this gives
$K+j+3\le v$ and
$$
             v+3h\le v+3H\le 2D+2\le 2(K+j)+2 .
$$
Indeed $7H+2C+2d+6\le v$ eventually since $7/8+2/78<1$.
The support is therefore allowed at every depth in the run.

We have $a_v$ odd and $a_{v+3j}$ even for $1\le j\le h$.
In fact a multiple of three has odd normalized totient exactly
at powers of three and twice powers of three, by the totient
formula. The next such integer after $v$ is either $2v$ or
$3v/2$, and $v+3h\le11v/8<3v/2$.

Some such $B$ gives odd $F_0(y)$. This is immediate for $h=0$.
Otherwise, if all pairings were even, the normalized totients
modulo two on $[v,v+3h]$ would satisfy a recurrence of order
$h$ with both end coefficients one. Indeed the possible starts
$B+l$ range over every integer from $v$ to $v+2h$, giving every
recurrence equation on the segment. As in
[the parity argument](modular-masks.md#4-odd-parity-for-any-nonzero-mask-difference),
extend this segment to a bi-infinite solution over $\mathbb F_2$.
Its translates span a space of dimension at most $h$. Taking
a dependence among the $h+1$ translates by $0,3,\ldots,3h$
and trimming any zero ends gives a recurrence of order at
most $h$ on the progression $v+3j$, with nonzero end
coefficients. The $h$ zeros there propagate backwards to
contradict the one at $v$.

## 5. Transferring the split and counting witnesses

Choose $B,K$ giving odd pairing. Since $B+K=b$ and $m\le D\le K$,
the last $m$ terms of each occupied column give the corresponding
label $A_i(m)$. The split gives the middle congruence of (1).
Moreover,
$$
          F_{K+j}(y)=\sum_i z_i a_{b+i+j}=0
                          \qquad (1\le j\le d)
$$
by the second field of (3). The recursion
$W_{K+j}=2W_{K+j-1}+F_{K+j}$ gives the required doublings.
We have $m\ge r+1>v/240\ge K/240$. Also $d\ge d_K$ for large
$v$ since $K\le v$, $t/\log_2 t$ is increasing for $t\ge3$ and
$240\lceil\log_2 v\rceil\le250\log_2 v$ eventually.

For each of at least $2^{H-C}$ different moments choose such
a $K$. There are $O(v^2)$ possible pairs $(K,m)$. At a fixed
pair the translation $B=b-K$ is fixed, so distinct moments
give different vectors. Since
$$
             H-C\ge\left(\frac1{56}-\frac1{78}\right)v-1
                  =\frac{11}{2184}v-1,
$$
some common $K,m$ give at least $2^{K/250}$ witnesses for
large $v$. This proves the third assertion, which implies
the second.

Conversely, suppose $S$ is rational with odd denominator part
$q$. Then $q s_j$ is integral for all large $j$ and
$$
          qW_K(y)\equiv-q\sum_n y_n s_{n+K}\pmod{2^m}
                                  \qquad(m\le K).
$$
The right side is represented by an integer of size $O_q(K^2)$
for the allowed vectors, whereas the middle congruence of
(1) would force magnitude at least $2^{m-1}$ since $q$ is odd.
This is impossible eventually even for one such vector.
