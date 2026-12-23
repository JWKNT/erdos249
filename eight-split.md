# Eight signed columns with only slightly more than logarithmic precision

Let $a_n=\varphi(n)/2$ for $n\ge3$ and
$$
    S=\sum_{n\ge1}2^{-n}\varphi(n),\qquad
    A_e(m)=\sum_{j=0}^{m-1}2^j a_{e-j}\pmod{2^m}.
$$
Choose $0<\gamma<0.8178146464$. At integer scale $X$ put
$$
 \begin{aligned}
   n&=\lceil\log_2 X\rceil,\qquad
   r=n+\lceil\log_2\ln\ln X\rceil,\\
   h&=\left\lceil n\exp(-\gamma(\ln\ln\ln X)^2)\right\rceil,
                 \qquad D=r+h,\qquad b=2X+3+D .
 \end{aligned}
$$
Use the disjoint endpoint intervals
$$
        I=[b,b+h-1],\qquad J=[2.4X,2.7X].
$$

**Theorem.** The series is irrational if and only if at unbounded
$X$ some $r<m\le D$ and at most **eight** distinct endpoints in
$I\cup J$ with coefficients $y_e=\pm1$ give
$$
                \sum_e y_e A_e(m)\equiv2^{m-1}\pmod{2^m}.     \tag{1}
$$
There can be equally many terms of both signs, with either
at most four terms in $J$ alone, two in $I$ alone, or two terms
in $I$ and six in $J$. One can require the current pairing to be odd at a common
depth $K\in[0.97X,X]$ on the original columns $e-K$.

Here $2^m/X\to\infty$ but $m=(1+o(1))\log_2 X$. Compared
with [two columns at variable precision](pair-split.md), the
number of extra bits to check drops from almost linear in $X$
to $o(\log X)$. The [eleven-column test](eleven-test.md)
instead prescribes the modulus exactly at each depth.

## 1. A short list of separated labels

Write $s_j=\sum_{v\ge1}2^{-v}a_{j+v}$. Then
$$
  0<s_j\le(j+2)/2,\qquad s_j\equiv 2^{j-1}S\pmod1,\qquad
  A_e(d)\equiv 2^d s_{e-d}-s_e\pmod{2^d}.                    \tag{2}
$$
If $S$ is rational with odd denominator part $q$, then $qs_j$
is integral for all large $j$. Multiplying (1) by $q$ and using
(2) would force $2^{m-1}=O_q(X)$, impossible. This proves one
direction.

If $S$ is irrational there are unbounded scales where, for
**every** distinct $i,j\in I$,
$$
                   |A_i(D)-A_j(D)|_{2^D}>10X,              \tag{3}
$$
with $|x|_M$ denoting distance to $M\mathbb Z$. Indeed set
$\alpha_X=2^{2X+2}S$ and $N=2^h$. At unbounded scales
$$
           \|u\alpha_X\|_{\mathbb R/\mathbb Z}\ge1/(20N)
                              \qquad(1\le u<N).
$$
Otherwise choose violations $|u\alpha_X-p|<1/(20N)$ at every
large scale. At the next scale $\alpha'=4\alpha_X$ and
$1/2\le N'/N\le2$ eventually. The latter follows since the
ceiling in $n$ increases by at most one and the smooth factor
multiplying $n$ decreases with derivative of magnitude
$o(1/n)$. Thus
$$
                |4p u'-p'u|<(4N'/N+N/N')/20<1 .
$$
The fractions $p/(2^{2X+2}u)$ are eventually constant with
limit $S$. This contradiction proves the simultaneous bound.
Use $u=|2^{i-b}-2^{j-b}|$ in (2). The lower bound on the
distance is $2^r/20-O(X)>10X$ eventually.

## 2. Representing the doubled label at both precisions

A signed relation which vanishes modulo $2^r$ and fails modulo
$2^D$ gives (1) at the first differing bit. We may therefore
assume that every balanced relation on at most four distinct
endpoints in $J$ which holds at precision $r$ holds also at $D$.
In particular equal labels stay equal.

Call a position $u\in J$ usable if, even after excluding it
and any ten other positions, one can find two distinct remaining
positions $v,w\in J$ with
$$
          2A_u(d)=A_v(d)+A_w(d)\pmod{2^d}
                              \qquad(d=r,D).                \tag{4}
$$
**All but $O(X/(\ln X)^2)$ positions are usable.** Any label
at precision $r$ occurring at least thirteen times already works.
For the others let $B$ be the set of distinct labels of unusable
positions and choose one such position per label.

Suppose $|B|\ge X/(\ln X)^2$. Then $B$ has more than
$X^{3/2}$ ordered progressions $a-t,a,a+t$ of distinct residues
modulo $M=2^r$. For clarity, embed the representatives in
$[0,M)$ into a prime field of order $P\in(2M,4M)$. Sample
$b_0+jv$, $1\le j\le l=\lfloor X^{1/8}\rfloor$, with
$b_0$ uniform and $v$ uniform nonzero in the field. A fraction
$\gg |B|/P$ have density of marks at least $|B|/(2P)$.
This exceeds the bound for progression-free sets of indices
from [Bloom and Sisask, Theorem 1](https://arxiv.org/pdf/2309.02353#page=1).
Each progression found on the marked indices gives an integer
progression in the representatives, since $P>2M$.
Each ordered triple arises at most $l^2$ times by fixing its
outer indices. The resulting $\gg P|B|/l^2$ triples suffice.

Call a difference $t$ popular if it has at least ten ordered
representations as a difference of two distinct labels in $B$.
All other differences together contribute at most $9M$
progressions, since their first two entries determine the third.
For a progression with popular difference, take an additional
pair of labels with that difference avoiding the three displayed
labels. Each forbidden label excludes at most two pairs.
The two representations of $t$ on the progression now each agree
with the additional pair at both precisions, by the four-term
assumption. Subtracting proves (4) on the three displayed positions.

For a fixed middle label, ten excluded positions can destroy at
most twenty such ordered progressions, because each of their
labels fixes the other outer label. Thus unusability allows
at most $20|B|$ progressions with popular difference, a contradiction.
This proves the assertion on positions since each label in $B$
has at most twelve copies.

## 3. The number of available corrections

The number of distinct values $a_e$ with $e,e-1\in J$ is at least
$$
   \frac X{\ln X}
   \exp\left((C+o(1))(\ln\ln\ln X)^2\right),\qquad
                     C=0.8178146464008\ldots .             \tag{5}
$$
Here is how to localize [Ford's Theorem 1](https://www.ford126.web.illinois.edu/wwwpapers/totients.pdf#page=2).
Let $V(u)$ count positive values of $\varphi$ up to $u$,
$L=\ln\ln X$ and $Y=X/L^2$. By that theorem,
$V(Y/L)=o(V(Y))$ and $V(Y)$ is of the size in (5) at the
displayed precision. For every totient $v\in(Y/L,Y]$ choose
$m_0$ with $\varphi(m_0)=v$. Then
$$
                 X/L^3<m_0\ll X/L.
$$
In fact $m_0/\varphi(m_0)\ll\ln\ln(3m_0)$ by the
[Mertens product bound](carry-density.md#2-an-exponential-sum-over-primes)
through $\ln m_0$ and the bounded contribution from larger
prime divisors. This first gives $m_0<X^2$ and then the stated
bound. Pick an integer $d_0\ll L^3$ with
$e=d_0 m_0\in[2.45X,2.65X]$. The totient formula gives
$\varphi(e)=j v$ for an integer $1\le j\le d_0$. Each resulting
value can therefore arise from at most $O(L^3)$ different $v$.
The polynomial losses in $L$ are absorbed by the $o(1)$ in (5).

Discard values whose chosen $e-1$ is unusable, and take one
endpoint per remaining value. The resulting set $P_0$ still
satisfies (5) by Section 2. At both precisions
$$
                    a_e\equiv A_e(d)-2A_{e-1}(d)\pmod{2^d}.
$$
By (4) we can represent this integer with three distinct terms,
with signs $+,-,-$, simultaneously at $r,D$. For any two distinct
$e,f\in P_0$ we can make their representations disjoint. Reserve
$e,f$ first and choose the two pairs in (4) successively.

## 4. Collision at the shorter precision

At a scale satisfying (3) consider the residues
$$
                   A_i(r)+a_e\pmod{2^r}
                        \qquad(i\in I,\ e\in P_0).
$$
There are more pairs than residues since
$$
 \frac{h|P_0|}{2^r}\gg
      \frac{\exp((C-\gamma+o(1))(\ln\ln\ln X)^2)}{\ln\ln X}
                  \longrightarrow\infty .
$$
Two pairs $(i,e),(j,f)$ which collide must have $i\ne j$,
since the $a_e$ are distinct and smaller than $2^r$.
At precision $D$ their difference is nonzero by (3), since
$|a_e-a_f|<2X$. If $e=f$, the two endpoints in $I$ alone
give (1). Otherwise the disjoint representations in Section 3
give eight distinct terms, four of each sign. The first
differing bit in either case proves (1).

Finally, for each integer $K\in[0.97X,X]$ all selected columns
$e-K$ lie in $[K+3,2K+2]$. Their length-$K$ weighted sums agree
with $A_e(m)$ modulo $2^m$. As in
[the fixed-support sieve](dilated-split.md#4-adjacent-depths-with-exactly-the-same-vector),
at $\gg X/\ln X$ such depths the first selected column is prime
congruent to three modulo four and every other current normalized
totient is even. This gives the required odd pairing.

The argument unconditionally gives a choice of a low-precision
collision, or detects a four-term split while trying to make the
replacements. It remains to prove a split at unbounded scales
without the hypothesis on $S$.
