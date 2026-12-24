# Short cycles of close tails and an exact two-position midpoint

Write
$$
 S=\sum_{n\ge1}2^{-n}\varphi(n),\qquad
 a_n=\varphi(n)/2,\quad s_i=\sum_{j\ge1}2^{-j}a_{i+j},\quad
 A_m(i)=\sum_{j=0}^{m-1}2^j a_{i-j}\pmod{2^m}.
$$
We give a sufficient condition for an exact midpoint with coefficients
$+1,-1$ at precision $O(\ln\ln X)$. It uses a graph built from
short forward sums, low bits and divisibility by powers of three. The open
question is whether its connectivity condition holds at unbounded
scales. A large average degree alone does not establish this.

## 1. A bipartite graph test

Use large integer scales $X$, the interval $I=[2.4X,2.7X]\cap\mathbb Z$
and natural logarithms. Fix
$$
 0<\alpha<b<2\ln2,\qquad A>0,\qquad C\ge0 .
$$
Set
$$
 \begin{aligned}
 L&=\ln X,\quad B=\ln L,\quad E=L^\alpha,\quad P=\lceil L^A\rceil,\\
 k&=\lfloor b\log_2 L\rfloor,\qquad
 u=\lfloor 3B/4-C\sqrt B\rfloor,\qquad
 M=\max(k+1,\,2+\lceil\log_2(16EPB)\rceil).
 \end{aligned}
$$
Group the indices into bins so that two members $i,j$ of the
same bin have
$$
             A_k(i)=A_k(j),\qquad |s_i-s_j|\le E .             \tag{1}
$$
Here is one finite prescription. Give every $i$ with $A_k(i)\ne0$
its own bin. For the rest take the first
$\lceil\log_2(8X/E)\rceil$ terms in $s_i$ and use half-open
intervals of length $E/2$ for this truncated value. The missing
tail is at most $2^{-t}(i+t+2)/2<E/4$ at that length $t$.
Only $o(X)$ indices require singleton bins by the
[common divisor estimate](pair-split.md#1-why-a-pair-always-exists)
applied to $k$ consecutive half-totients. The other indices use
$O(X/E)$ bins since $s_i\le(i+2)/2$.

Write $v(i)$ for the bin of $i$. Make a left and a right copy of
each bin. For each $i-1,i\in I$ with $3^u\mid a_i$ draw an edge
$$
                \mathrm L(v(i-1))\longleftrightarrow\mathrm R(v(i)).
$$
Call such a step **clean**. Keep distinct occurrences of edges.
Call an index $i$ **linked** if the left and right copies of
$v(i)$ are connected by a path of length at most $P$. We count
indices, so one path may link every member of a bin.

**Theorem.** Either of the following conditions suffices for the
conclusion below.

* At this scale there are consecutive linked indices $i-1,i$
  with $3^u\nmid a_i$.
* At this scale at least $\delta |I|$ indices are linked, for any
  fixed $\delta>0$ and $X$ sufficiently large depending also on
  $\delta$.

The conclusion is that two distinct members $e,f$ of a single bin
satisfy, for some $k<m\le M$,
$$
 A_m(e)-A_m(f)\equiv 2^{m-1}\pmod{2^m},\qquad
             \frac{|s_e-s_f|}{2^m}\le L^{\alpha-b}=o(1).       \tag{2}
$$
Each such pair admits $\gg X/L$ depths $K\in[X,1.05X]$ with
$e-K$ prime $3\bmod4$ and $a_{f-K}$ even, by the
[two-position sieve](pair-split.md#4-obtaining-the-odd-pairing).
Both positions lie in $[K+3,2K+2]$. Hence the current pairing
is odd and the difference of the two weighted columns reduces
to the stated midpoint since $m<K$.

If either condition holds at unbounded scales, $S$ is irrational.
Indeed if $S$ had odd denominator part $q$, then $q s_i$ would
eventually be integral since $s_i\equiv2^{i-1}S\bmod1$.
The identity $A_m(i)\equiv2^m s_{i-m}-s_i\bmod2^m$ would make
$q(s_e-s_f)$ an odd multiple of $2^{m-1}$ in (2), which is impossible.

The [unconditional close pairs](close-units.md) allow a much
smaller absolute error. The bound there on the precision for a
split under irrationality is of order $X$. Here the graph may
use many pairs while the final midpoint uses just two positions.

## 2. Why connecting the two copies matters

Assume there is no pair in (2). Then $A_M$ is constant on each
bin. Otherwise the first differing bit gives (2) by (1).
Assign to each bin $v$ a residue $Z_v=-A_M(i)$ for $i$ in the
bin and a real representative $x_v=s_i$ from any such member.
Every step satisfies
$$
 \begin{aligned}
       2 Z_{v(i-1)}-Z_{v(i)}&\equiv a_i\pmod{2^M},\\
       |2x_{v(i-1)}-x_{v(i)}-a_i|&\le 3E ,
 \end{aligned}                                                   \tag{3}
$$
by the two recurrences for $A_M$ and $s_i$.

For a linked $i$, traverse its path starting on the left and
take the alternating sum $z_i$ of the edge values $a_j$, starting
with a plus sign. The path length is odd. In (3) the interior
vertices cancel, leaving twice the value at the left end minus
the value at the right end. These are copies of the same bin.
Consequently
$$
       3^u\mid z_i,\qquad z_i\equiv -A_M(i)\pmod{2^M},
           \qquad |z_i-s_i|\le 4PE .                          \tag{4}
$$

For $h\ge1$ put
$$
               D_h(i)=\sum_{j=1}^h2^{h-j}a_{i+j}
                           =2^h s_i-s_{i+h}.
$$
If $i,i+h$ are linked and $h\le\lfloor\log_2 B\rfloor$, then
$2^h z_i-z_{i+h}-D_h(i)$ is an integer multiple of $2^M$ by
(4). Its absolute value is at most $4(2^h+1)PE<2^M$, so
$$
                      3^u\mid D_h(i).                         \tag{5}
$$
The bound uses the *real errors* in (4). The size $O(X)$ of
the tails never enters the precision. For $h=1$ this proves
the first test. More generally a unique smallest $3$-adic valuation
among the intervening entries, below $u$, contradicts (5).

## 3. Positive density of linked indices

For each fixed $h$ and any threshold $u'=u+o(\sqrt B)$ we have
$$
 \frac{\#\{i,i+h\in I:\ v_3(D_h(i))\ge u'\}}{|I|}
      \longrightarrow \pi^h,\qquad
         \pi=\Phi(C/\sqrt{3/2})<1,                            \tag{6}
$$
where $\Phi$ is the standard normal distribution function.
In particular a proportion tending to $\pi$ of the steps are
clean. A proof of (6) follows in Section 4.

If at least $\delta |I|$ indices are linked, partition $I$ into
intervals of a fixed length $H$ and a possible final piece.
Cauchy–Schwarz gives at least
$(\delta^2 H-1-o(1))|I|/2$ unordered distinct pairs of linked
indices inside the pieces. For all sufficiently large $X$ the
distances are within the range of (5). By (6) the number is at most
$$
            |I|\left(\sum_{h=1}^{H-1}\pi^h+o(1)\right).
$$
Taking $H$ sufficiently large in terms of $C,\delta$ gives a
contradiction. This proves the second test.

Under rationality there is also a conclusion **without any path
length bound**. Eventually members of each bin have equal $s_i$
because their difference times $q$ is divisible by $2^k$ and has absolute
value at most $qE<2^k$. Thus the alternating sum on any connecting
path is exactly $s_i$ and divisible by $3^u$. When $q>1$ this
rules out even one connection, since $s_i$ has reduced denominator
$q$. For $q=1$ the same counting proof using (6) shows that
only $o(X)$ indices can have connected copies.

## 4. The valuation estimate on fixed blocks

Take $i$ uniform in $I$. For fixed $h$ the vector
$$
         \left(\frac{v_3(a_{i+j})-3B/4}{\sqrt{3B/2}}\right)_{1\le j\le h}
$$
converges to independent standard normal variables. We give
details to specify the centering and joint convergence.

Use primes $r$ with $Z=\exp(B^5)<r\le y=X^{1/B^2}$ and weights
$w_r=\min(v_3(r-1),D)$ where $D=\lceil 2\log_3 B\rceil$.
Replace each valuation by $\sum_{r\mid i+j}w_r$ in this range.
The mean absolute error is $O(\ln B)$, hence $o(\sqrt B)$.
Indeed $3$ itself costs $O(1)$ in mean. For $r\le Z$ or $r>y$
the [Brun–Titchmarsh estimates](odd-valuations.md#43-a-bound-for-every-length-from-nearby-endpoints)
give $O(1+\ln\ln Z)$ and $O(1+B-\ln\ln y)$ respectively.
The same full-range estimate at level $3^a$ gives
$$
        \sum_{r\le4X:\ r\equiv1\bmod3^a}\frac1r
                       \ll (B+a)/3^a ,
$$
so truncating above $D$ costs $O((B+D)3^{-D})$.
These mean estimates use $\Pr(r\mid i+j)\ll 1/r$.

By the [Siegel–Walfisz estimate used for the common divisor](prime-collisions.md#1-a-common-divisor-on-a-short-block),
uniformly for $1\le a\le D$,
$$
        \sum_{Z<r\le y:\ r\equiv1\bmod 3^a}\frac1r
          =\frac{\ln\ln y-\ln\ln Z}{\varphi(3^a)}+O(B^{-6}).
$$
Here $3^D\le 3B^2<\sqrt{\ln Z}$ for large $X$, so the same
partial summation applies. Summing with weights $1$ and $2a-1$
respectively gives
$$
 \sum_r w_r/r=3B/4+O(\ln B),\qquad
 \sum_r w_r^2/r=3B/2+O(\ln B)
$$
over the retained primes, using
$\sum_{a\ge1}1/\varphi(3^a)=3/4$ and
$\sum_{a\ge1}(2a-1)/\varphi(3^a)=3/2$.

In a model with independent uniform residues of $i$ modulo
the retained primes, each prime hits at most one shift, with
probability $1/r$ per shift. For any fixed real vector
$(t_1,\ldots,t_h)$ the moment generating function of its linear
combination of the standardized model valuations is
$$
 \exp\left(-\frac{3B}{4\sigma}\sum_j t_j\right)
       \prod_r\left(1+\frac1r\sum_j(e^{t_j w_r/\sigma}-1)\right),
                \qquad \sigma=\sqrt{3B/2}.
$$
It tends to $\exp(\sum_j t_j^2/2)$, also locally uniformly for
complex $t_j$. Expand the logarithm to second order, using
$D/\sigma=o(1)$ and $\sum_{r>Z}r^{-2}=o(1)$.
In particular all fixed moments converge by differentiation.
For a moment of total degree $d$ in the uncentered sums, the
difference from the true interval average is
$O_{d,h}((y D)^d/X)$ since each monomial's divisibility conditions
are incompatible in both samples or specify one residue class
by CRT. This tends to zero even after multiplication by any
fixed power of $B$, so centering and scaling preserve the moment
limits. The normal law is determined by its moments, giving
joint convergence by applying the method of moments to every
linear combination. The discarded contributions are negligible
in probability by the mean bound.

The probability that two valuations in the fixed block coincide
therefore tends to zero, by continuity of the limiting differences.
Outside those ties $v_3(D_h(i))$ equals the minimum valuation,
since all the weights are units at three. The joint normal limit
now gives (6). Restricting to $i+h\in I$ costs $o(1)$.

## 5. More general walks with bounded changes in level

The same test permits a larger class of witnesses. Identify the
two copies of each bin and direct every clean edge from $v(i-1)$
to $v(i)$. On a walk count traversal along an edge as $+1$ and
against it as $-1$. Start the running level at zero. Fix an integer
$1\le R=O(B)$ and change the precision cap to
$$
         M=\max(k+1,\,2R+\lceil\log_2(16EPB)\rceil).
$$
Call an index reached if at its bin there is a closed walk of at
most $P$ edges with **nonzero final level** and with maximum level
minus minimum level at most $R$. For example the bipartite paths
above give closed walks of span one. One may also go to a closed
walk elsewhere and return on the reverse route, provided the whole
walk meets the two bounds.

Both tests of Section 1 hold for reached indices in place of
linked ones, with the first test requiring
$$
           v_3(a_i)<u'=u-1-\lfloor\log_3 R\rfloor .
$$
In the second test the threshold defining the clean edges stays
at $u$.

Indeed assume (2) fails with the new cap. For each reached $i$
take a witnessing walk, with successive levels $t_0=0,\ldots,t_l=d$
and maximum $H$. Multiply the edge equation (3) at step $j$ by
$$
       (t_j-t_{j-1})\,2^{H-\max(t_j,t_{j-1})}.
$$
The resulting sum telescopes from $2^H$ times the initial value
to $2^{H-d}$ times the final one. Write $c_i=2^H-2^{H-d}$ and
$n_i$ for the corresponding integer combination of the $a$'s.
Thus
$$
 \begin{gathered}
    0<|c_i|\le2^R,\quad 3^u\mid n_i,\quad
           n_i\equiv-c_i A_M(i)\pmod{2^M},\\
                      |c_i s_i-n_i|\le4PE\,2^R .
 \end{gathered}
$$
Here we replaced the representative of the starting bin by
$s_i$ at cost at most $E|c_i|$. The valuation $v_3(c_i)$ is
zero for odd $d$ and $1+v_3(|d|/2)$ for even $d$, by factoring
$4^j-1$ successively at powers of three. Since $|d|\le R$,
the rational $n_i/c_i$ has valuation at least $u'$.

For two reached indices $i,j=i+h$ with $1\le h\le\lfloor\log_2 B\rfloor$,
the integer
$$
                 2^h c_j n_i-c_i n_j-c_i c_j D_h(i)
$$
is zero modulo $2^M$ and its magnitude is at most
$4(2^h+1)PE\,2^{2R}<2^M$. It vanishes. Dividing by $c_i c_j$
gives $v_3(D_h(i))\ge u'$, proving the first test and allowing
the same argument as Section 3 since $\ln R=o(\sqrt B)$.
