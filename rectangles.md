# Repeated gaps and equal sums on translated intervals

Use $a_i=\varphi(i)/2$, $s_i=\sum_{u\ge1}2^{-u}a_{i+u}$,
$S=\sum_{j\ge1}2^{-j}\varphi(j)$ and
$$
 A_i(r)=\sum_{u=0}^{r-1}2^u a_{i-u}\pmod{2^r}.
$$
As in [the pair test](pair-split.md), let
$\ell=\lfloor\log_2 X\rfloor$, $H=\lfloor X/\sqrt\ell\rfloor$,
and let $I$ be the $H$ consecutive integers starting at $2X+3$.

A match at both $i,i+d$ and $i+t,i+t+d$ has a useful additional
test. If the later match persists for $t$ more bits, two translated
weighted sums of length $t$ must be equal **as integers**.
We show that even a single shared gap $d$ must give many such tests.
The tested intervals can be taken disjoint across the tests. The
two translates in any one test may overlap.

Here are two consequences under rationality, for every sufficiently
large $X$. In each case there is a single positive gap $d$ and
many pairs $(i,t)$ with $t>0$ and $i,i+d,i+t,i+t+d\in I$. The
positions used in the displayed identities for distinct pairs
are disjoint. In both statements the divisor $z$ can be prescribed
arbitrarily in the indicated range.

* **Ordinary labels.** Let $0<\theta<2\ln2-1$ and
  $z=(\ln X)^{\theta+o(1)}$ be a positive integer. There are at least
  $(\ln X)^{2\ln2-1-\theta-o(1)}$ pairs with
  $$
  \begin{gathered}
   z\mid d,\quad z\mid t,\quad
   z\le d,t\le X/(\ln X)^{2\ln2-1/2-\theta-o(1)},\\
   \sum_{u=1}^t 2^{t-u}a_{i+u}
   =\sum_{u=1}^t 2^{t-u}a_{i+d+u}.
   \tag{1}
  \end{gathered}
  $$
* **Four prime corners.** Put $L=\ln\ln X$ and use the odd
  integer $M$ of Section 3, with
  $\ln M=L(\ln L-\ln\ln L+O(1))$. Write $h_j$ for its binary
  digits, $0\le j\le J=\lfloor\log_2 M\rfloor$, and
  $b_i=\sum_{j=0}^J h_j a_{i+j}$. Take any $0<\theta<1$
  and odd $z=M^{\theta+o(1)}$. There are at least
  $M^{1-\theta-o(1)}$ pairs with
  $$
  \begin{gathered}
   i,i+d,i+t,i+t+d\ \text{all prime and }3\bmod4,\\
   2^k z\mid d,\quad z\mid t,\quad
   z\le d,t\le X/M^{1-\theta-o(1)},\\
   \sum_{u=1}^t 2^{t-u}b_{i+u}
   =\sum_{u=1}^t 2^{t-u}b_{i+d+u},
   \tag{2}
  \end{gathered}
  $$
  where $k=2L-O(\sqrt{L\ln L})$ is given below. The disjointness
  holds even after expanding the $b$'s.

In fact the gaps and tests are selected unconditionally, using only
$O(\ln X)$-length neighborhoods at the endpoints. Failure of any
selected identity detects a split of an explicit pair of labels
within $t$ extra bits. In particular failure at unbounded scales
would prove irrationality. The argument does not prove such failures.

## 1. Extracting a shared gap

Let $N$ positions in $I$ have at most $R$ distinct labels.
Suppose every difference between equal labels is a multiple of $b$.
Take an integer $z\ge1$ with $(z,b)=1$, and assume
$$
 D=\lceil4RzH/N\rceil\le H,\qquad
 U=\frac{bN^2}{8HRz}\ge4 .
$$
Partition $I$ into consecutive pieces of length $D$, shortening the
last if necessary. Group positions by their piece, residue modulo
$z$ and label. There are at most $2HRz/D\le N/2$ groups. By
Cauchy–Schwarz at least $N^2D/(8HRz)$ unordered pairs agree in
all three data. The positive gaps are multiples of $bz$ at most $D$,
so some $d$ occurs at least $bN^2/(8HR)$ times. On taking a single
residue class of the earlier positions modulo $z$, there are
$u\ge U$ starts $i_1<\cdots<i_u$ such that every $i_v,i_v+d$
is a match. Their labels may vary with $v$.

Use consecutive starts $i=i_v$, $i+t=i_{v+1}$. Here $z\mid t$.
At least $U/2$ such steps have $t\le4H/U$ since the steps
sum to less than $H$. If $0\le J<z$, we can keep $\gg U$ steps
such that their supports
$$
 [i+1,i+t+J]\ \cup\ [i+d+1,i+d+t+J]
$$
are disjoint across steps. Indeed first keep one parity of $v$,
so the unshifted intervals are disjoint, as are their translates.
Among any $w$ of the retained steps the $2w$ intervals have
multiplicity at most two at any point, so there are at most
$2w$ intersecting pairs. Order by left endpoints and count an
intersection at its later left endpoint. Consequently the graph
on steps with intersecting supports has a vertex of degree at most
four in every induced subgraph. Greedily selecting such a vertex
and deleting its neighbors gives a disjoint subfamily of at least
a fifth of these steps.

## 2. The transition test

For an integer $M\ge1$ with bits $h_j$, let
$$
 T_i=\sum_{j=0}^J h_j s_{i+j},\quad b_i=\sum_{j=0}^J h_j a_{i+j},
 \qquad
 C_i=\frac1M\sum_{j=1}^J\lfloor M/2^j\rfloor a_{i+j}.
$$
Only positions with $C_i\in\mathbb Z$ are used as endpoints.
The tail recurrence gives
$$
 T_i/M=s_i-C_i,\qquad 2T_i-T_{i+1}=b_{i+1}.
$$
Define corrected labels $B_i(r)=A_i(r)+C_i\bmod 2^r$.
For eligible endpoints $i,i+t$, writing
$V_i(t)=\sum_{u=1}^t2^{t-u}b_{i+u}$, we have
$$
 B_{i+t}(r+t)\equiv 2^t B_i(r)+V_i(t)/M\pmod{2^{r+t}}.
 \tag{3}
$$
Indeed $V_i(t)/M=\sum_{u=1}^t2^{t-u}a_{i+u}-2^t C_i+C_{i+t}$
is an integer and the formula follows by concatenating the
digits of $A$. Intermediate positions need not be eligible.

Use $r=\lceil\log_2(X(J+1)\sqrt\ell/M)\rceil$ in both applications.
Since $b_i=O(X(J+1))$ in the relevant range,
$|V_i(t)-V_{i+d}(t)|/M<2^{r+t}$ for large $X$. For two matches
at precision $r$ separated by $t$, formula (3) gives the exact
equivalence
$$
 B_{i+t}(r+t)=B_{i+t+d}(r+t)
 \quad\Longleftrightarrow\quad V_i(t)=V_{i+d}(t).
 \tag{4}
$$
Under rationality let $q$ be the odd part of the reduced denominator
of $S$. Then $q s_i$ is integral at all sufficiently large indices.
At each eligible endpoint, for every $r\le v\le X$,
$$
 q B_i(v)\equiv -q T_i/M\pmod{2^v},
 \qquad |q T_i/M|\ll_q X(J+1)/M=o(2^r).
$$
Hence a match at $r$ gives exact equality of the corresponding
$T$'s, and all selected identities follow. In both applications
$r+t\le X$ eventually.

For (1) take $M=1$ and $J=0$, so $B_i=A_i$ and $b_i=a_i$.
By [Section 1 of the pair test](pair-split.md#1-why-a-pair-always-exists),
$N=(1-o(1))H$ positions have labels divisible by $2^{k-1}$,
where $k=\lfloor 2L-20\sqrt{2L\ln L}\rfloor$.
Take $R=2^{r-k+1}$, $b=1$ in Section 1. The specified range
of $\theta$ ensures
$$
 U=(\ln X)^{2\ln2-1-\theta+o(1)},\quad
 D+4H/U\ll X/(\ln X)^{2\ln2-1/2-\theta-o(1)}.
$$
This proves (1).

## 3. Prime corners and a valuation constraint

With $k$ as above, put
$$
 y=\frac{L}{2000\ln L},\quad
 e_p=\left\lfloor\frac{L}{p-1}
          -20\sqrt{\frac{L\ln L}{p-1}}\right\rfloor
 \quad(3\le p\le y),\quad
 M=\prod_{5\le p\le y}p^{e_p},\quad R_3=3^{e_3},
$$
with products over primes. The estimate for $\ln M$ is the one in
[the short-block estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block)
after deleting two factors costing $O(L)$ in the logarithm.

Use primes $P\equiv3\bmod4$ in $I$ satisfying
$$
 2^{k-1}R_3 M\mid a_{P+u}
 \qquad(1\le |u|\le\lfloor L^2\rfloor).
 \tag{5}
$$
There are $N\asymp H/\ln X$ such primes for large $X$. Indeed
the prime number theorem in this fixed class gives the count
before (5), and [the prime-center estimate](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed)
applies to the shorter interval exactly as in
[Section 5 of the pair test](pair-split.md#5-two-prime-endpoints).
The argument there gives the same bound per prime $p\le y$ and
shift, and their number is $O(L^3)$. Since $J<L^2$, $C_P$ is an
integer divisible by $2^{k-1}R_3$. Moreover
$$
 B_P(r)\equiv a_P=(P-1)/2\pmod{2^{k-1}}
$$
since the preceding $k$ terms satisfy (5). Thus equal labels
require gaps divisible by $b=2^k$, without any rationality
assumption. Taking $R=2^r$, Section 1 now gives
$$
 U=M^{1-\theta+o(1)},\qquad
 D+4H/U\le X/M^{1-\theta-o(1)}.
$$
In particular $D\le H$, $U\to\infty$ and $J<z$ eventually.
This proves (2).

There is another restriction on the selected primes under
rationality. At each matched start $P$ put
$E(v)=q(s_{P+v}-s_{P+d+v})$ and $l=\lfloor L^2\rfloor$.
Then
$$
 E(v)\equiv0\pmod{R_3}\quad(0\le v\le l),\qquad
 E(-v)\equiv-qd/2^{v+1}\pmod{R_3}\quad(1\le v\le l).
$$
The first congruence starts at
$E(0)=q(C_P-C_{P+d})$ and propagates by (5).
The step from $-1$ to $0$ is $E(0)=2E(-1)+qd/2$ by primality,
and (5) permits division by two through all earlier steps.
Hence if $v_3(qd)<e_3$, each selected prime gives a jump from
the same exact preceding valuation $v_3(qd)$ to at least $e_3$,
with both bounds lasting $l$ positions. The argument does not
force the gap $d$ to have small $3$-adic valuation.
