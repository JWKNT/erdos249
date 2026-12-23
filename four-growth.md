# A four-column growth criterion at and below quadratic precision

Let $S=\sum_{n\ge1}2^{-n}\varphi(n)$ and $a_n=\varphi(n)/2$ for
$n\ge3$. Write
$$
 I_K=[K+3,2K+2]\cap\mathbb Z,\qquad
 W_K(n)=\sum_{j=1}^K 2^{K-j}a_{n+j}.
$$
Let $D_4(K,M)$ count distinct residues modulo $M$ of
$$
                 W_K(p)+W_K(u)-W_K(v)-W_K(w)
$$
on four distinct positions of $I_K$, with $p$ a prime congruent
to $3\bmod4$ and $a_u,a_v,a_w$ even. Thus the current pairing
is odd. Put
$$
 C_*=0.8178146464008\ldots,\qquad
 J(X)=(\ln\ln\ln X)^2.
$$

**Theorem.** If $S$ is rational then $D_4(K,M)\ll_S K$ for every
dyadic $M\le2^K$. If $S$ is irrational then at unbounded integer
scales $X$, there are $\gg X/(\ln\ln X)^2$ integers
$K\in[X,1.05X]$ with
$$
        D_4(K,2^{\lfloor2\log_2 K\rfloor})
           \ge K\exp\big((C_*+o(1))J(K)\big).                 \tag{1}
$$
In particular irrationality is equivalent to unbounded growth of
$D_4(K,2^{\lfloor2\log_2 K\rfloor})/K$.

More generally fix $0\le\gamma<C_*$ and set
$$
 h(X)=\left\lfloor \tfrac12(\log_2 X)e^{-\gamma J(X)}\right\rfloor,
 \qquad m(X)=\lfloor\log_2 X\rfloor+h(X).
$$
Under irrationality at unbounded scales $X$, for as many $K$ as
above and simultaneously for every dyadic $2^{m(K)}\le M\le2^K$,
$$
             D_4(K,M)\ge K\exp\big((C_*-\gamma+o(1))J(K)\big).
                                                                    \tag{2}
$$
Taking $\gamma=0$ includes (1). For $\gamma>0$ the lower precision
$m(K)$ is $(1+o(1))\log_2 K$.

In the [prime spacing criterion](four-count.md#6-a-quantitative-gain-from-separated-prime-labels)
the separated position supplies the odd entry. Here we use
a separated **even** position. A three-term representation of a
small totient supplies the odd entry, and we choose the depth
after finding many representations. This avoids any hypothesis on
the spacing of all prime labels.

## 1. A separated interval

For $i>d+2$ put
$$
 s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 A_i(d)=\sum_{j=0}^{d-1}2^j a_{i-j}\pmod{2^d}.
$$
Thus $0<s_i\le(i+2)/2$, $s_i\equiv2^{i-1}S\pmod1$, and
$$
 A_i(d)\equiv 2^d s_{i-d}-s_i\pmod{2^d}.
$$
When $d\le K$ and $i-K\in I_K$, $A_i(d)$ is the reduction of
$W_K(i-K)$. For rational $S$, if $q$ is the odd part of its
denominator, then $q s_n$ is integral for all sufficiently
large $n$. Thus $q W_K(n)\equiv-q s_{n+K}\pmod M$ on $I_K$
for large $K$ and $M\mid 2^K$. Multiplication by $q$ is bijective
and all sums have representatives $O_q(K)$ after this multiplication,
proving the rational bound.

Assume $S$ irrational. Write
$$
 d=m(X),\quad M_0=2^d,\quad b=\lfloor2.2X\rfloor,\quad
 H=\lfloor h(X)/2\rfloor,\quad N=2^H,\quad x=2^{b-d-1}S .
$$
As in [the eight-column test](eight-split.md#1-a-short-list-of-separated-labels),
at unbounded integer $X$ one has
$$
           \|j x\|\ge1/(100 N)\qquad(1\le j<N),             \tag{3}
$$
where $\|\cdot\|$ denotes distance from the nearest integer.
Indeed the smooth function defining $h$ is eventually increasing
with derivative $o(1)$, so at the next scale $H$ increases by
zero or one and $d$ by at most two. As $b$ increases by two
or three, $x'=c x$ with $c\in\{1,2,4,8\}$ and $1\le N'/N\le2$.
Violations $|jx-p|<1/(100N)$ at all large scales would give
$$
 |cpj'-p'j|<(cN'/N+N/N')/100<1.
$$
The rational numbers $p/(2^{b-d-1}j)$ would eventually agree
and converge to $S$, impossible.

At such a scale the labels $A_i(d)$ with
$b\le i<b+H$ have pairwise circular distances greater than $10X$.
Use $j=|2^{i-b}-2^{i'-b}|$ in (3) to get the lower bound
$M_0/(100N)-O(X)$, which is $\gg X2^{h(X)/2}$.
These labels and all those used below, with endpoints in
$[2.4X-1,2.7X]$, give positions in $I_K$ for **every**
$X\le K\le1.05X$. We use only $M_0$ until the last step.

## 2. Repeated representations of many distinct small values

Fix a sufficiently small absolute $\sigma>0$ as in the
[doubled-label lemma](six-count.md#1-removing-a-doubled-label-in-a-group-of-arbitrary-dyadic-order).
At each $K$ in the depth interval, let $A(K)$ be the set of
labels modulo $M_0$ of positions with even current entry.
If at every such $K$,
$$
           |A(K)-A(K)|> X\exp(\sigma(\ln X)^{1/9}),           \tag{4}
$$
then (2) follows immediately. Indeed fix a positive prime anchor
by the prime number theorem in fixed progressions and a negative
even position. Removing that even position from the difference
pool costs at most $2K$ residues and discarding zero costs at most
one. Add the two fixed terms to the remaining differences.

Otherwise fix a single $K_0$ in the interval where (4) fails.
By the [localized form of Ford's totient count](eight-split.md#3-the-number-of-available-corrections),
there is a set $\mathcal E\subset[2.4X,2.7X]$ of integer endpoints
$e$ with distinct $a_e$ and
$$
  P=|\mathcal E|\ge \frac{X}{\ln X}
               \exp\big((C_*+o(1))J(X)\big).                \tag{5}
$$
For $e\in\mathcal E$ put $R_e=A_e(d)$, $L_e=A_{e-1}(d)$.
We may require $L_e\in A(K_0)$ throughout by deleting
$O(X/\ln X)=o(P)$ endpoints. Indeed for $n>4$, $a_n$ odd
requires $n$ to be a power of a prime $3\bmod4$ or twice such
a power, by the totient formula. We still have (5). Now
$$
           R_e-2L_e\equiv a_e\pmod{M_0}.                    \tag{6}
$$

Put $B=\ln\ln X$, $t=\lceil\ln X\rceil$. For at least
$P/2$ centers $e\in\mathcal E$ we can choose $t$ pairs
$(f,g)$ from $\mathcal E$, all $2t$ partners distinct for that
center and avoiding $e,e+1$, such that
$$
           L_f+L_g=2L_e,\qquad L_f+L_g-R_e=-a_e
                                \pmod{M_0}.                \tag{7}
$$
Partners may be reused across different centers.

To see this, for each failing center choose a maximal family of
such disjoint pairs. Its partners together with $e+1$ give a list
of at most $2t+1$ blockers preventing any further pair outside
the list and the center itself. If at least $P/2$ centers fail,
form a graph on them joining two when one blocks the other.
Every induced subgraph has average degree $\le4t+2$, so there
is an independent subset of size $\gg P/t$. On it each label
occurs at most twice and the distinct labels form a set $D$
with no three distinct elements in arithmetic progression.
Consequently
$$
   |D|\gg X/(\ln X)^2,\qquad
   |D-D|\le X\exp(\sigma(\ln X)^{1/9}).
$$
This contradicts exactly the small difference set argument of the
[doubled-label lemma](six-count.md#1-removing-a-doubled-label-in-a-group-of-arbitrary-dyadic-order).
In detail, that argument embeds $D$ injectively into $[1,Q]$
with $Q=\lceil32(|D-D|/|D|)^4 |D|\rceil$, so that a progression
in the image gives one in $D$. The
[Bloom–Sisask bound](https://arxiv.org/pdf/2309.02353#page=1)
would give $|D|/Q\ll\exp(-c_0(\ln Q)^{1/9})$, impossible for
$4\sigma<c_0/2$ since $\ln Q\sim\ln X$.
This proves (7).

## 3. Choosing the depth and the parity

Choose $K$ uniformly from $[X,1.05X]\cap\mathbb Z$.
For a fixed center with its $t$ pairs, mark a pair if $f-K-1$
is prime $3\bmod4$. The mark probability is $\asymp1/\ln X$
by the prime number theorem in fixed progressions. Two different
pairs at the same center are jointly marked with probability
$O(B^2/(\ln X)^2)$ by the
[prime-pair upper sieve](seven.md#1-prime-endpoints-with-even-current-entries),
since their first partners differ. A mark has either $a_{g-K-1}$
or $a_{e-K}$ odd with joint probability $O(B^2/(\ln X)^2)$
as well. Indeed except for $O(\sqrt X\ln X)$ possible higher
powers or their doubles, the other position would be $du$ with
$d\in\{1,2\}$ and $u$ prime. The marked position is then
$du+v$ with $v=f-g$ or $f-e-1$, both nonzero. The cited
sieve is uniform for these shifts.

Let $Z_e$ count the marked pairs whose two other positions have
even current entries. The bounds give
$\mathbb E Z_e\gg1$ and $\mathbb E Z_e^2\ll B^2$,
so $\Pr(Z_e>0)\gg1/B^2$ by Cauchy–Schwarz.
The expected number of successful centers is $\gg P/B^2$.

For each separated endpoint $i$ from Section 1,
$\Pr(a_{i-K}\text{ odd})\ll1/\ln X$ by the same elementary
classification. Thus the probability that more than half of that
interval has odd current entries is $O(1/\ln X)=o(1/B^2)$.
Discarding those $K$ costs $o(P/B^2)$ in the expectation of
the center count. Since the count is bounded by $P$, at least
$\gg X/B^2$ depths have $\gg P/B^2$ successful centers and
$\ge H/2$ separated even positions.

For each such $K$ use the four positions giving
$$
                     L_f+L_g-R_e-A_i(d)=-a_e-A_i(d)
                                           \pmod{M_0}.
$$
The first position is a prime $3\bmod4$, the remaining three
have even current entries, and the positions are distinct by
the endpoint intervals and the exceptions in (7). For a fixed
$i$ the outputs are distinct over successful centers because
the $a_e$ are distinct and $0<a_e<2X$. For different $i$
they are disjoint by the $10X$ separation. We obtain
$\gg HP/B^2$ different residues, giving (2) from (5) since
$\ln B=o(J(X))$. Distinctness persists upon passing to every
higher dyadic modulus $M\le2^K$, and $m(K)\ge m(X)$.
