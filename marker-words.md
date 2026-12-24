# Recovering a word of prime divisibilities beyond both blocks

The [one-prime comparison](prime-from-block.md) inserts a prime
after two finite sums. Here each of $h$ consecutive later integers
has its own prime and we can prescribe the $h$ divisibilities
independently. **If the totient series is rational, the first
$h+O(\ln\ln X)$ bits of one earlier fractional part must recover
the entire word.** A positive fraction of all words use the same
recovery rule, gap, levels and short interval of centers.

The proof keeps the individual Euler products of the later terms.
Using only a common approximation for their weighted sum would
lose much of the precision.

## 1. Statement

Write
$$
 S=\sum_{n\ge1}2^{-n}\varphi(n),\qquad a_n=\varphi(n)/2,\qquad
 s_n=\sum_{l\ge1}2^{-l}a_{n+l},\qquad
 P_2=0,\quad P_n=2P_{n-1}+a_n\quad(n\ge3).
$$
Fix $0<\epsilon<1$ and use the constants of
[the tuned cluster construction](tuned-clusters.md#2-the-candidates-and-their-intended-first-levels)
for $r=2$, decreasing $c>0$ if necessary. Put
$$
 L=\ln X,\quad G=\ln L,\quad T=c\sqrt L,\quad
 M_0=\lfloor(2-\epsilon)G\rfloor,\qquad
 J=\lfloor 8T/\ln2\rfloor .
$$
The candidates are $N_i=U(Qt+h_i)$ for fixed
$h_1<\cdots<h_k<Q$ and $U\asymp G$, where $U$ is a multiple of
$Q\operatorname{lcm}(1,\ldots,\lfloor(\ln G)/2\rfloor)$. Write
$g_i=N_k-N_i=U(h_k-h_i)$. Section 2 specifies the delay
$A=\log_2 X-M_0-O_k(G)$, the length $h=J-O_k(G)$ and distinct
primes $p_1,\ldots,p_h$, all independent of the word.

For every sufficiently large $X$, all $2^h$ words occur as
$$
 \omega_l=\mathbf1_{p_l\mid N_k+A+l},\qquad 1\le l\le h.       \tag{1}
$$
For $\gg_k 2^h$ words we can fix the same indices $2\le i<j\le k$,
the same interval of length $X^{1/4}$ for $N_k$ in $[2.4X,2.7X]$
and the same levels $m_i,m_j$. For each retained word there are
$X^{1/4-o(1)}$ disjoint pairs with these data. With
$e=N_i-1$, $f=N_j-1$ they satisfy
$$
 \begin{aligned}
 \varphi(N_i)&=\varphi(N_j),&
 |s_{N_i}-s_{N_j}|&\ll Xe^{-2T},\\
 m_i&=1+v_2(P_e),&m_j&=1+v_2(P_f),\\
 (2-\epsilon)G&<m_i<m_j<2G,& f-e&\asymp G .
 \end{aligned}                                                   \tag{2}
$$
The gap is eventually divisible by each fixed positive integer.
No $p_l$ divides any integer from $N_i$ through $N_j+A$.
Across the sample, divisibility by every prime through $L^{.56}$
is fixed at each corresponding position in these blocks.

At $\gg X/L$ common depths $K\in[X,1.03X]$ we can keep
$\gg_k 2^h/L$ words per depth and $X^{1/4-o(1)}$ pairs per
such word with $a_{e-K}$ odd and $a_{f-K}$ even. Thus the signed
pair has odd current pairing. Its prefix difference has first
split $m_i$ at depth $K$ and $m_i+1$ at depth $K+1$. Both the
prefix difference and the real tail difference double exactly.

For the retained pairs define
$$
 V_A=\sum_{l=1}^{A+1}2^{-l}(a_{e+l}-a_{f+l}),\qquad
 u=\{-V_A/2^{M_0}\},\qquad u_J=2^{-J}\lfloor2^J u\rfloor ,
$$
where braces mean fractional part. If $S$ is rational, then
eventually the nearest point modulo one to $u_J$ among the
$2^h$ numbers in (6) below gives exactly $\omega$. The rule
uses the common data and $u_J$, with no individual center as
input. In particular the retained words must give disjoint
sets of $J$-bit values, even at a common depth.

## 2. The primes and their positions

Use $J_0$ from [the avoidance lemma](avoidance-transfer.md#1-setting-and-conclusion)
and take $C_0=100+J_0$. Set
$$
 \begin{aligned}
 A&=U\left\lfloor\frac{\log_2 X-M_0-C_0\log_2 L}{U}\right\rfloor,
 & B&=\frac X{2^{A+M_0}},\\
 h&=J-g_1-U-\lceil(C_0+5)\log_2 L\rceil .
 \end{aligned}                                                   \tag{3}
$$
Thus $L\le A\le2L$ eventually, $L^{C_0}\le B<2^U L^{C_0}$
and $h\sim J$. In particular $l+g_i\le J$ for every marker and
every index $i$.

First run [Sections 2–5 of the construction](tuned-clusters.md#2-the-candidates-and-their-intended-first-levels)
with $G=\ln L$, the delay (3) and a common target for all sites.
Use the present $J$ in place of $\lceil6T\rceil$ throughout.
This still gives $O_k(T)$ forward arguments and
$2^{-J}\le2e^{-8T}$. The omitted primes above $L^{.56}$ in
the tuning step still number $O_k(T)$, and the number of extra
roots per prime in the avoidance lemma is at most $24kT$.
Its constant $c$ can be chosen for this bound. All other
cutoffs, including $Y=e^{8T}$, stay fixed as in that proof.

Keep the original modulus $W$ and residue $t_0$ as a starting
point. For each delayed argument $N_i+A+l$, $1\le l\le J$,
write $F_{i,l}$ for its planned product of $1-1/p$ over prime
divisors through $Y$, before the markers. These numbers are
determined by the progression and the avoidance conditions.
They agree at any coincident arguments. By Mertens' theorem
$1\ge F_{i,l}\gg 1/\ln Y\gg 1/T$.

For $1\le l\le h$ choose distinct primes with
$$
 w_l\le p_l\le (1+1/(100h))w_l,\qquad
 w_l=B F_{k,l}(1+1/h)^l,                                      \tag{4}
$$
omitting divisors of $W$ and of every conductor on the list
$\mathcal D$ of the avoidance lemma. Indeed
$L^{C_0-1}\le w_l\le 3B$ eventually, so the interval contains
$[w_l,w_l+w_l^{.95}]$. By
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
at modulus four this gives $\gg w_l^{.95}/\ln w_l$ primes after
removing prime powers. By [the conductor count](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
there are $O_k(L^{.30J_0+1})$ excluded primes, including the
previous choices, since each listed conductor has $O(L)$ prime
factors and $\ln W=O_k(L^{.64})$. This proves availability
even when the intervals overlap. Each $p_l$ exceeds $L^3$
and lies below $Y$ for large $X$.

## 3. Realizing the words

For every word use the same enlarged modulus
$W'=W\prod_{l\le h}p_l$. Keep $t\equiv t_0\bmod W$ and impose
$$
 N_k+A+l\equiv
 \begin{cases}
 0 &\text{if }\omega_l=1,\\
 \lceil L^2\rceil &\text{if }\omega_l=0
 \end{cases}
 \pmod{p_l}.
$$
Each condition selects one class since $p_l>UQ$. All original
and delayed arguments and candidates differ from this position
by $O_k(L)$. Thus the only possible hit is the designated integer,
and it lies strictly beyond both comparison blocks. Also
$f_i=(Q/h_i)t+1$ is a unit modulo $p_l$ since $N_i=Uh_i f_i$.

We have $\ln W'=\ln W+O_k(T\ln L)=O_k(L^{.64})$. Adding the
primes changes neither the gcd of any listed conductor with
$(Q/h_i)W$ nor the prescribed exceptional signs. The
[avoidance lemma](avoidance-transfer.md) applies to the new
progression, removing the marker primes from its sieve and keeping
the other exclusions. Indeed at each remaining model prime the
change of parameter is invertible, so the local counts stay
unchanged. Consequently the lower bound $\gg\mathcal N$ in
that lemma is uniform in the word with the same
$x=\lceil2.45X/(UQW')\rceil$, $\mu$ and
$$
 \mathcal N=\mu \left(\frac{W'}{\varphi(W')}\right)^k x/L^k
          =X^{1-o(1)} .
$$
This proves existence for every word. Distinct words use distinct
parameters $t$ by (1), and groups for distinct $t$ are disjoint
since $h_k<Q$.

The original forward products through $Y$ are unchanged. At the
delayed arguments the product $F_{i,l}$ changes precisely when
$l=g_i+b$ with $1\le b\le h$ and $\omega_b=1$. In that case
it becomes $F_{k,b}(1-1/p_b)$. In particular each marker occurs
in every delayed list, with its full shift $g_i+b$.

## 4. Common data and odd pairing

Partition the range of $N_k$ into $O(X^{3/4})$ intervals of
length at most $X^{1/4}$. For each word the number of parameters
in any one interval is $\ll \mathcal N X^{-3/4}$. This is
[the short interval upper bound for one marker](prime-from-block.md#3-one-common-interval-and-one-common-pair-of-indices)
with $W'$ in place of $pW$. In detail, the progression parameter
ranges over an interval of length at most $X^{1/4}/(UQW')+1
\ll x X^{-3/4}$. The [upper sieve](avoidance-transfer.md#5-bounded-valuations)
with step one contributes in proportion to that length, with
rounding error $O(X^{.034})$ by complete periods on any interval.
This is negligible compared with
$\mathcal N X^{-3/4}=X^{1/4-o(1)}$.

Hence $\gg X^{3/4}$ intervals per word contain
$\gg \mathcal N X^{-3/4}$ parameters. Counting incidences gives
one interval good for $\gg 2^h$ words. In this interval each
parameter has at least two prime forms with indices other than
1. Choose two and pigeonhole on their indices and levels, first
within each word and then across the words. There are boundedly
many possibilities by [equation (7) of the construction](tuned-clusters.md#2-the-candidates-and-their-intended-first-levels)
and the bounded valuations of the rough forms. This gives (2)
by the original argument, since the markers leave the first
set of forward products intact. The divisibility assertion
through $L^{.56}$ follows from the common class modulo $W$,
which contains the primorial through that cutoff.

For each pair the [prime translate sieve](pair-split.md#4-obtaining-the-odd-pairing)
gives $\gg X/L$ depths as stated, with $e-K$ prime $3\bmod4$
and $a_{f-K}$ even. Within each word retain depths supporting
at least a sufficiently small constant times
$\mathcal N X^{-3/4}/L$ such pairs. There are $\gg X/L$ of them
by counting incidences and using the interval upper bound.
Counting again across words gives $\gg X/L$ depths supporting
$\gg 2^h/L$ words each. At the current positions $e-K,f-K$
the sums $W_K(n)=\sum_{b=1}^K2^{K-b}a_{n+b}$ agree with
$P_e,P_f$ modulo $2^K$, respectively. Since $m_i<m_j<K$,
the first split is at $m_i$. Extending by one term doubles
their difference exactly
because $a_{e+1}=a_{f+1}$. The same equality gives
$s_{e+1}-s_{f+1}=2(s_e-s_f)$.

## 5. Recovering every bit

Let $Z_0$ be the left endpoint of the common interval for $N_k$.
Set
$$
 \begin{aligned}
 C&=\frac{Z_0}{4\cdot2^{A+M_0}},&
 R&=C\sum_{l=1}^J2^{-l}(F_{i,l}-F_{j,l}),\\
 D&=C(2^{-g_j}-2^{-g_i}),&
 \lambda_l&=D\,2^{-l} F_{k,l}/p_l\qquad (1\le l\le h).
 \end{aligned}                                                   \tag{5}
$$
The recovery rule takes the nearest point modulo one among
$$
             R+\sum_{l=1}^h\eta_l\lambda_l,
                    \qquad \eta\in\{0,1\}^h.                   \tag{6}
$$
All these numbers are determined before reading $u_J$.

First, they are separated modulo one by
$\gg 2^{-h-g_j}$. Indeed $C/B=Z_0/(4X)\in[.60,.675]$ and
$2^{-g_j}-2^{-g_i}\ge 2^{-g_j-1}$. Equation (4) gives
$$
 \lambda_l\gg 2^{-l-g_j},\qquad
 \frac{\lambda_{l+1}}{\lambda_l}
   \le\frac{1+1/(100h)}{2(1+1/h)}
   \le \frac{1-1/(3h)}2 .
$$
At the first differing bit $l$, the absolute difference is at
least $\lambda_l-\sum_{b>l}\lambda_b\ge 2^{l-h}\lambda_l$ by the
finite geometric series. The total span is at most
$D/B\le .675\cdot 2^{-g_j}$. Thus even after subtracting $R$
and multiplying by $2^{g_j}$ the points have spacing
$\gg 2^{-h}$ on the circle.

Suppose now that $S$ is rational with odd denominator part $q$.
The gap $f-e$ is a multiple of $U$, so $q\mid 2^{f-e}-1$
eventually. Since $s_v\equiv 2^{v-1}S\bmod1$ for $v\ge3$,
the difference $s_{e-M_0}-s_{f-M_0}$ is then integral. Both
$P_e$ and $P_f$ are divisible by $2^{M_0}$ by (2), so
$P_v+s_v=2^{M_0}(P_{v-M_0}+s_{v-M_0})$ gives
$(s_e-s_f)/2^{M_0}\in\mathbb Z$. Subtracting the two finite
sums leaves the exact congruence
$$
 u\equiv 2^{-A-1-M_0}(s_{N_i+A}-s_{N_j+A})\pmod1 .              \tag{7}
$$

Expand the tails on the right through $J$ terms. In
$a_n=(n/2)\prod_{p\mid n}(1-1/p)$ replace $n/2$ by $Z_0/2$
and use the product through $Y$ from Section 3. Here
$|n-Z_0|\le X^{1/4}+O_k(L)$, and the omitted
prime factors change each product by $O(L/Y)$ since each
argument has $O(L)$ prime factors. The geometric remainder in
each tail is $O(X2^{-J})$. The unchanged products give $R$.
At marker $l$ the earlier tail loses a term proportional to
$2^{-g_i-l}$ and the later one loses a term proportional to
$2^{-g_j-l}$. Their signed difference adds $\lambda_l$ if the
bit is one. Writing $\|\cdot\|$ for distance to the nearest
integer, (7) and truncation to $J$ bits give
$$
 \left\|u_J-R-\sum_{l=1}^h\omega_l\lambda_l\right\|
 \ll_k B(X^{-3/4}+L/Y+2^{-J})+2^{-J}
 \ll_k BL\,2^{-J}.                                             \tag{8}
$$
Here $2^J\le Y$ and $J=O(\sqrt L)$. Relative to the separation
in (6) the last bound tends to zero, since (3) gives
$$
                BL\,2^{h+g_j-J}\le L^{-4}=o(1).
$$
This proves unique recovery using $J=h+O_k(\ln\ln X)$ bits.

A single incorrect word on each of an unbounded sequence of
scales would prove irrationality. The construction controls
small prime divisibility inside the two finite blocks and keeps
all marker primes out of them. It leaves open whether their
other prime factors can make (8) hold for every pair.
