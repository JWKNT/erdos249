# Growth with two or three positive positions

Let $S=\sum_{j\ge1}2^{-j}\varphi(j)$,
$a_n=\varphi(n)/2$ for $n\ge3$, and
$$
  I_K=[K+3,2K+2]\cap\mathbb Z,\qquad
  W_K(n)=\sum_{j=1}^K 2^{K-j}a_{n+j}.
$$
Fix $t\ge1$ and signs $\epsilon_1,\ldots,\epsilon_t\in\{-1,1\}$.
Let $N_\epsilon(K,m)$ count the distinct residues
$$
             W_K(p)+\sum_{j=1}^t\epsilon_j W_K(n_j)
                                      \pmod{2^m}             \tag{1}
$$
on $t+1$ distinct positions of $I_K$, with $p$ prime
$3\bmod4$ and $a_{n_j}$ all even. In particular the current
pairing is odd. The main cases take **all signs positive**,
as in the [finite coverage experiment](experiments/support/fixed_signs.md).

Write $C_*=0.8178146464008\ldots$, $J(X)=(\ln\ln\ln X)^2$.
Fix $0\le\gamma<C_*/2$ and set
$$
 \begin{aligned}
 H(X)&=\left\lceil (X\ln X)^{1/(2t)}
                          \exp(-\gamma J(X)/t)\right\rceil,\\
 r(X)&=\lceil\log_2(X\ln\ln X)\rceil,\qquad D(X)=r(X)+H(X).
 \end{aligned}
$$

**Theorem.** The series $S$ is irrational if and only if
$$
                    \limsup_{K\to\infty}
                 \frac{N_\epsilon(K,D(K))}{K}=\infty .
$$
In fact if $S$ is irrational, at unbounded scales $X$ there
are $\gg_t X/(\ln\ln X)^2$ depths $K\in[X,1.05X]$ with
$$
            N_\epsilon(K,m)\ge
            K\exp\big((C_*/2-\gamma+o(1))J(K)\big)           \tag{2}
$$
simultaneously for $D(K)\le m\le K$.

For two positive positions this uses roughly $(K\ln K)^{1/2}$
bits and for three roughly $(K\ln K)^{1/4}$, both with the
displayed saving when $\gamma>0$. The modulus in the experiment
has only $2\log_2 K$ bits. The theorem does not bridge that
gap, or imply full coverage at any precision. For four positions
with signs $+,+,-,-$ the [other growth argument](typical-four.md)
uses many fewer bits.

## 1. Two families of endpoints

Use $X$ large and abbreviate $r=r(X)$, $H=H(X)$, $D=D(X)$,
$M=2^r$, $L=\ln X$, $B=\ln L$. Write
$$
  A_i=\sum_{j=0}^{D-1}2^ja_{i-j}\bmod 2^D,\qquad
  s_i=\sum_{j\ge1}2^{-j}a_{i+j}.
$$
For all endpoints below and $X\le K\le1.05X$ we have
$i-K\in I_K$ and $W_K(i-K)\equiv A_i\bmod2^D$. In general
$$
        A_i\equiv 2^D 2^{i-D-1} S-s_i\pmod{2^D},
        \qquad 0<s_i\le(i+2)/2.                             \tag{3}
$$
If $S$ is rational with odd denominator part $q$, then $qs_i$
is integral for large $i$. At any precision $m\le K$ all
residues (1) multiplied by $q$ have representatives of size
$O_t(qK)$ from (3) at that precision. Since $q$ is invertible
this gives $N_\epsilon(K,m)=O_{t,q}(K)$.

Suppose $S$ irrational. Set $b=\lfloor2.2X\rfloor$ and
$\alpha=2^{b-D-1}S$. By the [moving-denominator argument](four-growth.md#1-a-separated-interval)
there are unbounded $X$ at which
$$
         \|u\alpha\|\ge1/(100\cdot2^H)\qquad(1\le u<2^H).   \tag{4}
$$
Indeed $H$ increases by zero or one at each step eventually
by differentiation before rounding. The same holds for $r$,
so $b-D-1$ increases by between zero and three. The determinant
bound in that argument is therefore unchanged.

Use the separated endpoints $I=[b,b+H-1]$ and the other
interval $J_0=[2.4X,2.7X]$. By the
[localized totient count](eight-split.md#3-the-number-of-available-corrections),
choose a set $\mathcal E$ of $e$ with $e,e-1\in J_0$,
all $a_e$ distinct and
$$
                 P=|\mathcal E|\ge
                (X/L)\exp((C_*+o(1))J(X)).                  \tag{5}
$$
For each $e$ the identity $A_e-2A_{e-1}=a_e\bmod2^D$
couples the two endpoints. Let $A$ denote the set of labels
on $J_0$. We split according to how many different values occur.

## 2. Many distinct labels on the second interval

Sample $K$ uniformly in the depth interval. Say a position
$i$ is marked if $i-K$ is prime $3\bmod4$. For any list of
$R\ge L$ distinct endpoints in $J_0$, the number $Z$ of marks
satisfies
$$
         \mathbb E Z\gg R/L,\qquad
         \mathbb E Z^2\ll B^2(R/L)^2 .
$$
Indeed use the prime number theorem in fixed progressions on
the individual positions and the
[prime-pair upper bound](seven.md#1-prime-endpoints-with-even-current-entries)
at each nonzero difference. Thus with probability $\gg1/B^2$
there are $\gg R/L$ marks. For any single endpoint in $I$ the
probability of an odd current entry is $O(1/L)$, since it must
be a prime power or twice a prime power.

Suppose $|A|\ge X/L^3$. Select one position per value and apply
the preceding bounds. At $\gg X/B^2$ depths a set $A'$ of
$\gg X/L^4$ distinct labels is marked. We may also require that
in each of $t$ successive equal parts of $I$ (up to rounding)
at least half the positions have even current entry. Indeed by
Markov this fails with probability $O_t(1/L)=o(B^{-2})$.

For each such depth let $U$ consist of the sums of $t$ labels,
one from the even positions of each part in order, with signs
$\epsilon_j$. We have
$$
                    |U+U+U|\gg_t H^{3t}.
$$
To see this choose three distinct even positions per part and
use each once. The signed sums of the powers $2^{i-b}$ are
different for different choices by binary uniqueness after
moving negative terms across an equality. Their differences
have magnitude below $2^H$, since the sign is fixed at each
position. Thus the leading terms in (3) are separated by
at least $M/100$ around the circle by (4). The tail terms
cost only $O_t(X)$ and $M/X\to\infty$.

Put $R_0=|A'+U|/|A'|$. The
[minimal growth argument](six.md#2-an-upper-bound-for-translates-by-kt)
gives a nonempty $E\subseteq A'$ with
$|E+U+U+U|\le R_0^3|E|$. Therefore
$$
  |A'+U|\ge |A'|^{2/3}|U+U+U|^{1/3}
          \gg_t (X/L^4)^{2/3}H^t = X^{7/6+o(1)}.
$$
All these sums already have the required parity and signs.

## 3. Repeated labels supply the prime

Now suppose $|A|<X/L^3$. Call a label frequent if at least
$\lceil L\rceil$ positions of $J_0$ have it. Delete from
$\mathcal E$ any $e$ with either $A_e$ or $A_{e-1}$ infrequent.
At most $2\lceil L\rceil|A|=o(P)$ are deleted.

Divide $I$ into two successive halves dropping the last position
in each. Divide each half further into $t$ successive parts
as equally as possible. Choose tuples $F=(f_1,\ldots,f_t)$ and
$G=(g_1,\ldots,g_t)$, one endpoint per part in the first and
second halves respectively. For every remaining $e$ record
$$
 \left(A_e+\sum_j\epsilon_j A_{f_j},\
       A_{e-1}+\sum_j\epsilon_j A_{g_j}\right).
$$
These records are all distinct. Indeed subtract twice the
second coordinate from the first as in
[the paired construction](paired-records.md#2-recovering-the-choices-at-higher-precision).
The result is
$$
    2^D\alpha\left(\sum_j \epsilon_j2^{f_j-b}
                   -\sum_j \epsilon_j2^{g_j+1-b}\right)
                    +a_e+O_t(X)\pmod{2^D}.
$$
The multiplier determines both tuples since the bit ranges
are disjoint and the sign at each bit is fixed. The difference
of two multipliers has magnitude at most $2^H-1$. As before
(4) separates distinct multipliers, and when the tuples agree
the remaining difference is exactly $a_e-a_{e'}$, determining
$e$ by (5).

Consequently one of the two rows takes at least
$\gg_t H^t\sqrt P$ distinct values. Choose one representation
per such value. Its label from $J_0$ has at least $\lceil L\rceil$
possible positions. By Section 2, with probability $\gg1/B^2$
at least one is marked. The probability of an odd current
entry among the $t$ chosen auxiliary positions is only
$O_t(1/L)$. Thus the expected number of these values realized
with the required parity is at least a constant times $B^{-2}$
times the number of chosen values. At $\gg_t X/B^2$ depths
at least half that lower bound is attained, since the count
never exceeds the number chosen. This proves (2) by
$$
           H^t\sqrt P/B^2
           \ge X\exp((C_*/2-\gamma+o(1))J(X)).
$$
In both cases distinctness passes from $D(X)$ to every higher
precision through $K$, including $D(K)$ since $D$ is eventually
nondecreasing. This completes the proof.
