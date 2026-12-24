# Choosing the two sides at a center divisible by a high power of two

Use the notation of [dyadic splits](dyadic-splits.md),
$$
 a_n=\varphi(n)/2,\quad f(n)=\varphi(n)/n,\quad
 P_n=\sum_{j=3}^n2^{n-j}a_j,\quad s_n=\sum_{i\ge1}2^{-i}a_{n+i}.
$$
Here we let the center have a rough odd cofactor. This gives room to
separate all three valuations and prescribe two different error sizes.

## 1. Statement

Fix $\eta>0$. For sufficiently small $\gamma>0$ depending on $\eta$,
put $L=\ln X$, $T=\lfloor\gamma\sqrt L\rfloor$. Choose any three
integers $t_0,k_0,r_0\in[T/4,3T/4]$. Choose independently two signs
$\sigma_0,\sigma_1$ and two numbers $\lambda_0,\lambda_1\in[1/2,1]$.
At every sufficiently large $X$ there are at least $X^{1-\eta}$
centers $N\in[2.47X,2.50X]$ such that
$$
 \begin{gathered}
 v_2(N)=k_0+2,\quad p\mid N,\ p\text{ odd prime}\ \Longrightarrow\ p>e^{5T},
 \\
 t=v_2(P_{N-1})=t_0+O(\ln L),\quad
 k=v_2(a_N)=k_0+O(\ln L),\quad
 r=v_2(a_{N+1})=r_0+O(\ln L),\\
 \frac{s_{N+i}-s_{N+i-1}}N
     =\sigma_i e^{-\lambda_i T}+O(e^{-2T})\qquad(i=0,1).
 \end{gathered}                                                     \tag{1}
$$
The three valuation errors are nonnegative and the estimates are
uniform in the choices.

For instance, take $t_0,k_0,r_0$ near $3T/4,T/2,T/4$, respectively.
The two exact first midpoint bits are then $m_0=k+1$ and $m_1=r+1$.
Indeed
$$
 P_N-P_{N-1}=P_{N-1}+a_N,\qquad
 P_{N+1}-P_N=2P_{N-1}+a_N+a_{N+1}.
$$
Choosing $\lambda_0=1,\lambda_1=1/2$ puts the smaller absolute error
on the higher bit. Every strict ordering of $t,k,r$ is possible.
If $k_0$ is smallest by $\gg T$, both pairs have the same bit $k+1$.
At $\gg X/\ln X$ common depths $K\in[X,1.05X]$ both unit differences
have odd current pairing. Take $N-K$ prime $11\bmod20$ as in the
[adjacent criterion](adjacent-criterion.md#1-a-common-depth-and-a-single-real-phase).
The predecessor is divisible by ten and the successor by four.
All three positions are in $[K+3,2K+2]$.

This leaves the ratio of the absolute error to the midpoint modulus
large. It does not prove irrationality or settle the ordering at a
pure power of two.

## 2. Controlling the real errors

Write $M=N+1$, $V_j=2s_j/j$, and $e_i=\sigma_i e^{-\lambda_i T}$.
Since
$$
 V_N=(1+1/N)(f(M)+V_M)/2,\qquad
 \frac{s_N-s_{N-1}}N=\frac{V_N-f(N)}4,\qquad
 \frac{s_{N+1}-s_N}N=\frac{V_N-(1+1/N)f(M)}2,
$$
we aim for $f(N)=1/2$ and
$$
 f(M)=A=\tfrac12+4e_0-2e_1,\qquad V_M=B=\tfrac12+4e_0+2e_1              \tag{2}
$$
up to $O(e^{-2T})$. We use the prime adjustments of
[small tail pairs, Section 6](small-tail-pairs.md#6-adjusting-the-difference-at-one-shift)
with an extra restriction on how many factors we use.

Prescribe $N=2^v\bmod 2^{v+1}$ with $v=k_0+2$. In the next steps
we prescribe $N$ modulo odd primes. Compute $f$ by using only assigned
factors, and approximate $V_M$ by $\sum_{j=1}^J2^{-j} f(M+j)$.
Use $J=\lceil20\ln L\rceil$ at first. Set
$$
 P=L^{1/50},\quad Z=L^{2/5},\quad z=L^{4/5},\quad
 H=\lceil8T\rceil,\qquad Y=e^{5T}.
$$

* Force $3,5\mid M$. At every prime $7\le p\le P$, avoid
  $M=0,1,2,-1,-2,-3\bmod p$. Thus no odd factor has been assigned
  to $N$ or $N-1$, and $f(M)=8/15$. The current sum for $V_M$ lies
  between $1/2+1/24$ and $2/3$. Indeed its first three terms are
  $1/4,1/4,1/24$ and parity gives the upper bound.
* Lower $f(M)$ to $A+1/Z$ and the sum to $B+1/Z$, using hits at
  $M$ and $M+1$ respectively, from the primes in $(P,Z]$.
  The first summand of the sum is initially $1/4$, and must end
  at least $1/12-o(1)$. Thus the total required negative logarithmic
  change of the two factors is at most
  $\ln(16/15)+\ln 3+o(1)$. The primes in $(P,Z/4]$ offer
  $\ln 20+o(1)$ by Mertens' theorem. Apply them successively to each
  target, stopping before overshooting, to remaining log demand
  at most $2/P$. Repeat for each target in its own interval
  $(Z/4,Z/2]$ or $(Z/2,Z]$. Each offers $\gg1/\ln Z$ by the prime
  number theorem. Both target errors are now nonnegative and $O(1/Z)$.
  Here and below hits at one argument avoid all other arguments
  in $N-1,\ldots,M+J$, since the prime exceeds the span.
  Choose every unused prime through $L^{3/5}$ above $P$ to avoid
  the whole list.
* Extend $J$ to $H$. This changes the sum by $O(2^{-20\ln L})$.
  Both targets in (2) still require a positive decrease of order
  $1/Z$. Use separate intervals $(z/4,z/2]$ and
  $(z/2,z]$ to reduce both log demands to at most $10/z$.
  Each range offers $\gg1/\ln z$ and exceeds the new span.
  Every unused prime between $L^{3/5}$ and $z$ avoids the extended
  list. Only $O(z/Z)=O(L^{2/5})$ primes are used for hits here,
  since every hit costs at least $1/z$ in logarithm.

For each residual log demand $u>e^{-2T}$, take $w=32/u$ and
32 fresh primes congruent to three modulo four in
$$
                [w+w/\ln w,\ w+2w/\ln w].
$$
By the prime number theorem with logarithmic saving in a fixed
progression there are $\gg w/(\ln w)^2$ choices, more than the
$O(T)$ needed in the process. They exceed $z$ and are below $e^{3T}$.
Assign these primes to the respective argument. The total log change
is at most $u$ and leaves demand $O(u/\ln w)$, since
$-\ln(1-1/p)=1/p+O(1/p^2)$. Thus $O(T/\ln\ln L)=o(T)$ iterations
suffice, as $\ln w\gg\ln L$. The log modulus added is $o(T^2)$.
Stop when each remaining demand is at most $e^{-2T}$.

Let $d_i$ be the product of all odd primes so far assigned to $N+i$,
$i=\pm1$. Then $d_{-1}=1$ and
$$
       v_2(\varphi(d_i))=O(L^{2/5}\ln L)+o(T)=o(T).
$$
Indeed each prime in the final adjustment contributes exactly one.
No odd prime has been assigned to $N$.

## 3. Balancing the valuations

Set $J_*=\lceil4\log_2 L\rceil$ and $b_{-1}=t_0$, $b_1=r_0$.
For each $i=\pm1$ assign two further distinct primes to $N+i$.
First choose $p_i$ with
$$
             v_2(p_i-1)=b_i-v_2(\varphi(d_i)).
$$
Next choose $q_i=3\bmod4$ so that, on putting $D_i=d_i p_i q_i$,
$$
                    i/D_i=-1\ \text{or}\ -3\bmod 2^{J_*}.        \tag{3}
$$
One of the two targets gives the required class modulo four, and
then the full odd class of $q_i$ is determined. In particular
$v_2(\varphi(D_i))=b_i+1$. The purpose of (3) is to prevent a
tiny cofactor from losing a counting factor in Section 5.

For every $2\le j\le T+1$ impose a separate prime divisor
$u_j=1\bmod 2^{T+1}$ of $N-j$. All these auxiliary primes can
be taken distinct in $(2^{40T},2^{40T+1}]$. Each prescription
is one odd class modulo a power of two at most $2^{T+1}$, so
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4)
gives exponentially many choices as in
[the neighboring divisor construction](long-prime-word.md#2-a-sample-with-independently-chosen-neighboring-divisors).
These primes exceed $Y$ and hit no unintended arguments in the lists.
They force $2^T\mid P_{N-2}$ by multiplicativity.

Write $Q$ for the product of all imposed odd primes times $2^{v+1}$.
All conditions so far specify one residue class $N\bmod Q$, with
$$
                   \ln Q\le (40\ln 2+o(1))T^2.
$$
In particular take $\gamma$ small enough that $Q\le X^{\min(\eta/2,1/1000)}$.
At every remaining prime $z<p\le Y$ impose avoidance of all arguments
$N-1,N,\ldots,N+1+H$. Denote the set of these primes by $\mathcal R$.
The real estimates (2) now hold to $O(e^{-2T})$ for every survivor.
Indeed primes above $Y$ cost $O(L/Y)$ per Euler product by counting
prime factors. The error in replacing $V_M$ by the finite sum is
$O(1/X+2^{-H})$. This also gives the assertion about $f(N)$.

## 4. A counting estimate with the same avoidance density

Put $h=H+3$ and $\pi=\prod_{p\in\mathcal R}(1-h/p)=X^{-o(1)}$
by Mertens' theorem and $z\gg H$. On any interval of length $U$
in an integer variable, impose one residue modulo $A$ coprime
to $\prod_{p\in\mathcal R}p$, and avoid any $h$ classes at each
$p\in\mathcal R$. The count is uniformly
$$
                 (1+o(1))\pi U/A+O(X^{1/1000}).                \tag{4}
$$
Indeed the Bonferroni argument of
[small tail pairs, Section 3](small-tail-pairs.md#3-a-prime-in-a-class-with-many-further-exclusions)
works here with uniform residues on all classes. For clarity,
group the primes into the bands $(Y^{2^{-j-1}},Y^{2^{-j}}]$.
For the number $C_j$ of forbidden hits in a band, use
$$
 U_j=\sum_{l=0}^{b}(-1)^l\binom{C_j}l,\qquad E_j=\binom{C_j}{b+1},
$$
where $b$ is even, a sufficiently large constant times $h$ up to
rounding. The product $\prod U_j$ bounds the survival indicator
above, and subtracting $\sum_j E_j\prod_{i\ne j}U_i$ bounds it below.
For independent uniform residues the mean hit count in a band is
$O(h)$, while survival has probability at least $e^{-O(h)}$.
Thus $\mathbb E E_j\le (O(h))^{b+1}/(b+1)!$ is smaller than
$e^{-h}$ times that probability. Both product bounds have mean
$(1+o(1))\pi$ since the number of bands is $O(\ln L)$.

Each expansion uses squarefree products $d\le Y^{2(b+1)}$
of the primes, each with $h^{\omega(d)}$ possible residue patterns.
Every corresponding count costs at most one rounding error.
Since $p>z>h$, the total error is $O((1+\ln L)Y^{4(b+1)})$,
at most $X^{1/1000}$ by further decreasing $\gamma$.
This proves (4). Applied to $N$ it gives $\asymp X\pi/Q$ survivors.

## 5. Limiting the remaining valuations

For each $i=-1,0,1$ we bound
$$
                    \sum_{\substack{s\mid N+i\\s\nmid Q}}
                               v_2(s-1)                         \tag{5}
$$
over prime divisors $s$. On a fixed positive fraction of the
survivors all three sums are $O(\ln L)$.

First let $Y<s\le X^{1/100}$, $s\nmid Q$. Adding $s\mid N+i$
in (4) costs a factor $1/s$ in the main term. The total rounding
cost after weighting by $v_2(s-1)$ is $O(L X^{11/1000})$, negligible.
Moreover
$$
                     \sum_{s\le X}\frac{v_2(s-1)}s\ll\ln L.
$$
Indeed sum over divisibility by $2^j$ for $j\ge1$. Up to $2^{2j}$
use all integers $1\bmod 2^j$ greater than one, contributing
$O(j/2^j)$. Above this use Brun–Titchmarsh and partial summation,
giving $O((\ln L)/2^j)$. Thus the smaller primes in (5) have total
mean $O(\ln L)$ and Markov's inequality suffices for them.

For $s>X^{1/100}$, the number of factors of each argument is bounded.
We show that $s=1\bmod 2^{J_*}$ occurs for only $o(X\pi/Q)$ survivors.
Put $N+i=ms$ and forget primality. We need only consider $m\le
3X^{99/100}$, coprime to every prime of $\mathcal R$, since $N+i$
itself was sieved. Let $a$ be the specified class of $N$ modulo $Q$.

For $i=\pm1$, any admissible $m$ has $\gcd(m,Q)=D_i$ since
$s>Q$ and $\gcd(a+i,Q)=D_i$. The congruence $ms=a+i\bmod Q$
fixes $s$ in a single class modulo $Q/D_i$. Since $v>J_*$,
the condition on $s$ requires $m=i\bmod2^{J_*}$. Consequently
$m=D_i u$ with $u=-1$ or $-3\bmod 2^{J_*}$ by (3). For either class,
$$
           \sum_{\substack{u\le3X\\u\text{ in the class}}}\frac1u
                                      \ll L/2^{J_*}
$$
by the harmonic sum, including its first term. For each fixed $m$,
all exclusions transfer to exactly $h$ forbidden classes for $s$
at each prime in $\mathcal R$, since $m$ is a unit there.
Applying (4) with interval length $O(X/m)$ and summing bounds the
exceptional count by
$$
             O\left(\frac{\pi X}{Q}\frac{L}{2^{J_*}}
                          +X^{991/1000}\right)=o(X\pi/Q).
$$

For $i=0$ we have $\gcd(m,Q)=2^v$. The class for $s$ modulo
$Q/2^v$ includes only a parity condition at two, so prescribing
$s=1\bmod2^{J_*}$ increases the modulus by $2^{J_*-1}$.
Summing (4) over $m=2^v u$ gives the same estimate with an
unrestricted harmonic sum for $u$.

This proves the assertion on (5). At the retained centers,
$v_2(a_{N-1})$ and $v_2(a_{N+1})$ equal $t_0$ and $r_0$ plus
their respective sums (5). Powers beyond the first of an odd
prime cost no extra valuation. Likewise $v_2(a_N)$ equals
$v-2=k_0$ plus (5) at zero. Finally $v_2(a_{N-1})<T$ and
$2^T\mid P_{N-2}$, so the recurrence gives
$t=v_2(a_{N-1})$. The count $\gg X\pi/Q$ is at least $X^{1-\eta}$
for large $X$, proving (1).

## 6. Refinement to a joint normal law

Use the notation of Sections 1–5 and sample $N$
uniformly from **all** survivors of Section 4. With $B_0=\ln L$,
$$
 \frac{(t-t_0,k-k_0,r-r_0)-B_0(1,1,1)}{\sqrt{3B_0}}
      \ \Longrightarrow\ \mathcal N(0,I_3).                     \tag{6}
$$
Here $I_3$ denotes the identity matrix. In particular one can arrange
any fixed ordering with the two successive valuation spacings between
$\epsilon\sqrt{B_0}$ and $2\epsilon\sqrt{B_0}$, for arbitrarily
small fixed $\epsilon>0$, even starting with $t_0=k_0=r_0$.
The count still exceeds $X^{1-\eta}$ and the real prescriptions
are unchanged. By a diagonal choice one can make all three pairwise
spacings $o(\sqrt{B_0})$ while keeping them divergent.

### Large prime factors

We strengthen Section 5 to $J'=\lceil4\log_2 B_0\rceil$ in place
of $J_*$. Condition (3) persists at this lower precision.
We use twice the following elementary upper sieve fact. Forbidding
one residue at each prime $p$ in any subset $\mathcal S$ of
$(z,Z']$, we may take an upper bound by a linear combination of
congruence indicators, with mean at most
$$
                  2\prod_{p\in\mathcal S}(1-1/p)
$$
and sum of absolute coefficients at most $(Z')^{C}$ for an absolute
constant $C$. Use the same bands as in Section 4 with $Z'$ instead of
$Y$, and in band $j\ge0$ use just the upper Bonferroni polynomial
to even order $b_j$ just above $C_1(j+1)$. The mean hit count is
$O(1)$ and the survival probability bounded below absolutely.
The relative excess is at most $2^{-j-3}$ by taking $C_1$ large.
The product of the polynomials has one indicator per squarefree
product at most $(Z')^{\sum_j 2^{-j} b_j}$, proving the assertion.

First, in counting $s>X^{1/100}$ for each fixed $m$, impose also
$s\ne0\bmod p$ for $Y<p\le X^\delta$, $p\nmid Q$, taking
$0<\delta<1/100$ small enough that $C\delta<1/1000$.
This is valid before dropping primality. These new primes are
disjoint from all the moduli in the count for $s$. Multiplying
the upper bound in Section 4 by this extra nonnegative upper
polynomial gains a factor
$$
                  \ll \ln Y/L\ll T/L
$$
in the main bound by Mertens' theorem. Omitting the primes of $Q$
above $Y$ costs a factor $1+o(1)$ since their number is $O(L)$.
The rounding error per $m$ is now $O(X^{2/1000})$.

Second, in the harmonic sum for $i=\pm1$ retain that $u=m/D_i$
is coprime to the primes of $\mathcal R$. The sum is now
$$
      \ll 2^{-J'}\big(T+L\ln z/\ln Y\big).                     \tag{7}
$$
Indeed up to $Y^{C+2}$ the progression $-1$ or $-3\bmod 2^{J'}$
alone gives $O(T/2^{J'})$, including the first term. On each
dyadic interval above this cutoff apply the one-residue upper
bound with $Z'=Y$, $\mathcal S=\mathcal R$. Its mean is
$O(\ln z/\ln Y)$ by Mertens, since among the primes in $(z,Y]$
only the $O(T)$ final adjustment primes can be absent.
The per-interval count has rounding error at most $Y^C$.
After weighting by reciprocals these errors sum to $O(Y^{-2})$.

Together the estimates give an exceptional proportion
$$
             \ll 2^{-J'}(T^2/L+\ln z)+o(1)=o(1).
$$
The case $i=0$ works as in Section 5 if one also retains
the roughness of $u=m/2^v$. Its unrestricted sum through
$Y^{C+2}$ is $O(T)$ and thereafter the rough sum is
$O(L\ln z/\ln Y)$ by the same upper bound. The saving $2^{1-J'}$
comes from the modulus for $s$.
Hence with probability tending to one the large primes contribute
$O(J')=o(\sqrt{B_0})$ to each sum (5).

### Smaller prime factors

Put $Z'=X^{1/B_0}$. Between $Z'$ and $X^{1/100}$ the sums (5)
have mean $O(\ln B_0)$ by (4) and Brun–Titchmarsh as in Section 5.
More explicitly, for $2^{2j}\le Z'$ the reciprocal sum over primes
$s=1\bmod2^j$ in this interval is $O((1+\ln B_0)/2^j)$, and
the remaining $j$ give a negligible total by Section 5.

For $Y<s\le Z'$, $s\nmid Q$, compare to independent choices over
primes $s$. Each such prime selects at most one of the three
indices $i$, choosing each with probability $1/s$ and none with
the remaining probability. Give its selected coordinate weight
$w_s=v_2(s-1)$. This is the exact uniform residue model since
the three offsets are distinct modulo $s$. All joint moments of
any fixed degree $d$ of the three sums in the actual sample differ
from the model by $o(B_0^{-A})$ for every fixed $A>0$.
Indeed in a compatible monomial the hit primes specify one
additional class modulo their product, and incompatible monomials
vanish in both models. In (4) the relative error on the main term
is $O(e^{-h/2})$ by its proof. Summing the rounding errors after
normalizing by the survivor count costs
$$
           O_d((L Z')^d X^{1/1000}Q/(X\pi))\ll X^{-1+2/1000+o(1)}.
$$
The model moments grow only polynomially in $B_0$, as follows
also from the estimates below.

For each fixed positive integer $d$, partial summation gives
$$
  \sum_{\substack{Y<s\le Z'\\ s\nmid Q}}\frac{w_s^d}{s}
   =\left(\sum_{j\ge1}\frac{j^d-(j-1)^d}{2^{j-1}}\right)
       \ln\frac{\ln Z'}{\ln Y}+O_d(1)                            \tag{8}
$$
over primes. Indeed for $j\le\lceil4\log_2 B_0\rceil$ use the
Siegel–Walfisz theorem for the class $1\bmod2^j$, whose modulus
is at most $2B_0^4<\ln Y$. On dyadic intervals above $Y$ its
logarithmic savings make the total error negligible. Larger $j$
are negligible by the bounds in Section 5 weighted by
$O_d(j^{d-1})$. Removing divisors of $Q$ costs $O_d(L^{d+1}/Y)$.

The first two coefficients in parentheses are two and six, and
$\ln(\ln Z'/\ln Y)=B_0/2-\ln B_0+O(1)$. Each coordinate therefore
has model mean $B_0+O(\ln B_0)$ and variance $3B_0+O(\ln B_0)$.
The cross covariances are $O(\sum_{s>Y}w_s^2/s^2)=o(1)$.
For any fixed linear combination of the coordinates its cumulant
of order $d\ge3$ is $O_d(B_0)$ with constant depending on the
combination. Indeed cumulants add over independent primes, and
each summand is bounded by a constant times $w_s^d/s$ by the
moment formula for cumulants. After the normalization in (6)
these higher cumulants tend to zero, so all moments converge to
the corresponding normal moments. Moment transfer and determinacy
of the normal law prove joint convergence for the smaller primes.
The other primes are negligible in probability as shown above.
Finally $v_2(a_{N-1})<T$ with probability tending to one, so the
replacement by $t$ is valid, proving (6).

## 7. Which side gets the higher precision?

Take $t_0=k_0=r_0$. Write $m_i=1+v_2(P_{N+i}-P_{N+i-1})$,
$D_i'=s_{N+i}-s_{N+i-1}$ and $E_i=|D_i'|/2^{m_i}$.
Sample the survivors as in Section 6. Regardless of the two real
prescriptions, the following three cases each have limiting probability
$1/3$.

| Smallest valuation | Left bit $m_0$ | Right bit $m_1$ |
|---|---|---|
| $t$ | $t+1$ | $t+2$ |
| $k$ | $k+1$ | $k+1$ |
| $r$ | $1+\min(t,k)$ | $r+1$ |

Here we discard gaps of at most one among the three valuations,
whose probability tends to zero by (6). The entries follow from the
two prefix formulas of Section 1. In particular on a set of limiting
probability $1/3$ the left bit exceeds the right by a gap tending
to infinity in probability.

With equal prescribed magnitudes $\lambda_0=\lambda_1$ we obtain
$$
 \frac{\log_2(E_1/E_0)}{\sqrt{3B_0}}
 \ \Longrightarrow\ (\min(Z_t,Z_k)-Z_r)_+ ,
$$
where the $Z$'s are independent standard normal variables and
$x_+=\max(0,x)$. Indeed the absolute errors agree up to a
relative $o(1)$, so the numerator is $m_0-m_1+o(1)$. In the first
row $E_1/E_0\to1/2$, in the second it tends to one, and in the
third it tends to infinity in probability. These frequencies
describe the specific construction of Sections 2–4. They give
no prediction for the [forty pure powers](dyadic-splits.md#checking-both-sides).
