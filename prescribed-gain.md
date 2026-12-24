# Prescribing both midpoint levels in advance

In [the simultaneous real approximation](both-sides.md) the
lower bit $m$ can depend on which two forms are prime. Here
we set it in advance. It can be much smaller than the gain,
or much larger. The two ingredients are a choice of extra
prime factors made **after** the gaps have been sampled and
a way to control a multiplier and its totient ratio at once.

## 1. Statement

Write
$$
 a_n=\varphi(n)/2,\qquad P_n=\sum_{i=3}^n 2^{n-i}a_i,\qquad
 s_n=\sum_{l\ge1}2^{-l}a_{n+l},\qquad D_n=s_n-s_{n-1}.
$$
There are absolute $k,C$ such that for each $\eta>0$ there
is a $c>0$ with the following property. At every sufficiently
large $X$ put $L=\ln X$ and take **any integers**
$$
 L^{1/5}\le H\le c\sqrt L,\qquad C\ln H\le m\le H,\qquad
                        1\le G\le H .
$$
Choose either parity and any $x_0,x_1\in[-1/8,1/8]$. There
are at least $X\exp(-O_k(H^2+\sqrt L))\ge X^{1-\eta}$
centers $n\in[X,8kX]$ of that parity with $a_{n+1}\gg n$ and
$$
 \begin{gathered}
 v_2(P_{n-1})\ge m+G,\qquad
 v_2(a_n)=v_2(a_{n+1})=v_2(P_n)=v_2(P_n-P_{n-1})=m-1,\\
 v_2(a_n+a_{n+1})=v_2(P_{n+1}-P_n)=m+G-1,\\
             |D_{n+i}/a_{n+1}-x_i|<e^{-2H}\quad(i=0,1).
 \end{gathered}                                                  \tag{1}
$$
One pair of prime forms supplies all the centers counted here.
If $n=u p$ and $n+1=w p'$ for that pair of prime hits, then
$$
                 \ln(uw)\ll_k H(1+\ln\ln H).                   \tag{2}
$$
The numbers $u,w$ are fixed over the sample.

By the [depth count](both-sides.md#1-result) at each of
$\gg X/\ln X$ common depths we have $X^{1-\eta}$ disjoint
triples with odd pairing for both adjacent differences.
This uses (1) with $\eta/2$ and decreases $c$ if needed.
For $H=\lfloor c\sqrt L\rfloor$ we can take
$m=\lceil C\ln H\rceil,\ G=H$ and $x_i=\pm e^{-H}$ with
independent signs. The two neighboring half-totients can
then each have only $O(\ln\ln X)$ factors of two while
their sum gains $\gg\sqrt{\ln X}$ more.

## 2. Prime choices before sampling the gaps

Use the notation and [initial data of the two-error proof](both-sides.md#3-initial-data-and-uniformity)
with the same fixed cutoff $P$, conductor reserve, fixed
cover of the target square and
$$
  R=1-2x_0+x_1,\quad S_0=1+2x_1,\quad f(d)=\varphi(d)/d.
$$
Here $H$ is the real precision parameter. The constant in the
progression estimate called $H$ there stays fixed at $1000k^2$.
Write $\nu=v_2$. For $e=(i,j)$, $i<j$, put
$$
 \rho=\prod_{p\le k}(1-1/p),\quad
 (c_-,c_+)=
 \begin{cases}
 (1,\rho)&\text{for odd centers},\\
 (\rho,1)&\text{for even centers},
 \end{cases}
 \qquad U_e=\frac{c_- f(A_e)}{c_+ f(B_e)} .
$$

Use [the product approximation](both-sides.md#2-approximating-a-real-product-with-a-bounded-cost-in-bits)
with $H$ in place of its $G$, now cycling only the primes
$3\bmod4$ among the $\binom k2+k$ lists. The same proof
works by the progression estimate there at modulus four.
It costs $O_k(\ln H)$ factors per list. Indeed the initial
part is bounded independently of $H$, and the logarithms
thereafter grow at least geometrically up to $O(H)$. Each
prime contributes one factor of two to its totient. Avoid
the conductor reserve as in that proof, with the same
$o(\ln L)$ loss in the logarithm of the reserved product.

For each pair use one list for the [real adjustment of the pair factors](both-sides.md#4-tuning-the-ratios-and-preserving-the-gain),
with error $O(e^{-3H})$. The intermediate $\nu(U_e)$ is
$O_k(\ln H)$. In the two correcting prime classes there
choose $l,l'>0$ with $\nu(U_e)+l-l'=0$ and $\min(l,l')=1$.
Use the actual $G$ in the congruences and primes exceeding
$e^{4H}$ of log size $O_k(H)$. Thus
$$
      U_e=R+O(e^{-3H}),\qquad U_e\equiv -1+2^G\pmod{2^{G+1}},
      \qquad \nu(f(A_e)),\nu(f(B_e))=O_k(\ln H).                \tag{3}
$$
Throughout, when specifying an odd class at a power of two
of log size $O_k(H)$, we may use a dyadic interval of log
size $O_k(H)$ above $e^{4H}$ with modulus below the tenth
root of the interval length. This gives exponentially many
choices in $H$ by
[Chen, Gupta and Li, Corollary 1.5](https://arxiv.org/pdf/2507.08296v2#page=4).
We always avoid previous prime choices and the remaining
conductor reserve.

### Primes whose extra copies are optional

Fix a sufficiently large absolute constant $D$, specified
by the bounds below. Let $b$ be the least integer with
$Z=2^b-1\ge D\ln H$. At each pair $e$ and for $0\le j<b$
take two more fresh primes $r_{e,j},r'_{e,j}$ with
$$
       f(r_{e,j})\equiv f(r'_{e,j})\equiv 2^{2^j}
                     \pmod {2^{2^j+G+1}} .                     \tag{4}
$$
Both primes contribute exactly $2^j$ factors of two through
their totients. Force each to divide the corresponding gap
exactly once, using the same offset classes modulo the
prime squares as for $A_e,B_e$. These primes are initially
in neither product. Later we can put $r_{e,j}$ in $A_e$ and
$r'_{e,j}$ in $B_e$ together, by adding one more copy to
the respective multipliers. Each such choice increases both
valuations on the right of (3) by $2^j$, leaves the unit
congruence unchanged, and costs $O(e^{-4H})$ in the real
ratio. Over the $O_k(1+\ln\ln H)$ pairs of primes the real
cost is $o(e^{-3H})$.

These new classes and all the earlier offset conditions
give an offset modulus $M_0$ with
$$
               H\ll_k \ln M_0\ll_k H(1+\ln\ln H).             \tag{5}
$$
The upper constant here may be taken independent of the
fixed $D$ for sufficiently large $X$ since $D\ln H=o(H)$
and $b=\log_2\ln H+O_D(1)$.

## 3. Valuations of the random gap factors

Put $T_0=M_0^2,\ U=M_0^3$. Choose each offset $h_i$
independently in its class in $[2iU,(2i+1)U)$.
For $g_e=h_j-h_i$ we may require, simultaneously,
$$
             \sum_{\substack{p\mid g_e\\p\nmid M_0}}\nu(p-1)
                         \le C_1(k)\ln H.                       \tag{6}
$$
We give the proof since a bound by the logarithm of the gap
would lose too much here.

For primes $p\le T_0$ outside $M_0$ the probability of
dividing the gap is at most $1/p+1/T_0\le2/p$. Thus the
expected sum for these primes is
$$
  \le 2\sum_{a\ge1}\sum_{\substack{p\le T_0\\p\equiv1\bmod2^a}}1/p
      \ll\sum_{a\ge1}2^{-a}(1+\ln\ln T_0)\ll_k\ln H
$$
by the [harmonic progression bound](crt-density.md#3-uniform-control-of-the-other-prime-factors).
For the remaining primes we lose probability $o(1)$ by
requiring $\nu(p-1)<a_0=\lceil4\log_2 H\rceil$ whenever
$p>T_0$ divides the gap. Indeed put
$$
   d=(g_e,M_0),\qquad M'=M_0/d,\qquad u'=g_e/d .
$$
Here $d$ is fixed and $u'$ is a fixed unit class modulo $M'$,
with $u'\le3k M'T_0$. For each possible value of $u'$ its
probability is at most $1/T_0$ by fixing $h_i$. In a bad
factorization $u'=j'p$ we have $j'\le3kM'$. For each such
$j'$ coprime to $M'$, the prime $p$ is prescribed modulo
$M'$ and is $1\bmod 2^{a_0}$. The lcm is $\gg_k M'2^{a_0}$
since $\nu(M_0)=k+1$. The probability of any bad factorization
is therefore
$$
 \ll_k \frac1{T_0}\sum_{j'\le3kM'}
       \left(\frac{T_0}{j'2^{a_0}}+1\right)
 \ll_k (1+\ln M_0)2^{-a_0}+M_0/T_0=o(1).
$$
At most one prime above $T_0$ divides $g_e$ since
$T_0^2>3kU$ eventually. Markov's inequality and the union
bound prove (6) with failure probability below $1/10$
for a fixed $C_1(k)$ independent of $D$.

Also require all the [gap and collision restrictions](both-sides.md#4-tuning-the-ratios-and-preserving-the-gain)
there, using forward parameter $T=3c\sqrt L$ for
$J=\lceil10T\rceil,\ Y=e^{10T}$. These hold together
with (6) for some choice of offsets. Indeed the probability
cost outside $M_0$ can be made below $1/10$ by the same
calculation, since $J=O(H^{5/2})$, $U=M_0^3$ and (5)
still give
$$
             \sqrt{U(J+1)}\ln^2(U(J+1))/T_0=o(1).
$$
The conductor exclusions have failure probability $o(1)$
as before.

## 4. Equalizing the valuation shifts

Before choosing the extra copies in (4), write
$$
    w_e=\nu(\varphi(g_e))-\nu(c_- f(A_e))=2Z+w'_e .
$$
The $2Z$ accounts for the primes of (4), all of which
already divide $g_e$. The contribution to $w'_e$ from
the initial data is fixed, from (3) it is $O_k(\ln H)$,
and from all other primes it is $O_k(\ln H)$ by (6).
Thus $\max w'_e-\min w'_e\le D\ln H$ on choosing the
absolute $D$ sufficiently large. The constants giving
this bound were independent of $D$.

Let $w_*=\min_e w_e$. At each pair choose the primes to
activate in (4) by the binary expansion of $w_e-w_*\in[0,Z]$.
Specifically, put both primes into their respective products
at each digit one. This gives exactly
$$
        \nu(\varphi(g_e))-\nu(c_- f(A_e))=w_*
                           \quad\text{for every pair}.         \tag{7}
$$
The updated products still satisfy (3), by (4). In particular
$|w_*|\ll_k\ln H$.

Use the [multiplier rules](extra-bits.md#3-which-factors-survive-division-by-the-gap)
with the retained small prime parts and all incident gap
factors above $P$. At the primes in (4) that were left out
of the products, division by the gap removes the prime on
both sides. At an activated prime it survives on just the
chosen side. Thus the gcd and totient identities of those
rules continue to hold.

Use the individual real adjustment from
[Section 4 of the two-error proof](both-sides.md#4-tuning-the-ratios-and-preserving-the-gain)
with the lists of Section 2. To ensure the multiplier exceeds
its offset use a private prime $3\bmod4$ between
$\max(3kU,e^{4H})$ and twice this bound before that adjustment.
The resulting multipliers $d_i'$ satisfy
$$
 \begin{aligned}
       \ln d_i'&\ll_k H(1+\ln\ln H),&
           |\nu(f(d_i'))|&\ll_k\ln H,\\
       f(d_i')&=\beta'(1+O(e^{-3H})),&
           \nu(d_i')&=\nu(h_i)=:e_i\le k .
 \end{aligned}                                                   \tag{8}
$$
For the valuation, each incident gap contributes $O_k(\ln H)$
by (3), (4) and (6). Extra copies of odd primes add nothing,
and each of the $O_k(\ln H)$ new individual primes contributes
one. All the square-root and reciprocal bounds on the lists
continue to hold since the additional primes of (4) exceed
$e^{4H}$ and the lists for the individual factors avoid the
gap primes.

## 5. A simultaneous adjustment by private primes

Set
$$
              E=k+1,\qquad V=m+w_*,\qquad N=E+G+1 .
$$
We will arrange
$$
    h_i-d_i\equiv2^E\pmod{2^N},\qquad
          f(d_i)/2^{V-E}\equiv1\pmod {2^{G+1}}.               \tag{9}
$$
All rational congruences use 2-adic units after division
by the displayed powers. The point of the simultaneous
adjustment is that it works even for $V$ much smaller than $G$.

Fix $i$. First adjoin one private prime $3$ or $5\bmod8$
to $d_i'$, denoting the product by $d$, so that
$$
            D_i=(h_i-2^E)/d\equiv3\pmod4 .
$$
This is possible since $\nu(h_i-2^E)=e_i$. Let
$b_i=\nu(f(d)),\ u_i=f(d)/2^{b_i}$ and
$l=V-E-b_i-1$. By (7)–(8) choose the absolute lower
bound $C$ on $m/\ln H$ so that $l\ge2$ at every vertex.
Also $l=O_k(H)$.

We want the next two primes $r,r'$ to have product
$D_i$ to high binary precision. Formally taking
$r=1+2^l y,\ r'=D_i/r$ gives
$$
 2^{-l-1} f(r) f(r')
      =\frac{y((D_i-1)/2-2^{l-1}y)}{(1+2^l y)D_i}
      =F_i(y),                                                  \tag{10}
$$
where on formal arguments $f(r)$ means $1-1/r$.
There is an odd $y$ with $F_i(y)\equiv u_i^{-1}\bmod 2^{G+1}$.
Indeed after clearing the odd denominator, the polynomial
equation reduces to $y=1$ modulo two with odd derivative.
At each lift one of the two possible digits works, by direct
expansion.

Take distinct fresh private primes in the classes
$$
            r\equiv1+2^l y,\qquad
            r'\equiv D_i/(1+2^l y)\pmod{2^{N+l+2}}
$$
using Section 2. In this step it suffices to exclude prime
divisors of earlier data and the conductor reserve. The primes
need not exceed the offsets. Their valuations $\nu(r-1)=l$,
$\nu(r'-1)=1$ show that the precision in (10) survives the
division by $2^{l+1}$. With $d_i=d r r'$ this proves both
congruences in (9), keeping (8)'s real estimate. All three
extra primes exceed $e^{4H}$.

Take $t\equiv0\bmod 2^N$ in addition to the odd classes.
Then the coefficients of the candidate forms satisfy
$$
 C_i(t)=\varphi(d_i)((t+h_i)/d_i-1)=f(d_i)(t+h_i-d_i),
           \qquad C_i(t)/2^V\equiv1\pmod {2^{G+1}} .
$$
At prime hits the two totients are
$C_i(t)c_- f(A_e)/\varphi(g_e)$ and
$C_j(t)c_+ f(B_e)/\varphi(g_e)$. By (7) the first has
valuation $V-w_*=m$, and the ratio is $-1+2^G\bmod2^{G+1}$
by (3). This gives the desired two individual valuations and
the exact gain in the sum. It also gives the real ratio
$a_n/a_{n+1}=R+O(e^{-3H})$ for $t\ge X$, since the two
$f(d_i)$ agree up to that relative error and the affine
factor differs from one by $X^{-1+o(1)}$.

## 6. The prime sample and real tails

Finish as in [the selection of prime hits](both-sides.md#5-selecting-the-prime-hits).
We detail the size changes to that proof.

* The second fixed cutoff there still works. Besides the lists
  and random gaps, all new primes above the original fixed
  cutoff are $\ge e^{4H}$ and number $O_k(H)$ or fewer.
  Their total reciprocal square-root sum is $o(1)$.
  The hypotheses on the first and later products and on
  collisions for the [joint density](tuple-density.md#1-model-and-result)
  are therefore unchanged. The core progression after all
  extra lifts has $\ln W_0\ll_k H(1+\ln\ln H)$ by (5) and (8).
  We can take $\nu(W_0)=N$, as the retained class through two
  only required modulus $2^{k+1}$.
* For any $m+G\le M\ll_k H$ force $2^M\mid a_{n-j}$ for
  $1\le j\le M$ at every pair. Use distinct primes
  $1\bmod 2^{M+1}$ in a dyadic interval with logarithm
  $C' H$ with $C'$ sufficiently large. Exclude the factors
  of every member of the conductor list, all factors of
  $W_0$ and the prime factors of **all nonzero differences**
  between backward offsets and vertices. These differences
  never vanish by the reserved-prime argument of
  [the fixed construction](extra-bits.md#3-which-factors-survive-division-by-the-gap).
  Their logarithmic sizes are $O_k(H(1+\ln\ln H))$. Thus
  all exclusions together cost at most a fixed power of $L$,
  negligible among exponentially many choices in $H$.
  This allows smaller primes than the maximum gap.
  Impose the backward conditions as in
  [the large prime construction](gain-scale.md#4-the-large-prime-factors-and-maynards-theorem).
* The final modulus $W$ satisfies $\ln W\ll_k H^2$. Choose
  $c$ sufficiently small. The same conductor exclusions
  suffice since $W_0 L^{J_0}<\exp(L^{2/3})$ for the constant
  $J_0$ of the [reserve argument](both-sides.md#avoiding-an-exceptional-conductor).
  All bounds for the slopes and intercepts of the prime forms
  persist since $W\le X^{.001}$ and the offsets are $X^{o(1)}$.
  At $t=t_0+Wv,\ x\le v<2x,\ x=\lceil3kUX/W\rceil$ we
  can use [the transfer](maynard-transfer.md#1-transfer-statement)
  with $T=3c\sqrt L$, exactly as in the two-error proof.
  Indeed $T/\sqrt{\ln x}$ is bounded above by a sufficiently
  small absolute constant and below by a positive constant.
  Its local test gives mean $\gg\exp(-\binom k2 T)$.

Thus after fixing one pair there are
$\gg \exp(-\binom k2 T)x/L^k$ successful parameters, giving
distinct centers and the stated count. With $M=m+G$ the
preceding block kills $P_{n-1}$ modulo $2^{m+G}$, giving
all prefix valuations in (1). The [real tail calculation](higher-side.md#3-selecting-hits-and-restoring-the-infinite-tails)
with a centered support of width $e^{-T}$ gives
$D_{n+1}/a_{n+1}=x_1+O(e^{-T})$ and $a_{n+1}\gg n$.
Since $T\ge3H$, Section 5 and
$2D_n-D_{n+1}=a_{n+1}-a_n$ give (1). The size of the final
multipliers gives (2).

## 7. Comparing centers

The simultaneous condition (9) preserves the
[calculation for the two affine slopes](repeated-gain.md#2-equalizing-the-two-slopes).
In particular, at $H=G=\lfloor c\sqrt L\rfloor$ one may
replace the unspecified $G\le m\le CG$ in
[the second gain theorem](repeated-gain.md#1-statement)
by **any prescribed** $C\ln G\le m\le G$. Indeed (9) gives
its (3)–(4) with the same $E$ and $\nu(W)=N$. Use the longer
$M=O_{k,A}(G)$ from that proof in Section 6 above, decreasing
$c=c(\eta,A)$. The new $\ln U=O_k(G(1+\ln\ln G))=o(G^2)$
still gives $d_0 x\ll_k X$ for $d_0=W/g_e$, and the backward
primes still give $d_0\ge\exp(\Omega_{k,A}(G^2))$. The rest
of the cell count, order estimates and odd pairing use only
these bounds and the same lower bound for the sample.

The ratios in (1) concern errors on the scale of $a_{n+1}$.
The modulus in the irrationality test is at most $2^{m+G}$.
Even at the smallest permitted $m$ and the largest $G$, the
result does not force an absolute error of size $o(2^{m+G})$
at the higher bit.

## 8. How small can the lower bit be when both targets are zero?

Within this prime-pair construction the lower threshold
$m\gg\ln H$ has the right order of magnitude. In fact let
$n=u p,\ n+1=w p'$ with $p,p'$ odd primes coprime to
their respective multipliers, $u,w\le X^{1/3}$, $n\ge X$,
and $\nu(\varphi(n))=\nu(\varphi(n+1))=m$. Suppose both
target errors obey $|D_{n+i}|\le ne^{-2H}$ as in (1)
with zero targets. Then
$$
                       m\ge \tfrac12\log_2 H-O(\ln\ln H).
                                                                    \tag{11}
$$

Indeed $2a_n=f(u)(n-u)$ and $2a_{n+1}=f(w)(n+1-w)$.
The opening identity of [the two-error proof](both-sides.md)
gives $|f(u)-f(w)|\le6e^{-2H}+O(X^{-2/3})<e^{-H}$.
There are at most $d\le 2m$ distinct prime factors in $uw$,
including two, since each odd prime contributes at least one
to the valuation and each of $p,p'$ already contributed one.
List these factors in order $2=p_1<\cdots<p_d$ and let
$R_j=\prod_{i\le j}p_i$.

Truncate both Euler products after the first $j$ primes,
$1\le j\le d$. Their denominators divide coprime integers,
and the product containing two lies strictly between zero
and one. Thus the absolute difference is at least $1/R_j$.
In particular $R_d>e^H$. Whenever $R_j\le e^H/2$ the omitted
factors must change the difference by at least $1/(2R_j)$.
Their combined cost is at most $d/p_{j+1}$, so
$R_{j+1}\le2d R_j^2$. Up to and including the first crossing
of $e^H/2$ this gives $\ln R_j\le 2^{j-1}\ln(4d)$.
Hence $H-\ln 2\le 2^{2m}\ln(8m)$, proving (11) by considering
$m\le\log_2 H$, the other case being immediate.

This uses only the two prime hits, their valuations and the
small relative errors. It gives no lower bound for a single
error when the other is allowed to be large.
