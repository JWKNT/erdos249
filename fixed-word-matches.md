# Power savings with a prescribed local word at every large scale

We remove the lower cutoff $H\ge\ln\ln X$ in
[the matching theorem](cross-centers.md) and retain a
long word at both centers. For fixed $H$, the prime factors used to adjust the two
valuations can stay bounded as $X$ grows.
Some forward arguments at different candidate pairs then agree
identically. We show why these agreements are harmless.

## 1. Result

Use $a_n=\varphi(n)/2$, $P_2=0$, $P_n=2P_{n-1}+a_n$,
$s_n=\sum_{l\ge1}2^{-l}a_{n+l}$ and
$$
              D_n=s_n-s_{n-1},\qquad E_n=P_n-P_{n-1}.
$$
There are absolute constants $k,m_0,H_0$ and positive
$\epsilon,c_0,c_1,c_2,c_3,C$ as follows. Write $L=\ln X$.
At every sufficiently large $X$ take any integers
$$
 H_0\le H\le c_0 L^{1/3},\quad
 m_0\le m\le H,\quad 1\le G\le H.
$$
Prescribe the parity of the centers, two targets
$x_0,x_1\in[-1/8,1/8]$ and an odd residue $w\bmod 2^H$.
Put
$$
 F=L/H,\quad B=\lfloor c_1 F\rfloor,\quad
 h=\min(H,\lfloor e^{\epsilon m}\rfloor).
$$
Choose any integer
$$
          \max(H,L^{1/4})\le R\le c_2\sqrt F .
$$
Take $c_0$ small enough that this interval contains an integer.

We get all the [cross-center conclusions (2)](cross-centers.md#1-statement),
with the following number of anchors and local conditions.
For one common slot $i\in\{-1,0,1\}$ at each of $\gg X/L$ depths
$K$ there are at least
$$
                    X\exp(-C(R^2+\sqrt L))
$$
distinct anchors $n$. Each anchor has at least $B$ levels
$B<b\le\lceil\log_2 X\rceil$, each with $\ge e^B$ different
partners $n'$, such that
$$
 \begin{gathered}
   e^B\le |n'-n|\le Xe^{-B},\qquad
   P_{n+i}-P_{n'+i}\equiv 2^{b-1}\pmod{2^b},\qquad
   |s_{n+i}-s_{n'+i}|\le \sqrt X e^{-B},\\
   a_{n+i-K}\text{ odd},\qquad a_{n'+i-K}\text{ even}.
 \end{gathered}                                                   \tag{1}
$$
The full-order and odd local pairing conclusions there also hold.

Every center used, including the partners, lies in $[X,8kX]$,
has the prescribed parity and satisfies
$$
 \begin{gathered}
 |D_n/a_{n+1}-x_0|<e^{-2h},\qquad
 |D_{n+1}/a_{n+1}-x_1|<e^{-c_3\sqrt L},\qquad a_{n+1}\gg n,\\
 v_2(a_n)=v_2(a_{n+1})=m-1,\qquad
 v_2(a_n+a_{n+1})=m+G-1,\qquad
 E_{n+1}/E_n\equiv 2^G w\pmod{2^{G+H}},\\
  1+v_2(E_{n+j})=
   \begin{cases}
      m&j=0,\\
      m+G&j=1,\\
      m+j-2&2\le j\le R+1 .
   \end{cases}
 \end{gathered}                                                   \tag{2}
$$
At the anchor the same adjacent pair of current positions can
realize the entire word with odd pairing by changing the depth.
This starts at $K$ for $i=-1,0$ using positions $n-K,n-1-K$,
and at $K-1$ for $i=1$ using positions $n+1-K,n-K$.

For any fixed admissible $H,m,G$ this gives absolute comparison
error $\le X^{1/2-\delta}$ at **every** large $X$ for some
$\delta>0$, with $\gg\ln X$ different levels and power-sized
partner lists. One can take $R\gg\sqrt{\ln X}$, or choose
$R=\lceil L^{1/4}\rceil$ to obtain $X\exp(-O(\sqrt L))$
anchors per depth. These are working bounds. They leave open whether the
normalized error can tend to zero.

## 2. A density argument allowing identical forward arguments

Use [the joint density theorem](tuple-density.md#1-model-and-result)
with $r=\binom k2$ pairs, $T\to\infty$, $J=\lceil10T\rceil$,
$Y=e^{10T}$ and $\Delta=e^{-T}$. Denote the forward offsets by
$$
               H_{e,l}=h_j+l(h_j-h_i),\qquad e=(i,j),\quad l\ge1 .
$$
Modify its bad-prime condition (1) to count all the fixed primes
above the fixed cutoff as before, but among collisions count
only coincidences **between unequal integers** modulo $p$.
We assume the following extra conditions.

* No forward offset equals a vertex, and each $H_{e,1}$
  occurs exactly once in the whole list of forward offsets.
* For each $e$ and each $b\ge2$, at least $b/2-O_k(1)$
  of the offsets $H_{e,l}$, $2\le l\le b$, occur exactly once
  in the whole list. Here one can use the infinite lists.

All other conditions remain as there. The same density and
twisted estimates (3)–(4) hold uniformly in this version.

Indeed follow [the Fourier proof](tuple-density.md#2-uniform-decay).
At frequency of maximum coordinate $u\gg1$ truncate each list
to $J_u$ there. Identify equal integer offsets, leaving $N_u\le rJ_u$
distinct offsets. The character bound by taking complements of
the hit records works unchanged, including at low frequencies.
For the band $u^\alpha<p\le u^{1/2}$ outside the modified bad
set, all $N_u$ records are distinct residues avoiding the
vertices. The hit weight relative to no hit is
$1/(p-k-N_u)$ per distinct offset. The integer $N_u$ is common to
all those primes and is $O_k(\ln u)$, so the partial summation
estimate for this weight is unchanged.

Use as candidates for marking only those shifts
$2\le l\le\lfloor(\log_2 u)/4\rfloor$ of a maximum coordinate
whose offsets are unique. These include at least
$(\log_2 u)/8-O_k(1)$ choices. As in the linked proof, take the
band reciprocal sum larger than $20(A+r+2)$ with $A=10r+20$,
and remove the conditioning intervals of reciprocal sum at most
$4r$, the bad primes and at most a fixed number of nonprincipal
factors. The remaining reciprocal sum exceeds $10(A+r+2)$.
For fixed $a$, the probability that fewer than $a$ candidate
shifts are occupied is at most
$$
 O_{k,a}((1+\ln u)^a)
 \exp\left(-10(A+r+2)\left((\log_2 u)/8-O_{k,a}(1)\right)\right)
          \ll_{k,a}u^{-A-1}.
$$
This follows by bounding the probability of avoiding the
complement of any $a$ candidates by the product over the band.
The bound on the total number of hits uses only $N_u\le rJ_u$.
Each marked hit still changes just its single term when its prime
is restored. All shared offsets are unmarked, so their possibly
multiple terms are fixed throughout that restoration. The phase
and inclusion-exclusion bounds therefore give the same
integrable majorant as in the joint density proof.

For [positivity](tuple-density.md#3-positive-density-at-the-simultaneous-target),
conditioning a nonbad prime to hit a first offset cannot hit
anything else in any fixed finite list once the prime is large
enough. This is where uniqueness of the first offsets matters.
All density and weak convergence arguments are unchanged.
For clarity, in passing to a subsequence one may stabilize the
equality pattern of each fixed finite list along with the local
residues. The uniform decay bound passes to the limit at each
fixed frequency, also for the allowed conditioning intervals.
The only use of unbounded shifts in the finite-prime change of
the limit law is through a summable geometric tail. This proves
the modified theorem.

## 3. Choosing the core when $H$ need not grow

Use the [gap sieve](sieved-gaps.md) with parameter $H$, and
take $T=3c_3\sqrt L$ independently of $H$, with $c_3$ a
sufficiently small absolute constant for the transfer.
Use the [ratio adjustment](repeated-word.md#2-setting-the-ratio)
with precision $G+H$, desired unit $(2^G w-1)^{-1}$ and
$v_2(W)=k+1+G+H$ as there. These steps give a core modulus
$W_0$ and multipliers $d_i$ with
$$
         \ln W_0,\ \ln d_i,\ \ln U\le C_4 H,\qquad
         U\le h_j-h_i\le3kU\quad(i<j),                         \tag{3}
$$
for an absolute $C_4$. We check the uniformity at the lower
end of the range. All the estimates below requiring $H$
sufficiently large are ensured by a single fixed lower bound
$H_0$.

**Identical offsets.** Each pair $e'$ has its own reserved
prime $p_{e'}>4r$ dividing its gap, with all other vertices
in distinct nonzero classes modulo that prime and the two
vertices in class zero. Take for example one of the large
correcting primes. Thus $p_{e'}$ divides no other gap.
For $e\ne e'$ the condition $H_{e,l}=H_{e',l'}$ forces $l$
into one class modulo $p_{e'}$, regardless of $l'$. The number
of excluded $l\le b$ is at most
$\sum_{e'\ne e}(1+b/p_{e'})\le r+b/4$.
The no-vertex and first-offset assertions follow from
[the reserved residues](extra-bits.md#3-which-factors-survive-division-by-the-gap)
in exactly the same way as there. Hence Section 2 applies
as far as integer equalities are concerned.

**Other collisions.** Put $D_1=D_1(k)$ for the constant in the
bad-prime condition. Two unequal integers from the lists through
$\min(J,D_1\ln p)$ or the vertices can coincide modulo $p$ only if
$$
                       p\ll_k U(1+D_1\ln p).
$$
Thus $\ln p\ll_k 1+\ln U$ and all those collisions involve shifts
only through $J_*=\lceil C_5 H\rceil$ for an absolute $C_5$ by
(3). The upper bound for $\ln U$ here is determined by the
sizes of the pair primes and the fixed sieve exponent before
choosing offsets. Use [the gap sieve, Section 2](sieved-gaps.md#2-a-sieve-for-the-gaps)
through $J_*$ instead of $J$ in the collision count. The sieve
has only to make the probability errors there small uniformly
for $H\ge H_0$. Its $T_0$ and $z$ grow at least exponentially in
$H$ whereas $J_*=O_k(H)$. Thus the error bounds there apply,
even with the optional condition of no exact coincidences
through $J_*$. This last condition says nothing about larger
shifts, where the modified density argument is needed.
The resulting reciprocal square-root sum outside $M_0$
is at most $1/4$. The greedy real adjustments and the second
fixed cutoff of [the two-error proof](both-sides.md#5-selecting-the-prime-hits)
give the other bad-prime and product margins there. In particular
the part of the prime lists beyond the second cutoff has
arbitrarily small reciprocal square-root sum by geometric growth.
The bounded number of other large adjusting primes contributes
$O_k(e^{-2H})$, as small as required on choosing $H_0$ large.

**Exceptional conductor.** Write $B_0=\ln L$ and use the
[conductor list](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
with its fixed constants and $J_0$ the exponent there.
If $H\le B_0$ no reserve is needed. Indeed
$W_0\le L^{C_4}$, and the only possible member $d_*$ of the
list below $\exp(L^{2/3})$ exceeds every fixed power of $L$
for large $X$. If $H>B_0$ use exactly the
[reserve argument](both-sides.md#avoiding-an-exceptional-conductor).
Its size $O_k(B_0)$ is negligible for the supplies of
$\exp(\Omega_k(H))$ large adjusting primes and the gap sieve.
The loss from the greedy lists through $B_0^2$ is $o(B_0)$
as in that argument. Thus in either case no listed conductor
can divide $W_0$ times any integer at most $L^{J_0}$, since
$W_0 L^{J_0}<\exp(L^{2/3})$.

The remaining size requirements in the construction concern
only $H$ and the fixed constants. In particular the prime-power
progression estimates for the core need only supply more than
the $O_k(H)$ prime exclusions and, when present, the reserve.
This holds for all $H\ge H_0$. The fixed initial part of the
greedy lists and the fixed data can first be absorbed in the
choice of $m_0,H_0$ as in the gap sieve. No comparison between
the original $J$ and the offset sampling length is needed.

## 4. A longer word and the prime sample

Take $M=m+2H+G+R$. For every candidate pair clear the
half-totients at $n-l$ for $1\le l\le M$ and at $n+l$ for
$2\le l\le R+1$ modulo $2^M$, as in
[the word construction](repeated-word.md#3-clearing-the-other-positions).
Use distinct primes $1\bmod 2^{M+1}$ in a common dyadic interval
of log size $C_6 R$. This is possible since $M\le5R$.
Take $C_6$ large enough to have the modulus below the tenth
root of the interval length. The
[prime supply and exclusions](prescribed-gain.md#6-the-prime-sample-and-real-tails)
then apply even with the entire conductor list excluded.
Indeed $R\ge L^{1/4}$ uniformly, the list excludes only a
fixed power of $L$ primes, there are $O_k(R)$ core prime factors
and the differences from the vertices have log size $O_k(R)$.
The two lists avoid all vertices by the reserved residues.
The newly fixed primes may lie below $Y$ here. In that case
use their actual fixed factors in the local model. They cost
$O_k(R e^{-C_6R/2})$ in the reciprocal square-root bound and do
not affect the products at the fixed cutoff.

Now $\ln W\le C_7 R^2$ for an absolute constant independent
of $c_2$. Choose $c_2$ small enough that $W\le X^{.001}$.
The backward and forward clearing primes avoided all the listed
conductors' prime factors. Thus a listed conductor $d$ with
$d/(d,W)\le L^{J_0}$ would divide $W_0$ times an integer at
most $L^{J_0}$, excluded in Section 3. All slope, intercept
and prime distribution requirements of
[the transfer](higher-side.md#2-preparing-every-possible-prime-pair)
follow with $t=t_0+Wv$, $x\le v<2x$ and
$x=\lceil3kUX/W\rceil$ by (3). The transfer reads at most $rJ$
hit residues per free prime, including duplicates if present.
Since $T/\sqrt{\ln x}$ stays between positive constants with
sufficiently small upper bound, Section 2 gives the needed
mean and twisted estimates for the smooth box of width
$e^{-T}$ about $( (1+2x_1)f(d_j/g_e) )_e$.

Thus one pair gives a sample of size
$$
       N_0\gg e^{-rT}x/L^k\ge
           X\exp(-C_8(R^2+\sqrt L)),\qquad
       n=up,\quad n+1=u'p',\qquad
       \ln(uu')\le 2C_4 H,                                     \tag{4}
$$
where $u,u'$ denote the two fixed multipliers of that pair
and $p,p'$ are the prime hits. The uniform tail estimate from
[the real calculation](higher-side.md#3-selecting-hits-and-restoring-the-infinite-tails)
gives error $O(e^{-T})$ for $D_{n+1}/a_{n+1}$. The real ratio
of the half-totients has error $O(e^{-3h})$ as in the gap
sieve. The ratio of the two adjacent prefix differences and
their levels follow as in the word construction, since
$M\ge m+G+H$ and $M\ge m+R$. This proves (2).

## 5. Obtaining the close partners

For a subset of $N\ge N_0/L$ centers the
[three-label argument](cross-centers.md#3-counting-distinct-labels-on-every-subset)
using (4) gives
$$
   \ln(2Z)\ge (1/2+c_4/H)\ln N-O_k(H)
             \ge L/2+(c_4/2) F
$$
for the number $Z$ of labels at precision $\lceil\log_2 X\rceil$,
with an absolute $c_4>0$. Indeed $H+\sqrt L+\ln L=o(F)$
uniformly, and $R^2\le c_2^2 F$. We can take $c_2$ small enough
for the loss in (4), as $C_4,C_8,c_4$ are independent of it.
Then choose $c_0$ small enough for the range of $R$, and take
$c_1<c_4/40$.

The [grouping and binary tree argument](cross-centers.md#4-forcing-the-comparisons)
and [odd pairing count](cross-centers.md#5-odd-pairing-on-the-same-comparisons)
now give (1). The loss $N_0/L^2$ in the anchor count is
absorbed in $C$. For bounded $H$, $B$ can be a small constant
times $L$. The same proof only needs
$B\gg\ln L$, $3B<\lceil\log_2 X\rceil$ and
$100e^B\log_2(10kX)< X e^{-B}$, ensured by decreasing $c_1$.
The depth margins in that proof also cover all $R+1$ shifts
in the local word. This proves the assertions.
