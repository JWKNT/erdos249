# Matching two triples with prescribed local bits below the square-root error

At the [two prescribed levels](sieved-gaps.md), the two
neighboring tail differences are small relative to their
indices. Here we compare **different centers** in that same
sample. Each comparison uses two coefficients $+1,-1$ at
one common offset from the centers. We get much smaller
absolute errors, with exact midpoint levels well above both
of the prescribed local levels.

## 1. Statement

Write
$$
 a_n=\varphi(n)/2,\quad
 P_n=\sum_{i=3}^n2^{n-i}a_i,\quad
 s_n=\sum_{i\ge1}2^{-i}a_{n+i},\quad D_n=s_n-s_{n-1}.
$$
There are positive absolute constants $c_0,c_1,C$. At every
large enough $X$ put $L=\ln X$ and take any integers
$$
        \ln L\le H\le c_0 L^{1/3},\qquad
        m_0\le m\le H,\qquad 1\le G\le H .
$$
Let $m_0,k,\epsilon$ be as in [the gap sieve](sieved-gaps.md#1-result).
Prescribe either parity of the centers and two arbitrary real
targets in $[-1/8,1/8]$. Put
$$
       h=\min(H,\lfloor e^{\epsilon m}\rfloor),\qquad
       F=L/H,\qquad B=\lfloor c_1 F\rfloor .
$$
All centers used below lie in $[X,8kX]$, have the prescribed
parity and satisfy
$$
 \begin{gathered}
 v_2(P_n-P_{n-1})=v_2(a_n)=v_2(a_{n+1})=m-1,\\
 v_2(P_{n+1}-P_n)=v_2(a_n+a_{n+1})=m+G-1,\\
 |D_n/a_{n+1}-x_0|<e^{-2h},\qquad
 |D_{n+1}/a_{n+1}-x_1|<e^{-2H}.
 \end{gathered}                                                 \tag{1}
$$

There is a **single** $i\in\{-1,0,1\}$ such that at each
of $\gg X/L$ depths $K$ we have at least
$$
                      X\exp(-C(H^2+\sqrt L))
$$
distinct anchors $n$. Each anchor has at least $B$ different
levels $B<b\le\lceil\log_2 X\rceil$, with at least $e^B$
different partner centers $n'$ per level satisfying
$$
 \begin{gathered}
    e^B\le |n'-n|\le Xe^{-B},\qquad
    P_{n+i}-P_{n'+i}\equiv2^{b-1}\pmod {2^b},\\
    |s_{n+i}-s_{n'+i}|\le\sqrt X e^{-B},\qquad
    a_{n+i-K}\text{ odd},\quad a_{n'+i-K}\text{ even}.
 \end{gathered}                                                 \tag{2}
$$
All these pairs have [full order](full-order-errors.md#1-results),
with the reduced denominator at gap $g=|n'-n|$ exceeding
$2^{(1/2-e^{-B})g}$. Partners may be shared between anchors.
The local midpoint at the anchor sharing position $n+i-K$
has odd pairing too, for both local midpoints if $i=0$.

For instance take $G=H=\lfloor c_0 L^{1/3}\rfloor$. The
normalized error in (2) is bounded by
$$
             \sqrt X\exp(-\Omega((\ln X)^{2/3})).
$$
The local starting bit may be fixed, or one may take
$m\ge\epsilon^{-1}\ln H$ to get $h=H$. The comparison is
between triples, so it gives no such bound on $D_n$ itself.
The upper bound in (2) divided by $2^B$ still diverges.

## 2. The size of the family

Take the single successful pair of forms from
[the sieved construction](sieved-gaps.md). We need
$$
     N_0\ge X\exp(-C_2(H^2+\sqrt L)),\qquad \ln(uw)\le C_3H,    \tag{3}
$$
where $N_0$ counts the centers and $n=up,\ n+1=wp'$ at
their two prime hits. The constants are absolute.

We specify why the same construction works down to
$H=\lceil\ln L\rceil$. Keep its fixed small positive constant
$c$ and forward parameter $T=3c\sqrt L$. The following are
the changes to size comparisons.

* For individual primes specified in binary classes, choose
  the fixed constant in the log size $O_k(H)$ as large as
  needed. The progression estimate then gives more than
  any required fixed power of $L$ choices since $H\ge\ln L$.
  This covers the conductor exclusions in
  [the backward block](prescribed-gain.md#6-the-prime-sample-and-real-tails).
  Indeed its list removes $O_k(L^{0.30J_0+1})$ primes for
  fixed $J_0$. The reserve itself has size $O_k(\ln L)$,
  and the loss to the greedy lists through $(\ln L)^2$ is
  still $o(\ln L)$ in log product.
* In the [sieve on the offsets](sieved-gaps.md#2-a-sieve-for-the-gaps),
  arrange $\ln M_0\ge 100H$ by the size of the pair primes.
  Choose its fixed exponent $A$ so that $A\delta\ge10$.
  For the forward cutoff $J=\lceil10T\rceil=O(\sqrt L)$ we
  still have $J^2/T_0=o(V(z))$ and
  $(J+1)^2\ln(U(J+1))/\sqrt z=o(1)$ since
  $T_0=M_0^A,\ z=T_0^\delta,\ U=M_0 T_0$.
  These are the two comparisons using the size of $J$ in
  the collision calculation. All other sieve bounds there
  use only $H\to\infty$ and $|\mathcal R|\ll_k\ln L$.
* The final $\ln W=O_k(H^2)$ is $o(L)$ and the core has
  $\ln W_0=O_k(H)$. The [transfer](maynard-transfer.md#1-transfer-statement)
  still operates at $T\asymp\sqrt L$ with small fixed
  constant. The [joint density proof](tuple-density.md#1-model-and-result)
  uses just its stated collision and product bounds, which
  we have verified at this larger forward cutoff.

Thus (3) and (1) hold throughout the range. All choices giving
$C_2,C_3$ can be made before reducing $c_0$ in Section 1.

## 3. Counting distinct labels on every subset

Put $D=\lceil\log_2 X\rceil$ and $A_d(j)=P_j\bmod2^d$.
For any subset of $N$ centers write $Z$ for the number of
different $A_D$ over its three slots $n-1,n,n+1$ together.
There is an absolute $c_2>0$ such that
$$
             \ln(2Z)\ge (1/2+c_2/H)\ln N-O_k(H).              \tag{4}
$$
Here it matters that (3) bounds the logarithm of the **two
multipliers**, independently of the much larger progression
modulus.

Indeed $2a_n=f(u)(n-u)$ and $2a_{n+1}=f(w)(n+1-w)$ with
$f(d)=\varphi(d)/d$. Write $r/s=f(w)/f(u)$ in lowest terms.
Then $s a_{n+1}=r a_n+c'$ with a fixed integer $c'$, and
$r,s\le uw$. In the group modulo $2^D$ take
$$
       x=(2s+r)A_D(n),\qquad y=-2r A_D(n-1).
$$
Then $x+y=sA_D(n+1)-c'$. Each of $x,y,x+y$ takes at most
$Z$ values. The output
$$
             r x+(2s+r)y=r(2s+r)a_n
$$
has multiplicity $\exp(O_k(H))$ at most. This follows from
injectivity of $a_n$ on the sample, its size $O_k(X)$ and
the coefficient bound in (3).

Keep one edge per output in the
[entropy inequality](affine-entropy.md#1-a-graph-inequality).
The required entropy constant for $r,2s+r$ is $O_k(H)$
by the [addition circuit](affine-entropy.md#2-an-addition-circuit),
using ordinary binary doubling and addition in $O_k(H)$
steps. Thus $N\exp(-O_k(H))\le (2Z)^{2-c_3/H}$ for some
absolute $c_3>0$, which gives (4).

Choose $c_0$ sufficiently small. For $N\ge N_0/L$, (3)–(4)
give, for sufficiently large $X$,
$$
                  Z\ge\sqrt X\exp(c_2 F/2).                   \tag{5}
$$
Indeed the loss is $O_k(H^2+\sqrt L+\ln L)$, with
$H^2/F=H^3/L\le c_0^3$ and $\sqrt L/F=o(1)$.
This is why the gain can be taken up to the cube root of
the logarithm in this argument.

## 4. Forcing the comparisons

Take $0<c_1<c_2/30$. Work separately at each slot $i$.
Group its endpoints $j=n+i$ by

* the center interval of length $Xe^{-B}$,
* the real bin of width $\sqrt X e^{-B}$ containing $s_j$,
* the residue $A_B(j)$.

There are $O_k(\sqrt X e^{2B}2^B)$ groups. For two endpoints
$j<j'$ write $g=j'-j$ and $Q$ for the reduced denominator of
$$
                  (P_{j'}-2^g P_j)/(2^g-1).
$$
Require the separation $g\ge R_0=\lceil100 e^B\log_2(10kX)\rceil$,
the bound $Q>2^{(1/2-e^{-B})g}$ and order exactly $g$ for
two modulo $Q$. We call these pairs eligible.

Inside each group call an endpoint good if at least $2B$
levels $B<b\le D$ each have $\lceil4e^B\rceil$ or more
partners with distinct full labels $A_D$, eligible and
splitting from it at bit $b$. Call the remaining endpoints
bad. We bound the number of **different full labels** on
the bad endpoints.

Choose one bad representative for each such label in the group
and partition the representatives by endpoint modulo $R_0$.
In each part they have the required separation. At each fixed
representative the number of ineligible partners in that part
is $O_k(Le^B)$ by the
[fixed endpoint estimate](full-order-errors.md#2-a-fixed-endpoint-on-either-side).
Indeed use $\delta=e^{-B}$ and distance bins
$[v,(1+\delta)v]$ starting at $R_0$. The proof there bounds
the number of failing labels in each bin by five on either
side, and these labels are distinct. Its size comparisons use
$s_j=O_k(X)$, $D<R_0$, and $\delta R_0\ge16\log_2(10kX)$,
as in [the common spacing argument](repeated-gain.md#5-keeping-every-edge-between-the-sets).

Color each part greedily with $O_k(Le^B)$ colors so every
pair of representatives of one color is eligible. Inside
a color use the [binary tree count](power-pairs.md#2-counting-labels-that-have-few-opportunities)
on the distinct labels, reading from the low end after the
common first $B$ bits. Every leaf has fewer than $2B$
levels with $\lceil4e^B\rceil$ leaves in the opposite
branch, by badness. Thus this color has at most
$$
                  2\lceil4e^B\rceil(D+1)2^{2B}
$$
leaves. Multiplying by the number of groups, parts, colors
and slots, all bad endpoints together use at most
$$
             O_k(\sqrt X e^{2B}2^B R_0 Le^B e^B D2^{2B})
                        \le\sqrt X e^{9B}
$$
full labels. This is smaller than (5). Hence fewer than
$N_0/L$ centers can be bad at all three slots. One fixed
slot gives at least $N_0/4$ good anchors. Each has the
real and binary properties of (2) at $2B$ levels with
the stated extra partner supply.

## 5. Odd pairing on the same comparisons

At each good anchor fix $2B$ such levels and the lists of
$\lceil4e^B\rceil$ partners before choosing the depth.
Require $0.38n\le K\le0.40n$ and $q=n+i-K$ prime
$11\bmod20$. This gives $\gg_k X/L$ depths per anchor.
Every endpoint in the two triples gives a legal current
position in $[K+3,2K+2]$ because the gap is $o(X)$.
The half-totient at $q$ is odd and those at $q-1,q+1$ are
even by divisibility by ten and four respectively. This gives
the stated local odd pairing at the anchor.

For each fixed partner at most $O_k(X(\ln L)^2/L^2)$ of
these depths have $a_{n'+i-K}$ odd by the
[two-position sieve](halfway.md#2-two-positions-within-42k-of-the-target).
Thus for a fixed level at most twice that bound lose at
least half the list, by averaging. Averaging again across
levels, only $O_k(X(\ln L)^2/L^2)=o(X/L)$ depths lose half
or more of the levels. The others give (2) with the required
odd pairing. Since $b\le D<K$, the weighted columns reduce
to the prefix labels at every claimed bit.

There are $O_k(X)$ possible depths and each has at most
$N_0$ anchors. Counting incidences, $\gg_k X/L$ depths
have at least $N_0/L^2$ qualifying anchors, as required by
(3) upon increasing $C$. This completes the proof.
