# Matching two genuine prefixes and rounding their real difference

We can force a long match of the entering prefixes even though
each individual prefix has its first nonzero bit much earlier.
On the same two positions we obtain a strict drop and exact
recovery, and a real tail difference within a vanishing absolute
distance of a nonzero integer. This integer predicts low bits of
the entering difference if the series is rational. It can be read
using forward totients alone.

## 1. One pair

Let $L=\ln X$, $B=\ln L$, $Q=B^2/\ln B$. Use $a_i=\varphi(i)/2$
for $i\ge3$, $P_2=0$, $P_i=2P_{i-1}+a_i$ for $i\ge3$, and
$$
 T_i=\sum_{j\ge0}2^{-j-1}a_{i+j},\qquad W(i)=2a_i+a_{i+1}.
$$
For a pair $n>v$ write $P=P_{n-1}-P_{v-1}$, $A=a_n-a_v$,
$T=T_n-T_v$, and put $m=1+v_2(P)$, $r=1+v_2(A)$.

Choose positive constants $\sigma,\gamma,\alpha,\beta,u,w$ with
$$
 \sigma+\gamma+\alpha+\beta<2,\qquad
             u+w<\frac{\zeta(2)\sigma^2}2 .
$$
Put
$$
 R_0=\lfloor2B-B^{4/5}\rfloor,\quad
 R=R_0+\lceil uQ/\ln2\rceil,\qquad h=\lfloor\alpha B\rfloor .
$$
At every sufficiently large integer $X$ there are $X^{1-o(1)}$
disjoint pairs in $[2.4X,2.7X]$ satisfying all the following.

* $W(n)=W(v)$ and $A\ne0$. The levels are $m,r,m+2$ with
  $m>R$, $r\le R-\gamma B$ and $m+2=o(X)$. Each pair gives
  odd current pairing at $\gg X/L$ depths $K\in[X,1.03X]$ on
  the same two physical positions $n-1-K,v-1-K$.
* The individual valuations satisfy
  $$
   v_2(P_{n-1})=v_2(P_{v-1})=(2+o(1))B .
  $$
  Thus matching gives at least $(u/\ln2-o(1))Q$ additional
  bits by cancellation between two nonzero prefixes.
* There is a nonzero integer $J$ with
  $$
     2^h\mid J,\qquad |T-J|\le 2^{-\beta B},\qquad
      \tfrac14 Xe^{-(u+w)Q-4B}< |T|\le Xe^{-wQ}.                \tag{1}
  $$
  The middle and exit errors are within $2^{1-\beta B}$ and
  $2^{2-\beta B}$ of $2J-A$ and $4J$ respectively.

The difference $T$ can still be large. The new small quantity
is its distance to a multiple of $2^h$. A rational sum would
force the exact equality $T=J$ and the much stronger divisibility
$2^R\mid J$. We do not prove a failure of either prediction
infinitely often.

## 2. The two individual valuations

Use the [multiplier construction](chen-precision.md#2-supply-and-grouping-by-two-ratios)
with $s=\lfloor\sigma B\rfloor$ and no ratio bins. Use $P_0$
for the number of multiplier pairs. Each $c,d$ in the
[variable multiplier sieve](chen-variable.md#1-setup-and-supply)
is accompanied by three primes $z_1,z_2,z_3$. At fixed multipliers
write $d_*=d z_1 z_2 z_3$. The two primality or roughness tests
apply to $n/c$ and $(n+1)/d_*$, in the progression of step $cd_*$.
Here $2\Vert cd_*$, $\ln(cd_*)=O(B^7)$, and the reciprocal sum of
its prime divisors is bounded.

We may impose
$$
                 R_0\le v_2(P_{n-1})\le 2B+B^{4/5}             \tag{2}
$$
losing $o(X/(cd_* L^2))$ centers uniformly at each choice of
the multipliers. Here is the adaptation of the
[individual minimum calculation](chen-typical.md#1-a-typical-set-for-individual-centers).
Write $Z=\exp((\ln B)^2)$, $Y_0=X^{1/B^6}$, $H=(\ln B)^2$.
Use the prime marks $v_2(p-1)$ from $Z<p\le Y_0$, omitting primes
of $cd_*$, on the predecessors $n-i$, $1\le i\le1+\lfloor3B\rfloor$.
The two rough forms still have determinant of magnitude one
and survival product $\asymp L^{-2}$. At each retained prime the
predecessor roots are distinct and avoid the two rough roots.
Thus the conditional comparison (2) in the linked proof and its
coupling apply, using $D_*=cd_*$ for its prime exclusions. The
sums of marks in that model are within $H$ of independent compound
Poisson variables of parameter $B$ with probability $1-o(1)$
simultaneously.

The arithmetic estimates outside the marked range there also
apply. Omitted odd primes dividing $cd_*$ that divide $n-i$
must divide $i(i+1)$, so they cost only $O(\ln B)$ in valuation.
The two-part costs at most $H/4$ off negligible mass since
$2\Vert cd_*$. For other omitted primes through $X^{.1}$
the same product bound applies to every squarefree subproduct
through $X^{.3}$ because $cd_*=X^{o(1)}$. For a larger prime
$p$ put $n-i=mp$, whence $(m,cd_*)\le i(i+1)$ and the argument
with $p\equiv1\bmod 2^{\lfloor H/50\rfloor}$ there has progression
length at least $X^{.09}$. Use the roughness tests through a
sufficiently small fixed power of $X$ throughout. This bounds
the omitted contribution by $O(H)$ outside negligible relative
mass. The [penalized minimum estimate](poisson-extremes.md)
therefore gives a unique minimum of
$v_2(\varphi(n-i))+i-1$ at $2B+O(\sqrt{B\ln B})$ outside a set
of arbitrarily small relative mass, with the implied constant
depending on the exceptional fraction. The separation exceeds
any fixed multiple of $H$ with probability tending to one in the
model. The minimum minus one gives the prefix valuation by the
recurrence. Since $\sqrt{B\ln B}=o(B^{4/5})$ this proves (2).

## 3. Adding the fractional condition to the match

Keep the more numerous type of center. Write $G$ for the
common divisor of the two multiplier totients, $V$ for the
multiplier size, and $C=\varphi(c)/G$. The supply has size
$\gg M=XP_0/(V^2L^2)$. As in
[the unweighted count](chen-precision.md#3-matching-and-the-strict-drop)
use the following key, now with one extra coordinate,
$$
 \left(W(n),\, P_{n-1}\bmod 2^R,\,
       \lfloor 4T_n e^{wQ}/X\rfloor,\,
       \left\lfloor 2^{h+\beta B}\{T_n/2^h\}\right\rfloor\right).
                                                                  \tag{3}
$$
Here braces denote the fractional part. We can replace $T_n$ in
both bins by its truncation at $\lceil2\log_2 X\rceil$ terms,
with bin widths halved. The actual error per site is $O(1/X)$,
so matching still gives the two upper bounds in (1) for the actual
tails. This also specifies how to perform the comparison using
only finite data.

There are at most $O(N)$ keys where
$$
 N=(X/G)2^{R-R_0}e^{wQ}2^{h+\beta B}.
$$
The multiplier gain in the linked proof gives
$\ln(M/N)\ge(\zeta(2)\sigma^2/2-u-w+o(1))Q$, positive and
unbounded. Every fixed positive fraction of the sample thus
supplies $\gg M^2/N$ ordered off-diagonal matches.

Put $k=\lfloor R-\gamma B-s\rfloor$. Delete matches with
$2^k\mid C(p-1)-C'(p'-1)$, using $n=cp,v=c'p'$, or with
$4|T|\le Xe^{-(u+w)Q-4B}$. By the
[variable collision estimate (3)](chen-variable.md#2-a-uniform-collision-bound)
at $(k,wQ)$ and $(0,(u+w)Q+4B)$, their count divided by
$M^2/N$ is at most
$$
 2^{R-R_0+h+\beta B}\exp(o(B))
      \left(2^{-k}+\exp(-uQ-4B)\right)=o(1).
$$
Indeed the first term has base-two exponent
$(\sigma+\gamma+\alpha+\beta-2+o(1))B$. In using the real
window we used $4T=s_{n+1}-s_{v+1}$ when $W(n)=W(v)$,
where $s_i=T_{i+1}$. No distribution theorem at frequencies
of order $X$ is needed for the fractional condition.

A maximal disjoint matching has size $\gg M=X^{1-o(1)}$.
Multiplicativity gives $A=G(C(p-1)-C'(p'-1))/2$ with
$v_2(G)=s$, giving the strict drop. Equality modulo $2^R$,
together with (2) and $R>2B+B^{4/5}$ eventually, forces equal
individual valuations. The unbinned ratio bounds give
$n-v\ll X\exp(-c_0 B)$ for some fixed $c_0>0$. Apply the
[visibility argument](chen-precision.md#4-visibility-and-odd-pairing)
with intervals of that length. The ratio of upper and lower
bounds for $|T|$ is $\exp(O(Q))$, so at most $O(Q)$ disjoint
pairs per interval need be discarded. This gives $m+2=o(X)$
and the same translated-prime argument supplies the odd pairing.

## 4. What the rounded integer must predict

Write $S=\sum_{i\ge1}2^{-i}\varphi(i)$. The exact relation is
$$
                P+T=(2^{n-2}-2^{v-2})(S-3/4).                 \tag{4}
$$
If $S$ is rational with odd denominator part $q$, then $qT$ is
an integer eventually. The accuracy in (1) forces $T=J$, since
$q|T-J|<1$. Moreover $q(P+J)$ is divisible by $2^{\lfloor X\rfloor}$.
Since $q$ is odd, this gives
$$
             P\equiv-J\pmod{2^{\lfloor X\rfloor}},\qquad
             v_2(J)=m-1\ge R .                                \tag{5}
$$
Thus a failure of the last inequality alone at unbounded scales
would suffice. In (5) it is enough to test any number of bits up
to the displayed precision for a sufficient test.

For a converse, choose one such pair per large integer scale, by
any rule. Irrationality is equivalent to
$$
                 2^{\lfloor .9X\rfloor}\nmid P+J
                         \quad\text{at unbounded scales}.     \tag{6}
$$
Indeed put $b=\lceil2.4X\rceil$, $D=\lfloor .9X\rfloor$.
If the congruence holds instead for all large $X$, (4) gives
$$
   \left\| j2^{b-2-D}(S-3/4)\right\|\le 2^{-D},\qquad
   j=2^{n-b}-2^{v-b},\quad 1\le j\le2^{.3X}.
$$
Here the norm denotes distance to the nearest integer. On two
successive scales the corresponding rational approximations
to $S-3/4$ must coincide. With $a=b-2-D$ the error is at most
$2^{-D}/(j2^a)$, whereas different fractions would differ by
at least $1/(jj'2^{\max(a,a')})$. Since $|a-a'|\le4$ and
$j'\le2^{.3(X+1)}$, the sum of errors is smaller. The common
fraction gives $S-3/4$ on passing to the limit.

For the rounded choice of $J$, the test has just **two original
positions** and one integer correction. We can equivalently test
that the real error $T-J$ is nonzero at unbounded scales. Indeed
equality even once in (4) with integer $T$ implies rationality.
A finite version truncates both tails at $\lceil .6X\rceil$ terms
and asks whether the error interval excludes zero. For irrational
$S$ use the preceding successive-scale proof with $a=b-2$ and
accuracy $2^{-.5X}$ in the norm. On unbounded scales this forces
$|T-J|>2^{-.5X}$, which the truncation detects. The scales for
this test and (6) can differ.

## 5. Five finite checks

At $X=2^{22}$ the [integer verifier](experiments/adjacent/returns/rounded_pair.py)
checks $W(n)=W(v)$, the strict levels, and an odd first position and
even second position at the displayed depth. Here $b$ is the common
individual valuation. The gain is $v_2(P)-b$. The final column gives
$D_0$ with $0<|T-J|<1/D_0$.

| $n$ | $v$ | $K$ | $b$ | gain | levels | $J$ | $v_2(J)$ | $D_0$ |
|---:|---:|---:|---:|---:|:---:|---:|---:|---:|
| 10929739 | 10924037 | 4194311 | 4 | 8 | 13,5,15 | −60538 | 1 | 2585 |
| 10908057 | 10574877 | 4194325 | 3 | 3 | 7,3,9 | 147384 | 3 | 43950 |
| 10808366 | 10648599 | 4194378 | 4 | 6 | 11,3,13 | −200864 | 5 | 2787 |
| 10798791 | 10605748 | 4194319 | 3 | 13 | 17,3,19 | 343248 | 4 | 22 |
| 11202904 | 11088490 | 4194329 | 1 | 14 | 16,4,18 | 19352 | 3 | 82 |

The first 80 terms of $T_i$ leave an error between zero and
$(i+81)2^{-81}$ by $a_k\le k/2$. These examples test the
arithmetic directly, without requiring the asymptotic sieve
conditions. All five have $v_2(J)<v_2(P)$. A finite discrepancy
cannot rule out a rational number of unknown denominator.

## 6. Realizing the integer correction with extra positions

This optional step uses bounded integer coefficients on additional
positions. The combination $2[i]-[i+1]$ of centers contributes
$(-a_i,a_i,2a_i-a_{i+1},4a_i-a_{i+2})$ to $(P,T,A,W)$,
by the recurrences. Use
[balanced interpolation](strict-midpoint.md#4-balanced-interpolation-at-the-two-sets-of-shifts)
at shifts $0,1,2$ to choose integers $u_i$ of bounded total
absolute value with
$$
 \sum_i u_i(a_i,a_{i+1},a_{i+2})=(-J,-2J+A-1,-4J).
$$
The targets are $O(X)$. In that result take $d=2,D=0,\rho=1/2$,
set the unused targets to zero and use any good auxiliary depth.
Forbid $n,v,n-1,v-1$ as indices $i$. The resulting centers are
independent of the actual depth. After adding the combinations
with weights $u_i$, the labels are
$$
             (P+J,T-J,1,0).
$$
The original two coefficients are untouched. At $\gg X/L$ depths
the first original position is odd and every other used position
is even, by the [translated-prime bounds](parity-packing.md#1-a-bound-for-a-neighborhood-of-a-binary-subspace)
and a union bound over the bounded support.

Here $P+J\ne0$ since the positive prefix grows at least
geometrically and $J=O(X)$. Thus the levels are
$m',1,m'+2$ with $m'=1+v_2(P+J)>h$ and the absolute endpoint
errors tend to zero. Visibility at both ends follows whenever
(6) holds, in particular if $v_2(J)<R$. The construction alone
does not give this last step.
