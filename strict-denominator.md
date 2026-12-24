# A sharp denominator obstruction for prescribed strict returns

Use the notation of [the signed corrections](strict-midpoint.md). In
particular $S=\sum_{i\ge1}\varphi(i)2^{-i}$ and $a_i=\varphi(i)/2$.
At depth $K$, position $n$ has endpoint $e=K+n$ and contributes
$$
 L_0=P_e,\qquad T_0=s_e,\qquad F_j=a_{n+j},
 \qquad P_e+s_e=2^{e-1}(S-3/4).
$$
Here $P_2=0$, $P_e=2P_{e-1}+a_e$ and
$s_e=\sum_{j\ge1}2^{-j}a_{e+j}$. Extend all coordinates linearly
in the signed vector. At depth $K+j$ the new label and error are
$L_j,T_j$.

## 1. Result

Fix $B>0$, $0<\rho<1$, and a nonnegative integer $D$.
For every large integer $X$, a fraction at least $1-\rho$ of
the integer depths $K\in[X,1.03X]$ work simultaneously in the
statements below. Fix these depths using
[the interpolation lemma](strict-midpoint.md#4-balanced-interpolation-at-the-two-sets-of-shifts)
for the indicated $D$ and $d=2$.

For integers $1\le Q\le X^B$ and $2\le m\le\lfloor\log_2 X\rfloor$
seek a balanced ternary vector on endpoints in $[2.4X,2.7X]$
with
$$
 \begin{gathered}
 F_0=1,\qquad F_1=\cdots=F_D=0,\qquad F_{K+1}=1,\quad F_{K+2}=-2,\\
 L_0\equiv 2^{m-1}\pmod {2^m},\qquad
                    |T_0|/2^m<1/(2Q+1).                      \tag{1}
 \end{gathered}
$$
Balance means the coefficients sum to zero. The same signed
positions have **levels $m,1,m+2$** at the three successive
depths, since their labels and errors are
$$
 (L_0,2L_0+1,4L_0),\qquad (T_0,2T_0-1,4T_0).
$$
The positions stay legal and the levels are below $K$ throughout.

Write $U=\lfloor2.4X\rfloor$ and $V=\lfloor2.65X\rfloor$.
Use the replacement pool $[2.41X,2.59X]$ in the index $i$ of
Section 2, still containing the interpolation indices and their
successors. Thus all the corrections fit inside $[U+m,V+m-2]$.
There are two versions of the obstruction.

* With support $O_{B,D,\rho}(\ln(2Q))$, failure for even one
  allowed $m,K$ forces integers $p$ and **odd** $1\le q\le Q$
  such that
  $$
       \left|S-\frac{p}{q2^{U-1}}\right|
                         \le\frac{2^{-V}}{q(Q+1)}.            \tag{2}
  $$
  Conversely (2) rules out (1) for all ternary vectors supported
  in $[U+m,V+m-2]$, even dropping all the conditions on mass,
  support size and $F_j$. The forward construction only needs
  $[U+m,V+m+O(\ln(2Q))]$.
* With support $O_{B,D,\rho,k}(1)$, where $k>B$ is any fixed
  positive integer, failure forces (2) with
  $$
                         q\le 2^{O_k(Q^{1/k})}\quad\text{in place of }q\le Q.               \tag{3}
  $$
  This uses translation of sparse subset sums. The increase in
  denominator is important at a single scale, as Section 5
  shows.

In particular if $S$ is irrational, there are arbitrarily large
integers $X_0$ such that at every scale $X\in[X_0,1.04X_0]$
all the stated depths admit (1) for **every** $m,Q$ with
bounded support, using separate vectors. The bound may depend on
$B,D,\rho$. Taking $Q=\lfloor X^B\rfloor$ with $B>1$ gives
vanishing absolute errors $O(X^{1-B})$ at both ends.

If $S$ is rational with odd denominator part $q_0$, then for
all sufficiently large $X$ and all the stated depths and levels
the best normalized error subject to the other constraints
in (1) is **exactly $1/(2q_0)$**, attained on bounded support
depending on $q_0,D,\rho$. Hence for every $Q$ the target in
(1) is possible precisely when $Q<q_0$.

We do not prove that (2) fails on unbounded scales for the
actual value of $S$.

## 2. Correcting the phase

We recall the argument needed from
[the interpolation and replacement lemmas](strict-midpoint.md#4-balanced-interpolation-at-the-two-sets-of-shifts),
including the changes for a growing number of signs.
For the moment allow endpoints in $[U+m,V+m+o(X)]$, provided
the two correction intervals from that proof are contained
there. Take a nonzero **balanced** ternary vector $z$ on these
endpoints, using $N=O_B(\ln X)$ signs, and suppose
$$
     |L_0(z)+T_0(z)-2^{m-1}b|\le 2^{m-1}/(Q+1)
              \qquad\text{for some odd integer } b .         \tag{4}
$$
Put $h=2^{m-1}b-L_0(z)$. It is an integer of magnitude
$O((1+N)X)$, with $|T_0(z)-h|\le 2^{m-1}/(Q+1)$.

Write $[i]$ for the position with endpoint $i-1$. The formal
operation $[i+1]-2[i]$ has mass $-1$ and gives
$$
 \begin{array}{c|cc}
 & L_0 & T_0\\ \hline
 & a_i&-a_i
 \end{array}
 \qquad
 F_r=a_{i-K+r}-2a_{i-1-K+r},\qquad
 F_{K+j+1}=a_{i+j+1}-2a_{i+j}.
$$
Prescribe sums of $a_{i+j}$ for $0\le j\le2$ equal to
$$
         t_0=h,\qquad t_1=2h+1-F_{K+1}(z),\qquad
         t_2=2t_1-2-F_{K+2}(z).
$$
Prescribe sums of $a_{i-1-K+r}$ for $0\le r\le D+1$ by
$b_0=0$ and $b_{r+1}=2b_r+1_{r=0}-F_r(z)$.
All these targets are $O_D((1+N)X)$. Split the list as a sum
of $O_D(1+N)$ integer lists of size $O(X)$ and apply the
balanced interpolation lemma to each. The resulting linear
combination of the formal operations corrects the integer
data of $z$ exactly and has total absolute coefficient sum
$O_{D,\rho}(1+N)$. Its effect on $T_0$ is exactly $-h$.

Use the replacement argument in
[Section 5 there](strict-midpoint.md#5-constructing-the-signs), with the
supports of $z$ forbidden. For clarity the replacement labels
are
$$
 \left((a_{i-1-K+r})_{0\le r\le D},a_i,a_{i+1},
           P_{i-1}\bmod 2^m,\lfloor s_{i-1}/\Delta\rfloor\right),
        \qquad \Delta=X^{-2B-4}.
$$
At fixed $s$ the number of $s$-subset sums is
$O_{s,D}(X^{D+9+2B})$. For fixed $s>D+10+2B$ the
[replacement lemma](strict-midpoint.md#3-one-sided-replacements)
with blocking allowance $\lceil(\ln X)^4\rceil$ gives only
$O(X^{1-\delta})$ bad indices for some fixed $\delta>0$.
In each interpolation exclude all initial indices $i$ with $i$
or $i+1$ bad or occupied by $z$. The count is $o(X/\ln X)$
as required. Replace every copy of the correction by at most
$2s-1$ fresh signs. The allowance suffices since
$N=O_B(\ln X)$. The mass and specified integer data are
preserved and the real perturbation is
$O_{B,D,\rho}((1+N)\Delta)$ by subtracting the bin floors.
Thus the support size is $O_{B,D,\rho}(1+N)$ and
$$
      |T_0|\le 2^{m-1}/(Q+1)+O(X^{-2B-4}\ln X)
                                    <2^{m-1}/(Q+1/2).
$$
This proves (1) from (4). The same correction works for
unbalanced $z$ if the interpolating coefficients are required
to sum to the mass of $z$. To obtain this variant, insert that
many signed copies of **any** allowed interpolation index, then
correct their coordinate effects using the balanced lists above.
All size and exclusion bounds remain valid.

## 3. A common odd denominator or simultaneous success

First take an integer $1\le j\le Q$ with
$$
                |j2^V S-b|\le1/(Q+1)
$$
for an integer $b$, by Dirichlet's pigeonhole principle on the
circle. For the bounded-support version instead choose the least
$R\ge k$ with $\binom Rk\ge Q+1$. Then
$R=O_k(Q^{1/k})=o(X)$ uniformly. Consider the sums of $k$
different elements from
$$
                      2^{V+r}S\pmod 1,\qquad 0\le r<R .
$$
Index the subsets by their exponents even when their sums
coincide. Two sums differ by at most $1/(Q+1)$ on the circle.
After cancelling common indices and choosing the sign this gives
$$
    0<j=\sum_r\epsilon_r2^r<2^R,\qquad
    \epsilon_r\in\{0,\pm1\},\quad \sum_r\epsilon_r=0,\quad
    \sum_r|\epsilon_r|\le 2k,\quad
    |j2^V S-b|\le 1/(Q+1).                                     \tag{5}
$$
In the first version simply take the positive binary digits of
$j$ for $\epsilon_r$. Then there are $O(\ln(2Q))$ signs, no
balance requirement in the seed, and $r\le\lfloor\log_2 Q\rfloor$.

In either case write $j=2^t q$ with $q$ odd. Then
$t=\min\{r:\epsilon_r\ne0\}$ by reduction modulo two.
Take $v_2(0)=+\infty$. If $v=v_2(b)\le V+t-U$, take one signed term $\epsilon_r$ at
each endpoint
$$
                           e=V+m+r-v .
$$
All endpoints are at least $U+m$ and at most $V+m+R$ in (5),
or at most $V+m+\lfloor\log_2 Q\rfloor$ in the first version.
By the identity for $P_e+s_e$, dividing the resulting phase sum
by $2^{m-1}$ gives
$$
     j2^{V-v}(S-3/4)
       = b/2^v-3q2^{V+t-v-2}+O_*(2^{-v}/(Q+1)).
$$
Here $O_*(x)$ has absolute value at most $x$.
The displayed integer is odd. Thus (4) holds simultaneously
for each $m$, and the correction gives all the conclusions
of (1). This is the backward translation of
[the bounded-support construction](strict-midpoint.md#8-backward-translation-gives-vanishing-errors-under-irrationality)
with a stopping rule recording its exact obstruction.

Otherwise $2^{V+t-U+1}\mid b$. Setting
$p=b/2^{V+t-U+1}$ gives
$$
 \left|S-\frac{p}{q2^{U-1}}\right|
             \le\frac{2^{-V}}{2^t q(Q+1)} .
$$
In the first version $q\le Q$, and in (5) we have $q<2^R$,
giving (2) and (3) respectively.

Conversely suppose (2) with $q\le Q$ holds, and consider any
ternary vector on $[U+m,V+m-2]$. The integer
$2^{e-m}p/2^{U-1}$ is even at every such endpoint. So is
the contribution from $3/4$ at this scale. Consequently the
distance of $q(L_0+T_0)/2^{m-1}$ to the even integers is at most
$$
       \frac1{Q+1}\sum_{e\le V+m-2} 2^{e-m-V}
                       =\frac1{2(Q+1)}.
$$
But $qL_0/2^{m-1}$ would be odd in (1), while
$|qT_0|/2^{m-1}<Q/(Q+1/2)$. The distance would be greater
than $1/(2Q+1)$, a contradiction.

## 4. The two asymptotic alternatives

If $S$ is irrational, arbitrarily large intervals
$[X_0,1.04X_0]$ avoid even the weaker approximation (3)
for **every** $Q\le X^B$. Otherwise the bad scales are unbounded
with successive ratio at most $1.05$ eventually. For two successive bad scales $X,X'$ the
difference of the approximants has denominator at most $2^{U'-1+o(X)}$ since $k>B$, and
magnitude at most $2^{1-V}$. Their product tends to zero since
$1.05\cdot2.4<2.65$. Hence the approximants are identical and their common value would be $S$.
This proves the asserted simultaneous success.

If $S$ is rational with odd denominator part $q_0$ then for
large scales $q_0(L_0+T_0)\equiv0\pmod{2^m}$, so every midpoint
has $|T_0|/2^m\ge1/(2q_0)$. To attain equality when $q_0>1$,
choose $1\le j<q_0$ such that $j q_0 2^V S\equiv1\bmod q_0$.
The multiplier of $j$ is integral and coprime to $q_0$. The
integer $b=(j q_0 2^V S-1)/q_0$ is odd since $q_0 2^V S$ is
even. Use the first construction with $Q=q_0-1$ and $v=0$.
Then $T_0$ differs from $2^{m-1}/q_0$ by $o(1)$, so is equal
to it by integrality after multiplication by $q_0$.
For $q_0=1$ take $z=0$ and $h=2^{m-1}$ directly in the correction
of Section 2. Then $T_0=-2^{m-1}$ exactly by the same argument.
For $Q<q_0$ a rational obstruction with $q\le Q$ in (2) is
eventually impossible by subtracting the two distinct rationals.
Hence the first support bound in Section 1 applies at every such
$Q$. For $Q\ge q_0$ the lower bound precludes (1).

## 5. Why a bounded number of powers can lose the denominator

To see the limitation of arguments using only the phase, replace
$S$ by an arbitrary
real $x$ in the identity for $P_e+s_e$. Suppose at most $s$ signs
are used. A necessary condition for (1) is that some signed sum
of at most $s$ nonnegative powers of two times $x$ lies within
$1/(2Q+1)$ of $1/2$ modulo one. This follows on dividing the identity by
$2^m$ and using $e\ge m+3$.

For each fixed $s$ and all large $Q$, there is a rational $x$
of odd denominator at least $2^{c_sQ^{1/s}}$ that fails this
necessary condition for **every** choice of exponents.
Indeed set $r=\lfloor c Q^{1/s}\rfloor$, $M=2^r-1$, and choose
$x=p/M$ with $p$ uniform modulo $M$. Reduce every exponent modulo
$r$. There are at most $(1+2r)^s$ signed sums $J$ of the allowed
powers, including repetitions. For a fixed $J$, the variable
$Jx\bmod1$ is uniform on the subgroup of odd order
$m'=M/\gcd(M,J)$. If $m'\le Q$ it cannot be that close to
$1/2$. Otherwise the probability is at most
$2/(2Q+1)+1/m'\le 2/Q$. The union bound is below $1/2$ for
small enough $c=c(s)>0$. The probability that the reduced
denominator of $x$ is at most $\sqrt M$ is at most
$\tau(M)/\sqrt M=o(1)$ by counting numerators for each divisor.
This proves the claim. When $Q=\lfloor X^B\rfloor$ and $s>B$, these examples
cannot satisfy (2) with any polynomial bound on $q$, since their
odd denominators exceed every polynomial but have log size
$o(X)$.

One also cannot force a polynomial denominator in this way with
$s=o(\ln Q)$. For any fixed $C>0$ use
$r=\lceil (2C+2)\log_2 Q\rceil$ instead. The number of signed
sums is at most $2^s\binom{r+s}{s}=Q^{o(1)}$ by counting
multisets of at most $s$ exponents. The same argument gives
a reduced odd denominator above $Q^C$ and no such near-midpoint.
Thus the logarithmic support in the sharp version has the right
order for an implication derived just from the binary phases.
This example concerns an arbitrary $x$ and does not imply
any obstruction for the actual totients.
