# Shrinking only the error at the higher midpoint

For $a_n=\varphi(n)/2$ let
$$
 P_n=\sum_{i=3}^n2^{n-i}a_i,\qquad s_n=\sum_{i\ge1}2^{-i}a_{n+i},
 \qquad D_n=s_n-s_{n-1}.
$$
The [comparison of the two errors](growing-extra-bits.md#7-why-the-two-errors-need-to-separate)
suggests targeting the higher bit alone. We can keep the full
gain of order $\sqrt{\ln X}$ from
[the two fixed windows](gain-scale.md) while shrinking the
right window exponentially on that same scale.

## 1. The simultaneous bounds

There are absolute $k,C$ and $c_1>0$. Fix $\eta>0$, a parity,
$|x_0|,|x_1|\le 1/8$, $\epsilon>0$ and $\sigma\in\{-1,1\}$.
For some $c_0=c_0(\eta)>0$ put
$$
 G=\lfloor c_0\sqrt{\ln X}\rfloor,\qquad
                   \Delta=\exp(-c_1\sqrt{\ln X}).
$$
For every sufficiently large $X$, there is a common integer
$G\le m\le C G$ and there are at least $X^{1-\eta}$ distinct
centers $n\in[X,8kX]$ of the prescribed parity with
$$
 \begin{gathered}
  v_2(P_{n-1})\ge m+G,\qquad
  v_2(a_n)=v_2(a_{n+1})=v_2(P_n)=v_2(P_n-P_{n-1})=m-1,\\
  v_2(a_n+a_{n+1})=v_2(P_{n+1}-P_n)=m+G-1,\\
  |D_n/a_{n+1}-x_0|<\epsilon,\qquad
       \tfrac14 n\Delta<\sigma(D_{n+1}-x_1 a_{n+1})<
                                \tfrac12 n\Delta .
 \end{gathered}                                                  \tag{1}
$$
One may reduce $c_0$ as much as desired with $c_1$ fixed.
The threshold may depend on all fixed parameters.

In particular set $x_1=0$. We have an exact gain of $G$ bits
from cancellation between two terms of the **same** valuation
and either sign for the higher error. At each center take any
$K\in[0.38n,0.40n]$ with $q=n-K$ prime $11\bmod20$, giving
$\gg n/\ln n$ choices. The positions $q-1,q,q+1$ are legal
with even, odd, even half-totients. Thus coefficients $+1,-1$
on $q,q-1$ or $q+1,q$ have odd pairing, and their depth-$K$
weighted sums give the midpoints at bits $m,m+G$ respectively,
as in [the fixed gain proof](extra-bits.md#1-statement).

For any fixed $A>0$ we can even make
$$
               |D_{n+1}|/n < 2^{-A(m+G)}                     \tag{2}
$$
by taking $(C+1)c_0 A\ln2<c_1$. This comparison is relative
to $n$. With $x_1=0$ the errors of these particular examples satisfy
$$
       \frac{|D_{n+1}|}{2^{m+G}}
               =n\exp(-\Theta(\sqrt{\ln n}))\to\infty .
$$
For irrationality of $S=\sum_{i\ge1}2^{-i}\varphi(i)$ it would
suffice for this last ratio to tend to zero on some sequence.
Indeed if $S$ were rational with odd denominator part $q_0$,
then eventually $q_0 D_{n+1}\equiv-q_0(P_{n+1}-P_n)$ modulo
$2^{m+G}$ from $P_i+s_i=2^{i-1}S-3\cdot2^{i-3}$. Thus the
ratio would be at least $1/(2q_0)$.

## 2. Preparing every possible prime pair

Set $R=1-2x_0+x_1$ and $S_0=1+2x_1$. Use the
[prime construction, Sections 2–4](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
with the following choices. Use a sufficiently large absolute
$k$ for the [transfer through the prime weights](maynard-transfer.md).
Take the initial tolerance $\tau<\min(1/1000,\epsilon/1000)$.
Make the adjustments of [the joint density argument, Section 4](tuple-density.md#4-arranging-the-hypotheses)
with $S_0$ in place of its $S$ and
$$
 T=c_1\sqrt{\ln X},\qquad Y=e^{10T},\quad J=\lceil10T\rceil.
$$
That section both supplies the strict real margins and limits
collisions of forward shifts. Its offset restrictions hold with
probability arbitrarily close to one by increasing the fixed
cutoff $P$. They are compatible with the other restrictions
on the same random offsets. The size relations there use only
that $T/G$ remains between two positive constants.

Write $t=t_0+Wv$, $x\le v<2x$ with $x$ as in
[the large modulus construction](gain-scale.md#4-the-large-prime-factors-and-maynards-theorem).
The forms are $p_i(v)=(t+h_i)/d_i$. Put
$$
  e=(i,j),\quad i<j,\qquad g_e=h_j-h_i,\qquad
  n_e=(t+h_i)/g_e,\quad b_e=f(d_j/g_e),\qquad f(w)=\varphi(w)/w.
$$
For every pair giving two prime hits, the valuation
conclusions in (1) hold with $m=m_{ij}$. We still have
$$
         |a_{n_e}/a_{n_e+1}-R|<10\tau .
$$
Indeed this part of [the real calculation](growing-extra-bits.md#6-finishing-the-real-estimates)
uses only the multipliers and the two prime hits. The changes
in the forward products in the joint density argument concern
separate primes. Also $\min_e b_e$ is bounded below by a
fixed positive number.

The hypotheses of the prime transfer hold at its scale $x$.
Here are the details of the parameter match.

* We have $X^{0.99}\le x\le X^{1.01}$. By reducing $c_0$ we
  have $W\le X^{\min(0.001,\eta/2)}$. The slopes are $\le x^{.003}$,
  and the intercept divided by the slope is
  $(t_0+h_i)/W\le1+\exp(O_k(G))\le x^{.01}$. The prime divisors
  of each slope are exactly the primes of $W$, since the
  construction includes the extra lift at every multiplier
  prime. The forms are units there. Outside $W$ the roots are
  distinct because every gap divides $W$.
* [The progression estimates (3) and (5)](gain-scale.md#2-a-progression-estimate-with-conductors-to-avoid)
  give Maynard's hypotheses at exponent $1/500$, the prime
  density and the required estimate for characters dividing
  fixed multiples of each slope, by the conductor exclusions
  in the construction.
* With $r=\binom k2$ there are at most $rJ$ hit classes at
  each free prime for the forward arguments, with fixed primes
  requiring no records. In the transfer statement use, for
  example, $C_1=12r,C_2=10,C_3=r+1$. The transfer proof
  needs $T/\sqrt{\ln x}$ bounded above by a sufficiently small
  constant and bounded below by a positive constant. These
  inequalities follow for sufficiently small absolute $c_1$,
  independently of the real windows and $\eta$.
  We use the upper bound on $c_0$ required by the construction
  throughout.

## 3. Selecting hits and restoring the infinite tails

Use a smooth nonnegative function $\psi\le1$ of positive
integral supported where $1.2<\sigma u_e<1.8$ in every
coordinate. Use the observable
$$
        F(v)=\psi((Z-z)/\Delta),\qquad z_e=S_0 b_e ,
$$
where $Z_e$ uses the first $J$ terms and primes through $Y$
as in [the joint density theorem](tuple-density.md#1-model-and-result).
At free primes the change from $v$ to $t$ is invertible
and preserves the uniform model conditioned on no candidate
vanishing. Thus (3)–(4) there give mean $\gg\Delta^r$ and all
the character bounds of the transfer, with decay $O(q^{-1/2})$
in the largest prime of a nonprincipal conductor. By the
transfer, $\gg\Delta^r x/(\ln x)^k$ values have $F(v)>0$
and at least two prime hits.

For any successful pair set $n=n_e$ and $V=2s_{n+1}/(n+1)$.
Each forward argument through $J$ has $O_k(\ln X)$ distinct
prime factors, so even pointwise
$$
 V=Z_e+O_k((\ln X)/Y+2^{-J}+1/X)=Z_e+o(\Delta).
$$
Also $f(n+1)=b_e(1-1/p_j(v))=b_e+o(\Delta)$ since
$p_j(v)\ge x$. Hence
$$
        D_{n+1}-x_1 a_{n+1}
          =\frac{n+1}{4}\big(V-S_0 f(n+1)\big)
          =\frac{n+1}{4}\big(Z_e-z_e+o(\Delta)\big).
$$
The support of $\psi$ gives the higher-side inequality. Since
$a_{n+1}\gg n$, it also gives $D_{n+1}/a_{n+1}=x_1+o(1)$.
Now $2D_n-D_{n+1}=a_{n+1}-a_n$ gives the left inequality.

One pair of indices accounts for at least a $1/r$ fraction of
the successful values. It supplies one common $m$ and distinct
centers since $n_e$ is injective in $v$. The count is at least
$X^{1-\eta}$ for large $X$ by $x\ge X/W$. This finishes (1).
