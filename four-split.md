# A genuine halfway residue from four columns in a logarithmic sample

Use $S=\sum_{j\ge1}2^{-j}\varphi(j)$ and $a_j=\varphi(j)/2$ for
$j\ge3$. We obtain a version of [the mask test](modular-masks.md)
using **$\log_2 b+\omega(1)$ consecutive totients** at integer
scale $b$. The excess can grow arbitrarily slowly. It has an
unconditional split with an odd current pairing and at most four
nonzero ternary coefficients. The test for irrationality is a
further congruence at that very split. The existence of the split
alone has no irrationality content here.

## 1. The test

Put $n=\lceil\log_2 b\rceil$ and $L=n+\lambda_n$, where $\lambda_n$
is any nondecreasing integer sequence tending to infinity with
$1\le\lambda_n\le n$. Read just $a_{b-1},\ldots,a_{b+L}$.
For $0\le i\le L$ compute
$$
 C_i=\sum_{j=0}^i 2^{i-j}a_{b+j}=2^i a_b+R_i.
$$
Thus $R_0=0$ and $R_i=2R_{i-1}+a_{b+i}$ for $i\ge1$.
Choose a nonzero $y\in\{-1,0,1\}^{L+1}$ and an integer $m$ as follows.

* At most four entries are nonzero. The first and last occupied
  indices $t,u$ satisfy $u\ge L-3$.
* We have $m\in\{t+1,t+2\}$ and $m\ge2$.
* With $A_z(d)=\sum_{j=0}^{d-1}2^j a_{z-j}\bmod 2^d$, require
  $$
       \sum_i y_i A_{b+i}(m)\equiv 2^{m-1}\pmod{2^m}.       \tag{1}
  $$

One can always make these choices for large $b$, by Section 2.
All occupied labels at precision $m$ use only the stated data
since $b+t-m+1\ge b-1$. They match zero at the initial one-bit
precision, and $m$ is their first differing precision in the
signed sum. Orient the vector so $U=\sum_i2^i y_i>0$ and put
$R=\sum_i y_i R_i$.

For any positive odd $q$, use the candidate
$$
                  P_q=\left\lceil qR/U-1/4\right\rceil .
$$
Test for a **conflict** at the split, meaning
$$
                U P_q-qR\not\equiv 2^{m-1}\pmod{2^m}.        \tag{2}
$$
All rounding is exact integer arithmetic. For a test with no
given denominator, let $Q_n$ be the largest odd double factorial
$1\cdot3\cdots(2j-1)$ at most $2^{\lambda_n/2}$. Use just the
two multipliers $Q_n,Q_{n-1}$.

**Theorem.** The following are equivalent.

1. $S$ is irrational.
2. For every fixed positive odd $q$ there are conflicts at
   unbounded $b$.
3. At unbounded $b$ at least one of $Q_n,Q_{n-1}$ gives a conflict.

Each statement works for any rule for choosing the vector and
precision. Under irrationality the conflicts in both tests can
even be forced simultaneously for all eligible vectors at the
respective scales.

## 2. Constructing the split

Use $v_2(0)=+\infty$. At every consecutive pair among the last
four indices $L-3,\ldots,L$, at least one index $i$ satisfies
$v_2(C_i)\le i$. Indeed if $C_{j-1}$ is divisible by $2^j$ and
$C_j$ by $2^{j+1}$, the same $2^{j+1}$ divides
$C_j-2C_{j-1}=a_{b+j}$, impossible since
$0<a_{b+j}<2^{L-3}$ for all large $b$.

First suppose at least two $C_i$ with $i\ge1$ are odd.
Use $t=1,m=2$. Choose two odd terms, including index 1 if odd
and a late odd index from $[L-3,L]$ if one is available.
Include index 1 if still absent, and a late index if still absent.
These extras are even. By changing the sign of one odd term we
can make the sum $2\bmod4$. This is (1) because $C_i$ agrees
with $A_{b+i}(2)$ modulo four for $i\ge1$.

Otherwise exclude the unique odd index $j\ge1$ if present.
Call the remaining indices in $[1,L]$ eligible. Define
$$
       f(k)=\min_{i\ge k,\ i\text{ eligible}}v_2(C_i)
$$
with empty minimum $+\infty$. We have $f(1)\ge1$. At least one
consecutive pair of the last four indices is eligible, so some
$k$ has $f(k)\le k$. At the first such $k$, monotonicity gives
$f(k)=k$. Thus all eligible terms from $k$ onward are multiples
of $2^k$, with some exact valuation $k$.

If $k$ is eligible, set $t=k$ and $m=k+1$. If $k$ is the
excluded index, use $t=k-1$ and $m=k+1$. In the latter case
the actual label at $t$ is represented modulo $2^{k+1}$ by
$$
                     C_{k-1}+2^k a_{b-1}.
$$
This is a multiple of $2^k$ for $k>1$ since $f(k-1)\ge k$.
For $k=1$ this holds if $C_0$ is even. If $k=1$ and $C_0$
is odd instead, take indices $0,1,L$ and precision two.
The first two labels are odd and the last even, so one sign
change suffices as in the first case.

In the remaining cases take index $t$ and any subset of the
eligible indices greater than $t$. In units of $2^k$ the first
label is integral and at least one available label, possibly
the first, is odd. To get an odd sum including a late index,
if $t\ge L-3$ add one odd label only if needed. Otherwise
start with $t$ and one late eligible index. If their sum is
even, add an unused odd label if available. If none is available,
the two used labels must both be odd, so replace the late one
by a different late eligible index, necessarily even. This
proves (1) with at most three terms in these cases.

## 3. The current pairing

Take $X=\lfloor(b-3)/2\rfloor$, $0.95X\le K\le X$, and put $y_i$
at column $b+i-K$. For large $b$
all occupied columns then lie in $[K+3,2K+2]$ and $m<K$.
The last $m$ terms of the columns
$$
                W_K(v)=\sum_{j=1}^K2^{K-j} a_{v+j}
$$
give exactly the labels in (1) modulo $2^m$. By
[the parity argument](modular-masks.md#4-odd-parity-for-any-nonzero-mask-difference)
there is such a $K$ with $F_0=\sum_i y_i a_{b+i-K}$ odd.
Alternatively the fixed-support sieve in
[the pair test](pair-split.md#4-obtaining-the-odd-pairing)
makes precisely the first selected current entry odd. The
logarithmic sample suffices to certify the existence of this
depth. Identifying a specific $K$ can require further totients.

## 4. Proof of the criterion

Write $s_j=\sum_{i\ge1}2^{-i}a_{j+i}$. The recurrence yields
$$
      Y=\sum_i y_i s_{b+i}=U s_b-R,\qquad |Y|\le4b
$$
eventually. Four signed terms with highest index $u$ give
$U\ge2^{u-3}\ge2^{L-6}$ by binary dominance. Hence
$$
       |qR/U-q s_b|\le 256 q\,2^{-\lambda_n}=o(1)
$$
uniformly for $1\le q\le2^{\lambda_n/2}$.

If $S$ is rational, let $q_0$ be the odd part of its reduced
denominator. For every odd multiple $q$ of $q_0$ in this
range, $q s_b$ is integral for large $b$, so $P_q=q s_b$.
Then $U P_q-qR=qY$. Since $q s_{b+i-m}$ is also integral for
each occupied index, $q s_{b+i}\equiv-q A_{b+i}(m)\pmod{2^m}$.
The right side of (1) is fixed by negation and multiplication by
an odd integer, so (2) fails. Both $Q_n$ and $Q_{n-1}$ are
multiples of $q_0$ eventually.

For the converse observe that $v_2(U)=t$ and
$$
        \sum_i y_i A_{b+i}(m)\equiv
              U(a_b+2a_{b-1})+R\pmod{2^m}
$$
by $m\le t+2$. Thus if (2) fails, adding the two midpoint
congruences after multiplying (1) by $q$ shows
$$
                       P_q+q a_b\equiv0\pmod2.               \tag{3}
$$
For fixed odd $q$ and irrational $S$, the binary digits of
$qS$ have infinitely many occurrences of $01$. Thus at
unbounded $b$ we have $1/4\le\{q s_{b-1}\}<1/2$ since
$s_{b-1}\equiv2^{b-2}S\pmod1$. Then
$P_q+q a_b=\lceil 2q s_{b-1}-1/4+o(1)\rceil$ is odd,
contradicting (3).

Finally suppose for all large $b$ neither multiplier gives a
conflict. Since $P_q+q a_b$ is even, the fractional part of
$q s_{b-1}$ has a representative $z$ with
$$
                   -0.4\le z\le0.15.
$$
Indeed in $\lceil 2q s_{b-1}-1/4+o(1)\rceil$ the error is
uniformly $o(1)$. For each of the next $n$ scales $b+i$ the
index $\lceil\log_2(b+i)\rceil$ is $n$ or $n+1$, so the
multiplier $q=Q_n$ is tested throughout. The representatives
at consecutive scales satisfy $z'\equiv2z\pmod1$, hence actually
$z'=2z$ since $[-0.8,0.3]$ misses every nonzero integer translate
of $[-0.4,0.15]$. This forces
$$
         \|Q_n 2^{b-2} S\|\le 2^{-n}.
$$
At consecutive scales choose nearest integers $w,w'$ and put
$q=Q_n$, $q'=Q_{\lceil\log_2(b+1)\rceil}$. Then
$$
        |2w q'-w'q|\le2q'2^{-n}+q2^{-n}=o(1)
$$
since $q,q'\le2^{(n+1)/2}$. The integer vanishes eventually.
The rationals $w/(q2^{b-2})$ are eventually constant with limit
$S$, proving rationality. This proof only needs at each scale
one failure of (2) for each multiplier, even with different
vectors, giving the simultaneous assertion.
