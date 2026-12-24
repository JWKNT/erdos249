# Omitting every large power of a fixed prime

Fix **one prime** $p$, for example $p=2$. At every scale omit
the same set of arguments
$$
       \mathcal H=\{n\ge 3:p^{v_p(n)}\ge \log_2 n\}.
$$
There are $\asymp_p X/\ln X$ of them in $[X,2X]$. No test
ever reads a totient at one of these arguments. The tests use
one short block or two blocks aligned at $N,pN$ with $N\in\mathcal H$.
Each block has length
$$
        \log_2 X-(1-o(1))\log_2\ln\ln X
$$
at arguments comparable to $X$. In addition we use small-prime
divisibility data, including at hidden arguments. These are specified
below. No answer about an omitted totient is needed to check a test.

The two blocks use the exact dilation law $\varphi(pN)=p\varphi(N)$
when $p\mid N$. The important feature is that the law continues
up the **entire** tower above each omitted argument, as in the
[rigidity argument for growing dilation laws](chen-growing-laws.md).
We use it to rule out a nonzero error in any one missing recurrence.
This gives an equivalence with irrationality. We do not prove
infinitely many failures for the totients.

## 1. The observations

Put
$$
 S=\sum_{i\ge1}2^{-i}\varphi(i),\qquad a_i=\varphi(i)/2\quad(i\ge3),
 \qquad s_i=\sum_{j\ge1}2^{-j}a_{i+j}\quad(i\ge2).
$$
Fix a positive integer $q$. At a sufficiently large parameter $x$
write
$$
 B_x=\ln\ln x,\qquad
 d_x=\left\lceil\log_2\left(\frac{x\ln B_x}{B_x}\right)\right\rceil,
 \qquad w_x=\lceil 2\log_2 B_x\rceil .
$$
For $m\asymp_p x$ define the elementary approximation
$$
 b_x(m)=\frac m2\prod_{\substack{\ell\le\ln x\\
                         \ell\ \mathrm{prime},\ \ell\mid m}}
                                  (1-1/\ell).
$$
Use the expression
$$
 V_x(i)=q\left(\sum_{j=1}^{d_x}2^{-j}a_{i+j}
         +\sum_{j=d_x+1}^{d_x+w_x}2^{-j}b_x(i+j)\right).        \tag{1}
$$
In a paired observation the two sums of actual coefficients in
(1) are combined **before** evaluation, with the cancellation
specified below.

Write $\|z\|$ for distance to the nearest integer and set
$\epsilon=1/(100p^2)$. These are the two tests.

* For each large integer $i$ with $(i,i+d_i]\cap\mathcal H$
  empty, require $\|V_i(i)\|\le\epsilon$.
* For each large $N\in\mathcal H$ and $0\le r\le d_N$ put
  $i=N-r-1$, $i'=pN-r-1$. Require
  $$
               \|V_N(i')-pV_N(i)\|\le\epsilon.                 \tag{2}
  $$
  If $r<d_N$, delete the two entries with $j=r+1$ in the first
  sums of (1). Their combined coefficient contribution vanishes
  since $a_{pN}=p a_N$. At $r=d_N$ the centers are beyond
  the first sums. In either case the last sums of (1) use only
  the indicated small-prime divisibility information.

**Criterion.** For each fixed $q$, all sufficiently late tests pass
if and only if $qS$ is dyadic. In particular $S$ is irrational if
and only if **for every fixed $q$** there are failures at unbounded
parameters. The test is local. Even for the paired comparison no
observations between the two blocks are required.

To check the omissions, $N\in\mathcal H$ implies $pN\in\mathcal H$
for all sufficiently large $N$. In $[X,2X]$ the hidden arguments
are all divisible by the least power of $p$ at least $\log_2 X$,
and include all multiples of the least power at least
$\log_2(2X)$. This proves the count. In particular, distinct
members in $[N/2,2N]$ are separated by at least $\log_2(N/2)$,
which exceeds $d_{2N}+2$ eventually since $\log_2 N-d_N\to\infty$.
The first sums in the paired test are within $d_N$ of their
respective centers, so they meet no other hidden arguments.

As in the [shorter residue comparison](half-index.md#1-a-uniform-use-of-the-small-prime-factors),
the elementary approximation here is uniform. There are at most
$\ln m/\ln\ln x$ prime factors larger than $\ln x$, whence
$$
  0\le b_x(m)-a_m\ll_p x/B_x .
$$
For all the indicated starts $i\asymp_p x$, using (1) formally
with the true entries gives
$$
 |V_x(i)-qs_i|
 \ll_p q2^{-d_x}\big(x/B_x + x2^{-w_x}\big)
 \ll_p q/\ln B_x=o(1).                                        \tag{3}
$$
Indeed $s_j\le(j+2)/2$. In (2) the formal replacement of the
two deleted entries by their actual values changes nothing.
Thus the estimate is valid for the observable difference as well.
The residue tests can also use fixed precision depending only on
$p$, by rounding the final signed expressions modulo one with
error at most $\epsilon/4$ and keeping the same threshold. Below,
all that matters is eventual error at most $2\epsilon$ on the
true phases when a test passes, and eventual success on zero
phases.

## 2. Restoring the missing recurrences

Write $F_i=qs_i$. Then
$$
     F_i\equiv q\,2^{i-1}S\pmod1,\qquad
     F_i=2F_{i-1}-q a_i\quad(i\ge3).                           \tag{4}
$$
If $qS$ is dyadic the late phases vanish, so (3) shows that
all sufficiently late tests pass.

Conversely assume all late tests pass. We construct integers
$h_i$ and write $e_i=F_i-h_i$. Outside the disjoint intervals
$$
                     [N-d_N,N-1]\qquad(N\in\mathcal H)
$$
take $h_i$ to be the nearest integer to $F_i$. Then $|e_i|\le
2\epsilon$ eventually, by the first test. Indeed $d_x$ is
eventually nondecreasing by differentiation, so a hidden argument
$N$ in $(i,i+d_i]$ would put $i$ in its displayed interval.

Inside each interval, extend from its immediate left neighbor
by **integer recurrence**, setting $h_i=2h_{i-1}-qa_i$.
These $h_i$ need not be nearest integers. On this interval
$e_i=2e_{i-1}$, so in particular
$$
                  |e_{N-1}|\le 2\epsilon\,2^{d_N}.
$$
Whenever both $i-1$ and $i$ are outside the intervals,
$e_i-2e_{i-1}$ is an integer of absolute value at most
$6\epsilon<1$. Thus the only possible defects in the recurrence
are the integers
$$
      D_N=2h_{N-1}-h_N-qa_N=e_N-2e_{N-1},
       \qquad |D_N|\ll 2^{d_N}=o(N),\qquad N\in\mathcal H.     \tag{5}
$$
Neither $h_i$ nor $D_N$ is an input to the tests.

Fix one such $N$. For $0\le r\le d_N$, let
$$
             u_r=e_{pN-r-1}-p e_{N-r-1}.
$$
By (2)–(3), $\|u_r\|\le2\epsilon$. We also have
$u_{r-1}=2u_r$ as an equality of real numbers for $1\le r\le d_N$,
by the construction on the two intervals ending at $N-1,pN-1$.
Crucially we can start this doubling with the intended lift.
Indeed
$$
 0\le d_{pN}-d_N\le\lceil\log_2 p\rceil
$$
eventually because $(\ln B_x)/B_x$ decreases. The point
$pN-d_N-1$ is only $d_{pN}-d_N$ steps into the extension
from $pN-d_{pN}-1$. Therefore
$$
       |u_{d_N}|\le2\epsilon(2^{d_{pN}-d_N}+p)
                      \le6p\epsilon<1/2 .
$$
Its circle bound gives $|u_{d_N}|\le2\epsilon$. Inductively
the next real value is at most $4\epsilon$ in absolute value,
so the circle bound again gives at most $2\epsilon$. This reaches
$|u_0|\le2\epsilon$. Consequently
$$
  |D_{pN}-pD_N|=|e_{pN}-p e_N-2u_0|
                 \le 2\epsilon(p+3)<1 .
$$
Integrality forces $D_{pN}=pD_N$.

All sufficiently late members of the tower above this $N$ are
covered, starting with $N$ itself. Equation (5) yields
$$
                \frac{|D_N|}{N}
                 =\frac{|D_{p^jN}|}{p^jN}\longrightarrow0 .
$$
Hence every late defect vanishes. From this point on
$e_i=2e_{i-1}$ everywhere, while $|e_i|$ is bounded at the
infinitely many indices outside the intervals. Thus $e_i=0$
eventually. Now (4) proves $qS$ dyadic.

The shorter block length matters to this argument. It allows a
defect to have size $O(2^{d_N})=o(N)$ even with a fixed testing
threshold. A bound of order $N$ alone would allow a nonzero
defect to persist up a whole tower.

## 3. Two legal positions with odd current pairing

The direct step $N\mapsto pN$ in (2) separates the arguments
too far for the usual common physical depth. With the dilation
laws at **two and three** one can use a short chain instead.
Take
$$
 \mathcal B=\{N\ge 3:3\mid N,\ 2^{v_2(N)}\ge32\log_2 N\},
 \qquad
 \mathcal H'=\bigcup_{N\in\mathcal B}\{N,9N/8,3N/2\}.
$$
The new hidden set still has $\asymp X/\ln X$ members in
$[X,2X]$, by counting multiples of three times a power of two
for the lower bound and noting that $\mathcal H'$ is contained
in the original hidden set for $p=2$. Each sufficiently large
$N\in\mathcal B$ has $2N\in\mathcal B$. Follow the chain
$$
                  N\longrightarrow 9N/8
                   \longrightarrow 3N/2
                   \longrightarrow 2N .
$$
For successive arguments $M,M'$ the ratio $M'/M=A/C$ in
lowest terms is $9/8$ or $4/3$. In every case $Ca_{M'}=Aa_M$
because both indices have the same set of prime factors.

Use the first test of Section 1 with $\mathcal H'$ in place
of $\mathcal H$. Replace (2) by
$$
 \big\|C V_M(M'-r-1)-A V_M(M-r-1)\big\|\le\epsilon
                \qquad(0\le r\le d_M),                        \tag{6}
$$
on every step, using $\epsilon=10^{-3}$ throughout. Again omit
the two central terms in the exact sums whenever they occur.
The same equivalence holds. Indeed the first test gives (5) for
$\mathcal H'$. In the second test use
$u_r=C e_{M'-r-1}-A e_{M-r-1}$. Since $d_{M'}-d_M\in\{0,1\}$,
the initial bound is $|u_{d_M}|\le 2\epsilon(2C+A)<1/2$.
The doubling argument gives $|u_0|\le 2\epsilon$, so
$$
 |C D_{M'}-A D_M|\le 2\epsilon(C+A+2)<1 .
$$
Thus $D_M/M$ is constant along each chain, and vanishes by
iteration and the sublinear bound in (5). This covers every
sufficiently large hidden argument, proving the converse.
Dyadicity of $qS$ gives eventual success directly as before.

For (6) use the signed positions
$$
            +C\,[M'-r-1-K],\qquad -A\,[M-r-1-K].
$$
Their real tail combination at depth $K$ is the expression
approximated in (6) before multiplication by $q$. For every
integer $.45M\le K\le .46M$ both positions lie strictly between
$K$ and $2K$ for large $M$, even allowing $O(\ln M)$ slack,
since $M'/M\le 4/3$. Exactly one coefficient is odd. Choose
its physical position prime $3\bmod4$ at $r=0$. There are
$\gg M/\ln M$ such depths by the prime number theorem in the
fixed progression. This gives odd current pairing, and the
same physical positions work at every indicated $r$ by reducing
the depth to $K-r$. A single-position observation likewise
admits odd pairing by using coefficient one. One may restrict
$q$ to odd integers throughout the irrationality criterion.

There is one exact cancellation at the end of this list of
depths. At $r=0$ the next weighted half-totient is zero. Thus
with $P_i=\sum_{j=3}^i 2^{i-j}a_j$,
$$
  C P_{M'}-A P_M=2(C P_{M'-1}-A P_{M-1}),\qquad
  C s_{M'}-A s_M=2(C s_{M'-1}-A s_{M-1}).
$$
The same doubling holds for the finite weighted columns when
the depth increases from $K$ to $K+1$. This alone gives no
strict drop and recovery or midpoint at the tested depth.
