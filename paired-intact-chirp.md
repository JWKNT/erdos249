# Two cancellation estimates for a whole remote address

On the full progression in the [odd-paired trial](paired-disjoint.md#1-the-statistic)
we obtain two estimates, including the rows on which no large prime
can be extracted.

* In the middle of the binary expansion, a linear number of bits
  of a **single totient** are close to uniform even after disclosing
  the same number of low bits of both the totient and the row
  number, together with many divisibility tests. This holds at
  every start. In terms of the proper-divisor list it applies
  **after subtracting the affine term**.
* At earlier positions we retain the affine term. Against a
  nonzero harmonic of the signed list through a small divisor
  cutoff, we can insert a **whole proper-divisor sum** at any
  one address. This includes restoring its upper divisors with
  their actual sign and weight. The estimate is exponentially
  small in the square root of the bit length at every good start.

The two uses of a Fourier matrix are different. The first groups
inputs by totients and uses a multiplicity estimate. The second
compares the norm of a matrix carrying a signed low phase and a
bilinear exponential with the rank of a totient matrix. It combines
the approaches of [the slot estimate](paired-intact-slot-rank.md)
and [the affine estimate](paired-intact-affine.md).
We give the proofs below, including the needed progression and
prime estimates. We do not get the product of unrestricted
totient phases at two different addresses.

## 1. Statements

Let $X$ be a large integer. Use
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad P=m/10,\quad
 \Pi=\prod_{p\le P}p,\quad p_*\in[m^3,2m^3]\text{ prime},\\
 d_0=2h=4p_*\Pi,\quad N=\lfloor X^{.8}\rfloor,\quad
 J=\lfloor c\sqrt m\rfloor,\quad D=2^J,\qquad
 e(x)=\exp(2\pi i x).
 \end{gathered}
$$
The letter $p$ in a prime product denotes a prime.
Take $r$ uniform on the integers $N\le r<2N$ and
$z=z_*+d_0r$ with $X\le z\le5X$. For $y>1$ let
$$
 \begin{aligned}
 V(y)&=\sum_{\substack{d\mid y,\ 1<d<y\\(y/d,\Pi)=1}}\varphi(d)
        =yF_P(y)-\chi(y)-\varphi(y),\\
 F_P(y)&=\prod_{p\le P,\ p\mid y}(1-1/p),\qquad
 \chi(y)=\mathbf1_{(y,\Pi)=1}.
 \end{aligned}                                                   \tag{1}
$$
Indeed if $y=ab$ with $a$ its entire part supported on primes
through $P$, the sum including both possible endpoints is
$\varphi(a)\sum_{d\mid b}\varphi(d)=\varphi(a)b$. Remove $y$
and, when present, 1. A subscript on $V$ restricts the proper
divisor $d$ only.

Fix $0<\epsilon<.05$ and a constant $A_0\ge1$. All assertions
hold for sufficiently small fixed $c>0$ depending on these
constants. A record through $R\le D^4$ at a label gives its
valuations at all primes $p\le R$, capped at
$1+\lfloor\log_p D^4\rfloor$. A zero label gets the cap.
Unless otherwise specified, estimates are uniform in the
parameters and in all functions bounded in modulus by one.
One may insert an interval indicator on the rows in the
exponential sums, keeping normalization by $N$.

### Theorem 1. Middle bits after affine subtraction

Let $\mathcal C$ be the record through $D^4$ at any at most
$A_0J$ prescribed integer affine forms of $r$. For integers
$$
       (.4+\epsilon)m\le n\le(.6-\epsilon)m,\qquad
       k\ne0,\qquad v_2(k)\le\epsilon m/4
$$
and any $|G(\mathcal C)|\le1$,
$$
 \boxed{\displaystyle
     \left|\mathbb E_r G(\mathcal C)e(k\varphi(z)/2^n)\right|
                    \le \exp(-\Omega(J)).}                     \tag{2}
$$
In particular this covers $1\le|k|\le X^{\epsilon/4}$.
There is no restriction on the start or residue class of $z$.

For sufficiently small fixed $\nu>0$ put
$s_0=\lfloor\nu m\rfloor$, $Q_0=2^{s_0}$ and disclose
$$
       \mathcal D=(\mathcal C,r\bmod Q_0,\varphi(z)\bmod Q_0).
$$
Then, writing $B_n(y)=\lfloor Q_0\{y/2^n\}\rfloor$,
$$
 \boxed{\displaystyle
 \mathbb E_{\mathcal D}\left\|
      \mathcal L(B_n(\varphi(z))\mid\mathcal D)
          -\operatorname{Unif}\{0,\ldots,Q_0-1\}
                           \right\|_{\rm TV}\le\exp(-\Omega(J)).} \tag{3}
$$
One may use $V(z)-zF_P(z)=-\varphi(z)-\chi(z_*)$ in the
tested block as well. The disclosed data already give
$V(z)\bmod Q_0$ by (4) below.

### Theorem 2. The affine term retained against the signed low list

Use the four remote columns with actual addresses and signs
$$
 \begin{aligned}
 y_{uvj}&=t+d_0r+uh+vG+j,\qquad u,v\in\{0,1\},\\
 L&=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}
      \right\rfloor,\qquad
 B=\sum_{u,v}\sum_{j=1}^{L}(-1)^{u+v}2^{-j} V_{\le D}(y_{uvj}).
 \end{aligned}
$$
Here $G$ denotes the gap. We only require that the addresses
through $m+20J$ be distinct at a fixed row and lie in $[X,5X]$.
These properties hold in the trial since $h>2m$,
$G>2m$, $p_*\mid h$ and $p_*\nmid G+e'$ for $|e'|\le3m$,
with the starts and gaps in its specified ranges.
Call $t$ good if at most $.01J$ of the numbers $(4\Pi,t+j)$,
$1\le j\le2J$, exceed $D^{.005}$. Section 7 below verifies
that for every $\xi>0$ all but a fraction $\xi$ of the starts
in each interval of $C_\xi\sqrt m$ or more consecutive starts
are good for $C_\xi$ sufficiently large, uniformly in the
gap and step.

Let $\mathcal R$ give the record through $D^{.95}$ at the
first $20J$ slots of each column, the first $20J$ after $L$,
and at most $A_0J$ more prescribed addresses through $m+20J$.
We also allow records through $D^4$ at all addresses in
$m-J\le j\le m+20J$. Choose $z$ to be any one address
through $L$. Write $a=\log_X\gcd(z_*,d_0)$. For every good start, all integers
$$
       1\le n\le(.2+a-\epsilon)m,\qquad
       1\le |l|\le D^{.01},\qquad k\in\mathbb Z
$$
and any real $\lambda$ and $|W(\mathcal R)|\le1$, we have
$$
 \boxed{\displaystyle
   \left|\mathbb E_r W(\mathcal R)
      e\big(lB+kV(z)/2^n+\lambda V_{\le D}(z)\big)\right|
                           \le\exp(-\Omega(J)).}                 \tag{T}
$$
The choice $\lambda=-k/2^n$ inserts just $kV_{>D}(z)/2^n$.
For a slot $j=n$ and $k=(-1)^{u+v}l$ this restores that
entire address in the original harmonic. Any reference adds
a constant rotation. Section 10 discusses the true omitted
turns and limitations.

## 2. Arithmetic and records

Set
$$
 \begin{gathered}
 g=(z_*,d_0),\quad H=d_0/g,\quad x=z_*/g,\qquad
 w=z/g=x+Hr,\quad (x,H)=1,\quad C=gF_P(g),\\
 a=\log_X g,\qquad \gamma=.1/\ln2<.145,\qquad
 \tau=d_0N/X,\qquad \delta=\epsilon/20,\quad Y=X^{.2+\delta}/g.
 \end{gathered}
$$
The prime number theorem gives $d_0=X^{\gamma+o(1)}$, so
$0\le a\le\gamma+o(1)$, $\tau=X^{-.2+\gamma+o(1)}$,
$H/\tau=X^{.2-a+o(1)}$, $Y>X^{.055}$.
Since $\Pi\mid d_0$ we have $C\in\mathbb Z$ and
$$
       V(z)=Cw-\varphi(z)-\chi(g),\qquad
       v_2(C)\le v_2(\varphi(g))=o(m),\quad v_2(H)\le3.         \tag{4}
$$
The only possible extra prime in $g$ beyond $P$ is $p_*$.
To see the uniform little-oh bound, sum $v_2(p-1)$ over
$p\le P$, using $O(m/\ln m)$ primes for each of the first
$\lceil\log_2\ln m\rceil$ levels and $O(m/2^i)$ possible
integers at each higher level $i$. The extra prime costs
$O(\ln m)$ and the prime 2 in $g$ costs $O(1)$.

### A periodic approximation in the actual variable

Here and below $T=\exp(C_0 J^2)$ for a sufficiently large
constant independent of $c$ and $X$. For any function $F$ of
the capped records at $O(J)$ integer affine forms in a variable
$s$, of norm at most one, there is a periodic expansion
$$
    \widetilde F(s)=\sum_\alpha c_\alpha e(\alpha s),
    \qquad \operatorname{den}(\alpha)\le T,\qquad
    \sum_\alpha\|c_\alpha\|\le T.                               \tag{5}
$$
This holds also with values in a finite-dimensional normed
space, independently of its dimension. In the model of independent
uniform prime residues of $s$ to the required depths the $L^2$
norm of $\|F-\widetilde F\|$ is $\exp(-\Omega(J))$. On every
integer interval $I$,
$$
    \sum_{s\in I}\|F(s)-\widetilde F(s)\|
             \le |I|\exp(-\Omega(J))+O(T).                     \tag{6}
$$
If all caps at 2 are reduced to $K+1$, each denominator in
(5) has 2-part at most $2^{K+1}$.

Here are details. For a form $As+B'$ at a prime $p$, first
remove deterministic levels. If $A=0$ or $v_p(B')<v_p(A)$
the value is fixed. Otherwise divide by $p^{v_p(A)}$ before
testing further levels. Each additional level $j$ now tests
one residue modulo $p^j$ up to the remaining cap. At a given
prime let the evaluation at depth $j$ retain at most $j$
additional levels at each label. Expand by taking depth zero
and the successive differences between depths $j$ and $j-1$.
A difference has operator norm at most two on bounded tests
and vanishes unless some form hits level $j$.

Use blocks $2^{u/2}<p\le2^u$ beginning at $u=4J$ and
halving until $1\le u<2$. In each block retain terms with
sum of depths at most $R=\lceil C_1J\rceil$. A positive
majorant for the block error is
$$
   E_u=\sum_{\sum j_p=R+1}\,
         \prod_{p:j_p>0}2\mathbf1_{\{\text{a form hits level }j_p\}}.
$$
Indeed expand the primes in order until the first one taking
the sum past $R$. For that prime the entire tail telescopes
to the difference between full depth and the remaining
budget. Its support requires the first level beyond the
budget. Leave later primes exact. Across blocks the error
is bounded by $\prod_u(1+E_u)-1$, by writing each truncated
block as full evaluation minus its error.

For $1<\zeta<\sqrt2$ the two hit requirements at a prime
in $E_u^2$ at levels $i,j$ have probability at most
$O(J)p^{-\max(i,j)}$ if $i+j>0$. Hence
$$
 \mathbb E E_u^2\le
 \zeta^{-2(R+1)}
 \prod_{p\text{ in block}}
 \left(1+O(J)\sum_{i+j>0}
        \frac{\zeta^{i+j}}{p^{\max(i,j)}}\right)
 \le \zeta^{-2(R+1)}\exp(O(J)).
$$
We used the bounded reciprocal prime sum in each block.
Independence across blocks and the triangle inequality in
$L^2$ prove the claimed model error for large $C_1$.

The product of moduli in each term is at most
$\prod_u 2^{u(R+1)}=\exp(O(J^2))$. The number of depth
lists has the same bound, by encoding each block by up to
$R+1$ primes with repetition. Difference factors cost at
most $2^{O(J\ln J)}$. Expanding into single residue indicators
costs at most another factor equal to the product of moduli.
Every such indicator has Fourier coefficient norm one. This
proves (5), including its 2-part assertion. Counting each
residue class in the positive majorant with rounding error
at most one proves (6) on increasing $C_0$. This proof
also works if the original slopes have large prime factors.

### Two-variable summation conventions

We will sum products $w=buv$ in dyadic ranges
$u\asymp U,v\asymp V$ with $gbUV\asymp X$, fixing $b$
for the moment. In the bilinear applications
$$
            U_0=\tau U/H,\qquad V_0=\tau V/H
$$
are at least fixed positive powers of $X$. The condition
$buv\equiv x\bmod H$ requires all factors to be units and
matches each residue class of $u$ to a unique class of $v$.
Split the two dyadic intervals into intervals of lengths
$\asymp\tau U,\asymp\tau V$. For each interval of $u$ only
$O(1)$ intervals of $v$ can meet the physical range of $gbuv$,
whose relative width is $O(\tau)$. Thus $O(H/\tau)$ rectangles
suffice, each with progression indices $i,j$ in consecutive
intervals of lengths $O(U_0),O(V_0)$. Their bounding volumes
sum to $O(U_0V_0 H/\tau)=O(N/b)$.

We use separated weights, products of bounded functions of
the two variables. The exact row range imposes an interval
of $v$ depending on $u$. It has an expansion into separated
weights of total coefficient mass $O(m)$, by the Fourier
expansion of each endpoint inequality on a circle of length
$\lceil 100X\rceil$, clamping endpoints to the dyadic range.
An inequality between integer functions of $u$ and $v$ of
size at most $5X$ has the same expansion, using their difference.
In either case the nonzero signed Fourier index $j'$ has
normalized coefficient $O(1/|j'|)$ by the geometric sum.
One may extend capped record formulas to the whole rectangle
before enforcing the exact interval.

In the coordinates $u=u_0+Hi$, $v=v_0+Hj$ we have
$$
   r=(bu_0v_0-x)/H+bv_0 i+bu_0 j+bH i j.                       \tag{7}
$$
A mode in $r$ of denominator $t'\le T$ therefore separates at
cost at most $t'$ by fixing $i\bmod t'$. The total cost of
using (5) in $r$ is at most $T^2$. We will use a different
order of expansion for (T).

## 3. Factorizations and exceptional rows

We write $P^+(d),P^-(d)$ for largest and least prime factors,
with $P^+(1)=1$, $P^-(1)=\infty$. A complete prime power
of $w$ at $p\mid w$ means $p^{v_p(w)}$. Since $w=x+Hr$
is in a unit class, divisibility by $d$ has probability
$1/d+O(1/N)$ if $(d,H)=1$ and zero otherwise.

Outside a set of rows of power-saving probability we have both
of the following properties.

* Every complete prime power of exponent at least two is
  at most $\min(Y,X^{.18})$. Indeed for any threshold $Z$
  the sum of reciprocals of prime powers of exponent at
  least two in $(Z,5X]$ is $O(m/\sqrt Z)$ by summing dyadic
  intervals. The rounding cost is $O(m\sqrt X/N)$.
* The part of $w$ supported through $m^4$ is at most $X^{.2}$.
  Otherwise it supplies a divisor in $(X^{.2},m^4X^{.2}]$.
  Use
  $$
    \sum_{P^+(d)\le m^4} d^{-.9}
       =\prod_{p\le m^4}(1-p^{-.9})^{-1}\le\exp(O(m^{.4})).
  $$
  This gives probability at most $X^{-.02+o(1)}+O(m^4 X^{.2}/N)$.

In particular the part on primes beyond $m^4$ exceeds $X^{.65}$
for such rows. When successively multiplying the complete prime
powers in decreasing order of their **primes**, there is a unique
first crossing $v$ of $X^\beta$ for $\beta=.4$ or $.41$.
With $w=uv$ it satisfies
$$
  v\ge X^\beta,\qquad P^+(u)<p=P^-(v),\qquad
  v/p^{v_p(v)}<X^\beta,\qquad p>m^4.                             \tag{8}
$$
Conversely these conditions specify at most one split even on
exceptional rows. In this split $(gu,v)=1$ and
$\varphi(z)=\varphi(gu)\varphi(v)$. All conditions in (8)
are one-variable tests except the ordering inequality, handled
by §2.

### A multiplicity estimate for Theorem 1

Write $\omega,\Omega$ for the number of distinct prime factors
and the number counted with multiplicity. For any integer $b\ge1$
put $f(b)=\varphi(gb)/\varphi(g)$ and $f_0(b)=\varphi(b)$.
Both are integers at most $b$. A complete prime power $p^j$
contributes $p^j$ to $f$ if $p\mid g$, and $p^{j-1}(p-1)$
otherwise. For $f_0$ it always gives the latter value.

Let $s=\lfloor J/\ln m\rfloor$. Except on $\exp(-\Omega(J))$
of the original rows, simultaneously for all $b\mid w$ of size
at most $X^{.76}$,
$$
     \omega(b)\le s,\qquad
     \max(\Omega(f(b)),\Omega(f_0(b)))\le 4J^2/\ln m .             \tag{9}
$$
Indeed if $\omega(w)>s$, its smallest $s'=\lfloor s/3\rfloor$
distinct primes have product at most $(5X)^{1/3}$. The union
bound by these products gives probability
$$
     \le (O(\ln m))^{s'}/s'!+O(X^{1/3}/N)=\exp(-\Omega(J)).
$$
No prime has exponent above $J$ in $w$ apart from probability
$O(2^{-J}+m\sqrt X/N)$ by summing reciprocal powers and
rounding. Each prime $p\le X^{.76}$ dividing $w$ also satisfies
$\Omega(p-1)\le J$ except on a set of the asserted probability,
since, with $\zeta=3/2$,
$$
   \sum_{\substack{p\le X^{.76}\\\Omega(p-1)>J}}\frac1p
       \le\zeta^{-J}\prod_{\ell\le X,\ \ell\ {\rm prime}}
                       (1-\zeta/\ell)^{-1}
       \le \zeta^{-J}m^{O(1)}.
$$
Here the extra rounding cost is $O(X^{.76}/N)$. The formulas
on complete prime powers give (9).

Among $b\le X^{.76}$ satisfying (9), each integer has at most
$\exp(O(J^2))$ preimages under either map. For an output $d$,
distribute its prime factors among at most $s$ ordered groups
in at most $s^{\Omega(d)}$ ways for each group count, allowing
empty groups. For each group value, fixing the exponent $j$
determines at most one prime in each of the two formulas by
monotonicity. There are $O(m)$ possibilities per group, giving
the bound $(s+1)(O(m))^s s^{4J^2/\ln m}$. This includes $b=1$.

We always first impose any needed one-variable conditions of
(8), (9) and the size bounds derived below on decompositions
that are unique even on the rows they retain from the exceptional
set. Dropping the other exceptional-set tests then costs at
most the original exceptional mass. In particular these errors
are charged on the bounded original test, before expanding a
record or a prime indicator.

## 4. Middle bits on rows admitting a balanced split

For (2) reduce $k\varphi(g)/2^n$ to $k'/Q$. By (4),
$$
     k'\text{ odd},\qquad
     X^{.4+\epsilon/2}\le Q=2^{n-v_2(k\varphi(g))}
                           \le X^{.6-\epsilon+o(1)} .           \tag{10}
$$
Only these properties of the reduced fraction are used.
We handle three cases, distinguished by the primes in $w$.

First suppose $P^+(w)\le X^{.61}$ and at most one distinct
prime exceeds $Y$. Take (8) with $\beta=.41$. We may impose
$$
                 X^{.41}\le v\le X^{.61+\delta}.
$$
Indeed only the first prime can exceed $Y$, and then it occurs
to exponent one outside the exceptions. If it crosses by
itself it is at most $X^{.61}$. Otherwise the last factor at
the crossing is at most $Y$. If $v>X^{.59}$ we can further
impose $P^-(v)>X^{.18}$ since the last complete prime power
then exceeds $X^{.18}$ and must be a prime off the exceptional
set. The case selection on the primes of $w$ splits into
boundedly many separated conditions on $u,v$. Impose (9) on
both factors, each at most $X^{.76}$.

Apply (5) to the bounded record multiplier in $r$. Equation
(6) costs $\exp(-\Omega(J))+O(T/N)$ on the original sample.
Use §2 with $b=1$ and separate its frequencies via (7).
The remaining phase in each rectangle is
$$
                        e(k'f(u)f_0(v)/Q).
$$
For any bounded separated weights the sum is at most
$$
 \exp(O(J^2))\sqrt{Q U_0 V_0 (1+U/Q)(1+V\Delta/Q)},               \tag{11}
$$
where $\Delta=1$ for $v\le X^{.59}$ and $\Delta=\tau$ for
$v>X^{.59}$, after splitting at that boundary.
In fact on the latter set
$|v-\varphi(v)|\ll VX^{-.18}$ by the least-prime restriction.
Thus the outputs of $f_0$ in the rectangle lie in an interval
of length $O(\tau V)$. In general use $f(u)\le u$, $f_0(v)\le v$.
Group each vector of weights by its image modulo $Q$.
The squared norm of a grouped vector is at most the input
count times the maximum multiplicity modulo $Q$, bounded by
§3 and the corresponding output interval. The $Q$-point
matrix $(e(k'ij/Q))$ has operator norm $\sqrt Q$ by orthogonality.
This proves (11).

Squaring and normalizing by $(U_0V_0)^2$ gives, apart from
$\exp(O(J^2))$, the bound
$$
           \ll (H/\tau)^2
               \left(\frac Q{UV}+\frac1V+
                              \frac{\Delta}U+\frac{\Delta}Q\right).
                                                                    \tag{12}
$$
The first and last terms save $X^{-\epsilon/2+o(1)}$ or
better by (10) and $UV\asymp X^{1-a}$. The second is
$O(X^{-.01+o(1)})$ since $V\gg X^{.41}$. The third has this
same saving if $v\le X^{.59}$ by $U\gg X^{.41-a}$. For larger
$v$ use $U\gg X^{.39-\delta-a}$ and the extra $\tau$, giving
$O(X^{-.045+\delta-a+o(1)})$. Thus the estimate has a fixed
power saving before the $\exp(O(J^2))$ loss. Taking $c$
sufficiently small absorbs that loss, the cost $T^2$ of the
record, and all polynomial factors in $m$ from dyadic summation
and separation. Rectangle volumes total $O(N)$ per dyadic pair.

## 5. Two large factors and the largest-prime case

Suppose next that $P^+(w)\le X^{.61}$ and two or more distinct
primes exceed $Y$. Write $w=bde'$ for its largest two primes
$d>e'>Y$ with $P^+(b)<e'$. Off the exceptions these primes
are simple, so this choice is unique and
$$
  b\ll X^{.6+a-2\delta}<X^{.76},\qquad
  \varphi(z)=\varphi(g)f(b)(d-1)(e'-1).
$$
Use (9) on $b$. At fixed $b$ the two linear terms and the
constant in $(d-1)(e'-1)$ separate. The prime indicators
are bounded one-variable weights. Use the bilinear estimate
below with the order conditions separated as in §2.

In the remaining case $p=P^+(w)>X^{.61}$, write $w=bp$.
Here $b\ll X^{.39-a}$, so $p$ is simple and exceeds every prime
of $gb$. Use (9) on $b$ and
$\varphi(z)=\varphi(g)f(b)(p-1)$. For the primality test
use the following convolution identity with $W=Y$,
$$
  \Lambda=\mu_{\le W}*\log-\mu_{\le W}*\Lambda_{\le W}*1
                     +\Lambda_{\le W}+\mu_{>W}*\Lambda_{>W}*1.  \tag{13}
$$
Here $\Lambda$ is the von Mangoldt function, $\mu$ is the
Möbius function, and $\log$ denotes the natural logarithm.
The identity follows from $\log=\Lambda*1$ and
$\mu*1=\mathbf1_{\{1\}}$. Extend the prime phase throughout
this summation by using $f(b)(de'-1)$ in place of
$f(b)(p-1)$. In the first two terms combine the short factors
into $d\le Y^2$ leaving $e'$ as the running variable. The
$d$-coefficient is $O(m)$ by $\sum_{j\mid d}\Lambda(j)=\ln d$,
and there may be a factor $\ln e'$. These are Type I sums.
The third term vanishes. The fourth term has both $d,e'>Y$
and separated weights $\mu(d)$ and
$\sum_{j\mid e',\,j>Y}\Lambda(j)\le\ln e'$. This is Type II.
All estimates are uniform with any added interval on $de'$,
so partial summation removes the logarithm on primes.
Before doing so we may remove higher prime powers at cost
$$
     O\left(m^2\sum_{b\ll X^{.39-a}}\sqrt{X/b}\right)
                                      \ll m^2 X^{.695}.
$$
This comparison uses the original bounded test, or one may
absorb its expansion cost $T$. In both cases of this section
apply (5) in $r$ before the bilinear or linear estimates, so
(6) is charged once on original rows.

### Bilinear estimate

Use dyadic scales $B_1,D_1,E_1$ for $b,d,e'$ with
$gB_1D_1E_1\asymp X$. In Type II and the two-prime case, for
fixed $b$ use the rectangles of §2 with
$$
       D_0=\tau D_1/H,\qquad E_0=\tau E_1/H,\qquad
       D_0,E_0\gg X^\delta,\qquad B_1D_0E_0\asymp X^{.6+a}.
$$
After separating the record mode and other conditions the
only joint phase in the progression indices $i,j$ of $d,e'$
is $e(k'H^2 f(b)ij/Q)$. Cauchy in $j$ removes its one-variable
weight. Expanding the square in $i$ and summing geometrically
in $j$ bounds the squared sum divided by $(D_0E_0)^2$ by
$$
 \ll \frac1{D_0}+\frac1{D_0}
       \sum_{1\le l\ll D_0}
        \min\left(1,\frac1{E_0\|k'H^2 f(b)l/Q\|}\right).          \tag{14}
$$
Here and below $\|x\|$ is distance to the nearest integer,
and a zero distance gives the bound one. The estimate is
independent of the rectangle, classes, and bounded separated
weights.

Average (14) over eligible $b$ with normalization $B_1$.
Each positive integer $f(b)l\ll B_1D_0$ occurs at most
$\exp(O(J^2))X^{o(1)}$ times by (9) and the elementary divisor
bound. For the latter, for each $\eta>0$ use $j+1\le p^{\eta j}$
for all sufficiently large primes and a constant times this
bound for each smaller prime. Since $(k'H^2,Q)\le64$, on a
full block of $Q$ integers the sum of the minimum in (14)
is $O(1+Qm/E_0)$ by the harmonic sum on the dyadic grid.
Thus the contribution of the second term is at most
$$
    \exp(O(J^2))X^{o(1)}
      \left(\frac1{B_1D_0}+\frac1Q\right)(1+Qm/E_0).
$$
Every term saves a fixed power before the exponential factor,
using $Q/(B_1D_0E_0)\ll X^{-\epsilon-a+o(1)}$.
Take square roots by Cauchy in the average. The total bounding
volume is $O(B_1D_0E_0H/\tau)=O(N)$. This proves the required
saving even with the separation and record costs for small $c$.

### Linear estimate

For Type I, $D_1\ll Y^2$, $B_1\ll X^{.39-a}$, and at
fixed $b,d$ the variable $e'$ has one class modulo $H$ if
$(bd,H)=1$, and no terms otherwise. Its available progression
length is bounded by a constant times
$$
        E_0=\tau E_1/H\asymp N/(B_1D_1)
                                      \gg X^{.01-2\delta+3a}.
$$
For a record mode of denominator $t'\le T$ split the progression
index by its class modulo $t'$. The mode is then constant.
The geometric sum, normalized by $E_0$, is bounded up to a
constant by
$$
     \min\left(1,\frac{t'}{E_0\|k'Ht'f(b)d/Q\|}\right).
$$
This applies on subintervals and includes the logarithmic
weight at cost $O(m)$ by partial summation. If
$B_1D_1\ge X^\delta$, sum over $f(b)d$ as in (14).
The bound averaged with normalization $B_1D_1$ is
$$
   T^{O(1)}\exp(O(J^2)) X^{o(1)}
   \left(\frac1{B_1D_1}+\frac1Q\right)(1+Qm/E_0).
$$
The possible common factor with $Q$ is at most $8t'$.
Since $B_1D_1 E_0\asymp N$, this suffices. If
$B_1D_1<X^\delta$, the positive integer $f(b)d\ll X^\delta$
cannot yield a zero distance, as $Q>8t'f(b)d$ for small $c$.
Use $O(t'Q/E_0)$, again a power saving before the $T$ loss.
This finishes (2).

## 6. The conditional middle block

For clarity, the power savings of §§4–5, before the costs
$T^{O(1)}\exp(O(J^2))$ and polynomial factors in $m$, may be
taken as $X^{-\delta/3}$ on normalized sums for sufficiently
large $X$. This follows from (12), (14) including its diagonal,
and the linear estimate. All frequency dependence in these
arguments is via (10) and the bound on the row denominator.
We use this margin to prove (3).

Test against any bounded function of $\mathcal D$ and the
block index. Subtract its uniform-bin mean for each value
of $\mathcal D$. Apply (5) in the small-prime record, treating
the two low residues and the tested block index as formal
arguments, with the supremum norm on their joint table.
The error (6) and the original exceptional-set probabilities
are thereby paid just once. Every retained coefficient table
still has zero mean in the block index.

For each such table expand by the two disclosed residue
indicators and by the $Q_0$ block indicators. The latter are
intervals of length $2^{n-s_0}$ on the group of residues
of $\varphi(z)$ modulo $2^n$. Their exact finite Fourier
coefficient norm is $O(m)$ by the geometric sum. The zero
mode cancels by subtraction of the uniform mean. For each
other contributing frequency $k$, one has $v_2(k)<s_0$,
because the geometric sum vanishes when $2^{s_0}\mid k$
and $k\not\equiv0\bmod 2^n$. The disclosed low residue of
$\varphi(z)$ adds a multiple of $2^{n-s_0}$ to $k$, preserving
this valuation when $\nu$ is small. The indicator of the
row residue increases the periodic denominator to at most
$TQ_0$. Each singleton indicator has Fourier norm one.
The additional cost is at most $m^{O(1)} Q_0^{O(1)}$ including
the increase in denominator in §§4–5. Choosing $\nu$ and $c$
sufficiently small absorbs these factors into the power
savings. Duality gives (3). A fixed integer translation and
a reflection of the tested integer preserve the Fourier
argument, proving the assertion for $V(z)-zF_P(z)$ as well.

## 7. The signed low phase and its resonant coefficients

For the rest of the proof we work towards (T).
Write $B'$ for $B$ stopped at $20J$ in each column.
The uniform cost in the exponent, including $l$, is
$O(D^{2.01}2^{-20J})$, since
$\sum_{d\le D}\varphi(d)\le D^2$. Keep the prescribed
single-address low term exactly.

For $1\le j\le2J$ put
$$
       a_j=\prod_{p\le P}p^{v_p(y_{00j})},\qquad
       a_j^0=(4\Pi,t+j).
$$
The second number gives the deterministic levels of the
first since $d_0=4p_*\Pi$. For an interval of $M$ consecutive
integers,
$$
      \sum_x\ln(4\Pi,x)\le \ln(4\Pi)+O(M\ln m).
$$
This follows by counting at most $M/p^l+1$ multiples of each
$p^l\mid4\Pi$. On enlarging a start interval by $2J$ and
counting each position at most $2J$ times, the number of
starts failing the good-start condition is
$O((m+(M+2J)\ln m)/J)$. This proves the density assertion of
§1 on choosing $C_\xi$ sufficiently large.

Let $E$ be the event that at least $.05J$ slots satisfy
$$
                   .25J\le j\le .4J,\qquad a_j\le D^{.01}.
                                                                    \tag{15}
$$
At a good start $\Pr_r(E^c)\le\exp(-\Omega(J))$.
Indeed the test is determined by capped records. In the
independent prime model for $r$ we can extend all valuations
to define the $a_j$ without caps. At each $p\le P$ the slots
with possible extra levels are those for which
$p^{v_p(d_0)}\mid t+j$. After dividing by this power they
form an interval of at most $2J$ consecutive arguments with
one uniform random shift at $p$. Put $u=\lfloor\log_p(2J)\rfloor$.
Through the first $u$ additional levels the contribution to
$\sum_{j\le2J}\ln(a_j/a_j^0)$ is deterministically
$O(J\ln m)$ in total, by counting at most $2J/p^i+1$ hits
per level. Levels $u+i$, $i\ge1$, hit at most one slot and
have probability at most $2J/p^{u+i}$ of a hit. With
$\lambda_0=1/\ln m$ the exponential moment of this latter
contribution at one prime is at most
$$
            1+\frac{2J(p^{\lambda_0}-1)}
                         {p^{u+1}(1-p^{\lambda_0-1})}.
$$
Since $\sum_{p\le P}(p^{\lambda_0}-1)/p=O(1)$, independence
gives
$$
 \mathbb E\exp\left(\lambda_0\sum_{j\le2J}\ln(a_j/a_j^0)\right)
                                                     \le\exp(O(J)).
$$
Failure of (15) at the required number of slots forces this
sum of logarithms to exceed a positive constant times $J^2$.
The exponential moment therefore suffices. Transfer the
bounded test to the actual progression by (5)–(6), since the
difference of the two means for the periodic polynomial is
$O(T^2/N)$ by the geometric sum. Take $c$ small.

Choose a small fixed $c_1>0$ and put $K=\lfloor c_1J\rfloor$.
Require also that none of the $O(J)$ distinct addresses
used in $B'$, the record, the good-slot test or the chosen
low term has 2-adic order above $K$. The cost on actual rows
is $O(J(2^{3-K}+1/N))$ since $v_2(d_0)=3$.
Let $F(r)$ be zero on failure of either requirement, and
otherwise set
$$
            F(r)=W(\mathcal R)e(lB'+\lambda V_{\le D}(z)).
$$
It is a bounded function of the capped records through $D^4$
at the indicated labels, using cap $K+1$ at 2. For an eligible
divisor through $D$ its label must divide correctly at all
primes of the divisor and the divisor must contain the entire
part of that label on primes through $P$. These tests are
decided by the caps, including when that entire part exceeds
$D$. In defining the record function outside the actual rows
use these same small-divisor tests.

### Substitution and a coefficient bound

Write the retained addresses as $z+\Delta_j$, now indexing
the distinct labels by $j$ and keeping their slot numbers
separately. For any positive integers $A,A',H'$ and integer
$v_0$ of size $X^{O(1)}$ substitute
$$
     z=A(v_0+H's),\qquad
     \text{or in a second copy}\quad z'=A'(v_0+H's),
$$
with the same shifts $\Delta_j$. The record formulas make
sense at all integer $s$. For the two-copy estimate exclude
the ratios
$$
     A'/A=\Delta_l/\Delta_j,\qquad \Delta_j\Delta_l\ne0.          \tag{16}
$$
These cost $O(J^2)$ possibilities for $A'$ at each $A$.
In the remaining pairs the testing forms (15) in the first
copy have distinct roots from every other form, except
possibly the shared root with shift zero. Ignore this slot
and the prescribed address itself in the test for contraction.

Let $\widetilde F_A,\widetilde F_{A'}$ be the approximations
(5) made separately in $s$. For either $\widetilde F_A$ or
$\widetilde F_A\overline{\widetilde F_{A'}}$ each combined
Fourier coefficient at a given rational frequency has modulus
at most
$$
                             \exp(-c_2J)                          \tag{17}
$$
for some $c_2>0$ independent of sufficiently small $c_1$.
For the product the denominators and total Fourier norm are
at most $T^2$ and the 2-part is still at most $2^{K+1}$.
Even for excluded ratios all coefficients are $O(1)$ by
the model $L^2$ bound and Cauchy. To prove (17), observe
that the coefficient is the independent-model expectation
against its character by the Chinese remainder theorem.
The replacement by the original functions costs
$\exp(-\Omega(J))$ in that expectation, including for the
product by the two $L^2$ bounds in §2.

Expose the prime coordinates in the denominator of the
character, all primes outside $(D^{.97},D]$, and the primes
dividing any slope or any nonzero determinant between forms.
The exclusions inside the band cost only $m^{O(1)}$ primes,
since all integers involved have logarithm $m^{O(1)}$.
For the remaining primes also reveal whether any terminal
label recorded through $D^4$ is hit, and if so expose that
prime completely. There are $O(J)$ such labels. Before
revelation the expected number of such primes is $O(J)$
by the bounded reciprocal mass of the band. The hit indicators
are independent, so the probability of more than $J^2$ such
primes is $\exp(-\Omega(J))$, by taking their exponential
moment at one. Ignore this exception.

All record multipliers, 2-adic tests and good-slot indicators
are now known. Conditional independence across remaining
primes $q$ is preserved. Their residues are conditioned to
miss the terminal labels only. Each remaining testing label
has hit probability $(1+O(J/q))/q$, since its root is
distinct from all other roots modulo $q$. No label is hit
with probability $1-O(J/q)$. A divisor through $D$ contains
at most one such prime and cannot contain its square. Thus
the remaining phase is a sum of independent prime contributions,
even with the prescribed low term present.

At a slot of (15) in the first copy, now writing $j$ for
the slot number, take
$$
     v_*=\lfloor .015J\rfloor,\qquad D2^{-v_*}/a_j<q\le D/a_j .
$$
These primes lie in the band. Their reciprocal mass is
$\gg1$ by the prime number theorem on each of the $v_*$
dyadic intervals, even after the polynomially many exclusions.
If $q$ hits this slot its increment relative to no hit is
$$
      l\,2^{-j}(q-1)w_{j,b'},\qquad b'=\lfloor D/q\rfloor,\qquad
      w_{j,b'}=\sum_{\substack{d'\le b',\ d'\mid y_{00j}\\
                                a_j\mid d'}}\varphi(d').
$$
Divisibility means the corresponding model test. The increment
uses the first column's positive sign and includes $d'=1$
when allowed. The weight is exposed and
$1\le w_{j,b'}\le(b')^2$, $b'\le D^{.025}$.
The reduced denominator $M'=2^{j-v_2(lw_{j,b'})}$ lies
between $D^{.18}$ and $D^{.4}$. At most $2\eta M'+2$ classes
of $q\bmod M'$ give distance at most $\eta$ from an integer,
for any fixed small $\eta>0$.

For use here, each odd class in $(D/(b'+1),D/b']$ contains
$O(H_{b'}/(M'\ln D))$ primes, where
$H_{b'}=D/(b'(b'+1))\gg D^{.95}$.
Indeed take $Z=D^{.05}$ and let $d,r'$ below range over odd
squarefree integers at most $Z$. Set
$S=\sum_d1/\varphi(d)\gg\ln Z$ by the odd harmonic sum and
removal of odd square factors, using
$\sum_{j\ge3,\ j\ {\rm odd}} j^{-2}<1$. Define sieve weights by
$$
          \sum_{r':d\mid r'}\lambda_{r'}/r'
                                  =\mu(d)/(\varphi(d)S).
$$
Inversion gives $\lambda_1=1$, $|\lambda_d|\le d$.
The primes counted exceed $Z$ and are majorized by
$(\sum_{d\mid q}\lambda_d)^2$. Counting multiples in the odd
class gives
$$
     \frac{H_{b'}}{M'}\sum_{d,r'}
                 \frac{\lambda_d\lambda_{r'}}{[d,r']}+O(Z^4)
                    =\frac{H_{b'}}{M'S}+O(Z^4),
$$
by expanding $(d,r')$ as the sum of totients of its divisors.
Since $H_{b'}/M'\gg D^{.55}$ this proves the bound.

Summing bad reciprocal masses over the exact integer range
$a_j\le b'<a_j 2^{v_*}$ gives at most
$$
         O\left(\frac{\eta+D^{-.18}}{\ln D}
                 \sum_{a_j\le b'<a_j2^{v_*}}\frac1{b'}\right)
                              =O(\eta+D^{-.18}).
$$
Take $\eta$ small. At each testing slot a positive reciprocal
mass has increments bounded away from integers. For each
prime compare those hits with its no-hit outcome in
$1-|\mathbb E e(T')|^2=\mathbb E(1-\cos(2\pi(T'-T'')))$
for independent copies of its contribution. The comparisons
are disjoint and nonnegative even when ranges overlap.
There remain $\gg J$ good slots if the first copy is nonzero.
Multiplication over primes proves (17).

### Consequence on progressions

For any real $\theta$, both the single function and the
nonexceptional two-copy product $F_*$ before periodic
approximation satisfy
$$
          \left|\sum_{s\in I} F_*(s)e(\theta s)\right|
             \le |I|\exp(-\Omega(J))+T^{O(1)}.                   \tag{18}
$$
One can apply (5) directly to the bounded product for this
conclusion, using the same model proof of (17). This avoids
any interval error involving two unbounded approximations.
Distinct rational frequencies have spacing at least $T^{-2}$.
Use (17) at the at most one within $1/(3T^2)$ of $-\theta$
and sum the others by the geometric bound and (5).
Then apply (6). The coefficient estimate for the product
of **separate** approximations will be needed in §9.

## 8. The signed estimate on rows with a large prime

On $P^+(w)>Y$ write $z=bp$ with $p=P^+(w)$.
Since $p>Y$ exceeds all primes of $d_0$, we have $g\mid b$,
$(b/g,H)=1$. We may require $p>P^+(b)$ by the square
exception of §3. At fixed $b$ the expression
$$
                    C(b/g)p-\varphi(b)(p-1)-\chi(g)
$$
equals $V(bp)$ and is affine in $p$. We need to multiply
$F$ by its exponential with coefficient $k/2^n$. The
following argument works for any fixed real slope for each $b$.

For a bilinear sum with $z=b_0uv$, $g\mid b_0$,
$(b_0/g,H)=1$ and $b_0UV\asymp X$ as in §2, suppose
$U_0,V_0\gg X^\sigma$ for fixed $\sigma>0$. Use bounded
separated weights, a twist affine in $v$ for each $u$, and
the factor $F$ at that address. In each rectangle the
normalized sum is $\exp(-\Omega(J))$ for small $c$.
Indeed Cauchy in the progression index of $v$ removes its
weight. In the resulting sum over $u,u'$ the twist remains
affine in that index and (18) applies with $A=b_0u,A'=b_0u'$,
$H'=H$. For $O(J^2)$ choices per $u$ use the trivial bound.
The sum squared divided by $(U_0V_0)^2$ is therefore
$$
       \ll J^2/U_0+\exp(-\Omega(J))+T^{O(1)}/V_0 .
$$
Exact physical range and order tests may be separated as
in §2. Thus the total per dyadic pair is
$O((Ng/b_0)\exp(-\Omega(J)))$, absorbing the polynomial costs.

For $b\ge X^{.23}$ apply this with $b_0=g$, $u=b/g$, $v=p$.
The prime indicator is the weight of $v$. We have
$U_0\gg X^{.03}$ and $V_0\gg X^\delta$. The largest-prime
and other size conditions impose only intervals or order
tests.

For $b<X^{.23}$ fix $b$ and put $R_b=Ng/b$. Here
$p\gg X^{.77}$ and the largest-prime test is automatic.
Use (13) with $W=X^{.24}$ on the prime variable, extending
its affine formula to all integers. For the first two
terms fix the short factor $d\le W^2$. The other factor
runs over one class modulo $H$ when $(d,H)=1$, in an
interval containing $O(R_b/d)$ members with
$R_b/d\gg X^{.09}$. Apply (18) with $A=bd$, $H'=H$,
using partial summation for the logarithm. The total additive
cost is $m^{O(1)}X^{.48}T^{O(1)}$, absorbed into
$R_b\exp(-\Omega(J))$ for small $c$. The third term vanishes.
For the fourth use the bilinear estimate with $b_0=b$,
both factors exceeding $X^{.24}$, hence $U_0,V_0\gg X^{.04}$.
The $O(m)$ coefficients in (13) are harmless. Removing higher
prime powers costs $O(m^2\sqrt{X/b})=o(R_b e^{-J})$, and
partial summation removes the logarithm on primes by the
same estimates on subintervals. Finally
$\sum_{g\mid b,\,b<X^{.23}}R_b\ll Nm$. This proves (T)
on the large-prime rows, with the original exceptions of
§7 still to restore once.

## 9. The signed estimate on all remaining rows

Suppose $P^+(w)\le Y$. Use (8) with $\beta=.4$ and impose
$$
              X^{.4}\le v\le X^{.6+\delta-a},\qquad
              P^+(v)\le Y.
$$
The upper bound follows off the exceptions because the
crossing power is at most $Y$. In the rectangles of §2 with
$b=1$ this gives
$$
             U_0,V_0\gg X^{.2+a-\delta+o(1)} .                     \tag{19}
$$
The remaining order and physical conditions separate at
polynomial cost. The complete phase is given by
$$
              V(z)=Cuv-\varphi(gu)\varphi(v)-\chi(g).
$$
The proof below is for $k\ne0$. When $k=0$ take $q=1$
and the two factors of this exponential to be one.

On each rectangle, for each $u=u_0+Hi$ construct
$\widetilde F_i(j)$ by (5) in $j$ with $v=v_0+Hj$,
$A=gu$ and $H'=H$. The error for the rectangle is
$O(U_0(V_0\exp(-\Omega(J))+T))$ by (6), paid before
the matrix bound. This order of expansion removes any
deterministic digits of the individual slopes. Put
$$
 q=2^{\max(0,n-v_2(kCH^2))},\quad
 M_{ij}=\widetilde F_i(j)e(kCuv/2^n),\qquad
 R_{ij}=e(-k\varphi(gu)\varphi(v)/2^n).
$$
We claim
$$
  \frac{\|M\|_{\rm op}^2}{U_0V_0}
       \ll \frac{J^2}{U_0}+
           \frac{2^{K+1}}q e^{-c_2J}+\frac{T^{O(1)}m}{V_0}.     \tag{20}
$$
Bound the norm of $MM^*$ by its maximum absolute row sum.
For a pair $i,i'$ the difference of chirp frequencies in $j$
is $b'(i-i')/q$ for some $b'$ coprime to $q$. In the product
$\widetilde F_i\overline{\widetilde F_{i'}}$ the denominator
2-parts are at most $2^{K+1}$. Exact resonance therefore
requires $q\mid 2^{K+1}(i-i')$. There are
$O(1+2^{K+1}U_0/q)$ such $i'$ at fixed $i$.
Each costs $O(V_0)e^{-c_2J}$ by (17) except for the
$O(J^2)$ ratios (16), which cost $O(V_0)$ each.

For nonresonances use the geometric sum, summing over
all rational frequencies $\theta$ modulo one of denominators
at most $T^2$, with Fourier norm at most $T^2$ for each pair.
For a fixed $\theta$, on a full block of $q$ successive
$i'$ the sum of inverse nonzero distances
$\|\theta+b'(i-i')/q\|^{-1}$ is
$O(q(T^2+\ln(2q)))$. The nearest nonzero point has distance
at least $1/(qT^2)$ and the grid spacing is $1/q$.
By (19) we have $q\le X^{.2+a-\epsilon+o(1)}\ll U_0$,
so the sum over $i'$ for each possible frequency is
$O(U_0(T^2+m))$. There are $O(T^4)$ possible frequencies.
This proves (20), allowing for varying coefficients across
the pairs.

The rank of $R$ is at most $64q$, by grouping its rows by
$k\varphi(gu)\bmod 2^n$. Indeed
$v_2(\varphi(gu))\ge v_2(\varphi(g))\ge v_2(C)$ and
$v_2(H)\le3$. The Hilbert–Schmidt norm of $R$ is
$O(\sqrt{U_0V_0})$ and neither bound increases on multiplication
by bounded separated weights. Its nuclear norm is at most
its Hilbert–Schmidt norm times the square root of its rank.
Consequently the sum of the entrywise product with $M$,
normalized by $U_0V_0$, is at most
$$
               O\left(\sqrt q\,\|M\|_{\rm op}/\sqrt{U_0V_0}\right).
$$
Choose $c_1$ small enough that $2^{K+1}e^{-c_2J}$ decays
exponentially, then $c$ sufficiently small to absorb $T^{O(1)}$
against the power margin in (19) relative to $q$.
This gives $\exp(-\Omega(J))$. Summing the bounding volumes
and paying polynomial factors as in §2 completes the estimate.
Restore the original exceptional rows, the good-slot and
2-adic exceptions and the tail of the low phase. This proves (T).

## 10. Consequences and scope

Theorem 1 permits arbitrary bounded functions of the low
proper-divisor tests through $D$ on $O(J)$ addresses as
multipliers. In particular it permits the first $20J$ slots
of $B$, and the rest costs $O(D^2 2^{-20J})$ before a
harmonic multiplier. It also permits $V_{>D}(z)-zF_P(z)$
in place of $\varphi(z)$ in (2), by changing the sign and
including the low term in the record multiplier.

Both theorems allow a fixed reference and either sign of the
actual omitted remote turn, at harmonics through $D^{.01}$
for that omission. To check the latter, include the records
through $D^4$ at $m-J\le j\le m+20J$ in all four columns,
enlarging the fixed label bound if needed. Since $L\ge m-J$
eventually, use (1) in these slots in the form
$$
      V(y)=yF_P(y)\left(1-\prod_{p>P,\ p\mid y}(1-1/p)\right)
                         -\chi(y).
$$
Replace the prefactor $y$ by its value at the first row and
truncate the product at $D^4$. The weighted absolute cost is
$O(2^J(\tau+mD^{-4}))=O(2^{-2J})$, since $X2^{-m}\le1$
and each input has $O(m)$ prime factors. The remaining
omission past $m+20J$ costs $O(2^{-20J})$ by $V(y)\le y$.
These estimates also permit restoring any prescribed subset
of terminal addresses with their genuine signed weights.
The recorded low parts are exact there.

In (T) the common upper endpoint for $n$ is
$(.2-\epsilon)m$. At starts with $4\Pi\mid t+j$ for the
selected address $y_{00j}$ one has $a=\gamma+o(1)$, giving a
larger endpoint. Such starts occur in the full scan and are
good, since at every other index $1\le j'\le2J$ the deterministic
part $(4\Pi,t+j')$ divides $|j-j'|$. One may also disclose
any block of $\lfloor\kappa J\rfloor$ consecutive bits of
$V(z)$ among its bottom $n$ bits, for sufficiently small
$\kappa>0$, in the record multiplier of (T). Indeed for each
value of the block use the exact cyclic Fourier expansion of
its interval indicator modulo the corresponding power of two,
of coefficient norm $O(m)$. This only changes $k$, which is
unrestricted. The additional cost $O(m2^{\kappa J})$ is
absorbed into the exponential saving for small $\kappa$.

Theorem 1 alone does not justify multiplying by the affine
phase $e(kCw/2^n)$ at a middle position. The disclosed row
bits in (3) do not determine it. Theorem 2 needs a nonzero
low harmonic for the resonance contraction. Neither theorem
allows an arbitrary second full nonlinear phase at another
address. Factoring $z=guv$ leaves the second argument
$guv+\Delta$, and its totient need not be a separated weight
or have the rank bound used above. In particular the estimates
do not control the intact first harmonic by themselves and
do not resolve irrationality.
