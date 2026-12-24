# A local test reading only indices coprime to a fixed product

Fix a squarefree integer $P$ divisible by two. The simplest case
$P=2$ uses **only odd-index totients**. More generally the same
test can exclude every multiple of any prescribed finite list
of primes, by including them in $P$.

There is a distinction from replacing every excluded argument
by its part coprime to $P$. In each comparison, no exact totient
is read at **any** index sharing its part coprime to $P$ with
an excluded entry of the main window. The excluded entries and
their copies on the higher rows cancel. This last omission is
per comparison. The restriction to indices coprime to $P$ holds
across the entire test, including the higher rows. A short
correction also uses small-prime divisibility, specified below.

The [prime lifts](chen-prime-lifts.md) align different dilations
at the same site. Here we align **each missing entry separately**
at its own site. The [sparse missing recurrence argument](chen-hidden.md)
can then be applied upstairs even though the missing entries
downstairs have positive density. The criterion does not require
constructing matchings, and makes no assertion of a strict return
or of odd pairing on a matched edge.

## 1. A finite comparison

Write
$$
 a_n=\varphi(n)/2,\qquad T_i=\sum_{h\ge0}2^{-1-h}a_{i+h},\qquad
 S=\sum_{n\ge1}2^{-n}\varphi(n).
$$
All arguments of $a$ below are at least three. Fix a positive
integer $q$. Use dyadic scales $X=2^j$, $j$ large, and put
$$
 B=\ln\ln X,\quad
 V=V_X=\prod_{p\mid P}p^{\lceil\log_p(32j)\rceil},\quad
 d_X=\left\lceil\log_2\left(VX\frac{\ln B}{B}\right)\right\rceil,
 \quad w=\lceil2\log_2 B\rceil .
$$
In particular $V$ is a fixed power of $j$ up to constant factors
and $d_X\sim j$. Use the constants
$$
 C=2P\varphi(P),\qquad
 \mathcal B=\{1\}\cup\{2u:u\mid P\}.
$$
For $X/2\le i\le 3X$ and $d_X\le d\le d_X+P-1$ let
$$
 \mathcal H_i(d)=\{m=i+h:0\le h<d,\ (m,P)>1\}.
$$
For each $m$ in this set choose $b_m\in\mathcal B$ and write
$$
 \lambda_m=\prod_{\substack{p\mid P\\p\nmid m}}(1-1/p),
 \qquad c_m(b)=\frac C{b\lambda_m}.
$$
These are integral weights $c_m(b)$, since $b\mid 2P$ and
the denominators from $1/\lambda_m$ divide $\varphi(P)$.
We only need the all-one choice and the choices changing
**one** $b_m$ at a time.

The expression before truncation is
$$
 G_i=q\left(CV T_i-\sum_{m=i+h\in\mathcal H_i(d)}
                 c_m(b_m) T_{b_mVm-h}\right).                 \tag{1}
$$
Define its finite version $\widehat G_i$ as follows.

* In $T_i$ take the first $d$ terms and the next $w$ terms,
  using in the latter only
  $$
   \widetilde a_n=\frac n2
       \prod_{\substack{p\le\ln X\\p\ \mathrm{prime},\ p\mid n}}
                                  (1-1/p).
  $$
* In each higher tail use its first $3j$ terms.
* Combine before evaluation. Delete $m$ from the main window
  and $b_mVm$ from its higher window, both at offset $h$. On
  every remaining higher entry $n$, write $n=u v$ where
  $u=\prod_{p\mid P}p^{v_p(n)}$ and use $\varphi(u)a_v$,
  computing the factor $\varphi(u)$ from these known powers.

For an explicit threshold let $W$ be the least common multiple
of the possible $c_m(b)$, using every noncoprime residue of $m$
modulo $P$ and every $b\in\mathcal B$. Put
$$
 K=P+4+\lceil\log_2(2P)\rceil,\qquad
 \eta=\frac{2^{-K}}{100PW},\qquad
 \epsilon_P=\frac{\eta}{6W}.
$$
A hit is
$$
                         \|\widehat G_i\|>\epsilon_P            \tag{2}
$$
where the norm denotes distance to the nearest integer.

**Criterion.** The sum $S$ is irrational if and only if for
each fixed positive integer $q$ there are hits at arbitrarily
large dyadic scales. A single comparison takes $O_P(j^2)$
exact entries, all coprime to $P$, in addition to the elementary
correction. All choices at one start can share the same higher
windows. We do not know how to force the hits.

Section 6 gives a single prescribed sequence of multipliers
in place of the quantifier over $q$.

## 2. The omissions and the truncation error

For $b\in\mathcal B$ multiplicativity gives
$a_{bVm}=bV\lambda_m a_m$. Thus the two terms deleted for $m$
cancel in (1). The remaining indices in its higher window
have the form $n=bVm+t$ with $0<|t|\le3j$. For each $p\mid P$
the $p$-part of $bVm$ is at least $32j$, so
$v_p(n)=v_p(t)$. Consequently $u\mid t$ and
$$
                       v=n/u\ge (VX/2-3j)/(3j)>4X .
$$
Here $V\ge32j$. In particular no such query can give the
part coprime to $P$ of any missing argument, since all main
arguments are below $4X$. The coprime entries read directly
in the main window cannot do so either, since dividing any
missing argument by at least two takes it below $i$.

We have uniformly $0\le\widetilde a_n-a_n\ll X/B$ on the
correction interval. Indeed at most $\ln(4X)/B$ prime factors
exceed $\ln X$. The coefficients $c_m(b)$ are bounded in terms
of $P$. Using $a_n\le n/2$ and $d\sim j$ gives
$$
 |G_i-\widehat G_i|
  \ll_{P,q} VX\,2^{-d}(1/B+2^{-w})+jVX\,2^{-3j}=o(1).       \tag{3}
$$
The correction is used to make $2^d=o(VX)$ while retaining
this absolute accuracy.

Since $T_i\equiv2^{i-2}(S-3/4)\pmod1$, rationality of $S$
makes (1) integral eventually when $q$ is its odd denominator
part. This rules out late hits by (3).

## 3. Exposing the two ends of each higher window

Conversely suppose there are no late hits for a fixed $q$.
All true expressions (1) then have norm at most $2\epsilon_P$.
Put
$$
       \Phi_n=WqT_n,\qquad \eta=6W\epsilon_P .
$$
In particular $\Phi_{n+1}\equiv2\Phi_n\pmod1$.

Fix a missing $m$ in $[3X/4,5X/2]$, meaning $(m,P)>1$. Let
$d_-(m),d_+(m)$ be the unique allowed lengths with respectively
$m-d_-\equiv1$ and $m+d_+\equiv1\bmod P$. For every $b\in\mathcal B$
set $N=bVm$. Then
$$
           \|\Phi_{N+1}\|\le\eta,\qquad
           \|\Phi_{N-d_-+1}\|\le\eta .                         \tag{4}
$$
Indeed compare $G_{i+1}-2G_i$ with the same $d$ and the same
assignments on the intersection. All common tails disappear
modulo one by the recurrence. For $i=m$, $d=d_+$ only the
departing $m$ contributes, giving $q c_m(b)T_{N+1}$ modulo
one. For $i=m-d_-$, $d=d_-$ only the arriving $m$ contributes,
giving $-q c_m(b)T_{N-d_-+1}$. Multiply by $W/c_m(b)$.
These starts are all allowed, and only one assignment need
differ from one.

Also for every $0\le h<d_-(m)$ we have
$$
              \|\Phi_{bVm-h}-b\Phi_{Vm-h}\|\le\eta .           \tag{5}
$$
Compare the all-one assignment at $i=m-h$, $d=d_-$ with
the assignment changing just $b_m$ to $b$. Use
$c_m(1)=b c_m(b)$ and multiply by $W/c_m(b)$.

## 4. Exact transfer of an integer defect

Use the centered representative at $N-d_-+1$ in (4) and
successively double it as a **real number** through $N$.
Denote these lifts by $e_{N-h}$, $0\le h<d_-$. Also let
$e_{N+1}$ be the centered representative at that point.
These local lifts belong to the specified scale and window.
Since they represent $\Phi$ modulo one,
$$
          D(N)=e_{N+1}-2e_N\in\mathbb Z,\qquad
          |D(N)|\le\eta(1+2^{d_-})=o(N).                     \tag{6}
$$

We compare $N=Vm$ with $N'=bN$ in two ways. First use any
$b\in\mathcal B$ on this same scale. Second, use the base
assignment at $m'=2m$ on scale $X'=2X$. In the latter case
$N'=V_{2X}(2m)$ and $b=2V_{2X}/V_X\in\mathcal B$, since
each exponent in $V_X$ increases by at most one. This new
$m'$ is missing and in the required interval. In both cases
(5) gives the required comparison on the original scale.

The two lengths $d_-,d'_-$ differ by at most $K$, since
$V_{2X}/V_X\le P$ and the change in $\log_2((\ln B)/B)$ is
$o(1)$. Our threshold gives
$$
                 (1+2P)2^K\eta<1/8 .
$$
At $h=\min(d_-,d'_-)-1$ both lifts are within $2^K\eta$
of zero. Thus $e_{N'-h}-b e_{N-h}$ lies in $(-1/2,1/2)$,
and by (5) has absolute value at most $\eta$. Doubling and
using (5) at each step preserves this bound through $h=0$.
It follows that
$$
                  |D(N')-bD(N)|\le (1+b+2)\eta<1 .
$$
Hence $D(N')=bD(N)$ exactly.

Iterate the second comparison along $m,2m,4m,\ldots$ at
successively doubled scales. The ratio $D(N)/N$ stays
constant and tends to zero by (6). Therefore $D(Vm)=0$,
and the first comparison gives zero for all assignments.
In particular the higher phases now satisfy the summable bound
$$
            \|\Phi_{bVm-h}\|\le\eta\,2^{-h-1}
                         \qquad(0\le h<d_-(m)).                \tag{7}
$$

## 5. Returning to the base

For every $X\le i\le2X$ use the all-one choice with $d=d_X$.
All its missing arguments are in the range of (7), with
$h<d_X\le d_-(m)$. Multiply (1) by $W$. The error from all
higher phases together is at most $W\eta$ by the geometric
sum. Thus
$$
               \|Wq CV_X T_i\|\le 2W\epsilon_P+W\eta<1/(8P).
$$
The centered representatives double exactly throughout this interval.
Writing $\theta=S-3/4$ and $M_X=Wq CV_X$, this yields
$$
              \|M_X 2^{i-2}\theta\|\le 2^{i-2X}/(8P)
                         \qquad(X\le i\le 2X).
$$
At the common endpoint $i=2X$ the multiplier changes by
the integer $V_{2X}/V_X\le P$. The centered representative
on the next interval then starts at exactly $V_{2X}/V_X$
times the previous final representative. If any sufficiently
late initial representative were nonzero, these real doublings
and nondecreasing multipliers would eventually exceed the
uniform bound. Hence $M_X2^{X-2}\theta$ is integral for all
large dyadic $X$, proving rationality.

For $P=2$ every factor of $M_X/q$ is a power of two, so the
fixed-$q$ conclusion in this case is exactly that $qS$ is
dyadic. For general $P$ the argument only needs the stated
rationality conclusion.

## 6. One prescribed test family

One can also let the multiplier change. At scale $X$ set
$$
        U_X=\lfloor(\ln B)^{1/4}\rfloor,\qquad
        q_X=\lfloor\sqrt{U_X}\rfloor! .
$$
In (1) use $q=q_X$, change the length to
$$
       d_X=\left\lceil\log_2\left(q_X VX
                               \frac{\ln B}{B}\right)\right\rceil,
$$
and in (2) use threshold $\epsilon_P/U_X$. Then **hits at
unbounded scales are equivalent to irrationality**. No other
multipliers are needed.

Indeed $q_X$ eventually contains every fixed denominator and
$\ln q_X=o(\ln B)$. Thus $d_X\sim j$ and the omissions are
unchanged. In (3) the first error, including $q_X$, is
$O_P(1/\ln B)$ and the second is exponentially small in $j$.
Both are $o(1/U_X)$. This proves the rational direction.

If all late tests miss, Sections 3 and 4 now use
$\Phi_n=Wq_X T_n$ on each scale with bound $\eta/U_X$.
On passing to the next scale the integer $u=q_{2X}/q_X$
is $O(\sqrt{U_X})$, since the argument of the factorial
increases by at most one. The two lengths differ by at most
$K+\lceil\log_2 u\rceil$. For the second comparison of
Section 4 use $e'_{N'-h}-bu e_{N-h}$, where the prime denotes
the lift defined at scale $2X$. Its circle bound from (5)
is $u\eta/U_X=o(1)$. At the first common step its absolute
value is bounded by
$$
   (1+2Pu)2^{K+\lceil\log_2 u\rceil}\eta/U_X .
$$
For an explicit margin, eventually $u\le 2\sqrt{U_X}$,
so this is at most $24P2^K\eta<1/2$. The same real doubling
then gives $D'(N')=buD(N)$ by integrality. Now $D(N)/(q_X N)$
stays constant along the tower and tends to zero by
$2^{d_-}=o(q_X VX)$. The same-scale comparison is unchanged,
so (7) holds with $\eta/U_X$.

Finally the bound in Section 5 is now $1/(8P U_X)$,
and $M_{2X}/M_X\le Pu$ is an integer. The initial lift on
the next interval therefore again equals this ratio times
the previous final lift. This forces eventual zero as before.
