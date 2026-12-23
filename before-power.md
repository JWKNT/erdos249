# Adjacent approximation a logarithmic distance before a power of two

At $n=2^j-j$ the residues at distinct primes have the same
limiting joint law as for ordinary integers. This gives two-sided
bounds on the best error for adjacent pairs of a given height.
Under rationality it also restricts a block of binary digits of a
finite sum ending at $2^j$ itself, as shown in [Section 6](#6-a-prediction-at-powers-of-two).

Write $n=2^j-j$, $a_i=\varphi(i)/2$, $s_i=\sum_{k\ge1}2^{-k}a_{i+k}$
and $A_m(i)=\sum_{k=0}^{m-1}2^k a_{i-k}\bmod 2^m$.
Choose $j$ uniformly from $[N,2N)\cap\mathbb Z$ for a large integer
$N$. Use least nonnegative residues and define the first available bit
$$
       m=1+\min(v_2(a_n),v_2(A_j(n-1))),\qquad v_2(0)=\infty.
$$
Here $m\le j$ since $0<a_n<2^j$. By
$A_j(n)\equiv a_n+2A_j(n-1)\pmod{2^j}$, both labels vanish
at all lower precisions, and at least one equals $2^{m-1}$
modulo $2^m$.

**Theorem.** There is an absolute $c>0$ with the following property.
For each $2\le H\le\exp(c\sqrt{\ln N})$ integral and any
$0<\epsilon<1$, outside a set of probability
$O(\epsilon+\exp(-c\sqrt{\ln N}))$,
$$
 \frac{\epsilon n}H
  \le \min_{1\le v,w\le H}|v s_n-w s_{n-1}|
  \le \min_{\substack{1\le v,w\le H,\ (v,w)=1\\
            v A_m(n)-w A_m(n-1)\equiv2^{m-1}\pmod{2^m}}}
                       |v s_n-w s_{n-1}|
  \le \frac{4n}{\epsilon H}.                                  \tag{1}
$$
The restricted minimum gives odd current pairing at
$\gg n/\ln n$ legal depths by the
[adjacent depth argument](adjacent-criterion.md#1-a-common-depth-and-a-single-real-phase).
In fact on the same event, for every $k\ge1$ with $m+k\le n/3$,
we can hit the exact midpoint at $m+k$ with coprime positive
weights of height $\le2^{k+1}H$ and error
$\le 2^{k+1}4n/(\epsilon H)$. Moreover with probability $1-o(1)$
the first bit satisfies
$$
               m\ge 2\ln\ln N-O(\sqrt{\ln\ln N\,\ln\ln\ln N}).
                                                                  \tag{2}
$$

If $S=\sum_{i\ge1}2^{-i}\varphi(i)$ is rational with odd denominator
part $q$, set $g_i=\gcd(qs_{i-1},a_i)$ at sufficiently large $i$.
With probability tending to one,
$$
   (\ln N)^{2\ln2-o(1)}\le g_n
               \le qn\exp(-c'\sqrt{\ln N})                     \tag{3}
$$
for some absolute $c'>0$. In fact the upper bound holds, with
$n$ replaced throughout by $n+h$, simultaneously for every
$|h|\le\exp(c'\sqrt{\ln N})$ with probability $1-o(1)$.
These bounds concern the displaced indices near $2^j-j$.
The allowed error in (1) grows in absolute terms and (3)
is compatible with rationality.

## 1. A triangular residue law

For the estimates on individual indices we allow $n=2^j-j+h$
with any fixed integer $h$ satisfying $|h|\le2N$, uniformly.
Let $r$ range over primes. The residues of $n$ at a finite set
of primes, over a complete period in $j$, are independent uniform
residues. Indeed at two the residue is $h-j$. At odd $r$ the
exponential depends only on $j\bmod \operatorname{ord}_r(2)$,
a divisor of $r-1$. In the CRT for a full period we can first
expose the coordinates of $j$ at prime powers in order of
increasing underlying prime. At $r$ all coordinates determining
$2^j\bmod r$ are already fixed, while $j\bmod r$ is still
uniform. For a squarefree product $d$ of the tested primes a
period is the lcm of $d$ and the orders at its odd prime factors.
It is at most $d^2$.

For any integer $i$ and any odd prime $r$ we also have
$$
       \Pr(r\mid n+i)\ll r^{-1/2}+N^{-1/2}
                          \qquad (r>2).                         \tag{4}
$$
Take $M=\lfloor\sqrt{\min(r,N)}\rfloor$ and divide the
exponent interval into $O(N/M)$ intervals of length at most $M$.
Two hits at $j,j+t$, $0<t<M$, give
$$
                    (2^t-1)(j-h-i)\equiv t\pmod r .
$$
For each $t$ this is impossible or fixes one residue of $j$
since $0<t<r$. Thus there are $O(M(N/r+1))$ pairs in the
same intervals. The number of hits is at most the number of
intervals plus this pair count, proving (4).

## 2. Comparing the two Euler products

Take a small absolute $c_0>0$ and put
$$
 Z=\exp(c_0\sqrt{\ln N}),\quad Y=Z^{12},\quad
 J=\lceil12\log_2 Z\rceil.
$$
Write $f(i)=\varphi(i)/i$ and $V_n=2s_n/n$. For independent
uniform residues $U_r$ modulo all primes put
$$
 F_i=\prod_{r:\ U_r=-i\bmod r}(1-1/r),\qquad F=F_0,\qquad
 V=\sum_{i\ge1}2^{-i}F_i.
$$
All products are positive almost surely since the expected
reciprocal cost at each shift is finite. We can couple the two
pairs so that
$$
             |V_n-V|+|f(n)-F|\le Z^{-3}
                  \quad\text{except with probability }O(Z^{-3}).
                                                                  \tag{5}
$$

First retain shifts $0\le i\le J$ and primes through $Y$.
At each prime through $4J+4$ keep its residue, and at larger
primes record which shift, if any, was hit. The law of this
entire record differs from the independent one in total
variation by $O(e^{-2J}+N^{-1/2})$.

To verify this, for each event of the record use the
[polynomial construction (3)](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient).
Here the group is the product of all additive residue groups,
including two. The pointwise inequalities and mean estimate there
apply unchanged because the larger primes have hit probabilities
$(J+1)/r<1/2$, independent in the model, and each block
$(Y^{2^{-l-1}},Y^{2^{-l}}]$ has mean count $O(J)$.
Thus the event indicator is approximated by a polynomial $P$
with pointwise error at most a nonnegative polynomial $B_0$
of model mean $O(e^{-2J})$. Every term of either polynomial
uses primes with product at most $D=\exp(O(J\ln Y))$, so their
additive Fourier supports have reduced denominators at most
$D$. Each coefficient is $O(1)$ by the bound on the mean of
$|P|+B_0$. There are $O(D^2)$ frequencies, and each has mean
within $O(D^2/N)$ of its model mean over $j$, by Section 1.
Taking $c_0$ small gives $D\le N^{1/8}$. Thus both polynomial
means differ from their model means by $O(D^4/N)=O(N^{-1/2})$.
This bounds the error for the event by $O(N^{-1/2}+e^{-2J})$,
uniformly over all events.

The omitted terms of the series cost $O(2^{-J}+1/n)$ on
replacing $(n+i)/n$ by one. For each retained shift, the
omitted prime factors cost at most their reciprocal sum.
For $Y<r\le N^2$ its expected value is
$O(Y^{-1/2}+N^{-1/2}\ln N)$ by (4). At most $O(N)$ larger
primes can divide a single argument, giving $O(1/N)$ pointwise.
In the independent model the expected omitted prime cost
is $O(1/Y)$. Summing with geometric weights gives mean error
$O(Z^{-6})$ in total. Couple the finite records to agree except
on the total variation error, then use Markov's inequality on
the truncation errors to obtain (5).

## 3. A small interval estimate uniform in the ratio

For every real $\rho$ and $0<d\le1$ the independent model satisfies
$$
               \Pr(|V-\rho F|\le d)\ll\frac{d}{1+\rho^2}.       \tag{6}
$$
Write $e(x)=\exp(2\pi i x)$. We claim
$$
       |\mathbb E F^{-2}e(t(V-\rho F))|\ll(1+|t|)^{-4}.         \tag{7}
$$
Indeed $\mathbb E F^{-4}<\infty$ by multiplying the local
expectations $1+O(1/r^2)$. Condition on the set of primes with
$U_r=0$, which fixes $F$. Other primes have independent uniform
nonzero residues. For $t$ large in absolute value use
$J_1=\lceil12\log_2|t|\rceil$, $Y_1=|t|^{12}$ and truncate
**only** $V$ to those shifts and primes. The conditional mean
phase error is $O(|t|(2^{-J_1}+1/Y_1))$. Indeed, at any prime
$r>Y_1$ a fixed zero cannot affect the retained shifts, and
otherwise each shift is hit with probability $1/(r-1)$.

In the marking band $|t|^\gamma<r\le|t|^{1/2}$, the count
of fixed zeros has bounded mean and independent indicators
before conditioning. The chance of more than $C\ln|t|$ such
zeros is $O(|t|^{-12})$ by the binomial moment bound.
After weighting by $F^{-2}$ this costs $O(|t|^{-6})$ by
Cauchy–Schwarz. For every other zero set, delete its primes
from the band at a cost $O((\ln|t|)|t|^{-\gamma})$ in
reciprocal sum. The [marked prime calculation](carry-density.md#3-rapid-decay-in-the-independent-residue-model)
with its parameter $A=8$ then gives $O(|t|^{-4})$ uniformly
for the remaining conditional expectation. Here are the changes
in that calculation.

* The remaining reciprocal sum exceeds 60 on taking $\gamma>0$
  small. In particular it exceeds $4(A+4)\ln 2$. Each shift
  now has hit probability $1/(r-1)$ and the weight relative to
  a blank is $1/(r-1-J_1)$, so the same bounds on the count
  of hits and the number of distinct early shifts apply.
* Removing the fixed zeros costs $O((\ln|t|)|t|^{-\gamma})$
  in the single-prime exponential sum. Changing the weights from
  $1/(r-J_1)$ to $1/(r-1-J_1)$ costs $O(|t|^{-\gamma})$ by
  summing $O(1/r^2)$. The power saving therefore persists.
* On restoring a marked prime at an early shift, the product
  there before restoration is at least
  $\prod_{r\le Y_1}(1-1/r)\gg1/\ln|t|$. Hence the frequency
  stays in the required range. The bound on repeated labels
  uses only that the weights are $O(1/r)$. Choose the fixed
  number of marks after decreasing the power saving if needed.

This proves (7) since $e(-t\rho F)$ is constant
conditionally. Fourier inversion gives a uniformly bounded
density for the law of $V-\rho F$ weighted by $F^{-2}$.
On the event in (6), $F\le1$ and $|\rho|F\le2$.
Removing the weight proves (6).

## 4. The approximation and the first bit

Take $H\le Z^{1/2}$. For positive $v,w\le H$, put $u=2v-w$.
The exact identity
$$
          4(vs_n-ws_{n-1})/n=u V_n-w f(n)
$$
and (5) show that the event $|v s_n-w s_{n-1}|\le\epsilon n/H$
implies
$$
              |u V-w F|\le d_0=4\epsilon/H+3H Z^{-3}
$$
outside the common coupling error. For $d_0\le1$ and $u\ne0$
apply (6) with $\rho=w/u$ and $d=d_0/|u|$. The union over
all these pairs costs $O(Hd_0)$ since
$$
 \sum_{1\le|u|\le2H}\sum_{w=1}^H
                   \frac{1}{|u|(1+(w/u)^2)}\ll H.
$$
All $u=0$ cases together cost $O(d_0^2)$ by $\mathbb E F^{-2}<\infty$.
For $d_0>1$ the bound $O(Hd_0)$ is automatic. Thus the lower
tail probability in (1) is $O(\epsilon+Z^{-2})$. The same
proof at $\epsilon=0$ bounds the probability of any exact
relation by $O(Z^{-2})$.

For the upper bound suppose first that $\epsilon H\ge2$. The
probability that either tail is $\le n/H$ is
$O(1/H+Z^{-3})=O(\epsilon+Z^{-3})$ by (5), (6) at $\rho=0$,
and $s_{n-1}\ge s_n/2$. Discard this event. Write $\alpha$
for the smaller tail divided by the larger and consider
$0,\alpha,\ldots,H\alpha$ on the unit circle. Two of these
are within $1/(H+1)$, giving $1\le b\le H$ and $0\le a\le b$
with $|b\alpha-a|\le 1/(H+1)$. Both tails are at most
$(n+2)/2\le n$, so $a=0$ would contradict our exclusion.
Multiplying by the larger tail and dividing the coefficients
by their gcd gives a primitive positive pair $v,w\le H$ with
$|v s_n-w s_{n-1}|\le n/H$.

Apply the lower tail estimate at height
$H'=\lfloor\epsilon H\rfloor$ and parameter $H'/H$.
The probability that this pair has maximum $\le\epsilon H$
is $O(\epsilon+Z^{-2})$. For a larger maximum choose a second
positive pair $v',w'\le H$ with $|vw'-v'w|=1$ by Bézout.
For instance, if both coordinates exceed one use the inverse of
$v$ modulo $w$ with $1\le w'<w$ and $v'=(vw'-1)/w$.
If one coordinate equals one, decrease the larger by one.
The second error is at most
$$
     |v s_n-w s_{n-1}|+
          \frac{\max(s_n,s_{n-1})}{\max(v,w)}
                 \le\frac{2n}{\epsilon H},
$$
by eliminating the larger coefficient and using $v'\le v$,
$w'\le w$. At least one of the pairs has the required label.
Indeed the row $(A_j(n),-A_j(n-1))$ divided by $2^{m-1}$ is nonzero
modulo two by the definition of $m$ and the recurrence. The
two vectors form an integer basis, so one pairs oddly with it.

If $\epsilon H<2$ just use $(1,1),(1,2)$, whose errors are
at most $2n\le4n/(\epsilon H)$. These again form an integer
basis. This proves (1) with $c=c_0/2$. For the
higher bits, call a basis vector with odd scaled label $e_1$
and the other $e_2$. Given $k\ge1$ there is a unique
$0\le t<2^{k+1}$ such that $t e_1+e_2$ pairs to $2^k$
modulo $2^{k+1}$ against the labels divided by $2^{m-1}$
at precision $m+k$. It is primitive and satisfies the stated
bounds.

## 5. Divisibility and rationality

Put $B=\ln\ln N$ and $h_0=\lfloor 2B-20\sqrt{B\ln B}\rfloor$.
For each $0\le i\le h_0$ count
$$
 T_i=\sum_{e^{B^2}<r\le N^{1/B^4},\ r\mid n-i}
                   \min(v_2(r-1),\lfloor\log_2 B\rfloor)
$$
over primes. The independent-model comparison of
[rare endpoints](rare-pairs.md#11-comparing-all-the-small-prime-records)
applies with $N$ in place of its ambient scale. For one
shift the rounding error for a prescription of $l$ hits
is at most $N^{2l/B^4}/N$ by Section 1. Thus inclusion-exclusion
through order $l=\lceil200 B^2\rceil$ costs at most
$O(2^l(l+1)N^{3l/B^4-1})$ in rounding. The expected number
of model hits for one shift is at most $CB$ for an absolute $C$.
Thus the inclusion-exclusion remainder after summing over all
patterns is $O((2CB)^l/l!)$ plus the rounding cost.
Replacing Bernoulli hits by independent Poisson variables of
mean $1/r$ costs $O(\sum_{r>e^{B^2}}r^{-2})$ in total variation.
These errors together are $O(e^{-B^2/2})$. By [the moment estimates](rare-pairs.md#12-the-product-of-the-tail-probabilities)
the Poisson model has mean $2B-12\ln B+O(1)$ and variance
$6B+O(\ln B)$. The exponential lower tail bound there gives
$\Pr(T_i<h_0+1)\ll B^{-20}$ for large $N$. A union bound
shows that with probability $1-o(1)$, all $a_{n-i}$ for
$0\le i\le h_0$ are divisible by $2^{h_0}$. This implies (2).

Write $S=P/(2^e q)$ in lowest terms under rationality.
The identity
$$
  q s_i=2^{i-1-e}P-q\sum_{l=1}^i 2^{i-1-l}\varphi(l)
$$
shows that $q s_i$ is integral and coprime to $q$ eventually,
and $q s_i\equiv-qA_{h_0}(i)\pmod{2^{h_0}}$ at $i=n-1,n$.
Thus $2^{h_0}\mid g_n$. Conversely $g_n\ge q n/H$ would
give a positive exact relation with weights $q s_{n-1}/g_n$
and $q s_n/g_n$ at most $H$, since
$g_n=\gcd(qs_{n-1},qs_n)$ by $s_n=2s_{n-1}-a_n$ and
coprimality with $q$.
Take $H=\lfloor Z^{1/2}\rfloor$. For each shifted index
$n+h$, $|h|\le Z^{1/4}$, the same exact-relation event has
probability $O(Z^{-2})$ by Section 4. Summing over these
shifts proves the simultaneous upper bound with $c'=c_0/4$
and hence (3).

## 6. A prediction at powers of two

Write $M=2^j$ and form the integer
$$
                 C_j=\sum_{r=0}^{j-1}2^r a_{M-r}.
$$
If $S$ is rational with odd denominator part $q$, then for all
but $o(N)$ exponents $N\le j<2N$,
$$
       \left\lfloor\frac{q C_j}{2^j}\right\rfloor
          \equiv-\left\lceil\frac{q V_M}{2}\right\rceil
                                      \pmod{2^{h_0}}.           \tag{8}
$$
In particular, if $S$ is dyadic, bits $j$ through $j+h_0-1$
of $C_j$ must **all be one** outside the exceptional set,
with bits numbered from zero. For general fixed $q$ the block
in $qC_j$ is one of at most $\lceil5q/12\rceil$ possible words.
This is a density-one restriction on a finite sum of $j$ terms
at the actual power, including the carries from bits below $j$.

Indeed the exact identity $s_{M-j}=2^{-j}C_j+V_M/2$ and
Section 5 give $q s_{M-j}\in2^{h_0}\mathbb Z$ outside $o(N)$
exceptions. Taking floors proves (8). Since $M$ is even, the
terms at even shifts have $f(M+i)\le1/2$, so
$$
 0<V_M/2\le\tfrac12(2/3+(1/2)(1/3))+1/M=5/12+1/M.
$$
This gives the stated number of words for large $j$, since
$5q/12$ is not an integer. Equivalently, the integer
$\lfloor q C_j/2^j\rfloor$ must be within a bounded distance
**below** a multiple of $2^{h_0}$.

The prediction under rationality is nonconstant for odd $q\ge7$.
In fact at least $\lfloor q/6\rfloor+1$ distinct values of
$\lceil q V_M/2\rceil$ occur with positive lower density, even
in $j\equiv1\pmod D$ for any fixed $D$, by
[the interval of power limits](power-limits.md) at $b=2,c=1$.
The available interval for $q V_M/2$ has length $q/6$, and every
open subinterval of it is visited with positive lower density.
Taking $N$ to be powers of two, the exceptional exponents for
(8) have density zero by dyadic summation. Thus the prediction
applies on a density-one set with block length
$2\ln\ln j-O(\sqrt{\ln\ln j\,\ln\ln\ln j})$. We have not
shown that the finite sums violate the prediction.
