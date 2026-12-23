# All pair sums at the quadratic modulus in a free phase model

Use $a_n=\varphi(n)/2$ for $n\ge3$,
$S=\sum_{n\ge1}2^{-n}\varphi(n)$, and for large integer $K$ put
$$
 m=\lfloor 2\log_2 K\rfloor,\quad M=2^m,\quad L=\ln\ln K,
 \quad k=\lfloor 2L-50\sqrt{L\ln L}\rfloor,\quad
 D=2^k,\qquad N=M/D.
$$
The power $D=(\ln K)^{2\ln 2-o(1)}$ grows faster than $\ln K$.
Use endpoint sets
$$
 I\subset (2.25K,2.4K),\qquad J\subset(2.6K,2.75K)
$$
consisting of the integers $i$ for which
$D\mid a_{i-v}$ for every $0\le v<k$. Both sets have size
$(0.15+o(1))K$ by the [common power of two estimate](prime-collisions.md#1-a-common-divisor-on-a-short-block).
Indeed apply it on $[2K,4K]$ with center $i+1$. Thus $D$ divides
$$
             A_i=\sum_{v=0}^{m-1}2^v a_{i-v}
$$
throughout both sets.

We construct explicit functions $B_i(x)\in\mathbb Z/N\mathbb Z$
from $\ell=\log_2 N+1$ consecutive binary digits of $x$
and fixed finite totient data, satisfying
$$
                       B_i(S)=A_i/D\bmod N .                  \tag{1}
$$
Use Lebesgue probability on $x\bmod 1$ for the comparison.

**Theorem.** With probability at least $1-\exp(-cD)$, simultaneously
for every $t\bmod N$ and both signs there are at least $cD$
different $j\in J$ admitting $i\in I$ with
$$
                       B_i(x)\pm B_j(x)=t\bmod N.           \tag{2}
$$
For any one fixed sign and target, the probability of **no**
such pair lies between $\exp(-CD)$ and $\exp(-cD)$ for some
absolute $0<c<C$. These statements are uniform in the fixed
shifts used below. Almost every $x$ therefore satisfies the
simultaneous assertion for all sufficiently large integers $K$.

For the specific input $x=S$, (2) at $t=N/2$ would give a
two-column midpoint at the quadratic modulus. Full coverage
would also allow a third prescribed endpoint $u$ outside $I\cup J$
whenever $D\mid A_u$, by using $t=N/2-A_u/D$. The fixed endpoint
in the [numerical scan](experiments/fixed_center/README.md)
need not have this divisibility. The theorem gives **no** guarantee
that $S$ avoids the exceptional sets. Compare the
[fourth moment condition for four columns](spectral.md), with
a smaller exceptional measure for a different test.

## 1. The exact input and its digit windows

Let $s_i=\sum_{j\ge1}2^{-j}a_{i+j}$ and let $b_i$ denote this sum
stopped at $j=\lceil10\log_2 K\rceil$. Thus $|b_i-s_i|\ll K^{-9}$.
Put $d_i=i-m-1$ and
$$
 Z_i(x)=\lfloor 2N\{2^{d_i}x\}\rfloor,\qquad
 B_i(x)=\left\lfloor Z_i(x)/2+3/4-b_i/D\right\rfloor\bmod N .
$$
The tail identity
$$
            A_i= M s_{i-m}-s_i,\qquad
            s_{i-m}\equiv 2^{d_i}S\pmod1
$$
gives (1). Indeed $Z_i(S)/2$ is obtained by rounding
$N\{2^{d_i}S\}$ down by less than $1/2$. After adding $3/4$
and replacing the full tail by the truncated one the net change
from $A_i/D$, modulo $N$, lies strictly between zero and one.

For uniform $x$, $Z_i(x)$ reads exactly the digits in positions
$d_i+1,\ldots,d_i+\ell$. Each prescribed value of $B_i$ has
exactly two preimages among these $2N$ words, for **any** shift
in place of $3/4-b_i/D$. In particular the labels are uniform,
and the two sets use disjoint collections of independent bits.
Within a set, conditioning on the entire word at $i$ leaves
$\min(|h|,\ell)$ independent new bits at $i+h$. Thus the conditional
probability of any specified label there is at most
$$
                     2^{1-\min(|h|,\ell)} .                \tag{3}
$$
The overlaps within each interval matter for a pair count at
this modulus. Taking just one endpoint per disjoint digit window
on both sides would lose a factor of order $\ell^2$, larger than $D$.

## 2. The probability of a hit in a short interval

Fix the sign and target. Partition the interval on the right
into successive chunks of $\ell$ integers, shortening the last
if necessary. Keep the odd or the even chunks, whichever retains
more elements of $J$. Their digit windows are mutually disjoint
between chunks. For each retained chunk let $R$ be its subset
of $J$ and put
$$
 Z_R=\#\{(i,j)\in I\times R:B_i(x)\pm B_j(x)=t\bmod N\},
 \qquad \mu_R=\mathbb E Z_R=|I||R|/N .
$$
In particular $\mu_R\ll K\ell/N=o(1)$. We claim
$$
                  \mathbb E Z_R^2\ll\mu_R+\mu_R^2 .          \tag{4}
$$
Compare two pairs $(i,j),(i',j')$. If $|i-i'|\ge\ell$,
condition on all the right bits. The two left labels are
independent uniform, giving joint probability $1/N^2$.
Otherwise let $h=\max(|i-i'|,|j-j'|)<\ell$. Condition on
both words of the first pair, then on the second word on the
side with smaller displacement, breaking ties arbitrarily.
On the remaining side (3) gives an upper bound $2^{1-h}$
for the conditional probability that the second pair works.
The first event has probability $1/N$. For each first pair there
are $O(1+h)$ choices at displacement $h$. Summing the convergent
series proves (4), including the diagonal.

By Cauchy–Schwarz, $\Pr(Z_R>0)\gg\mu_R$. Now expose all left
bits $\mathcal L$. Define
$$
   P_R(\mathcal L)=\Pr(Z_R>0\mid\mathcal L),\qquad
   F(\mathcal L)=\sum_R P_R(\mathcal L).
$$
The retained chunks give
$$
               \mathbb E F\gg |I||J|/N\gg D.                \tag{5}
$$

## 3. Concentration on the left and independence on the right

Changing one left bit can change at most $\ell$ labels. For
each right endpoint, at most $2\ell$ of its $N$ equally likely
values correspond to a match involving a changed label before
or after the change. By a union bound, $F$ changes by at most
$$
                    b=2\ell |J|/N .
$$
There are $O(K)$ left bits. Thus
$$
  \Pr(F<\tfrac12\mathbb E F)
      \le \exp\left(-\Omega\left(\frac{D^2}{K b^2}\right)\right)
      \le \exp(-\Omega(K/\ell^2)).                            \tag{6}
$$
For clarity, expose the bits one at a time, tracking the
conditional expectation of $F$. Each increment is conditionally
a fair choice between opposite numbers of magnitude at most
$b/2$. Hence its conditional exponential moment with parameter
$z$ is at most $\exp(z^2 b^2/8)$ by the power series for
$\cosh$. Iterate and optimize the exponential Markov bound
to get the first inequality using (5).

Given the left bits, the events $Z_R>0$ are independent over
the retained chunks. If $Y$ counts successful chunks, then
$$
  \Pr(Y\le F/2\mid\mathcal L)
        \le e^{F/2}\mathbb E(e^{-Y}\mid\mathcal L)
        \le \exp(-(1/2-e^{-1})F).
$$
Every successful chunk gives a different $j$. This and (6)
prove the upper failure bound for one target. Taking a union
over $2N$ choices costs $\exp(O(\ln K))$, absorbed since
$D/\ln K\to\infty$. The resulting failure probabilities are
summable over $K$, proving the almost-everywhere assertion.

## 4. The lower failure bound

Again fix the sign and target and condition on all left bits.
Let $E_j$ be a hit at $j\in J$ and put $p=|I|/N=o(1/\ell)$.
Each event has probability at most $p$. We claim, in increasing
order of $j$, that
$$
       \Pr(E_j\mid \text{all preceding events failed},
                         \mathcal L)\le 2p .
$$
Indeed the failures at positions $\le j-\ell$ collectively are
independent of $E_j$ given the left bits. The conditional
probability that the intervening positions all fail given those
earlier failures is at least $(1-2p)^\ell\ge1/2$ by induction.
Dividing by this probability proves the claim. Consequently the
probability of no hits at all is at least
$(1-2p)^{|J|}\ge \exp(-CD)$ uniformly in the left bits.

## 5. Exactly what would suffice for irrationality

If (2) holds at $x=S$ for either sign and $t=N/2$, (1) gives
$A_i\pm A_j=M/2\bmod M$. As in the
[fixed-modulus parity argument](spectral.md#1-the-exact-odd-frequency-identity),
for $\gg K/\ln K$ nearby depths $K'$ with the same modulus,
the columns $i-K',j-K'$ are allowed and exactly one current
normalized totient is odd. Under rationality with odd denominator
part $q$ we would have $qA_i\equiv-qs_i\bmod M$ for every
endpoint here at large $K$, with $s_i=O(K)$. This precludes the
midpoint because $M/2\gg K^2$. Thus a hit at the actual phase
at unbounded scales would suffice.

There is no transfer to $S$ from Lebesgue probability in this
argument. In particular (1) ties the digit windows at that
input to the same totients used to set their shifts.
