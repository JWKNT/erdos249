# Recovering a row from intact signed prefix sums

A grid of ordinary shortened comparisons, read to five bits each,
recovers the row with a positive tolerance for arbitrary errors.
At every start of the grid one can instead give all four omitted
lists at the original cutoff, individually and to $o(\sqrt m)$ bits
per coordinate, and row recovery still has exponentially small
probability. A one-start version uses a precision increasing with
distance from the cutoff.

The decoding uses a signed slot as a whole. When it detects a
large prime, it need only conclude that the prime divides one
of the four inputs. It need not recover which input.

## 1. The observations

Use the [original odd pair, step and disjoint lists](paired-disjoint.md#1-the-statistic),
either $K=L,m$, $t=3n-3+j_0$, $H_0=3H$, $D=2H_0$, $P=m/10$
and $N=\lfloor X^{.8}\rfloor$. Write
$$
 \delta_{uv}=uH_0+vG,\quad \sigma_{uv}=(-1)^{u+v},\quad
 x_{uv,s}=t+Dr+\delta_{uv}+s,\qquad u,v\in\{0,1\}.
$$
For reference $i=0$ or $1$ write the ordinary comparison at start $w$
and prefix length $k$ as
$$
         A_k(w,r)=D_{k,w}(2r)-D_{m,w}(i).
$$
The reference can also be omitted or replaced by any known function
of the parameters. The decoder adds back any subtracted reference
that depends on the length before taking differences. Here $D_{k,w}$ uses the actual sieve $V$ and
both signs. There is no modification of the summands.

There are absolute constants $C,c>0$. Put $Q=\lceil C\sqrt m\rceil$.
Take the observations
$$
 A_{K-j-\ell}(t+\ell,r)\bmod1,\qquad
        0\le\ell<Q,\quad 2Q\le j\le3Q .                        \tag{1}
$$
Require $t$ through $t+Q-1$ to be in the scan. The row is the
same throughout. We use only lengths in
$[K-4Q,K-2Q]$. The decoder knows the parameters including $t$.

**Recovery.** For **every** allowed $t$, on $1-o(1)$ of the rows $r$
the following holds for every corruption of the observations. If the circular
error is at most $1/32$ except on $cQ^2$ arbitrary entries, the
decoder returns $r$. In particular five bits per usual
fractional part suffice. Take $r$ uniform on the full interval
$[N,2N)$ or any progression therein of at least $X^\gamma$ terms
with positive $P$-smooth step, for fixed $\gamma>0$. The total number of observed
bits is $O(m)$, optimal in order for the full progression.
[Sections 7 and 8](#7-arbitrary-steps) allow any positive integer
step and bound the exceptional probability by
$\exp(-c_\gamma\sqrt m/\ln m)$ for some $c_\gamma>0$.

**Omitted coordinates.** At every one of these same $Q$ starts give
all four individual records
$$
 \left\lfloor 2^w\left\{2^{-(K+h)}
      V(t+\ell+Dr+\delta_{uv}+K+h)\right\}\right\rfloor,
        \qquad h\ge1,\qquad w=o(\sqrt m).                     \tag{2}
$$
For uniform $r$ on $[N,2N)$ these give recovery probability at
most $2^{-(.8-o(1))m}$ at every $t$. In (2) the omitted lists
start after the **original** cutoff $K$. Giving all tails at
each shortened cutoff in (1) would also expose the intervening
signed slots by differences.

**At a single start.** For every $t$ in the scan, including its
last $Q-1$ sites, one can instead give only the $Q+1$ prefix
angles $A_{K-j}(t,r)$, $2Q\le j\le3Q$, each to $Q+6$ bits.
These suffice with $cQ$ arbitrary corruptions. In particular one
can use the same precision rule
$$
              w(d)=6+w_0+\min(Q,\lfloor d/2\rfloor),
               \qquad 0\le w_0=o(\sqrt m),                    \tag{3}
$$
at distance $d$ on either side of $K$. For the actual prefixes
take $d=j$. Even if every individual omitted coordinate is given
with $d=h$ in (3), row recovery has probability at most
$2^{-(.8-o(1))m}$ at this start. This one-start assertion uses
increasing precision. It leaves open recovery from the signed
prefixes at one start with uniform $o(\sqrt m)$ bits per prefix.

## 2. The omitted bounds

For (2), only $h\le W=w+O(\ln m)$ can have nonzero words,
by $0\le V(x)\le x$ and $X2^{-K}\le m^{1+o(1)}$, using geometric
decay also beyond $h=3m$. For fixed $u,v$ and $e=\ell+h$ the words
read consecutive windows of $w$ bits beginning at digit $\ell+1$
of the same fractional part
$$
               \{2^{-(K+e)} V(t+Dr+\delta_{uv}+K+e)\}.
$$
Use the terminating binary convention. The relevant $\ell$ lie
in an interval of length at most $W$, so $w+W+1$ bits specify
all the words at this $e$. There are at most $Q+W$ values of $e$.
Thus (2) uses $O((Q+W)(w+W))=o(m)$ bits after removing repetitions.
For (3), only $h\le2w_0+O(\ln m)$ can contribute, since
$w(h)\le 6+w_0+h/2$. This again gives $o(m)$ bits.
Each record permits one successful prediction at most, proving
the stated bounds.

## 3. A signed slot and its model

In (1) subtract the adjacent prefix at $j+1$ from the one at $j$.
For each $2Q\le j<3Q$, put $s=K-j$. The true difference is
$$
         2^\ell Y_s,\qquad
         Y_s=\sum_{u,v}\sigma_{uv} 2^{-s}V(x_{uv,s}).          \tag{4}
$$
Write $y_{s,\ell}$ for the corresponding difference of reported
angles. Take $\tau>0$ sufficiently small as specified below. Call a slot reliable if
$\|y_{s,\ell}-2^\ell Y_s\|\le 1/16$ except at most $\tau Q$
times. At most $2cQ/\tau$ slots are unreliable since a corrupted
entry affects at most two differences. For the one-start assertion
simply multiply the reported difference by $2^\ell$ to generate
these tests. The uncorrupted errors through $\ell<Q$ are then
at most $1/16$ as well.

Abbreviate $(u,v)$ by $a$ in subscripts. Use
$$
 \mathcal P=\{p>P:p\ne p_*\},\qquad Z=2^{j+2Q},\qquad
 B_a=\prod_{\substack{p\in\mathcal P,\ p\le Z\\p\mid x_{a,s}}}p,
       \qquad E(B)=1-\varphi(B)/B
$$
with $p$ prime. Write $x_a^0=t+\delta_a+s$,
$f_a=F_P(x_{a,s})$ and
$g_a=f_a(1-1/p_*)^{\mathbf1_{p_*\mid x_{a,s}}}$.
The small prime indicators and the $p_*$ indicator are known
from $t$, since their primes divide $D$. Put
$$
 M_s(B)=2^{-s}\sum_a \sigma_a x_a^0
                  (f_a-g_a+g_a E(B_a)).
$$
Then uniformly
$$
             |Y_s-M_s(B)|\ll 2^{-2Q}m^{2+o(1)} .               \tag{5}
$$
Indeed use the [exact input identity](paired-disjoint.md#2-disjointness-and-exact-cancellation).
The primes above $Z$ cost $O(2^j m^{2+o(1)}/Z)$, replacing
$x_{a,s}$ by $x_a^0$ costs $O(2^j m^{1+o(1)}DN/X)=X^{-.2+.1/\ln 2+o(1)}$, and the $\chi$ endpoints cost $O(2^{-s})$.

Take a sufficiently small fixed $\alpha>0$, put $\beta=\alpha/20$,
$\xi=\beta/1000$, with $\beta<.0001$. Choose $\tau>0$ so small that
$$
     2\sum_{0\le i\le 2\tau Q}\binom Qi<2^{\beta Q/100}
$$
for all large $Q$. Let $\mathcal L$ be the left endpoints of
the dyadic intervals of length $2^{-Q-1}$ whose binary words
have at most $2\tau Q$ changes between consecutive digits.
Its cardinality is bounded by this same sum.

### Known rational approximations

For each slot set $z_a=2^{-s}x_a^0g_a$, so that
$2^j/m\ll z_a\ll 2^j m^{1+o(1)}$. Choose integers $d,N_a$ with
$$
 1\le d\le 2^{.20Q},\qquad
       |d z_a-N_a|\le 2^{1-.05Q}\qquad\text{for every }a.
$$
Partition the unit four-cube into $\lfloor2^{.05Q}\rfloor^4$
equal boxes and apply the pigeonhole principle to consecutive
multiples of the vector. Each $N_a$ is positive and has $O(m)$
binary digits.

For each $\lambda\in\mathcal L$ take the reduced rational within
$2^{-.04Q}$ of $d\lambda$ with denominator at most $2^{.01Q}$
if it exists. There is at most one by rational spacing. Exclude
from reporting every prime divisor of these denominators and of
$N_{00}$. This excludes $O(m(1+|\mathcal L|))$ primes per slot,
using only the known parameters.

### The reports
$$
                    \mathcal I=(2^{\beta Q/8},2^{\beta Q/4}].
$$
Test quadruples $A_a$ of squarefree integers supported on
$\mathcal P$, each $\le2^{\beta Q}$. Require a single nonexcluded prime
$p\in\mathcal I$ at $A_{00}$, with **all** remaining factors
of the four integers at most $2^{\beta Q/50}$ in prime size.
The quadruple passes if
$$
       \|2^\ell M_s(A)-y_{s,\ell}\|\le1/12
                 \quad\text{for at least }(1-\tau)Q
                         \text{ values of }\ell.                \tag{6}
$$
If any pass, choose the lexicographically first and report its $p$.
The proposed constraint is that $p$ divide at least one of the
four true inputs. On reliable slots where $B$ is eligible, (5)
ensures a report. We next bound the number of false reports
uniformly over all permitted errors.

## 4. Prime counts

Hold $t$ fixed. For any one or two slots the law of the supports
$B_a$ differs by $o(1)$ in total variation from independent prime
hits of probability $1/p$ at each of the four or eight inputs.
Indeed at each prime a hit at any input prescribes one residue
of the index on our progression. Apply the
[finite expansion](paired-sparse-divisors.md#4-counting-the-marks)
through $\lceil(\ln m)^2\rceil$ differences, assigning to each
prime its set of hits. The blank state means no hits. With $k$
the first discarded order, the independent residue model gives
expected error $O((C_2\ln m/k)^k)$ since the expected number of
nonblank primes is $O(\ln m)$. Transferring the expansion and
the remainder bound by CRT costs
$(1+100\max Z)^k X^{-\gamma}=o(1)$. The intermediate residue model here
has one independent uniform residue per prime. To pass to
independent hits per input as well, note that each difference
of inputs is nonzero by disjointness and has size $O(X)$.
Primes above $P$ dividing it have reciprocal sum $O(1/\ln m)$.
For all other primes the mutually exclusive hits differ from
independent hits by $O(1/p^2)$ per prime. This proves the claim.

The excluded primes in $\mathcal I$ have reciprocal mass
$O(m(1+|\mathcal L|)2^{-\beta Q/8})=o(1)$ at each slot.
In the independent model require one nonexcluded prime in $\mathcal I$ at
input $00$ and no other prime in $(2^{\xi Q},Z]$ at any input.
The probability is
$$
          (1+o(1))\ln2\left(\frac{\xi Q}{j+2Q}\right)^4
$$
by Mertens' estimates. Independently the expected log to base two
of the product from primes through $2^{\xi Q}$ at all four inputs
is at most $4\xi Q+O(1)$. With probability at least $.95$ this
product is at most $2^{\beta Q/2}$. Both conditions together make
$B$ eligible. Choose a small absolute $c_1>0$ and put
$\rho=c_1\beta^4$. The number of eligible slots is at least
$2\rho Q$ with probability tending to one. Indeed the expected
count is at least $3\rho Q$ for $c_1$ small independently of
$\alpha,C$, and the variance is $o(Q^2)$ by the two-slot estimate.

With probability tending to one no prime of $\mathcal I$ divides
two of the $4Q$ inputs over all tested slots. There are $O(Q^2)$
nonzero differences, each with $O(m)$ prime factors, and each
such hit costs $O(2^{-\beta Q/8}+X^{-\gamma})$.

## 5. Detecting a prime from the signed value

By (5), (6) and reliability, any passing candidate on a reliable
slot satisfies
$$
       \|2^\ell(M_s(B)-M_s(A))\|<1/4
                     \quad\text{except at most }2\tau Q
                                 \text{ indices }0\le\ell<Q .
$$
At each good index the next two binary digits coincide. Thus
for some $\lambda\in\mathcal L$,
$$
      \left\|\sum_a\sigma_a z_a(E(B_a)-E(A_a))-\lambda\right\|
                                                  \le 2^{-Q}.     \tag{7}
$$
We check (7) simultaneously over all these endpoints, so the
errors in the data may be adaptive.

First suppose some $B_a$ has a prime
$$
                     2^{\alpha Q}<p\le2^{j+.3Q}.               \tag{8}
$$
In the independent model fix $A,\lambda$, the other three supports
and $R=B_a/p$. Using $E(Rp)=E(R)+\varphi(R)/(Rp)$, negating the argument if necessary, we can write
(7) as $\|u/p+v\|\le 2^{-Q}$ with $u=z_a\varphi(R)/R>0$, and
$v$ independent of $p$. Here $u\gg2^j/m^2$ by Mertens' bound.
Take integers $1\le h\le 2^{Q/2}$ and $k$ with
$|hv-k|\le2^{1-Q/2}$. Thus for some integer $l$ we have
$$
                     |hu-p(hl-k)|\le 3p\,2^{-Q/2}.
$$
The right side is $o(u)$ by (8). On $T<p\le2T$ this puts a
**nonzero** multiple of $p$ among $O(1+T2^{-Q/2})$ integers,
each with $O(m)$ prime divisors. Thus the reciprocal sum of
eligible primes on the dyad is $O(m(2^{-\alpha Q}+2^{-Q/2}))$.
The probability of the four supports is at most the reciprocal
of their product. Summing over $R$ and the three other supports
costs $O(m^4)$ by the Euler product through $Z$. The $O(m)$
dyads, four inputs, $2^{4\beta Q}$ candidates and at most
$2^{\beta Q/100}$ endpoints still give a total of $o(1)$.
By Section 4 and Markov's inequality, at most $o(Q)$ slots in
probability can have both (7) and (8).

Let $B_a^-$ denote the part of $B_a$ supported on primes at
most $2^{\alpha Q}$. With probability tending to one fewer than
$\rho Q/10$ slots fail
$$
                    \prod_a B_a^-\le 2^{.005Q}.                 \tag{9}
$$
Indeed $\mathbb E(\prod_a B_a^-)^{1/\ln(2^{\alpha Q})}\ll1$
with absolute constant in the independent model. The log of
the Euler product for one input is bounded by
$\sum_{p\le Y}(p^{1/\ln Y}-1)/p\ll1$ with $Y=2^{\alpha Q}$.
Thus the failure probability is $O(\exp(-.005/\alpha))$, smaller
than $\rho/40$ on choosing $\alpha$ small enough. The one- and
two-slot estimates of Section 4 again give the required count.

In the absence of (8), replacing $B_a$ by $B_a^-$ in (7) costs
$O(m^{2+o(1)}2^{-.3Q})$ by counting the prime factors of each
true input. Multiply (7) by $d$ and substitute $N_a$ for $d z_a$.
For some integer $k$ we obtain
$$
 \left|k+\sum_a\sigma_a N_a(E(B_a^-)-E(A_a))-d\lambda\right|
                                                \le 2^{-.04Q}. \tag{10}
$$
By (9) the rational on the left before subtracting $d\lambda$
has denominator at most $2^{(.005+4\beta)Q}<2^{.01Q}$. Its
denominator in lowest terms has no reported prime by Section 3.

Suppose the reported prime $p$ were absent from all four $B_a^-$.
It occurs only at $A_{00}$ among the candidate supports, and
it is the largest prime of $A_{00}$. Thus $p$ divides the reduced
denominator of $E(A_{00})$. Since $p\nmid N_{00}$, it also divides
the reduced denominator in (10), a contradiction. Every report
on such a slot is therefore true in the stated sense.

## 6. Recovery and prediction

Take $c>0$ small enough that $2c/\tau<\rho/10$. By Sections 3–5
with probability tending to one, for all allowed corruptions the
number of reports is at least $\rho Q$ and the number of false
ones at most $\rho Q/4$. Select a row $r'\in[N,2N)$ satisfying
the most reported disjunctions. At least $\rho Q/2$ reports hold
both at $r$ and at $r'$. Their primes are distinct by Section 4.
Choose a witnessing input $a$ at $r$ and $a'$ at $r'$ for each.
For some fixed pair of inputs at least $\rho Q/32$ primes divide
$$
                      D(r'-r)+\delta_{a'}-\delta_a .           \tag{11}
$$
Their product is at least $2^{\rho\beta Q^2/256}>10X$ on taking
$C$ sufficiently large. Thus (11) is zero. If the two $v$ indices
differ this contradicts $p_*\nmid G$. Otherwise $D=2H_0$ and
the possible $u$ difference is $0,\pm1$, forcing $r'=r$.

In particular at each $t$ for uniform $r$ on the full progression, any list of at most
$2^{(.8-\eta)m}$ proposed grids depending on $t$ and the entire
record (2), for fixed $\eta>0$, has with probability tending to one
more than $cQ^2$ errors larger than $1/32$ in **each** proposal.
Indeed each grid has one decoded output and (2) allows only
$2^{o(m)}$ records at that $t$. The same conclusion holds for
predicting the actual grid of intact first harmonics with complex
tolerance $2\sin(\pi/32)$ for unit predictions.

This uses the signed comparison before any deletion. The grid
involves many different endpoints. It does not establish bias
or cancellation for the single prescribed endpoint.

## 7. Arbitrary steps

For progressions $r=r_0+\Delta l$ of length $M\ge X^\gamma$,
even with arbitrary positive integer $\Delta$, exclude the
primes of $D\Delta$ from $\mathcal P$. In $g_a$ include every
prime of $D\Delta$ dividing $t+Dr_0+\delta_a+s$. This is fixed
on the progression. Keep $f_a$ as in the original formula.
The values of $x_a^0$ in Section 3 need no change since $r<2N$.
The extra primes above $P$ have total reciprocal mass
$O(1/\ln m)$ by $D\Delta\ll X$, so the product lower bound,
the probability of candidate supports and the comparison error
all persist. Section 6 uses the full-size bound on the difference
of the original rows and so still works.

## 8. Exceptional probability

In the recovery theorem, including the arbitrary-step extension,
the exceptional probability can be bounded by
$$
                     \exp(-c_\gamma\sqrt m/\ln m).
$$
Here is a short argument that tolerates collisions of the
different shifted lists at the same prime. Work in the model
with one independent uniform residue per prime through
$Z_{\max}=2^{5Q}$. For any count $S$ of slots satisfying a
prescribed local test on the four supports, write $\mu$ for
its model mean. This includes the eligibility count, the
medium-prime exception allowing any candidate and endpoint in
(7), and the failure count of (9). None of these tests uses the
corruptions. The one-slot comparison of Section 4 gives the
same bounds on their means with error $o(Q)$.

Under this model, expose the residues one prime at a time and
form the martingale of conditional expectations of $S$.
Changing the residue at $p$ changes at most eight slot indicators,
since each of the four lists has length $Q<P<p$. The conditional
variance of an increment is at most $64\cdot 4Q/p$, by comparison
to a blank residue hitting none of the $4Q$ inputs. Indeed
conditional on the past the expected count as a function of
this residue agrees with the blank value except with probability
at most $4Q/p$, and changes by at most eight. The conditional
variance sum is therefore $O(Q\ln m)$. For $|u|\le1/8$ the
conditional exponential moment of a centered increment $Z'$
is at most $\exp(2u^2\mathbb E_{\rm past}[(Z')^2])$ by Taylor's
inequality. Multiplication and exponential Markov yield
$$
 \Pr_{\rm model}(|S-\mu|\ge x)
       \le 2\exp\left(-c\min(x^2/(Q\ln m),x)\right).
$$
Integrating this tail gives for even $d\le Q$
$$
 \mathbb E_{\rm model}|S-\mu|^d
       \le (C_3\sqrt{dQ\ln m}+C_3d)^d.
$$

Take $k=\lfloor c_4 Q\rfloor$ and let $d$ be the largest even
integer below $c_5 Q/\ln m$. Here $c_4>0$ is small in terms of
$\gamma,C$, and $c_5>0$ is sufficiently small in terms of
$c_4$ and the fixed error tolerances for the counts. On any
$d$ or fewer slots the prime expansion of Section 4 transfers
the joint law to the actual progression with total variation
error $\exp(-\Omega_\gamma(Q))$. Indeed the model mean number
of nonblank primes is $O(d\ln m)$, so truncating before order
$k$ costs $(O(d\ln m)/k)^k$. The coefficient sum including the
error majorant is at most $(1+100d Z_{\max})^k$. Choosing $c_4$
small gives $(1+100d Z_{\max})^k/M\le X^{-\gamma/2}$.

Expand $((S-\mu)/Q)^d$ in ordered tuples of centered slot
indicators, subtracting each indicator's model expectation.
Each product has absolute value at most one. The $Q^{-d}$
normalization cancels the tuple count, so the error of this
moment is still $\exp(-\Omega_\gamma(Q))$. At any fixed threshold
$\eta Q$ choose $c_5$ so that the model moment bound divided
by $(\eta Q)^d$ is $\le 2^{-d}$. The transfer error times
$\eta^{-d}$ is negligible since $d=o(Q)$. This proves the desired
tail for all three counts. The probability that a reporting prime
hits two of the tested inputs is already $\exp(-\Omega(Q))$
by Section 4. All other steps of recovery are deterministic.
