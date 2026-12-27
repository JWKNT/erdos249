# A prescribed late deletion in every pair of neighbors

In the [original disjoint test](paired-disjoint.md), delete
the same slot $n$ in all columns at both lengths. At every
sufficiently large scale, for every legal gap and step and
every prescribed
$$
            3\log_2m\ \le\ m-n+1\ \le\ .018m,
$$
**each pair of consecutive physical starts** contain one where
both actual moduli are below $.830$. The same start works
after subtracting the true omitted turns. The omissions are
unchanged by the deletion, and their cosine means tend to
$.83498887\ldots$ uniformly. Thus both gains exceed $.0049$.

This uses the ordinary first harmonic, all the original rows
and an arbitrary choice of the deleted position in the stated
range. There is no exceptional set of indices. It still
requires a change to the lists.

## 1. Changes at a bounded number of boundaries

Use $m=\lfloor\log_2 X\rfloor+1$, $B=\ln m$, $P=m/10$,
$\Pi=\prod_{p\le P}p$ over primes, $h=2p_*\Pi$ for a legal
step prime $p_*\in[m^3,2m^3]$, $N=\lfloor X^{.8}\rfloor$,
$N\le r<2N$ and $L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor$.
Let $G$ be the original strict gap. Put
$$
 e(x)=\exp(2\pi i x),\quad \Delta_b f(x)=f(x+b)-f(x),\quad
 D=\Delta_h\Delta_G,\quad
 V(y)=\sum_{\substack{1<d<y,\ d\mid y\\(y/d,\Pi)=1}}\varphi(d).
$$
Choose a nonempty set $S\subseteq[1,L]$ of deleted positions.
Write $w_j=\mathbf1_{j\in S}$ for all $j\ge1$ and set
$$
 \begin{aligned}
 B_a(x)&=\sum_{1\le j\le a}(1-w_j)2^{-j}V(x+j),\\
 A_i(t)&=D B_L(t+2rh)-D B_m(t+ih),\\
 Y_i(t)&=D B_\infty(t+2rh)-D B_\infty(t+ih),
                   & U_i(t)&=A_i(t)-Y_i(t),\quad i=0,1 .
 \end{aligned}
$$
The true omitted turns $U_i$ are independent of $S$.
Write $\mathcal J=\{j\ge1:w_j\ne w_{j+1}\}$,
$d=|\mathcal J|$, $j_0=\min\mathcal J$ and $u=m-j_0$.

**Theorem.** For every fixed $d\ge1$, assume
$$
                    3\log_2 m\le u\le c_dm/d,\quad
 c_1=.030,\quad c_d=.036\quad(d\ge2).                \tag{1}
$$
Take any two consecutive physical starts $t,t+1$.
Give the common record $\mathcal R$ of all prime incidences
through $Y_{\rm low}=m\exp(2\sqrt B)$ at the four remote inputs
of each position $L+1,\ldots,L+\lceil 4\sqrt B\rceil$
at these starts. Put
$$
  H(Z)=\mathbb E_r|\mathbb E_r[e(Z)\mid\mathcal R]|,\qquad
  M(x)=\max_{\substack{i=0,1\\Z=A_i,Y_i}}H(Z(x)).
$$
Uniformly for large scales,
$$
             \boxed{2M(t)+M(t+1)<3\cdot .830 .}                 \tag{2}
$$


In particular the conclusion covers arbitrarily long initial
deletions ending at $j_0$ ($d=1$), or single deletions
$n=j_0+1$ ($d=2$), with the respective ranges above.
All starts belong to the original scan. The omitted cosine means
are unchanged, with the stated limit by
[the omission law](paired-poisson.md) and the uniform
$o(1)$ bound on the reference tails in
[the original trial](paired-disjoint.md#2-disjointness-and-exact-cancellation).

## 2. Eliminating the initial angle

By [the tail calculation](paired-poisson.md#2-reduction-to-individual-large-primes)
at harmonic one, the remote omission equals a function of
$\mathcal R$ up to $o(1)$ in mean absolute error. The reference
part is deterministic. Consequently $H(A_i(x))=H(Y_i(x))+o(1)$
for both starts. Also the complete references differ by a
deterministic rotation. Choose $\alpha,\beta$ depending only
on $\mathcal R$ to attain the two mean conditional moduli for
$Y_0(t)$ and $Y_0(t+1)$ by projection onto those directions.

Write $x=Y_0(t)$ and $y=Y_0(t+1)$ in turns. Index shifting
and integrality at the first slot give
$$
 \begin{aligned}
   y-2x&\equiv c+
     \sum_{j\in\mathcal J}(w_{j+1}-w_j)2^{-j}
       \sum_{a,b=0}^1(-1)^{a+b} V(z_{jab})\pmod1,\\
   z_{jab}&=t+j+1+(2r+a)h+bG,                                  \tag{3}
 \end{aligned}
$$
with deterministic $c$ from the reference. All $4d$ inputs
are distinct. In particular an equality across sides would
give $p_*\mid G+e$ with $|e|\le m$.

For $\|v\|$ the distance to the nearest integer, put
$$
          F(v)=\cos(2\pi\|v\|/3),\qquad 1/2\le F\le1 .
$$
For any two angles in radians with $2u_1-u_2=\theta\bmod 2\pi$,
$|\theta|\le\pi$, the maximum of
$(2\cos u_1+\cos u_2)/3$ equals $\cos(\theta/3)$.
Indeed stationarity gives $\sin u_1=-\sin u_2$.
The case $u_1-u_2=\pi\bmod 2\pi$ gives at most $1/3$,
and $u_2=-u_1\bmod 2\pi$ gives the stated maximum.
It follows that
$$
 \frac{2M(t)+M(t+1)}3\le
       \mathbb E_r F(y-2x+2\alpha-\beta)+o(1).                 \tag{4}
$$
This step puts no restriction on how $x$ depends on (3).
The function $F$ is Lipschitz and
$\int_0^1 F=3\sqrt3/(2\pi)$.

## 3. A comparison of residue records

For each of a finite set of primes $m/10<p\le X$ specify
$a_p$ distinct hit classes for $r\bmod p$, where
$1\le a_p\le(\ln m)^{O(1)}$. Record either the class hit
or a miss. The model uses independent uniform residues, also
independent of $r$. Write $b$ for the product of hit primes
in the actual record and $b'$ for the model counterpart.
For $D_*=X^{.798}$ we have
$$
 \boxed{\displaystyle
   \|\mathcal L_{\rm act}-\mathcal L_{\rm mod}\|_{\rm TV}
          \le \Pr\{b(b')^2>D_*\}+o(1).}                       \tag{5}
$$
Here the laws are those of the **entire** records.

Fix a prescribed record with product $b\le D_*$, including
the specific classes at its hit primes. Put $W=(D_*/b)^{1/2}$.
In this paragraph all sieve indices are squarefree and use only
the remaining primes. Put $f(p)=a_p/p$, $g(p)=f(p)/(1-f(p))$,
extending both multiplicatively. Let
$$
   G_W=\sum_{l\le W}g(l),\qquad
   \sum_{\substack{l\le W\\q\mid l}}\lambda_l f(l)
                      =\mu(q)g(q)/G_W\quad(q\le W).
$$
By inversion $\lambda_1=1$, and
$$
 |\lambda_l|=
 \frac{\prod_{p\mid l}(1+g(p))}{G_W}
               \sum_{k\le W/l,\ (k,l)=1} g(k)\le1,
$$
since each divisor of $l$ times such a $k$ is counted in $G_W$.

Majorize the record indicator by the indicator of the requested
classes at primes of $b$, multiplied by the square of the sum
of $\lambda_l$ over $l$ made up of remaining hit primes.
In the model its expectation is
$$
 \frac1b\sum_{l,k\le W}\lambda_l\lambda_k f([l,k])
   =\frac1b\sum_{q\le W}\frac1{g(q)}
        \left(\sum_{\substack{l\le W\\q\mid l}}\lambda_l f(l)\right)^2
   =\frac1{bG_W},
$$
using $1/f((l,k))=\sum_{q\mid(l,k)}1/g(q)$.
The exact model mass of the prescribed record is
$b^{-1}\prod_{p\nmid b}(1-f(p))$, with the product restricted
to our primes. Thus multiplying the majorant by
$\Pr(b'\le W)$ makes its expectation at most the exact mass.
Indeed $G_W\prod_{p\nmid b}(1-f(p))$ is the probability
that the product of the **remaining** model hits is at most $W$.

For each expanded term the Chinese remainder theorem gives
rounding error at most $1/N$ per choice of classes. All moduli
are $\le D_*$, with $O(m/\ln m)$ prime factors each, so
the class choices cost $X^{o(1)}$ including those at $b$.
The sum of $W^2$ over all integer $b\le D_*$ is
$O(D_*\ln D_*)$. Hence the total rounding error is $o(1)$.
On summing over any set of records, its actual probability
weighted by $\Pr(b'\le (D_*/b)^{1/2}\mid b)$ is bounded above
by its model probability plus $o(1)$. The weight is zero
for $b>D_*$. This proves (5) by taking the supremum over sets.

Suppose now all primes are $\le e^\ell$ for
$\ell=(c_d/d)\ln X+o(m)$ and $a_p\le4d$ above $Y_{\rm low}$.
Set
$$
  \Psi(s)=\int_0^1 (e^{sv}-1)\frac{dv}v
       =\sum_{j\ge1}\frac{s^j}{j\,j!},\qquad
  x_*=\frac{\ln D_*}{\ell}.
$$
For fixed $s>0$, by prime summation,
$$
 \mathbb E (b')^{s/\ell}
 \le\exp\left(\sum_p\frac{a_p}p(p^{s/\ell}-1)\right)
 \le\exp(4d\Psi(s)+o(1)).                                      \tag{6}
$$
The primes through $Y_{\rm low}$ cost $o(1)$ in the exponent since
$\ln Y_{\rm low}=O(\ln m)$ and $\ell\asymp m$.

Define $T(b)=\min((\ln b)/\ell,x_*-1)$. For any fixed $t>0$,
$$
                 \mathbb E e^{tT(b)}\le \exp(4d\Psi(t)+o(1)).
$$
Indeed expand $b^{t/\ell}$ as a sum over divisors $l\mid b$
with coefficients $\prod_{p\mid l}(p^{t/\ell}-1)$.
Keeping $l\le D_*$ majorizes $e^{tT(b)}$. If $b> D_*e^{-\ell}$,
take successive hit primes up to first passage above
$D_*e^{-\ell}$. Every subproduct still fits. Each retained
term has actual expectation within relative error $O(D_*/N)$
of its model expectation by CRT, so (6) applies.

On the event in (5),
$T(b)+\max(1,2\ln(b')/\ell)\ge x_*$. With $t=s/2$ this
proves that the distance in (5) is at most
$$
 \exp\left(d\left[4\Psi(s/2)+4\Psi(s)
                         -\frac{.798s}{2c_d}\right]\right)
             (1+e^{s/2-4d\Psi(s)})+o(1)<.0009 .                \tag{7}
$$
Take $s=1.65$ for $d=1$, $s=1.35$ otherwise. The square
bracket is below $-7.08$ and $-3.78$ respectively.
For instance sum the series through $j=12$ and bound the
remainder by twice term 13.

## 4. The actual boundary terms

For each $z=z_{jab}$ in (3), write $z^*$ for its value at $r=N$.
Use the exact identity
$$
 V(z)=zF_P(z)\left(1-\prod_{\substack{p>P\\p\mid z}}
                        (1-1/p)\right)-\chi(z),
$$
where $F_P(z)=\prod_{p\le P,\ p\mid z}(1-1/p)$ and
$\chi(z)=\mathbf1_{(z,\Pi)=1}$ are constant on the rows.
Replace the prefactor $z$ by $z^*$ and keep primes through
$Y=2^u\exp(\sqrt B)$, always retaining the deterministic
factor at $p_*$ if present. The total mean absolute error
in (3) is
$$
   \ll_d 2^u\left(Nh/X+1/Y+B/N\right)=o(1).
$$
Indeed $Nh/X=X^{-.05573\ldots+o(1)}$, and the expected
sum of discarded reciprocals at one input is bounded by
$\sum_{Y<p\le4X}(1/p^2+1/(pN))$. No expansion of the retained
product is needed.

At primes $P<p\le Y$ except $p_*$, record the residue of $r$
if it hits one of the $4d$ inputs or one of the additional
labels requested in $\mathcal R$ for $p\le Y_{\rm low}$. Merge any
coincident classes. All remaining observations are deterministic.
Apply (7) with $\ell=(c_dm/d)\ln 2+\sqrt B$.
We can therefore evaluate (4) with the truncated product in the
independent residue model for a cost of at most
$.00045+o(1)$, since the oscillation of $F$ is $1/2$.

Above $Y_{\rm low}$, we may further use independent Bernoulli hits
of probability $1/p$ for each of the $4d$ inputs, for $o(1)$
cost. Indeed, primes dividing any difference of two inputs
have total reciprocal sum $O_d(m/Y_{\rm low})$ in this range, since
the differences are nonzero and $O(X)$. At all other primes
the cost of replacing exclusive hits by independent ones
is $O_d(1/p^2)$ per prime. Continue to handle $p_*$
deterministically.

## 5. One hidden prime at the first boundary

For each of the four inputs at $j_0$ consider the complete
dyadic intervals $[Q,2Q)$ in
$$
             [\max(Y_{\rm low},2^{u/3}),\,2^{.99u}] .
$$
Primes at the endpoints can be omitted. By Mertens' theorem,
the probability of no hit for one input is at most
$1/(3\cdot .99)+o(1)$, since $\ln Y_{\rm low}=(1+o(1))\ln m$.
Omitting $p_*$ here costs $o(1)$. The probability that any
of these intervals has two or more hits at that input is
$O(\sum_Q 1/(\ln Q)^2)=o(1)$. Thus except with probability
at most $(100/297)^4+o(1)$, some input has a dyadic interval
with exactly one hit.

Disclose the counts on these intervals, select the first such
input and interval in a fixed ordering, and disclose all
outcomes except the prime of that hit. Conditional on the
disclosures the prime $p$ has weights proportional to
$1/(p-1)$ in $[Q,2Q)$ excluding $p_*$. In particular
$\mathcal R$ and both rotations in (4) are already fixed.
The argument of $F$ has the form $C+T/p$, with
$$
                 2^u/\ln Y\ll |T|\ll 2^u .
$$
Indeed the coefficient is $\pm 2^{-j_0}z^*$ times the
remaining Euler factors, with the lower bound from Mertens.

For each fixed nonzero integer $k$ we have
$Q^{.005}\le |kT|/Q\le Q^4$ for large scales.
By [the reciprocal prime sum](carry-density.md#2-an-exponential-sum-over-primes)
and partial summation, the conditional expectation of
$e(kT/p)$ is $o(1)$ uniformly. The normalizing sum of
weights is $\asymp1/\ln Q$ by the prime number theorem.
Trigonometric approximation of the continuous $F$ now
gives its uniform integral plus $o(1)$, uniformly in $C$.
Using $F\le1$ on failure, (4) is at most
$$
 \frac{3\sqrt3}{2\pi}
  +\left(1-\frac{3\sqrt3}{2\pi}\right)(100/297)^4
  +.00045+o(1)<.830 .
$$
This proves (2). With no deletion (3) has no remote
boundary term and the projection bound can equal one.
No separation for the unmodified trial follows.
