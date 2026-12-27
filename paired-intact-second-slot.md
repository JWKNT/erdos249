# Both full-row means after removing only the second slot

In the notation of [the original test](paired-intact-point.md),
keep the strict gap, both references, the step $h=ph_0$, $h_0=2\Pi$,
the ordinary first harmonic and all $N$ rows. Remove slot 2
from both lengths $L,m$. Write $\widetilde C_i^p$ for the modified
cosine means. Removing the same slot in the infinite sums leaves
the true omitted means $C_i^{o,p}$ unchanged.

There are absolute $c,\delta>0$ such that at every sufficiently
large scale, uniformly in the legal gap, all but $O(M^{1-\delta})$
legal primes $p\in[M,2M]$, $M=m^3$, have at least $cX/m$ starts
in the scan with
$$
              \max_i\widetilde C_i^p\le\rho-c,\qquad
         \min_i(C_i^{o,p}-\widetilde C_i^p)\ge c/2.           \tag{1}
$$
There is also a stronger alternative. For any fixed $\epsilon>0$,
outside the same type of exceptional set each prime has either
at least $cX/m$ **unmodified** starts with $\max_i C_i^p\le\rho-c$,
or at least $cX/m$ modified starts with $\max_i\widetilde C_i^p
\le\epsilon$. Here $c,\delta$ can depend on $\epsilon$.

One can restrict to any fixed interior interval of length $\asymp X$
with constants allowed to depend on the length fraction. The proof
gives no numerical $c$ and does not establish a strict gain in the
original unmodified comparison.

## 1. Quarter turns and the contrary hypothesis

Write $D=NM$, $B=\ln m$, $e(y)=\exp(2\pi i y)$, and use
$z(t)=e(Z_\infty(t))$, $f_p(t)=z(t+h)/z(t)$ and the original
complex remote mean $M^p(t)$ of [Many, §1](paired-intact-many.md).
Thus $f_p(t+1)=f_p(t)^2$. Put
$$
     b(t)=\big(\varphi(t+2+G)-\varphi(t+2)\big)/2\bmod2.
$$
Uniformly in the legal parameters,
$$
 \widetilde C_i^p(t)=(-1)^{b(t+ih)+b(t+(i+1)h)}
          \Re(M^p(t)\overline{f_p(t+ih)})+o(1).              \tag{2}
$$
Indeed $\Delta_G\Delta_h(E^{2rh}-E^{ih})V$ equals the negative of
the same expression on $\varphi$ by affine cancellation, and is
even. Slot 1 therefore contributes no phase and slot 2 only a sign.
A large integer with half-totient odd is a prime power or twice a
prime power with odd prime $3\bmod4$. The remote addresses with
this property cost $O(NB/m+\sqrt X\ln X)=o(N)$ rows. For primes
use Brun–Titchmarsh on the progression in $r$ of step $2h$,
dividing the form by two first in the even case. A nonunit class
has no primes since the modulus is below the values. The remaining
error in (2) comes from the uniform length-$m$ reference tail.

Suppose (1) fails. Since $C_i^{o,p}=\rho+o(1)$ uniformly,
by taking $c$ and $\delta$ decreasing slowly we have a sequence
of families $\mathcal P$ of $n=M^{1-o(1)}$ primes on each of which
$$
             \max_i\widetilde C_i^p(t)\ge\rho-o(1)             \tag{3}
$$
holds except at $o(X/m)$ starts, uniformly per prime. Indeed one
may use $c=\delta=1/k$ and choose scales arbitrarily large for
each $k$, with omitted error below $1/(2k)$. For the **original**
means the same lower bound holds except at $O(X/m)$ starts per
prime, since nonzero reference signs cost only $O(X/m)$ by the
prime number theorem and the higher power bound.

## 2. Concentration at ordinary starts

Sample $u$ uniformly in a fixed smaller interior interval with
$u+2\equiv3\bmod4$ and $(u+2,h_0)=1$. This has density $\asymp1/B$.
For $s=0,-2$ abbreviate $f_p^s(j)=f_p(u+s+jh_0)$. There are unit
numbers $U_{p,e}^s(u)$ for $e=0,1$ such that
$$
 \mathbb E_{u,p,|j|\le20D}
       |f_p^s(j)-U_{p,j\bmod2}^s(u)|^2=o(1),                 \tag{4}
$$
with $p$ uniform on $\mathcal P$.

Here are details of the localized input. As in
[the angular estimate, §6.1](paired-intact-angular.md), for
all but $o(1)$ of the centers the exceptional fraction for the
original lower bound tends to zero over $p, |j|\le AD$ at each
fixed ordinary time offset. Indeed its expectation for each such
test is $O(B/m)$ by translation, and we may diagonalize in integer
$A$ and offsets. All fixed windows are inside the scan since
$Dh_0=o(X)$. Use §8 of Many through (18) at these centers. The
exponentially weighted sampling sees vanishing exceptions at every
fixed offset, by truncation of its tail and bounded density ratios.
The narrow-bin reduction of Many §4 preserves both a putative
failure and these vanishing exceptional fractions, first on each
finite list and then diagonally. Only $n=M^{1-o(1)}$ is needed.
The difference argument after (18), exactly as for
[(4) of the model proof](paired-intact-model.md), gives
$$
 \sup_{|v|\le40D,\ 2\mid v}\mathbb E_{p,|j|\le40D}
                 |f_p^s(j+v)-f_p^s(j)|^2=o(1).
$$
Averaging over differences of pairs of indices of the same parity
in $[-20D,20D]$ gives (4) by taking normalized mean directions,
chosen arbitrarily if a mean vanishes. This uses no multiplier
estimate for positive density prime sets.

Two consequences in mean absolute error $o(1)$ over $u,p,q$,
with $q$ another independent draw from $\mathcal P$, are
$$
 U_{p,e}^0\simeq (U_{p,e}^{-2})^4,\qquad
 U_{q,e}^s U_{p,1-e}^s\simeq U_{p,e}^s U_{q,1-e}^s .          \tag{5}
$$
Indeed use doubling and the commuting product
$f_q^s(j)f_p^s(j+q)=f_p^s(j)f_q^s(j+p)$ on ordinary indices of
parity $e$, noting that $p,q$ are odd.

## 3. Sampling a prime at the common reference vertex

Take $|j|\le D$ uniformly, put $x=u+jh_0+2$, and weight the joint
law of $u,j,p,q$ by
$$
                R(u,j)=(m/B)\mathbf1_{x\ \mathrm{prime}} .
$$
This bounded-mass measure has total mass $\asymp1$. For fixed $j$
use the prime number theorem modulo four, since primality implies
the unit restriction. For fixed $u$, Brun–Titchmarsh gives
$\mathbb E_j R(u,j)\ll1$. Thus (5) still holds in weighted mean.
The following two transfers each take place in weighted mean
absolute error $o(1)$.

First, for $a=-1,0$ and $s=0,-2$,
$$
     M^p(u+s+(j+ap)h_0)\simeq \rho U_{p,(j+a)\bmod2}^s .      \tag{6}
$$
Write the remote phase at row $r$ as its remote omission times
$f_p^s(j+(2r+a)p)$. The mean remote omission is $\rho+o(1)$
uniformly by [the omitted computation](paired-poisson.md).
For the replacement in (4) put $k=j+(2r+a)p$, so $|k|\le 11D$.
For each $k,u,p$ we have $\sum_r R(u,k-(2r+a)p)\ll N$ by
Brun–Titchmarsh on the progression of step $2ph_0$, with the
same nonunit observation as before. Dropping the restriction on
$j$ in this upper bound is harmless. This proves (6).

Second, for any fixed integers $a\ne0,b$ and an array $S_p(u,k)$
with $\mathbb E_{u,p,|k|\le20D}|S_p(u,k)|^2=o(1)$, we have
$$
            \mathbb E_{u,j,p,q} R(u,j)|S_p(u,j+bp+aq)|=o(1).
                                                                    \tag{7}
$$
Indeed put $k=j+bp+aq$, so $|k|\le2D$ eventually. Cauchy reduces
this to bounded second moment over $|k|\le2D$ of
$\mathbb E_q R(u,k-bp-aq)$, uniformly in $u,p$. The diagonal
$q=q'$ costs $O(m/(Bn))$ by Brun–Titchmarsh. Off the diagonal
the two linear forms in $k$ are units at primes dividing $h_0$.
At other primes they have distinct roots except at divisors of
$a(q-q')$. Those exceptional primes are $>P$ and have bounded
singular product since $|a(q-q')|=O(M)$. The two-form upper sieve
therefore bounds the count by $O(D(B/m)^2)$.

For detail, one may ignore all primes dividing $h_0a(q-q')$.
Use Selberg's upper sieve with squarefree support $d\le X^{.01}$
on the remaining primes $\ell\le X^\tau$ for a sufficiently small
fixed $\tau>0$. There are $2^{\omega(d)}$ forbidden classes for
simultaneous divisibility by some form at each prime of $d$.
The denominator sum with factors $2/(\ell-2)$ is $\gg(m/B)^2$.
Indeed the unrestricted product has this size by Mertens and the
weighted mean of $\ln d$ is $\le(2\tau+o(1))\ln X$, so truncation
retains a fixed fraction. The rounding cost
$O(\sum_{d\le X^{.02}}6^{\omega(d)})=X^{.02+o(1)}$ is negligible.
This proves (7).

## 4. Recovering two edges together

Write $e=j\bmod2$ and suppress $s$ momentarily. The exact identities
$$
 \begin{aligned}
    f_p(j-p)f_p(j)&=f_q(j-p)f_p(j-p+q)f_p(j+q)/f_q(j+p),\\
    f_p(j+p)&=f_q(j+p)f_p(j+p+q)/f_q(j+2p)
 \end{aligned}
$$
follow by canceling vertex values. Each factor on the right can
be replaced by its direction by (7), interchanging $p,q$ when
needed. The first quotient cancels the two $q$ directions, and the
second uses (5). Thus in weighted mean at both offsets $s$,
$$
     f_p^s(j-p)f_p^s(j)\simeq U^s_{p,1-e} U^s_{p,e},\qquad
     f_p^s(j+p)\simeq U^s_{p,1-e}.                           \tag{8}
$$
No replacement of either incident edge individually has been used.

## 5. Four tests and a contradiction

Set $t=x-2-h$, $t'=x-2$. The modified lower bound (3) applies
at $t,t',t-2,t'-2$ except on weighted mass $o(1)$. Indeed at each
fixed $p,j$ the conditioning of $u$ and the weight together cost
$O(m)$ relative to a uniform start. Except on further mass $o(1)$,
the signs in (2) for the two references at these four starts are
respectively
$$
                     (-,-),\quad(-,+),\quad(+,+),\quad(+,+).
$$
To check this, the only reference address contributing odd
half-totient is $x$, a prime $3\bmod4$. All other distinct addresses
are $x+d$ with nonzero $d=O(X)$ by legal separation. They are odd.
Higher prime powers cost $O(\sqrt X\ln X)$ integers per address.
The pair $x,x+d$ costs $O(XB/m^2)$ by the two-prime upper sieve
with singular factor $\ll |d|/\varphi(|d|)\ll B$, using §3 with
one forbidden class at primes dividing $d$ and two at the others.
Here $2\mid d$. The sieve denominator is $\gg m^2\varphi(|d|)/|d|$
by the same truncation and Mertens. Indeed, for each odd $\ell\mid d$
the ratio of the one-class to two-class factors is
$(\ell-2)/(\ell-1)=(1-1/\ell)(1+O(1/\ell^2))$.
For the bound on $|d|/\varphi(|d|)$ use Mertens through $m$
and count the remaining prime factors.
Both costs remain negligible after the $O(m)$ loss.

Choose samples along the sequence satisfying all these conclusions
with errors tending to zero, possible since weighted mass is bounded
below. Pass to limits of the finitely many unit phases. Denote by
$L,R$ the limits of $U^0_{p,1-e},U^0_{p,e}$ and by $l,r$ the limits
at offset $-2$. Let $a,b,d$ be the limits of $f_p^0$ at $j-p,j,j+p$
respectively, and $a',b',d'$ the earlier limits. Then
$$
          L=l^4,\quad R=r^4,\quad a=(a')^4,\quad b=(b')^4,
          \qquad ab=LR,\quad a'b'=lr,\quad d=L,\quad d'=l .
$$
By (2), (3), (6), the earlier test at $t-2$ forces $a'=l$ or
$b'=l$, and $t'-2$ forces $b'=r$ or $d'=r$. Thus $a'=l$.
Indeed otherwise $b'=l=d'$ forces $r=l$, and $a'b'=lr$ from
(8) gives $a'=l$ after all. Consequently $a=L$ and $b=R$.
At $t,t'$ the respective modified maxima in the limit are
$$
           -\rho\Re(R\overline L),\qquad
            \rho\Re(R\overline L).
$$
At least one is nonpositive, contradicting (3). This proves (1).

For the stronger alternative, suppose both options fail along
a sequence chosen as before. Use the unmodified lower bound
$\max_i C_i^p\ge\rho-o(1)$ except at $o(X/m)$ starts in §2 and
at the earlier two starts of §5. By the same density calculation,
the modified maxima at $t,t'$ now both exceed $\epsilon$ outside
weighted mass $o(1)$. The opposite limiting maxima above give
the same contradiction.

## 6. A stronger alternative using the original second reference

For each fixed $\epsilon>0$, for some $c,\delta>0$ and again
outside $O(M^{1-\delta})$ primes, at least one of the following
holds for each prime.

* At least $cX/m$ starts have $\max_i C_i^p\le\rho-c$.
* At least $cX/m$ starts have $\max_i\widetilde C_i^p\le-\rho+\epsilon$.
* At least $cX/B$ starts satisfy **both**
  $|C_0^p-\rho|\le\epsilon$ and $C_1^p\le-\rho/2+\epsilon$
  in the unmodified test.

If all fail, use the same sequence argument and the same weighted
sample as for the stronger alternative in §5. Put
$R\overline L=e(\theta)$ in the limit. At $t$ the modified maximum
is $-\rho\cos(2\pi\theta)$. Thus failure of the second option forces
$\rho(1-\cos(2\pi\theta))\ge\epsilon$, giving
$\|\theta\|\gg_\epsilon1$. Some $0\le s\le s_\epsilon$ now has
$\|2^s\theta\|\ge1/3$. Double until the norm first reaches $1/6$,
then once more if it is below $1/3$.

To see this angle in the original test, add an ordinary index
$k\in[-D,D]$ uniform of parity $1-e$, where $e=j\bmod2$.
At $u+k h_0+s$ the limiting unmodified pair is
$$
                 \rho,\qquad \rho\cos(2\pi\,2^s\theta).
$$
Indeed apply (4) at $k,k+p$ and, averaged over the rows,
$k+2rp$, all inside $[-20D,20D]$. The conditional mass in $j$
is bounded after integrating out $j$ at each parity, so these
replacements have mean error $o(1)$. Raise the directions to
$2^s$ using exact squaring and apply the uniform remote omission
estimate at the shifted start. All finitely many $s$ can be
tested together. After integrating out $j$, each such start costs
only $O(B)$ relative to uniform sampling. Failure of the third
option therefore excludes these inequalities outside weighted
mass $o(1)$ for all tested $s$. Choosing a limiting sample as in
§5 gives a contradiction at the $s$ just found.

## 7. The cost of restoring slot 2

At each prime the original and modified means agree up to $o(1)$
except at $O(X/m)$ starts, by (2) and the reference sign count.
Consequently **if $S$ is rational**, the uniform unmodified
identity $C_i^p=C_i^{o,p}$ implies an upper bound $O(X/m)$ for
the number of starts with even one fixed positive modified gain.
In that case the first and third options of §6 are impossible
for small fixed $\epsilon$, and the second attains this order.
Thus the proof does not exclude a sign at a reference vertex
undoing the entire gain when slot 2 is restored.
