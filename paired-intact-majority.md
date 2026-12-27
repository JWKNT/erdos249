# Recovering all mixed differences from a majority of intact rows

Use [the original comparison](paired-disjoint.md) at frequency one.
The total angular distance on the **actual odd pairing**
with $d=p$ and $v=2rp$ controls every auxiliary mixed difference
with an even second shift in the ranges below. One can keep just a
fixed positive fraction of the primes and **any majority of
rows at each individual start**. The exceptional rows can
depend on the prime and the start. The transfer needs no
arithmetic hypothesis about $S$. In particular it is compatible
with exact agreement.

## 1. Recovering all short and even long steps

Let $M=m^3$, $D=NM$, $h_0=2\Pi$, $T=Dh_0$, $H$ denote unit translation
in an auxiliary integer index $j$, and $D_a=H^a-1$. Take
any $\mathbb R/\mathbb Z$-valued sequence $z(j)$ and at least
$\delta M/\ln M$ primes $p$ in $[M,2M]$. At each $(p,j)$
take an arbitrary subset $\Omega_{pj}$ of $[N,2N)\cap\mathbb Z$
of size at least $(1/2+\eta)N$, with $\delta,\eta>0$ fixed.
Then for every $0\le d\le2M$ and even $0\le v\le8D$,
$$
 \sum_{|j|\le D}\|D_dD_v z(j)\|
 \ll_{\delta,\eta}
 \mathbb E_p\sum_{|j|\le100D}\frac1N
        \sum_{r\in\Omega_{pj}}\|D_p D_{2rp} z(j)\|.             \tag{1}
$$
The absolute values are circular distances. The estimate
is linear down to arbitrarily small errors. Taking just half
the rows would fail for $z(j)=j^2/8$ and the even rows.

In physical coordinates take the sequence
$z(j)=2^{t+jh_0}(2^G-1)S$ modulo one. Sum (1) over centers
within $T$ of $J$ and divide by $2D+1$. Thus on any fixed
larger interior $J'$ we have
$$
 L_J(G)\ll_{\delta,\eta}
 \mathbb E_p\sum_{t\in J'}\frac1N
       \sum_{r\in\Omega_{pt}}R_G(t;p,2rp),                     \tag{2}
$$
where $R_G$ is the distance in §7 of [the angular theorem](paired-intact-angular.md).
The right side is bounded above by $L_{J'}(G)$ by dropping
the row restriction. In particular for all but an arbitrarily
small fixed proportion of the legal primes **individually**,
the same lower bound holds with that one prime in place of
the average, even using the smallest $(1/2+\eta)N$ terms
at each $t$. Otherwise take the offending primes as the
family in (2). The rows here are exactly
$\|A_{r,0}^p(t)-U_{r,0}^p(t)\|$ for either original cutoff.

We give two elementary facts about prime steps first.

## 2. Short additive representations by the chosen primes

Throughout, $\mathcal P$ is any set of at least
$\delta M/\ln M$ primes as above, with the lower constant
allowed to decrease by a fixed factor. Every integer of
absolute value at most $4M$ is a sum of $O_\delta(1)$ signed
members of $\mathcal P$, repetitions allowed.

Indeed the collision estimate in
[§3 of the model proof](paired-intact-model.md)
gives $|\mathcal P-\mathcal P|\gg_\delta M$. Choose a
positive $a\asymp_\delta M$ in this difference set.
In $\mathbb Z/a$ let $B$ be the image of the difference set
together with the signed primes of the family and zero.
It is symmetric, generates the whole group since distinct
primes have gcd one, and has size $\gg_\delta a$ by bounded
multiplicity of reduction. On any shortest path from zero
using $B$, the translates of $B$ at every third vertex are
disjoint. Thus all path lengths are $O_\delta(1)$. Lift back
and correct with $O_\delta(1)$ copies of $\pm a$.

## 3. Removing rational slopes of period $p$

Suppose $\theta_p\in\mathbb R/\mathbb Z$, $p\theta_p=0$,
and for every $p,q\in\mathcal P$
$$
                 \|q\theta_p-p\theta_q\|\le\xi.               \tag{3}
$$
If $\xi$ is sufficiently small depending on $\delta$ and
$M$ sufficiently large, **all** the $\theta_p$ are zero.

We prove this by contradiction with $\xi\to0$. In any
relation $\sum_p a_p p=0$ of bounded length $\sum|a_p|$,
$\gamma=\sum_p a_p\theta_p$ satisfies
$\|q\gamma\|\ll\xi$ for every $q\in\mathcal P$. Hence
$\|n\gamma\|\ll_\delta\xi$ throughout $1\le n\le M$ by §2,
so $\|\gamma\|\ll_\delta\xi/M$ by taking consecutive lifts.
Constants may depend on the bounded length.

Represent $0\le n\le4M$ as in §2 and call the corresponding
sum of angles $f(n)$, using singletons at the primes and
the empty sum at zero. Its additive defect is $O_\delta(\xi/M)$.
There is a real $\lambda$ with
$$
            \|f(n)-n\lambda\|\ll_\delta\xi/M
                              \quad(0\le n\le4M).               \tag{4}
$$
Indeed set $L=4M$, choose $L\lambda_0=f(L)\pmod1$ and
put $b(n)=e(f(n)-n\lambda_0)$ on the cyclic group modulo $L$.
It is multiplicative up to $O_\delta(\xi/M)$ by splitting
a sum crossing $L$ at the endpoint. The mean of
$b(n)b(j)\overline{b(n+j)}$ is $1+o(1)$, so Parseval gives
a Fourier coefficient of modulus at least $1/2$. Fourier
transforming $b(n+j)=b(n)b(j)+O_\delta(\xi/M)$ in $j$ at
that coefficient gives uniform proximity at the same scale
to its character. This proves (4).

It follows that $\|p^2\lambda\|=o(1)$ for every chosen
prime. The elementary estimate in §4 gives
$M^2\|\lambda\|=o(1)$. Then (4) yields
$\|\theta_p\|=o(1/M)$ uniformly, and $p\theta_p=0$
forces the assertion.

## 4. An inverse estimate for quadratic phases on primes

If $\|p^2\lambda\|=o(1)$ uniformly on the positive relative
density family above, then $M^2\|\lambda\|=o(1)$.

We include the sieve details. Put $Z=M^{.001}$. For a modulus
$q$ one may majorize primes in $[M,2M]$ by
$(\sum_{d\mid n,d\le Z}\lambda_d)^2$ with $\lambda_1=1$,
$|\lambda_d|\le d$, supported on squarefree $d$ coprime to
$q$, satisfying
$$
 \sum_{d,e}\frac{\lambda_d\lambda_e}{[d,e]}
       =1/\mathcal H,\qquad
 \mathcal H=\sum_{r\le Z,(r,q)=1}\frac{\mu^2(r)}{\varphi(r)}
             \gg \frac{\varphi(q)}q\ln M .
$$
Indeed set $\sum_{d\le Z:\ r\mid d}\lambda_d/d=
\mu(r)/(\varphi(r)\mathcal H)$ for $r\le Z$ coprime to $q$
and zero otherwise. Invert on multiples, and use
$(d,e)=\sum_{r\mid d,e}\varphi(r)$. The lower bound follows
by grouping the reciprocal sum over $n\le Z$ coprime to $q$
by radical and extending each group to all powers of those
primes. This restricted harmonic sum is at least
$(\varphi(q)/q)\sum_{n\le Z}1/n$ by separating the part
supported on primes of $q$. Consequently in any interval $I_1$
in this dyadic range, on any reduced class modulo $q$, the
prime count is
$$
              \ll |I_1|/(\varphi(q)\ln M)+Z^4.                  \tag{5}
$$

Choose a reduced approximation
$\lambda=a/q+\beta/M^2$, $q\le M^{3/2}$,
$|\beta|\le 2M^{1/2}/q$ by Dirichlet's theorem. For
$q\ge M^{.1}$, every fixed $k\ne0$ and $d\le Z^2$,
$$
          \sum_{M\le dn\le2M}e(k\lambda d^2 n^2)
                                          \ll_k M^{.96}.      \tag{6}
$$
Squaring and summing geometric progressions bounds the
square by a constant times
$$
    M/d+\sum_{1\le u\ll_k dM}\min(M/d,\|u\lambda\|^{-1}).
$$
In each string of $q/4$ consecutive $u$ the points are
spaced by $\gg1/q$ by the rational approximation. Thus the
last display is $\ll_k M/d+(dM/q+1)(M/d+q\ln q)$, sufficient.
For fixed small $\tau>0$ use a fixed trigonometric majorant
of $\mathbf1_{\|x\|\le\tau}$ of integral $\ll\tau$ by
uniform approximation of a continuous majorant. Apply it to
$\lambda n^2$ with the above sieve weights for modulus one.
By (6) and expansion of the square the resulting upper bound
for primes in the arc is
$O(\tau M/\ln M)+O_\tau(Z^4 M^{.96})$. Letting $\tau$
be sufficiently small excludes this range.

Suppose $q<M^{.1}$ but $q\to\infty$. The reduced residues
$r$ have $a r^2/q$ uniformly distributed modulo one, uniformly
in $(a,q)=1$. Indeed at a fixed nonzero frequency $k$, inclusion
and exclusion at the primes dividing $q$ bounds the complete
sum by $O_k(\tau_0(q)\sqrt q)$ with $\tau_0$ the divisor
count. For each divisor $d\mid q$ use the sum modulo $q/d$
with coefficient $kad$ and the bound
$\sqrt{(q/d)(2kad,q/d)}$ from squaring and summing a linear
character. Divide by $\varphi(q)=q^{1-o(1)}$ and use Fourier
approximation. This gives the assertion also uniformly over
translated fixed arcs. Partition $[M,2M]$ into
$O_\tau(1+|\beta|)$ intervals on which $\beta n^2/M^2$
changes by at most $\tau$. The condition $\|n^2\lambda\|\le\tau$
uses at most $O(\tau)\varphi(q)$ reduced residues on each.
By (5) the prime count is
$O(\tau M/\ln M)+O_\tau((1+|\beta|)q Z^4)$, again impossible.

Finally pass to fixed $q,a\bmod q$. If $|\beta|$ stays
bounded below, the acceptable real intervals for each
class have total length $O(M\tau(1+|\beta|^{-1}))$ and
number $O(1+|\beta|)$ by monotonicity on $[M,2M]$.
Equation (5) again suffices. Thus $\beta\to0$, and $q=1$
since a unit square times $a$ cannot vanish modulo $q>1$.
This proves the inverse estimate.

## 5. Proof of (1)

Write $E$ for its right side divided by $D$ before the implied
constant. If $E$ is larger than a sufficiently small fixed
constant the claim is trivial. Retain at least half the
primes for which their own normalized cost is $\le2E$.
For each such $p$ set $u_p=D_p z$. Then
$$
  D^{-1}\sum_{|j|\le45D}
       \|u_p(j+2kp)-u_p(j)\|\ll_\eta E\qquad(|k|\le\eta N/2).
$$
Indeed take $r\in\Omega_{pj}$ and
$r-k\in\Omega_{p,j+2kp}$, in at least $\eta N$ ways,
and compare through $u_p(j+2rp)$. Each of the two costs
is summed on the original enlarged window. By a bounded
number of such shifts the estimate holds for $|j|\le20D$
whenever both endpoints are in $[-20D,20D]$, for each
$|k|\le20D/p$. Thus there is a function $h_p$ of period
$2p$ with
$$
    D^{-1}\sum_{|j|\le20D}\|u_p(j)-h_p(j)\|\ll_\eta E.         \tag{7}
$$
For example average the pairwise estimates over starts
in each class, using that every class has $\asymp N$ points,
then take one representative per class minimizing the sum.

For distinct retained primes $p,q$ the exact identity
$D_q u_p=D_p u_q$ and (7) give mean distance $O_\eta(E)$
between $D_q h_p$ and $D_p h_q$ on a full common period.
Indeed there are many periods of length $2pq$ in $[-19D,19D]$.
On either parity $e$ the two variables are independent by
CRT. Hence each is within mean distance $O_\eta(E)$ of
the same constant $c_{pq,e}$ by the triangle inequality.
Choose this constant symmetrically. Applying the comparison
twice and using that both primes are odd gives
$$
     \mathbb E_{j\bmod 2p,\ j\equiv e\bmod2}
         \|D_{2q}h_p(j)-c_{pq}\|\ll_\eta E,
       \qquad c_{pq}=c_{pq,0}+c_{pq,1}.                       \tag{8}
$$
For $q=p$ use $c_{pp}=0$.

By §2 and the triangle inequality in (8), every shift
$D_{2k}h_p$ for $k\bmod p$ is within mean distance
$O_{\eta,\delta}(E)$ of a constant, the same on both parities.
For $f(j)=e(h_p(2j))$ on $\mathbb Z/p$, every correlation
$\mathbb E_j f(j+k)\overline{f(j)}$ therefore has modulus
$1-O_{\eta,\delta}(E)$. Averaging the squared moduli over $k$
shows $\sum_a|\widehat f(a)|^4\ge1-O_{\eta,\delta}(E)$.
Take a Fourier coefficient of modulus at least $1/2$, of
frequency $\theta_p=a/p$. By (8) and the Fourier coefficient
of $f(j+q)-e(c_{pq})f(j)$ at that frequency,
$$
                    \|q\theta_p-c_{pq}\|\ll_\eta E.
$$
Symmetry gives (3), hence $\theta_p=0$ by §3 for sufficiently
small $E$. All $c_{pq}$ are consequently $O_\eta(E)$ in
circular distance. Apply §2 again in (8). This time **every
even shift** of $h_p$ differs from $h_p$ by mean distance
$O_{\eta,\delta}(E)$ on each parity, reducing the shift modulo
$2p$ first. Using (7) gives
$$
       D^{-1}\sum_{|j|\le 3D}\|D_v D_p z(j)\|
                           \ll_{\eta,\delta} E
                              \quad(0\le v\le8D,\ v\text{ even}).
$$
Finally write $d$ as a bounded sum of signed retained primes
by §2. The intermediate translations are $O_\delta(M)=o(D)$.
A last triangle inequality proves (1).
