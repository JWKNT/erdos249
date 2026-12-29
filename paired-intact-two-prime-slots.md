# Cancellation at a whole slot with two prime factors near the progression threshold

Consider one of the four inputs in the original
[disjoint comparison](paired-disjoint.md#1-the-statistic).
Write $z=gW$, where $g$ is the fixed gcd with the row stride.
For $g\le X^{.014}$ and **every** starting point, the part with
both largest prime factors of $W$ in $[X^{.198}/g,X^{.201}/g]$
has vanishing contribution to the Fourier mean of the entire
proper-divisor sum at every depth $.04m\le j\le .94m$.
The estimate is uniform in a real linear twist of the row.
[Section 3](#3-application-to-a-piece-of-the-smooth-branch)
gives the precise normalization and the records allowed.

The two prime factors may both be below $X^{.2}/g$, where
varying a single prime in its required class need not even give
two choices. Cauchy in the pair leads to an exponential sum
over a modular hyperbola. We prove an inverse estimate by
Fourier expansion and shifted correlations of Kloosterman sums.
Then two smaller prime factors in the cofactor rule out the
resulting concentration. This controls a portion of one slot
and leaves open the intact paired mean.

Throughout, $e(y)=\exp(2\pi i y)$ and $\|y\|$ is distance to
the nearest integer. A lower bound of the form $T^{-o(1)}$
along a sequence means at least $T^{-\epsilon_T}$ for some
$\epsilon_T\to0$. Boundedly many such losses can be combined.

## 1. A short modular hyperbola with a mixed real phase

Let $H\to\infty$ be squarefree except for a factor $2^a$, $a\le3$,
with all prime factors $H^{o(1)}$. Put $Z=H^{.984}$, $(w,H)=1$.
For a fixed smooth compactly supported function $F$ and real
$p_0,q_0,\alpha,\gamma,\zeta$, consider
$$
 S={H\over Z^2}\sum_{p q\equiv w\bmod H}
   F((p-p_0)/Z,(q-q_0)/Z)\, e(\alpha p q+\gamma p+\zeta q).
$$
The sum is over integer pairs. Suppose $|S|\ge H^{-o(1)}$ along a
sequence. Then
$$
     \|k H\alpha\|\le (H/Z^2) H^{o(1)}
                        \quad\text{for some }1\le k\le H^{o(1)}. \tag{1}
$$
If also $H|\alpha|$, $|\gamma+\alpha q_0|$ and $|\zeta+\alpha p_0|$
are at most $H^{-c}$ for a fixed $c>0$, then
$$
     |\alpha|Z^2\le H^{o(1)},\qquad
     Z\big(\|\gamma+\alpha q_0\|+\|\zeta+\alpha p_0\|\big)
                                         \le H^{o(1)}.           \tag{2}
$$
The usual normalized count on such a box is $O(1)$ even without the
large-sum hypothesis.

Choose a reduced Dirichlet approximation $a/k$ to $H\alpha$ with
$k\le Z/\sqrt H$ and
$$
 \beta=\alpha-a/(Hk),\qquad B=1+|\beta|Z^2,\qquad
 kB\ll Z/\sqrt H=H^{.484}.
$$
Put $M=HkB/Z=H^{.016} kB\ll H^{.5}$. On the two-dimensional torus
of residues modulo $Hk$, expand
$$
     H\,{\bf1}_{pq\equiv w\bmod H}e(a p q/(Hk))
               =\sum_{m,n\bmod Hk} C(m,n)e(-(mp+nq)/(Hk)).
$$
Write $H_1$ for the product of the odd primes common to $H,k$
times the full 2-part of $H$, and $H_0=H/H_1$, so $H_1\le8k$.
Let $H_1'$ be the odd part of $H_1$. The CRT expression is
$$
 C(m,n)={e(\theta_* m n)\over k\sqrt{H_0}}\,
            f_*(m,n)K_{H_0}(m,n),
 \quad K_{H_0}(m,n)
 =\prod_{\ell\mid H_0}\ell^{-1/2}\sum_{u\bmod\ell}^{*}
                       e((c_\ell m u+d_\ell n/u)/\ell),        \tag{3}
$$
where the product is over primes, $c_\ell,d_\ell$ are units,
$\theta_*$ is real, and $|f_*|\le1$ is periodic modulo $H_1$
in both arguments. Crucially $f_*$ is supported on
$$
                   mn\equiv a^2w\bmod H_1'.
$$
Thus at fixed $n$ it is supported on at most eight residues
of $m\bmod H_1$.

Indeed at each prime power $\ell^s\parallel k$ put
$b=v_\ell(H)$. With a fixed CRT unit $\xi_\ell$ in the phase
the local coefficient is
$$
 \ell^{-2s-b}\sum_{\substack{u,v\bmod\ell^{s+b}\\ uv\equiv w\bmod\ell^b}}
       e\big(\xi_\ell(a u v+m u+n v)/\ell^{s+b}\big).
$$
For $b=0$ it has magnitude $\ell^{-s}$ by summing over $v$.
If $b>0$, sum over the lifts of $v=w/u\bmod\ell^b$.
This gives $\ell^s$ times a unit phase or zero, forcing
$au+n=0\bmod\ell^s$. At most $\ell^b$ lifts of $u$ remain,
so the local bound is again $\ell^{-s}$. For odd $\ell$ one
has $b=1$. Write $u=u_0+\ell^s t$ for the remaining lifts.
As $s\ge1$, the same $v_0=w/u_0\bmod\ell$ serves throughout,
so summing over $t$ also forces $a v_0+m=0\bmod\ell$.
This proves the claimed support. Since $a$ is a unit on
each such prime power of $k$, the identity
$$
 a u v+m u+n v
     =a(u+\bar a n)(v+\bar a m)-\bar a m n\bmod\ell^{s+b}
$$
gives the bilinear phase times a factor depending only on
$m,n\bmod\ell^b$ by translating both variables. The remaining
primes of $H$ outside $k$ give (3) directly, or a bounded
2-part. The support in (3) supplies the extra saving at
shared odd primes.
The Weil bound gives
$$
       |K_{H_0}(m,n)|\le H^{o(1)}(m,n,H_0)^{1/2}.               \tag{4}
$$
For both this and the rational function sums below use the
[additive rational-function bound, Lemma 4.2](https://msp.org/ant/2014/8-9/ant-v8-n9-p.pdf#page=72).
The functions used have simple poles or are nonconstant linear,
apart from cases explicitly bounded trivially.

Poisson summation now writes $S$ as a sum over integer $m,n$ of
$C(m,n)$ times a linear phase in $m,n$ times
$$
  I(s,t)=\iint F(u,v)e(\beta Z^2 uv-su-tv)\,du\,dv,\quad
  (s,t)=Z\left({m\over Hk}-\gamma-\beta q_0,\
               {n\over Hk}-\zeta-\beta p_0\right).
$$
Truncate to $|s|,|t|\ll B H^{o(1)}$, hence to intervals of lengths
$MH^{o(1)}$ about the corresponding centers in $m,n$.
To justify this truncation, use dyadic summation. On
$|s|+|t|\asymp RB$ with $R$ greater than a fixed constant,
integration by parts in the variable of larger frequency gives
$O_A((RB)^{-A})$. Thus one may first use any fixed small power
$H^\delta$ as enlargement, with negligible tails by choosing $A$
large, and pass to decreasing $\delta$ along a subsequence.
On the retained range $|I|\ll 1/B$ and, for fixed $t$, a linear
phase in $s$ can be factored off leaving total variation
$O(H^{o(1)}/B)$. For $B\le2$ this is immediate. Otherwise Fourier
inversion of $F$ and the transform of a bilinear chirp give, with
$b=\beta Z^2$,
$$
 I(s,t)=|b|^{-1}e(-st/b)
   \iint \widehat F(\xi,\eta)
              e((s\eta+t\xi-\xi\eta)/b)\,d\xi\,d\eta .
$$
One can also integrate first in $u$ and change variables
$\xi=s-bv$ to obtain this formula. The remaining factor has
$s$ derivative $O(1/B^2)$.

On the dual intervals the restriction in (3) gives
$$
  \sum_{mn\equiv a^2w\bmod H_1'}(m,n,H_0)^{1/2}
  \ll H^{o(1)}(M^2/H_1+\sqrt{H_0}).
$$
In fact $d\mid H_0$ contributes at most
$H^{o(1)}\sqrt d(1+M/d)(1+M/(H_1 d))$ since, at fixed
$m$ divisible by $d$, admissible $n$ divisible by $d$ lie
in at most one residue modulo $d H_1'$. This uses
$(d,H_1)=1$ and $(a^2w,H_1')=1$. Sum over the divisors,
absorbing $M$ by $H_1\le8k\le8M$. From (3)–(4) it follows that
$$
 |S|\ll H^{o(1)}
       \left({H^{.032} kB\over\sqrt{H H_1}}
               + {1\over kB}\right).                          \tag{5}
$$
For the normalized count, take $a=0,k=B=1$ directly before
truncation. Only $m=n=0$ of the dual terms with $H_0\mid m,n$
can contribute to leading order. Indeed every proper divisor
$d$ of $H_0$ larger than $H^{.02}$ gives no other multiple
pair on $|m|,|n|\le H^{.017}$, the smaller divisors contribute
$o(1)$, and $C(0,0)=\varphi(H)/H\le1$.
Dominate the unweighted box by a nonnegative smooth bump.

## 2. Saving at the critical Dirichlet scale

We show that the first term of (5) cannot cause a large value.
It suffices to handle
$$
     kB\ge H^{.45},\qquad H_1\le H^{.05},\qquad
                     H^{.466}\le M\ll H^{.5}.
$$
First discard $n$ with $(n,H_0)>H^{.04}$. At fixed $n$
the contribution from $d\mid(m,n,H_0)$ to the sum of (4)
over $m$ satisfying the support condition in (3) costs
$O(H^{o(1)}(M/(H_1\sqrt d)+\sqrt d))$. Thus if
$(n,H_0)=d_0>H^{.04}$ the whole $m$ sum of the gcd weights
costs $H^{o(1)}(M/H_1+\sqrt{d_0})$, and there are
$O(H^{o(1)}(1+M/d_0))$ such $n$. Their total gcd weight is
at most $H^{o(1)}(M^2H^{-.04}/H_1+M+\sqrt{H_0})$.
With the prefactor $1/(kB\sqrt{H_0})$ this saves a power,
since $M/H_1\ge H^{.416}$ and $kB\ge H^{.45}$.

For each other $n$ factor $H_0=h_1 h_2$ with $(n,H_0)\mid h_1$
and $h_1=H^{.326+o(1)}$. This uses the small prime factor condition.
In particular $H^{.624-o(1)}\le h_2\le H^{.674+o(1)}$ and
$(n,h_2)=1$. Uniformly on every subinterval of the retained
$m$ interval, at every real $\theta$ and every bounded
(one in modulus) $H_1$-periodic factor $f$ supported on at
most eight classes modulo $H_1$, one has
$$
 \left|\sum_m f(m)K_{h_1}(m,n)K_{h_2}(m,n)e(\theta m)\right|
              \ll {M\over\sqrt{H_1}}H^{-.04+o(1)}.             \tag{6}
$$
To verify this put $D=H_1h_1$ and group by $m\bmod D$.
The first two factors are $D$-periodic and
$$
 \sum_{m\bmod D}|f(m)K_{h_1}(m,n)|^2\ll D/H_1
$$
by CRT and Parseval modulo $h_1$. Cauchy on the residues, then
opening the squares, bounds the left square in (6) by a
constant times
$$
  {D\over H_1} \sum_{|j|\le M H^{o(1)}/D}
    \left|\sum_{m\in I_j} K_{h_2}(m+Dj,n)
                           \overline{K_{h_2}(m,n)}\right|,
$$
where the intersections $I_j$ have length $\le MH^{o(1)}$.
The diagonal after division by $M^2/H_1$ costs
$H^{o(1)} D/M\le H^{-.09+o(1)}$.
For $j\ne0$ the incomplete correlation is bounded by
$$
        H^{o(1)}(M/h_2+1)\sqrt{h_2}\,(j,h_2)^{1/2}.
$$
Indeed complete by additive characters, costing a logarithm
on a partial period. Locally at $\ell\mid h_2$ summing $m$
first identifies the two unit arguments up to a fixed translation
$z$. The resulting rational sum has phase
$c_\ell Dj u+d_\ell n(1/u-1/(u+z))$ up to a constant.
For $z\ne0$ it has two simple poles, and for $z=0$ it is
nonconstant linear unless $\ell\mid j$. This proves the bound by
the cited Weil estimate and CRT. The mean of $(j,h_2)^{1/2}$
on $1\le j\le R$ costs $H^{o(1)}$ by divisor summation.
Since $\sqrt{h_2}/M\le H^{-.129+o(1)}$, this proves (6).

Partial summation using (6) with $f(m)=f_*(m,n)$ for each $n$
bounds the retained contribution by
$$
 \ll {M^2 H^{-.04+o(1)}\over kB\sqrt{H_0 H_1}}
       \ll H^{.016-.04+o(1)}.
$$
Therefore a presumed large sum requires $kB=H^{o(1)}$ by (5). This proves (1).
If $H|\alpha|\le H^{-c}$ for fixed $c>0$ this forces $a=0,k=1$.
In this case, for a large sum in (5), some dual pair must have
$(m,n,H_0)\ge H^{1-o(1)}$ by the same divisor estimate, since
$M=H^{.016+o(1)}$. At $k=1$ the omitted fixed 2-part has
bounded size, but a proper divisor of $H_0$ near $H$ could
still give a nontrivial rational linear resonance. In particular
when only $H|\alpha|$ is known small, the general form used below is
$$
     |\alpha| Z^2\le H^{o(1)},\quad
     Z(\|d(\gamma+\alpha q_0)\|+\|d(\zeta+\alpha p_0)\|)
                                  \le H^{o(1)}
                    \quad (1\le d\le H^{o(1)}).                \tag{7}
$$
Take $d=H/(m,n,H_0)$. When the two unscaled frequencies are
$O(H^{-c'})$ with fixed $c'>0$, the distances reduce to absolute
values for large $H$, which gives (2) in that case.

## 3. Application to a piece of the smooth branch

Use [Slot Rank §§1–2](paired-intact-slot-rank.md). At scale $X$
write $m=\lfloor\log_2 X\rfloor+1$, $P=m/10$, and
$\Pi=\prod_{p\le P}p$ over primes. Use any legal step prime
$p_*\in[m^3,2m^3]$ and put
$$
 d_0=4p_*\Pi,\quad N=\lfloor X^{.8}\rfloor,\quad
 h=.1/\ln2,\quad \tau=d_0N/X,\quad Q=2^j .
$$
Here $h$ denotes the exponent of $d_0=X^{h+o(1)}$.
For any integer $z_*$, take $N$ consecutive integers $r$
such that $X\le z=z_*+d_0r\le5X$ throughout. Write
$$
 g=(z_*,d_0),\quad H=d_0/g,\quad x=z_*/g,\quad W=z/g=x+Hr .
$$
In particular $(x,H)=1$. Use the full original slot
$$
 \begin{aligned}
 F_P(z)&=\prod_{p\le P,\ p\mid z}(1-1/p),\qquad
 \chi(z)=\mathbf1_{(z,\Pi)=1},\qquad C=gF_P(g),\\
 V(z)&=\sum_{\substack{d\mid z,\ 1<d<z\\(z/d,\Pi)=1}}\varphi(d)
      =CW-\chi(g)-\varphi(z).
 \end{aligned}
$$
Here $C$ is integral, $g/m\ll C\le g$, and
$v_2(C),v_2(\varphi(g))=o(m)$ by Slot Rank §2, since the only
possible extra prime of $g$ above $P$ is $p_*$.
Assume
$$
 g\le X^{.014},\qquad .04m\le j\le .94m .
$$
Thus $H\ge X^{.13}$ for large $X$ and satisfies §1's hypotheses.

Let $\mathcal B$ be the event that the **two largest prime factors**
$p\ge q$ of $W$, counted with multiplicity, both lie in
$$
                 [X^{.198}/g,\ X^{.201}/g].
$$
Either prime may be further restricted to any prescribed subinterval.
Allow the record $\mathcal R$ of
[Interior Pair §1](paired-intact-interior-pair.md#1-statements)
with budget $o(m)$. Explicitly, give $r$ modulo any integer
$D_0\ge1$ and, separately at each prime $\ell\le Y$, the full
$\ell$-adic valuations of $h_\ell$ integer affine forms of $r$,
where $v_\ell(0)=\infty$ and
$$
   \ln(2D_0)+\ln(2Y)+\sum_{\ell\le Y}h_\ell\,{\ln\ell\over\ell}
                                                             =o(m).
$$
The forms may be chosen after the start, before seeing the row.
This includes the record of Slot Rank §1 for $J=o(\sqrt m)$.

**Theorem.** Uniformly over these choices, every subinterval
$I$ of the rows, nonzero integers $|l|=X^{o(1)}$, and
$\theta\in\mathbb R$, we have
$$
 \boxed{\displaystyle
 \sup_{|f|\le1}\left|{1\over N}\sum_{r\in I}
       \mathbf1_{\mathcal B} f(\mathcal R)
               e(lV(gW)/Q+\theta r)\right|=o(1).}
$$
Sections 3–4 prove this for rational $\theta$ of denominator
$X^{o(1)}$. Section 5 allows any real $\theta$.

### Selection and record expansion

Take a fixed $0<\epsilon<10^{-6}$, ultimately tending to zero.
Require two distinct prime factors
$r_1\in[X^{\epsilon^2},X^\epsilon]$ and
$r_2\in[X^{\epsilon^8},X^{\epsilon^4/3}]$ of $W$, the full
prime-power part through $X^\epsilon$ bounded by $X^{.001}$,
and all primes above $X^{\epsilon^8}/2$ occurring at most once.
The excluded proportion among all $N$ rows is at most
$O(1/\ln(1/\epsilon))+o_\epsilon(1)$. Indeed divisibility by
a positive integer $d$ coprime to $H$ has probability
$1/d+O(1/N)$. Thus in
either band the distinct-prime count has mean
$\gg\ln(1/\epsilon)$ for large $X$ and variance at most the
mean plus $o_\epsilon(1)$ by the first two divisibility moments.
The expected log of the small part is at most
$(\epsilon+o(1))\ln X$ by prime-power summation, and repeated
large primes cost $O(X^{-\epsilon^8}+\sqrt X/N)$.

At fixed $\epsilon$ we show a power saving on the selection
without the record multiplier. It suffices to rule out any
sequence with normalized magnitude $\ge X^{-o(1)}$. Indeed a
failure of uniform power saving for the fixed subpower budgets
would give such a sequence by taking the saving exponents
to zero. All the selections, including those in §5, are made
before expanding the bounded test. By
[Interior Pair §9](paired-intact-interior-pair.md#9-the-record-expansion)
with its expansion parameter equal to $m$, any such record test
is a sum of $X^{o(1)}$ bounded multiples of class indicators
of moduli $X^{o(1)}$, up to $o(1)$ in row mean absolute error.
Expanding a single class into additive characters has absolute
coefficient sum one. Thus it suffices to prove the indicated
power saving, then let $\epsilon$ decrease to zero.

### Reduction to the hyperbola estimate

Write $W=a p q$, $p>q>P^+(a)$, so
$$
 V(gW)=D(a) p q +\varphi(ga)(p+q-1)-\chi(g),
 \qquad D(a)=Ca-\varphi(ga).
$$
The tests on $a$ in the selection are independent of $p,q$.
Suppose a large contribution occurs and pick dyadic
ranges $a\asymp A,p\asymp U,q\asymp V_0$ with large contribution,
so $A U V_0\asymp X/g$ and
$$
 A\gg X^{.598}g,\qquad L=A\tau/H\gg X^{.398}g^2.
$$
Group $a$ by unit class modulo $H$ and log intervals of length
$\tau$, giving $O(H/\tau)$ cells of size $O(L)$. Within each
cell $pq\equiv w\bmod H$ for a common unit $w$ and the product
$p q$ belongs to a common log interval of width $O(\tau)$.
Cover the latter strip by disjoint axis-parallel boxes of side
$Z=H^{.984}$. The number of boxes is $O(U V_0\tau/Z^2)$ since
$Z\ll\tau\min(U,V_0)$ by $H\ge X^{.13}$ and $.016(.13)>.002$.
By §1 each contains $O(Z^2/H)$ possible integer pairs,
without primality.

In each cell and box separate the exact product interval and
$q>P^+(a)$ by finite Fourier inversion at logarithmic cost,
leaving bounded separated weights in $a$ and $(p,q)$. Explicitly
the restriction on $a$ for a given $(p,q)$ is an integer
interval, whose Fourier coefficients on a cyclic group of size
$\lceil 10X\rceil$ have common absolute majorant
$O(1/(1+|b|))$ at signed frequency $b$.
For $q>P^+(a)$ instead expand the allowed interval of $q$
at each fixed $a$. The conditions $p>q$, primality and upper
and lower bounds for $p,q$ can stay in the pair weight.
Cauchy in the pair, enlarging the square with a fixed nonnegative
smooth majorant of the box of §1, therefore gives
$$
  \left|\sum_{\text{cell and box}}\right|^2
    \ll X^{o(1)}(Z^2/H)^2
          \sum_{a,a'\ \text{in cell}} |S_{a,a'}| ,
$$
where $S_{a,a'}$ is §1's normalized hyperbola sum at the box
center $p_0,q_0$, with
$$
 \alpha={l(D(a)-D(a'))\over Q}+{\theta(a-a')\over H},
 \qquad \gamma=\zeta={l(\varphi(ga)-\varphi(ga'))\over Q}.
$$
Summing the trivial bound over the cells and boxes gives
$O((H/\tau)(U V_0\tau/Z^2)(Z^2/H)L)=O(N)$.
Hence a large contribution implies at least
$A L X^{-o(1)}$ pairs in common cells with
$|S_{a,a'}|\ge X^{-o(1)}$ for some box, by Cauchy and the
uniform box count. All subpower bounds in §§1–2 may be used
uniformly on these pairs by choosing the worst pair at each scale.

## 4. Inverse constraints at the two marks

We use the following elementary affine inverse estimate.
Suppose $T\ge X^c$, $0<\lambda\le X^{-c}$ for fixed $c>0$
and $\|\omega v+y\|\le\lambda$ at $T X^{-o(1)}$ integers
$|v|\ll T$. Then some $1\le d=X^{o(1)}$ satisfies
$$
    \|d\omega\|\le(\lambda/T)X^{o(1)},\qquad
    \|dy\|\le\lambda X^{o(1)} .
$$
Take for $d$ the smallest positive gap of two solutions,
so $d\le X^{o(1)}$ and $\nu=\|d\omega\|\le2\lambda$. If $\nu>0$, count along
the progressions modulo $d$ by integer levels visited and
the lengths of their preimages. The number of solutions is
$O((d+T\nu)(1+\lambda/\nu))$. All terms except
$d\lambda/\nu$ are negligible, giving the bound for $\nu$.
The bound holds also when $\nu=0$. Any solution now gives
the stated bound on $\|dy\|$.

For the rational twists, apply (1) and multiply by the denominator
of $\theta$.
Pigeonholing the resulting positive subpower multiplier $D_1$
gives
$$
        \left\|D_1 {H(D(a)-D(a'))\over Q}\right\|
                                   \le \delta,\qquad
       \delta=(H/Z^2)X^{o(1)}\le X^{-.125},                   \tag{8}
$$
on $A L X^{-o(1)}$ pairs. In each cell choose $a'$ with the
most partners. Since there are $O(L)$ possible $a'$ in the
cell this gives $A X^{-o(1)}$ selected $a$ for which
$D_1 H D(a)/Q$ lies within $\delta$ of one prescribed
target per cell. For explicitness take the first mark
$r_1$ dyadically at scale $R\le X^\epsilon$ and write
$a=r_1 b$. Group the quotients $b$ of size $A/R$ by their own
cells of the same log width and residue rule. At fixed $r_1$
each such cell maps into at most two product cells, since the
log interval is translated and the output residue is fixed.
Cauchy over these $O(R H/\tau)$ groups and their bounded splits
gives at least $(A/R)(L/R) R X^{-o(1)}$ triples $(b,b',r_1)$ sharing
both cells. There are only $O((A/R)(L/R))$ quotient pairs,
so a subpower fraction have $R X^{-o(1)}$ common marks.
Using $D(r_1 b)=r_1 D(b)+\varphi(gb)$ and the affine inverse
estimate above, then adding the slope and constant
estimates, gives
$$
       \|d H C(b-b')/Q\|\le \delta X^{o(1)}
$$
at some common $1\le d=X^{o(1)}$ on a subpower fraction of
quotient pairs. Write $b-b'=H v$. At most $O(A/R)$ pairs
give each $v$, so apply the same affine inverse lemma on
$|v|\ll L/R$. This yields
$$
       \|d' H^2 C/Q\|\le H R X^{o(1)}/(Z^2 L),
               \qquad 1\le d'=X^{o(1)} .
$$
The distance is nonzero by $v_2(H^2C)=o(m)$ from Slot Rank.
Therefore
$$
 Q\ge Z^2L/(HR)\cdot X^{-o(1)}\ge X^{.52}.
$$
This forces $d'H^2 C/Q=o(1)$, since $H^2 C\le X^{2h+o(1)}$,
and hence the last distance is the number itself. It follows
that
$$
 Q\ge H C Z^2 L X^{-\epsilon-o(1)}
    \gg {X\tau Z^2\over U V_0}X^{-\epsilon-o(1)}
    \ge X^{.825}.                                             \tag{9}
$$
For the final inequality, $\max(U,V_0)/Z\le
X^{.201-h+.016h+o(1)}\le X^{.05905}$ and
$\tau\ge X^{-.055731}$ eventually.

Write $\alpha_0=l(D(a)-D(a'))/Q$. On every original large
hyperbola sum we now have $|\alpha_0|\ll X^{.175+o(1)}/(U V_0)$,
so $H|\alpha_0|$ and $|\alpha_0 q_0+\gamma|$ are bounded by
a fixed negative power of $X$ since $\min(U,V_0)\gg X^{.184}$.
The rational term $\theta(a-a')/H$ may be expanded away by
**linear** phases in $p,q$ whose denominators are subpower,
because $(a-a')/H$ is integral. Indeed the term's exponential
depends only on $p,q$ modulo $\mathrm{den}(\theta)$.
A large term remains after this expansion. Apply (7) with
$\alpha=\alpha_0$ and the shifted linear phases, and multiply
through by $\mathrm{den}(\theta)$ to remove the shifts.
There is no wrap in the resulting small frequencies, so
$$
    |\alpha_0 q_0+\gamma|\le X^{o(1)}/Z.
$$
Consequently
$$
   {|D(a)-D(a')|\over g A}
          \ll {Q X^{o(1)}\over g A Z V_0}+1/V_0
          \ll X^{-.06+o(1)} U/Z+1/V_0
          \ll X^{-.00085}.
$$
Since $a'/a=1+O(\tau)$ and $g/\varphi(g)=X^{o(1)}$,
the values of $R(a)=\varphi(ga)/(a\varphi(g))$ on each
such pair differ by at most $X^{-.0008}$. For each fixed $a'$
put $\gamma_*=\epsilon^4$ and approximate $R(a)$ by the ratio
$\varphi(t)/t$ for the squarefree product $t$ of primes of $a$
through $X^{\gamma_*}$, excluding
primes of $g$, with error $O(m X^{-\gamma_*})$. Writing
this product $b_0 r_2$, each $b_0$ permits at most one second
mark $r_2$ since different marks have separation at least
$X^{-2\gamma_*/3-o(1)}$ in the ratios. Each $b_0r_2\le X^{.001}$
is a unit modulo $H$, so divides $O(L/(b_0r_2))$ members
of this cell. Summing over $b_0$ gives
$O(m L X^{-\epsilon^8})$ possibilities. This contradicts the
$A L X^{-o(1)}$ pairs, proving the claimed cancellation.

The lower bounds for $p,q$ ensure there is room for the
boxes of side $H^{.984}$ in §3. Much smaller factors would
require a stronger estimate on shorter boxes.

## 5. Extension to every real additive twist

We now prove the theorem of §3 for every real $\theta$.
In place of removing $\theta$ by a common denominator, we
remove several prime factors of the cofactor and use the
constant term from the affine inverse estimate of §4.

First observe that the proof of §2 for unrestricted $\alpha$
produces $kB=H^{o(1)}$ and a pair of dual indices $m_1,n_1$ with
$(m_1,n_1,H_0)\ge H^{1-o(1)}$. Indeed, now $H_1=H^{o(1)}$
and $M=H^{.016+o(1)}$, so all divisors in the dual absolute
sum smaller than $H^{1-c}$ save a fixed power for each fixed
$c>0$. Thus for $d=Hk/(m_1,n_1,H_0)$ one has
$$
 k,d=X^{o(1)},\qquad |\beta|\le Z^{-2}X^{o(1)},\qquad
     \beta=\alpha-a_0/(Hk),
$$

$$
     \|d(\gamma+\beta q_0)\|+\|d(\zeta+\beta p_0)\|
                                       \le Z^{-1}X^{o(1)} .
$$
Here $a_0$ denotes the numerator of the Dirichlet approximation
to $H\alpha$. Moreover for $Q>X^{.86}$, the $\gamma$ of §3
satisfies $|\gamma|\ll g A X^{o(1)}/Q\ll X^{-.22}$ since
$A\ll X^{.604}g$, $g\le X^{.014}$. One also has
$|\beta q_0|\ll X^{.201+o(1)} H^{-1.968}\ll X^{-.054}$.
Consequently $|\beta|\ll (Z V_0)^{-1}X^{o(1)}$ in this range,
as there is no wrap in the displayed linear constraint.

### The retained divisors of the cofactor

Put $\mathcal L=\ln m$. In addition to §3 impose the following
conditions on the selected $a$. It has at most $\mathcal L^2$
distinct prime factors and $v_2(a)\le\mathcal L^3$. For each
prime $s\mid a$ require
$$
 \tau_0(s-1)\le\exp(\mathcal L^3),\qquad v_2(s-1)\le\mathcal L^3
$$
where $\tau_0$ counts positive divisors. These conditions cost
$o(1)$ in row probability. Indeed on the event of §3 the
primes of $a$ are at most $X^{.201}$. Their hit probabilities
are bounded by $1/s+1/N$ even if they divide $H$, when a hit
is impossible. Sum these for the first condition. Use
$\sum_{2\le n\le X^{.201}}\tau_0(n-1)/n\ll m^2$ and the
reciprocal sum $O(m2^{-\lfloor \mathcal L^3\rfloor})$ for
$n>1$ congruent to one modulo that power of two.
The rounding costs $O(X^{.201}/N)$. The condition on $v_2(a)$
follows by counting one progression, or by oddness if $2\mid H$.

For every $b\mid a$ define
$$
  y(b)=\varphi(gb)/\varphi(g)
      =b\prod_{s\mid b,\ s\nmid g}(1-1/s)
$$
with the product over primes. Then $v_2(y(b))=o(m)$ and
$\tau_0(y(b))\le\exp(O(\mathcal L^5))$, by factoring each
prime power and its predecessor separately. For a given label
$y$ there are at most $X^{o(1)}$ such integers $b$. Each prime
of $b$ either divides $g$ or has predecessor dividing $y$,
leaving $\exp(O(\mathcal L^5))$ possible primes. There are
at most $\mathcal L^2$ to choose, each with exponent $O(m)$.

### Removing factors

Define
$$
 \mathcal F(a)=lH D(a)/Q+\theta a,\qquad
 \Delta=
 \begin{cases}
      H/Z^2 & Q\le X^{.86},\\
      H/(Z V_0) & Q>X^{.86}.
 \end{cases}
$$
Applying the last bounds to $H\alpha=\mathcal F(a)-\mathcal F(a')$
and pigeonholing $k$, a large contribution now forces
$AX^{-o(1)}$ selected $a$ such that $k\mathcal F(a)$ lies
within $\Delta X^{o(1)}$ of a target depending only on its cell.
This uses the same large-pair argument as §3 and the maximizing
center at the beginning of §4.

At each quotient size $B_0$ the permitted tolerance is now
$\Delta(B_0/A)X^{o(1)}$. Indeed the identity
$$
       \mathcal F(q_1 b)=q_1\mathcal F(b)+lH\varphi(gb)/Q
$$
for a simple prime $q_1$ coprime to $g$ permits exactly the
cell argument of §4. On quotient pairs with a subpower
fraction of common marks in a dyadic interval the affine inverse
lemma improves the slope tolerance by the full size of that
removed prime, up to subpower factors. The intercept retains
the original tolerance, and the subpower multipliers are
pigeonholed throughout. The new targets can be assigned by
choosing a maximizing center per quotient cell. The hypotheses
are just a power length of the mark range and quotient cells,
and tolerance bounded by a fixed negative power, all satisfied here.

While $B_0>X^{.47}$, remove one prime $>X^\epsilon$ in a
dyadic range carrying a subpower fraction of the integers.
Such a prime exists by the small-part bound and never exceeds
$X^{.201}$. The number
of steps is bounded for fixed $\epsilon$. Finally remove $r_1$,
preserving $r_2$. At the new scale $U_1$ one has
$$
       X^{.268}\le U_1\ll X^{.47},\qquad L_1=U_1\tau/H .
$$
The final intercept estimate gives $U_1 L_1 X^{-o(1)}$ pairs
of retained $b,b'\asymp U_1$ in the same cell satisfying
$$
  \|\alpha_1(y(b)-y(b'))\|\le\lambda,\qquad
  \alpha_1={d_1|l| H\varphi(g)\over Q},\qquad
  \lambda=\Delta (U_1/A)X^{\epsilon+o(1)},\qquad d_1=X^{o(1)}
$$
for a common positive integer $d_1$. Always
$\Delta/A\ll X^{-.723}$, since
$H/Z^2=H^{-.968}\le X^{-.12584}$ and $A\gg X^{.598}$.
In particular $\lambda\le U_1 X^{-.722}$.

### Counting the possible labels

Put $J=\log_X Q$. For $.21\le J\le .5$ count the integers
$y(b)\ll U_1$ without the cell condition. For each $b'$
the ratio to $L_1$ is at most a subpower factor times
$$
       L_1^{-1}+X^{.2}/Q+X^{.2}\lambda+X^{.2}\lambda Q/U_1 .
$$
Indeed the reduced denominator $Q_1$ of $\alpha_1$ is
$Q X^{-o(1)}$ by the valuation bounds. Full periods and a last
partial period give at most $O((1+U_1/Q_1)(1+\lambda Q_1))$
integers. The multiplicity bound above suffices, since each
of the four displayed terms saves a power.
For $.5<J\le .648$ use the same count
with $1/\alpha_1=X^{J-h+o(1)}$ in place of $Q$ by counting
integer levels crossed. Again all terms save a power since
$.2-.722+.648-h<-.018$. For $J<.21$ we have
$\lambda Q\ll X^{-.042}$. Thus $y(b)\equiv y(b')$
modulo $2^{\lfloor\kappa m\rfloor}$ for any sufficiently small
fixed $\kappa>0$. We detail how to apply
[Interior Pair §5](paired-intact-interior-pair.md#counting-9-on-the-crossing-branch)
to this congruence.

Write $b=r_2 a_2$ with the reserved simple prime of §3.
Split by its dyadic scale $P_2$ and by $r_0=v_2(r_2-1)$,
$s_0=v_2(y(a_2))$. By Cauchy on the counts in each cell and
residue of $y(b)$ it suffices at polynomial cost in $m$ to use
pairs in the same piece. Put $K'=\lfloor\kappa m\rfloor-r_0-s_0$
and $U_2=U_1/P_2$, so $K'\ge\kappa m/2$ eventually and
$U_2\tau/H\gg X^{.068}/P_2$. Enlarge the pair count to arbitrary
integers $r_2,a_2$ of the specified sizes and valuations, coprime
to $H$, with formal label $(r_2-1)y(a_2)$. As in the cited
argument, use character orthogonality for $b\bmod H$ and
the odd part of the label modulo $2^{K'}$. For coincidence of
log intervals use the nonnegative squared sinc majorant
$$
   O(1)\cdot\tau\int_{-1/(2\tau)}^{1/(2\tau)}
       (1-2\tau|t|)e(t\ln(b/b'))\,dt ,
$$
with a sufficiently large constant. The pair count is at most
$$
 \ll {\tau\over\varphi(H)\varphi(2^{K'})}
     \sum_{\chi\bmod H,\ \psi\bmod 2^{K'}}
       \int_{|t|\le1/\tau}|P_{\chi,\psi}(t)A_{\chi,\psi}(t)|^2\,dt ,
$$
where on the enlarged ranges
$$
 \begin{aligned}
 P_{\chi,\psi}(t)&=\sum_v\chi(v)\psi((v-1)/2^{r_0})e(t\ln v),\\
 A_{\chi,\psi}(t)&=\sum_w\chi(w)\psi(y(w)/2^{s_0})e(t\ln w).
 \end{aligned}
$$
For fixed $\psi$ the mean over $\chi$ of the integral of
$|A_{\chi,\psi}|^2$ is $\ll U_2/\tau+U_2^2 m/H\ll U_2^2m/H$.
Each distinct congruent pair contributes $O(U_2/|w-w'|)$
before harmonic summation. On the $O(2^{-K'/2})$ proportion
of $\psi$ with conductor below $2^{K'/2}$ use the trivial bound
on $P_{\chi,\psi}$. Otherwise let $2^I$ be the conductor and
split $v$ by class modulo $E=2^{I+r_0}\le 2^{\kappa m}$.
Apply [Activation (10)](paired-intact-activation.md#6-a-character-sum-on-a-short-interval)
on each residue to the odd part of $\chi$ with exponent
$\epsilon^8$ there. Indeed $P_2\gg X^{\epsilon^8}$,
$2\pi/\tau<X^{.061}$ and the odd part of $H$ is squarefree
supported through $2m^3$. Choose $\kappa$ small enough for
that estimate and less than half its fixed saving exponent.
The principal integrals cancel upon pairing each admissible
residue with its translate by $E/2$. This preserves the
valuation $r_0$ and the character at the 2-part of $H$, and
changes the primitive character of $(v-1)/2^{r_0}$ by a sign.
Thus $|P_{\chi,\psi}|\ll P_2 X^{-c_\epsilon}$ for some fixed
$c_\epsilon>0$. The pair bound saves a power against
$U_1^2\tau/H=U_1 L_1$, as required.

For $J>.648$ we have $\alpha_1 U_1=o(1)$. Thus
$$
  |R(b)-R(b')|\ll \tau+\lambda/(\alpha_1 U_1).
$$
Up to $X^{o(1)}$ the second term is at most
$X^{\epsilon-.723+J-h}$ when $J\le .86$, yielding a power
saving. For $J>.86$ it is at most
$$
       {Q X^{\epsilon+o(1)}\over Z V_0 A g}
       \ll X^{-.06+\epsilon+o(1)} U/Z\ll X^{-.00085}
$$
by the stronger linear constraint at the start of this section.
Use the $r_2$ argument at the end of §4 at the new scale,
where $L_1\gg X^{.068}$ still suffices. This rules out all
remaining pairs. The real-twist assertion follows.

In fact at each record value $u$ one may use its own function
$$
 B_u(r)=\sum_\nu c_{u,\nu} e(\omega_{u,\nu}r),\qquad
 \sum_\nu |c_{u,\nu}|\le X^{o(1)},\qquad |B_u(r)|\le1
$$
on all the original rows, in place of $f(u)e(\theta r)$.
The record expansion of §3 allows the table this extra argument
$r$ because the absolute error majorant is independent of it.
At every retained evaluation use the corresponding Fourier
expansion after assigning zero to impossible record values.
The total coefficient cost is still $X^{o(1)}$, absorbed by
the selected-row power saving.
