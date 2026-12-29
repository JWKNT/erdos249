# Prime harmonics of the actual sums at every fixed start

The sharp square-root lower bound of
[Prime Resonance](paired-intact-prime-resonance.md) for one
part of the original proper divisors holds at **every**
physical start. If the complete list nearly agrees with its
omission at this start, the same conclusion holds on the
other part, whose Euler formula has no tests for the selected
primes. The odd pairing, frequency one and all original rows
are retained.

## 1. Statement and cofactor estimate

Use Prime Resonance §1 at any original legal gap $G$, step
$h$ and start $t$. In particular
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad
 H=2h=4p_*\Pi,\quad P=m/10,\quad \Pi=\prod_{q\le P}q,\\
 N=\lfloor X^{.8}\rfloor,\quad N\le r<2N,\quad
 L=\lfloor\log_2(X/(m\exp(\sqrt B/4)))\rfloor,\quad
 e(y)=\exp(2\pi\mathrm i y),\\
 Q=\lfloor m\sqrt N\rfloor,\qquad
 \mathcal P=\{p\text{ prime}:Q<p\le(1+\epsilon)Q\}.
 \end{gathered}
$$
Use any sufficiently small fixed $\epsilon>0$.
Split the proper-divisor sum $V=A+C$ as there. The part
$A(n)$ retains $\varphi(d)$ exactly when all prime factors
of $n/d$ are in $\mathcal P$. The complementary sum $C(n)$
has the Euler formula in Prime Resonance (2).
Write
$$
 \begin{aligned}
 D_j(U)&=\sum_{s=1}^j2^{-s}\Delta_h\Delta_G U(t+Hr+s),\\
 f_U&=e(D_L(U)),\qquad w_U=e(D_L(U)-D_\infty(U)),\\
 F_a(\theta)&=\mathbb E_r a(r)e(-\theta r),\qquad
             \|a\|_A=\sum_{z\bmod N}|F_a(z/N)|,\\
 f&=f_V,\qquad w=w_V,\qquad V_0=1-|\mathbb E_r f\bar w|^2.
 \end{aligned}
$$
The rows are uniform. The original reference rotations
do not affect the Fourier magnitudes or $V_0$.

**Theorem.** At every trial, Prime Resonance (1) holds
for $U=A$. It holds also for $U=C$ if $V_0\le c_\epsilon$
with a sufficiently small fixed $c_\epsilon>0$.
Explicitly, with $\bar H$ taken modulo $p$, use
$$
 \begin{aligned}
   \mathcal F&=\{a/p:p\in\mathcal P,\ 1\le a<p,\
                                    \|a\overline H/p\|\le K/m\},\\
   \mathcal B&=\{z/N:z\bmod N,\ \operatorname{dist}(z/N,\mathcal F)
                                                \le K'/N\}
 \end{aligned}
$$
for sufficiently large fixed $K,K'$ depending on $\epsilon$.
On each set there are $\gg_\epsilon N$ frequencies with
$$
 |F_{f_U}(\theta)|\gg_\epsilon N^{-1/2},\qquad
      \max_{W\in\{A,C,V\}} |F_{w_W}(\theta)|\le N^{-3/4}.
$$
In particular $\|f_U\|_A\gg_\epsilon\sqrt N$ whereas
$\|w_W\|_A\le N^{o(1)}$ for all three sums.

Thus for every start either there is a fixed discrepancy
$V_0>c_\epsilon$ on the original unmodified lists or both
complementary sums have these large coefficients. Despite
the small fraction $O(\epsilon)$ of rows on which
$f_C$ differs from $f$, this is consistent with exact
agreement for $f$. The constants can depend on $\epsilon$.

### An interior prime at a prescribed slot

Write $H=X^{\gamma+o(1)}$, $\gamma=.1/\ln 2$ and
$\tau=HN/X=X^{\gamma-.2+o(1)}$.
For testing let $\mathcal P'$ be the pool after deleting
any $m^{O(1)}$ primes, for example the exclusions in §5.
At a fixed start use
$$
  m^{.6}\le s\le .001m,\qquad y=t+s,\qquad
  (y,H)\le e^{\sqrt m},\qquad I_{ps}=p\mathbf1_{p\mid y+Hr}.
$$
At most $O(\sqrt m B)$ slots up to $m$ fail the gcd test.
Indeed $\sum_{s=1}^m\ln(t+s,H)\ll mB$ by summing the
counts $m/q^a+1$ at prime powers $q^a\mid H$ against
$\ln q$. On a hit set $z=(y+Hr)/p$. Then uniformly
$$
   \left|\mathbb E_{p\in\mathcal P',r}
                   I_{ps}w(r)e(-2^{-s}\varphi(z))\right|
                                      \le .76+o(1).           \tag{1}
$$
The same estimate holds with $w$ replaced by 1 or its
conjugate. Sections 2–4 use a second prime and
multiplicative characters on the odd residues modulo
a power of two to prove (1). Sections 5–7 extract the
consequences at the original Fourier frequencies.


## 2. A positive weight on the residual cofactor

Use the probability measure proportional to $I_{ps}$ on $(p,r)$,
whose normalizing factor is $1+O(Q/N)$. On $z$ put the weight
$$
       A_*(z)=\tfrac12\sum_{\substack{X^{.22}<q\le X^{.38}\\
                                    q\mid z,\ q\ \mathrm{prime}}}
             \mathbf1_{q\nmid d}\mathbf1_{P^+(d)>X^{.004}}
                       \mathbf1_{\nu_2(q-1),\,\nu_2(\varphi(d))\le s/10},
                     \qquad d=z/q .
$$
This lies in $[0,1]$, since three such primes do not fit.
We claim
$$
                     \mathbb E_{p,r} I_{ps} A_*(z)>.24.         \tag{2}
$$
Indeed the expected count without restrictions other than the
prime interval and divisibility is $\ln(.38/.22)+o(1)$
by counting on each hit progression and Mertens. The progression
length in $z$ at fixed $p$ is $\asymp N/Q=X^{.4+o(1)}$ with
stride $H$, so the total rounding error is negligible.

After imposing $q\mid z$, at fixed $p,q$ the integers
$d=z/q$ run through a progression of stride $H$ of length
$\gg X^{.02-o(1)}$. The proportion with $q\mid d$ is $o(1)$.
The expected log of the part of $d$ supported on primes
through $X^{.004}$ is at most
$$
     \ln(y,H) + \sum_{\ell\le X^{.004},\ \ell\ \mathrm{prime}}
                        \frac{\ln\ell}{\ell-1}
            +O(X^{.004-.02+o(1)}\ln X)
                     \le(.004+o(1))\ln X.
$$
Here $(d,H)=(y,H)$ and for primes $\ell\mid H$,
$a$ powers beyond the fixed ones have probability at most
$\ell^{-a}+O(X^{-.02+o(1)})$ by progression counting. As $d\ge X^{.22-o(1)}$,
the smooth exclusion costs at most $.02$ relatively.

For the valuation exclusions it suffices to discard
$\nu_2(\varphi(z))>s/10$. The measure
of each $z$ is at most $e^{O(\sqrt m)}X^{-.6}$. Indeed
$z\asymp X/Q$ and each $p$ occurs on an interval of length
$O(HN/z)$ in one residue modulo $H/(y,H)$, giving mass
$O((1+(y,H)N/z)m/N)$.
We have
$$
 \sum_{n\le 5X}\frac{2^{\nu_2(\varphi(n))/2}}n
                             \le e^{O(\sqrt m B)} .
$$
Use the Euler product as in Prime Resonance §3, splitting the
odd prime harmonic sum according as $2^{\nu_2(\ell-1)}\le m$
or not. The first part costs $O(\sqrt m B)$ in the logarithm.
For $2^j>m$, all integers $a>1$ in $1\bmod 2^j$ contribute
$O(m/2^j)$ before the weight $2^{j/2}$. The factor at 2
is bounded. Since $s\ge m^{.6}$ this shows the valuation
discard has mass $o(1)$. This proves (2) since
$.49\ln(.38/.22)>.24$.

## 3. The remaining cancellation

We show
$$
          \mathbb E_{p,r} I_{ps} A_*(z)\,
                            w(r)e(-2^{-s}\varphi(z))=o(1).     \tag{3}
$$
This implies (1) by (2). First replace $w$ by its function
of the prime hits in the first $\lceil 6B\rceil$ omitted
slots, through primes $m^6$. Under $I_{ps}$ the expected
error is $o(1)$ uniformly in $p$. Indeed later slots cost
$O(X2^{-L-6B})=o(1)$ by geometric decay. Freeze the real
affine coefficients as in [Wiener §2](paired-intact-wiener.md)
at cost $O(X2^{-L}\tau)=o(1)$. At remaining primes the
expected cost is at most
$$
 O\left(X2^{-L}\left(
   m^{-6}+\frac{pB}{N}+\frac1p+\frac1{p_*}\right)\right)=o(1)
$$
by counting on the $p$-hit progression. Primes dividing $H$
are treated as fixed.

For each variable prime through $m^6$ the report depends
only on whether a specified set of $O(B)$ row residues
is hit and if so which one. Let $Z$ count the primes hitting.
Expand by mixed differences at the all-miss state, stopping
the expansion below degree $K=\lceil B^2\rceil$. On $Z<K$
this is exact. On $Z\ge K$ the total error is at most
$(1+3^K)\binom ZK$ by expanding all subsets of $K$ hits.
The expectation of $\binom ZK$ under $I_{ps}$ is bounded by
$$
             O((C B)^K/K!) + e^{O(B^3)} Q/N
$$
by CRT, as $\sum_{P<\ell\le m^6,\ \ell\ \mathrm{prime}}1/\ell=O(1)$.
Hence it suffices to handle $e^{O(B^3)}$ terms of total
absolute coefficient cost $e^{O(B^3)}$, each restricting
$r$ to one residue $r_0$ modulo some $D\le e^{O(B^3)}$,
with $D$ coprime to $H$.

For one such term the relation $pqd=y+Hr$ gives
$$
    pqd\equiv y+H r_0\bmod HD,\qquad
             y+HN\le pqd<y+2HN .
$$
Put $d_0=(y+Hr_0,HD)\le e^{O(\sqrt m)}$,
$M=HD/d_0$. The congruence is equivalent to $d_0\mid d$
and a unit class for $pq(d/d_0)$ modulo $M$, since $p,q$
are both larger than $HD$ eventually. Use orthogonality of
multiplicative characters $\chi\bmod M$ on this last condition.
Drop $q\nmid d$ in the factorized expression with phase
$e(-(q-1)\varphi(d)/2^s)$. In doing so we add spurious
terms of total mass $O(X^{-.02+o(1)})$ before expansion costs,
by the same progression bound of §2 for $q\mid d$. The
remaining conditions on $q,d$ are separate.

Smooth the interval of products by a differentiable cutoff
in $\ln(pqd)$, with transition widths $\tau e^{-.001 s}$
at each end. The discarded rows cost $O(e^{-.001s}+Q/N)$
before expansion costs, by counting $p$ hits near the ends.
One may take a fixed smooth function in each transition.
The Fourier representation has integration weight bounded
by $O(\tau)$, and outside $|v|\le T=X^{.0575}$ has
arbitrarily small power tails by integration by parts.
Indeed $\tau T e^{-.001s}\gg X^{.001}$ and the integrand
in each character sum picks up $(pqd)^{iv}$.

## 4. Two orthogonality estimates

Fix dyadic ranges $p\asymp Q$, $q\asymp U$, $d\asymp R$,
$QUR\asymp X$, and fix
$$
      a=\nu_2(q-1),\quad b=\nu_2(\varphi(d)),\qquad
      M_2=2^{s-a-b},\qquad 0\le a,b\le s/10 .
$$
All cutoffs stay in the summation weights. For odd $u,v'$
expand
$$
 e(-uv'/M_2)=\sum_{\psi\bmod M_2} \lambda_\psi \psi(u)\psi(v'),
                   \qquad |\lambda_\psi|\ll M_2^{-1/2},
$$
by multiplicative characters. Indeed the squared magnitude
of the unnormalized Gauss sum is bounded by $M_2$ by inserting
the ratio of two units and evaluating the additive sum over
odd residues, which vanishes except at ratios
$1,1+M_2/2\bmod M_2$.

Write the three sums with the range and valuation
restrictions and any further coefficients of magnitude
at most one as
$$
 \begin{aligned}
 L_\chi(v)&=\sum_p \alpha_p\chi(p)p^{iv},\\
 K_{\chi,\psi}(v)&=\sum_q\beta_q\chi(q)\psi((q-1)/2^a)q^{iv},\\
 J_{\chi,\psi}(v)&=\sum_{\substack{d_0\mid d\\ P^+(d)>X^{.004}}}
     \delta_d\chi(d/d_0)\psi(\varphi(d)/2^b)d^{iv}.
 \end{aligned}
$$
Use $L$ with the pool of primes and weight $p/(2Q)$.
Uniformly,
$$
 \begin{aligned}
  \int_{-T}^T\sum_\chi |L_\chi(v)|^2\,dv&\ll m Q^2,\\
  \int_{-T}^T\sum_{\chi,\psi}|K_{\chi,\psi}(v)|^2\,dv&\ll m U^2 .
 \end{aligned}                                                 \tag{4}
$$
To see the second, orthogonality restricts the pair
$q,q'$ to $q-q'$ divisible by
$[M,2^a M_2]\ge M M_2 /8$, since $\nu_2(M)\le3$.
The diagonal costs $O(M M_2 TU)$, and the integral on
the other pairs is $O(U/|q-q'|)$ before multiplication
by $\varphi(M)\varphi(M_2)$. Thus the off-diagonal
costs $O(mU^2)$. Here
$$
      M M_2 T\le X^{\gamma+.001+.0575+o(1)}< X^{.205}\ll U .
$$
The first bound uses just modulus $M$ by the same proof.

Pointwise in $\chi,v$ we also have
$$
               \sum_\psi |J_{\chi,\psi}(v)|^2\ll m^2 R^2.   \tag{5}
$$
Indeed for any odd residue $c\bmod M_2$ there are
$O(m^2R/M_2)$ possible $d$ with $\varphi(d)/2^b\equiv c$.
To see this discard those with a squared prime factor
$\ell^2$ for some prime $\ell>X^{.004}$, at cost
$O(R X^{-.004})$. In every remaining $d$ select such
a prime divisor $\ell>X^{.004}$ and put $d=\ell d'$.
For fixed $d'$ the congruence fixes one class for
$\ell\bmod M_2$ since
$\nu_2(\ell-1)=b-\nu_2(\varphi(d'))$ is fixed.
There are $O(R/(d'M_2)+1)$ choices, summable over
$d'\ll R/X^{.004}$ at the indicated cost. Now apply
orthogonality in $\psi$.

By Cauchy, (4) and (5),
$$
 \int_{-T}^T\sum_\chi\sum_\psi
       |L_\chi(v) K_{\chi,\psi}(v) J_{\chi,\psi}(v)|
                    \,dv\ll m^2 Q U R .
$$
Indeed pair $K$ with $LJ$ and use (5) in the latter square.
After restoring the coefficients, the original normalized
contribution from this box to (3) is at most
$$
 \ll \frac{Q}{|\mathcal P'| N}
       \frac{\tau}{\varphi(M)} M_2^{-1/2} m^2 Q U R
                \ll_\epsilon e^{O(\sqrt m)} M_2^{-1/2},
$$
since $\tau X/N=H$, $H/\varphi(M)\ll m d_0$,
and $Q/|\mathcal P'|\ll_\epsilon m$. This is negligible
even allowing $e^{O(B^3)}$ expansion costs and polynomially
many dyadic and valuation choices, since $M_2\ge2^{.8s}$.
All smooth cutoff errors are also negligible. This proves
(3) and hence (1).


## 5. Fixed-start hit counts at the square-root scale

For the rest of this proof take $\mathcal P'$ to exclude primes
dividing $N$ or any nonzero difference of physical labels
in the four columns through $L$ slots. All labels are distinct
by [Disjoint §2](paired-disjoint.md). The size of each
integer tested implies that this costs $O(m^2)$ primes.
Write $M_0=|\mathcal P'|\asymp_\epsilon Q/m$. Keep
$I_{ps}=p\mathbf1_{p\mid t+Hr+s}$ also outside the
restrictions on $s$ in (1).
Then at each fixed $t,p,s$ with $p\in\mathcal P'$
and $1\le s\le L$,
$$
   \mathbb E_r I_{ps}\sum_{\substack{q\in\mathcal P\\q\ne p}}
        \sum_{a,\sigma}\mathbf1_{q\mid t+Hr+a+\sigma}
                         \ll\epsilon+o(1),                    \tag{6}
$$
where $\mathcal P$ is the entire pool, $1\le a\le L$,
$\sigma=0,h,G,G+h$. The implied constant is absolute.

First handle $a+\sigma=s$. On $I_{ps}$ the cofactor
$z=(t+Hr+s)/p$ is in an interval of length $HN/p$
in one residue class modulo $H$. Write $z=d q$ with
$d\asymp X/Q^2$, $(d,H)=g=(t+s,H)$. For each $d$,
$q$ lies in one unit class modulo $H/g$ on an interval
of length $HN/(pd)\asymp X^{.344\ldots+o(1)}$.
Brun–Titchmarsh bounds its count by
$O(HN/(pd m\varphi(H/g)))$. Summing over $d$ divisible
by $g$ and multiplying by $p/N$ gives
$O(H/(gm\varphi(H/g)))=o(1)$. Also the repeated hit
$p^2\mid t+Hr+s$ has weighted probability
$O(1/p+p/N)=o(1)$.

For a different address write $r=r_0+p b$ on the hit,
where $r_0$ is the first row, $0\le b\le N/p$.
Write $C_*=t+Hr_0+a+\sigma$, so $p\nmid C_*$. Put
$D=Hp/(C_*,Hp)$ and $B'=C_*/(C_*,Hp)$. A hit at $q\ne p$
means $b\equiv-B'\overline D\bmod q$, hence
$$
     b/q\equiv B'\bar q/D-C_*/(Hpq)\pmod1,\qquad
                          b/q\ll 1/m^2.
$$
For large scales there is at most one such $b$.
Partition the prime interval into $\ll X^{.057}$
intervals on which $C_*/(Hpq)$ varies by at most $m^{-2}$.
This is possible by monotonicity and
$C_*/(Hpq)\ll X^{.2-\gamma+o(1)}$.
On each interval $B'\bar q/D$ belongs to a fixed arc
of length $O(m^{-2})$.

For $d\le X^{.02}$ prime to $D$ count all integers $q$
in each interval divisible by $d$, prime to $D$,
and meeting this arc condition. Their count is at most
$$
       \frac{|I|}{d}\,\frac{\#\{a\in(\mathbb Z/D)^\times:
                        a/D\text{ in the arc}\}}D+
                      O(D^{1/2+o(1)})
$$
with equality up to the stated error, where $I$ is the
interval. Indeed write $q=d x$ and complete both the
$x$ interval and the inverse arc in additive characters
modulo $D$. This interval has length at most $D$ since
$D\ge p$. The zero frequency in $x$ gives the main term.
Every other term has complete sum at most
$D^{1/2+o(1)}(k,D)^{1/2}$ where $k$ is the $x$
frequency, by factoring at primes and the Kloosterman
bound of [Two Prime Slots (4)](paired-intact-two-prime-slots.md).
The odd part of $D$ is squarefree and $v_2(D)\le3$.
The absolute sum of normalized interval coefficients is
$O(\ln D)$, and even with the displayed gcd weight
the nonzero $x$ frequencies cost $D^{o(1)}$, by summing
$1/|k|$ separately over multiples of each divisor of $D$.

Sum these formulas over the intervals and use the
one-variable Selberg weights of Prime Resonance §5 with $D$
here replacing the excluded modulus and level $X^{.01}$.
The number of units in each arc is
$O(\varphi(D)/m^2)$ by inclusion and exclusion.
The main term is therefore
$O(\epsilon Q/m^3)$ by the same lower bound on the
sieve sum as there. The total error is
$$
       \le X^{.057+.04+(.4+\gamma)/2+o(1)}\le X^{.37}.
$$
After summing over $O(m)$ addresses and multiplying
by $p/N$ this proves (6).

Now write $b=f_A,\ g=f_C=f\bar b$. At every fixed start,
$p\in\mathcal P'$ and $1\le s\le L$, we have
$$
 \mathbb E_r I_{ps}|b-B_{ps}|\ll\epsilon+o(1),\qquad
 B_{ps}=e(2^{-s}\varphi((t+Hr+s)/p))
$$
with $B_{ps}$ used only on hits. Indeed a hit by $p$ on
another label is impossible by the exclusions. Discarding
a second factor $p$ or a second prime of the pool costs
$O(\epsilon)+o(1)$ by (6) and the repeated-hit bound.
On the remaining rows $b=B_{ps}$ by Prime Resonance (2)
and the positive sign at $t+Hr+s$.

Also for any nonnegative weights on
the first $.001m$ slots summing to one and each
$O(1/m)$ we have
$$
         \mathbb E_r\left|\sum_s \lambda_s
                   \mathbb E_{p\in\mathcal P'} I_{ps}\right|^2
                                        \ll_\epsilon 1.        \tag{7}
$$
Indeed conditioning on any one hit leaves a bounded
expected number of further hits by (6), and
$\max_{s,p} p\lambda_s/M_0=O_\epsilon(1)$.


## 6. Triple neighbors of the selected primitive fractions

Keep $Q=\lfloor m\sqrt N\rfloor$. Put
$$
 \mathcal F_K=\{a/p:p\in\mathcal P',\quad 1\le a<p,
                                 \quad \|a\bar H/p\|\le K/m\}.
$$
The size is $\ll KN$. For $1\le K\le 2m$ we claim
$$
   \#\{\theta,\theta',\theta''\in\mathcal F_K:
              \|\theta-\theta'\|,\|\theta-\theta''\|\le1/N\}
                                            \ll K^3 N .       \tag{8}
$$
Repeated entries satisfy this by the pair bound of
Prime Resonance §5. Its count of unit classes modulo $H$
and the main term in Prime Resonance (11) each carry just
one factor $K$ throughout this range. The errors are uniform. For three distinct
entries write them $a/p,b/q,c/r$, now with $r$ a prime.
They have distinct denominators. Use ordinary distances
as in Prime Resonance §5, and put
$$
      j=aq-bp,\qquad k=ar-cp,\qquad
                0<|j|,|k|\ll m^2 .
$$
There is at most one triple for fixed $p,q,r,j,k$.
By the same CRT argument as Prime Resonance (10),
$$
 \begin{aligned}
     &\|j\overline{Hq}/p\|\le K/m,\\
     &\|j\overline{pq}/H\|\le 3K/m,\qquad
                \|k\overline{pr}/H\|\le3K/m.
 \end{aligned}                                                 \tag{9}
$$

Write $g=(j,k)$, $a_1=j/g$, $a_2=k/g$,
$R=\max(|a_1|,|a_2|)$. We have
$$
             a_1 r-a_2 q=\lambda p,\qquad
                     0<|\lambda|\ll R .
$$
Indeed $p\mid jr-kq$ and equality to zero is impossible
since $q,r$ are distinct primes larger than $j,k$ in modulus.
For fixed $p,j,k,\lambda$ parametrize all solutions by
$$
          q=q_0+a_1 n,\qquad r=r_0+a_2 n
$$
on an interval of length $O(Q/R)$.

### Joint distribution of inverses

Put $H_1=\prod_{\ell\mid H,\ \ell\nmid 2jk\lambda}\ell$
over primes, $H_0=H/H_1$. Then $(H_0,H_1)=1$ and
$H_1=X^{\gamma+o(1)}$. We claim that the last two
conditions of (9), including coprimality of $qr$ to $H$,
allow at most
$$
    \ll H (K/m)^2
                     \left(\frac{\varphi(H_1)}{H_1}\right)^2   \tag{10}
$$
classes of $n$ modulo $H$. Fix a class modulo $H_0$.
By additive CRT the two restrictions now put
$A\bar q/H_1$ and $B'\bar r/H_1$ in two intervals of
length $O(K/m)$, with $A,B'$ units modulo $H_1$.
The number of classes for which both $q,r$ are units is
$H_1\prod_{\ell\mid H_1}(1-2/\ell)$ by the two different
roots at each prime.

For frequencies $u,v$ modulo $H_1$, the complete sum of
$e((uA\bar q+vB'\bar r)/H_1)$ over these classes is
$$
           \ll H_1^{1/2+o(1)}(u,v,H_1)^{1/2}.
$$
Indeed at a prime $\ell\mid H_1$ the substitution
$x=q/r$ parametrizes all nonzero residues except the
ratio of the slopes. Since $a_1 r-a_2 q=\lambda p$
is a unit, the two reciprocals are constant plus
nonzero multiples of $x^{-1}$ and $x$ respectively.
Thus the ordinary Kloosterman bound applies, with
the doubly trivial frequency bounded by $\ell$.
Expansion of the two intervals now gives (10).
The zero frequencies give the claimed bound since
$1-2/\ell\le(1-1/\ell)^2$. The remaining terms cost
$H_1^{1/2+o(1)}$ in total for each fixed class modulo
$H_0$ by the same gcd-weighted harmonic sum as §5,
using either nonzero frequency for the gcd weight.

### Two linear forms in primes

For each allowed class of $n\bmod H$ impose the first
condition of (9) and require $q,r$ both prime. We claim
that the count is
$$
   \ll \frac{K Q}{m^3 R H}
            \left(\frac{H}{\varphi(H)}\right)^2
                              + X^{.23}.                      \tag{11}
$$
Let $D=\lfloor X^{.005}\rfloor$,
$J_0=\operatorname{rad}(2Hp j k\lambda)$.
For squarefree $d\le D^2$ coprime to $J_0$ the
constraint $d\mid qr$ restricts $n$ to
$2^{\omega(d)}$ classes modulo $d$.
Its count with (9) in the fixed $H$ class equals
$$
       X_0\frac{2^{\omega(d)}}d+
               O(2^{\omega(d)}\sqrt p\ln^2 p),\qquad
       X_0\ll K Q/(mRH),
$$
with $X_0$ independent of $d$. This is the progression
completion in Prime Resonance (11) applied on each class
modulo $Hd$. The affine slope $a_1Hd$ is prime to $p$.

Here are details of the Selberg upper bound. On the
squarefree integers coprime to $J_0$ put
$$
 g_0(d)=2^{\omega(d)}/d,\qquad
 h_0(d)=\prod_{\ell\mid d}\frac{2}{\ell-2},\qquad
 G_D=\sum_{d\le D}h_0(d).
$$
Use weights
$$
 \lambda_d=\frac1{g_0(d) G_D}
          \sum_{l\le D,\ d\mid l}\mu(l/d)\mu(l) h_0(l).
$$
They satisfy $\lambda_1=1$, $|\lambda_d|\le d$ and
$\sum_{d,e}\lambda_d\lambda_e g_0([d,e])=1/G_D$
by $1/g_0(a)=\sum_{l\mid a}1/h_0(l)$ and Möbius
inversion. Also
$$
        G_D\ge\left(\frac{\varphi(J_0)}{J_0}
                  \sum_{n\le\sqrt D}1/n\right)^2.
$$
Indeed group harmonic pairs $n,n'\le\sqrt D$ by the
radical of the part of $nn'$ coprime to $J_0$.
The local cost at each prime of that radical is
$(1-1/\ell)^{-2}-1\le2/(\ell-2)$. Arbitrary factors
of $J_0$ cost $(J_0/\varphi(J_0))^2$.

All primes of $J_0$ outside $H$ exceed $m/10$ and
have bounded total reciprocal sum. Thus the square
$\left(\sum_{d\mid qr}\lambda_d\right)^2$ gives (11),
with error at most $X^{o(1)}D^4\sqrt p\le X^{.23}$.

### Summation

Multiply (10) by (11). With
$C_0(v)=(|v|/\varphi(|v|))^2$, at fixed $p,j,k,\lambda$
the resulting count is at most
$$
           \ll \frac{K^3 Q}{m^5 R} C_0(j) C_0(k) C_0(\lambda)
                    + X^{.38},
$$
since $H_0$ is supported on the primes of $2jk\lambda$.
For $x\ge1$, $\sum_{1\le v\le x} C_0(v)\ll x$. Expand
$C_0(v)=\prod_{\ell\mid v}(1+O(1/\ell))$ by divisors
and use $\prod_\ell(1+O(1/\ell^2))=O(1)$ for the
upper bound. Summing over $0<|\lambda|\ll R$ absorbs
the $R$ denominator. The choices of $j,k$ cost $O(m^4)$
after averaging $C_0$, and there are $O(Q/m)$ choices of
$p$. All errors are power smaller since $.38+.4<.8$.
The result is $O(K^3 Q^2/m^2)=O(K^3 N)$, proving (8).


## 7. Extraction at a fixed start

Take weights $\lambda_s$ from the fourfold convolution
of the uniform probability measure on
$1\le s\le\lfloor .0002m\rfloor$. Put
$$
  R=\sum_s\lambda_s\mathbb E_{p\in\mathcal P'}I_{ps},
              \qquad T=1-R .
$$
These weights are $O(1/m)$, so the slots failing the
conditions of (1) have total weight $o(1)$. At each such
slot $\mathbb E_r I_{ps}=1+o(1)$. By (1) with weight 1
and the estimate on $b-B_{ps}$ from §5,
$$
 |\mathbb E_r R b|\le .76+O(\epsilon)+o(1),\qquad
 |\mathbb E_r b|\ge 1-O(\epsilon)
$$
using Prime Resonance §1 for the second assertion.

Put $\rho=\exp(-1/(8\ln2))>.834$. For a unit $\zeta$
with $\mathbb E_r|f-\zeta w|^2\le2V_0$, use
$g=f\bar b$ and (7) to replace $f$ by $\zeta w$ in
$\mathbb E_r Rg$ at cost $O_\epsilon(\sqrt{V_0})$.
Apply §5 to replace $\bar b$ by $\overline{B_{ps}}$ on
each hit. Now (1) with weight $w$ gives
$$
 |\mathbb E_r Rg|\le .76+O(\epsilon)+O_\epsilon(\sqrt{V_0})+o(1).
$$
By $\mathbb E_r |g-f|\ll\epsilon$ and Prime Resonance (3),
$$
 |\mathbb E_r g|\ge\rho-O(\epsilon)-O(\sqrt{V_0})-o(1).
$$
Consequently for sufficiently small fixed $\epsilon$ and
then sufficiently small $c_\epsilon>0$ we have
$$
 |\mathbb E_r T b|>.20,\qquad
 |\mathbb E_r T g|>.05\quad\text{if } V_0\le c_\epsilon .     \tag{12}
$$

The expansion of $T$ has no constant and uses only
primitive fractions $\theta=a/p$, with individual
coefficients bounded in modulus by
$$
          \ll_\epsilon N^{-1/2}
                      (1+m\|a\bar H/p\|)^{-4}.                \tag{13}
$$
This follows from the fourth power of the geometric sum.
Partition the circle into $N$ intervals $[i/N,(i+1)/N)$.
None of these primitive fractions is a partition endpoint,
since $p\nmid N$ by the exclusions in §5.
For any coefficients $b_\theta$ on any of these fractions,
$$
 \mathbb E_r\left|\sum_\theta b_\theta e(\theta r)\right|^2
          \ll \sum_I\left(\sum_{\theta\in I}|b_\theta|\right)^2.
$$
Indeed by duality it suffices to sum the squared maxima
of the transform on each interval, and the Sobolev proof
of Prime Resonance §6 applies on those intervals.

By (8), if $n_I$ counts the fractions in $\mathcal F_W$
in the interval $I$, then $\sum_I n_I^3\ll W^3 N$.
Thus on any dyadic band $\mathcal F_W\setminus
\mathcal F_{W/2}$ the squared row norm of the corresponding
part of $T$ is $O_\epsilon(W^{-5})$ by (13).
Summing dyadically in row norm allows us to retain just
$\mathcal F_K$ for a sufficiently large fixed $K$.
For these retained terms, discard the intervals with
$n_I>D_1$ (now using $W=K$). The squared row norm of
the discarded terms is at most
$O_\epsilon(N^{-1}\sum_{n_I>D_1} n_I^2)\ll_\epsilon K^3/D_1$,
again by (8). Make $D_1$ sufficiently large.

The retained frequencies form a symmetric subset
$\mathcal F'\subset\mathcal F$, with at most $2D_1$
in any interval of length $1/N$. The remaining test has
bounded mean square, individual coefficients
$O_\epsilon(N^{-1/2})$, and still has correlation $\gg1$
with each $f_U$ covered by (12). Thus
$\sum_{\theta\in\mathcal F'}|F_{f_U}(\theta)|\gg_\epsilon\sqrt N$.

This is exactly the input to Prime Resonance §7. Its
row taper and bounded multiplicity argument gives
$\sum_{\theta\in\mathcal B}|F_{f_U}(\theta)|\gg_\epsilon\sqrt N$.
All three omission sums on $\mathcal F'$ and $\mathcal B$
are $N^{o(1)}$ at most, by the grid norm bound of Prime
Resonance §2 and the geometric kernel on $\mathcal F'$.
Discarding the $O(N^{3/4+o(1)})$ entries with a large
omission costs $o(\sqrt N)$ in each lower bound by
Cauchy and the large sieve as there. Since both sets
have $O(N)$ entries and the sum of squares is bounded,
this proves the two counts of §1.
