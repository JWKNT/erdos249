# Restoring a whole address on the original row interval

Keep the [odd-paired lists](paired-disjoint.md#1-the-statistic) up to
a small proper-divisor cutoff. At a good start we can restore every
missing summand at **any one prescribed remote input**, with the
original signs and weights, and bound the modulus of the resulting
first harmonic by $.002899$.
The estimate uses all the original rows. We also allow simultaneous
restorations at both ends of the lists.

The main step is a signed estimate with a prime variable. After a
large prime is extracted at the prescribed input, the contribution
of its upper divisors is piecewise affine in that prime. We allow an
arbitrary real slope on each piece, even one chosen from the records
of small primes. A Fourier estimate on progressions, followed by a
bilinear argument, retains the primality requirement.

## 1. The one-address estimate

Use $m=\lfloor\log_2 X\rfloor+1$, $P=m/10$, $\Pi=\prod_{p\le P}p$,
$h=3H=2p_*\Pi$ and $t=3n_{\rm physical}-3+j$ from the original
trial. Write
$$
 \begin{gathered}
   d_0=2h=X^{\gamma+o(1)},\qquad
   \gamma=.1/\ln 2<.145,\qquad N=\lfloor X^{.8}\rfloor,\\
   J=\lfloor c\sqrt m\rfloor,\qquad D=2^J,\qquad
   e(x)=\exp(2\pi i x).
 \end{gathered}
$$
Use $r$ uniform on $[N,2N)\cap\mathbb Z$. The remote addresses and
the finite remote turn are
$$
 \begin{aligned}
   z_{uvn}&=t+d_0r+uh+vG+n,\qquad u,v\in\{0,1\},\\
   A&=D_L^t(2r)=\sum_{u,v}\sum_{n=1}^L
                       (-1)^{u+v}2^{-n}V(z_{uvn}),\\
   V(y)&=\sum_{\substack{d\mid y,\ 1<d<y\\(y/d,\Pi)=1}}\varphi(d),
               \qquad B=A_{\le D}.
 \end{aligned}
$$
Subscripts on a turn or on $V$ restrict just the proper divisor $d$.
Either reference $D_m^t(i)$ contributes a fixed rotation.

Call $t$ good if at most $.01J$ of $(4\Pi,t+n)$ for $1\le n\le 2J$
exceed $2^{.005J}$. In every interval of $C_\xi\sqrt m$ or more
consecutive starts, all but a fraction $\xi$ are good, for any fixed
$\xi>0$ and $C_\xi$ sufficiently large depending also on $c$. This
follows by counting multiples of prime powers in $4\Pi$ on the
interval enlarged by $2J$, as in
[the fixed-start argument](paired-intact-information.md#5-fixing-the-start-and-using-the-actual-progression-of-rows).
The same starts work for all legal steps and gaps.

Use the record $\mathcal R$ of valuations at primes through $D^{.95}$
in all four columns at the first $20J$ slots and at the first $20J$
slots after $L$. Any $O(J)$ further prescribed remote addresses
through slot $m+20J$ may be included through the same prime bound.
Repeated records of one input are merged. We use caps
$1+\lfloor\log_p D^4\rfloor$ at $p$. The enlarged records of §8 are
also permitted. All constants implicit in the numbers of labels are
fixed before choosing $c$.

**Theorem.** Fix $0<\delta<.01$, take $c>0$ sufficiently small and
use any good start. Choose any of the $4L$ remote addresses, writing
$$
  z=z_*+d_0 r,\qquad g_0=(z_*,d_0),\qquad
  \ell=P^+(z),\qquad b=z/\ell,\qquad
  \mathcal L=\{\ell>X^{.2+\delta}/g_0\}.
$$
Here $P^+$ denotes the largest prime factor, with $P^+(1)=1$.
Uniformly for $1\le|k|\le 2^{.01J}$ integral, any real $\lambda$,
any real cutoff $1\le U\le4X$, and any $|a_b(\mathcal R)|\le1$,
$$
 \left|\mathbb E_r\mathbf1_{\mathcal L} a_b(\mathcal R)
              e\big(kB+\lambda V_{>U}(z)\big)\right|
                         \le \exp(-\Omega(J)).                 \tag{1}
$$
In fact the added phase may be any piecewise affine function of
$\ell$ on $X^{o(1)}$ intervals for each $b,\mathcal R$. The pieces
may carry separate weights of modulus at most one. The bound on
their number is uniform. One may also add $\lambda'V_{\le D}(z)$
for any real $\lambda'$, in particular to remove the low contribution
at the prescribed address.

With $\delta=10^{-8}$ and $c$ chosen accordingly we obtain
$$
 \left|\mathbb E_r g(\mathcal R)
              e\big(kB+\lambda V_{>U}(z)\big)\right|
                         \le .002899+o(1)                     \tag{2}
$$
for $|g|\le1$, now **without any restriction on the rows**.
For $U=1$ or $U=D$ and $\lambda=a/2^n$ with $a$ any integer and
$0\le n\le c_1J$, the bound in (2) improves to $\exp(-\Omega(J))$
for a sufficiently small constant $c_1>0$. In particular, taking
$k=1$, $U=D$ and $\lambda$ equal to the signed weight of the chosen
input restores that entire address.

## 2. A Fourier estimate on progressions

Here is the progression estimate used below. We give the general
form to allow several columns with different slopes and extra
records at their ends.

At the first remote column put $a_n=\prod_{p\le P}p^{v_p(z_{00n})}$
and let $E$ be the event that at least $.05J$ slots satisfy
$$
               .25J\le n\le .4J,\qquad a_n\le D^{.01}.
$$
The test is determined by the capped record. At a good start
$\Pr_r(E^c)\le \exp(-\Omega(J))$ by
[the full-progression estimate, §2](paired-intact-gram.md#2-a-bound-for-all-separations-between-cutoffs).
Indeed the deterministic part is $(4\Pi,t+n)$ and the sum of the
logs of the extra parts over $n\le 2J$ has exponential moment
$\le\exp(O(J))$ at $1/\ln m$ in the independent prime model.
Failure requires this sum to be $\gg J^2$. The capped test transfers
with exponentially small error. We keep $\mathbf1_E$ in the
progression estimate itself, so no estimate of its complement is
required on a shorter progression.

Write $f(r)=\mathbf1_E e(kB)$. We allow additional factors
$e(\lambda' V_{\le D}(z))$ at a bounded number of prescribed
addresses. For the one-copy estimate substitute $z=a v$ and hence
replace each address with intercept $z_{*,j}$ by
$$
             a v+\Delta_j,\qquad \Delta_j=z_{*,j}-z_* .
$$
For the two-copy estimate use the product of this function with
the conjugate function at $z=a'v$. The positive integers $a,a'$ are
of size $X^{O(1)}$. Use $v=v_0+H' w$ for integers $w$ in an
interval $I$, with $1\le H'\le X^{O(1)}$ and the substitutions
giving actual rows. Retain just the first $20J$ slots in $B$, at
cost $O(2^{-17J})$ per term including $k$, since
$\sum_{d\le D}\varphi(d)\le D^2$. Keep any separate single-address
factors exactly. In two copies exclude the ratios
$$
           a'/a=\Delta_l/\Delta_j\qquad
                     (\Delta_j\Delta_l\ne0)                    \tag{3}
$$
among the $O(J)$ retained, recorded or specially selected addresses.
This costs $O(J^2)$ ratios.

Let $F$ be the one-copy function or the two-copy product and let
$R(w)$ denote the supplied record, including both copies in the
product. For each possible record $R$ let $\Psi_R(w)$ have the
form $\alpha e(\theta w)$ on each of at most $M=X^{o(1)}$ disjoint
intervals and zero elsewhere, with $|\alpha|\le1$. All parameters and endpoints may
depend on the record and the piece. For every fixed $\eta>0$,
taking $c$ sufficiently small in terms of $\eta$, we have
$$
       \left|\sum_{w\in I} F(w)\Psi_{R(w)}(w)\right|
                   \le |I|\exp(-\Omega(J))+M X^\eta .           \tag{4}
$$
The same estimate holds on every subinterval. The main error
in (4) has no factor $M$.

More generally the addresses may be $O(J)$ integer linear forms
$A_jw+B_j$ with coefficients of size $X^{O(1)}$ and values in
$[X,4X]$. We need one varying column with the indicated good-slot
test included in $F$. Apart from $O(1)$ discarded testing slots,
each of its testing forms must have a distinct root from every
other varying form. Its low contributions have signs $\pm1$ and
weights $2^{-n}$ times $k$. Other columns may have either sign,
may be constant, and may have their own good-slot tests. The
only required independence of the extra factors from the testing
slots is specified in the proof below. For the two copies, (3)
leaves just the possible shared root at $\Delta=0$, costing at most
one testing slot.

### Truncation with the record retained

Apply the [prime-block expansion, §§2 and 5](paired-intact-information.md)
in the variable $w$, to the vector whose coordinate $R$ is
$F(w)\mathbf1_{R(w)=R}$. Use the counting $\ell^1$ norm on the
coordinates. The vector at each evaluation has norm at most one.
For a form at $p$ first remove deterministic digits. If
$p^u\parallel A_j$ and $p^u\mid B_j$, the additional levels are
tests at a unit slope after division by $p^u$. Otherwise the
valuation is fixed. Constant forms are treated as fixed. In
particular the cost of a level beyond the deterministic ones
is a modulus $p^l$ at additional depth $l$, regardless of the
size of $p^u$. The low sums are determined by these capped
valuations, including the requirement of the whole part supported
on $p\le P$ in each eligible divisor.

For clarity, use blocks $2^{u/2}<p\le2^u$, starting at $u=4J$
and halving until $1\le u<2$. Expand each prime coordinate by
consecutive differences of its additional levels. A difference
at level $l$ vanishes unless some form hits its corresponding
residue modulo $p^l$. Keep terms of total level at most
$R_0=\lceil C_0J\rceil$ in each block. Telescoping the levels at
the first prime taking a block past $R_0$ bounds the block error by
$$
 E_u=\sum_{\sum l_p=R_0+1}
           \prod_{p:l_p>0}
                2\mathbf1_{\{\text{some form hits level }l_p\}} .
$$
Levels beyond the caps are omitted. Later coordinates in that
block are left exact. The total error
is bounded in norm by $\prod_u(1+E_u)-1$. With independent uniform
residues at the various primes,
$$
 \mathbb E E_u
 \le (3/2)^{-R_0-1}
 \prod_{p\ {\rm in\ block}}
    \left(1+O(J)\sum_{l\ge1}(3/(2p))^l\right)
 \le (3/2)^{-R_0-1}\exp(O(J)).
$$
The reciprocal prime sum per block is bounded. Thus the mean
norm of the error is $\exp(-\Omega(J))$ for $C_0$ sufficiently
large.

The majorant and the retained terms have total modulus per term
at most $\prod_u2^{u(R_0+1)}=\exp(O(J^2))$. The number of terms
including residue choices and difference factors is bounded by
$\exp(O(J^2))$ as well. Encode the levels in each block by a
list of at most $R_0+1$ primes with repetitions. Each residue
indicator has Fourier coefficient norm one. Consequently for
$T=\exp(CJ^2)$, increasing $C$ if necessary, the retained vector
is a trigonometric polynomial with denominators at most $T$
and
$$
               \sum_R\sum_\alpha |\widehat F_R^{\,*}(\alpha)|
                    \le T .
$$
Here frequencies $\alpha$ are taken modulo one and the star
denotes truncation. Counting each residue class in $I$ with
rounding error at most one transfers the positive error bound.
The total norm lost on $I$ is at most
$|I|\exp(-\Omega(J))+O(T)$.

### Bounding every possible resonant coefficient

For an occurring frequency $\alpha$, the corresponding coefficient
is the independent-model expectation against the character
$e(-\alpha w)$, by CRT on all prime powers used. We first estimate
this coefficient for the exact vector. Expose the primes in the
denominator of $\alpha$, the primes dividing any nonzero slope
or nonzero determinant $A_jB_l-A_lB_j$, and the prime divisors
of constant inputs. These cost only $m^{O(1)}$ primes. Expose
also all primes outside $(D^{.97},D]$.

Initially take the record through $D^{.95}$ only. The character,
the record and the event $E$ are now known. Each remaining prime
$q$ can hit a given testing label with probability $1/q$, and
then misses every other label with a different root. Its chance
of hitting no label is $1-O(J/q)$. We ignore the boundedly many
testing slots with shared roots or separate low factors. No
divisor through $D$ contains two free primes or a square of one.
The remaining low phase is therefore a sum of independent
contributions, one per free prime.

Here is the loss at a testing slot. Set $v_0'=\lfloor .015J\rfloor$
and take
$$
             D2^{-v_0'}/a_n<q\le D/a_n .
$$
These primes are in the free band apart from the polynomially
many exclusions. Their reciprocal sum is $\gg1$. When $q$ hits,
write $b'=\lfloor D/q\rfloor$. The increment to the low phase is
$$
 \pm k\,2^{-n}(q-1)w_{n,b'},\qquad
 w_{n,b'}=\sum_{\substack{d'\le b',\ d'\mid z_{00n}\\a_n\mid d'}}
                       \varphi(d').
$$
Use the corresponding form for $z_{00n}$ in the model. The
increment includes $d'=1$ if allowed. We have
$1\le w_{n,b'}\le(b')^2$ and $b'\le D^{.025}$, so all these
weights are exposed. The reduced denominator
$Q=2^{n-v_2(k w_{n,b'})}$ lies in $[D^{.18},D^{.4}]$.
At most $2\epsilon Q+2$ classes of $q\bmod Q$ give an increment
within $\epsilon$ of an integer. In each odd class on
$(D/(b'+1),D/b']$ the
[progression sieve bound](paired-intact-gram.md#2-a-bound-for-all-separations-between-cutoffs)
is $O(D/(b'(b'+1)Q\ln D))$. Summing the reciprocal weights over
$b'$ from $a_n$ to $a_n2^{v_0'}-1$ bounds the bad mass by
$O(\epsilon+D^{-.18})$. Thus a fixed positive reciprocal mass
has increment bounded away from the integers.

For each prime compare each such hit to the no-hit outcome in
$1-|\mathbb E e(W)|^2=\mathbb E(1-\cos(2\pi(W-W')))$ for two
independent copies of its contribution. These nonnegative costs
add even when a prime has many candidate labels. Multiplication
over the primes gives $\exp(-\Omega(J))$ by the $\gg J$ good
slots. This argument applies with arbitrary changes to the
other low terms that remain sums of separate free-prime
contributions and leave the indicated increments unchanged.

It follows for each $R$ that the exact coefficient at **every**
occurring frequency has absolute value bounded by
$\Pr_{\rm model}(R)\exp(-\Omega(J))$. The same conclusion summed
over $R$ holds for the individual suprema of the truncated
coefficients, since the model norm of the truncation error is
exponentially small. Section 8 verifies the summed conclusion
with further records through the free primes.

### Summation on the progression

Distinct Fourier fractions are separated by $T^{-2}$. On a piece
with frequency $\theta$ at most one fraction lies within
$1/(3T^2)$ of $-\theta$. Bound its contribution by the length
of that piece times the individual coefficient supremum. The
piece lengths add to at most $|I|$ **for each record**. The
sum over records of the resonant contributions is therefore
$\le |I|\exp(-\Omega(J))$. Every other geometric sum is
$O(T^2)$, so their total cost is $O(MT^3)$ by the summed Fourier
norm. The original vector error is paid only once, by pairing
with the coordinate multipliers of modulus at most one.
Choosing $c$ small enough that $T^3\ll X^\eta$ with a power
margin proves (4).

## 3. A bilinear estimate with the original stride

Put
$$
     H_0=d_0/g_0,\qquad x=z_*/g_0,\qquad
     \tau=d_0N/X=X^{-.2+\gamma+o(1)} .
$$
Factor
$$
             z=a u v,\qquad g_0\mid a,\qquad
             (a/g_0,H_0)=1,
   \qquad Z\le u<2Z,\quad Y\le v<2Y
$$
with $aZY\asymp X$. Use the actual row range
$z_*+d_0N\le auv< z_*+2d_0N$ and congruence
$uv\equiv x(a/g_0)^{-1}\bmod H_0$. Put
$$
                  R_0'=\tau ZY/H_0\asymp Ng_0/a .
$$
If $\tau Z/H_0,\tau Y/H_0\ge X^\epsilon$ for fixed $\epsilon>0$,
then for $|\alpha_u|,|\beta_v|\le1$,
$$
 \left|\sum_{u,v}\alpha_u\beta_v f\big((auv-z_*)/d_0\big)
                   \Psi_{u,\mathcal R}(v)\right|
                     \ll R_0'\exp(-\Omega(J)).                 \tag{5}
$$
Each $\Psi_{u,\mathcal R}$ is allowed the pieces of (4), with
arbitrary dependence on $u$ as well as the record. The record
is evaluated at the row indicated in the summand.

Apply Cauchy in $v$ to remove $\beta_v$. Two indices $u,u'$
with a common $v$ must satisfy $u'\equiv u\bmod H_0$ and
$|u'-u|\ll\tau Z$. For each pair the possible $v$ lie in a
single class modulo $H_0$ in an interval of length $O(\tau Y)$.
Indeed both factors are units modulo $H_0$, and each admissible
product lies in an interval of relative width $O(\tau)$.
For the $O(J^2)$ exceptions (3) per $u$ use the trivial bound
$O(\tau Y/H_0)$. For every other pair apply (4) with slopes
$au,au'$, refining the two partitions of $v$ together for
each pair of records. The number of pieces in the refinement
is at most the sum of the two counts. With $\eta<\epsilon/2$
the additive error is absorbed into
$(\tau Y/H_0)\exp(-\Omega(J))$. Thus the square of the left
side of (5) is at most
$$
       O\left(YZ\,\frac{\tau Y}{H_0}
          \left(J^2+\frac{\tau Z}{H_0}\exp(-\Omega(J))\right)\right)
                   \ll (R_0')^2\exp(-\Omega(J)).
$$
Both factors of the short relative width $\tau$ are needed.

## 4. Extracting the largest prime

We prove first the piecewise affine version of (1) with the
factor $\mathbf1_E$ retained. On $\mathcal L$ the prime
$\ell>X^{.2+\delta}/g_0$ exceeds $X^{.055}$ for large scales.
It is coprime to $d_0$, so $g_0\mid b$ and $(b/g_0,H_0)=1$.
In the sum over $b,\ell$ impose $\ell\ge P^+(b)$ to count the
largest prime factor exactly once.

For $b\ge X^{.23}$ apply (5) with $a=g_0$, $u=b/g_0$,
$v=\ell$, and the prime indicator as $\beta_v$. On every
nonempty dyadic rectangle,
$$
       \tau Z/H_0\asymp bN/X\gg X^{.03},\qquad
       \tau Y/H_0\asymp g_0\ell N/X\gg X^\delta .
$$
Use a slightly smaller $\epsilon$ for the length conditions.
The largest-factor test and lower bound on the prime are
interval restrictions for fixed $u$. The scale $R_0'$ is
$\asymp N$, and there are only $O(m^2)$ rectangles.

### Small complementary factors

For $b<X^{.23}$ fix $b$ and put $R_b=Ng_0/b$. Here
$\ell\gg X^{.77}$, so the largest-factor test is automatic.
The progression in the prime variable has modulus $H_0$.
We show that its **signed sum over primes** is
$\ll R_b\exp(-\Omega(J))$, uniformly also on subintervals.

First replace the prime indicator by the von Mangoldt weight.
For Dirichlet convolution and $W=\lfloor X^{.24}\rfloor$ use
$$
 \Lambda=\mu_{\le W}*\log-\mu_{\le W}*\Lambda_{\le W}*1
             +\Lambda_{\le W}+\mu_{>W}*\Lambda_{>W}*1 .
$$
This follows from $\log=\Lambda*1$ and
$\mu*1=\mathbf1_{\{1\}}$. The third term vanishes. In the first
two terms fix the short index $d\le W^2$. Its coefficient is
bounded by $1+\ln d$, using $\sum_{j\mid d}\Lambda(j)=\ln d$.
Writing the prime variable temporarily as $dw$, we get one
progression in $w$ modulo $H_0$ if $(d,H_0)=1$ and no terms
otherwise. Its available length is $O(R_b/d)$ and
$R_b/d\gg X^{.09}$. Apply (4) with coefficient $bd$ and use
partial summation for the log weight in the first term. The
main bound costs only powers of $m$ on summing over $d$.
The total additive cost is $X^{.48+\eta+o(1)}$, which is
$o(R_b e^{-J})$ for small $\eta$.

For the fourth term use (5) with $a=b$, prime variable $uv$
and coefficients
$$
        \mu(u)\mathbf1_{u>W},\qquad
        \sum_{\substack{d\mid v\\d>W}}\Lambda(d)\le\ln v .
$$
Divide out a factor $O(m)$ if needed. Both $u,v>W$, so
$\tau Z/H_0,\tau Y/H_0\gg X^{.04}$ and $R_0'\asymp R_b$.
At fixed $u$ every piecewise affine twist in $uv$ is permitted
in (5). As before, summation over dyadic rectangles costs a
polynomial in $m$.

Removing prime powers of exponent at least two costs
$O(m^2\sqrt{X/b})=o(R_b e^{-J})$. Partial summation removes
the log weight on primes, proving the assertion for fixed $b$.
Finally
$$
                 \sum_{\substack{g_0\mid b\\b<X^{.23}}}R_b
                              \ll Nm .
$$
This completes the estimate with a prime variable. Restore
$E^c$ just once on the original row sample.

### The actual divisor contribution

Rows with $\ell^2\mid z$ on $\mathcal L$ have probability
$O(X^{-.055}+X^{1/2}/N)$ by counting one class modulo
$\ell^2$ for each candidate prime. Otherwise $(b,\ell)=1$ and
$$
 \begin{aligned}
 V_{>U}(b\ell)
   &=\sum_{\substack{u\mid b,\ u>U\\(b/u,\Pi)=1}}\varphi(u)\\
   &\quad+(\ell-1)
      \sum_{\substack{u\mid b,\ u<b,\ \ell u>U\\(b/u,\Pi)=1}}
                                        \varphi(u).             \tag{6}
 \end{aligned}
$$
The first sum allows $u=b$, since $b<b\ell$. The second
excludes it. Both follow directly by separating divisors
according to whether they contain $\ell$. As a function of
$\ell$ the right side is affine on at most $1+\tau_0(b)$
intervals, where $\tau_0(b)$ is the number of divisors and
$\tau_0(b)=X^{o(1)}$ uniformly by the elementary divisor bound.
Use this expression throughout the prime sum and charge the
exceptional squares at their probability cost. This proves (1).

In particular for $U=X^{.8}$ and $\ell>X^{.2+\delta}$ the
first sum is empty. On the wider range $\mathcal L$ the first
sum is still a known constant at fixed $b$. For $U=D$ the
condition $\ell u>U$ is automatic, so in that case one affine
expression suffices.

## 5. The rows below the extraction threshold

Write $W=z/g_0$ and $\theta=.2-\log_X g_0>.055$. The reduced
progression has stride $H_0$ and $(W,H_0)=1$. The probability
of any prime divisor of $W$ in $(X^\theta,X^{\theta+\delta}]$
is at most
$$
       \ln(1+\delta/\theta)+o(1)
$$
by the reciprocal prime sum with one rounding unit per prime.
The expected contribution to $\ln W$ from powers beyond the
first is $O(1)$, by summing
$(\ln p)(p^{-j}+1/N)$ over $p^j\le4X$, $j\ge2$ and $p\nmid H_0$.
The reciprocal-power series converges and there are
$O(m\sqrt X)$ pairs for rounding.

For the statistic
$$
            T=\sum_{\substack{p\le X^\theta\\p\mid W}}
                         \frac{\ln p}{\theta\ln X}
$$
the first four moments are $1,3/2,17/6,19/3$ up to $o(1)$.
Indeed the joint probability at distinct primes coprime to
$H_0$ is $1/d+O(1/N)$ for their product $d$. The total number
of lists of at most four primes is $O((1+\pi(X^\theta))^4)=o(N)$.
For $1\le j\le4$ partial summation gives
$$
        \sum_{\substack{p\le X^\theta\\p\nmid H_0}}
              \frac1p\left(\frac{\ln p}{\theta\ln X}\right)^j
                      =1/j+o(1).
$$
The primes dividing $H_0$ have size at most $2m^3$ and their
omission costs $o(1)$. Products at repeated primes carrying
an extra factor $1/p$ cost $o(1)$ as well, by convergence of
$\sum_p(\ln p)^j/p^2$. Thus each partition of the moment's
indices contributes the product of $1/j$ over its block
sizes $j$, giving the stated values.

Outside a set of probability $o(1)$ the extra powers cost
$o(\ln X)$. If all prime factors of $W$ are at most $X^\theta$,
then on the remaining rows
$$
                 T\ge\frac{1-\log_X g_0}{\theta}-o(1)
                     \ge5-o(1).
$$
Put $Q(t)=24t^2-56t+21$. This polynomial is positive and
increasing near and above 5, with $Q(5)=341$, and the moments
give $\mathbb E Q(T)^2=337+o(1)$. Consequently
$$
       \Pr(\mathcal L^c)
                  \le \frac{337}{341^2}+\ln(1+\delta/.055)+o(1).
$$
At $\delta=10^{-8}$ this is $<.002899$ for large scales.
Choose $\delta$ before $c$ in (1). The triangle inequality
now gives (2).

## 6. A whole early address even on the remaining rows

For the dyadic improvement to (2), it remains to handle
$P^+(z)\le X^{.2+\delta}/g_0$. Write $z=g_0uv$ by taking
the primes of $W=z/g_0$ in decreasing order, putting their
complete prime powers into $v$ through the first crossing
of $X^{.23}$. We can require
$$
         X^{.23}\le v\le X^{.44},\qquad
         P^-(v)>m^4,\qquad P^+(u)<P^-(v),                       \tag{7}
$$
outside a set of probability $O(X^{-c_2})$ on the original
rows, for some $c_2>0$. Here $P^-$ is the least prime factor.

In fact a prime power of exponent at least two above $X^{.21}$
divides $W$ with probability $O(X^{-.09})$. Sum the reciprocals
on dyadic intervals using $O(m\sqrt Y)$ such powers up to $Y$,
and add $O(m\sqrt X/N)$ for rounding. Also a part of $W$
supported on primes through $m^4$ exceeding $X^{.2}$ supplies
a divisor in $(X^{.2},m^4 X^{.2}]$ on these primes. Its
probability is at most $X^{-.02+o(1)}+O(m^4X^{.2}/N)$ by
$$
       \sum_{P^+(d)\le m^4}d^{-.9}
        =\prod_{p\le m^4}(1-p^{-.9})^{-1}
        \le\exp(O(m^{.4})).
$$
Thus the crossing occurs before reaching the small primes,
since $W\gg X^{1-\gamma-o(1)}$. Each complete prime power
included at the crossing is at most $X^{.21}$, proving (7).

Count representations satisfying (7) and also
$$
        P^+(v)\le X^{.2+\delta}/g_0,\qquad
        v/p^{v_p(v)}<X^{.23}\quad\text{at }p=P^-(v).
$$
These restrictions select precisely the unique crossing
whenever it satisfies (7). The inequality $P^+(u)<P^-(v)$
has a separated Fourier expansion with total coefficient
mass $O(m)$. Expand the indicator of $1,\ldots,4X$ at the
difference $P^-(v)-P^+(u)$ on a circle of $8X+1$ integers.
The geometric sum bounds the normalized coefficient at
nonzero signed frequency $j$ by $O(1/|j|)$. All other
restrictions involve one variable alone or the original row.

Use (5) with $a=g_0$. Now $u\gg X^{1-\gamma-.44-o(1)}$ and
$v\ge X^{.23}$, so both length conditions hold. Since $v$
is coprime to $g_0u$, the
[identity for the eligible sum](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives
$$
    V(z)=zF_P(z_*)-\chi(z_*)-\varphi(g_0u)\varphi(v),
$$
where $F_P(y)=\prod_{p\le P,\ p\mid y}(1-1/p)$ and
$\chi(y)=\mathbf1_{(y,\Pi)=1}$. The first two terms are
affine in $v$ at fixed $u$. At frequency $\lambda=a'/2^n$
partition $u$ by $\varphi(g_0u)\bmod 2^n$. On each class the
last exponential is a coefficient of $v$ in (5). Thus the
total factor paid over classes, Fourier frequencies and dyadic
rectangles is $m^{O(1)}2^n$. This is absorbed by the exponential
bound for $n\le c_1J$ with $c_1$ sufficiently small. To use
$V_{>D}$ subtract $V_{\le D}$ at that address inside $f$, as
allowed in §2. The exceptional rows and $E^c$ are charged
once using the original measure.

This proves the improvement for $U=1,D$. By ordinary finite
Fourier inversion, decreasing $c_1$ once more, one may also
supply $V(z)\bmod 2^n$ at one prescribed address as an
additional record in the estimate for $e(kB)$. The Fourier
coefficients of a bounded test on these residues have absolute
sum at most $2^n$, uniformly in the other records.

## 7. What this implies for the complementary list

Take the low list with the prescribed restoration at its actual
weight and call its unit exponential $Z$. Write $R$ for that
of the complementary list of upper divisors, so $ZR=e(A)$.
The unit-vector inequality gives
$$
       |\mathbb E R|
       \le |\mathbb E Z|\,|\mathbb E ZR|
          +\sqrt{(1-|\mathbb E Z|^2)(1-|\mathbb E ZR|^2)} .
$$
Indeed take the inner product of $Z$ and $ZR$ after projecting
both onto the constants and their orthogonal complement.
If $|\mathbb E e(A)|\ge .832$, then (2) gives
$|\mathbb E R|<.558$ for large scales. If the intact modulus
tends to one the bound becomes $.002899+o(1)$.

There is a version using the complete intact comparison.
Suppose $D_\infty^t(2r)-D_\infty^t(i)$ is integral on every
row. Then $e(A)$ equals a constant times
$e(D_L^t(2r)-D_\infty^t(2r))$. This last factor is predicted
by the terminal record of §8 with exponentially small error.
Applying (2) to $\overline Z$ with that multiplier gives
$|\mathbb E R|\le .002899+o(1)$ for the **actual finite**
complement. The integrality hypothesis holds eventually
under [rationality of the original series](paired-poisson.md).

The argument does not bound the intact first harmonic.
For example, after the factorization in (5) at one address,
a second whole totient has argument $auv+\Delta$ with
$\Delta\ne0$. It need not be a coefficient of either variable
separately. The Cauchy step produces two such terms at
different slopes.

## 8. Simultaneous restorations at the ends

### Extra records and the terminal slots

In (4) the supplied record may include valuations through
$D^4$ at $O(J)$ further labels disjoint from the testing
slots. In particular we use
$$
           1\le n\le \lfloor .2J\rfloor
              \quad\text{and}\quad m-J\le n\le m+20J
$$
in every column. Include them in the ratio exclusions (3).
They are disjoint from the designated testing slots by
the original legality conditions. In the general linear
forms version require the same distinct-root condition for
each retained testing slot against these labels.

The truncation in §2 already allows these caps. To verify the
coefficient bound, exclude primes in the free band dividing
slopes, nonzero determinants or constant labels as before.
Among the remaining primes the expected number hitting any
of the extra labels is $O(J)$ in the independent model,
since $\sum_{D^{.97}<q\le D}1/q=O(1)$. The hit indicators
are independent over primes, so the probability of more than
$J^2$ hits is $\exp(-\Omega(J))$ by the exponential moment
bound. This exception is measurable from the record before
any choice of resonant denominator.

On other records expose completely the free primes hitting
extra labels, and the primes in the chosen denominator.
Only polynomially many more primes are lost. At each
remaining free prime the record specifies a miss at all extra
labels. The probability of a hit at a testing label is now
$(1+O(J/q))/q$, since the corresponding residue is distinct
from those ruled out. The probability of no hit at any
label remains $1-O(J/q)$. Conditional independence across
primes is preserved. Hence the contraction of §2 holds on
each such record uniformly in the character. On exceptional
records bound the coefficient by the record probability
itself. This proves the required bound on the **sum of
individual suprema**, including record-dependent slopes
and intervals.

The terminal record permits adding the entire upper contribution
at any prescribed subset of addresses with $m-J\le n\le L$ to the
one-address test. It also permits the entire omitted remote
turn or its negative. To check this use
$$
       V(y)=y F_P(y)\left(1-\prod_{p>P,\ p\mid y}(1-1/p)\right)
                    -\chi(y).
$$
Through the recorded terminal slots replace the linear prefactor
$y$ by its value at the first row and truncate the product at
$D^4$. Each input through $4X$ has $O(m)$ prime factors.
The total weighted absolute cost is
$$
             O\left(2^J(Nh/X+mD^{-4})\right)=O(2^{-2J}),
$$
since $X2^{-m}\le1$ and $Nh/X=X^{-.2+\gamma+o(1)}$.
The rest of the omission past $m+20J$ is $O(2^{-20J})$
by $V(y)\le y$. Low terms at these terminal slots cost
$O(D^2 2^{-m+J})$ in total. Thus either the whole turns or
just their upper parts are predicted to the stated precision.
Reference terms are fixed. This proves the terminal assertions
with actual weights, also after multiplying by $|k|\le2^{.01J}$.

### An initial segment at every good start

For any fixed $0<\xi<1$ restore all four columns at
$n\le (2-\xi)\ln m$ as well, with an additional $o(1)$
error in (2). We take the separate prescribed restoration
outside the segment, or count it only once if already included.
The low terms to replace are known from the enlarged record.
With probability $1-o(1)$, every argument $y$ in this initial
segment satisfies $2^n\mid\varphi(y)$. On those rows its full
contribution modulo one uses just
$2^{-n}(yF_P(y)-\chi(y))$ with the original sign. At any
fixed depth the four signed terms of this form give a constant
in $r$, since both $h$ and $d_0$ are divisible by $\Pi$.
This proves the assertion once the divisibility is established.

For a fixed input $y$ use
$$
    S_y=\sum_{m^4<q<X^{.1}}
          \min(v_2(q-1),B_0)\mathbf1_{q\mid y},
$$
summing over primes with $B_0$ a sufficiently large fixed
integer. Then $v_2(\varphi(y))\ge S_y$. By the fixed-modulus
prime number theorem in arithmetic progressions and partial
summation, the mean for independent hit probabilities $1/q$ is
$$
    \mu=\left(\sum_{a=1}^{B_0}\frac1{\varphi(2^a)}+o(1)\right)\ln m
                          >(2-\xi/2)\ln m .
$$
Indeed each level $a$ counts the class $1\bmod 2^a$ and the
sum of the limiting coefficients is 2. The independent fourth
moment about $\mu$ is $O_\xi((\ln m)^2)$, since only indices
repeated at least twice contribute. Every joint probability
at up to four distinct primes on the original rows equals
the product of reciprocals plus $O(1/N)$ by CRT, since the
primes are coprime to $d_0$. Expanding the product of centered
indicators costs $O_\xi(X^{.4}/N)$ in total rounding.
Thus the failure probability at one address is
$O_\xi((\ln m)^{-2})$. A union over $O(\ln m)$ addresses
proves the claim. The same fourth moment estimate holds
when the input instead varies by unit steps on an interval of
length $\asymp X$, replacing $N$ by that length.

### A longer initial segment on a prescribed set of starts

For one fixed legal gap, put
$$
                       s=\left\lfloor .001J/\sqrt{\ln m}\right\rfloor .
$$
There are $\gg X\exp(-2\cdot10^{-6}J^2)$ good starts at which
the full initial segment through $s$ can be restored with no
additional error, for **every** legal step.

For each $1\le n\le s$ assign $n$ distinct primes in $[P/2,P]$
to $t+n$ and another $n$ to $t+G+n$, all assignments disjoint.
The prime number theorem supplies enough primes for small $c$.
Prescribe divisibility by CRT. The logarithm of the modulus
is at most $s(s+1)\ln P\le 2\cdot10^{-6}J^2$. As $\Pi\mid h$
all the corresponding totients are now divisible by $2^n$
on every row.

On the resulting class in the scan the assigned primes
contribute at most $2\cdot10^{-6}J^2$ to
$\sum_{n\le2J}\ln(4\Pi,t+n)$, since each exceeds $2J$
for large scales. The expected contribution of the unassigned
prime powers is $O(J\ln m)$ by counting their multiples on
this class, whose length in members is $\gg X^{.9}$.
By Markov's inequality, with probability tending to one the
total is less than $.01J\cdot .005J\ln2$. Hence these starts
are good. The same record subtraction and constant rotation
now apply deterministically, together with the terminal
restorations and any one further address.
