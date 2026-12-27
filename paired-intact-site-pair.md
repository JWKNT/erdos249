# Two whole addresses at their original slots

Choose two distinct inputs on the remote arm of the
[disjoint trial](paired-disjoint.md#1-the-statistic). For a range of
slot numbers we retain the full proper-divisor sums at both inputs,
including their affine terms. They can be in adjacent slots of one
column or at the same slot in different columns. On a common event
of positive probability we obtain almost full conditional entropy
for two words of length proportional to the bit length of the scale.

This gives a first harmonic bounded away from one for the low-divisor
list with both addresses restored. We use **all the original rows**
and average over an interval of physical starts. The local reference
can be left intact. There is no temporal shift of either address.
Section 8 gives the consequences for the actual uncut trial and
the factor needed to compensate for these two addresses.

## 1. The trial and the bounds

For a large integer $X$ use any legal gap $G$ and step $h$ of the
disjoint trial. Write
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad P=m/10,\qquad
 \Pi=\prod_{p\le P}p,\qquad \gamma=.1/\ln 2,\\
 d_0=2h=4p_*\Pi=X^{\gamma+o(1)},\qquad
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}\right\rfloor .
 \end{gathered}
$$
Products indexed by $p$ run over primes, and $p_*$ is the step
prime in $[m^3,2m^3]$. Take independent uniform integers
$N\le r<2N$ and $t\in I$, for any interval $I$ of $\asymp X$
consecutive physical starts in the scan. Put
$$
 \begin{aligned}
 F_P(y)&=\prod_{p\le P,\ p\mid y}(1-1/p),\quad
 \chi(y)=\mathbf1_{(y,\Pi)=1},\quad L_y=yF_P(y)-\varphi(y),\\
 V(y)&=\sum_{\substack{a\mid y,\ 1<a<y\\(y/a,\Pi)=1}}\varphi(a)
       =L_y-\chi(y)\qquad (y>1),\\
 D_k(x)&=\sum_{u,v=0}^1(-1)^{u+v}\sum_{j=1}^k
                         2^{-j}V(x+uh+vG+j),\\
 A&=D_L(t+d_0r)-D_m(t+ih),\qquad i\in\{0,1\},\\
 A^\infty&=D_\infty(t+d_0r)-D_\infty(t+ih),\qquad U=A-A^\infty .
 \end{aligned}                                                    \tag{1}
$$
Indeed, if $y=ab$ with $a$ the full part supported on primes
through $P$, the sum including both possible endpoints is
$\varphi(a)\sum_{d\mid b}\varphi(d)=yF_P(y)$. We use $L_y$ for
all positive integers, including $L_1=0$. The turns $A,A^\infty,U$
are the actual finite, complete and omitted turns, respectively.
Subscripts $\le D$ and $>D$ on $V$ restrict only its proper divisor.

A remote address $(u,v,n)$ has input and sign
$$
 z=t+c_z+d_0r,\qquad c_z=uh+vG+n,\qquad \sigma=(-1)^{u+v}.
$$
Take another distinct remote address $(u',v',n')$ with input
$z'=z+\Delta$ and sign $\sigma'=(-1)^{u'+v'}$. In the scan
$2X\le z,z'\le3X$ and $0<|\Delta|\ll X$ by disjointness.
Fix $0<\epsilon<.04$. After labeling the two addresses, suppose
$$
 \begin{aligned}
 (.2+\epsilon)m&\le n\le(.3-\epsilon)m,\\
 1\le n'&\le(.3-\epsilon)m
       \quad\text{or}\quad (.8+\gamma+\epsilon)m\le n'\le L .
 \end{aligned}                                                    \tag{2}
$$
Use sufficiently small fixed $c,\nu>0$ and write
$$
 J=\lfloor c\sqrt m\rfloor,\quad D=2^J,\quad s=\lfloor\nu m\rfloor,
 \qquad [x]_a=\lfloor2^a\{x\}\rfloor,\qquad e(x)=\exp(2\pi i x).
$$
Choose at most $C_0J$ integer affine forms of $r$. Let
$\mathcal R$ give their valuations at all primes $p\le D^4$,
capped at $1+\lfloor\log_p D^4\rfloor$. A zero value gets the cap.
The forms may depend arbitrarily on $t$. The constants may depend
on $\epsilon,C_0$ and a fixed positive lower bound for $|I|/X$.
They are uniform in the addresses, gap, step, interval and reference.

### The two words

Define
$$
 \begin{aligned}
 B&=[V(z)/2^n]_s,\qquad B'=[V(z')/2^{n'}]_{\min(s,n')},\\
 \mathcal D&=(t,\mathcal R,r\bmod 2^s,V(z)\bmod 2^s,V(z')\bmod 2^s,b),
      \qquad \mathcal F=(\mathcal D,B').
 \end{aligned}
$$
Section 2 defines an event $\mathcal A$ of probability at least
$p_0>0$. On it $b$ is the small cofactor of a specified large
prime at $z'$. Set $b=0$ off the event. This discloses the event
itself.

**Theorem.** For every choice of lists of size at most $H$,
$$
 \Pr\{\mathcal A,\ B\in\operatorname{list}(\mathcal F)\}
               \le C_* H2^{-s}+\exp(-\Omega(J)).               \tag{3}
$$
If both depths are in $[(.2+\epsilon)m,(.3-\epsilon)m]$, then
on the same event
$$
 \Pr\{\mathcal A,\ (B,B')\in\operatorname{list}(\mathcal D)\}
               \le C_* H2^{-2s}+\exp(-\Omega(J)).              \tag{4}
$$
Consequently, under conditioning on $\mathcal A$, Shannon
entropies in bits satisfy
$$
 H(B\mid\mathcal F,\mathcal A)=s-O(1),\qquad
 H(B,B'\mid\mathcal D,\mathcal A)=2s-O(1)
$$
in the respective ranges. In particular, (4) permits the same
depth at the two different inputs. There is no condition on the
prime factors of their difference.

### The original signs and harmonic

Set
$$
 W=\sigma 2^{-n}V(z)+\sigma'2^{-n'}V(z').
$$
For some $\eta>0$ we have
$$
 \boxed{\displaystyle
     \sup_{|F(\mathcal F)|\le1}
       \left|\mathbb E_{t,r} F(\mathcal F)e(W)\right|\le1-\eta .} \tag{5}
$$
Either sign can also be reversed. With
$y_{uvj}=t+d_0r+uh+vG+j$ define the remote turn
$$
 R=\sum_{u,v=0}^1(-1)^{u+v}\sum_{j=1}^L2^{-j}V_{\le D}(y_{uvj})
                +\sigma 2^{-n} V_{>D}(z)+\sigma'2^{-n'}V_{>D}(z').
$$
Write $Z=R-D_m(t+ih)$, with the full reference of (1).
Then for some $\eta_1>0$ and either $Y=Z$ or $Y=Z-U$,
$$
         \mathbb E_t\left|\mathbb E_r e(Y)\right|\le1-\eta_1 .   \tag{6}
$$
Thus (6) handles both the original cutoffs and continuation
with all the original terms beyond both cutoffs. The intact
reference can be replaced by any turn depending on $t$.
Section 7 proves these conclusions and gives additional
restorations at the two ends.

## 2. A common event of positive probability

Put $\delta=\epsilon/100$, $\beta=\epsilon/10000$. Consider
representations
$$
 \begin{gathered}
 z=wdf,\qquad z'=bp,\qquad b\le X^\beta,\quad (df,\Delta)=1,
             \qquad d,f,p\text{ prime},\\
 X^{.25-3\delta}<d\le X^{.25-2\delta},\qquad
 X^{.25-2\delta}<f\le X^{.25-\delta}.
 \end{gathered}                                                 \tag{7}
$$
The cofactor $b$ is unique since $p\ge2X^{1-\beta}$.
There are at most 16 choices of $d,f$ by size.

Fix $r,b$. The interval of $p$ has length $|I|/b$ with endpoints
comparable to $X/b$. For each pair $d,f$ the required congruence
is $p\equiv\Delta b^{-1}\pmod{df}$, a unit class. The moduli $df$
are distinct and at most $X^{.5-3\delta}$, below
$(X/b)^{.5-\delta}$. By
[Bombieri–Vinogradov at both endpoints, Theorem 13](https://www.mathunion.org/fileadmin/IMU/Prizes/Fields/2022/jm.pdf#page=13)
the sum of errors over $d,f$ is $O((X/b)(\ln X)^{-3})$.
The prime number theorem and reciprocal prime sums give the
sum of main terms divided by $|I|$ as
$$
 \frac{c_1c_2+o(1)}{b\ln(X/b)},\quad
 c_1=\ln\frac{.25-2\delta}{.25-3\delta},\qquad
 c_2=\ln\frac{.25-\delta}{.25-2\delta}.
$$
Only boundedly many primes in these ranges divide $\Delta$.
Summing over $b$ gives expected representation count
$$
                     c_1c_2(-\ln(1-\beta))+o(1)>0.             \tag{8}
$$

Choose $0<\lambda<\beta/10$ sufficiently small. Define
$\mathcal A$ by the existence of a representation (7) with
$$
 \begin{gathered}
 (w,df)=1,\qquad P^+(w)>X^\lambda\text{ of exponent one},
       \qquad (b,\Delta)\le X^{\lambda/2},\qquad L_b\ne0,\\
      v_2(\varphi(w))\le\epsilon m/10,\qquad
                        v_2(w)\le\epsilon m/10 ,
 \end{gathered}                                                 \tag{9}
$$
where $P^+$ denotes the largest prime factor.
We check that the restrictions leave at least half the main
term in (8) for large $X$.

* At fixed $r$ each input runs by unit steps. A squared prime
  above $X^\lambda$ dividing $z$ costs $O(X^{-\lambda}+X^{-1/2})$.
  A divisor of $|\Delta|$ above $X^{\lambda/2}$ dividing $z'$
  costs $X^{-\lambda/2+o(1)}$ in total by the divisor bound.
  The bounded multiplicity applies to these and the next exclusions.
* The excluded $b$ with $L_b=0$ have all prime factors at most
  $P$, hence reciprocal sum at most
  $\prod_{\ell\le P,\ \ell\ {\rm prime}}(1-1/\ell)^{-1}=O(\ln m)$.
  Counting $p$ for each such $b$ costs $O(\ln m/\ln X)=o(1)$.
* We have $\mathbb E v_2(z)=O(1)$ and
  $\mathbb E v_2(\varphi(z))=O((\ln m)^2)$. For the second bound
  it suffices to sum $v_2(q-1)/q$ over odd primes $q\le4X$, since
  $q\mid z$ has probability $O(1/q)$. Use the reciprocal prime
  sum for the first $\lceil\log_2 m\rceil$ levels. At higher
  levels $j$ the integers $1\bmod 2^j$ greater than one have
  reciprocal sum $O(m/2^j)$ up to $4X$. As $\varphi(w)\mid\varphi(z)$
  the valuation exclusions cost $o(1)$ by Markov's inequality.
* For the remaining smooth exception fix $d,f$ and drop the
  condition on $z'$. We have $w\gg X^{1/2}$. Up to $4X/(df)$
  the sum of the logarithms of the parts supported on primes
  $\le X^\lambda$ is $O((X/(df))(\lambda\ln X+1))$ by counting
  prime powers. Thus $P^+(w)\le X^\lambda$ costs $O(\lambda)+o(1)$
  in the normalized count after summing over $d,f$.

Taking $\lambda$ small compared with (8) and using the multiplicity
bound proves $\Pr(\mathcal A)\ge p_0>0$. This event is fixed
before any list or Fourier frequency is chosen.

## 3. An upper bound for list hits

By multiplicativity on (7)–(9),
$$
 \begin{aligned}
 V(z)&=L_wdf+\varphi(w)(d+f-1)-\chi(w),\\
 V(z')&=L_b(z+\Delta)/b+\varphi(b)-\chi(b).
 \end{aligned}                                                 \tag{10}
$$
Use an empty list at any unspecified formal value of the data.
We sum the nonnegative list test over all representations. Keep
(9) and the conditions of (7) except primality of $z'/b$,
retaining $b\mid z'$. At each such $b$ use the second formula
in (10) as an extended integer $\widetilde V(z')$ in **all**
arguments of the test, including its low residue. The first
formula remains exact. Majorize primality by
$$
   \Lambda_+(a)=\left(\sum_{j\mid a,\ j\le Z_0}\lambda_j\right)^2,
               \qquad a=z'/b,\quad Z_0=X^\beta .
$$
For clarity use squarefree Selberg weights defined by
$$
   G_0=\sum_{j\le Z_0}\frac{\mu^2(j)}{\varphi(j)},\qquad
   \sum_{\substack{j\le Z_0\\k\mid j}}\frac{\lambda_j}{j}
                =\frac{\mu(k)}{\varphi(k)G_0}
                \qquad(1\le k\le Z_0).
$$
Here $G_0\gg\ln Z_0$ by grouping the harmonic sum by radicals.
Möbius inversion gives $\lambda_1=1$, support on squarefree
indices and, there,
$$
 |\lambda_j|=\frac j{\varphi(j)G_0}
          \sum_{\substack{a\le Z_0/j\\(a,j)=1}}
                       \frac{\mu^2(a)}{\varphi(a)}\le1 .
$$
For the inequality include each such squarefree $a$ times all
divisors of $j$ in $G_0$. The identity
$(j,k)=\sum_{d\mid(j,k)}\varphi(d)$ gives
$\sum_{j,k}\lambda_j\lambda_k/[j,k]=1/G_0$, with $[j,k]$ the
least common multiple. Every actual $p$ exceeds $Z_0$.

The total mass of the majorant, normalized by $N|I|$, is $O(1)$.
Indeed, drop the $w,d,f$ conditions at cost of multiplicity 16.
At fixed $r$ the mean in $t$ of
$\mathbf1_{b\mid z'}\Lambda_+(z'/b)$ is
$1/(bG_0)+O(Z_0^2/|I|)$ by counting multiples, and we sum over
$b\le X^\beta$. Pointwise the majorant summed over all choices
is at most $16\tau_0(z')^3$, where $\tau_0$ is the divisor function.

For $n'\ge(.8+\gamma+\epsilon)m$ the angle from the second
formula of (10) changes by $O(Nh\,2^{-n'})=O(X^{-\epsilon+o(1)})$
as $r$ varies at fixed $t,b$, since $0\le L_b\le b$.
For $\nu<\epsilon/2$ the second word takes at most three values
there. Use the union of the proposed lists at these values,
holding all other formal arguments fixed. This costs a factor
at most three and removes the need to test the terminal word.
Its low residue is still tested using (10).

For (3) subtract the mean of the list indicator over a uniform
first word at every fixed value of its other formal arguments.
For (4) subtract its mean over two independent uniform words.
The subtracted part contributes $O(H2^{-a})$ by the majorant
bound, with $a=s$ or $2s$ respectively. We will bound the
centered part by $\exp(-\Omega(J))$.

## 4. Expanding the records and the words

We first expand the centered test in $\mathcal R$ only, leaving
the row residue, two low residues and the words as formal arguments.
Here are details of the [prime block argument](paired-intact-chirp.md#2-arithmetic-and-records)
needed for an error estimate with the sieve weights.

For a form $Ar+B_0$ remove deterministic levels at each prime.
If $A=0$ or $v_p(B_0)<v_p(A)$ the valuation is fixed. Otherwise
divide out $p^{v_p(A)}$ up to the cap. Each further level $j$
requires one residue modulo $p^j$. At a prime take evaluation
at depth zero and successive differences between evaluations
retaining up to $j$ and $j-1$ further levels of each form.
A difference has norm at most two on bounded tests and vanishes
unless some form hits level $j$. Use $v_p(0)=\infty$.

Group the primes into blocks $2^{u/2}<p\le2^u$, starting at
$u=4J$ and halving down to $1\le u<2$. In each block keep
terms with sum of depths at most $R_0=\lceil C_1J\rceil$.
A positive majorant for that block's error is
$$
 E_u=\sum_{\sum j_p=R_0+1}\ \prod_{p:j_p>0}
           2\mathbf1_{\{\text{some form hits level }j_p\}} .
$$
Indeed expand the primes in order until the first crossing of
the budget. At that prime the tail telescopes to full evaluation
minus evaluation at the remaining depth, supported on a hit
one level beyond that depth. Leave later primes exact. The total
error for the bounded test is dominated by
$E=\prod_u(1+E_u)-1$ by writing each truncated block as full
evaluation minus its error. This majorant is common to all
$b$ and all formal arguments.

In the model of independent uniform prime residues for $r$,
for $1<x<\sqrt2$ we have
$$
 \mathbb E E_u^2\le x^{-2(R_0+1)}
     \prod_{p\ {\rm in\ block}}
       \left(1+O(J)\sum_{\substack{i,j\ge0\\i+j>0}}
                         \frac{x^{i+j}}{p^{\max(i,j)}}\right)
              \le x^{-2(R_0+1)}\exp(O(J)).
$$
The two hits require a hit at the larger depth, and the inner
sum is $O_x(1/p)$. Use the bounded reciprocal prime sum in a
block. Independence across blocks and the triangle inequality
give $\mathbb E E^2\le\exp(-\Omega(J))$ for large fixed $C_1$.

Each product of moduli is at most $\prod_u2^{u(R_0+1)}$
before squaring. The number of depth lists has the same
$\exp(O(J^2))$ bound by encoding each block as up to $R_0+1$
primes with repetition. Difference factors cost $2^{O(J\ln J)}$,
and splitting a term into single residue classes costs at most
its modulus. These bounds persist with changed constants after
squaring. Thus for $T=\exp(C_2J^2)$ with suitable fixed $C_2$,
counting residues on the actual rows transfers the second
moment of $E$ with error $O(T/N)$, uniformly in $t$.
Taking $c$ small, the mean error against the upper weights is
$\exp(-\Omega(J))$ by Cauchy and the pointwise majorant in §3.
In fact $\mathbb E_{t,r}\tau_0(z')^6\le m^{O(1)}$ by unit steps
in $t$ and the Euler product for
$\sum_{a\le4X}\tau_0(a)^6/a$.

The retained terms use single row classes with moduli $\le T$,
and total coefficient norm $\le T$ in supremum over $t,b$ and
the formal arguments. Enumerating every residue for each depth
list makes the index set independent of $t,b$. Centering in
the word or words is preserved by linearity.

Split the row residue modulo $2^s$, and expand the two low
residue indicators by finite Fourier inversion. Also expand
the word intervals on the cyclic groups of orders $2^n$ and
$2^{N_2}$, where
$$
 N_2=\max(n',s)\quad\text{in the lower range of (2)},\qquad
 N_2=s\quad\text{in the terminal range}.
$$
For $n'<s$ a second word specifies one residue modulo $2^{n'}$
and can be lifted to $2^s$. In the terminal case only the low
residue is needed. Each residue indicator has Fourier coefficient
sum in absolute value one. Each interval costs $O(m)$ by the
geometric sum. Enumerating the at most $2^{5s}$ formal choices
first gives total coefficient norm
$$
                            O(T2^{5s}m^2) .                    \tag{11}
$$
A term now has a row class modulo $q\le T2^s$, a bounded weight
depending on $t,b$ after taking out its norm, and phase
$$
                    k_1 V(z)/2^n + k_2\widetilde V(z')/2^{N_2}.
$$

In (3) the zero frequency from the first word cancels exactly,
as its interval length is constant. In (4) the pair of zero
word frequencies cancels. At a nonzero first word frequency
the interval sum vanishes on multiples of $2^s$, so
$v_2(k_1)<s$ even after addition of a multiple of $2^{n-s}$
from the low residue. Here $n\ge2s$. In the remaining terms
of (4) we have $2^{n-s}\mid k_1$ and $v_2(k_2)<s$ by the
same calculation at $n'$. These are the only facts needed
about the frequencies.

## 5. A denominator from the first factorization

Put
$$
 M_0=\max(n,N_2),\qquad
 A_w=k_1 2^{M_0-n}bL_w+k_2 2^{M_0-N_2}wL_b .
$$
By (10) the coefficient of $df$ in the phase is
$A_w/(b2^{M_0})$. We show that, for each term of §4, we can
impose
$$
                v_2(A_w)\le M_0-(.2+\epsilon/2)m              \tag{12}
$$
at cost $X^{-\lambda/2+o(1)}$ in normalized upper weight.

For a surviving joint mode with zero first word frequency,
the first summand is divisible by $2^{M_0-s}$ while the second
has valuation at most
$$
        M_0-n'+s+\epsilon m/10+\beta m+O(1)
                       < M_0-(.2+\epsilon/2)m
$$
by (9) and $0<L_b\le b$. Thus (12) holds automatically.

Otherwise $v_2(k_1)<s$. Use dyadic boxes with scales
$W_0,D_1,D_2$ for $w,d,f$ and $W_0D_1D_2\asymp X$. For
fixed $b$ write $w=u\ell$ with $\ell=P^+(w)>X^\lambda$
simple. Then $L_w=\ell L_u+\varphi(u)$, so $A_w$ is affine
in $\ell$ at fixed $u$ with constant term
$$
                         k_1 2^{M_0-n}b\varphi(u).
$$
Since $\varphi(u)\mid\varphi(w)$, its valuation is at most
$M_0-n+s+\beta m+\epsilon m/10+O(1)$, less than the threshold
in (12) by at least $\epsilon m/4$ for sufficiently small $\nu$.
Failure of (12) requires the slope to have valuation at most
that of this constant. Dividing out the power of two in the
slope puts $\ell$ in at most one residue class modulo a power
of two $\ge X^{\epsilon/4}$. Counting integers in that class
and summing over $u\ll W_0/X^\lambda$ gives at most
$$
                 O(W_0mX^{-\epsilon/4}+W_0X^{-\lambda})
$$
exceptional $w$ for this $b$ and frequency pair.

The condition $b\mid wdf+\Delta$ requires
$(w,b)\le(b,\Delta)\le X^{\lambda/2}$. For each prime $d>b$
the possible $f$ lie in one class modulo $b/(w,b)$, giving
$O(D_2X^{\lambda/2}/b)$ choices. Each $wdf$ fixes $t$ for a
given $r$. Sum over $d,b$ and the boxes, allow the unexpanded
upper weight $\le\tau_0(z')^2=X^{o(1)}$, and divide by
$|I|\asymp X$. The claimed cost follows since
$\lambda<\epsilon/4$. This exception is charged separately
for every frequency using (11). It does not change $\mathcal A$.

## 6. Separating the start and summing the two primes

We give the argument for a single term surviving (12). Fix $b$.
On its row class $r\equiv r_0\bmod q$ let $F(t)$ be the
coefficient weight, of modulus at most one, extended by zero
off $I$. In the sum over $z=wdf$ normalized by $|I|$ the
induced weight is
$$
 \mathcal L(z)=\frac1N
       \sum_{\substack{N\le r<2N\\r\equiv r_0\bmod q}}
                      F(z-c_z-d_0r).
$$
Take $c,\nu$ small enough that $q\le X^{.01}$. Put $M=d_0q$
and $\tau=d_0N/X=X^{-.2+\gamma+o(1)}$. We have
$|\mathcal L(z)|\ll1/q$ and
$|\mathcal L(z+M)-\mathcal L(z)|\le2/N$ by sliding one step
in the row class.

For each residue modulo $M$ interpolate linearly in
$\log(z/X)$ between successive positive inputs near $[X,4X]$.
The interpolants vanish near the endpoints by the scan margins.
Extend them periodically on $[0,\ln4]$. Their derivatives are
$O(1/(q\tau))$ almost everywhere, since the log spacing is
$\asymp M/X$. For $g\mid M$, index the classes $ga\bmod M$
by the units $a$ modulo $M/g$. Expand on that unit group and
the log circle. Parseval for the function and its derivative
gives the coefficients $c_{\psi,j}$ the bounds
$$
 \begin{aligned}
 \sum_{\psi,j}(1+\tau^2j^2)|c_{\psi,j}|^2&\ll q^{-2},\\
 \sum_{\psi,j}|c_{\psi,j}|&\ll q^{-1}\sqrt{M/(g\tau)}
                                      \le X^{.1+o(1)} .
 \end{aligned}                                                  \tag{13}
$$
The second follows by Cauchy. Absolute convergence recovers
the continuous interpolants at every sampled point.

Split according to the gcd of $w$ with $M$, then of $d$ with
the remaining modulus, then of $f$ with what remains. Their
product is $g=(wdf,M)$. After removing these respective gcds
all three factors are units modulo $M/g$. Thus $\psi(wdf/g)$
and the imaginary powers of $wdf$ from (13) separate into
bounded one-variable weights. All gcd choices cost $X^{o(1)}$
by the divisor bound. This pays the cost of separating $t$
only once for the two varying primes.

Expand $\Lambda_+$ and fix its indices $j,k$. We require
$b[j,k]\mid wdf+\Delta$. At fixed $w$, splitting $d$ by its
residue modulo $b[j,k]\le X^{3\beta}$ separates this condition.
Together with the choices of $b,j,k$ this costs at most
$X^{6\beta}$. On the dyadic boxes of §5 restrict $X\le wdf\le4X$
so that the periodic interpolation is used only on its original
interval. At fixed $w$ each endpoint is an integer comparison of
a function of $d$ with $f$. For quantities of size polynomial
in $X$ such a comparison separates at cost $O(m)$ by expanding
the indicator of a half interval on a sufficiently large cyclic
group at their difference. All remaining restrictions in
(7), (9) and (12) are conditions on $w$ alone or separate
conditions on $d,f$ at fixed $w,b$.

By (12) the reduced denominator $Q$ of $A_w/(b2^{M_0})$ obeys
$$
             X^{.2+\epsilon/2-o(1)}\le Q
                         \le X^{.3-\epsilon+\beta+o(1)} .
$$
The other terms of the phase (10) separate at fixed $w,b$.
For coprime $a,Q$ and bounded weights $|\alpha_d|,|\xi_f|\le1$
on the two dyadic intervals, including primality restrictions,
$$
 \frac{\left|\sum_{d,f}\alpha_d\xi_f e(adf/Q)\right|^2}
             {(D_1D_2)^2}
 \ll \frac1{D_1}+
       (D_1^{-1}+Q^{-1})(1+Qm/D_2)
 \le X^{-.2-\epsilon/2+o(1)} .                                \tag{14}
$$
Indeed apply Cauchy in $f$ and sum the unrestricted geometric
progression in $f$ on expanding the square. For each complete
block of $Q$ differences of $d$ the bounds
$\min(O(D_2),O(1/\|a(d-d')/Q\|))$ sum to $O(D_2+Qm)$, using
distance to the nearest integer and the trivial bound at zero.
The last inequality uses $D_1,D_2\gg X^{.25-3\delta}$ and
$D_1D_2\gg X^{.5-5\delta}$.

Sum trivially over $w$. The box volume $W_0D_1D_2\asymp X$
cancels against $|I|$, and the number of boxes is $X^{o(1)}$.
Combining (11)–(14), the centered contribution in §3 is bounded
in modulus by
$$
       \exp(-\Omega(J))+
       T2^{5s}X^{o(1)}
               \left(X^{-\lambda/2}+X^{-\epsilon/4+6\beta}\right).
$$
The constants in $T=\exp(C_2J^2)$ were fixed before $c,\nu$.
Choose these last two constants small enough that
$\log_X T<\lambda/8$ and $5\nu<\lambda/8$. This proves (3)
and (4).

## 7. Conditional entropy and the first harmonic

Work first under conditioning on $\mathcal A$. Write $a=s$
or $2s$, and let $p_{\mathcal H}(x)$ be the conditional mass
of a word $x$ given the corresponding data $\mathcal H$ of
(3) or (4). For $0\le u\le a$ the words of mass $>2^{u-a}$
form a list of size at most $2^{a-u}$. Thus for the sampled
word $T_0$,
$$
 \Pr\{\log_2(2^a p_{\mathcal H}(T_0))>u\mid\mathcal A\}
             \le p_0^{-1}\big(C_*2^{-u}+\exp(-\Omega(J))\big).
$$
Integration up to $a$ bounds the expectation of the positive
part by $O(1)$, proving the entropy assertions.

Given $\mathcal F$, the second angle $V(z')/2^{n'}$ modulo
one is known to $2^{-s}$, or exactly if $n'\le s$. Thus for
any center depending on $\mathcal F$, a hit by $W$ in an arc
of radius $\rho$ puts $B$ in a list of at most
$2\rho\,2^s+O(1)$ words, for either choice of signs. Choose
$\rho>0$ fixed and small enough in (3) that at least $p_0/2$
of the original sample lies in $\mathcal A$ and misses the arc.
To bound any projection of $F(\mathcal F)e(W)$ use the center
aligning that product with the projection direction. Off the
arc its projection is at most $\cos(2\pi\rho)$ for $\rho<1/4$,
also if $F=0$. This proves (5) over the full sample.

For (6) take the records at the two addresses, the first $20J$
slots of all remote columns, and slots $m-J$ through $m+20J$
of these columns, increasing the fixed $C_0$ as needed.
A record gives $V_{\le D}(y)$ exactly, since it determines
$a\mid y$ for $a\le D$ and each test $p\nmid y/a$ for
$p\le P$. The two selected low terms are subtracted once when
writing $Z-W$. All unrecorded low terms together have size
$O(D^2 2^{-20J})$ by $\sum_{a\le D}\varphi(a)\le D^2$.
The entire local arm is known from $t$.

The omitted turn has the precise sign
$$
 U=-\big(D_\infty-D_L\big)(t+d_0r)
                    +\big(D_\infty-D_m\big)(t+ih).
$$
Since $L\ge m-J$ eventually, the same records determine it
to error $O(2^{-2J})$. Indeed, use (1) through slot $m+20J$,
truncate the product for $\varphi(y)/y$ at $D^4$, and drop
$d_0r$ only in the prefactor $y$ multiplying
$F_P(y)-\varphi(y)/y$. There are $O(m)$ prime factors per
recorded input. The total error, including the infinite tail
bounded using $V(y)\le y$, is
$$
           O\left(2^J(Nh/X+mD^{-4})+2^{-20J}\right)
                                             =O(2^{-2J}).
$$
This approximation also covers any subset of terminal slots
$m-J\le j\le L$ restored in the remote list, by subtracting
the corresponding recorded low terms.

In particular $Z-W$ and $Z-U-W$ are known from the data to
$O(2^{-2J})$. Absorb their approximations in the multiplier
in (5). For either $Y$ of (6) this gives the stronger bound
$$
    \alpha(Y):=\sup_{|F(\mathcal F)|\le1}|\mathbb E F(\mathcal F)e(Y)|
              =\mathbb E\left|\mathbb E(e(Y)\mid\mathcal F)\right|
              \le1-\eta_1 .                                   \tag{15}
$$
Choosing just a rotation for each $t$ proves (6).

One may also restore all four remote columns at the initial
slots $j\le(2-\xi)\ln m$ for fixed $0<\xi<1$. By the
[fourth moment estimate](paired-intact-affine.md#8-simultaneous-restorations-at-the-ends),
at fixed $r$ each such input has $2^j\mid\varphi(y)$ except
on a fraction $O_\xi((\ln m)^{-2})$ of the consecutive starts.
Summing over these inputs costs $o(1)$. On the remaining
sample (1) determines each such angle modulo one from the data.
Indeed the primes in $F_P(y)$ are known, and changing $r$ by
$2^s$ changes $yF_P(y)$ by a multiple of $2^s$ since $\Pi\mid d_0$.
Omit from the restoration any address already counted in $W$.
Thus (15) still holds with a possibly smaller fixed $\eta_1$.
Only the first harmonic assertion here needs this exceptional
set. The entropy consequences below use the original $Z$.

## 8. What the uncut trial must supply

With the signs in (1) the exact complementary turn is
$$
 C=A-Z=
   \sum_{\substack{u_0,v_0\in\{0,1\},\ 1\le j\le L\\
             (u_0,v_0,j)\notin\{(u,v,n),(u',v',n')\}}}
    (-1)^{u_0+v_0}2^{-j}V_{>D}(y_{u_0v_0j}).
$$
Thus $e(C)$ is the actual factor from all the remaining
remote upper divisors. It is the same for both references.
The two uncut products are
$$
                  e(A)=e(Z)e(C),\qquad
                  e(A^\infty)=e(Z-U)e(C).                     \tag{16}
$$
In particular for either $T_1=A$ or $T_1=A^\infty$,
$$
                 \alpha(T_1)^2+\alpha(C)^2\le2-\eta_1 .       \tag{17}
$$
To see this choose unit multipliers on $\mathcal F$ attaining
the two suprema. The resulting unit vectors in $L^2$ have
inner product of modulus at most $1-\eta_1$ by (15)–(16).
The sum of their squared projections onto the constants is
bounded by the largest eigenvalue of their Gram matrix,
proving (17). More directly every proposed compensating
factor $|F(\mathcal F)|\le1$ satisfies
$$
   1-\Re\mathbb E e(A-U)+\mathbb E|e(C)-F(\mathcal F)|
                                      \ge\eta_1,               \tag{18}
$$
by replacing $e(C)$ in (16) and using (15).

There are corresponding entropy bounds on $\mathcal A$.
Write $H_{\mathcal A}(T)=H(T\mid\mathcal F,\mathcal A)$.
From $[W]_s$ and the data one can recover $B$ up to a bounded
number of possibilities by the arc calculation in §7. Therefore
$H_{\mathcal A}([W]_s)\ge s-O(1)$. For either $T_1$ as above,
$$
 \begin{aligned}
 H_{\mathcal A}([T_1]_s)+H_{\mathcal A}([T_1-W]_s)&\ge s-O(1),\\
 H_{\mathcal A}([T_1]_J)+H_{\mathcal A}([C]_J)&\ge J-O(1).
 \end{aligned}                                                 \tag{19}
$$
For the first line the two words determine $[W]_s$ up to a
bounded carry. For the second, passing to the first $J$ bits
costs at most $s-J$ bits, and $T_1-C-W$ is known to
$O(2^{-2J})$ by §7. This gives the same bounded ambiguity.

If $S=\sum_{a\ge1}2^{-a}\varphi(a)$ is rational, the complete
angle $A^\infty$ is integral at every sufficiently large scale.
Indeed the affine and indicator parts of (1) cancel in this
comparison since $\Pi\mid h$. Dropping integer prefixes gives
$$
 A^\infty\equiv
  -(2^{t+d_0r}-2^{t+ih})(2^h-1)(2^G-1)S\pmod1 .
$$
The allowed $G$ are eventually multiples of the order of two
modulo the odd part of the fixed denominator, by the
[gap condition](paired-one.md#1-the-test). The start powers
absorb its two-part. In this case the compensating factor is
exactly $e(C)=e(U-Z)$, so (15) gives $\alpha(C)\le1-\eta_1$.
Moreover (19) forces
$$
     H_{\mathcal A}([A^\infty-W]_s)\ge s-O(1),\qquad
     H_{\mathcal A}([C]_J)\ge J-O(1).
$$
These are requirements on the true remaining terms under exact
agreement. The bounds allow those terms to compensate, leaving
the uncut first harmonic unresolved.
