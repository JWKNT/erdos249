# A sharp interval length in the common-scalar model

The [local signed comparison](paired-intact-local-gain.md) seeks
a single start where both signed gains dominate a fixed positive
multiple of the first reference discrepancy $H_0$. It also
includes two other nonnegative terms for each reference.
For an allowed exceptional proportion $0<\eta<1$ of step primes,
its leading length constant is $4-2\eta$. We show that this
constant is necessary in the model with a free common scalar,
even for the $H_0$ term alone. The same example works with a single
irrational scalar on unbounded scales.

The construction keeps all omitted turns at their true values.
Every complete discrepancy uses the same scalar at every step,
start and row, as in [Signed Mean §9](paired-intact-signed-mean.md#9-a-limitation-even-with-a-common-scalar-across-all-steps).
The resulting finite turns need not be those of the actual
proper-divisor lists. Thus the lower bound concerns the model.
A shorter interval for the original statistic would require
an additional property of the arithmetic data.

## 1. Definitions and statement

Use an integer scale $X$, the legal strict gap $G$ and the scan
of consecutive physical starts of [the signed comparison](paired-intact-signed-mean.md#1-statement).
Put
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad n_*=\log^*_2m,\qquad
 h_0=2\prod_{q\le m/10}q,\\
 M=m^3,\qquad N=\lfloor X^{.8}\rfloor,\qquad T=NMh_0 .
 \end{gathered}
$$
The product is over primes, and $n_*$ is the least number of
iterations of $\log_2$ that bring $m$ down to at most one.
A legal step prime is $p\in[M,2M]$ with $p\nmid G+j$ for
$|j|\le3m$. Write $h=ph_0$, take $r$ uniform on the integers
$N\le r<2N$ and let $i=0,1$ index the two references.
Write $e(x)=\exp(2\pi\mathrm i x)$ and $\|x\|$ for distance
to the nearest integer.

Keep the true omitted turns $U_{r,i}(t)$ of Signed Mean. The
only estimate needed about them is
$$
              \Im\mathbb E_r e(U_{r,i}(t))=o(1)                \tag{1}
$$
uniformly in the gap, prime, start and reference. Indeed their
complex mean tends to the real number
$\rho=\exp(-1/(8\ln2))$ by
[the omission law and the reference bound](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation).

With a real scalar $S_*$ define, modulo one,
$$
 \begin{aligned}
 \alpha&=-(2^G-1)S_*,\\
 Y_{r,i}(t)&=2^t(2^h-1)(2^{2rh}-2^{ih})\alpha,\qquad
 A_{r,i}(t)=U_{r,i}(t)+Y_{r,i}(t).
 \end{aligned}
$$
These are the complete and finite turns in the model.
For $S_*=\sum_{n\ge1}2^{-n}\varphi(n)$ they give the original
turns by [the complete identity](paired-disjoint.md#2-disjointness-and-exact-cancellation).
Use the original equal row weights and frequency one throughout,
$$
 \begin{aligned}
  H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|,\\
  g_{i,p}(t)&=\mathbb E_r\big[\cos(2\pi U_{r,i}(t))
                                   -\cos(2\pi A_{r,i}(t))\big].
 \end{aligned}
$$

**Theorem.** Fix $0<\eta<1$. At each sufficiently large scale
and for every legal gap there are a scalar $S_*$ and an interval
$I$ of consecutive starts in the scan, of length
$$
                  |I|=(4-2\eta+o(1))\,T\log^*_2m ,             \tag{2}
$$
such that for **more than an $\eta$ proportion** of all legal
step primes, uniformly at **every** $t\in I$,
$$
      \boxed{\quad H_0(t)>0,\qquad
                  \min_{i=0,1}|g_{i,p}(t)|=o(H_0(t)).\quad}   \tag{3}
$$
For any prescribed legal gap at each of unbounded scales, a
single irrational $S_*$ suffices along a subsequence.

Consequently for any fixed $\epsilon>0$ with $4-2\eta-\epsilon>0$
one may take a subinterval of length
$\lceil(4-2\eta-\epsilon)T\log^*_2m\rceil$ on which no uniform
positive coefficient on $H_0$ works for those primes. The
absolute values in (3) also rule out a lower bound using
the magnitude of each signed gain.

## 2. Periods for successive intervals of indices

Let $\mathcal P$ be the legal primes. Take $p_\bullet$ to be
the smallest of its $\lfloor\eta|\mathcal P|\rfloor+1$ largest
members. The prime number theorem gives
$$
                     p_\bullet/M=2-\eta+o(1).
$$
Indeed the product of the $6m+1$ nonzero integers $G+j$ has
logarithm $O(m^2)$, so only $O(m^2/\ln m)$ primes in the band
are excluded. In what follows take all $p\in\mathcal P$ with
$p\ge p_\bullet$.

The smallest shift to a remote row is $2Np_\bullet h_0$.
We divide the spatial coordinate into intervals slightly shorter
than this shift. The integer length in units of $Mh_0$ will be
$$
                d=\lfloor 2Np_\bullet/M\rfloor-4.
$$
Every remote row will use a later interval, where the period
of the prescribed increments is exponentially larger.

Put $a_0=1$, $a_{j+1}=2^{a_j}$, $J_*=\lceil\sqrt{n_*}\rceil$
and $L_*=n_*-2-J_*$. Choose odd primes by Bertrand's postulate,
starting with $n_*<R<2n_*$ and $3R<K_0<6R$. Write
$$
        P_\ell=5R K_\ell,\qquad
        2^{2P_\ell}<K_{\ell+1}<2^{2P_\ell+1}
                               \quad (0\le\ell<L_*).
$$
Induction gives
$$
      P_\ell\le a_{J_*+\ell}/4,\qquad
      P_{L_*}\le a_{n_*-2}/4\le\log_2 m .
$$
In fact $a_{J_*}$ eventually dominates every fixed power of
$n_*$, and $5R\,2^{1+a_j/2}<a_{j+1}/4$ for $j\ge J_*$.
The last bound uses $m>a_{n_*-1}$. Thus $5,R,K_\ell$ are
distinct primes below $m/10$ and $P_\ell\mid h_0$ for every
$\ell$.

Choose a positive integer $J$ with
$$
          I=[JMh_0,(J+L_*d-3)Mh_0)
$$
inside the scan, always taking integer starts. This is possible
since $T=X^{.8+.1/\ln2+o(1)}$ and the scan has length comparable
to $X$. The length is as in (2), since $L_*/n_*\to1$ and
$d/N\to4-2\eta$. For integers $n\ge1$ set
$$
 \ell(n)=\min\{L_*,\max(0,\lfloor(n-J-1)/d\rfloor)\}.
$$
The levels $0,\ldots,L_*-1$ each contain $d$ successive indices
starting with $n=J+1$. We extend level zero to the left and
level $L_*$ indefinitely to the right.

## 3. One scalar and both reference edges

At each spatial index $nM$ add an integer increment on a
single residue class of ordinary times modulo $P_{\ell(n)}$.
Specifically take
$$
 \begin{aligned}
 c(j,\tau)&=\#\{n\ge1:nM\le j,\
                  \tau\equiv -Rn\pmod {P_{\ell(n)}}\},\\
 \alpha&=\sum_{j\ge0}\sum_{0\le\tau<h_0}
                    2^{-jh_0-\tau-1}c(j,\tau).
 \end{aligned}                                              \tag{4}
$$
The series converges absolutely since $c(j,\tau)\le j/M$.
The coefficients can exceed one. Their integrality ensures
that the prefixes disappear modulo one. Choose any $S_*$
with $-(2^G-1)S_*\equiv\alpha\pmod1$.

For $t=jh_0+\tau$, $0\le\tau<h_0$, put
$q_a=\lfloor(\tau+a)/h_0\rfloor$. The following is a nonnegative
real representative of $2^t(2^h-1)\alpha$ modulo one,
$$
 X_p(t)=\sum_{a\ge0}2^{-a-1}
       \#\{n\ge1:j+q_a<nM\le j+q_a+p,\
                    \tau+a\equiv-Rn\pmod {P_{\ell(n)}}\}.       \tag{5}
$$
Indeed at offset $a$ the two translated tails in (4)
subtract the counts through $j+q_a$ from those through
$j+q_a+p$. The reduced time index $\tau+a-q_a h_0$ can
be replaced by $\tau+a$ since every period divides $h_0$.
Each count is at most one. Distinct candidates have index
difference at most two, while the congruences force them
equal modulo five. We have exactly
$$
        Y_{r,i}(t)\equiv X_p(t+2rh)-X_p(t+ih)\pmod1.          \tag{6}
$$

Fix $t\in I$ and $p\ge p_\bullet$ in $\mathcal P$.
Use $n_0=\lfloor(j+p)/M\rfloor$ and $\ell=\ell(n_0)$.
We have $J+1\le n_0\le J+L_*d$ and $\ell<L_*$. In fact
$$
       X_p(t)\ge 2^{-P_\ell},\qquad
       X_p(t),X_p(t+h)\le \tfrac12+O(2^{-R}).                 \tag{7}
$$
For the lower bound $j+1<n_0M\le j+p$ since $p-M>1$.
The congruence at $n_0$ has a solution $0\le a<P_\ell$,
where $q_a\le1$. For the upper bounds any occupied
$a$ in either edge belongs to the single residue
$-\tau\bmod R$, and the terms have geometric weights.
At $a<R$ the two edges cannot both have a hit. Indeed the
only possible $a$ is the same for both, and the two disjoint
spatial intervals at that $a$ have union of length $2p\le4M$.
Distinct candidate indices differ by less than five, whereas
both congruences would require them equal modulo five.
Consequently if $X_p(t)>2^{-R/2}$ then
$$
                      X_p(t+h)\le2^{-R}.                     \tag{8}
$$

## 4. The remote rows

We have uniformly
$$
           \mathbb E_r X_p(t+2rh)
                 \ll K_{\ell+1}^{-1}+N^{-1}=o(X_p(t)).        \tag{9}
$$
At a fixed $a$ in (5), the least possible remote $n$ has
$nM>j+2Np$, so $n-n_0>d$ by
$(2Np-p)/M\ge 2Np_\bullet/M-2>d$. Every such index uses at least
level $\ell+1$. As $r$ varies, the union of the candidate
indices lies in a single interval of length at most $5N$
in $n$, meeting only a bounded number of constant-level
pieces, uniformly even for large $q_a$. On each piece the
congruence is either impossible or restricts $n$ to one
class modulo $5K_{\ell(n)}$. Each candidate $n$ can occur
for at most one row since $2p>p$. Thus the total count
over all rows is $O(N/K_{\ell+1}+1)$, proving the first
estimate on summing the weights. The relative estimate
follows from (7), $K_{\ell+1}>2^{2P_\ell}$ and
$2^{P_\ell}\le m$.

## 5. The signed gains

Write $x=X_p(t)$, $x'=X_p(t+h)$. By (6), (7), (9) and
the triangle inequality,
$$
                 H_0(t)\ge \|x\|-\mathbb E_r X_p(t+2rh)
                                      \ge (1-o(1))x>0 .
$$
Here $\|x\|\ge(1-o(1))x$ even if $x$ slightly exceeds
$1/2$, by (7).

If $x\le 2^{-R/2}$ use reference zero. The omitted
complex mean has imaginary part $o(1)$ uniformly by (1).
Removing the remote perturbation in the finite mean costs
at most $2\pi\mathbb E_r X_p(t+2rh)$.
The remaining comparison is with the omitted mean rotated
by $e(-x)$. Indeed, writing $Z=\mathbb E_r e(U_{r,0}(t))$,
we have
$$
     |\Re(Z(1-e(-x)))|\le2\pi^2 x^2+2\pi x|\Im Z|=o(x).
$$
If $x>2^{-R/2}$ use reference one and (8) to get
$$
              |g_{1,p}|\le2\pi(x'+\mathbb E_r X_p(t+2rh))
                                       =o(x).
$$
These estimates prove (3) uniformly. They require no
independence between the omitted turns and the constructed
phases.

For each scale the inequalities with a slightly increased
error factor hold on a nonempty open set of $\alpha$ by
continuity and finiteness. Starting with any open interval
of $S_*$, choose a sufficiently large scale with a prescribed
legal gap. Since $G\ge m^{1.08}$, the image under
$S_*\mapsto -(2^G-1)S_*\bmod1$ contains the entire circle.
One can successively take nested nondegenerate closed
subintervals preserving the assertions, excluding the next
rational each time. This gives a single irrational $S_*$
for unbounded scales.


## 6. A fixed proposed gain coefficient

For a fixed $c>0$ one can narrow the length loss to
$O_{\eta,c}(T)$. More precisely, one can arrange
$$
 \begin{gathered}
     |I|=(4-2\eta)T\log^*_2m+O_{\eta,c}(T),\\
     H_0(t)>0,\qquad \min_i|g_{i,p}(t)|<cH_0(t)
 \end{gathered}
$$
at every start for the same number of primes as above.

Indeed the [quantitative prime number theorem used in the step count](paired-intact-steps-primes.md#1-the-variable-prime-and-its-active-divisors)
gives $p_\bullet/M=2-\eta+O(1/\ln M)$.
To see this, the number of primes from $M$ to $uM$ is
$(u-1)M/\ln M+O(M/\ln^2 M)$ uniformly for $1\le u\le2$,
and the exclusions fit in the same error term.

Choose $R$ to be a sufficiently large fixed prime and
$J_*$ a sufficiently large fixed integer depending on $R$.
All period inequalities in §2 still hold, so
$L_*=n_*-O_c(1)$. This gives the stated interval length
since $n_*=o(\ln M)$. The error ratio in (9) is at most
$O(2^{-P_0}+m/N)$, with $P_0=5RK_0$. Thus (7) still gives
$H_0\ge x/2$, and the two cases in §5 give
$$
        \frac{\min_i |g_{i,p}|}{H_0}
                 \ll 2^{-R/2}+2^{-P_0}+m/N+
                             |\Im\mathbb E_r e(U_{r,0})|.
$$
The constants here are independent of $R$. Choose it first
and then apply (1) at large scales.
