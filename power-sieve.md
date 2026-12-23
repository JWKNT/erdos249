# Shrinking windows at several powers of one prime base

Use $a_n=\varphi(n)/2$, $s_n=\sum_{i\ge1}2^{-i}a_{n+i}$,
$V_n=2s_n/n$ and $A_d(n)=\sum_{i=0}^{d-1}2^i a_{n-i}\bmod2^d$.
In [the two pairs at prime powers](prime-power-units.md) we
now vary the base, keeping the exponents fixed. We can treat
several exponents at once, including both even and odd exponents.

**Theorem.** Fix any nonempty finite set $\mathcal J$ of positive
integers and any $\eta>0$. There is a $\kappa>0$ such that for
all sufficiently large $X$, with $d=\lfloor\kappa\sqrt{\ln X}\rfloor$,
the following holds. For each $y\bmod 2^d$ and any list of
$2|\mathcal J|$ signs, at least $X^{1-\eta}$ primes
$b\in[2.45X,2.65X]$ have $(b-1)/2\equiv y\bmod2^d$ and satisfy
the following simultaneously at every $n=b^j$, $j\in\mathcal J$:
$$
 \begin{gathered}
 A_d(n-1)=A_d(2n-1)=0,\qquad
 A_d(n)=A_d(2n)=(1+2y)^{j-1}y\bmod 2^d,\\
 0<\pm(3s_n-2s_{n-1})<n2^{-d},\qquad
 0<\pm(s_{2n}-s_{2n-1})<n2^{-d}.
 \end{gathered}                                                   \tag{1}
$$
The signs can be chosen independently at every exponent.

At any one exponent the resulting label can be prescribed arbitrarily.
Indeed $y\mapsto y(1+2y)^{j-1}$ is the identity modulo two and has
odd derivative, so it lifts bijectively at every step. For
$y=2^{m-1}$ with $1\le m\le d$ both tests have an exact midpoint
modulo $2^m$ at **all** these exponents. Each test admits
$\gg n/\ln n$ legal depths with odd current pairing as in
[the prime power construction](prime-power-units.md).
For fixed $j$ the relative tolerance is $\exp(-\Omega_j(\sqrt{\ln n}))$
with the other parameters fixed. The absolute tolerance still grows.

By a diagonal choice one may take $\mathcal J=\{1,\ldots,H(X)\}$
for some $H(X)\to\infty$, with $d=(\ln X)^{1/2-o(1)}$ and
$X^{1-o(1)}$ primes. Indeed apply the theorem with
$\eta=1/H$ at each fixed $H$, increasing its starting scale
until $d\ge(\ln X)^{1/2-1/H}$. This gives no explicit growth
rate for $H$.

## 1. Auxiliary primes carrying polynomial roots

We need a supply of primes $r$ for which $cb^j=i\bmod r$ is
solvable, $c=1,2$, $1\le i\le d$, including even $j$.
For any fixed $B>0$ there is $C=C(\mathcal J,B)$ such that at
least $2^{Bd}$ primes $r\le 2^{Cd}$ satisfy
$$
         r\equiv1\bmod2^{d+1},\qquad
         c z^j\equiv i\bmod r \quad\text{for some unit } z.       \tag{2}
$$

Here is the precise input for this claim. Take
$K=\mathbb Q(\theta)$ with $\theta^j=i c^{j-1}$.
Its degree $a$ is at most $j$ and its absolute discriminant
$D_K$ is at most $(2d)^{O_{\mathcal J}(1)}$. Indeed the integral
generator has conjugates of size at most $2d$, so use its
polynomial discriminant. A degree-one prime ideal above $r>2d$
gives the root $z=\theta/c$ in $\mathbb F_r$.
On ideals coprime to two take the kernel $H$ of the norm
modulo $2^{d+1}$. It is a congruence class group modulo
$2^{d+1}\mathcal O_K$, since totally positive principal
generators congruent to one have norm congruent to one.
Its index is at most $2^d$.

Apply [Thorner and Zaman, Theorem 3.1](https://msp.org/ant/2017/11-5/ant-v11-n5-p04-s.pdf#page=16)
to the identity class. In their notation the maximum conductor
norm $\mathcal Q$ is at most $2^{a(d+1)}$ and the norm of
$\mathfrak m$ is at most $2^a$. Also $\mathcal Q$ tends to
infinity uniformly. Otherwise every finite character conductor
would divide $2^k\mathcal O_K$ for some bounded $k$. All
characters would then be trivial on the principal ideal
$(5^{2^k})$, whereas its norm has
$v_2(5^{a2^k}-1)=2+k+v_2(a)<d+1$ for large $d$.
Thus the largeness condition holds. For $x=2^{Cd}$ with $C$
sufficiently large, their size requirement (3-1) holds and
the lower bound on degree-one prime ideals is
$$
                \gg \frac{x}{2^d(\ln x)(D_K\mathcal Q a^a)^5}.
$$
Each rational prime accounts for at most $a$ ideals. Increasing
$C$ proves (2). The same reasoning for any fixed nonzero signed
integer in place of $i c^{j-1}$, using a sufficiently large
**fixed** $d$ and then letting $x$ grow, also gives a set of
primes $r\equiv1\bmod 8$ with divergent reciprocal sum at which
that integer has a $j$-th root. Indeed there are $\gg x/\ln x$ such primes up
to $x$ by the same estimate.

## 2. Prescribing the labels at prime bases

Set $h=|\mathcal J|$, $a_0=2h+5$, $B=10a_0$, $Q=X^{1/100}$.
Use the smooth prime average
$$
 \mathcal P(F)=X^{-1}\sum_{b\ {\rm prime}}(\ln b)w(b/X)F(b)
$$
for a nonnegative nonzero smooth $w$ supported inside
$(2.45,2.65)$. For each $j\in\mathcal J$, $c=1,2$,
$1\le i\le d$, use (2) with $4B$ in place of $B$ to select
a distinct prime $r_{j,c,i}$ larger than $2^{3Bd}$ such that
$$
      \sum_{\substack{\chi\ \mathrm{primitive}\\
                  f_\chi\le Q,\ r_{j,c,i}\mid f_\chi}}
                    |\mathcal P(\chi)|\le 2^{-Bd},
$$
where $f_\chi$ is its conductor. This is possible since the
[primitive summability estimate](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
excludes only $O(2^{Bd}\ln X)$ primes by this last condition.
Choose a root in (2) at each selected prime and require $b$ to
equal that root there. Also require $b\equiv1+2y\bmod2^{d+1}$.
This gives a single unit class modulo
$$
           D=2^{d+1}\prod_{j,c,i}r_{j,c,i},\qquad
           \ln D=O_{\mathcal J}(d^2).
$$
Choose $\kappa$ small enough that $D\le X^{\min(\eta/3,1/400)}$.
Each $a_{cb^j-i}$ is divisible by $2^d$. As
$a_{b^j}=a_{2b^j}=b^{j-1}(b-1)/2$, the label assertions follow.

Write $I$ for $\varphi(D)$ times the class indicator.
By [the conditional progression argument](gap-two-labels.md#2-the-conditional-law-is-unchanged-in-the-limit)
we have $\mathcal P(I)\to\int w$, and under the probability
$\mathbb E_X F=\mathcal P(IF)/\mathcal P(I)$ any fixed list
of odd prime residues converges to independent uniform units,
uniformly in $y$. Indeed the characters meeting the auxiliary
primes cost $O(hd2^{-Bd})$ in the expansion. For the remaining
moduli, a power of two times a fixed integer, the same prime
number theorem applies since every possible primitive real
conductor divides eight times that fixed integer.

## 3. The vector and its independent model

Use independent uniform units $U_r$ at every prime $r$, including
$U_2=1$. Form the vectors of dimension $2h$
$$
 \begin{aligned}
 F_{j,c,i}&=\prod_{r:\ cU_r^j=-i\bmod r}(1-1/r),&
 Z_{j,c}&=\sum_{i\ge1}2^{-i}F_{j,c,i},&
 V_{j,c}(b)&=V_{cb^j}.
 \end{aligned}
$$
For each odd $r$ the hit probability at any shift is at most
$j/(r-1)$ by the polynomial root bound. Thus the products are
positive almost surely and the expected error from omitting
primes above $Y$ is $O_{\mathcal J}(1/Y)$ per term.
On the prime sample a deterministic truncation at $N$ shifts
and primes through $Y$ incurs error
$$
             O_{\mathcal J}(X^{-1}+2^{-N}+(\ln X)/Y)             \tag{3}
$$
for $N=O_{\mathcal J}(\ln X)$, by counting factors of $cb^j+i$
and replacing $(cb^j+i)/(cb^j)$ by one. For any $2\le Y\le X^{1/200}$
we use the stronger **mean** error
$$
 O_{\mathcal J}(X^{-1}+2^{-N}+1/Y+d2^{-3Bd}
                                  +(\ln X)X^{-1/200}).
$$
Indeed at odd primes $r\le X^{1/200}$ coprime to $D$, each
reduced class has probability $O(1/(r-1))$ by primitive
summability since $rD\le Q$. Count the auxiliary primes and the
larger factors directly. This proves weak convergence of $V$
to $Z$ by truncation.

We prove the joint bound, with $e(x)=\exp(2\pi i x)$,
$$
   |\mathbb E_X e(\xi\cdot V)|\ll_{\mathcal J}(1+t)^{-a_0},
       \qquad t=\|\xi\|_\infty\le 2^{2d}.                       \tag{4}
$$
The same estimate holds for $Z$ at all frequencies and uniformly
under the following changes, with constants also depending on
the fixed list of products and the bound on the reciprocal sum.

* Multiply any fixed finite list of its Euler products by
  constants in $[0,1]$.
* Prescribe any unit residues at primes $r\equiv1\bmod8$ of
  bounded total reciprocal sum. These will be disjoint from
  the primes used for cancellation.

For $t$ sufficiently large truncate at
$N=\lceil B\log_2 t\rceil$, $Y=t^B$, retaining prescribed
factors exactly in the model. The phase error in mean is
$O_{\mathcal J}(t^{-a_0-2})$ by the mean bounds above.
Each odd prime has $O_{\mathcal J}(N)$ possible hit residues
for the entire vector. Use [the record comparison](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
with length parameter $2N\sum_{j\in\mathcal J}j$, omitting the
prime two. The primes through $Y\le 2^{2Bd}$ are coprime to
$D$ except for two. For sufficiently small $\kappa$,
$D\exp(O_{\mathcal J}(N\ln Y))\le Q$. Multiplication by
$I$ preserves the maximum Fourier coefficient, so as in
[the conditional comparison](gap-two-labels.md#3-a-growing-frequency-range)
we need only bound the truncated model expectation twisted by
a character of conductor $f$ with $\ln f=O_{\mathcal J}((\ln t)^2)$.
For the limiting model take the trivial character.

## 4. Marking primes with a controlled number of roots

Choose $(j,c)$ with $|\xi_{j,c}|=t$.
Put $M=8\prod_{j'\in\mathcal J}j'$. The marking band consists of
$$
                t^\alpha<r\le t^{1/2},\qquad r=-1\bmod M,
$$
excluding the primes dividing $f$. The small fixed $\alpha>0$
will be chosen below. At each such prime the $j$-th power map
on units has kernel of size $g=\gcd(j,2)$, because
$\gcd(j,r-1)=g$. Its image is every unit for odd $j$, and the
squares for even $j$. Thus at a shift $i\le N$ the number of
hits is $g$ or zero.

Use as eligible shifts the squarefree integers
$3\le i\le (\log_2 t)/4$ coprime to $M$, omitting any fixed
initial range. Their number is $\gg_{\mathcal J}\ln t$ by
inclusion-exclusion using $\mathbf1_{\rm squarefree}(i)
=\sum_{k^2\mid i}\mu(k)$. For even $j$, each eligible shift
has a hit precisely at the primes of the band satisfying
$$
                       \left(\frac{-ci}{r}\right)=1 .
$$
By quadratic reciprocity, with $r=-1\bmod M$ fixed, this selects
half the reduced classes modulo $i$. Indeed the variable part
is the nonprincipal Jacobi character of the odd squarefree $i$.
Hence in either parity the sum of $1/r$ over band primes
admitting the specified hit exceeds any prescribed fixed
constant for small enough $\alpha$ and all sufficiently large
$t$, uniformly in $i$. This follows by
[Siegel–Walfisz, Theorem 11.5](https://kskedlaya.org/ant/chapter-11.html)
and partial summation at moduli dividing $Mi=O_{\mathcal J}(\ln t)$:
before excluding primes of $f$ the sum is at least
$\ln(1/(2\alpha))/(2\varphi(M))+o(1)$.
The exclusions cost $O_{\mathcal J}(t^{-\alpha}(\ln t)^2)$.

We check every other effect of a hit at $(j,c,i)$.
If also $c'U_r^{j'}=-i'\bmod r$ with $i'\le N$, put $g'=(j,j')$.
Then
$$
                (-i/c)^{j'/g'}=(-i'/c')^{j/g'}                 \tag{5}
$$
as a rational identity. Indeed the congruence is automatic and
the cleared numerators are $O_{\mathcal J}(N^{2\max\mathcal J})<r$,
up to increasing the fixed constant and taking $t$ large.
Any prime dividing $i$ has valuation one on $i/c$. Comparing
valuations forces $j\mid j'$. Writing $j'=kj$, we see that
$k$ is odd and $i'/c'=(i/c)^k$. Conversely these hits are
automatic for **each** root at the marked prime.

For $c=2$ the only such hit is the marked shift itself. For
$c=1$ the hits at $kj$ are at shifts $i^k,2i^k$ in coordinates
one and two, retaining just those within the cutoff. In
particular distinct eligible shifts have disjoint lists of
hits. Every product in such a list is at most the initial
product $F_{j,c,i}$, also after removing a common set of
prime factors. Indeed for $c=1$ every prime dividing
$U_r^j+i$ also divides $U_r^{kj}+i^k$ for odd $k$, and
divides twice the latter. Take the omitted initial range of
eligible shifts large enough that none of their lists meets
a modified product in Section 3.

Fix all residues outside the band, thus fixing the twist.
In the band group all residues giving no hit in the entire
truncated vector into a blank. If $N_r$ is the number of
nonblank residues then $N_r=O_{\mathcal J}(N)$. A specified
eligible hit has probability $g/(r-1)$ if available. For any
fixed $l$, the probability of fewer than $l$ occupied eligible
shifts is $O_l(t^{-a_0-2})$ by taking $\alpha$ small enough.
Indeed for any list of at most $l$ exceptions, independence
across primes and disjointness of hits at distinct eligible
shifts bound the probability by the exponential of minus the
sum of the individual hit probabilities outside that list.
The reciprocal sums just proved make that sum at least
$(a_0+4)\ln t$, and there are $O_l((\ln t)^l)$ lists.
The total number of nonblank primes is $O_{\mathcal J,\alpha}(\ln t)$
outside probability $O(t^{-a_0-2})$ by the factorial moment
bound for independent indicators of total mean $O_{\mathcal J,\alpha}(\ln t)$.

Mark one prime uniformly at each of the first $l$ occupied
eligible shifts and temporarily turn these primes into blanks,
as in [the joint marked-prime argument](doubling.md#3-a-joint-density-with-uniform-bounds).
Restoring a prime at $i$ gives the factor
$$
 \frac{g\,\mathbf1_{\text{hit available at }i}}{r-1-N_r}
                     e(-v_i/r),\qquad
 v_i=\sum_{(j',c',i')\ \text{in the list at }i}
             \xi_{j',c'}2^{-i'} F^{\rm rest}_{j',c',i'} .
$$
The superscript omits the marked primes. The list is independent
of the label restored, and disjointness makes these factors
separate. The sum of the other dyadic weights in the list is
at most $\sum_{u\ge2i}2^{-u}\le 2^{-i}/4$ for $i\ge3$.
By the preceding product comparison, Mertens' theorem and the
bounded prescribed reciprocal sum,
$$
                 t^{3/4}/(C_1\ln t)\le |v_i|\le 2t .
$$

For some $0<\gamma<\alpha/2$ the sum of each restoring factor
over available prime labels is $O(t^{-\gamma})$. Here are the
details of the progression restriction. Replace the denominator
by $r$ at cost $O_{\mathcal J}(Nt^{-\alpha})$, and restore
the conductor primes and occupied labels to the summation set
at cost $O_{\mathcal J,\alpha}(t^{-\alpha}(\ln t)^2)$.
The remaining restriction on $r$ is periodic modulo $Mi$.
Expand its indicator by additive Fourier inversion with
$O_{\mathcal J}(\ln t)$ coefficients bounded by one. The
[reciprocal prime sum estimate](carry-density.md#2-an-exponential-sum-over-primes)
continues to hold with $e(u/r)$ replaced by $e(u/r+\theta r)$
uniformly in real $\theta$. In its integer estimate all derivatives
of order at least two are unchanged. In the Type I terms the
extra phase in the inner variable is linear, and after the
Type II Cauchy–Schwarz step the additional phase is
$\theta(m-m')n$, still linear. Thus the same proof applies.
Use it on dyadic scales $P$ in the band, where
$|v_i|/P\gg t^{1/4}/\ln t$ and $|v_i|/P\le P^{O_\alpha(1)}$,
and apply partial summation to remove $1/r$ as a weight.

Finally expand distinctness of the restored labels by
inclusion-exclusion. A block of $k\ge2$ coincident labels costs
$O_{\mathcal J,k}(\sum_{r>t^\alpha}r^{-k})\ll t^{-\gamma k}$.
For each list of marked shifts the remaining record probabilities
sum to at most one. The marking probabilities are bounded by one
and depend only on the remaining counts, since each restored
label adds one prime at its own eligible shift and none at the
others. The exceptional event cutoffs also depend only on these
counts and the total number of nonblank primes. The resulting
bound is $O_l(t^{-a_0-2}+(\ln t)^l t^{-\gamma l})$.
Taking $\gamma l>a_0+2$ proves (4) and the asserted uniform
model versions. In particular all the model laws have uniformly
bounded continuous densities by Fourier inversion.

## 5. Positive joint density at the target

We show that the density of $Z$ is positive at
$\mathbf z=(1/2,\ldots,1/2)$. For each $j$ use two parameters
$\lambda_j,\mu_j\in[0,1]$ to decrease products as follows.

* A hit of $U_r^j=-2$ decreases the products in coordinates
  $(kj,1),(kj,2)$ at shifts $2^k,2^{k+1}$ respectively,
  for each odd $k$ with $kj\in\mathcal J$. Multiply all these
  products by $1-\lambda_j$.
* A hit of $U_r^j=-1/2$ decreases only the product in coordinate
  $(j,2)$ at shift one. Multiply it by $1-\mu_j$.

These are precisely the forced effects on any fixed list of
shifts at sufficiently large primes. Indeed the argument of
(5) works with $i/c=2$ or $1/2$ as the valuation at two is
$1$ or $-1$, and denominators above two do not occur.
The lists for distinct parameters are disjoint, since the
shift determines the odd multiplier $k$ in the first list.
Hence the modified vector is affine in the parameters and
triangular in increasing order of exponents.

Consider first the deterministic assignment $U_r=1$ for all
primes. Each coordinate pair equals
$$
  Z_{j,1}=U=\sum_{i\ge1}2^{-i}\frac{\varphi(1+i)}{1+i},
               \qquad Z_{j,2}=2U-1/2 .
$$
The first six terms and a geometric tail give $0.54<U<0.58$.
The diagonal block for the decreases in this pair is
$$
                 \begin{pmatrix}1/6&0\\1/48&1/3\end{pmatrix}.
$$
The first column comes from shifts two and four at arguments
three and six. At any exponent the decreases inherited from
smaller exponents are at most $\sum_{i\ge8}2^{-i}=1/128$
in the first coordinate and at most $\sum_{i\ge16}2^{-i}=1/32768$
in the second. Thus we can reach $\mathbf z$ recursively
with all parameters strictly between zero and one. Indeed the
initial surpluses are in $(0.04,0.08)$ and $(0.08,0.16)$
respectively. The second remains positive even after allowing
for the entire $1/48$ decrease in its own first column.

These strict inequalities persist with positive probability
in the original random model. Only the coordinate sums and
finitely many products enter the affine system. Prescribe
$U_r=1$ through a sufficiently large fixed cutoff, truncate
the sums at a sufficiently large fixed shift, and use the
expected loss estimate of Section 3 and Markov's inequality
on the remaining primes. Thus with positive probability there
is an interior solution and the affine map is invertible.

As in [the crossing argument](doubling.md#4-making-the-density-positive),
average the probabilities of cubes of radius $\epsilon$ about
$\mathbf z$, divided by $(2\epsilon)^{2h}$, over the parameter
cube. On the event just constructed the inner parameter average
converges to the reciprocal of the absolute determinant. By
Fatou's lemma and the uniform density bound on the probability
side, some fixed interior parameters give positive density there.

To remove the multipliers, for each parameter separately use
primes $r\equiv1\bmod8$ beyond a cutoff tending to infinity
admitting a root of $-2$. They have divergent reciprocal sum by
Section 1, and the reciprocal root serves for $-1/2$. For each
parameter take a disjoint finite set, stopping as soon as
$\prod_r(1-1/r)$ drops below the desired multiplier. Prescribe
one such root at every chosen prime. These sets have bounded
total reciprocal sum and their products converge to the required
multipliers. The conditional models converge weakly to the
modified one by the hit lists just proved, the negligible
expected loss from the old factors removed, and the geometric
tails. By (4) for these conditionings, dominated convergence
in Fourier inversion gives convergence of their densities at
$\mathbf z$. Some fixed finite prescription therefore has
positive density there. It has positive probability, so the
original continuous density is positive there too.

## 6. Shrinking all windows

Put $\Delta=2^{-d}$ and choose a smooth nonnegative nonzero
function bounded by one supported inside the product of
$(1/4,1/2)$ or $(-1/2,-1/4)$ according to the signs. Write
it as $f$. Fourier inversion gives
$$
 \Delta^{-2h}\mathbb E_X f((V-\mathbf z)/\Delta)
           \longrightarrow (\text{density of }Z\text{ at }\mathbf z)
                                  \int f>0 .
$$
Indeed through $t\le\Delta^{-2}$ use weak convergence at fixed
frequencies and (4), which is integrable in dimension $2h$.
The integral beyond this cutoff is $o(1)$ by rapid decay of
$\widehat f(\Delta\xi)$, using the trivial bound on the prime
characteristic function. All estimates are uniform in $y$.

The recurrence gives $D_1/n=V_{j,1}-(1-1/b)/2$ and
$D_2/n=(V_{j,2}-(1-1/b)/2)/2$ for the two errors in (1).
As $1/b=o(\Delta)$ the support of $f$ guarantees the required
signed inequalities. The conditional mass of each prime is
$O(D\ln X/X)$. Consequently the number of suitable primes is
$\gg X\Delta^{2h}/(D\ln X)\ge X^{1-\eta}$, proving (1).
