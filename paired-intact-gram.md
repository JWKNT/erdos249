# A square-sum bound over proper-divisor cutoffs on the full progression

Keep the [original odd pairing](paired-disjoint.md) with
both lengths and the entire progression. Use turns
$$
 A_i=D_L^t(2r)-D_m^t(i),\quad Y_i=D_\infty^t(2r)-D_\infty^t(i),
                    \quad U_i=A_i-Y_i.
$$
Subscripts restrict only the proper divisor. Write
$e(x)=\exp(2\pi i x)$.

## 1. Uniform estimates

Fix $0<\xi<1$. Put $J=\lfloor c\sqrt m\rfloor$ with $c>0$
sufficiently small, $D_j=2^j$ for $J\le j\le2J$, and $D_0=1$.
In every interval of at least $C_\xi\sqrt m$ consecutive
physical starts, **each start outside a fraction $\xi$**
works simultaneously for every legal gap and step.

At such a start write $\mathbb E_r$ for the uniform mean on
$N\le r<2N$. Let $\mathcal R_j$ give the capped valuations at
all primes through $D_j^{.95}$ in the first $20J$ slots of the
four remote columns. Use cap $1+\lfloor\log_p D_{2J}\rfloor$
at $p$. For $Z=A_i$ or $Y_i$, any complex function $f$ of
the row, and $1\le |k|\le 2^{.01J}$ integral,
$$
 \sum_{j=J}^{2J}
  \left(\mathbb E_r\left|\mathbb E_r[
     f e(-k Z_{\le D_j})\mid\mathcal R_j]\right|\right)^2
                       \ll \mathbb E_r |f|^2 .                 \tag{1}
$$
In particular, with $f=e(k Z)$, the genuine large-divisor
readings have small conditional Fourier coefficients in
mean square over the levels.

At frequency one this gives
$$
 \sum_{j=J}^{2J}\sum_{i=0,1}\left(
   |\mathbb E_r e(A_{i,>D_j})|^2+
   |\mathbb E_r e(A_{i,>D_j}-U_{i,>D_j})|^2+
   |\mathbb E_r e(A_{i,>D_j}-U_i)|^2\right)\ll 1.               \tag{2}
$$
Use also $f=e(A_i-U_i)$ with $Z=A_i$ in (1).
The high omissions differ uniformly from $U_i$ by
$O(D_{2J}^2 2^{-L})=o(1)$. Their cosine means are therefore
$\rho+o(1)$ by [the omitted law](paired-poisson.md).
For each $\lambda>0$ at most $O(\lambda^{-2})$ levels have
any of the six moduli in (2) larger than $\lambda$. In
particular outside $O(m^{1/4})$ levels **both actual high
means have magnitude at most $m^{-1/8}$**, against both
true omission means near $.835$. Each successful comparison
uses every row.

There is also a pointwise constraint including the uncut list.
Put $b_j=|\mathbb E_r e(A_{i,>D_j})|$ for
$j\in\{0\}\cup[J,2J]$. These numbers do not depend on the
reference. Uniformly as $|j-l|\to\infty$,
$$
                         b_j+b_l\le 4/\pi+o(1).                \tag{3}
$$
Thus if either original cosine mean exceeds $.832$, **every**
$j\in[J,2J]$ has $b_j<.442$ for large $m$. The original
level may be the only large one. The estimates allow exact
agreement when the small and large divisors are recombined.

## 2. A bound for all separations between cutoffs

For $J\le j\le 2J$, $l=0$ or $J\le l<j$, set
$$
          D=2^j,\qquad B=2^l,\qquad
          v=\min(j-l,\lfloor .015j\rfloor).
$$
We will show
$$
 \mathbb E_r\left|\mathbb E_r[e(k Z_{(B,D]})
                              \mid\mathcal R_j]\right|
                 \ll \exp(-c_1 v)                              \tag{4}
$$
for some $c_1>0$. The range of primes will depend on the
mandatory small part of each particular input, even for
two consecutive levels.

Use [the record coupling, §§2 and 5](paired-intact-information.md).
Keep $20J$ slots in the four remote columns and replace
the residues of $r$ at the different primes through $D_{2J}$
by independent uniform residues, retaining all valuations to
the indicated caps. This incurs total variation error
$\exp(-\Omega(J))$ on the records. The reference is fixed and its phases enter as constant factors.
The tail of the low reading costs $O(D_{2J}^2 2^{-20J})$
before multiplication by $k$. The left side of (4) is a
supremum over multipliers of modulus at most one depending
on $\mathcal R_j$, so both errors apply directly.

At the column with inputs $t+2rh+n$, let $a_n$ be the
entire part supported on primes through $P=m/10$. Use
the slots $.25j\le n\le .4j$. Outside probability
$\exp(-\Omega(J))$ at least $.05j$ of them have
$a_n\le D^{.01}$. Indeed the deterministic part of $a_n$
is $(4\Pi,t+n)$. With at most $\xi$ fraction of the starts
excluded as in §5 of the linked proof, at most $.01J$ of
the first $2J$ deterministic parts exceed $2^{.005J}$.
The extra parts after dividing out the deterministic ones
satisfy
$$
     \mathbb E\exp\left(\frac1{\ln m}
          \sum_{n\le2J}\ln\frac{a_n}{(4\Pi,t+n)}\right)
                   \le\exp(O(J))
$$
by the same proof with independent higher digits supplied
when needed. Markov's inequality suffices since
$J/\ln m\to\infty$. The test on $a_n$ is determined by
the capped record.

Expose all prime coordinates except primes $q$ in
$(D^{.97},D]$ not dividing differences of the distinct
remote addresses. The excluded differences cost only
$m^{O(1)}$ primes. All unexposed primes are coprime to
the common stride. Each can hit at most one address, with
probability $1/q$ for each. No divisor through $D$ can
contain two of these primes or a square of one. Thus the
remaining contributions from distinct primes add independently.

For each good slot choose its own subinterval
$$
                    D2^{-v}/a_n<q\le D/a_n.                   \tag{5}
$$
This lies in the unexposed band apart from the excluded primes.
If $q$ hits here, every contributing divisor containing $q$
is a multiple of $a_n q>B$, and $a_n q$ itself qualifies.
Writing $b=\lfloor D/q\rfloor$, the contribution to the
band angle from this hit is
$$
  \pm2^{-n}(q-1)w_{n,b},\qquad
  w_{n,b}=\sum_{\substack{d'\le b,\ d'\mid t+2rh+n\\
                         a_n\mid d'}} \varphi(d').
$$
Here divisibility in the model means passing the tests on
the corresponding valuations. The term $d'=1$ is allowed when $a_n=1$. Since
$b\le a_n2^v\le D^{.025}$ the sum depends only on the
exposed coordinates, with $1\le w_{n,b}\le b^2$.
In particular it is constant on each interval of primes
on which $b$ is fixed.

The available reciprocal mass in (5) is $\gg v/j$ by the
prime number theorem on its $v$ dyadic intervals. The
excluded primes have negligible mass. For fixed $b$ the
reduced modulus $M=2^{n-v_2(k w_{n,b})}$ is between
$D^{.18}$ and $D^{.4}$. At most $2\eta M+2$ residue classes
of $q$ modulo $M$ put $k$ times the displayed contribution
within $\eta$ of an integer. Each odd class in
$(D/(b+1),D/b]$ contains $O(H_b/(M\ln D))$ primes, where
$H_b=D/(b(b+1))\gg D^{.95}$.

For completeness take $z=D^{.05}$ and odd squarefree $d\le z$. Write $G_z=\sum_d 1/\varphi(d)\gg\ln z$, by the odd harmonic sum and removal of the odd square factors (the sum of the reciprocals of odd squares $>1$ is less than one). Define $\lambda_d$ by
$$
       \sum_{r:d\mid r}\lambda_r/r
                      =\mu(d)/(\varphi(d)G_z).
$$
Inversion gives $\lambda_1=1$, $|\lambda_d|\le d$. On the interval every prime is larger than $z$, so count it by the majorant $(\sum_{d\mid n}\lambda_d)^2$. In one odd residue class the upper bound is
$$
 \frac{H_b}{M}\sum_{d,r}\frac{\lambda_d\lambda_r}{[d,r]}+O(z^4)
     =\frac{H_b}{M G_z}+O(z^4).
$$
The equality follows by expanding $(d,r)$ as the sum of totients of its divisors. This suffices, and even residue classes contain no such primes.

Thus the bad reciprocal mass for a fixed good slot is
$$
 \ll\frac{\eta+D^{-.18}}j
               \sum_{a_n\le b<a_n 2^v}\frac1b
             \ll(\eta+D^{-.18})v/j.
$$
Take $\eta$ sufficiently small. The sum of
$(1-\cos(2\pi k(q-1)w_{n,b}2^{-n}))/q$ over the available
primes for this slot is $\gg v/j$.

For each prime compare the no-hit outcome (probability
$1-80J/q$) with the individual slot hits in the squared
modulus of the conditional characteristic function. The
identity $1-|\mathbb E e(T)|^2=\mathbb E(1-\cos(2\pi(T-T')))$
for an independent copy $T'$ shows that these nonnegative
costs can be added even for overlapping prime ranges.
Multiplying over primes and using $\gg j$ good slots gives
a modulus at most $\exp(-c_2 v)$. All record multipliers are
exposed. Including the exceptional probability and the coupling
and truncation errors gives (4).

## 3. Passing to the intact weights

Choose $g_j(\mathcal R_j)$ of modulus at most one so that
multiplying the inner conditional expectation in (1) by
$g_j$ gives its absolute value. In $L^2$ of the row variable
take the vectors $\overline{g_j}e(k Z_{\le D_j})$.
For $j>l$ their pairwise inner products have modulus bounded
by (4), since both multipliers are functions of $\mathcal R_j$.
The diagonal is at most one and the sum of absolute entries
in each row of this Gram matrix is bounded by a constant.
Indeed $v\gg j-l$ for $J\le l<j\le 2J$. The resulting
operator norm bound, or the inequality
$2|a_j a_l|\le|a_j|^2+|a_l|^2$ in the quadratic form,
gives (1) by duality.

For (3) rotate the two row averages separately to make
them nonnegative. The modulus of the sum of the two
rotated summands is
$$
       |1+e(A_{i,(D_l,D_j]}+\theta)|
$$
with a constant $\theta$ when $j>l$. By (4) the mean of
this continuous function tends to its circle integral
$4/\pi$ uniformly in $\theta$ as $j-l\to\infty$.
Indeed one can first approximate by a fixed trigonometric
polynomial, then apply (4) to each nonconstant mode. The
triangle inequality proves (3). This argument includes
$l=0$ where the first list is the original one.
