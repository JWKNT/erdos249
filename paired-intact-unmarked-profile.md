# Full columns on short progressions and simultaneous gains

The [disjoint comparison](paired-disjoint.md) uses two columns,
a difference across the gap and a difference at the step.
We give a lower bound on the **total positive gain at both
references** in terms of unmarked single columns. These use
every proper-divisor input at the original depths $m,L$.
The bound compares the entire set of quadratic Fourier tests
at once, allowing the polynomial to vary between progressions.
It leaves the case of exact agreement open.

## 1. Statement

Use the first integer scale $X$ of any sufficiently late cell
and all retained strict pairs of
[Fixed linear §§1–6](paired-intact-fixed-linear.md). Set
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\quad B=\ln m,\quad P=m/10,\quad
 h_0=2\Pi,\quad \Pi=\prod_{p\le P}p,\quad M=m^3,\\
 N=\lfloor X^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor .
 \end{gathered}
$$
Here and below prime products are over primes only.
For a pair of gap $G$ take a legal prime $p\in[M,2M]$,
so $p\nmid G+j$ for $|j|\le3m$, and set $h=ph_0$.
Let $I$ be the consecutive scan of starts $3u-3+j$,
$4\mid u$, $.852X\le u\le.878X$, $0\le j\le11$.
Write $\Delta_d f(t)=f(t+d)-f(t)$, $e(t)=\exp(2\pi\mathrm i t)$
and $\|t\|$ for distance to the nearest integer.
Put
$$
 V_P(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d),
 \quad A_k(s)=\sum_{v=1}^k 2^{-v}V_P(s+v),
 \quad C_k=\Delta_h\Delta_G A_k,\qquad k=L,m,\infty.
$$
For $i=0,1$ use the original pairing, with uniform mean
over $N\le r<2N$,
$$
 \begin{aligned}
 a_{r,i}(t)&=C_L(t+2rh)-C_m(t+ih),\\
 U_{r,i}(t)&=a_{r,i}(t)-C_\infty(t+2rh)+C_\infty(t+ih),\\
 g_{i,p}(t)&=\Re\mathbb E_r\big(e(U_{r,i}(t))-e(a_{r,i}(t))\big),
 \quad g_p(t)=\min_{i=0,1}g_{i,p}(t).
 \end{aligned}
$$
Fix $0<\sigma<\alpha<1/2$. We use the cost of
[Excess](paired-intact-excess.md)
$$
 D_p=\sum_{t\in I}(g_p(t)-1/N)_+
       +2^{-\sigma |I|}\max_{t\in I}(g_p(t))_+
      \ \le\ \sum_{t\in I}(g_p(t))_+.
$$
Fix $0<\varepsilon,\delta<1$. For each pair take
the lower $\varepsilon$-quantile of $D_p$ over its legal primes.
Let $D_\delta$ be the lower $\delta$-quantile of these numbers
over the retained pairs, counting pairs even when gaps repeat.
A lower quantile is the least value attained or undershot
by the prescribed proportion.

Delete a fraction $\alpha$ at each end of $I$ to form $J$.
On the middle half $I_*$ of $J$ use the stride
$$
 Q=12\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln((m+1)\ln2)}\rfloor),
 \qquad H=2h_0 Q\operatorname{lcm}(1,\ldots,\lfloor\ln B\rfloor).
$$
In each residue modulo $H$, group the points of $I_*$
consecutively into groups $\mathcal C$ of $R$ points each,
discarding the last incomplete group. Take $R\to\infty$
with $R\le m$. This discards $o(X)$ points.
Write $s=s_{\mathcal C}+jH$, $0\le j<R$, and use
uniform means over $j$ and over groups. For real polynomials
$q$ of degree at most two set
$$
 F_k(\mathcal C,q)=\mathbb E_j e(A_k(s)-q(j)),\qquad
 M_k(\mathcal C)=\sup_q |F_k(\mathcal C,q)|,\qquad
 \tau=\exp(-1/(32\ln2)).
$$
Thus $\tau^4$ is the four-column omission mean.

**Theorem.** Uniformly in the indicated range,
$$
 \boxed{\displaystyle
 \mathbb E_{\mathcal C}\left[
    1-M_m(\mathcal C)
     +\sup_q |F_L(\mathcal C,q)-\tau F_m(\mathcal C,q)|
                     \right]
          \ll_{\delta,\varepsilon,\alpha,\sigma} D_\delta/X+o(1).} \tag{1}
$$
The estimate also holds with $|M_L(\mathcal C)-\tau|$
in place of the supremum, by the triangle inequality.
Thus a fixed positive lower bound on the left would give,
for all but a $\delta$ fraction of pairs and all but an
$\varepsilon$ fraction of their legal primes, a positive
proportion of common starts with both gains bounded below
by a positive constant. The statistic on the left involves
only finite actual readings. We do not prove such a lower bound.

## 2. From the two gains to third differences

For all integers $|a|,|b|,|c|\le30R$ we have
$$
 \sum_{s\in I_*+[-120RH,120RH]}
       \|\Delta_{aH}\Delta_{bH}\Delta_{cH} A_\infty(s)\|
                     \ll D_\delta.                             \tag{2}
$$
Take all pairs whose prime quantile is at most $D_\delta$.
For each, [Excess §1 (2)](paired-intact-excess.md)
with exception parameter $\varepsilon/2$ gives one prime
with $D_p\le D_\delta$ and
$$
 \sum_{s\in J}\|\Delta_{d h_0}\Delta_{v h_0}
                  \Delta_G A_\infty(s)\|\ll D_\delta
       \quad(1\le d\le2M,\ 2\le v\le8NM,\ 2\mid v).
$$
Indeed $V_P(n)=nF_P(n)-\mathbf1_{(n,\Pi)=1}-\varphi(n)$
where $F_P(n)=\prod_{p\le P,\ p\mid n}(1-1/p)$.
The first two terms are affine along $h_0$, and the remaining
infinite weighted sum is $-2^s\sum_{n\ge1}\varphi(n)2^{-n}$
modulo one. This gives exactly the signed test there up to
sign. Use $d=|a|H/h_0,\ v=|b|H/h_0$ since $H/h_0$
is even and $30RH/h_0=o(M)$. Negative directions shift the
base. A zero direction gives zero.

By [Fixed linear §1 (2) and its consequence](paired-intact-fixed-linear.md),
the gaps in this subfamily are $O(X/Y)$ for
$Y=(\ln\ln X)^{O(1)}\to\infty$. Every multiple of $d_0 Q$
up to a fixed positive multiple of $X/Y$ is a sum of
$O_\delta(1)$ signed gaps, for some $d_0=O_\delta(1)$.
This applies to $cH$ since $d_0$ divides the last lcm
eventually and $RH=X^{.1/\ln2+o(1)}$. Telescope its
difference through the signed gaps. All shifted bases lie in
$J$ since the total distance moved is $o(X)$. This proves (2).

## 3. Stability on a finite interval

Let $f(t)$ be any sequence of turns on the integers.
Set
$$
    E=R^{-4}\sum_{|x|,|a|,|b|,|c|\le30R}
                      \|\Delta_a\Delta_b\Delta_c f(x)\| .
$$
We claim
$$
        \inf_{\deg q\le2}\mathbb E_{0\le j<R}
                         \|f(j)-q(j)\|\ll E .                  \tag{3}
$$
Assume $E$ is smaller than a sufficiently small absolute
constant, since otherwise the estimate is immediate.

For $0\le t\le 8R$ consider
$$
     L(t;\mathbf u)=f(t)+\Delta_{u_1}\Delta_{u_2}\Delta_{u_3} f(t)
$$
on independent uniform integers $u_i\in[-2R,2R]$. This
uses just the seven shifted entries when expanded.
Changing $u_1$ to a fresh $u'_1$ changes the prediction
by $\Delta_{u'_1-u_1}\Delta_{u_2}\Delta_{u_3}f(t+u_1)$.
Its expected norm is $O(E)$, since the four parameters
of this difference determine the four sampled integers
given $t$. Changing all coordinates successively and
fixing a suitable second sample gives a turn $g(t)$ with
$$
    \mathbb E_{\mathbf u}\|g(t)-L(t;\mathbf u)\|\ll E
                               \quad\text{for every such }t .
$$
In particular $\sum_{t=0}^{8R}\|g(t)-f(t)\|\ll RE$ by
averaging and the definition of $E$.

For any integers $0\le x,a_1,a_2,a_3\le R$ use
$\Delta_{a_i}=\Delta_{u_i}-T_{a_i}\Delta_{u_i-a_i}$
with $T_a$ translation and $u_i$ now independent uniform
on $[0,R]$. Each term of the expanded third difference
of $g$ is, up to sign,
$$
     \Delta_{u_1-e_1a_1}\Delta_{u_2-e_2a_2}
        \Delta_{u_3-e_3a_3}g(t),\qquad
        t=x+\sum e_i a_i,\quad e_i\in\{0,1\}.
$$
This has expected norm $O(E)$. Indeed these three
directions have bounded density relative to the
previous box, so the prediction error at $t$ is
$O(E)$ in mean. Each of the other seven arguments
lies in $[0,4R]$ with maximum mass $\le1/(R+1)$,
so replacing $f$ by $g$ there has the same cost.
It follows that every such third difference of $g$
in the original directions $a_i$ has norm $O(E)$.

Use the elementary fact that if $u:[0,R]\to\mathbb T$
has additive defect at most $\zeta$ in norm on every
nonnegative integer sum at most $R$, then
$\|u(j)-j\theta\|\ll\zeta$ uniformly for some $\theta$.
Indeed subtract $j u(R)/R$ using a real lift and take
indices $0,\ldots,R-1$ on the cyclic group. The new
function has cyclic defect at most $2\zeta$ by splitting
a sum at $R$ when needed. Its unit exponential $V$ satisfies
$\Re\mathbb E_{x,y}V(x)V(y)\overline{V(x+y)}\ge1-O(\zeta)$.
Expanding by characters and Parseval yields a Fourier
coefficient of magnitude at least $1/2$ for small $\zeta$.
At every shift, taking this coefficient in
$V(x+j)=V(j)V(x)+O(\zeta)$ proves uniform closeness to
that character, as required. The endpoint $R$ is exact.

Apply this to $B(a,b)=\Delta_a\Delta_b g(0)$, separately
additive up to $O(E)$ by the third-difference bound.
First $B(a,b)$ is within $O(E)$ of $a\theta_b$ for all
$a,b\in[0,R]$. Thus
$\|a(\theta_{b+b'}-\theta_b-\theta_{b'})\|\ll E$
for every $0\le a\le R$ when $b+b'\le R$. This forces
the additive defect of $\theta$ to be $O(E/R)$, since
the centered multiples cannot wrap. Apply the elementary
fact again to get $\|B(a,b)-ab\alpha\|\ll E$ for some
$\alpha$. Subtract $g(0)+\alpha\binom j2$ from $g(j)$
and apply the fact a last time. This proves (3) by
the mean approximation of $f$ by $g$.

Apply (3) to $f(j)=A_\infty(s_{\mathcal C}+jH)$.
For each fixed triple of directions, summing over group
origins and over $|x|\le30R$ counts each physical base
at most 61 times. By (2), $\mathbb E_{\mathcal C}E\ll
D_\delta/X$, since there are $O(R^3)$ triples and
$\asymp X/R$ groups. Thus there are real quadratic
polynomials $q_{\mathcal C}$ such that
$$
 \mathbb E_{\mathcal C,j}\|A_\infty(s)-q_{\mathcal C}(j)\|
                                \ll D_\delta/X .               \tag{4}
$$

## 4. Quadratic cancellation for single omissions

Set $U_L(s)=A_L(s)-A_\infty(s)$. For each fixed nonzero
integer $l$ we have unconditionally
$$
   \mathbb E_{\mathcal C}\sup_q
       \left|\mathbb E_j (e(lU_L(s))-\tau)e(q(j))\right|=o(1).
                                                               \tag{5}
$$
Use the cyclic cube inequality for $f$ on $\mathbb Z/(8R)$,
$$
  |\mathbb E f|^8\le\mathbb E_{x,v_1,v_2,v_3}
      \prod_{\omega\in\{0,1\}^3}
           \mathfrak c^{|\omega|}f(x+\omega\cdot v),
$$
where $\mathfrak c$ denotes complex conjugation.
It follows by applying Cauchy–Schwarz successively in
the three coordinates to $f(x_1+x_2+x_3)$ with independent
uniform $x_i$, doubling one coordinate at each step.
For each group take $f$ equal to the expression inside the
mean in (5), with optimizing $q$, extended by zero outside
$[0,R)$. This changes the normalization on the left by
a fixed factor. On the support each edge difference has a
unique integer lift of magnitude less than $R$, the same
on all parallel edges. Thus the vertices form an integer
cube and $q$ cancels identically. Coincidences cost $O(1/R)$.
It remains to average the product of eight centered readings
with the indicated conjugations over groups and cubes
with distinct indices $0\le j_i<R$.

Write $s_*$ for the left endpoint of $I_*$. Parameterize
group origins as
$s_*+u+HRv$ with $0\le u<H$ and $v$ in a consecutive
interval. Group lengths in $v$ for different $u$ differ
by at most one. All primes of $H$ are $\le P=m/10$.
A possible prime $p>P$ dividing $R$ is unique and at
most $m$. For each fixed $u$, declare a cube bad if
such a prime divides any
$$
      s_*+u+Hj_i+L+d,\qquad
                1\le d\le J_1=\lceil3\sqrt B/\ln2\rceil .
$$
Its unconditioned cube probability within the support
is $O(\sqrt B/p)=o(1)$, since each index before the
support restriction is uniform modulo $8R$, and the
forbidden class has density $1/p$ in $[0,R)$. This
discard costs $o(1)$ in the required overall estimate.

For each remaining $u$ and cube, partition the $v$ range
into consecutive blocks of $\lfloor X^{.8}\rfloor$ points,
losing a proportion $o(1)$ from a final partial block.
The step $HR=X^{.1/\ln2+o(1)}$ fixes all $F_P$ factors
on a block, and the size factors vary by $X^{-.05+o(1)}$
or less relative to $X$. On this block for every nonempty
subset of vertices with cardinality $b$ and signs
$\epsilon_i=\pm1$, we have
$$
       \mathbb E_v e\left(l\sum_{i}\epsilon_i U_L(s_i)\right)
                              =\tau^b+o(1),
       \quad s_i=s_*+u+HRv+Hj_i.                              \tag{6}
$$
Here the sum runs over the subset. To check (6), use
[Poisson §§2–4](paired-poisson.md) with these $b$ columns
in place of four. The discard above ensures the extra step
prime above $P$ is absent on the first $J_1$ slots.
For later slots charge it by the uniform error
$O_l(X2^{-L-J_1}/P)=o(1)$. The $-\mathbf1_{(n,\Pi)=1}$ terms in the
proper-divisor identity contribute $O_l(2^{-L})$ here.
All other primes above $P$ have the usual uniform
progression bound $1/p+X^{-.8}(1+o(1))$. Thus the
linearization and truncation of Poisson §2 hold, using
$J_1$ slots and primes up to $m\exp(3\sqrt B)$. After
removing primes through $mB^2$ at cost
$O(\ln B/\sqrt B)$ in occurrence probability, the
differences between all label addresses are nonzero,
since $H>J_1$ and the vertices are distinct. There are
$O(J_1)$ distinct differences of log size $O(m)$,
so collision removal and CRT truncation of Poisson §3
apply uniformly. The single-column exponent of §4 is
$-1/(32\ln2)+o(1)$ for every sign, giving (6).
Expanding the centered product proves (5) by Jensen
and the cube inequality.

## 5. Return to the actual columns

By [Disjoint §2](paired-disjoint.md), $A_m-A_\infty=O(1/B)$
uniformly. Indeed $V_P(n)\ll X/B$ for $n\le4X$
and $V_P(n)\le n$ for the remaining geometric tail.
Thus (4) bounds the mean of $1-M_m$ by $O(D_\delta/X+1/B)$.
In $F_L$ replace $A_\infty$ by $q_{\mathcal C}$ at
mean cost $O(D_\delta/X)$ using (4), keeping $U_L$.
Apply (5) with $l=1$ and shift $q_{\mathcal C}-q$,
then undo the replacement in $F_m$. The error estimates
are uniform in $q$ for each group before averaging.
This proves (1).

One can fit the polynomials from finite inputs alone.
Let $q^*_{\mathcal C}$ minimize
$\mathbb E_j\|A_m(s)-q(j)\|$ over the same polynomials,
which is possible by compactness of the coefficients modulo one.
Its loss in mean over groups is $O(D_\delta/X+1/B)$.
Along any sequence with $D_\delta=o(X)$ the empirical law
of $e(A_L(s)-q^*_{\mathcal C}(j))$ tends to
$\tau\delta_1+(1-\tau)\mathrm{Haar}$ in mean weak distance
over groups. Indeed (5) for each fixed $l\ne0$ gives
the moments by the same approximation, and trigonometric
polynomials are uniformly dense. Jointly with the genuine
omission $e(U_L(s))$ the limiting law is diagonal by (4)
and the approximation bound for the fitted polynomials.
This remains compatible with rationality.
