# A discrete margin at many separated starts

The two original signed gains can each include a multiple of
$1/N$ when the complete discrepancies are nonzero. We obtain
a coefficient $2^{-C\sqrt{\ln m}}$ at $\gg m^3/\ln m$ starts
separated by at least $H$, together with fixed coefficients on
the two mean discrepancies and on prescribed rows through the
last row. The discrete term is smaller than the one in
[Discrete](paired-intact-discrete.md). The count here also
applies in the branch where that argument gives only one
start with large gains.

We use the last large change before a long interval of small
changes. Its outgoing phases agree to high accuracy across the
step primes. By placing this change at a remote row near the
beginning of the row range, we only need to avoid a short list
of earlier changes. To control the sign we vary the prime in
the actual omitted sum. At a neighboring site the omitted phase
must pass at least one of a prescribed sequence of semicircle
tests. This uses two moments of the number of prime divisors
in a band, followed by an estimate for one isolated divisor.

## 1. The comparison

Use the retained strict pairs of
[Fixed Linear §§2–6](paired-intact-fixed-linear.md#2-the-constrained-count-in-the-fixed-walk-construction)
and the cells of [Programmed §1](paired-intact-programmed.md#1-the-count).
Each bit range $[2^{m-1},2^m)$ is divided into $10^5$ consecutive
cells of nearly equal numbers of integer scales. For a cell with
first scale $X$, and any integer scale $x$ in it, put
$$
 \begin{gathered}
 B=\ln m,\qquad P=m/10,\qquad \Pi=\prod_{q\le P}q,\qquad
 H=2\Pi,\qquad M=m^3,\qquad Z=m\exp(\sqrt B/4),\\
 L=L_x=\lfloor\log_2(x/Z)\rfloor,\qquad
 N=\lfloor x^{.8}\rfloor,\qquad R=2N-1,\\
 I=[2.56X,2.63X]\cap\mathbb Z,\qquad
 T=MH\lfloor X^{.8}\rfloor,\qquad K=\lfloor M/B\rfloor .
 \end{gathered}
$$
Products over $q$ use primes. For a retained pair with gap $F$
the legal primes are $p\in[M,2M]$ with $p\nmid F+j$ for every
$|j|\le3m$. Set $h=pH$. The interval $I$ lies in the original
scan at every scale of the cell.

Write $\Delta_b f(t)=f(t+b)-f(t)$, $e(z)=\exp(2\pi\mathrm i z)$
and $\|z\|$ for the distance to an integer. We keep the two
original references $i=0,1$ and the uniform mean $\mathbb E_r$
on $N\le r\le R$. The turns and signed gains are
$$
 \begin{aligned}
 V(a)&=\sum_{\substack{1<d<a,\ d\mid a\\(a/d,\Pi)=1}}\varphi(d),&
 Z_k(t)&=\sum_{j=1}^k2^{-j}\Delta_F V(t+j),&
 D_k(t)&=\Delta_h Z_k(t),\\
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),&
 Y_{r,i}(t)&=D_\infty(t+2rh)-D_\infty(t+ih),&
 U_{r,i}&=A_{r,i}-Y_{r,i},\\
 H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|,&
 g_{i,p}(t)&=\mathbb E_r\big[\cos(2\pi U_{r,i}(t))
                                -\cos(2\pi A_{r,i}(t))\big].
 \end{aligned}
$$
Put $\chi_p(t)=\mathbf1_{H_0(t)+H_1(t)>0}$.
Fix a positive integer $b_0$. At each start we may prescribe
any set $\mathcal L_p(t)\subset[N,R]$ of rows, subject to
$$
 \#\{(t,a):t\in I,\ a\in\mathcal L_p(t),\ t+2ah=z\}
                        \le b_0\qquad(z\in\mathbb Z).
$$
In particular we may choose up to $b_0$ rows separately on each
residue modulo $2h$. With $d'=\lceil\log_2 N\rceil$ and an empty
maximum taken as zero set
$$
 C_p(t)=H_0(t)+H_1(t)+\max_{a\in\mathcal L_p(t)}\|Y_{a,0}(t)\|
                          +\|Y_{R,0}(t-d')\| .
$$

**Theorem.** Fix $0<\eta,\delta<1$ and $b_0$ as above.
There are positive constants $C\ll1/\eta$ and
$c=c(\eta,\delta,b_0)$ such that in arbitrarily late cells
at least a $1-\delta$ proportion of the retained pairs have
the following property. For all but at most an $\eta$ fraction
of their legal primes, at every scale in the cell and for
every prescription, there are at least $cM/B$ starts in $I$
at pairwise distances at least $H$ with
$$
 \boxed{\displaystyle
 g_{i,p}(t)\ \ge\ \frac{2^{-C\sqrt B}}{N}\chi_p(t)+c C_p(t)
                       \qquad(i=0,1).}                        \tag{1}
$$
The same pairs and primes work throughout the cell. The
starts may depend on the scale and prescription.

The [exact identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
$$
 Y_{r,i}(t)\equiv-2^t(2^F-1)(2^h-1)(2^{2rh}-2^{ih})S\pmod1,
      \qquad S=\sum_{a\ge1}2^{-a}\varphi(a),
$$
makes $\chi_p=1$ under irrationality. Under rationality
$\chi_p=0$ at all sufficiently late scales by the growing
least common multiple in the strict gaps. The theorem still
allows this equality case.

## 2. A semicircle test at a moving prime

Fix $0<a_0<1$. There are constants $C_0\ll 1/a_0$ and $\epsilon>0$ such
that the following holds uniformly for all sufficiently late
scales, $L$ as in §1, any $y\in I$, and any prescribed unit
complex numbers $\zeta_d$, $1\le d\le J_0=\lceil C_0\sqrt B\rceil$.
For all but at most $a_0 M/B$ primes $M\le p\le2M$ there is
some $1\le d\le J_0$ with
$$
                \Re(\zeta_d w(y+pH-d))>\epsilon ,
             \qquad w=e(Z_L-Z_\infty).                         \tag{2}
$$
Here $w$ has the same $F,L$ throughout. The bound on the
number of exceptions is uniform in the data. The exceptional
set can depend on the data. No randomness or regularity of
$\zeta_d$ is required.

### A positive weight and two moments

Put $D=\lfloor m^{.05}\rfloor$ and
$G=\sum_{r\le D}\mu^2(r)/\varphi(r)\asymp B$.
For $d\le D$ let
$$
 \lambda_d=\frac dG\sum_{d\mid r,\ r\le D}
                    \frac{\mu(r/d)\mu(r)}{\varphi(r)},\qquad
 \nu(p)=\left(\sum_{d\mid p,\ d\le D}\lambda_d\right)^2.
$$
Here $p$ may be an integer. We have $\lambda_1=1$,
$|\lambda_d|\le d$ and
$$
 \sum_{d,e\le D}\frac{\lambda_d\lambda_e}{[d,e]}
 =\sum_{r\le D}\varphi(r)\left(\sum_{r\mid d}\lambda_d/d\right)^2
 =1/G
$$
by inversion, where $[d,e]$ denotes least common multiple. For the
bound on $G$, expand $n/\varphi(n)=\sum_{d\mid n}\mu^2(d)/\varphi(d)$
for the upper bound, using $\sum_{d\ge1}1/(d\varphi(d))<\infty$.
For the lower bound sum $1/n$ on squarefree integers.
We have $\nu=1$ on primes above $D$. On any interval of length
$U$, its sum on a residue class modulo $A$ with all prime
factors larger than $D$ is
$$
                    U/(A G)+O(D^4).                            \tag{3}
$$
Indeed expand the square and count by CRT. This includes $A=1$.
Sample $p\in[M,2M]$ with probability proportional to $\nu(p)$.
It suffices to bound the probability of failure by an arbitrarily
small fixed constant depending on $a_0$.

Write $g=\lceil\sqrt B/2\rceil$ and define the labels
$$
 z_n^v=y+pH+L-n+vF,\qquad v=0,1,\qquad n\in\mathbb Z.
$$
In the range $-g\le n\le J_0$, call a prime $q$ in
$(mB^2,Z/B^{10}]$ dividing a label a hit, counted once for
that label. The sum of $1/q$ in this band is
$(1/4+o(1))/\sqrt B$ by Mertens' estimate. For any index interval
$E$ in the displayed range, the total hit count $T_E$ satisfies
$$
 \mathbb E T_E=\frac{|E|}{2\sqrt B}+o(1),\qquad
 \operatorname{Var} T_E\le \mathbb E T_E+o(1).                 \tag{4}
$$
All limits here are at fixed $C_0$. Indeed $q\nmid H$, so a hit is
one congruence. For distinct primes the probability of the two
congruences is $1/(qq')+O(GD^4/M)$ by (3). The total rounding error
for the second moment is $m^{2+o(1)}GD^4/M=o(1)$. For the same
prime on distinct labels the two congruences cannot coincide on
the same side. Across sides the prime must divide a nonzero
$F+e$ with $|e|\le J_0+g$, since $F\ge m^{1.08}$. This
integer has $O(m/B)$ prime factors
in the band, of total reciprocal mass $O(B^{-3})$. There are
$O(B)$ label pairs. This proves (4). Also, for any fixed $k$,
with probability $1-o(1)$ no two hits have indices at distance at
most $k$, including two at the same index. The distinct-prime
contribution for such pairs is $O_k(\sqrt B/B)$.

Choose $C_0$ large. The expected full count is
$C_0/2+1/4+o(1)$, and the expected count between $3J_0/4$
and $7J_0/8$ is $C_0/16+o(1)$. Except with probability
$O(1/C_0)+o(1)$ the
full hit count is at most $C_0$, and there is a hit with index
between $3J_0/4$ and $7J_0/8$, by (4) and Chebyshev. Consequently
for every fixed $k$ there is a hit with
$$
       0\le n\le J_0-k,\qquad
       \text{no hit at }n-g,\ldots,n-1 .                      \tag{5}
$$
Otherwise tracing predecessors from the indicated late hit back
to a negative index requires at least $3J_0/(4g)>C_0$ hits.
We will also have no hit at $n+1,\ldots,n+k$ by the close-pair
estimate. This use of the first hit after a long empty stretch
avoids a fixed loss in the prime proportion from overlapping tails.

### The actual omission along one hit

Uniformly off a set of probability $o(1)$ the other input primes
and the far tails cause only $o(1)$ error in turns, simultaneously
for all the tests below. Here are details. For any input label
through the first $3m$ omitted slots, a prime $P<q\le m^{5/2}$
divides it with probability $\ll1/q$ by (3). For larger divisors,
the sum of their reciprocals on any single label is deterministically
$O(m^{-3/2}/B)$ by counting distinct prime factors. Thus
$$
 \mathbb E\sum_{q>P,\ q\mid z}1/q\ll 1/(PB).
$$
From [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation)
we have, with $F_P(z)=\prod_{q\le P,\ q\mid z}(1-1/q)$,
$$
 V(z)=z F_P(z)\left(1-\prod_{q>P,\ q\mid z}(1-1/q)\right)
                       -\mathbf1_{(z,\Pi)=1}
$$
where all primes in the product are distinct. Removing a
collection of primes from the product changes $V(z)$ by at most
$z$ times their reciprocal sum. The omitted slots have weights
$2^{-L-a}$ for $a\ge1$, with labels $z_{d-a}^v$ at test $d$.
The slots $a>3m$ cost $o(1)$ by $V(z)\le z$ and geometric decay. At all $d\in[1,J_0]$ the
indices $n<-g$ correspond to slots $a=d-n>g$ and cost in total
expectation $O(J_0 Z2^{-g}/(PB))=o(1)$.

On $[-g,J_0]$, any prime divisor in $(P,mB^2]$ or
$(Z/B^{10}, Z]$ costs probability $O(\sqrt B\ln B/B)=o(1)$
by Mertens' estimate and (3). For $q>Z$ the sum of expected
absolute errors in turns over all labels is
$$
 \ll J_0 Z\left(1/(Z B)+m^{-3/2}/B\right)=o(1).
$$
This follows by summing reciprocal squares and using the
deterministic bound above, since the total of the geometric
weights of any one label over $d$ is bounded. The indicator
terms are negligible. Markov's inequality gives the asserted
simultaneous errors.

A hit $(n,v,q)$ as in (5) first occurs at $d=n+1$, then
decays geometrically. Earlier hits with indices below $n-g$
cost $O(C_0 Z2^{-g}/(mB^2))=o(1)$. Hence for $1\le j\le k$
$$
 w(y+pH-n-j)=e\left(\frac{A_{n,v}}{2^j q}\right)+o(1),\qquad
 A_{n,v}=(-1)^v 2^{-L}(y+L-n+vF)F_P(y+L-n+vF).               \tag{6}
$$
The sieve factor is unchanged by adding $pH$ and omitting
$pH$ from the other factor costs $o(1)$. By the Mertens
product estimate $Z/B\ll|A_{n,v}|\ll Z$. Formula (6) uses
the actual signed omission in turns and needs no hypothesis
on $w(y-d)$.

### Prescribed semicircles

If (2) fails, then $u=A_{n,v}/(2^k q)$ lies, modulo one,
in the intersection of the $k$ conditions
$$
           \Re(\zeta_{n+j}e(2^{k-j}u))\le 2\epsilon
                         \qquad (1\le j\le k).               \tag{7}
$$
This is a union of $O(2^k)$ intervals of total measure at most
$2^{-k}+O(k\epsilon)$. At threshold zero the measure is exactly
$2^{-k}$, because each point has exactly one of its two doubling
preimages in a prescribed semicircle except for endpoints.
The extra width is bounded by the union of the changed tests.

For clarity, on a dyadic band $[Q,2Q]$ in the hit range put
$T'=|A_{n,v}|/(2^k Q)$. Uniformly $B^9\ll_k T'\le m^{o(1)}$
since $Q\le Z/B^{10}$. The map $q\mapsto u$ crosses $O(T')$ periods and
has inverse derivative of size $O(Q/T')$. Thus the real $q$
passing (7) occupy $O_k(T')$ intervals of total length
$\ll Q(2^{-k}+k\epsilon)$, with absolute leading constant.
By (3) at $A=1$ applied to the possible primes $q$, their
reciprocal mass in the band is
$$
        \ll (2^{-k}+k\epsilon)/B+O_k(T'D^4/Q).
$$
Sum the $O(\sqrt B)$ dyadic bands and $O(C_0\sqrt B)$ labels.
Using (3) again for the sampled $p$, the expected count of
hits passing (7) is $O(C_0(2^{-k}+k\epsilon))+o(1)$.
Choose $C_0$ a sufficiently large absolute multiple of
$1/a_0$, then $k$ large, then $\epsilon$ small.
The total probability of failure in (2) is then smaller than
a sufficiently small absolute multiple of $a_0$.
Since the full weight is $O(M/B)$ and every prime has weight
one, this proves (2).

## 3. Failure and the periodic model

We now apply §2 to the comparison. The reduction in this
section works for any $b=b_m\to0$ in place of $2^{-C\sqrt B}$
in (1). To prove the theorem take $a_0=\eta/10^4$ in §2 and
$C=C_0+1$.

Suppose the theorem fails. For any fixed coefficient $1/j$
in the count and in front of $C_p$, every sufficiently late
cell then fails. Using increasing bit thresholds take
$c_m\downarrow0$ slowly enough that every late cell fails
for $c_m$ in both places. In each cell at least a $\delta$
fraction of the retained pairs have more than an $\eta$
fraction of their legal primes admitting some failing scale
and prescription. Fix such witnesses.

For each failing pair pass to a family $\mathcal P$ of the
failed primes with a common short cutoff $L$, and with the
ratio of largest to smallest $pN_p$ at most $1.01$, where
$N_p$ is the row count at the chosen scale. There are at
most two cutoffs and the products span a ratio below three,
so $120$ multiplicative intervals suffice for the products.
The prime number theorem and the $O(m^2/B)$ exclusions from
legality give $|\mathcal P|\ge 2a_0 M/B$ for large $m$.
The row means $\mathcal A_p f(t)=\mathbb E_r f(t+2rh)$ below
always use their own $N_p$.

For each prime choose a maximal $H$-separated set of successes
and mark intervals of radius $H$ about its points, intersected
with $I$. Write $B_p$ for their union. This covers every
success with $o(K)$ intervals, uniformly in the witnesses.
In particular $|B_p|=o(KH)=o(N_p)$, and any one residue
modulo $H$ meets $B_p$ in $o(K)$ sites. At an unmarked
start some reference has actual cosine mean at least
$\rho-o(1)$, with $\rho=\exp(-1/(8\ln2))$. This follows from
failure of (1), boundedness of $C_p$ and the
[uniform omission estimate](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation).

We use the periodic model of
[Programmed §2](paired-intact-programmed.md#2-the-high-cosine-model),
including its transfer across cells. For this step only the
unmarked high cosine estimate and the small loss to marks
on each translated progression are used. Indeed with
$D=M\max_{p\in\mathcal P}N_p$ and $1\le u\le2M$ the loss in
a test on a class of step $uH$ is bounded by
$O(u\max_p|B_p|/D)=o(1)$. The positive fractions of pairs
and primes needed there are retained throughout all late
cells. Thus for each such pair there is a single model
$Z^*(t)=e(2^tk/((2^H-1)(2^{2H}-1)))$ with trivial parity.
In detail put
$$
 \begin{aligned}
 U(t)&=e(Z_\infty(t))/Z^*(t),&
 F_p(t)&=Z^*(t+h)/Z^*(t),\\
 x_p(t)&=U(t+h)/U(t),&
 l_p(t)&=|1-x_p(t)|,\\
 w(t)&=e(Z_L(t)-Z_\infty(t)),&
 w_p(t)&=w(t+h)/w(t).
 \end{aligned}
$$
We have $F_p(t+h)=F_p(t)$ and, uniformly on strict concentric
interiors of $I$,
$$
 \begin{aligned}
 \mathcal A_p e(D_L)(t)&=\rho F_p(t)+o(1),&
 \mathcal A_p w_p(t)&=\rho+o(1),\\
 T_i(t)&=D_\infty(t+ih)-D_m(t+ih)=O(1/B),&
 x_p(t+1)&=x_p(t)^2,\\
 e(Y_{r,i}(t))&=x_p(t+2rh)\overline{x_p(t+ih)},&
 e(U_{r,i}(t))&=w_p(t+2rh)e(T_i(t)).
 \end{aligned}                                                 \tag{8}
$$
In particular both $U$ and $w$ are common to all retained
primes in the pair. The reference witnessing failure at
$t\notin B_p$ has $x_p(t+ih)=1+o(1)$ by the first estimate
and the high cosine bound. Hence
$$
                 \min(l_p(t),l_p(t+h))=o(1)
                        \qquad (t\notin B_p).                 \tag{9}
$$

### Removing the discrete term before summation

Write $R=2N_p-1$ and $d'=\lceil\log_2 N_p\rceil$ at each
prime. Put
$$
 \begin{aligned}
 D_p^0(t)&=l_p(t)^2/2,& u(t)&=\min(1,|1-w(t)|),\\
 E_p(t)&=2(u(t)+u(t+h))l_p(t),&
 J_p(t)&=\Re(w_p(t)(1-x_p(t))),\\
 P_p(t)&=\max_{a\in\mathcal L_p(t)}l_p(t+2ah)
                          +l_p(t-d')+l_p(t-d'+2Rh).
 \end{aligned}
$$
We claim
$$
 \begin{split}
 \mathcal A_p\big((D_p^0-b)_+-E_p\big)(t)\le{}&
        2\mathbf1_{B_p}(t)\\
       &+o(1)\big(\mathcal A_p l_p(t)+l_p(t)+l_p(t+h)+P_p(t)\big).
 \end{split}                                                   \tag{10}
$$
The parentheses dominate $C_p(t)$ up to an absolute factor
by (8). At an unmarked start write $Q_i=\overline{x_p(t+ih)}$
for the witnessing reference and
$\Gamma_p=\mathcal A_p(w_p(x_p-1))$. Then
$$
 -g_{i,p}=\Re\big(e(T_i)Q_i\Gamma_p+
                         e(T_i)(\mathcal A_p w_p)(Q_i-1)\big).
$$
The second term has real part at most $o(1)l_p(t+ih)$ by
(8) and $\Re(Q_i-1)\le0$. The first differs from
$\Re\Gamma_p=-\mathcal A_p J_p$ by $o(1)\mathcal A_p l_p$.
Failure of (1) therefore bounds $\mathcal A_p J_p$ by $b/N_p$
plus the vanishing-coefficient term in (10).

As in [Discrete §4](paired-intact-discrete.md) put
$\tau_b(v)=v-\min(b,v_+)$. For any real $v_j$,
$$
               \sum_j\tau_b(v_j)\le(\sum_j v_j-b)_+.
$$
If the sum of positive parts is at most $b$ the left side
is nonpositive, and otherwise we subtract at least $b$.
We have $J_p\ge D_p^0-E_p$ by the triangle inequality.
Since $\tau_b$ is nondecreasing and one-Lipschitz,
$\tau_b(J_p)\ge(D_p^0-b)_+-E_p$.
Applying the inequality to the $N_p$ actual rows removes
$b/N_p$ completely. On a mark use $D_p^0\le2$. This proves
(10).

## 4. A last large change

Let $I'$ and $J$ be the middle three quarters and middle
half of $I$, respectively. For $s\bmod H$ use
$$
 [f_p]_s=\sum_{\substack{t\in I'\\t\equiv s\bmod H}}
       \alpha(t)\mathbb E_p f_p(t),\qquad
 \alpha(t)=\exp(-\operatorname{dist}(t,J)/(10^4T)),\qquad
 \mathcal L_*=\max_s[l_p]_s ,
$$
where $p$ is uniform on $\mathcal P$. We record explicitly
how the estimates of
[Programmed §3](paired-intact-programmed.md#3-a-bound-on-every-residue-class)
apply. On a maximizing residue (10) gives
$$
 e^{-.001}[(D_p^0-b)_+]_s
     \le e^{.001}[E_p]_s+o(\mathcal L_*)+o(K).               \tag{11}
$$
All row translations preserve the residue and have size at
most $9T$. The weight ratios are between $e^{-.001}$ and
$e^{.001}$ and end strips cost $O(X^{-90})$. The maximum in
$P_p$ is bounded by summing over the prescribed rows and
changing to their addresses, with multiplicity at most
$b_0$. The two other terms translate to $s-d'$, with at
most two possible values of $d'$ since $\max N_p/\min N_p<2$.
Split the primes by this residue and restore the full prime
mean by positivity. Thus
$[P_p]_s\ll_{b_0}\mathcal L_*+O_{b_0}(X^{-90})$.
The mark term is $o(K)$ by §3.

Define the exceptional vertices as in Programmed by
$$
 \begin{aligned}
 B_1^*&=\{z:\Pr_p(z-h\in B_p)>.05\},\\
 B_2^*&=\{z:\Pr_p(z-h\in B_1^*\ \text{or}\ z+h\in B_1^*)>.1\},
        &\mathcal B&=B_1^*\cup B_2^* .
 \end{aligned}
$$
The two estimates (12) of Programmed give
$$
 [D_p^0]_s\ge .49\mathcal L_*-O(X^{-90}),\qquad
 [E_p]_s\le .32\mathcal L_*+o(K).
$$
The first uses doubling at a maximizing residue. The second
uses (9), the common $w$, and the per-residue bound on
$B_p$, also after translations by $\pm h$. Each marking
interval here can meet a residue three times instead of
once, which still costs $o(K)$ throughout that proof.
In particular the total weighted count for $\mathcal B$
on each residue and its translated counts are $o(K)$ by
Markov's inequality as in (10) of Programmed. No estimate
for the total over residues is needed. Now
$\min(D_p^0,b)\le\sqrt{b/2}\,l_p$, so (11) implies
$$
                        \mathcal L_*=o(K).                   \tag{12}
$$

### From an edge to one of its endpoints

Partition the line into boxes of $H$ consecutive integers
with arbitrary origin. Only $o(K)$ boxes meet $\mathcal B$.
Indeed a box meeting $B_1^*$ has probability above $.05$ of
meeting a mark after translation by $-h$, and each mark meets
at most three boxes of the translated partition. Apply the
same argument with both translations for $B_2^*$, using that
the steps are multiples of $H$.

As in [Programmed §4](paired-intact-programmed.md#4-locating-the-large-chords),
at any fixed threshold $\theta>0$, an edge with $l_p(z)>\theta$
in $J$ with padding $T$ must have an endpoint in $\mathcal B$.
Otherwise (11) there costs $\gg_\theta M$ in the sum of
$\mathbb E_p D_p^0$ over a fixed multiple of $M$ spatial
indices on one residue, with weight one throughout. This is
impossible by (12) and $D_p^0\le l_p$.

For $A(z)=\mathbb E_p l_p(z)$ and $\tau=10^{-5}$ we therefore
have, with padding $2T$,
$$
 \begin{gathered}
 A(z)>\tau\quad\Longrightarrow\quad z\in\mathcal B,\\
 l_p(z)>.01\quad\Longrightarrow\quad
                        \max(A(z),A(z+h))>\tau .              \tag{13}
 \end{gathered}
$$
For the first implication a fixed positive fraction of
neighbors have chord above $\tau/2$. If $z\notin\mathcal B$
these neighbors are in distinct exceptional boxes, impossible
since there are $o(K)$ of them and $|\mathcal P|\gg_\eta K$.
For the second, at a vertex with $A\le\tau$ at least $.99$
of the positive prime moves change $U$ by at most $.001$.
Only $o(1)$ of these moves can reach $B_1^*$ by the box count.
From any remaining destination, (9) gives a second move
of suitable sign with change $o(1)$ for at least $.95$ of
the primes. By the prime collision estimate in Programmed §3
the resulting destinations occupy $\gg M$ spatial indices
and their values are within $.002$ of the initial value.
If both endpoints had small $A$, (11) of Programmed would
again contradict (12).

### The common outgoing phases

We claim that throughout the middle three fifths of $J$,
$$
                         l_p(z)\le .1\qquad(p\in\mathcal P).
                                                                    \tag{14}
$$
Suppose on a subsequence there is a violation. By (13)
some nearby vertex has $A>\tau$. To its right there is an
interval of length $50T$ free of such vertices and still
with padding $50T$ in $J$. Indeed each exceptional box
meets at most two tiles in a disjoint tiling of that length
and $KT=o(X)$ by the prime number theorem. Take $y$ to be
the last vertex with $A(y)>\tau$ before that interval.
By (13),
$$
      l_p(z)\le .01\qquad(y<z\le y+30T,\ p\in\mathcal P).
$$
Exact doubling of centered arguments without wrapping now
gives $l_p(z)\ll2^{-T}$ for $y<z\le y+20T$.

Since $x_p(y)^2=x_p(y+1)$ and $A(y)>\tau$, at least one
$x_p(y)$ is $-1+O(2^{-T})$. Moreover, for any two retained
primes $p,p'$ and $0\le d\le J_0$,
$$
           x_p(y-d)=x_{p'}(y-d)+O(2^{-T}).
$$
Indeed take the two paths from $y-d$ to $y-d+(p+p')H$.
Both second edges start strictly to the right of $y$, so
their ratios are within $O(2^{-T})$ of one. Fixing $p'$ and
writing $x_d=x_{p'}(y-d)$ gives
$$
         x_0=-1+O(2^{-T}),\qquad |1-x_d|\gg 2^{-d}           \tag{15}
$$
by forward doubling. This argument aligns the outgoing phases
even when the inverse branches of doubling are arbitrary.

## 5. Placing the change near the first row

Use boxes centered on $y+aH$, $a\in\mathbb Z$. There are
$o(K)$ boxes meeting $\mathcal B$. Each nonzero index $a$
with $|a|\le 10MK$ has only $O(1)$ prime divisors in $[M,2M]$.
Delete all retained primes dividing any such index of a box
meeting $\mathcal B$. This costs $o(K)$ primes. For each
remaining prime and $-2K\le j\le-2$ the boxes at $jp$ and
$(j+1)p$ are both free of $\mathcal B$. Throughout ordinary
offsets $|s|\le H/4$ we have $l_p(y+jh+s)\le .01$ by the
edge estimate in §4. Doubling gives
$$
 l_p(y+jh-d)\ll2^{-H/5}\qquad
      (-2K\le j\le-2,\ 0\le d\le J_0).                       \tag{16}
$$
For $1\le j\le 2N_p$ the same bound follows from the
interval to the right of $y$, since $2N_ph\le 5T$.

Apply (2) with the prescribed directions
$$
             \zeta_d=\overline{w(y-d)}\frac{1-x_d}{|1-x_d|}.
$$
The common cutoff and (15) make these directions independent
of the tested prime. By the size of $\mathcal P$, a retained
prime satisfying (16) and an offset $1\le d\le J_0$ give
$$
                   J_p(y-d)\ge(\epsilon/2)l_p(y-d).            \tag{17}
$$
Here the error in replacing $x_d$ by $x_p(y-d)$ is $O(2^{-T})$,
negligible even relative to the lower bound in (15).

Fix this prime, use its $N,R,d'$ and take the $K$ sources
$$
                       t=y-d-2rh,\qquad N\le r<N+K .
$$
The receiver at row $r$ is $y-d$. Every other row $r'$
has receiver index $j=2(r'-r)$ in one of the two ranges
of (16). The starts have separation $2h$. The placement
near $N$ matters here. Only the indices to the left of
$y$ require avoiding prime divisors of exceptional box
indices, and these indices are polynomial in $m$.

Discard a source if a chord at any required address
$$
    t,\quad t+h,\quad t+2ah\ (a\in\mathcal L_p(t)),\quad
                     t-d',\quad t-d'+2Rh
$$
exceeds $2^{-H/5}$. Within $\lfloor H/3\rfloor$ forward
steps such a chord must exceed $.01$, since otherwise its
centered argument doubles without wrapping. All addresses
and advances have padding $T$ in $J$. Thus the offending
addresses are covered by the $o(K)$ exceptional boxes and
their translates by $-h$, enlarged backwards by $H/3+1$.
The displayed addresses lie in at most two fixed residues
modulo $h$. Each enlarged box therefore contains $O(1)$
possible addresses. By the prescription condition in §1
and injectivity of each fixed translation, only $o(K)$
starts have been removed. This also covers a prescription
of the last row itself.

For each remaining start write $l=l_p(y-d)$. Equations
(8), (16) and (17) give for both references
$$
 \begin{aligned}
 N g_{i,p}(t)&=J_p(y-d)+O(l/B+N2^{-H/5})\ge(\epsilon/3)l,\\
 N C_p(t)&\ll l+N2^{-H/5}\ll l .
 \end{aligned}                                                 \tag{18}
$$
Indeed all but the selected row have discrepancy
$O(2^{-H/5})$. On the selected row
$e(Y_{r,i})=x_p(y-d)+O(2^{-H/5})$, so rotating its contribution
by the reference tail $e(T_i)$ costs $O(l/B+2^{-H/5})$.
The extra prescribed discrepancies are $O(2^{-H/5})$.
By (15) we have $l\gg 2^{-J_0}$ and $2^{-C\sqrt B}=o(l)$.
Thus (1) holds with coefficient $c_m$ at $(1-o(1))K$ starts
separated by $2h$. This contradicts the chosen failure and
proves (14).

### Overlap of cells

For completeness, as in
[Programmed §7](paired-intact-programmed.md#7-the-last-row-and-the-two-counts),
choose one failing pair and retained prime in each sufficiently
late cell. Both $t$ and $t+2Rh$ lie in the middle three fifths
of $J$ for $2.59X\le t\le 2.60X$, since $2Rh=o(X)$. By (8),
(14) and the identity in §1,
$$
 \|2^t A_X S\|<1/3,\qquad
 A_X=(2^F-1)(2^h-1)(2^{2Rh}-1)=2^{o(X)} .
$$
Here $F=o(X)$ for the retained pairs by Fixed Linear (2).
Take $a_X=\lceil2.59X\rceil$ and $b_X=\lfloor2.60X\rfloor$.
The nearest integers to $2^t A_X S$ double exactly since
the integer error in the doubling identity has absolute
value below one. This gives an approximation to $S$ with
denominator $2^{a_X}A_X$ and error at most $2^{-b_X}/A_X$.
For the next cell $X'\le1.0001X$, hence $b_X-a_{X'}\gg X$.
The difference of the approximations multiplied by
$2^{a_{X'}}A_X A_{X'}$ is an integer of magnitude $o(1)$.
All late approximations therefore agree, forcing rationality.
In that case all complete discrepancies eventually vanish,
and both gains, $\chi_p$ and $C_p$ are zero everywhere.
This contradicts failure and proves the theorem.

## 6. What a fixed discrete coefficient would require

Here is a necessary condition for failure of the stronger
statement with some fixed positive coefficient in place of
$2^{-C\sqrt B}$. It concerns the unchanged omission at one
site and its two prime neighbors. Suppose for fixed
$\eta,\delta,b_0$ that **no** choice of the two fixed positive
coefficients in that statement works. Take the contrary
sequence in §3 with $b_m=c_m\to0$ sufficiently slowly.
Sections 3 and 4 before (14) still apply. There must be
violations of (14) in arbitrarily late cells, by the overlap
argument in §5. At each such violation choose $y$ as in §4.

For all but $o(K)$ primes in $\mathcal P$, both signs
$\sigma=\pm1$, and each fixed $d\ge0$, we must have
$$
 \Re\left[
  \overline{w(y-d)}\,w(y+\sigma h-d)(1-x_d)
 \right]\le o(1).                                             \tag{19}
$$
The error is uniform on any fixed finite range of $d$.
For $\sigma=1$, use the same sources as in §5 without
testing (17). If (19) failed by a fixed amount then (18)
would again supply $(1-o(1))K$ successes.

For $\sigma=-1$ we first compare the incoming edge to the
outgoing one. For any prime surviving the box deletion of
§5, the box at $-p$ is free of $\mathcal B$. Except for
$o(K)$ further primes we can choose a larger retained prime
$q$ such that the box at $q-p$ is also free. Indeed at most
$o(K)$ choices of $q$ are forbidden for each $p$, so omit
that many largest primes and one more. Use the path of
indices
$$
                  -p,\quad q-p,\quad q,\quad q+p,\quad p
$$
with vertices $y-d+jH$. The first edge is small by the
two free boxes and doubling, as in (16). All others are
small by §4 since both endpoints lie strictly to the right
of $y$. Thus
$x_p(y-h-d)=\overline{x_d}+o(1)$.
Use sources $t=y-h-d-2rh$, $N\le r<N+K$. Apart from
index $-1$ the receiver indices $2(r'-r)-1$ still lie in
the two ranges of (16), and the same removal of $o(K)$
sources handles the references and prescriptions. Taking
the conjugate inside the real part of $J_p(y-h-d)$ gives
(19).

### A condition on the true input at the center

The neighbor terms almost double over fixed ranges. For
each fixed integer $s$ and either sign, outside $o(K)$
primes,
$$
         2^{-L}\Delta_F V(y+\sigma h+L+s)=o(1).                \tag{20}
$$
Indeed (3) applies with either sign of the coefficient of
$p$. For each of the two labels the weighted probability
of any divisor prime in $(P,Z]$ is $O(1/\sqrt B)$, and
larger primes contribute $o(1)$ in mean by the reciprocal
square estimate of §2. Since the total weight is $O(K)$
and each prime has weight one, this proves (20).

Pass to a subsequence and a choice of surviving primes for
which (19) and (20) hold on every fixed finite range and
all displayed phases converge, using a diagonal choice.
Suppose also that at the **central** input we have
$$
             \|2^{-L}\Delta_F V(y+L+1-d)\|=o(1)
                           \qquad(d=0,1,2,\ldots).            \tag{21}
$$
If this fails there is already a nonvanishing turn from
one fixed central input along a subsequence. Under (21),
for either sign write the limits as
$$
 T_d=\lim\overline{w(y-d)}w(y+\sigma h-d),\qquad
 Q_d=\lim\overline{w(y-d)}w(y+\sigma h-d)x_d
                                    \qquad(d\ge0),
$$
and define $T_{-1}$ by the same formula for $T_d$ at $d=-1$.
The exact identity
$$
 w(z+1)=w(z)^2 e(2^{-L}\Delta_F V(z+L+1))
$$
and (20)–(21) give $T_{d-1}=T_d^2$ for $d\ge0$ and
$Q_{d-1}=Q_d^2$ for $d\ge1$. Moreover
$$
       Q_0=-T_0,\qquad Q_d\ne T_d,\qquad
                    \Re Q_d\ge\Re T_d\qquad(d\ge0)
$$
by (15) and (19). In particular, if $T_{-1}=1$ then
$Q_d=1$ for every $d\ge0$. Indeed $T_0$ must be $-1$.
Whenever $Q_d=1$, a value $Q_{d+1}=-1$ would force
$T_{d+1}=-1$, impossible.

Thus, for a sign with agreement of the two omitted phases
one step after $y$, condition (21) forces the entire preceding
omitted ratio to match the inverse complete change at every
fixed offset. Without that agreement there is still a
restriction. Either the real parts agree at every $d$,
forcing $T_{-1}=-1$ since $Q_0=-T_0$, or from the first
strict inequality onward $Q_d$ follows the square roots
with positive real part. In fact strict inequality at $d$
gives $|\Re Q_{d+1}|>|\Re T_{d+1}|$ by squaring, so (19)
forces $\Re Q_{d+1}>0$ and another strict inequality.
This gives $|1-Q_d|=O(2^{-d})$ in the latter case.
These are necessary restrictions. The proof of (1) uses
a growing range of offsets and assumes neither (21) nor
agreement of the two omitted phases.
