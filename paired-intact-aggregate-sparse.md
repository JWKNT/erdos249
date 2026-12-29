# Sparse supports for the single-congruence law

Fix any legal step, gap, row and reference in
[Aggregate Law §1](paired-intact-aggregate-law.md). Put $M=\sqrt X$
and allow every **integer** cutoff in $.01M\le D\le.011M$.
We retain the original odd pairing and frequency one.
Use $I,K=5m,Q=2^K,\mathcal B,\theta_t,c_t,Y_t,R,Z,z_t$
as there, displaying $D$ when useful. In particular
$$
 \theta_t-c_t/Q\equiv Y_t+z_t\pmod1,\qquad
 Y_{t+1}\equiv2Y_t\pmod1,\qquad Q(2z_t-z_{t+1})=R(t+K+1).
$$
For a subset $S\subset I$, define $T_*,C_*,W,\mu_*,s$ as
in Aggregate Law with independent fair bits only on $S$.
Thus $W$ sums the actual discrepancies against those bits
and $s=\|z|_S\|_2/2$ is the true unconditional tail
standard deviation.

**Theorem.** Except at $o(M)$ cutoffs, we can choose
$|S|=O(m)$, depending on the trial and cutoff, such that
$s=X^{.5+o(1)}/Q$ and uniformly for residues $b$ and
circle arcs $A$ of length $u$,
$$
 \Pr(C_*=b)=\frac{1+O(X^{-40})}Q,\qquad
 \Pr(T_*\in A\mid C_*=b)\ll u/s+m^{-1/2}.
$$
This support order is optimal since positive probability for
every residue requires at least $K$ bits.

For any $L\to\infty$ with $L\le\ln m$, we can instead
take $|S|\ll mL^2$ with the same scale and congruence law and
$$
 \Pr(T_*-b/Q\in A\mid C_*=b)
   =\Pr(W+\mu_*+s\mathcal N\in A)
        +O\big(L^{-1/5}\min(1,u/s)+(mL)^{-1/2}\big).
$$
Here $\mathcal N$ is standard normal independent of the
unconditional $W$. In particular the Gaussian upper bound
of Aggregate Law (3) holds to error $o(\min(1,u/s))$ for
$u\ge s/\sqrt m$. Exact agreement of the actual and omitted
units is compatible with these conclusions.

## 1. Isolating a cutoff jump

Let $\nu_0=ih$ be the first exponent of $\mathcal B(T)$,
of coefficient $-1$. Put $J=100m$. Partition the cutoff
band into blocks of length $\lfloor X^{.49}\rfloor$,
dropping a final incomplete block. In any interval in
one block of length $X^{.35}$ or greater, there are
$\gg X^{.35}$ squarefree jumps $d$ satisfying the following
isolation property. Take all consecutive quotients $u$
for which $n=du-\nu_0$ is in the middle half of $I$,
an interval of length $\asymp M$ at $u\asymp M$.
Outside $o(M)$ exceptions we have
$$
   d'\mid n+\nu+a,\qquad d'\text{ in the block},
       \quad \nu\in\operatorname{supp}\mathcal B,\quad |a|\le3J
       \quad\Longrightarrow\quad (d',\nu,a)=(d,\nu_0,0).
$$
Indeed discard $d$ dividing a nonzero $\nu-\nu_0+a$,
costing $X^{o(1)}$ indices by the divisor bound.
All other exponents are farther than $3J$ from $\nu_0$
by the parameter ranges. Use the elementary squarefree
count with error $O(X^{.25})$. For each remaining $d$
the other divisors remove at most
$$
   O\left(m\sum_{d'\ne d}(1+(d,d'))\right)=X^{.49+o(1)}
$$
quotients, by summing over divisors of $d$ dividing
the differences $d'-d$.

Write $x_D(t)=(\theta_{D,t},c_{D,t}/Q)\in\mathbb T^2$.
At $t=n-j$, $1\le j\le J$, all $x_D(t)$ on the same
side of $d$ agree up to $O(X^{-40})$ in either coordinate.
Across the jump their difference is up to overall sign
$$
    g(u,j)=\big(u2^{-j},\ \mathbf1_{j\le K}u2^{-j}\big)           \tag{1}
$$
with the same precision. Indeed the second coordinate
uses the first $K$ residual slots and the first is
$Y_t+Z_D(t)$ modulo one. The only changed term through
slot $2J$ is the isolated contribution at slot $j$.
All later terms together cost $O(X^{-40})$ by geometric
decay and the trivial polynomial bound.

## 2. Measuring one jump

Take the integer frequency set
$$
       \Omega=\{(\ell,k):|\ell|\le X^{10},\
                              -Q/2<k\le Q/2,\ k\ne\ell\}.
$$
There is a probability law on $j\in[1,J]$, the same for
every $d$ and every frequency, such that with $u$ uniform
among retained quotients at $d$ independently of $j$,
$$
       \mathbb E_{u,j}\|\ell g_1(u,j)-k g_2(u,j)\|^2
                              \gg 1\qquad ((\ell,k)\in\Omega).
                                                                    \tag{2}
$$

Indeed give half the mass to $j=K$ and half to the
uniform law on $[1,J]$. Put $v=v_2(\ell-k)$.
For $1\le K-v\le m/4$, at $j=K$ the reduced denominator
of $(\ell-k)2^{-j}$ is between $2$ and $2^{m/4}$.
Thus the mean square is bounded below by an absolute
constant, by complete periods. For $K-v>m/4$ use instead
all $v<j\le v+m/4$, giving the same bound at $\gg m$
slots. If $v\ge K$, then $|\ell|\ge Q/2$. For
$\log_2|\ell|+.1m\le j\le \log_2|\ell|+.2m$, all
in $(K,J]$, the coefficient $\ell 2^{-j}$ has absolute
value between $2^{-.2m}$ and $2^{-.1m}$. Geometric
summation on the interval of quotients gives the bound
on each of these $\gg m$ slots. The removal of $o(M)$
quotients does not affect any of these estimates.

## 3. Triangular separation and minimax

For a probability measure $\lambda$ on $\Omega$ and
$x\in\mathbb T^2$ write
$$
            N_\lambda(x)=
           \left(\mathbb E_\lambda\|\ell x_1-k x_2\|^2\right)^{1/2}.
$$
This satisfies the triangle inequality. It is
$O(X^{10})$-Lipschitz. By (2) the mean square of
$N_\lambda(g(u,j))$ is at least an absolute constant
$c_0>0$, independent of $\lambda$.

Choose an absolute $\delta>0$ with $2000\delta<\sqrt{c_0}$.
Call a cutoff bad if some $\lambda$ satisfies
$N_\lambda(x_D(t))<\delta$ for all but at most $m^{10}$
positions $t$ in $I$. Suppose one block contains
$N=\lceil X^{.1}\rceil$ bad cutoffs separated by at least
$2X^{.35}$. Order them as $D_1<\cdots<D_N$, fixing
witnesses $\lambda_i$.

Between $D_i$ and $D_{i+1}$ take one isolated jump $d$
as in §1. Choose $u,j$ such that $t_i=du-\nu_0-j$
avoids the exceptional positions of **all** witnesses and
$$
                N_{\lambda_{i+1}}(g(u,j))\ge\sqrt{c_0/2}.
$$
Indeed at any fixed $j$ the union removes at most
$Nm^{10}=o(M)$ choices of $u$, so this follows from (2).
For $a_i=x_{D_i}(t_i)$ this gives
$$
    N_{\lambda_{i+1}}(a_i)>1000\delta,\qquad
    N_{\lambda_{i+1}}(a_h)\le2\delta \quad(i<h<N).               \tag{3}
$$
The first follows by subtracting the small label at
$D_{i+1}$ and using (1). The second holds because $D_{i+1}$
and $D_h$ are both before the chosen jump at $t_h$.

Consider sums of exactly 300 distinct $a_i$. Any two
different subsets have sums separated by more than
$\delta$ in some $N_{\lambda_{i+1}}$: take their first
differing index $i$. In (3) there are fewer than 600
later terms, each in fact bounded by $\delta+O(X^{-30})$
by (1), so their total cannot erase that difference.
Thus the sums are separated by $\gg X^{-10}$ on the torus.
There are $O(X^{20})$ such points, whereas
$\binom{N-1}{300}\gg X^{30}$, impossible.

Hence each block contains $O(X^{.45})$ bad cutoffs by
a maximal separated subset, giving $o(M)$ overall.
At every remaining cutoff, after deleting **any** set of
at most $m^{10}$ starts, for each $\lambda$ some surviving
$t$ has $N_\lambda(x_D(t))\ge\delta$. More quantitatively,
if at most $m^{10}/2$ are deleted then at least $m^{10}/2$
such starts survive.

After at most $m^{10}/2$ deletions, finite minimax gives a probability law on the
surviving starts with atoms $\le 3m^{-10}$ under which
every frequency has mean squared distance at least
$\delta^2$. Use the payoff $\|\ell\theta_{D,t}-kc_{D,t}/Q\|^2$
and the convex hull of uniform laws on
$\lfloor m^{10}/2\rfloor$ survivors. Indeed for every
frequency distribution there is such a uniform law
meeting the bound, by the preceding paragraph.

Draw $C m$ independent starts with this law, for a large
enough absolute constant $C$. The probability of any
repetition is $O(C^2m^{-8})$. By Chernoff and a union over
$O(X^{15})$ frequencies, some set $S_0$ so obtained satisfies
$$
          \sum_{t\in S_0}\|\ell\theta_{D,t}-k c_{D,t}/Q\|^2
                   \ge 100m\qquad ((\ell,k)\in\Omega).        \tag{4}
$$
Consequently on $S_0$ or any larger set $S$,
Fourier inversion as in Aggregate Law §4, writing
$P_S(v)=\prod_{t\in S}\frac{1+e(v_t)}2$, gives
$\Pr(C_*=b)=(1+O(X^{-40}))/Q$ for every residue, and
for $|\ell|\le X^{10}$
$$
  \mathbb E[e(\ell(T_*-b/Q))\mid C_*=b]
    =\mathbf1_{-Q/2<\ell\le Q/2} P_S(\ell Y+\ell z)
                      +O(X^{-40}).                             \tag{5}
$$
Thus the Fourier diagonal already holds with $O(m)$ starts.

## 4. Retaining the scale of the real tail

Take $W_t=Q|z_{D,t}|$. Outside another $o(M)$ cutoffs,
$$
      \#\{t\in I:W_t\ge c_1 M\}\ge X^{.8},\qquad
                          \max_{t\in I} W_t\le M X^{o(1)}        \tag{6}
$$
for an absolute $c_1>0$. The upper bound is the usual
divisor bound on $R_D$ through $10m$ further slots and
geometric decay thereafter. For the lower bound, take
two cutoffs in one block separated by at least $2X^{.35}$.
At $\gg X^{.35} M$ positions $t=du-\nu_0-K-1$ as
in §1 at jumps between them, the values of $R_D(t+K+1)$
differ by $\pm u$ with $u\gg M$. These positions are disjoint
by isolation. Since $R_D(t+K+1)=Q(2z_{D,t}-z_{D,t+1})$,
at least one cutoff satisfies the lower bound in (6).
Thus its failures have diameter at most $2X^{.35}$
in each block, proving (6).

In the rest of the proof allow any integer
$L_0\le L\le\ln m$ with $L_0$ a sufficiently large
absolute constant. Taking $L=L_0$ will give the first
assertion.
Call $t$ stable if its run of length $L$ lies in $I$ and
$W_{t+j}\le2W_t$ for $0\le j<L$. Choose the highest
dyadic band $[H,2H)$ with $H=c_1 M2^i$, $i\ge0$, having
at least $m^4$ stable positions. To justify this, starting
at any position of height at least $c_1M$, follow successive
failures of stability, increasing the position by at most
$L$ and more than doubling the height, until reaching a
stable position or one of the last $L$ starts of $I$.
There are $O(m)$ bands by (6), and each final position
accounts for $O(mL)$ initial positions. Thus the band
exists by (6), and the total number with $W_t>4H$ is
$O(mL(m^5+L))=o(m^{10})$.

Choose $mL$ disjoint runs of length $L$ beginning at stable
positions of this band, possible greedily. Delete all their
positions and all positions of height $>4H$ when choosing
$S_0$ in §3, at a cost below $m^{10}/2$.
Trim the runs to a common length in $[L/2,L]$ and use
their union together with $S_0$ as the final support $S$.
We may arrange for the last $J'=\lceil10\ln L\rceil$ places
in each run, together with $S_0$, to form a set $E$ with
$$
                 \sum_E W_t^2\ll L^{-.8}\sum_S W_t^2.
$$
Indeed the contribution from $S_0$ is $O(mH^2)$,
negligible since the first places alone give $\ge mL H^2$.
If every common length in steps of $J'$ between $L/2$
and $L$ gave final-window fraction $> L^{-.8}$, the
energy would grow by a factor
$\exp(\Omega(L^{-.8} L/J'))> 32 L$, impossible since
all heights are $\le4H$.
This gives the claimed size and scale and
$$
         \max_S |z_t|/s\le8/\sqrt{mL}.                        \tag{7}
$$

## 5. Comparing characteristic functions

Write $x=|\ell|s$. For $x\le c\sqrt{mL}$ with $c>0$ a
small absolute constant, we have $|\ell|<Q/2$ and
$$
             |P_S(\ell Y+\ell z)|\le e^{-c' x^2}.              \tag{8}
$$
Indeed use the edges $(t,t+1)$ within the trimmed runs.
By §4 and the triangle inequality,
$$
  \left(\sum_{\rm edges} |2z_t-z_{t+1}|^2\right)^{1/2}
     \ge 2\left(\sum_{S\setminus E}z_t^2\right)^{1/2}-2s
     \ge s .
$$
Each $\ell(2z_t-z_{t+1})$ has absolute value below $1/2$
by (7). Thus $x\le3(\sum_S\|\ell(Y_t+z_t)\|^2)^{1/2}$
by doubling. The cosine bound gives (8).

For $x\le L^{.05}$ we claim
$$
 P_S(\ell Y+\ell z)
   =P_S(\ell Y)e(\ell\mu_*)\exp(-2\pi^2x^2)
                       +O(x L^{-.3}).                          \tag{9}
$$
Write $y_t=\|\ell Y_t\|$ and $y=(\sum_S y_t^2)^{1/2}$.
The telescoping difference between the left side and
$P_S(\ell Y)P_S(\ell z)$ is
$$
        \ll \exp(-2(y-2x-1)_+^2)\sum_S y_t|\ell z_t|.
$$
In each term the changed factor costs $\ll y_t|\ell z_t|$
as in Aggregate Law §4. On all other indices the cosine
bound applies to the pure or perturbed $Y$ factors, whose
distance vector has norm at least $y-2x-1$ by the triangle
inequality, including the loss of one omitted index.

The sum over $E$ is $O(xy L^{-.4})$. On the runs remove
also the at most $64y^2$ places with $y_t>1/8$ and their
$J'$ immediate predecessors in the same run, for a further
cost $O(x J' y^2/\sqrt{mL})$ by (7). On the remaining
positions $y_t=2^{-J'} y_{t+J'}$ by doubling, so their
sum of products is at most $2x y\,2^{-J'}$ by Cauchy.
Using $y^a\exp(-2(y-2x-1)_+^2)\ll(1+x)^a$ for $a=1,2$
gives the claimed error. Finally the fourth-order remainder
in the log cosine expansion for $P_S(\ell z)$ is
$O(x^4/(mL))$, also admissible. This proves (9).

## 6. Local intervals

Set $n=\lfloor c\sqrt{mL}/(2s)\rfloor$. To bracket an arc
indicator let $F_n(t)=\sin^2(\pi nt)/(n\sin^2(\pi t))$
be the Fejér kernel and put
$$
 K_n=F_n^2/\int F_n^2,\qquad
 D_n(t)=(F_n(t)+F_n(t-1/(2n)))/n.
$$
Then $K_n(t)\ll n(1+n\|t\|)^{-4}$ by $\int F_n^2\asymp n$,
and $D_n(t)\gg(1+n\|t\|)^{-2}$ by the complementary
numerators. Thus for a sufficiently large absolute $C$,
$$
             \mathbf1_A*K_n \ \pm C\sum_{a\in\partial A}D_n(t-a)
$$
bound the indicator from above and below, by integrating
the tail of $K_n$ past the distance to the nearer endpoint.
Both tests have degree at most $2n$ and differ from the
indicator in $L^1$ by $O(1/n)$. At nonzero frequencies
their coefficients are $\ll\min(u,1/|\ell|)+1/n$.

The comparison law has density $O(1/s)$, so bracketing
costs $O(1/(ns))$. Use (5) through $2n<X^{10}$, at total
cost $O(mX^{-40})$. For $x\le L^{.05}$ the weighted
error in (9) sums to
$$
     O\left(L^{-.3}\left(\min((u/s)L^{.1},L^{.05})
                                 +L^{.1}/(ns)\right)\right).
$$
Above this range (8) and Gaussian decay give
$O(\exp(-c'' L^{.1})(\min(1,u/s)+1/(ns)))$ by summation.
Since $ns\asymp\sqrt{mL}$, this proves the second bound
even for fixed sufficiently large $L$. Taking $L=L_0$
and using the density bound gives the first assertion.
