# Signed changes at almost every depth and full deletions through the cutoff

At one start we can vary the actual proper-divisor coefficients
at $L-o(m)$ depths. Both references retain the intact signed bound.
On the **same copy** we can delete, double or reverse any subset
of the last $\lfloor\lambda\sqrt{\ln m}\rfloor$ complete slots.
Each such deletion adds a gain of order at least $1/\sqrt{\ln m}$
in the bound. This includes the actual cutoff $L$.
The two step endpoints take opposite changes. The original odd
pairing, row weights, omissions and frequency one stay fixed.

## 1. Result

Use [Discrete §1](paired-intact-discrete.md#1-statement), writing
$X_0$ for the first scale of a window and $X$ for a scale in it.
In particular
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{q\le P}q,\quad H=2\Pi,\quad M=m^3,\quad h=pH,\\
 N=\lfloor X^{.8}\rfloor,\quad N\le r<2N,\quad x=t+2rh,\quad
 L=\left\lfloor\log_2(X/(m e^{\sqrt B/4}))\right\rfloor ,
 \end{gathered}
$$
where $G$ is the strict gap, $p$ a legal step prime in $[M,2M]$,
$q$ ranges over primes and $r$ is uniform. Put
$e(z)=\exp(2\pi\mathrm i z)$, $\Delta_a f(y)=f(y+a)-f(y)$ and
$$
 \begin{aligned}
 V(n)&=\sum_{\substack{d\mid n,\ 1<d<n\\(n/d,\Pi)=1}}\varphi(d),
 &F_P(n)&=\prod_{q\mid n,\ q\le P}(1-1/q),\\
 D_K(y)&=\sum_{j=1}^K2^{-j}\Delta_h\Delta_G V(y+j),
 &A_i&=D_L(x)-D_m(t+ih),\\
 Y_i&=D_\infty(x)-D_\infty(t+ih),
 &U_i&=A_i-Y_i,\qquad i=0,1 .
 \end{aligned}
$$
Use $H_i=\mathbb E_r\|Y_i\|$, $\chi_p=\mathbf1_{H_0+H_1>0}$
and the variation $\mathcal X_p$ of Discrete (1).
For real coefficients $b_{v,j}$, $v=0,1$, put
$$
 \begin{aligned}
 n_{u,v,j}&=x+uh+vG+j,\qquad u=0,1,\\
 R_b&=\sum_{v,j}b_{v,j}
           \big(V(n_{0,v,j})-V(n_{1,v,j})\big)/X,\\
 g_i(b)&=\Re\mathbb E_r[e(U_i)-e(A_i-R_b)],\\
 \mathcal L(b)&=\frac1B\sum_{v,j}
   \ln\left(1+\frac{b_{v,j}^2 F_P(t+vG+j)^2}{m^2}\right).
 \end{aligned}
$$
Thus $b_{0,j}=-b_{1,j}=X2^{-j}$ deletes the complete slot.

**Theorem.** Fix $0<\eta,\delta<1$. There are constants
$c,c_1,\epsilon,\lambda>0$ giving the following conclusion
on arbitrarily large windows $[X_0,(1+10^{-6})X_0]$ of
integer scales. At least a $1-\delta$ proportion of the
strict pairs of [Fixed Linear §§2–6](paired-intact-fixed-linear.md)
have it for all but at most an $\eta$ proportion of their
legal step primes. These sets work throughout a window.

At every scale choose $J\subset[1,L]$ of size $L-o(m)$ as
in §4, containing the last $\lfloor\lambda\sqrt B\rfloor$
depths. On any prescribed set $\mathcal A$ of local labels
$(v,j)$ with $j\in J$, fix caps $Y_{v,j}\ge m$ with
$$
      \sum_{\mathcal A}(1+\ln(Y_{v,j}/m))\le\epsilon B .
$$
There is a common start $t$ in the scan giving
$$
 \boxed{\displaystyle
    g_i(b)\ge \frac{1.101}{N}\chi_p
           +c(H_0+H_1+\mathcal X_p)+c_1\mathcal L(b)
                            \qquad (i=0,1).}                  \tag{1}
$$
Use **all** the following choices simultaneously.

* On $\mathcal A$ take $|b_{v,j}|\le Y_{v,j}$.
* Elsewhere on $J$ take any sum of three vectors with
  respective $\ell^\infty,\ell^2,\ell^{3/2}$ norms at most
  $\epsilon B,\epsilon\sqrt{mB},\epsilon m^{2/3}$.
  Set the remaining entries zero.
* Include zero and require
  $\sum b_{v,j}^2\ge e^{-W/2}\sum|b_{v,j}|$ with
  $W=\sqrt B/\ln B$. For example each entry can independently
  vanish or have either sign with magnitude $\ge e^{-W/2}$
  within the budgets. Section 7 reaches much finer grids.

For the terminal example take $\mathcal A$ on both sides
of the final band and $Y_{v,j}=2X2^{-j}$. Its budget cost is
$(\lambda/2+\lambda^2\ln2+o(1))B$.
In particular one may simultaneously make independent
small changes at the other depths. If the terminal choices
are full deletions at a nonempty set $S$ of these depths
and zero elsewhere in the band, one can replace the last
term of (1) by
$$
 (\rho+o(1))\left[1-\exp\left(-\frac4B
       \sum_{j\in S}\ln(X2^{-j}/m)\right)\right],
 \qquad \rho=\exp(-1/(8\ln2)).
$$
For the full band the exponent in absolute value tends to
$\lambda+2\lambda^2\ln2$. The intact bound still permits zero
in case of exact agreement.

The perturbations also include integer products of complete
depth-$m$ lists. Take $b_{0,j}=-b_{1,j}=k_j X2^{-m}$ with
arbitrary integers $|k_j|\le\epsilon B$ on $J$ off the terminal band,
$k_j=2^{m-j}$ for a full deletion in it and zero elsewhere. The remote turn
modulo one is exactly
$$
  2^{m-L}D_m(x+L-m)-
   \sum_j k_j\big(D_m(x+j-m)-2D_m(x+j-m-1)\big).
$$
Indeed, modulo one, doubling a prefix shifts its start forward and
shortens its length by one. Each parenthesis has zero
effective multiplier and the leading term has multiplier one.

## 2. An envelope on short progressions

Consider any changes $R$, possibly also at the references.
Suppose one function $0\le F\le2$ bounds $|1-e(-R)|$ at
$x=t+2rh$ for all choices and both references. Suppose its
mean is at most $\tau$ on every $M$ consecutive points of
stride $H$ in the working range and every original row
progression. For sufficiently small fixed $\tau$, the
quantifiers of Discrete give a common start with
$$
 \Re\mathbb E_r[e(U_i)-e(A_i-R)]
   \ge\frac{1.101}{N}\chi_p+c(H_0+H_1+\mathcal X_p)
                   +\Re\mathbb E_r e(U_i)(1-e(-R)).           \tag{2}
$$

Indeed write $c_*$ for the constant of Discrete (2).
When both intact gains exceed $4c_*$ at one start,
the approximation of the perturbation effect in (2)
costs at most $2\tau$, sufficient with $c=c_*/2$ since
$H_0+H_1+\mathcal X_p\le3$. Otherwise Discrete supplies
a proportion at least $c_*$ of good starts satisfying
its (2) in a progression of step $H$ and length a
multiple of $M$. Choose a block of $M$ with at least
this proportion good.

With the fitted function $U_k$ of Discrete §1 write
$$
  e(Y_i)=q_i(t)x_p(x),\qquad
  x_p(y)=U_k(y+h)\overline{U_k(y)} .
$$
Indeed the fitted factor $F_{p,k}$ there is $2H$-periodic
by its denominator. The quantity $\mathcal X_p(t)$ is the
maximum over $|w|\le X_0/(128m)$ of the row mean diameter
of the values $U_k(x+w+jH)$, $0\le j\le M$.
Two such windows reach $p\le2M$, so
$|1-q_i(t)|\le2\pi H_i+2\mathcal X_p(t)$.
The error to absorb is at most
$$
 \tau(2\pi H_i+2\mathcal X_p(t))
        +\mathbb E_r |1-x_p(x)| F(x).
$$
Take a good $t_0$ minimizing $\mathcal X_p$ among good
starts in the block. For each row all the chords in the
last term throughout the block are bounded by the sum
of four diameters at $t_0$, using indices $[-M,3M]$
in windows sharing endpoints. Their offsets are common
to all rows and $O(MH)=o(X_0/m)$. Averaging over the
block at each row and then over rows bounds the last
term on average by $4\tau\mathcal X_p(t_0)$. Hence at
one good start $t$ it is at most
$4\tau\mathcal X_p(t)/c_*$. Take $\tau$ sufficiently
small to preserve $c=c_*/2$.

## 3. The envelope for the theorem

On either kind of progression and at each fixed input,
$$
 \mathbb E(V(n)/X)^a\ll
    \begin{cases}1/(m^a B)&a=1,2,\\
                  m^{-3}&a=3.\end{cases}                       \tag{3}
$$
By [Disjoint (4)](paired-disjoint.md) sum $1/q$ at hits
of primes $P<q\le m^3$ coprime to the stride. The rest
costs $O(m^{-2})$ pointwise by counting factors, including
the possible fixed prime $p$. Expanding each moment, the
independent model has cost $O(1/(m^a B))$ by reciprocal
prime sums. The total CRT rounding error is
$O((\sum_{P<q\le m^3}1/q)^a/M)=O(m^{-3})$.

For the three norm budgets, Hölder gives an envelope by
multiplying each budget by $4\pi$ times the corresponding
$\ell^1,\ell^2,\ell^3$ norm of the list $V(n_{u,v,j})/X$.
Each has mean $O(\epsilon)$ by (3). For capped labels
add $\min(2,2\pi Y_{v,j} V(n_{u,v,j})/X)$ at both endpoints.
At cap $Y$ the probability of a hit in $(P,Y]$ is
$O((1+\ln(Y/m))/B)$ by dyadic prime counting and
$Y/M\le m^{-2+\epsilon}$. Above $Y$ the mean cost
is $O(Y\sum_{q>Y}q^{-2}+Y/M+Y/m^2)=O(1/B)$ by the
same truncation. The sum, capped at two, thus works in
(2) on choosing $\epsilon<.1$ sufficiently small.

## 4. Collisions at translated inputs

We use three estimates for congruences of physical inputs.
In [Pair Law §1](paired-intact-pair-law.md) sample the
retained pairs ordered by $n>v$ with $G=n-v$ and then a uniform
legal prime. For $P<q\le m^{1.4}$ and a difference
$$
        d h+v'G+s,\quad |s|\le2m,\quad d,v'\in\{0,1,-1\},
                \qquad (d,v')\ne(0,0),
$$
the probability of divisibility by $q$ is $O(1/q)$.
For $d\ne0$ there is one class of step primes modulo $q$,
so use Brun–Titchmarsh and the count $\gg M/B$ of legal
primes. For $d=0$ the same bound $O(1/D)$ holds even
for $D$ the product of two distinct such primes, by
[Pair Law (2)](paired-intact-pair-law.md#2-an-upper-count-with-an-extra-modulus).
Indeed $\ln D=O(B)$ and these primes exceed the distinguished
primes and modulus factors there. For fixed distinguished
primes $\ell,\ell'$ sum the products of the center counts
at residues separated by the required class. Cauchy over
common keys and residues bounds this by
$O(\lambda_\ell\lambda_{\ell'}W_{\rm pair}/D)$ in the
notation of that estimate, writing $W_{\rm pair}$ for its
$W$. Sum over the distinguished primes and divide by the
retained count $\asymp W_{\rm pair}$. For $d\ne0$ the weaker
two-prime estimate $O(B/D)$ follows by counting integers
in one class, since $D\le m^{2.8}$.

First, except on proportion $o(1)$, for **every** nonzero
such difference, including now pure shifts, we have
$$
  \sum_{\substack{q>P\\ q\mid d h+v'G+s}}\frac1q
                                  \ll m^{-1/3}.                \tag{4}
$$
For pure shifts this follows by counting factors. Otherwise
through $m^{1.4}$ the second moment is
$O(B\sum_{q>P}q^{-3}+B(\sum_{q>P}q^{-2})^2)=O(m^{-2})$.
Use Markov over $O(m)$ differences. Larger prime divisors
cost $O(m^{-.4})$ deterministically.

Second, on a band $Cm<q\le2Cm$ for a large fixed $C$,
at least half the mass of $q^{-3}$ has all $4L$ remote
residues distinct, with arbitrarily small fixed exception.
Indeed the expected lost fraction is $O(1/C)$ by the
one-prime estimate over the $O(m)$ differences.

Third, let $\mathcal O$ consist of the $4\lceil100B\rceil$
omitted labels immediately after $L$. For an input $w=(u,v,j)$
of depth at most $L$ write
$$
 D_w=\sum_{w'\in\mathcal O}
       \sum_{\substack{q>P\\ q\mid n_w-n_{w'}}}
        q^{-2}\min(1,X2^{-j(w')}/q).
$$
All differences here are nonzero by legality. We can take
$J$ in §1 with
$$
              D_w\le m^{-2} e^{-W}\qquad (j\in J) .             \tag{5}
$$
For the proof average also over a uniform depth $j\le L$.
The collision probability through $m^{1.4}$ is $O(1/q)$
even for pure shifts because $0<j(w')-j\le2m$.
Set $Q=m e^W$. Among the first $2\sqrt B$ omitted depths
the probability of any collision at $q\le Q$ is
$O(\sqrt B\sum_{P<q\le Q}q^{-1})\ll(1+W)/\sqrt B=o(1)$.
For later omitted depths $X2^{-j(w')}/q\ll e^{-\sqrt B}$.
Their expected contribution through $Q$, together with
all terms $Q<q\le m^{1.4}$, is
$$
 O\left(B e^{-\sqrt B}\sum_{q>P}q^{-3}
                +B\sum_{q>Q}q^{-3}\right)\ll m^{-2}e^{-2W}.
$$
Primes above $m^{1.4}$ cost $O(m^{-2.2+o(1)})$ by counting
factors and $X2^{-L}=m^{1+o(1)}$. Markov and the union
over four columns therefore allow $o(m)$ depth exclusions
except on proportion $o(1)$. The whole final band may be
kept. With these depths the first $2\sqrt B$ omitted depths
give only $O(\sqrt B)$ distinct differences in total,
and pure shifts are $O(B)<P$ throughout. The first collision
bound thus applies to the whole band, and the remaining
Markov costs $O(e^{-W})$ per depth are summable over it.

The estimates hold throughout the window by taking both
possible $L$ and enlarging constants in the bounds on
$X2^{-j}$. Start Discrete with exceptions $\delta/2,\eta/2$.
By choosing $C$ sufficiently large, the additional joint
exception above can be made smaller than $\delta\eta/4$.
Markov gives the stated pair and prime quantifiers.

## 5. The first derivative and second moment

In (2) it remains to bound
$G_i(b)=\Re\mathbb E_r e(U_i)(1-e(-R_b))$ below.
Write $w=(u,v,j)$ and use the prime reports for $\mathcal O$
and any $O(B)$ further inputs. For $P<q\le m^{20}$ other
than $p$, use one independent uniform row residue per
prime, giving hit indicators $I_{q,w}$. The true report
law differs by $O(m^{-100})$ in total variation. Indeed
the independent mean number of primes with a hit is
$O(B)$ by Mertens. Expand any unit-bounded test by
inclusion-exclusion on the nonempty reports up to degree
$K=\lceil B^2\rceil$. At $s>K$ hits the error is bounded
by $O(3^K\binom sK)$ using
$\binom sj\le\binom sK\binom Kj$ for $j\le K$.
Its model expectation is at most $(C' B)^K/K!$,
and both this bound and the truncated expansion transfer
by CRT with rounding $\exp(O(B^3))/N$.

Put
$$
   c_{v,j}=X^{-1}n_{0,v,j}(N)F_P(t+vG+j),\quad
   S_w=\sum_q I_{q,w}/q,\qquad R_w=1-\prod_q(1-I_{q,w}/q),
$$
where $n_{0,v,j}(N)$ is the first row input. With the
deterministic prime $p$ included in the product,
$c_{v,j}R_w$ approximates $V(n_w)/X$ to $O(m^{-18})$
by [Disjoint (2)](paired-disjoint.md). The linear factor
drifts by $O(Nh/X)$, there are $O(m)$ remaining prime
factors and the removed endpoint costs $O(1/X)$.
Dropping $p$ costs $O(m^{-3})$. For the omission keep
$p$ and the exact reference rotation, obtaining a unit
$U_i^*$ with error $O(m^{-15})$ by summing over $\mathcal O$
and bounding the tail by $O(X2^{-L-100B})$. The reference
turn $D_\infty(t+ih)-D_m(t+ih)$ is $O(1/B)$ by
[Disjoint (5)](paired-disjoint.md), so
$\mathbb E U_i^*=\rho+o(1)$ by [Poisson (1)](paired-poisson.md).

For the first moment take a label $w=(0,v,j)$ with
$w_+=(1,v,j)$. The slope and the deterministic $p$ hit
agree at the endpoints. Telescope the difference of the
two products one prime at a time, conditioning on the
other primes. The factor $(I_{q,w}-I_{q,w_+})/q$ paired
with $U_i^*$ gives $1/q^2$ times the difference of the
two possible omission units. This difference is bounded
by a constant times the sum of
$\min(1,X2^{-j(w')}/q)$ over omission residues colliding
with either endpoint, by the Euler factors. The other
product factors have modulus at most one. Thus (5) gives
$$
       |\mathbb E_r e(U_i)R_b|\ll m^{-2}e^{-W}\|b\|_1.         \tag{6}
$$

For the remaining moments put $a_{v,j}=c_{v,j} b_{v,j}$
and $\sigma^2=\sum a_{v,j}^2/(m^2B)$. We claim
$$
 \begin{aligned}
   Q_b=\mathbb E_r R_b^2&\asymp \sigma^2,\\
   \mathbb E_r e(U_i)R_b^2&=(\rho+o(1))Q_b,\qquad
   \mathbb E_r R_b^4\ll\|a\|_2^4/(m^4 B).
 \end{aligned}                                                  \tag{7}
$$
For these estimates only four additional labels at a
time are needed after expansion, so the report comparison
applies termwise. All costs are negligible even after
summation by normalizing $\|a\|_2=1$ and using
$1/B\ll c_{v,j}\ll1$ by Mertens.

Drop $p$ and replace $R_w$ by $S_w$. Since
$0\le S_w-R_w\le S_w^2/2$ and
$\mathbb E S_w^l\ll_l m^{-l}/B$ for fixed $l\ge1$ by
expansion, the total model error in $L^s$, $s=2,4$, is
$O(\|a\|_1/(m^2 B^{1/s}))$. This is $o(\sigma)$.
The linear approximation is $\sum_q T_q(r_q)/q$ where
$r_q$ is the uniform residue and $T_q(r_q)$ sums
$(-1)^u a_{v,j}$ at the hits there. Each summand has
mean zero by the opposite signs. Since a residue occurs
at most 44 times among all $4L$ labels, its second and
fourth moments are $O(\|a\|_2^2/q^3)$ and
$O(\|a\|_2^4/q^5)$. Independence gives the upper bounds
in (7). On the disjoint part of the band in §4 the second
moment at each prime is exactly $2\|a\|_2^2/q^3$. This
gives the matching lower bound.

To decouple the linear sum from $U_i^*$ let $E_q$ be the
omission residues at $q$. Draw either their reported
residue or a miss, and an independent uniform fallback
residue outside $E_q$. Use the fallback on a miss. Make
a second copy by redrawing the report independently,
keeping the same fallback. This copy is independent of all
original omission reports. The differences are centered
and independent across primes. Comparing each sample to
its fallback, the mean square of the total difference is
$$
 \ll\sum_q q^{-3}\left(\sum_{r\in E_q}T_q(r)^2+
                        \frac{|E_q|}q\sum_r T_q(r)^2\right)
                                      =o(\sigma^2).
$$
Indeed each label in the first sum meets $O(B)$ omission
labels, each costing $O(P^{-2}m^{-1/3})$ by (4).
For the second sum use $|E_q|=O(B)$ and multiplicity 44
as before. Cauchy now proves (7).

For $\|b\|_2\le m^{.9}$, (7) gives
$\mathbb E_r |R_b|^3=o(Q_b)$ by Cauchy, and (6) is
$o(Q_b)$ for nonzero $b$ by the collective restriction
and $Q_b\gg\|b\|_2^2/(m^2B^3)$. Hence
$$
             G_i(b)=(2\pi^2\rho+o(1))Q_b
                       \gg \mathcal L(b) .                    \tag{8}
$$

## 6. Larger changes and the terminal constant

Suppose $\|b\|_2>m^{.9}$. Outside $\mathcal A$ the norm is
$O(m^{2/3})$, so (7) bounds the mean absolute turn there
by $O(m^{-1/3})$. Keep just the capped labels for now.
In the model of §5, free their hits as independent Bernoulli
variables of means $1/q$, independent also of the omission
reports. For coincident classes this costs $O(B^2m^{-1/3})$
in total variation by (4). At other primes the cost
$O(B^2\sum_{q>P} q^{-2})$ follows by comparing the probabilities
of double hits, single hits and misses. One may first remove
the colliding classes at their probability cost and use the
second estimate on the rest.

Drop the step prime in the changed inputs. For linearization
here use
$\mathbb E(S_w-R_w)\le(\sum_{q>P}q^{-2})^2/2$
by summing over distinct prime pairs. Thus even for
$O(B)$ coefficients of size $m^{1+\epsilon}$ the total
additional error is $O(Bm^{-1+\epsilon})$. Put
$$
  \phi(a)=\prod_{\substack{P<q\le m^{20}\\q\ne p}}
                 \left(1+\frac{e(a/q)-1}{q}\right).
$$
The two step endpoints give conjugate factors, so
$$
   G_i(b)=\Re(\mathbb E_r e(U_i))
         \left(1-\prod_{\mathcal A}|\phi(a_{v,j})|^2\right)
                           +O(B^2m^{-1/3}).                    \tag{9}
$$

Uniformly for $y=|a|\le5m^{1+\epsilon}$,
$$
       -\ln|\phi(a)|^2\gg
          \sum_{\substack{P<q\le m^{20}\\q\ne p}}
             \frac{1-\cos(2\pi y/q)}q
                  \gg \frac{\ln(1+(y/m)^2)}B .
$$
The first inequality uses the individual squared modulus.
For the second, primes between $10\max(m,y)$ and
$20\max(m,y)$ give $\gg B^{-1}\min(1,y^2/m^2)$.
Each full dyadic interval $[D,2D]\subset[m,y]$ supplies
another $\gg1/B$. Indeed $\|y/q\|<\gamma$ confines $q$
to $O(y/D)$ intervals of length $O(\gamma D^2/y)$.
For sufficiently small fixed $\gamma>0$ these contain
at most half the primes of the dyadic interval by
Brun–Titchmarsh and the prime number theorem, since
$D^2/y\gg m^{1-\epsilon}$.

The part of $\mathcal L$ on the capped labels is bounded
above by $O(\epsilon)$ and below by $\gg m^{-.2}/B^3$
since their squared norm is $\gg m^{1.8}$.
For the latter use $F_P\gg1/B$ and
$\sum\ln(1+x_j)\ge\ln(1+\sum x_j)$ for $x_j\ge0$.
The remaining part is $O(m^{-2/3}/B)$.
Thus (9) gives $G_i(b)\gg\mathcal L(b)$ as claimed.

For a full terminal deletion as in §1,
$y=c_{v,j}X2^{-j}$ satisfies
$\ln(y/m)=\ln(X2^{-j}/m)+O(\ln B)\asymp\sqrt B$.
By [Poisson §4](paired-poisson.md#4-the-poisson-exponent-and-cancellation),
$$
      -\ln|\phi(y)|^2
           =2\ln(\ln y/\ln P)+O(1/B)
           =\frac2B\ln(X2^{-j}/m)+O(\ln B/B).
$$
Indeed expanding the logarithm costs $O(\sum_{q>P}q^{-2})$.
Above $y$ use reciprocal squares. From $P$ through $y$
the oscillating reciprocal sum is $O(1/B)$ by the prime
number estimate there, substituting $y/x$ in the integral
with lower limit one. The nonoscillating part uses Mertens.
The error summed over the two sides and all deleted depths
is $o(|S|/\sqrt B)$. Formula (9) gives the stated constant
even for a single deleted depth. This proves (1) and the
terminal assertion.

## 7. Finer dyadic grids

One can let the independently chosen changes off $\mathcal A$
approach zero much more closely at the expense of adjustments
on $o(m)$ other depths. Fix any $R_*=o(m\ln m)$.
After the common start is chosen, leave $L-o(m)$ free
depths outside the prescribed depths. Use the same three
norm budgets there, allowing zero and every nonzero
magnitude $\ge e^{-R_*}$ with either sign. On $\mathcal A$
use zero or $e^{-W/2}\le |b_{v,j}|\le Y_{v,j}$.
There is no further lower restriction. Complete the vector
on reserved depths with uniformly $o(1)$ coefficients
that are **integer linear combinations** of the free entries.
Thus a common dyadic grid is preserved exactly.
Inequality (1) holds for the completed vector, counting
just prescribed and free entries in $\mathcal L$.
The terminal bound in §1 also persists.

### Integer combinations at a fixed resolution

In this lemma the notation is local. Let $n\le m$, $h'\ge (\ln m)^2$, and $z_1,\ldots,z_n$
be complex numbers of modulus at most $m$. There is a
subset $D$ of $O(h'/\ln h')$ indices such that, for each
$j\notin D$,
$$
  \left|z_j-\sum_{l\in D}u_{jl} z_l\right|
        \le m^{-4}e^{-2h'},\qquad
      u_{jl}\in\mathbb Z,\qquad |u_{jl}|\le e^{h'/3}.           \tag{10}
$$
The constants and starting $m$ are absolute. Write $a=h'$.

Round the coordinates of the columns $e^{4a}z_j$ to integers
and use the resulting two-row matrix $A$. One may replace
$e^{4a}$ here by the next larger power of two. An exact
representation of its columns with the asserted coefficient
bounds gives (10) since $\ln m=o(a)$.

Let $L_0=\lceil e^{a/1000}\rceil$ and $L_i=m^{4i}L_0$
through $i=10000$. All are at most $e^{a/500}$ eventually.
Let $W_i$ be the real span of the integer vectors in
$\ker A$ of sup norm at most $L_i$. Then
$$
                   n-\dim W_0\le9000 .
$$
Indeed there are at most $e^{9a}$ values of $A x$ on the
integer box $[0,L_0]^n$. Each fiber lies in a translate of
$W_0$ and has at most $(1+L_0)^{\dim W_0}$ points, by
projecting to independent coordinates on that space.
Comparing with the box size proves the claim. Thus
$W_i=W_{i+1}=W$ for some $i$. Write $L'=L_i$.

Choose a rational matrix $C$ of rank $r=n-\dim W\le9000$
with $r$ rows and kernel $W$. The case $r=0$ is trivial.
Normalize by left multiplication so a maximum absolute
determinant of $r$ columns is attained on the identity
columns, called pivots. Each entry of $C$ has absolute
value at most one by Cramer's rule. Write $x_j$ for its
$j$-th column modulo $\mathbb Z^r$ and let $G$ be their
finite subgroup of $(\mathbb R/\mathbb Z)^r$.

Every element of $G$ has a representation in these generators
with coefficients bounded by $1+nL'$. Indeed start with any
integer representation $v$, and use the pivot coordinates
to make $Cv\in[-1/2,1/2]^r$. Subtract a real vector on
the pivots of norm at most $1/2$ in the sup norm to obtain
a vector in $W$. Express the latter in a basis of integer
vectors of sup norm at most $L'$, and round the coefficients.
Subtracting the resulting integer vector in $W$ from $v$
gives the claim. Also
$$
                            |G|\le e^{9a}.                      \tag{11}
$$
Indeed if two representations in this box have the same
image under $A$, their difference has sup norm at most
$2(1+nL')\le L_{i+1}$, hence lies in $W$ by the choice
of the gap between consecutive scales. Their images under
$C$ then coincide as well. The number of images under $A$
is at most $e^{9a}$ as before.

### A small set of generators with bounded coefficients

Use additive characters $\chi:G\to\mathbb R/\mathbb Z$.
We find $O(a/\ln a)$ of the original indices such that
every nonzero character satisfies
$$
             \|\chi(x_j)\|\ge e^{-a/8}
                           \quad\text{at some selected }j.      \tag{12}
$$
Put $k=\lfloor\sqrt a\rfloor$, $Q=k!$, so $\ln Q=o(a)$.
First detect all characters killed by $Q$. There are
at most $Q^r$, since their number is
$|G/QG|=|G[Q]|\le Q^r$. If any nonzero such character
vanishes on the current list, add a generator it detects.
At each step the annihilator in this group of characters
at least halves. This takes $O(r\ln Q)=O(a/\ln a)$
indices. Every nonzero character in this group now takes
a value at distance at least $1/Q$ on a selected index.

While (12) fails, take a nonzero witness $\chi$.
Then $Q\chi\ne0$, so $\|Q\chi(x)\|\ge1/3$ somewhere
in $G$. By the bounded representations before (11), some
$j$ satisfies
$$
     \|Q\chi(x_j)\|\ge 1/(3n(1+nL'))\ge e^{-a/100}.
$$
Add this index. For every $1\le s\le k$ we have
$$
           \|s\chi(x_j)\|\ge e^{-a/100}/Q\ge e^{-a/80}
$$
since $s\mid Q$. All formerly selected indices have
distance $<e^{-a/8}$ for $\chi$. Consequently the sums
of the generators added in this second stage with coefficients
from $0$ through $k$ are distinct. In a nontrivial difference
apply the witness at its last differing generator. The total
contribution of earlier ones has distance at most
$nke^{-a/8}<e^{-a/80}$. By (11) this stage requires
$O(a/\ln a)$ indices, proving (12).

Take the random sum over the selected generators with
independent coefficients uniform from zero through
$\lfloor e^{a/4}\rfloor$. At each nonzero character its
Fourier coefficient has modulus $\le e^{-a/8}$ by (12)
and the geometric sum formula. The sum of 100 independent
copies therefore has positive mass everywhere, by Fourier
inversion and (11). In particular every $x_j$ has a
representation on this list with coefficients bounded by
$100e^{a/4}$. The corresponding difference of actual
columns of $C$ has integer coordinates of magnitude
at most $1+100n e^{a/4}$, so the pivots supply the residual
exactly. Include these pivots in $D$. Since
$\ker C=W\subset\ker A$, the resulting representation
also holds for $A$. All coefficients are at most $e^{a/3}$
in magnitude, as required in (10).

### Adjustments

Return to §1. At the common start form one complex number
for each local label outside the prescribed depths in $J$,
$$
 z_{v,j}=\mathbb E_r e(D_L(x)-D_\infty(x))
                 \big(V(n_{0,v,j})-V(n_{1,v,j})\big)/X .
$$
Both gradients in (6) use this same list up to constant
rotations. For a finite construction replace $\infty$ by
$m+\lceil20(R_*+B)\rceil$. The error per coordinate is
$O(m^{-10}e^{-10R_*})$ by $V(y)\le y$.

Before choosing the weights, for each
$a=2^k W/2\le R_*$, $k=0,1,\ldots$, choose indices
as follows.

* For $a\ge\ln^2(2m)$ apply (10) to the entire list
  with $2m$ in place of its $m$.
* For smaller $a$, partition the list into blocks of
  $\lfloor e^{a/2}\rfloor$ entries with possibly one shorter.
  In each block choose a maximal subset such that every
  combination with coefficients in $\{0,1,-1\}$, some nonzero,
  has modulus $>m^{-4}e^{-2a}$. The subset sums in a disk
  of radius $O(m)$ are thus separated by this amount, giving
  $O(B+a)$ selected entries by packing. Every other entry
  in that block has the approximation (10) by maximality,
  now with multipliers $0,1,-1$.

Reserve a depth if either of its labels was selected in
any step. The total reserved count is
$$
 O\left(B^2 + m(B+W)e^{-W/4}
                  + R_*/\ln(2+R_*)\right)=o(m)
$$
by the geometric spacing. For each free entry with
$a<\ln(1/|b_{v,j}|)\le2a$, add the negatives of its weight
times its approximation multipliers to the indicated
reserved coordinates. Each smaller bin contributes at
most $e^{-a/2}$ at a given coordinate, by its block length.
Each larger one contributes at most $2m e^{-2a/3}$.
These bounds sum to $o(1)$, so the adjustments fit a
spare part of the $\ell^\infty$ budget in §3 upon reducing
$\epsilon$ at the outset. In particular the envelope is
valid before the start is chosen.

The truncation errors are negligible even after the
$2m e^{a/3}$ amplification per entry. Thus the first
moment from the binned entries and adjustments costs at most
$$
  O\left(\sum_{\rm binned}|b_{v,j}|m^{-4}e^{-2a}\right)
        \ll m^{-4}\sum_{\rm free} b_{v,j}^2.
$$
Use (6) on the remaining entries. By disjointness of
the free, prescribed and adjusted supports, (7) absorbs
both errors into $o(Q_b)$ for the completed vector.
This proves (8) in the small-norm case. In the larger case
the extra entries have norm $o(\sqrt m)$ so §6 applies
unchanged. The lower bound may discard any adjusted
contribution to $\mathcal L$.
