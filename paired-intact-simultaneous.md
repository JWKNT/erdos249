# Simultaneous comparison with the true omissions at frequency one

Use the [original odd pairing](paired-disjoint.md) with
all $N$ rows, remote length $L$ and reference length $m$.
Fix any legal strict gap $G$ at each scale. Put
$$
  M=m^3,\quad h_0=2\Pi,\quad h=p h_0,\quad D=NM,\quad T=D h_0 ,
$$
where $p$ runs through the legal auxiliary primes in $[M,2M]$.
Use any interval $I$ of consecutive starts in the scan with
$|I|/T\to\infty$, including the full scan. Write
$$
     g_p(t)=\min_{i=0,1}\big(C_i^{o,p}(t)-C_i^p(t)\big).
$$

**Theorem.** For a proportion $1-o(1)$ of the primes, at
some single $t\in I$ both actual means satisfy
$$
                 C_i^p(t)\le C_i^{o,p}(t)\qquad (i=0,1).
$$
The start may depend on the prime. If $S$ is irrational,
both inequalities can be made strict.

More precisely, put $\epsilon=1$. Along **any sequence** where a fixed positive
proportion of primes satisfy
$$
              g_p(t)\le\epsilon/N\qquad(t\in I),             \tag{H}
$$
the following conclusions hold for **every** admissible prime.

* On any fixed concentric fraction of $I$ of length
  $\gamma|I|$, $0<\gamma<1$, the actual and omitted row phases
  for reference zero differ in circular distance by
  $O(2^{-c_\gamma |I|})$, uniformly over the rows. In particular
  $C_0^p=\rho+o(1)$ there.
* At least $(1/4-o(1))|I|$ starts have $g_p(t)\ge0$, with
  $g_p(t)>0$ on that many starts if $S$ is irrational.

Thus a positive fraction of exceptions to the first assertion
would imply (H) on that fraction and contradict the second
conclusion. The estimates still allow identical phases on
the entire scan under rationality. They give no unconditional
positive lower bound on the difference of the phases.

Throughout put $B=\ln m$, $P=m/10$, $Y=X2^{-L}$ and
$e(x)=\exp(2\pi i x)$. Use $z,Z_k$ and the remote mean $M^p$
from [the periodic model](paired-intact-model.md). In particular
$M^p(t)$ averages $e(D_L^t(2r))$, before applying either
reference. Write $A_{r,i}=D_L^t(2r)-D_m^t(i)$ and
$U_{r,i}=A_{r,i}-D_\infty^t(2r)+D_\infty^t(i)$ for the two
angles in turns. We use $U(t)$ without subscripts for a
different quantity, a unit complex number.

## 1. A nearly real remote omission on most steps

Write
$$
 w(t)=e(Z_L(t)-Z_\infty(t)),\quad
 w_p(t)=w(t+h)\overline{w(t)},\qquad
 W_p(t)=\mathbb E_{N\le r<2N}w_p(t+2rh).
$$
For some absolute $c>0$, there is a subset $\mathcal P'$ of
at least half the admissible primes, independent of $t$, such
that uniformly at every start and each $p\in\mathcal P'$
$$
               |\Im W_p(t)|=o(\epsilon_m),\qquad
             \epsilon_m=m^{-1}e^{-c\sqrt B}.                  \tag{1}
$$
In fact one can retain any prescribed fixed proportion below one
by choosing $c$ sufficiently small.

Use the product model in
[§2 of the joint theorem](paired-intact-joint.md#2-the-omitted-remote-mean-on-each-class-modulo-h).
Retain slots $1\le j\le J=\lceil20B\rceil$ after $L$, and
primes $P<q\le m^{10}$. Freeze the argument in the linear
factor of $V$ to the same value for both endpoints with the
same side and slot, for instance $t+vG+L+j$ on side $v=0,1$.
All other prime factors are retained in the product, including
the fixed record at $p$. The total error in the expectation
is $O(m^{-6})$ there, uniformly by the same proof with a
single starting point. The factors $F_P$, $\chi$ and the fixed
$p$ record are identical on the two endpoints, by divisibility
of $h$. For each $q\ne p$ the two records $A_q,B_q$ of hit
labels $(v,j)$ at the endpoints $0,1$ have **equal marginals**.
The pairs of records are independent from prime to prime.
Therefore the quantity to be estimated has the form
$$
                    \mathbb E\,g(B)\overline{g(A)}
$$
for the same unit-valued function $g$ on the two lists of records.
Exchanging all the pairs gives its complex conjugate.

Exchange the records one prime at a time. Keep all other records
fixed. A change at $q$ from an empty record to a set $D$ changes
the endpoint factor by at most
$$
    \sum_{(v,j)\in D} a_{qj},\qquad
           a_{qj}=\min(2,CY2^{-j}/q)
$$
for an absolute $C$, by the exact product expression in $V$.
In the change of the joint expectation under the exchange, subtract
from each of the two factors its value at an empty $q$ record.
All constant and one-sided terms cancel by equality of marginals.
Thus only **simultaneous hits** on the two endpoints contribute,
with the product of the above bounds. For prescribed labels on
the two endpoints this requires
$$
                   q\mid p h_0+dG+k-j,\qquad d\in\{-1,0,1\},
$$
and then has probability $1/q$. The same estimate applies to
the exchanged records, with the two labels interchanged in the
bounds. Summing gives a uniform majorant
$$
 |\Im W_p(t)|\ll m^{-6}+
    \sum_{\substack{P<q\le m^{10}\\q\ne p}}
     \frac1q\sum_{d=-1}^1\sum_{1\le j,k\le J}
        a_{qj}a_{qk}\,\mathbf1_{q\mid p h_0+dG+k-j}.            \tag{2}
$$
This uses neither linearization nor independence of the labels
at a given prime.

Take $p$ uniform among the admissible primes. For $P<q\le m^2$
each prescription $q\mid ph_0+dG+e$ has probability $O(1/q)$.
Indeed $q\nmid h_0$, and the
[interval progression bound](paired-intact-steps-primes.md#1-the-variable-prime-and-its-active-divisors)
applies to the resulting class, with the zero class impossible.
For $q>m^2$ counting integers gives $O(B/q+B/M)$.

Put $Q_0=m\exp(2c\sqrt B)$, $J_0=\lceil 2\sqrt B\rceil$.
Discard every $p$ with any coincidence at $P<q\le Q_0$
for $|e|\le J_0$, $d=-1,0,1$. This costs a proportion
$$
    \ll J_0\sum_{P<q\le Q_0}\frac1q
        \ll J_0\frac{1+\ln(Q_0/P)}{B}=O(c)+o(1).
$$
Here there are only $O(J_0)$ possible differences, and the
reciprocal estimate follows by dyadic summation. Choose $c>0$
small enough, less than $.1$, to lose less than a quarter.

For the surviving primes and $q\le Q_0$, a summand in (2)
requires $j$ or $k$ above $J_0$, so at least one factor is
$O(\exp(-(2\ln2-1/4)\sqrt B))$ by $Y\le 2m e^{\sqrt B/4}$.
The original-family mean of the resulting majorant with just
these pairs of indices is
$$
 \ll B^2 e^{-(2\ln2-1/4)\sqrt B}
                  \sum_{q>P}q^{-2}=o(\epsilon_m).
$$
For $Q_0<q\le m^2$ use $a_{qj}\le2$, at mean cost
$O(B^2/Q_0)=o(\epsilon_m)$. For $q>m^2$ the mean cost is
$O(B^3(m^{-2}+B/M))=o(\epsilon_m)$. These bounds hold with
no dependence on $t$. Markov now proves (1).

## 2. A fixed fraction of favorable tests for every remote row

Let $\Xi(t)=F_p(t+h)/F_p(t)$ as in the periodic model below. Set
$s(t)=\operatorname{sgn}\Im\Xi(t)$, assigning either fixed
sign in case of equality. In particular $s(t+2rh)=s(t)$.
With $T_i(t)=D_\infty^t(i)-D_m^t(i)$ write
$$
         H_p(t)=\mathbf1_{-s(t)T_1(t)>\epsilon_m}.
$$
Uniformly for every interior center $u$ and every admissible $p$,
even if the average is restricted to **any** interval of at least
$N/m^8$ consecutive rows in the stated range,
$$
     \mathbb E_{N\le r<2N} H_p(u-2rh)=\kappa+o(1),\qquad
      \kappa=\tfrac12(1-\exp(-2c^2/\ln2))>0 .                 \tag{3}
$$
Indeed this is the signed version of the first-prime argument
for $T_1$ in
[§3 of the joint theorem](paired-intact-joint.md#3-coupling-the-last-row-and-reference-tails).
These starts have step $-2h$, invertible at all relevant
primes above $P$ except $p$, whose contribution is $O(m^{-3})$.
For clarity, on each column give a hit of $q>P$ in slot $m+j$,
$j\ge1$, the cost $(\ln(q/P)+(j-1)\ln2)/\sqrt B$.
The four columns have identical limiting first-cost intensities
with cumulative intensity $v^2/(2\ln2)$ per column for $v\ge0$.
Their minimum has a continuous law, and with probability tending
to one the sign of the real sum is that of the winning label.
Two of the four signs are positive. Thus
$-\ln(m|T_1|)/\sqrt B$ has the stated minimum law asymptotically,
jointly with a fair sign, as follows by the same
[one-sided winner proof](paired-intact-point.md#2-the-sign-of-the-last-omitted-row)
with the cutoff $m$ in place of $L$. The threshold in (3)
is precisely $v=c$ and $s$ is constant on the sampled starts. Restricting the range of $r$
only changes the CRT rounding denominator to the size of the
subinterval, still $X^{.8+o(1)}$.
No joint independence of this test from a remote error is needed.

In (3) we may additionally require $|T_i(t)|\le m^{-1/2}$ for
both $i$. In fact on each such interval of rows the mean absolute
tail is $O(1/(m\ln m)+1/p+m^8 B/N)$. For each slot use
$V(n)\le n\sum_{q>P,q\mid n}1/q$, counting with error at most
one for each prime except $p$, then sum geometrically and
truncate at $3m$ with negligible remainder. Use this extra
restriction in $H_p$ henceforth.

## 3. A signed estimate on the selected starts

Suppose (H) holds on a family of positive relative density.
Since $C_i^{o,p}=\rho+o(1)$ uniformly, $\max_i C_i^p\ge\rho-o(1)$
on this family. Apply the [periodic model](paired-intact-model.md).
All estimates below are in any fixed interior fraction of $I$,
shrunk as needed by fixed amounts. Retain a positive proportion
of all legal primes satisfying (H) and (1) by taking $c$ small
enough in §1. Restrict this set further to one band
$[P_0,1.01P_0]$ with $M\le P_0\le2M$ by pigeonhole, still with
positive relative density. Denote the resulting set by
$\mathcal P$. Its size is $\asymp M/\ln M$.

Use $Z^*,F_p,\Xi$ of the model. Write
$$
 \begin{aligned}
   U(t)&=z(t)/Z^*(t),& x_p(t)&=U(t+h)/U(t),\\
   l_p(t)&=|1-x_p(t)|,& d_p(t)&=1-\Re x_p(t)=l_p(t)^2/2,\\
   R_p(t)&=\Re[w_p(t)(1-x_p(t))],&
   \mathcal A_p f(t)&=\mathbb E_{N\le r<2N} f(t+2rh).
 \end{aligned}
$$
Thus $|R_p|\le l_p$, $x_p(t+1)=x_p(t)^2$ exactly and
$$
  M^p(t)\overline{F_p(t)}=W_p(t)+\Delta_p(t)=\rho+o(1),
  \qquad \Delta_p=\mathcal A_p(w_p(x_p-1)).
$$
Here we used $F_p(t+2rh)=F_p(t)$. In particular
$-\Re\Delta_p=\mathcal A_p R_p$. Put
$Q_i=\overline{\Xi(t)}^{\,i}\overline{x_p(t+ih)}$. Exactly
$$
 C_i^p-C_i^{o,p}=\Re\big(e(T_i)\Delta_p Q_i+
                          e(T_i)W_p(Q_i-1)\big).
$$
Take $i$ with left side at least $-\epsilon/N$. Then
$Q_i=1+o(1)$ uniformly since $T_i=o(1)$ and $W_p=\rho+o(1)$.
Consequently
$$
         \min(l_p(t),l_p(t+h))=o(1) .                          \tag{4}
$$
Indeed for $\Xi(t)=1+o(1)$ this is immediate. If $|1-\Xi(t)|$
stays bounded below, (3) of the periodic model gives $x_p(t)=1+o(1)$
directly. This covers every subsequence.

Whenever $H_p(t)=1$, put $V_i=e(T_i)W_p$. Then
$\Re V_i>0$, $|\Im V_i|\ll m^{-1/2}$ and
$\Im V_1\Im\Xi\le0$ by (1) and the choice of sign. Hence
$$
 \Re[V_i(Q_i-1)]\le-\Im V_i\,\Im Q_i
          \le i\Im V_i\,\Im\Xi+|\Im V_i|\,l_p(t+ih).
$$
Here $i$ is the reference index. Thus on these starts
$$
 \mathcal A_p R_p(t)
 \le o(1)\mathcal A_p l_p(t)+\epsilon/N+
        O(m^{-1/2})(l_p(t)+l_p(t+h)).                           \tag{5}
$$

To retain the margin of one row let
$$
 \tau(y)=y-\min(1,y_+),\qquad u(t)=\min(1,|1-w(t)|),
$$
$$
        D_p(t)=(d_p(t)-1)_+,\qquad
        E_p(t)=(u(t)+u(t+h))(D_p(t)+l_p(t)).
$$
Then $\tau(R_p)\ge D_p-E_p$. Indeed $\tau(d_p)=D_p$,
$\tau$ is 1-Lipschitz and
$|R_p-d_p|\le l_p(|1-w(t)|+|1-w(t+h)|)$.
If either endpoint cost is clipped at one, use
$\tau(R_p)\ge-l_p$ instead. For any real numbers $y_j$,
$$
            \sum_j \tau(y_j)\le\left(\sum_j y_j-1\right)_+.
$$
If $\sum (y_j)_+\le1$ the left side is nonpositive.
Otherwise the total subtracted is at least one.
Multiply (5) by $N$ and apply this observation to the $N$
remote values of $R_p$. Dividing back gives
$$
 \mathcal A_p D_p(t)\le\mathcal A_p(E_p+o(1)l_p)(t)
              +O(m^{-1/2})(l_p(t)+l_p(t+h)).                 \tag{5a}
$$
Here we take the error bounds nonnegative.

## 4. A local bound against arbitrary neighbors

Fix an interval of $M=m^3$ consecutive indices, with physical
starts $t_j=t_*+jh_0$ in the interior. Take $p$ uniform
on $\mathcal P$. For every fixed continuous nonnegative
$f$ on $[0,2]$, put $F(j,p)=f(|U(t_{j-p})-U(t_{j+p})|)$.
With $\mu_*,\omega$ given below we have
$$
 \mathbb E_{j,p} u(t_j)F(j,p)
 \le \mu_*\omega\,\mathbb E_{j,p}F(j,p)+o(1).                 \tag{6}
$$
The additive error is uniform. This even holds with arbitrary
unit sequences at the two neighbors.

For the two labels $t_j+vG+L+a$, $v=0,1$, $a\ge1$, consider
hits by dividing primes $P<q\le Y2^{-a}$, with each hit counted with weight
$$
 \mathcal H(\vartheta)=\min(1,|1-e(\vartheta)|),\qquad
 \vartheta=Y2^{-a}\frac{t_*+vG}{X}
                     F_P(t_*+vG+L+a)/q .
$$
Here translate the interval to $0\le j<M$, so $t_j=t_*+jh_0$.
Write $H(j)$ for this positively weighted sum of indicators.
Then $u(t_j)\le H(j)+r(j)$ with $r\ge0$ of mean $o(1)$.
Indeed the omitted primes at each label outside the retained
range cost $o(1)$ in mean by the reciprocal-square bound
$$
 \ll\sum_{a\ge1}Y2^{-a}
     \left(1/(z_a\ln z_a)+B/M\right)+O(2^{-m}),
                  \qquad z_a=\max(P,Y2^{-a}),
$$
using slots through $3m$ and the geometric tail. Every prime
above $P$ is invertible along the progression. Removing them from
a product costs at most the sum of the removed reciprocals.
At a retained label the product linearization error is bounded
by the sum of $1/(qq')$ over distinct dividing prime pairs.
Each has hit probability at most $1/(qq')+1/M$, giving a
combined weighted mean error $O(Y(P^{-2}+B^2/M))=o(1)$.
Freezing the linear coefficients costs
$O(YB(Mh_0+m)/X)=o(1)$, and the $\chi$ terms cost $O(2^{-L})$.
Finally $\mathcal H$ is even and subadditive on the circle.
The discarded errors can be bounded in mean by its Lipschitz
constant times the phase error.

Put $\mu_*=1/(16\ln2)$. The model mean $\mu$ of $H$ is
$$
 \sum_{v,a}\sum_{P<q\le Y2^{-a}}\mathcal H(\vartheta)/q
      =\mu_*\,\omega+o(1),\qquad
 \omega=\int_0^1 \mathcal H(x)\,dx
        =\frac23+\frac4\pi(1-\sqrt3/2)<.838 .
$$
For the evaluation use the [prime cancellation in §4](paired-poisson.md#4-the-poisson-exponent-and-cancellation)
at each fixed nonzero Fourier mode and uniform polynomial
approximation to $\mathcal H$. The cutoff is the one for frequency one.
For a fixed other frequency replacing it by that frequency's
cutoff costs $O(1/\sqrt B)$ in reciprocal mass. The frozen
coefficient is between $\gg1/B$ and $O(1)$, as required.
No independence between distinct hits is used in this mean.

It remains to show that $H-\mu$ is orthogonal to arbitrary
products $f(j-p)g(j+p)$ averaged on this short interval and
over $\mathcal P$. The bound (6) follows
by fixed uniform polynomial approximation on the product of
two circles, since $\mathbb E_j H=O(1)$ by counting each residue with
error at most one among the $M$ indices and summing over
$m^{1+o(1)}$ labels and primes.

Put $B_0(j)=H(j)-\mu$ without an interval restriction.
It has a finite exponential expansion at nonzero fractions
of prime denominator $m^{1+o(1)}$, with individual coefficients
$\le m^{-1+o(1)}$, since there are $O(\sqrt B)$ active labels.
For every $|k|\le M$, on any subinterval of $O(M)$ indices,
the Fourier supremum of
$B_0(j)\overline{B_0(j+k)}$, summed on that interval and
divided by $M$, is bounded by
$$
                         O(|c(k)|)+m^{-1+o(1)},                \tag{7}
$$
where $c(k)$ is the constant coefficient. Indeed distinct-prime
products give reduced denominators $qq'$ and each reduced
fraction has at most two representations. Spacing is at least
$m^{-4-o(1)}$, so in a frequency interval of length $1/M$
there are $\le m^{1+o(1)}$ of them. Each coefficient is at most
$m^{-2+o(1)}$. Same-prime products at nonzero frequency have
denominator $q$, spacing $m^{-2-o(1)}$, and coefficients
$\le m^{-1+o(1)}$ by at most $q$ representations. Sum the
geometric estimate over bins of width $1/M$, losing only
$O(\ln M)$. Finally $c(k)$ is an exponential sum with
$\le m^{2+o(1)}$ coefficients bounded by $m^{-2+o(1)}$
at frequencies of spacing $m^{-2-o(1)}$. Thus
$M^{-1}\sum_{|k|\le M}|c(k)|^2\le m^{-2+o(1)}$
by the geometric bound and the row sum estimate on this
spacing.

Apply Cauchy after putting $x=j+p$, extending
$B_0$ by an **interval cutoff** to $B_I$. With all functions
bounded by one except $B_I$, the squared correlation is at most
$$
 \frac{O(1)}{M n^2}\sum_{|k|\le M}
   \left|\sum_{y,p\, :\,p,p+k\in\mathcal P}
       B_I(y+p)\overline{B_I(y+p-k)}
                    f(y)\overline{f(y-2k)}\right|,
$$
where $y=x-2p$, $n=|\mathcal P|\asymp M/\ln M$.
At fixed $k$ this is a convolution. By Parseval on a cyclic
interval of length $20M$ (translating the original interval
to $[0,M)$) and (7), its inner absolute sum is
$O(M^2)(O(|c(-k)|)+m^{-1+o(1)})$. Indeed the two remaining
sequences on $y,p$ have counting $\ell^2$ norms $O(\sqrt M)$
and the product of the two translates of $B_I$ is supported on the intersecting interval.
This proves a squared correlation $\ll m^{-1+o(1)}$, enough
for (6).

## 5. Compact estimates in two coordinates

Take an interior center $t_0$. Use coordinates $t=t_0+jh_0+s$ with $0\le s\le m^2$, so the unit shift is in $s$ and every prime step is in $j$. Fix $b=\exp(-.01)$ and use the weight $b^s$. For every fixed $R\ge20$ define
$$
          Q_R(t_0)=\mathbb E_p
           \sum_{|j|\le RD}\sum_{s=0}^{m^2} b^s l_p(t_0+jh_0+s)
$$
with the average restricted to the retained primes. We prove the contraction
$$
       Q_R(t_0)\ll_R m^{-1/2}Q_{R+20}(t_0)
                          +D e^{-.005m^2}.       \tag{9}
$$
All implied constants can depend on the original lower proportion of primes in (H). In this proof all translations in the physical start are $O_R(T)$ in size.

Put $a=-(R+5)D$, $a'=(R+5)D$. For a source index $j$ use
$$
   B_p(j)=\exp\left(-\frac{m^2}{D}
            \operatorname{dist}(j,[a-2Np,a'-4Np])\right).
$$
Define the weight received at the remote index $j$ by
$$
   V_p(j)=\frac1{2Np}\int_0^{2Np}
       \exp\left(-\frac{m^2}{D}
            \operatorname{dist}(j-u,[a,a'-2Np])\right)\,du,
            \qquad V=V_{P_0}.
$$
The common weight $V$ is one on $|j|\le RD$. Each $V_p$ has log Lipschitz constant $m^2/D$, and for every $j$,
$$
                  V(j)/1.01\le V_p(j)\le V(j).
$$
For $j\le0$ only the left endpoint $a$ matters. The integrand is a fixed nonincreasing function of $u$, and the interval length increases by at most a factor $1.01$. Reflect for $j\ge0$. We may truncate the sources at $|j|\le(R+16)D$ and the receiving sums at $|j|\le(R+7)D$, since all omitted sums used below cost $O_R(D e^{-m^2})$ by the ramps. More explicitly, on the receiving range all possible preimages are inside the source interval since $2rp\le8D$. On any receiving indices beyond that range every preimage has source weight at most $e^{-m^2}$.

For $y=t_0+jh_0+s$ in the receiving range, (3) gives
$$
 \mathbb E_r B_p(j-2rp)H_p(y-2rh)
                    =(\kappa+o(1))V_p(j) .                     \tag{10}
$$
Partition the row interval into subintervals of lengths between $N/m^7$ and $2N/m^7$. Within any one, the log change of the weight is $O(m^{-5})$. The integral approximation uses mesh $2p$ under $u=2(r-N)p$ and likewise has relative error $O(m^2/N)$. The formula without $H_p$ has coefficient one instead.

Let brackets denote the unnormalized sum in $j,s$ with weights $V(j)b^s$ on the receiving range and uniform prime average. Set $Q=\langle l_p\rangle$. Sum (5a) on the source range with weights $B_p(j)b^s H_p(t)$.
The reference terms cost $O_R(m^{-1/2})Q_{R+20}$. Change
variables in the remote average and use (10). Since $D_p,E_p$
are nonnegative and $V/1.01\le V_p\le V$, after division by
$\kappa$ we obtain
$$
 \langle D_p\rangle\le 1.01\langle E_p\rangle+o(Q)+
   O_R(m^{-1/2}Q_{R+20}+D e^{-.005m^2}).                       \tag{11}
$$

## 6. The matching lower bound

Take $a=.185$, $K_0=a/(2b-1)<.189$, and
$\phi=\arcsin(l_p/2)$. We have on $[0,\pi/2]$
$$
 (\sin^2\phi-1/2)_+-a\sin\phi
          \ge K_0(\phi-b\min(2\phi,\pi-2\phi)).                 \tag{G}
$$
Through $\pi/4$ this is $\sin\phi\le\phi$. From $\pi/4$
to $\pi/3$ the derivative of the difference is at least
$\sqrt3/2-a-(1+2b)K_0>0$. From $\pi/3$ to $\pi/2$ the second
derivative $2\cos2\phi+a\sin\phi$ is negative. At $\pi/2$
the difference is $.5-a-K_0\pi/2>.018$.

Since $x_p(t+1)=x_p(t)^2$, the next angle is $\min(2\phi,\pi-2\phi)$.
Twice (G), summed with the receiving brackets, telescopes
exactly in $s$ with a nonnegative initial contribution and gives
$$
               \langle D_p\rangle
                  \ge .185 Q-O_R(D e^{-.005m^2}).
$$
For any fixed small $\theta>0$, chords $l_p(t)\le\theta$ contribute at most
$$
 O(\theta^{1-.01/\ln2}) Q+O_{R,\theta}(D e^{-.005m^2})
$$
to $Q$. Shift forward by $k=\lfloor\log_2(1/(4\theta))\rfloor$ in $s$. For such a chord $l_p(t+k)\gg2^k l_p(t)$ by the sine formula, and the weight cost is $e^{.01k}$. The terminal strip has the stated negligible weight.

At each fixed $s$ split the $j$ indices into intervals of $M$ terms. Call one active if either incident edge at some vertex for some retained prime has $l_p>\theta$. An incomplete end interval has negligible weight $O_R(D e^{-m^2})$ and can be discarded. The total bracket weight of active intervals, counting the number of sites, is $O_{R,\theta}(Q+D e^{-.005m^2})$.

We first verify that each such interval costs at least
$\gg_\theta M$ in the sum of $\mathbb E_p d_p$ over an
enlargement by $O_\theta(M)$ on either side.

Write $U_j=U(t_0+jh_0+s)$ for this fixed $s$. At every
vertex $j$ and for every $q\in\mathcal P$, (4) allows us to
choose one of $j\pm q$ with value within $o(1)$ of $U_j$.
Take another such step using any $r\in\mathcal P$. By the
[two-prime collision estimate](paired-intact-model.md#3-filling-every-omitted-class-using-two-other-primes),
even with both signs chosen adaptively, these endpoints occupy
$\gg M$ distinct sites within $4M$ of $j$. Use this at both
ends of a chord longer than $\theta$ in the definition of
an active interval. This gives $\gg M^2$ ordered pairs in its
$7M$ enlargement with values differing by at least $\theta/2$.

Let $\psi_j$ be one on this enlargement, decreasing linearly to
zero over $AM$ further indices on each side, $A$ a large fixed
integer to be chosen. For every integer $|d|\le15M$,
$$
 \sum_j |(\psi U)_{j+d}-(\psi U)_j|^2
 \ll \mathbb E_p\sum_j |(\psi U)_{j+p}-(\psi U)_j|^2
 \ll \sum_{j\in\mathcal J}\mathbb E_p d_p(t_0+jh_0+s)+M/A,    \tag{8}
$$
where $\mathcal J$ is the support enlarged by $2M$. The first
inequality is Parseval, using the prime multiplier lower bound
after (A) of [the periodic model](paired-intact-model.md).
The second uses $\sum_j|\psi_{j+p}-\psi_j|^2\ll M/A$ and
$|U_j|=1$. The constants are independent of $A$.
Summing over $d$ gives a lower bound $\gg_\theta M^2$
on the left by the pair count. Choose $A$ sufficiently large
in terms of $\theta$ to absorb the cutoff cost. This proves
the claimed local bound.

The enlargements overlap boundedly, $d_p\le l_p$, and the receiving weight changes by a relative $O_\theta(m^2/N)=o(1)$ on each enlargement. The negligible endpoint costs follow from the ramps. This same local statement shows that if even one chord at $t_0$ exceeds a fixed $\theta>0$, then
$$
                         Q_{20}(t_0)\gg_\theta M .            \tag{12}
$$

Put $f(x)=x+(x^2/2-1)_+$ for $0\le x\le2$.
Translating the second endpoint, $\langle E_p\rangle$ is
$$
       \langle u(t)(f(l_p(t))+f(l_p(t-h)))\rangle+o(Q)
                                    +O_R(D e^{-.005m^2}).
$$
On active intervals the parenthesis is
$f(|U(t+h)-U(t-h)|)+o(1)$ by (4), continuity and $f(0)=0$.
The additive errors sum to $o_\theta(Q)+O_{R,\theta}(D e^{-.005m^2})$
by the preceding weight bound. Thus (6) bounds the active
contribution by
$$
      2\mu_*\omega\langle D_p+l_p\rangle+o_\theta(Q)
                                  +O_{R,\theta}(D e^{-.005m^2}).
$$
Indeed after applying (6) replace the neighbor expression
back by the two incident terms, each with weighted sum at
most $\langle D_p+l_p\rangle$ up to the same errors. The
weights are constant to a relative $o(1)$ on each interval
and under the incident translations. On inactive intervals
use $u\le1$, $f(x)\le2x$ and the small-chord estimate,
translating incoming terms by $O(M)$ indices.
Since $2.02\mu_*\omega<.153$, first fixing $\theta$ small
enough and then increasing the scale gives
$$
  1.01\langle E_p\rangle\le
         .153\langle D_p\rangle+.154Q+O_R(D e^{-.005m^2}).
$$
As $.847\cdot.185>.156$, (11) and the lower bound for
$\langle D_p\rangle$ prove (9) using $Q\ge Q_R$.

## 7. A second selection and propagation to every prime

Iterate (9) sixty-four times. The trivial bound $Q_{1300}\ll D$ yields
$$
               Q_{20}(t_0)\ll Dm^{-32} .
$$
For each individual retained prime and every possible interior center $y$,
$$
   \mathbb E_r l_p(y-2rh+ih)
       \ll |\mathcal P|\,Q_{20}(y)/N
       \ll m^{-26},\qquad i=0,1 .
$$
Indeed $|\mathcal P|\le 2M$, $D=NM$, and the sampled $j$ are distinct indices inside $[-20D,20D]$ at $s=0$. Further restrict $H_p(t)$ in (3) to starts where both chords $l_p(t),l_p(t+h)$ are at most $e^{-m^2}$. Formula (3) persists. If a chord exceeds this bound, some ordinary forward shift by at most $2m^2$ has chord at least $1/2$, by exact doubling and growth by at least $1.9$ below $1/2$. Use the previous estimate at the shifted centers, Markov and a union bound. The extra removed proportion is $O(m^{-24})$ before restricting to a subinterval in (3).

Repeat the proof of (9) once at $R=20$ with this new source restriction. Now the reference charge in (11) is $O_R(D e^{-m^2})$. We obtain
$$
               Q_{20}(t_0)\ll D e^{-.005m^2}=o(M).
$$
By (12), **every** retained prime has $x_p(t_0)=1+o(1)$ uniformly in the center throughout any fixed strict interior $I'$, allowing the fixed extra buffers above. The argument works also if these errors initially concentrate on a single edge.

Apply exact doubling to the small centered arguments of $x_p(t)$ throughout a slightly larger interior. The centered arguments double as real numbers there, so $|1-x_p(t)|\ll2^{-c''|I|}$ throughout a smaller interior for some $c''>0$. Choose two distinct retained primes $p_1,p_2$. Since they are coprime, every integer $1\le p\le 2M$ can be written as $a p_1+b p_2$ with $|a|+|b|=O(M)$ by solving first modulo $p_2$. The ratio $U(t+ph_0)/U(t)$ then factors into $O(M)$ of the preceding small ratios and their inverses, over a physical span $O(M^2 h_0)=o(T)$. Hence every such displacement has the same exponential estimate, decreasing the exponent constant if necessary. Because $F_p(t+2rh)=F_p(t)$ in the periodic model, for the genuine first reference
$$
           e(A_{r,0}(t)-U_{r,0}(t))
                    =x_p(t+2rh)\overline{x_p(t)} .
$$
This proves the first conclusion of the theorem on $I'$, after allowing room for the $8T$ remote range by taking the larger interiors first.

Finally $C_0^p=\rho+o(1)$ uniformly for the entire family there. For each prime use [the joint theorem](paired-intact-joint.md) on blocks of $5Nh$ starts with left endpoints spaced by $Nh$. The counted intervals $J$ are disjoint and cover a fraction $1-o(1)$ of $I'$. Agreement in every row on any one of them forces rationality, so strictness holds for irrational $S$. Let the fraction trimmed off $I$ tend to zero after taking the limit. This proves the second conclusion.
