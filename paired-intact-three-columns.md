# Three complete remote columns and a choice of the fourth

Keep both reference lists and **three of the four remote columns in full**. On the other column use the [early band](paired-intact-early-band.md), with the entire last $W$ slots restored. For most combinations of an original strict pair, step prime and start, the resulting phase has small first harmonic even after subtracting the true omission. Either column on the translated side can be the fourth one. Its cutoff choices may depend on the trial.

At **more than 21% of all starts** the same choice of which column to shorten works **simultaneously for every legal prime**, outside a power-saving exceptional fraction of retained pairs. Both modified cosine means there are below the true omitted means by more than $.034$. This follows from the [sum over all legal primes](#5-a-sum-of-fourier-energies-over-all-legal-primes) in §5.

The first estimate is local in the start. On any lattice of $2m^3$ consecutive starts spaced by $H$, the number of exceptional offsets is $O_\delta(\ln m)$ on average over the step primes, at a fixed tolerance $\delta$.

For the intact test we obtain a bound on both signed gains from the largest linear Fourier coefficient of the remaining sum in **one column**. A coefficient above $.56$ would give a positive gain on the trials covered by the estimate. We have no such lower bound. All four columns together could still reproduce the true omission modulo one.

## 1. Statement

At an integer scale $x$ take a uniform retained ordered pair in the cell of [Moving Gap §1](paired-intact-moving-gap.md#1-statement) and denote its gap by $F$. Repeated gaps have their actual multiplicities. Independently take a uniform prime $p$ of $[M,2M]$. Write
$$
 \begin{gathered}
 m=\lfloor\log_2 x\rfloor+1,\qquad B=\ln m,\qquad
 P=m/10,\qquad H=2\prod_{q\le P}q,\qquad M=m^3,\qquad h=pH,\\
 N=\lfloor x^{.8}\rfloor,\qquad
 L=\left\lfloor\log_2\frac{x}{m\exp(\sqrt B/4)}\right\rfloor,
 \qquad W=\lfloor c\sqrt{\ln x}\rfloor,\quad Y=e^W .
 \end{gathered}
$$
Here $q$ denotes a prime, and $c>0$ will be sufficiently small. Write $\mathbf1_{p,F}$ for the indicator of legality, that $p\nmid F+j$ for all $|j|\le3m$. We only use legal trials. Fix any integer $t$ such that all
$$
                         t_b=t+bH,\qquad 0\le b<2M
$$
lie in the consecutive scan of [Disjoint §1](paired-disjoint.md#1-the-statistic).

For $k=L,m,\infty$ put
$$
 \begin{aligned}
 V_z(n)&=\sum_{\substack{1<d<n,\ d\mid n\\q\mid n/d\ \Rightarrow\ q>z}}
                                      \varphi(d),&
 T_k(u)&=\sum_{j=1}^k 2^{-j}V_P(u+j),\\
 D_k(u)&=\Delta_h\Delta_F T_k(u),&
 \Delta_a f(u)&=f(u+a)-f(u).
 \end{aligned}
$$
Use a uniform row $N\le r<2N$, $u=t_b+2rh$, $i=0,1$, and
$$
 \begin{aligned}
 A_i&=D_L(u)-D_m(t_b+ih),&
 Y_i&=D_\infty(u)-D_\infty(t_b+ih),&
 U_i&=A_i-Y_i .
 \end{aligned}
$$
Thus the four remote columns are at $u,u+h,u+F,u+F+h$. The true omission is $U_i$. Both references use the original odd pairing, signs and lengths.

Fix $.1\le a<.1+.8\ln 2$. Choose $\sigma=0$ or $1$ and set $z=u+F+\sigma h$, $\varepsilon=2\sigma-1$. In the column at $z$ use the following sublist $V'_j$.

* For $1\le j\le W$ use $V_P-V_Y$ or zero, keeping $V_P-V_Y$ at least $.05W$ times among $.1W\le j\le.2W$.
* For $W<j\le L-W$ use $V_P-V_{a_jm}$ with arbitrary $a_j\in[.1,a]$.
* For $L-W<j\le L$ use the full $V_P$.

These are actual terms selected by the prime divisors of the complementary divisor, as in [Early Band §1](paired-intact-early-band.md#1-statement). Put
$$
 \begin{aligned}
 E&=\varepsilon\sum_{j=1}^L 2^{-j}(V_P-V'_j)(z+j),&
 A'_i&=A_i-E,\qquad e(v)=\exp(2\pi\mathrm i v).
 \end{aligned}
$$
Let $D_{p,F,b}^*$ be the supremum of
$$
         \left|\mathbb E_r e(A'_i-\ell U_i+\alpha r)\right|
$$
over $\ell=0,1$, real $\alpha$, both choices of $\sigma$ and all allowed sublists. Each choice is fixed over the rows. The value is independent of $i$ since changing the reference only rotates the mean. Set $D_{p,F,b}^*=0$ when $p$ is illegal.

**Theorem.** For all sufficiently large scales, uniformly in $t$,
$$
       \boxed{\displaystyle
       \mathbb E_p\sum_{0\le b<2M}
            \mathbb E_F (D_{p,F,b}^*)^2\ll B .}        \tag{1}
$$
The implied constant and the choice of $c$ can depend on $a$. The result also holds with $p$ sampled on any subinterval of length at least $\xi M$, for fixed $\xi>0$, allowing dependence on $\xi$.

Indeed if more than a $\delta$ fraction of pairs have $D_{p,F,b}^*>\delta$, the summand in (1) exceeds $\delta^3$. On any fixed subset of $J$ offsets, the average of $D_{p,F,b}^*$ over those offsets, primes and pairs is $O(\sqrt{B/J})$. For $J=2M$, except on a proportion $O((B/M)^{1/3})$ of triples we have
$$
                         D_{p,F,b}^*\le (B/M)^{1/3}.             \tag{2}
$$
These averaged bounds still hold, up to constant factors in the exceptional proportions, if we draw a pair first and use only its legal primes. Each pair loses at most $O(m^2/B)$ primes by the log-product bound of [Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).

## 2. Consequences for the original signed comparison

At a legal trial put
$$
  R(E)=\sup_{\alpha\in\mathbb R}|\mathbb E_r e(E+\alpha r)|,
  \qquad
  g_i=\Re\mathbb E_r(e(U_i)-e(A_i)),\qquad
  \rho=\exp(-1/(8\ln2)).
$$
For every allowed $E$ simultaneously we have
$$
 \begin{aligned}
   g_i&\ge\rho-D_{p,F,b}^*-\sqrt{1-R(E)^2}-o(1),\\
   R(E)&\le D_{p,F,b}^*+2\pi\mathbb E_r\|Y_i\|,\qquad i=0,1.    \tag{3}
 \end{aligned}
$$
Here $\|v\|$ denotes distance to the integers. For the first bound project $e(E)$ in the normalized row space onto an additive character attaining $R(E)$. The projection contributes at most $R(E)D_{p,F,b}^*$ to the modulus of $\mathbb E_r e(A'_i)e(E)$. Cauchy bounds the rest by $\sqrt{1-R(E)^2}$. Use the uniform [omission mean](paired-poisson.md#1-statements). The second follows from $E=U_i-A'_i+Y_i$ and the test with $\ell=1$.

In particular on (2) a choice with $R(E)>.56$ gives both intact gains above $.006$ for large scales. At exact agreement modulo one, (2) instead forces every allowed one-column remainder to have $R(E)\le (B/M)^{1/3}$. The remainders in these tests still include the early terms with complementary divisor free of primes through $Y$.

## 3. Four separated copies of the fourth column

We record the precise version of Early Band used below. Define
$$
         C(z)=\sum_{j=1}^L2^{-j}V'_j(z+j),\qquad
         O(z)=T_L(z)-T_\infty(z).
$$
Use four copies $C_l$ with possibly different sublists. Let $z_l(v)=t+vH+s_l$, $1\le l\le4$, with $|s_l-s_{l'}|>3m$ for $l\ne l'$. Use an integer interval inside $[0,10MN)$ of length at least $x^{.8-\nu}$, where $\nu=(.8-(a-.1)/\ln2)/20$, on which $x\le z_l(v)\le 3x$, and take $v$ uniform on one class modulo $2pp'$ there for distinct step primes $p,p'$. Then uniformly for $\eta_l=\pm1$, $\ell=0,1$ and real $\beta$,
$$
  \left|\mathbb E_v e\left(
             \beta v+\sum_{l=1}^4\eta_l(C_l(z_l(v))-\ell O(z_l(v)))
                     \right)\right|\le e^{-\Omega(W)}.           \tag{4}
$$

Here are the changes to [Early Band §§2–5,7](paired-intact-early-band.md#2-a-distribution-estimate-for-many-simultaneous-prime-observations). After restricting $v$ the free variable has at least $x^{.8-\nu-o(1)}$ terms. The step in physical positions is $2pp'H$, with no extra prime factors above $P$ except $p,p'$. All recorded physical offsets are distinct by the separation hypothesis. Use the early, final and omitted slots of §7 there, at most $12W$ classes per prime. The total displacement from $vH$ is at most $10MNH=x^{.8+.1/\ln 2+o(1)}$, so freezing the linear factors at the final and omitted slots costs the same exponentially small error there.

Split the free variable into classes modulo
$$
                        2^{W+2}\prod_{P<q\le am}q .
$$
At every intermediate slot $V_P-V_{a_jm}$ is affine on each such class by the product identity of Early Band. At an early slot the required residue is known from the low binary class and prime hits through $Y$, or the slot is unused. Thus the additional linear coefficient is fixed before observing any prime above $am$. With $T=x^{\nu/2}$ there are at least $T^{19}$ terms on each class. The linear-phase argument of §4 there is unchanged.

For the valuation estimate use the at least $.05W$ kept slots of the first column in $.1W\le j\le.2W$. The two fixed step primes cost at most two slots. The estimates of §5 there bound the total valuation contributions over the entire indicated range by any fixed positive multiple of $W^2$, outside at most one high power of two and an event of probability $e^{-\Omega(W)}$. As there, apply this first on the free progression before the split and transfer to the pieces with their actual weights. Taking the multiple small enough leaves at least $.03W$ kept slots with valuation below $.04W$. At each such slot a single available prime in $(e^{.8W},e^W]$ gives exactly the inverse-residue contraction of §5 there. Its name affects neither the other recorded slots nor the fixed affine part. The independent comparison and the product of these contractions give (4).

## 4. Averaging over gaps and steps

Fix $\sigma,\ell$ for now. Put $y=u+(1-\sigma)h$. The fourth column is at $y+F+\varepsilon h$. Ignoring reference rotations, the expression inside the supremum in §1 has the form
$$
 \left|\mathbb E_r f_F(y)g_p(y)
       e\big(\varepsilon(C_{p,F,b}-\ell O)(y+F+\varepsilon h)
                                      +\alpha r\big)\right|.     \tag{5}
$$
Indeed with $T=T_L-\ell O$ use
$$
              f_F(y)=e(\varepsilon(T(y)-T(y+F))),\qquad
              g_p(y)=e(-\varepsilon T(y+\varepsilon h)).
$$
The proof works for arbitrary arrays $f_F(y),g_p(y)$ of modulus at most one. Crucially the first is independent of $p$ and the second independent of $F$.

Let $d_{p,F,b}$ be the supremum with these fixed $\sigma,\ell$, again zero off legality. We bound the second moment
$$
                    \mathcal S=\mathbb E_{p,F}\sum_b d_{p,F,b}^2.
$$
For each legal triple take a maximizing sublist and slope in (5) and a unit rotation giving the modulus. Use a common uniform integer $0\le v<J_0=10MN$, now writing $y=t+vH$. The representation
$$
                     v=b+(2r+1-\sigma)p
$$
is unique when it exists, since $0\le b<2M\le 2p$. It holds precisely for
$$
       v\in I_p=[(2N+1-\sigma)p,(4N+1-\sigma)p),\qquad
       b=(v-(1-\sigma)p)\bmod 2p<2M .
$$
Let $Z_{p,F}(v)$ be zero off this event or when $p$ is illegal. Otherwise it is the product of $10M d_{p,F,b}$, the chosen rotation, and the exponential in (5), using the indicated $r$. This normalization gives exactly
$$
              \mathcal S=\mathbb E_{p,F,v} f_F(y)g_p(y) Z_{p,F}(v).
$$

Apply Cauchy in $(F,v)$ to remove $f_F$ and expand with independent primes $p,p'$. If their sample size is $P_0\gg M/B$, the diagonal contribution to the bound for $\mathcal S^2$ is at most
$$
                  \frac1{P_0}\mathbb E_{p,F,v}|Z_{p,F}(v)|^2
                      = \frac{10M}{P_0}\mathcal S\ll B\mathcal S .
$$
On the other terms use Cauchy in $(p,p',v)$ to remove $g_p\overline{g_{p'}}$. The square of their total contribution is bounded by
$$
 \mathbb E_{p,p',F,G,v}\mathbf1_{p\ne p'}
      Z_{p,F}(v)\overline{Z_{p',F}(v)Z_{p,G}(v)} Z_{p',G}(v),     \tag{6}
$$
with $G$ an independent retained gap.

Each atom of the gap law is $O(x^{-c_1})$ for a fixed $c_1>0$. Indeed by [Fixed Linear (9)](paired-intact-fixed-linear.md#6-fourier-bound-in-the-normalized-gap) the law on the normalized integer gaps is dominated by a constant times a nonnegative measure $\mu$ with $\int_0^1|\widehat\mu|^{2k}\le x^{-1+o(1)}$ for fixed $k$. Each atom of $\mu$ raised to $2k$ is bounded by this integral by convolution and Parseval, and normalization of the gaps is injective.

For $p\ne p'$ the four shifts
$$
       F+\varepsilon pH,\quad F+\varepsilon p'H,\quad
       G+\varepsilon pH,\quad G+\varepsilon p'H
$$
therefore have pairwise separations above $3m$ except with probability $O(mx^{-c_1})$. A failure puts $G-F$ within $3m$ of $0$ or $\pm(p-p')H$. Since $|Z|\le10M$ these deletions cost $o(1)$ in (6).

For the remaining choices split $v$ modulo $2pp'$ on $I_p\cap I_{p'}$. Its length is at least $N$ for large scales, since $2\min(p,p')-\max(p,p')\ge1$ and $M=o(N)$. On each class the offsets, sublists, amplitudes and rotations are fixed. The slopes give a single additive character of $v$ times a constant. The shifts satisfy the range conditions in §3 since all gaps are at most $.075x$ and $MNH=o(x)$. Equation (4) bounds this four-column average by $e^{-\Omega(W)}$ before the polynomial amplitudes. This gives $o(1)$ in (6).

Consequently $\mathcal S^2\ll B\mathcal S+o(1)$ and $\mathcal S\ll B$. This gives (1) with $d_{p,F,b}$ in place of $D^*_{p,F,b}$. Taking the maximum over the four fixed choices of $\sigma,\ell$ costs only a constant factor and proves the theorem.

## 5. A sum of Fourier energies over all legal primes

We now average over the full interval $I$ of consecutive physical
starts in the scan. There is a **unit upper bound** up to a
vanishing error when summing over the legal primes, with no
division by their number. It holds separately for almost every
retained pair. We can include both choices of the fourth column
in this sum, and allow a growing collection of Fourier frequencies
and different sublists on that column.

Use $t$ for the actual start, replacing $t_b$ in §1. At
$(p,F,t,\sigma)$ choose a family of sublists as in §1, independently
of the row $r$. On $[.1W,.2W]$ the keep-or-delete decisions of
two different members must differ at least $.01W$ times.
For each member $\lambda$ choose $\ell_\lambda\in\{0,1\}$,
a real $\beta_\lambda$ and any set $J_\lambda$ of distinct
residues modulo $N$. Write
$$
 \begin{aligned}
  C_{\lambda,j}
    &=\mathbb E_r e\big(A'_{i,\lambda}-\ell_\lambda U_i+
                                  (\beta_\lambda+j/N)r\big),\\
  D(p,F,t,\sigma)
    &=\max\ \sum_\lambda\sum_{j\in J_\lambda}|C_{\lambda,j}|^2 .
 \end{aligned}
$$
The maximum uses all these choices with at most $K$ terms
in total. It is independent of the reference $i$. Put $D=0$
for illegal primes. For a sufficiently small fixed $\kappa>0$
take $K=\lfloor\exp(\kappa W)\rfloor$.

**Theorem.** At any sufficiently large scale, outside
$O(x^{-c_2})$ of the retained pairs for some $c_2>0$,
$$
 \boxed{\displaystyle
     \sum_{p\ \mathrm{legal}}\sum_{\sigma=0,1}
               \mathbb E_{t\in I}D(p,F,t,\sigma)
                     \le 1+e^{-\Omega(W)} .}                   \tag{7}
$$
In fact the number of **distinct** exceptional gaps among
the retained pairs is at most $\exp(O(W))$.

**A common orientation for every prime.** Take any fixed $1/\sqrt2<u<\rho$.
At a fraction at least $1-1/(2u^2)-o(1)$ of all starts,
at most one ordered choice $(p,\sigma)$ satisfies $D(p,F,t,\sigma)>u^2$.
Indeed a second such choice would contribute more than $2u^2$
to the sum at that start, so this follows by Markov from (7).
Choose the opposite orientation to the exceptional one, or either
if there is no exception. This one orientation works at that start
for every legal prime and every allowed sublist. In particular
$$
   \left|\mathbb E_r e(A'_i-\ell U_i+\alpha r)\right|\le u
      \qquad(i=0,1,\quad \ell=0,1,\quad \alpha\in\mathbb R).
$$
With $u=.8$ the limiting lower bound on the fraction is $.21875$.
The difference of the true omitted and modified cosine means
then exceeds $.034$ for both references since $\rho>.8349$.
The orientation can depend on the pair and start. No comparable
statement for the intact $A_i$ follows without information on $E$.

Also for each such pair, at most $1/\delta+o(1)$ primes
can have average energy above a fixed $\delta>0$. The same
inequality controls the upper tail over primes of the fraction
of starts with one large Fourier coefficient.
The full remote columns and equal row weights are crucial in
the interpretation of (7). No deletion is made there.

### Duality in the physical variable

For the proof allow any probability distribution $\mu$
on the distinct retained gaps, with largest atom $b$. Let
$\mathcal S$ be the expectation under $\mu$ of the left side
of (7). Choose maximizers for each legal trial, possible by
finiteness of the masks and compactness modulo one.
Write $q=\varepsilon p$ for the **signed** prime in this proof.
Reindex the row by
$$
                  y=t+(2r+1-\sigma)pH .
$$
Conjugate the entire exponential when $\varepsilon=-1$.
After this operation the contribution from the three full
remote columns is always
$$
       f_F(y)g_q(y),\qquad
       f_F(y)=e(T_L(y)-T_L(y+F)),\quad
       g_q(y)=e(-T_L(y+qH)).
$$
The adjusted fourth column has positive sign at $y+F+qH$.
Keep the entire omitted comparison in the remaining factor,
including the omissions on the first three columns. Denote
that factor by $V_{q,F,t,\lambda,j}(r)$, so the product
$f_F g_q V_{q,F,t,\lambda,j}$ is exactly the adjusted
exponential in the definition of $C_{\lambda,j}$. It includes
the reference rotation and signed frequency, and its mean
after multiplication by $f_F g_q$ is $C_{\lambda,j}$ or
$\overline{C_{\lambda,j}}$ respectively.

Let $c_{q,F,t,\lambda,j}$ be the conjugate of this adjusted
mean. Put
$$
  Z_{q,F}(y)=\mathbb E_r\,
     \mathbf1_{t\in I}\sum_{\lambda,j}
           c_{q,F,t,\lambda,j}V_{q,F,t,\lambda,j}(r),
                 \quad t=y-(2r+1-\sigma)pH .
$$
Use zero for illegal choices or absent terms. Let $I^+$
extend $I$ to the right by $10MNH$ and put
$Q=|I^+|/|I|=1+O(x^{-.05})$.
In expectations over $y$ take it uniform on $I^+$.
Expanding and translating $y$ at fixed $r$ gives
$$
        \mathcal S/Q=\mathbb E_{F,y} f_F(y)
                            \sum_q g_q(y) Z_{q,F}(y).           \tag{8}
$$
Cauchy in $(F,y)$ and expansion of the square give diagonal
and off-diagonal contributions.

For the diagonal apply Jensen to the row average in $Z$ and
translate $y$ to $t$ before summing the products of terms.
For one sublist the distinct $j$ are orthogonal at fixed $t$,
since only the Fourier frequency varies. For different sublists
the inner product over $r$ is $O(e^{-c_3W})$ for some fixed
$c_3>0$. Indeed on the fourth column at least $.01W$ early slots
differ, with coefficients $1$ or $-1$. The signs need not
agree. In the argument of §3 use these slots, decreasing the
valuation allowance there to retain at least $.005W$ good
ones. The step is $2pH$. The other terms are either affine
on the residue classes there or determined to exponentially
small error by the late records on all four bases.
This leaves exactly the same independent contractions.
Since $(\sum|c_{q,F,t,\lambda,j}|)^2\le K D(p,F,t,\sigma)$,
the diagonal is at most
$$
                      (1+O(K e^{-c_3W}))\mathcal S/Q .         \tag{9}
$$

### Counting the four starts

For each $q\ne q'$ use Cauchy in $y$ to remove
$g_q\overline{g_{q'}}$. The square of the modulus of the
corresponding off-diagonal contribution is bounded by
$$
   \mathbb E_{F,G,y} Z_{q,F}(y)
          \overline{Z_{q',F}(y) Z_{q,G}(y)} Z_{q',G}(y),
                                                                  \tag{10}
$$
where $F,G$ are independent with law $\mu$. The required
separations are easiest to see on the full set of offsets
$$
        \{0,F,G\}+\{0,qH,q'H\} .
$$
Their nine values have mutual separations greater than $3m$
except at cost $O(mb)$ in probability. Indeed a failure
requires one of $F,G,F-G$ within $3m$ of one of the boundedly
many differences among $0,qH,q'H$. The exceptional contribution
to (10) is $O(K^4mb)$ since $|Z|\le K$.

For all remaining choices expand the four $Z$ and fix the
four starts $t_1,\ldots,t_4$. For any given $y$ and these
starts each row index is uniquely determined. The starts
must agree modulo $H$ and lie within $10MNH$ of the first.
There are at most
$$
                     |I|\,(21MN)^3
$$
choices. For each choice $y=t_1+vH$, where $v$ ranges over
an interval in $[0,10MN)$ in at most one class modulo
$[2p,2p']$. This is the intersection of the four row
conditions. It contains at most $N$ admissible values of $v$.
All masks, rotations and amplitudes are fixed on this
intersection. Each of the four frequency terms is linear in
$v$.

An interval of length below $x^{.8-\nu}$ costs
$O(Nx^{-\nu})$ trivially. Otherwise §3 gives
$O(Ne^{-c_4 W})$ for the sum on the intersection for each
choice of the four terms, for some $c_4>0$. To spell out
the changes, use the four distinct offsets
$$
         F+qH,\quad F+q'H,\quad G+qH,\quad G+q'H
$$
for the sublists and all nine offsets for the omitted
slots. Repetitions among the latter represent one observation.
The fixed multiple of $W$ in the record count can be
increased by decreasing $c$ in §1. No early hit at a
contracting slot can be a hit in the omitted records at
the same prime after the polynomially many difference
divisors are removed as in Early Band §5. The extra five
offsets require only late observations. The argument thus
permits the separate $\ell_\lambda$ on every term. When
$q'=-q$ the only change is that the progression has step
$2pH$ with only one extra prime, so the same estimate holds.

Multiplying the count of starts by these bounds and by
$K^4/(|I^+|N^4)$ gives for (10)
$$
             \ll K^4\big(mb+M^3(e^{-c_4W}+x^{-\nu})\big).
$$
Together with (8)–(9), after summing $O(M^2)$ square roots,
this yields
$$
  (\mathcal S/Q)^2\le(1+O(K e^{-c_3W}))\mathcal S/Q
      +O\left(M^2 K^2
                  \sqrt{mb+M^3(e^{-c_4W}+x^{-\nu})}\right).
$$
Take $\kappa$ small in terms of $c_3,c_4$. Whenever
$b\le e^{-10\kappa W}$ this gives
$\mathcal S\le1+e^{-c_5W}$ for some $c_5>0$.
If at least $\lceil e^{10\kappa W}\rceil$ different gaps
exceeded $1+e^{-c_5W}$, choosing $\mu$ uniform on them
would contradict this bound. The atom estimate in §4 then
gives the stated exceptional proportion. This proves (7).

### A projection test on just the remaining terms

For one allowed sublist at a legal trial write
$$
     R_K(E)^2=\max_{\beta,\ |J|\le K}
         \sum_{j\in J}\left|\mathbb E_r
                    e(E+(\beta+j/N)r)\right|^2 ,
$$
where $J$ contains distinct residues modulo $N$.
Project onto the span of these orthonormal characters as
in §2. For either reference this gives
$$
 \begin{aligned}
 g_i&\ge\rho-\sqrt{D(p,F,t,\sigma)}
                       -\sqrt{1-R_K(E)^2}-o(1),\\
 R_K(E)&\le\sqrt{D(p,F,t,\sigma)}
                       +2\pi\sqrt{\mathbb E_r\|Y_i\|^2}.
 \end{aligned}
$$
For the second line use that the norm of an orthogonal
projection is at most one and
$|e(E)-e(U_i-A'_{i})|\le2\pi\|Y_i\|$.
Thus at exact agreement (7) holds also with the maximum
of $R_K(E)^2$ over the allowed sublists in place of $D$.
Even if the frequencies are chosen after seeing the remainder,
they would have to capture very little energy at most trials.
No proof that they capture enough to force a strict gain
is known here.
