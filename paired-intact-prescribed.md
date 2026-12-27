# Signed gains for prescribed remote rows

A particular row may contribute only $1/N$ of the weight of
a cosine mean. We show that **both** signed gains at a common
start can control that row's discrepancy with a coefficient
independent of $N$. One may prescribe any fixed number of
rows together. The last row has a different role under
doubling, so we treat it separately in §7.

The [mean spread comparison](paired-intact-spread.md#1-the-row-comparison)
uses two uniform rows. Here one of them can be prescribed.
The gains still use all the original rows, with their original
weights, signs and list lengths, at frequency one.

## 1. The comparisons

Use the [disjoint test](paired-disjoint.md#1-the-statistic)
at integer scale $X$. Write
$$
 \begin{gathered}
 m=\lfloor\log_2 X\rfloor+1,\qquad B=\ln m,\qquad b=\ln B,\qquad
 P=m/10,\qquad h_0=2\Pi,\qquad \Pi=\prod_{q\le P}q,\\
 M=m^3,\quad N=\lfloor X^{.8}\rfloor,\quad R=2N-1,\quad
 D=NM,\quad T=Dh_0,\qquad
 L=\left\lfloor\log_2\frac{X}{m e^{\sqrt B/4}}\right\rfloor .
 \end{gathered}
$$
Products indexed by $q$ run over primes. In particular
$T=X^{.8+.1/\ln2+o(1)}=o(X)$. Take any legal strict gap
$G=3g$, with $m^{1.08}\le G\le .075X$, $4\mid g$ and
$\operatorname{lcm}(1,\ldots,\lfloor\sqrt{\ln\ln X}\rfloor)\mid g$.
Legal step primes satisfy $M\le p\le2M$ and $p\nmid G+j$
for every $|j|\le3m$. Put $h=ph_0$. The physical starts
$t=3n-3+j_0$ for $4\mid n$, $.852X\le n\le.878X$,
$0\le j_0\le11$ form a consecutive scan from $2.556X+O(1)$
to $2.634X+O(1)$.

Let $\Delta_a f(t)=f(t+a)-f(t)$, $e(x)=\exp(2\pi\mathrm i x)$
and $\|x\|$ be distance to the nearest integer. Define
$$
 V(n)=\sum_{\substack{d\mid n,\ 1<d<n\\(n/d,\Pi)=1}}\varphi(d),
 \qquad Z_K(t)=\sum_{j=1}^K2^{-j}\Delta_G V(t+j),
 \qquad D_K(t)=\Delta_h Z_K(t).
$$
The infinite sums converge since $V(n)\le n$. For a uniform row
$N\le r\le R$ and each reference $i=0,1$, use the turns
$$
 \begin{aligned}
 A_{r,i}(t)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_{r,i}(t)&=D_\infty(t+2rh)-D_\infty(t+ih),&
 U_{r,i}(t)&=A_{r,i}(t)-Y_{r,i}(t).
 \end{aligned}
$$
The signed gain and the two mean discrepancies are
$$
 \begin{aligned}
 g_{i,p}(t)&=\mathbb E_r\big[\cos(2\pi U_{r,i}(t))
                              -\cos(2\pi A_{r,i}(t))\big],\\
 H_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|,&
 J_i(t)&=\mathbb E_r\|Y_{r,i}(t)\|^2 .
 \end{aligned}
$$
At a prescribed row $a$ put
$$
 d_a^0(t)=\|Y_{a,0}(t)\|,\qquad
 K_a(t)=\mathbb E_r\|Y_{a,0}(t)-Y_{r,0}(t)\|.
$$
The reference cancels in $K_a$. Dependence on $p$ is understood.
Use the coefficient of [Signed Mean §1](paired-intact-signed-mean.md#1-statement),
$$
 \begin{gathered}
 k=\lfloor B/b\rfloor,\qquad u=\lceil\sqrt{2b/\ln2}\rceil,\qquad
 F_P(n)=\prod_{q\le P,\ q\mid n}(1-1/q),\\
 \Phi(t)=\max_{1\le j\le u,\ v=0,1}2^{-j}F_P(t+vG+m+j),
 \qquad \Lambda(t)=\frac{k\Phi(t)}{um}.
 \end{gathered}
$$
For gaps satisfying (1) of [Gap Primes](paired-gap-primes.md)
one may use $\Lambda(t)=k\Phi(t)/m$ throughout, with the
implied constants in that condition fixed.

**Prescriptions.** Fix a positive integer $b_0$. On an interval
$I$ in the scan one may prescribe up to $b_0$ row indices
$\mathcal L_p(t)$ separately for each class of $t\bmod 2h$.
The choices can use all the data. More generally we allow
arbitrary sets depending on $t$ subject only to
$$
 \#\{(t,a):t\in I,\ a\in\mathcal L_p(t),\ t+2ah=z\}
                      \le b_0\qquad(z\in\mathbb Z).             \tag{1}
$$
Indeed all preimages of a fixed $z$ are in the same class,
and each prescribed index there determines at most one start.
Use zero for an empty maximum.

**Theorem.** Fix $0<\eta,\epsilon<1$ and $b_0$ as above.
There are $c,C>0$ depending only on these parameters such that
the following holds at every sufficiently large scale for every
legal strict gap. For any $0<\lambda\le1$ put
$$
 n_\lambda=(\log_2^*m-\log_2^*(1/\lambda))_+ ,
$$
where $\log_2^*x$ counts iterations of $\log_2$ until the
argument is at most one. Take any interval $I$ of consecutive
physical starts in the scan with
$$
             |I|\ge \big(C+(4-2\eta+\epsilon)n_\lambda\big)T.
$$
All but at most an $\eta$ proportion of legal step primes have
the following property. For **every** prescription with
$\mathcal L_p(t)\subset[N,R-1]$ there is a start $t\in I$
such that for **both** $i=0,1$,
$$
 \boxed{\displaystyle
 g_{i,p}(t)\ge c\left(
 \lambda H_0(t)+J_i(t)+\Lambda(t)H_i(t)
 +\max_{a\in\mathcal L_p(t)}
              \big(K_a(t)+\lambda d_a^0(t)\big)\right).}      \tag{2}
$$
The exceptional set may depend on $I,\lambda$ and the gap.
The start may also depend on the prime and prescription.

* Taking $\lambda=1$ gives a fixed linear coefficient on each
  prescribed $d_a^0$ in length $(4-2\eta+\epsilon)T\log_2^*m$,
  by using $\epsilon/2$ and absorbing $C$ for large $m$.
* Taking $\lambda=1/m$ gives a fixed linear coefficient on each
  $K_a$ in length $CT$. Thus any two prescribed rows have
  $\|Y_{a,i}-Y_{a',i}\|\le K_a+K_{a'}\ll g_{i,p}$ there.
  The spread of two independent uniform rows is at most $2K_a$.
* At the same start each prescribed row also satisfies
  $\|Y_{a,i}\|^2+\Lambda\|Y_{a,i}\|\ll g_{i,p}$ for $i=0,1$.
  Indeed $\|Y_{a,i}\|\le H_i+K_a$ and
  $\|Y_{a,i}\|^2\le J_i+K_a$, since squaring is
  $1$-Lipschitz on $[0,1/2]$.

**Including the endpoint.** Fix $1<\gamma<2.634/2.631$,
for example $\gamma=1.001$. There exist a fixed $c>0$ and
arbitrarily large integers $X_0$ such that at **every integer
scale** $X\in[X_0,\gamma X_0]$ the conclusion (2) holds
on the full scan with $\lambda=1$ and
$\mathcal L_p(t)\subset[N,R]$, for every legal strict gap.
Here $c$ can depend on $\eta,b_0,\gamma$.
This uses the actual complete divisor sums across scales.
All the gains guaranteed by (2) are positive if
$S=\sum_{n\ge1}2^{-n}\varphi(n)$ is irrational. The
inequalities allow vanishing discrepancies and give no
unconditional absolute positive lower bound.

### Finite lower bounds

For any integer $0\le q\le m$ set $K=m+q$ and form the
discrepancies with $D_K$ in place of $D_\infty$ at both ends.
In the right side of (2), one may use each such finite distance
reduced by $C_1 2^{-q}/B$ and truncated below at zero, before
taking squares, means or maxima. One may also apply the
reduction directly to the finite version of $K_a$. Here $C_1$
is an absolute constant. Indeed by the
[divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation),
$$
 V(n)\le n\sum_{q'>P,\ q'\mid n}\frac1{q'}\ll X/B
                   \qquad(n\le4X),
$$
where $q'$ runs over primes and there are at most
$\ln(4X)/\ln P$ terms. Use this bound through the first $m$
slots after $K$, then $V(n)\le n$ and geometric summation.
This gives $|D_\infty-D_K|\ll 2^{-q}/B$ uniformly at the
needed vertices. Each distance involves two such errors,
including the row difference since its reference cancels.

## 2. From a failure to small chords on average

Suppose (2) fails along a sequence with proposed $c=c_X\to0$,
$C\to\infty$. Thus $|I|/T\to\infty$. For each of more than
an $\eta$ proportion of primes choose one prescription for
which there is no successful start. Through §5 we allow even
$a=R$ in these prescriptions. We will also use the argument
for failures on the full scan.

Write
$$
 \begin{gathered}
 \mathcal A_p f(t)=\mathbb E_r f(t+2rh),\qquad
 w(t)=e(Z_L(t)-Z_\infty(t)),\qquad
 w_p(t)=w(t+h)\overline{w(t)},\\
 W_p=\mathcal A_p w_p,\qquad
 T_i(t)=D_\infty(t+ih)-D_m(t+ih),\qquad
 M_p=\mathcal A_p e(D_L).
 \end{gathered}
$$
We state the inputs to the proof from
[Signed Mean §2](paired-intact-signed-mean.md#2-the-remote-mean-and-its-periodic-approximation).
Uniformly $W_p=\rho+o(1)$, $T_i=O(1/B)$, where
$\rho=\exp(-1/(8\ln2))$. In fact on any $N$ consecutive
points of stride $2h$ in the working range,
$D_L-D_\infty$ modulo one has limiting distribution
$\rho\delta_0+(1-\rho)\,dx$ by the
[omission law](paired-poisson.md). The true omitted mean
is $\Re(e(T_i)W_p)=\rho+o(1)$. At each $t$ choose a reference
$i$ witnessing failure. The parentheses in (2) are bounded,
so its actual mean satisfies
$$
          \Re(M_p(t)e(-D_m(t+ih)))\ge\rho-o(1).
$$

Use $\sigma=\epsilon/100$ and
$\alpha=\min(2,2-\eta+\epsilon/10)$. Retain a family
$\mathcal P$ of failing primes with
$$
 |\mathcal P|\gg_{\eta,\epsilon}M/\ln M,\quad
 M\le P_0\le p\le1.01P_0,\quad p\le\alpha M,\qquad
 |\Im W_p(t)|=o(m^{-1})
$$
uniformly. By the prime number theorem at most
$\max(0,\eta-\epsilon/10)+o(1)$ of the legal primes exceed
$\alpha M$, since legality excludes only $O(m^2)$ primes.
The [imaginary part estimate](paired-intact-simultaneous.md#1-a-nearly-real-remote-omission-on-most-steps)
costs less than $\min(\eta,\epsilon/10)/2$ of the legal
primes. For controlled gaps discard also the $o(1)$ fraction
needed in [Local Gain §6](paired-intact-local-gain.md#6-a-larger-coefficient-for-controlled-gaps).
Then choose one band by pigeonhole. Use the uniform average
over this fixed family throughout.

By the [periodic model](paired-intact-model.md), with
$Q=2^{h_0}$ there is a single integer $K_*$ such that,
writing
$$
 \begin{gathered}
 Z^*(t)=e\left(\frac{2^tK_*}{(Q-1)(Q^2-1)}\right),\qquad
 F_p(t)=Z^*(t+h)/Z^*(t),\qquad \Xi(t)=e(2^tK_* /(Q+1)),\\
 U(t)=e(Z_\infty(t))/Z^*(t),\qquad
 x_p(t)=U(t+h)/U(t)=e(D_\infty(t))/F_p(t),
 \end{gathered}
$$
we have $M_p=\rho F_p+o(1)$ on each fixed strict concentric
fraction of $I$. Also $x_p(t)=1+o(1)$ wherever $|1-\Xi(t)|$
stays bounded below. The identities
$$
 F_p(t+2h_0)=F_p(t),\quad F_p(t+h)=\Xi(t)F_p(t),\quad
 \Xi(t+h_0)=\overline{\Xi(t)}
$$
follow from oddness of $p$ and $Q\equiv-1\bmod Q+1$.
Use
$$
 \ell_p=|1-x_p|,\quad d_p=\ell_p^2/2,\qquad
 Q_i(t)=\overline{\Xi(t)}^{\,i}\overline{x_p(t+ih)},\quad
 L_i=|1-Q_i|.
$$
Then exactly
$$
 x_p(t+1)=x_p(t)^2,\qquad
 e(Y_{r,i}(t))=x_p(t+2rh)Q_i(t).                              \tag{3}
$$
The first identity uses integrality of the departing slot.
At a witnessing reference $Q_i=1+o(1)$ by the formula for
the actual mean and $T_i=o(1)$. Consequently
$$
                  \min(\ell_p(t),\ell_p(t+h))=o(1).          \tag{4}
$$
Indeed if $\Xi(t)=1+o(1)$ the witness suffices. On any
subsequence where $|1-\Xi(t)|$ stays bounded below use the
model estimate for $x_p(t)$.

For a width $\omega>0$ and interval $J$ of possible centers put
$$
 \delta_\omega(J)=
   \sup_{y\in J}\frac1D\sum_{|j|\le\omega D/2}
                         \mathbb E_p\ell_p(y+jh_0).
$$
On the concentric interval $J_0$ of length $(1-\sigma)|I|$
rounded inwards, $\delta_\sigma(J_0)=o(1)$ by Cauchy and
[(8) of the model](paired-intact-model.md#2-most-classes-modulo-each-step),
which bounds the mean squared chord on each fixed multiple
of $D$ sites. All uses of the model and (4) within $O(T)$ of
$J_0$ fit in a fixed slightly larger interior of $I$.

## 3. Two tests at the start of a row average

Write
$$
 \begin{aligned}
 R_p(t)&=\Re\big(w_p(t)(1-x_p(t))\big),&
 \Gamma_p&=\mathcal A_p(w_p(x_p-1)),\\
 V_i(t)&=e(T_i(t))W_p(t),&
 B_p^*(t)&=\max_{a\in\mathcal L_p(t)}\ell_p(t+2ah).
 \end{aligned}
$$
By periodicity $M_p/F_p=W_p+\Gamma_p$, so
$$
 -g_{i,p}=\Re\big(e(T_i)Q_i\Gamma_p+V_i(Q_i-1)\big),\qquad
 -\Re\Gamma_p=\mathcal A_p R_p,\qquad
 |\Gamma_p|\le\mathcal A_p\ell_p .
$$
For a prescribed row the chord bound $|1-e(x)|\ge4\|x\|$
and (3) give
$$
 \begin{aligned}
 4d_a^0(t)&\le\ell_p(t+2ah)+\ell_p(t),\\
 4K_a(t)&\le\ell_p(t+2ah)+\mathcal A_p\ell_p(t).
 \end{aligned}                                                 \tag{5}
$$
Thus at a witnessing reference the entire right side of (2)
is at most
$$
 o(1)\big(\mathcal A_p\ell_p+B_p^*+\lambda\ell_p(t)
                           +L_i^2+\Lambda L_i\big).
$$
Indeed $4\|Y_{r,i}\|\le\ell_p(t+2rh)+L_i$ and
$\ell_p^2\le2\ell_p$. Since $e(T_i)Q_i=1+o(1)$ at the
witness, we can bound $\mathcal A_pR_p$ above by this last
error plus $\Re(V_i(Q_i-1))$.

Use the two indicators $S_p$ of
[Local Gain §2](paired-intact-local-gain.md#2-two-tests-for-the-sources).
For every fixed $y$, on every interval of at least $N/m^7$
consecutive rows in the original list, their means at
$y-2rh$ are $(1+o(1))\kappa$ uniformly in the working
interior. We give the resulting bounds at $S_p(t)=1$.

1. Take $S_p=\mathbf1_{\max_i |T_i|\le m^{-.98}}$,
   $\kappa=1$, $e_0=m^{-1.96}$. The count follows by Markov
   from the reverse mean absolute tail estimate
   $O(1/(mB)+1/p+m^8B/N)$. Here $\Re V_i>.8$ and
   $|\Im V_i|\ll m^{-.98}$. Thus
   $\Re(V_i(Q_i-1))\le-.4 L_i^2+O(m^{-.98})L_i$.
   Absorb the small quadratic error and complete the square,
   using $\Lambda\ll m^{-.98}$, to obtain
   $$
    \mathcal A_p R_p
       \le o(1)\mathcal A_p\ell_p+
             O\big(B_p^*+\lambda\ell_p(t)+e_0\big).           \tag{6}
   $$
2. Use the signed tail selection in the same lemma with
   $k'=\lfloor B/(10b)\rfloor$ and
   $\kappa=(\ln2/(3B))^{k'}/k'!=m^{-.2+o(1)}$, $e_0=0$.
   It ensures $|T_i|\le m^{-1/2}$ at both references and
   $|T_1|\gg\Lambda$ with sign opposite to $\Im\Xi$
   whenever the latter is nonzero. For the larger coefficient
   use the selection of Local Gain §6. In both cases
   $\Lambda\gg B^{1-o(1)}/m$, so the imaginary part error in
   $W_p$ is $o(\Lambda)$. Hence for some fixed $a_*>0$,
   $$
    \Re(V_i(Q_i-1))\le
       -.3 L_i^2-a_*\Lambda L_i+O(m^{-1/2})\ell_p(t+ih).
   $$
   To see this, the real part equals
   $-(\Re V_i)L_i^2/2-\Im V_i\Im Q_i$. For $i=1$ replace
   $\Im Q_1$ by $-\Im\Xi$ at cost $O(\ell_p(t+h))$ in
   that factor, use the sign and
   $L_1\le |\Im Q_1|+L_1^2/2$. At $i=0$ use
   $L_0=\ell_p(t)$. Absorbing the two small witness errors
   involving $L_i$ now gives
   $$
    \mathcal A_p R_p
      \le o(1)\mathcal A_p\ell_p+
                  O\big(B_p^*+\ell_p(t)+\ell_p(t+h)\big).    \tag{7}
   $$

Both bounds apply to the full remote average. The indicators
only select starts at which to test the assumed failures.

## 4. A local estimate with the prescribed rows

Use either of two choices for an interval $J\subset J_0$ of
length at least $40T$.

* In the ordinary step take $\omega=\sigma$, either test,
  $\beta=2\alpha$ and $e_*=e_0$.
* In a preliminary step use the first test only,
  $\sigma 2^{-\log_2^*m-2}\le\omega\le\sigma$,
  $\beta=0$ and $e_*=e_0+\lambda$. Bound
  $\lambda\ell_p(t)\le2\lambda$ directly in (6).

Let $J'$ be obtained by removing
$\lceil(\beta+5\omega)T\rceil$ sites on the left and
$\lceil5\omega T\rceil$ on the right. There are fixed
$c_0,C_0>0$ such that, with $\delta=\delta_\omega(J)$,
$$
 \begin{gathered}
  1\le A\le3m,\qquad A\ \text{integral},\qquad
              A^2\delta\le c_0\omega^2\kappa\\
  \Longrightarrow\qquad
  \delta_\omega(J')\le
       \frac{C_0}{\omega}\big(e_*+\kappa^{-1}2^{-A}\big).
 \end{gathered}                                                \tag{8}
$$
The shorter margins of the preliminary step are possible
because the extra chords in $B_p^*$ all lie on the receiving
side. We prove (8) including the dependence on $\omega$.

### Removing starts on reverse lists

Fix $t_0\in J'$ and use coordinates $y=t_0+jh_0+s$,
$0\le s\le m^2$. Choose real $a_-,a_+$ such that
$$
 \begin{gathered}
 a_+-a_-=25D,\qquad a_-\le-\omega D,\qquad a_+\ge\omega D,\\
 [t_0+(a_--(\beta+3\omega)D)h_0,\
                  t_0+(a_++3\omega D)h_0]\subset J.
 \end{gathered}
$$
The available interval in spatial indices after the indicated
margins is longer than $25D$ and contains $[-\omega D,\omega D]$,
which permits this choice. Use the source and receiving ranges
$$
 \mathcal S_p=[a_--2Np-\omega D,\ a_+-4Np+\omega D],
 \qquad \mathcal R=[a_--\omega D,\ a_++\omega D].
$$
For every row $r$, $\mathcal S_p+2rp\subset\mathcal R$.
In the preliminary step some sources may lie outside $J$,
but they remain in a fixed strict interior of $I$ since
$|I|/T\to\infty$.

Restrict $S_p(t)$ further to $\widetilde S_p(t)$ by requiring
for every integer $0\le v\le A$
$$
 \begin{aligned}
  \ell_p(t+2ah+v)&\le .4 &&(a\in\mathcal L_p(t)),\\
  \ell_p(t+v),\ \ell_p(t+h+v)&\le .4
                              &&\text{in the ordinary step only}.
 \end{aligned}                                                \tag{9}
$$
These are the prescribed rows at the original $t$, held fixed
through the test. When a chord remains this short the centered
argument has norm at most $.1$ in turns and doubles exactly as
a real number. Its initial length is therefore $O(2^{-A})$.
Both (6) and (7) on the restricted starts give
$$
      \mathcal A_pR_p\le o(1)\mathcal A_p\ell_p
                                  +O(2^{-A}+e_*).             \tag{10}
$$

We use [Signed Mean §5, (13)](paired-intact-signed-mean.md#5-controlling-short-intervals).
At a fixed ordinary offset write $y_k=y_*+kh_0$. Call a block
of $M$ consecutive indices active at threshold $\theta>0$
if for some $k$ in it and some $p\in\mathcal P$ either
$\ell_p(y_k)$ or $\ell_p(y_k-h)$ exceeds $\theta$.
On an enlargement of each active block by $O_\theta(M)$
indices at each end,
$$
                 \sum_k\mathbb E_p d_p(y_k)\gg_\theta M .    \tag{11}
$$
The constants also depend on our fixed prime density.
This estimate uses (4) and the common $U$ giving all the
chords in (3). It applies to all the blocks below because
their enlargements stay in the working interior.

For fixed $j\in\mathcal R,s,p$ we claim that among **all**
$N$ rows, the fraction for which $j-2rp\in\mathcal S_p$ and
$t=y-2rh$ fails (9) is
$$
                              O(A\delta/\omega).              \tag{12}
$$
Fix $v$ and tile the indices at offset $s+v$ by blocks of $M$.
The prescribed vertices are $z+v$, $z=t+2ah$.
All distinct $z$ on this reverse list differ by multiples of
$2h$. Thus each block contains at most one distinct prescribed
vertex, counted at most $b_0$ times by (1), since $t$
determines $r$. The two ordinary local tests likewise each
have at most one vertex per block. All prescribed indices
are in $\mathcal R$ since $a$ is itself a row. In the ordinary
step the two additional indices lie between
$a_--(2\alpha+\omega)D$ and $a_++\omega D$.

Every failure makes a block active at threshold $.4$.
The enlargements in (11) overlap boundedly and fit between
$a_--(\beta+2\omega)D$ and $a_++2\omega D$, since
$M=o(\omega D)$. Cover this range by $O(1/\omega)$ windows of
radius $\omega D/2$ with centers in the range. Their physical
centers at offset $s+v$ lie in $J$ since $m^2+3m=o(\omega T)$.
As $d_p\le\ell_p$, there are $O(D\delta/(\omega M))$ active
blocks in question. Multiply by $b_0+2$, sum over $v$, and
use $D/M=N$ to obtain (12). No independence of the prescription
and the tests has been assumed.

### Passing to common receiving weights

Let $A'=2A/\omega$ and use
$$
 \begin{aligned}
 B_p(j)&=\exp\big(-A'\operatorname{dist}
                      (j,[a_--2Np,a_+-4Np])/D\big),\\
 V_p(j)&=\frac1{2Np}\int_0^{2Np}
            \exp\big(-A'\operatorname{dist}
                        (j-u',[a_-,a_+-2Np])/D\big)\,du',\\
 V_*(j)&=V_{P_0}(j).
 \end{aligned}
$$
Then $V_*/1.01\le V_p\le V_*$. Indeed for $j$ left of
the midpoint of $[a_-,a_+]$ the right endpoint of the
integration kernel is irrelevant since $2Np\le4D$.
The integrand is nonincreasing in $u'$ and independent of
$p$. The two comparisons follow by varying the averaging
length. On the other half use reflection. For
$|j|\le\omega D/2$ we have $V_*(j)\ge\omega/8$ by an
interval of length $\omega D/2$ where the integrand is one.

Uniformly for $j\in\mathcal R$ and $0\le s\le m^2$,
$$
 \begin{split}
 .97\kappa V_*(j)-e^{-2A}
 &\le\mathbb E_r\mathbf1_{\mathcal S_p}(j-2rp) B_p(j-2rp)
                         \widetilde S_p(y-2rh)\\
 &\le1.01\kappa V_*(j).
 \end{split}                                                   \tag{13}
$$
First use the original $S_p$ with no range restriction.
Partition the rows into consecutive intervals of lengths
between $N/m^7$ and $2N/m^7$. On each, $B_p(j-2rp)$
varies by relative $O(A/(\omega m^7))=o(1)$, so the reverse
counts in §3 yield $(1+o(1))\kappa$ times the unrestricted
weight mean. With $u'=2(r-N)p$ this last mean is a Riemann
sum for $V_p(j)$ with relative error $O(A/(\omega N))=o(1)$
by the logarithmic Lipschitz bound $A'/D$. Moreover
$$
                  \max_r B_p(j-2rp)\ll (A/\omega)V_p(j).
$$
Indeed from a maximizer one may move a distance $D/A'$
inside the integration interval in at least one direction
while keeping at least $e^{-1}$ times the maximum.
Restricting to $\mathcal S_p$ costs at most $e^{-2A}$ in
absolute terms. Within this range (12) costs at most
$O(A^2\delta/\omega^2)V_p(j)$, at most $.01\kappa V_p(j)$
by choosing $c_0$ small. The comparison with $V_*$ gives
(13).

### Comparing the weighted sums

Put
$$
 \begin{gathered}
 u_0(y)=\min(1,|1-w(y)|),\qquad
 E_p(y)=2(u_0(y)+u_0(y+h))\ell_p(y),\\
 [f]=\sum_{j\in\mathcal R}\sum_{s=0}^{m^2}
        V_*(j)e^{-.01s}\mathbb E_p f_p(t_0+jh_0+s),
                        \qquad W=[\ell].
 \end{gathered}
$$
We have $R_p\ge d_p-E_p$ by $|w_p-1|\le 2(u_0(y)+u_0(y+h))$.
We verify the two estimates
$$
 [d]\ge .49W-O(D e^{-.009m^2}),\qquad
 [E]\le .32W+O(D e^{-A}).                                    \tag{14}
$$

For the first, abbreviate $\ell=\ell_p(y)$,
$\ell'=\ell_p(y+1)$. Then
$\ell'=2\ell\sqrt{1-\ell^2/4}$ and
$2\ell-\ell'\le\ell^2$. Shift the $s$ sum forward by one,
using $\sum_{j\in\mathcal R}V_*(j)=O(D)$. The coefficient
of $W$ is at least $(2-e^{.01})/2>.49$. Also for any small
fixed $\theta>0$ the contribution of $\ell\le\theta$ to
$W$ is
$$
 O(\theta^{1-.01/\ln2})W+O_\theta(D e^{-.009m^2}).             \tag{15}
$$
Advance by $\lfloor\log_2(1/(4\theta))\rfloor$ ordinary steps.
The centered argument does not wrap, so the chord grows by
a factor $\gg1/\theta$. The weight cost is at most
$\theta^{-.01/\ln2}$, and the terminal strip gives the
second term.

For the second estimate in (14), the spatial weight changes
by relative $o(1)$ on every fixed multiple of $M$ sites,
since $A/(\omega N)=o(1)$. Within any such distance of the
ends of $\mathcal R$ its value is at most $e^{-A}$, by the
outer margins $\omega D$ of the kernel. Translate the term
with $u_0(y+h)$ by $p$ indices. Then
$$
 [E]=2\big[u_0(y)(\ell_p(y)+\ell_p(y-h))\big]
                                  +o(W)+O(D e^{-A}).
$$
Tile each fixed-$s$ interval by blocks of $M$ consecutive
indices, charging the partial ends to this same error.
At threshold $\theta$, the total weight of the sites in
active blocks is $O_\theta(W+D e^{-A})$ by (11),
$d_p\le\ell_p$, bounded overlap and the weight comparison on
each enlargement. Blocks whose enlargements cross an end
are covered by the end estimate.

On an active block, by (4) at $y-h$ and the triangle
inequality, the sum of the two incident chords differs from
$|U(y+h)-U(y-h)|$ by $o(1)$ uniformly. Use the
[local endpoint estimate, Signed Mean (12)](paired-intact-signed-mean.md#5-controlling-short-intervals)
on that block. For $y$ ranging over its $M$ sites uniformly
it gives
$$
 \mathbb E_{y,p} u_0(y)|U(y+h)-U(y-h)|
       \le .076\,\mathbb E_{y,p}|U(y+h)-U(y-h)|+o(1).
$$
This applies to arbitrary unit values at the neighboring sites.
The total additive error, including weight variation, is
$o_\theta(W)+O_\theta(D e^{-A})$ by the active weight bound.
The two incident chords together have total weighted sum
at most $(2+o(1))W+O(D e^{-A})$. On inactive blocks both
chords are at most $\theta$, so (15) applies after translating
the second chord back. Since $4\cdot.076=.304$, first choose
$\theta$ small and then take $X$ large to prove (14).

Finally sum (10) over source indices $j\in\mathcal S_p$ at
$t=t_0+jh_0+s$ with weights
$B_p(j)e^{-.01s}\widetilde S_p(t)$, summing also over $s$
and averaging over $p$. The total weight is $O(D)$.
In the remote terms change indices by $2rp$ and apply (13)
separately to the nonnegative quantities $d_p,E_p,\ell_p$.
This gives
$$
 .97\kappa[d]\le 1.01\kappa[E]+o(\kappa W)
                       +O(D(e^{-2A}+2^{-A}+e_*)).
$$
Now $.97\cdot.49>1.01\cdot.32$. By (14) and the fact
$e_*=0$ whenever $\kappa\ne1$,
$$
                   W/D\ll e_*+\kappa^{-1}2^{-A}.
$$
At $s=0$ we have $V_*\ge\omega/8$ on the window about $t_0$.
Taking the supremum over $t_0$ proves (8).

## 5. Iteration

We now prove that on a remaining interval $J_f$ of length
$\gg_\epsilon |I|$ all retained primes satisfy
$$
             x_p(t)=1+o(1)\qquad(t\in J_f)                    \tag{16}
$$
uniformly. We keep the original family and model throughout.

### Preliminary steps

Put $Y_*=\min(m,1/\lambda)$. Pass to a subsequence on which
$Y_*$ stays bounded or tends to infinity. In the bounded case
skip the preliminary steps. In the other case start from
$J_0$ and take $\omega_j=2^{-j}\sigma$. Put
$\delta_j=\delta_{\omega_j}(J_j)$,
$\zeta_j=\delta_j^{-1/4}$ with infinity allowed. We have
$\zeta_0\to\infty$ by §2.
Until $\zeta_j\ge Y_*^{.2}$, apply the preliminary step of (8)
with
$$
                    A=\lfloor c_1\omega_j \zeta_j^2\rfloor
$$
for sufficiently small fixed $c_1>0$. Use its $J'$ as
$J_{j+1}$. Since $\omega_{j+1}\le\omega_j$, (8) gives
$$
 \delta_{j+1}\le \frac{C_0}{\omega_j}
                         (m^{-1.96}+\lambda+2^{-A}).
$$
For $j\le\log_2^*Y_*+1$, $1/\omega_j=Y_*^{o(1)}$.
Inductively before stopping,
$$
       \zeta_j\ge 2^j \zeta_0,\qquad
       \zeta_{j+1}\ge\min\{Y_*^{.2},\exp(\zeta_j)\}.                  \tag{17}
$$
Indeed $\omega_j \zeta_j\ge\sigma \zeta_0\to\infty$ and
$\ln(1/\omega_j)=o(\zeta_j)$. Thus $A$ is between $1$ and
$3m$, $A^2\delta_j\le c_1^2\omega_j^2$, and the exponential
term after division by $\omega_j$ is $o(e^{-4\zeta_j})$.
The other terms are $Y_*^{-1+o(1)}=o(Y_*^{-.8})$.
This proves the second inequality, which gives the first
for the next step unless already stopped.

As $\exp(u)\ge 2^u$, at most $\log_2^*Y_*+1$ steps are needed.
Their total cost in interval length is $O(T)$ by summability
of the $\omega_j$. Remove one further $T$ at each end and
return to width $\sigma$. Covering a window of radius
$\sigma D/2$ by $O(1/\omega_j)$ smaller windows with centers
still in $J_j$ shows that the new density is at most
$Y_*^{-.8+o(1)}$.

### Ordinary steps

At fixed width $\sigma$ use (8) with the first test and
$$
             A=\left\lfloor
                 \min(3m,\sqrt{c_0}\,\sigma\delta^{-1/2})
                \right\rfloor
$$
using $3m$ when $\delta=0$. As long as the input density is
sufficiently small the new density $\delta'$ satisfies
$$
 \delta'\ll m^{-1.96}+\exp(-c_2/\sqrt\delta),\qquad
 (\delta')^{-1/4}\ge\min(m^{.47},\exp(\delta^{-1/4}))
$$
for a fixed $c_2>0$ and large scales. The second assertion
uses $m^{-1.96}=o(m^{-1.88})$ and
$\exp(-c_2u^2)=o(e^{-4u})$ for $u\to\infty$.
The starting inverse fourth root tends to infinity and,
when $Y_*\to\infty$, exceeds $\log_2 Y_*$. Hence
$n_\lambda+O(1)$ steps suffice to reach density at most
$m^{-1.88}$. Indeed each exponentiation by base two adds one
to the iteration count of $\log_2$, and
$\log_2^*m-\log_2^*Y_*=n_\lambda$. For bounded $Y_*$ the
additive constant may depend on the subsequence bound.

Use the second test with $A=\lfloor m^{.6}\rfloor$.
Then $A^2\delta\le m^{-.68}=o(\sigma^2\kappa)$, so (8)
gives a density exponentially small in $m^{.6}$. The second
test once more with $A=3m$ gives
$$
             D\delta_\sigma(J_f)\ll
                  Dm^{.2+o(1)}2^{-3m}=o(1).
$$
A single chord bounded away from zero at any center of $J_f$
would contradict this by (11), since the entire enlargement
fits in its window. This proves (16).

For the length check each ordinary step spends at most
$$
 (2\alpha+10\sigma)T+2\le (4-2\eta+.3\epsilon)T+2.
$$
The initial length is at least $(1-\sigma)|I|-2$, and
$(1-\sigma)(4-2\eta+\epsilon)>4-2\eta+.3\epsilon$.
The strict margin and $C\to\infty$ therefore leave
$\gg_\epsilon |I|$ sites, with $|I|/T\to\infty$.
Every application indeed starts with at least $40T$ sites.
On the full scan the total removed after forming $J_0$ is
$O(T(1+\log_2^*m))=o(X)$ when $\lambda=1$.

## 6. Simultaneous gains before the last row

Fix a retained prime. Write $x_p(t)=e(v(t))$ with $v(t)$
centered in $[-1/2,1/2)$. By (3) and (16), $v$ doubles
without wrapping throughout $J_f$. It vanishes identically
or has one fixed sign $\tau$, taken to be $+1$ in the
zero case. In the middle half of $J_f$,
$$
 e(Y_{r,i}(t))=\overline{\Xi(t)}^{\,i}e(a_{r,i}(t)),\qquad
 a_{r,i}(t)=(2^{2rh}-2^{ih})v(t).                              \tag{18}
$$
All row shifts are $O(T)=o(|J_f|)$. Each $a_{r,i}$ is
$O(2^{-c_3|I|})$ for some $c_3>0$ by the remaining doublings
before the right end. In particular
$$
 |a_{r,i}|\le 2^{1-2(R-r)h}|a_{R,i}|,\qquad
     \tfrac12|a_{r,0}|\le |a_{r,1}|\le |a_{r,0}|.
$$
Consequently, for **every** $a\le R-1$ in the row list,
$$
 d_a^0\le 2^{1-2h}d_R^0\le 2^{1-2h}N H_0,\qquad
 K_a\le H_0+d_a^0.                                             \tag{19}
$$
Here $2^{1-2h}N=o(1)$. This is where the endpoint restriction
enters the proof.

On any progression of $N$ starts of stride $2h$ in this
middle half, a positive fraction satisfy
$$
              \tau\sin(2\pi U_{R,i}(t))>.1\qquad(i=0,1).       \tag{20}
$$
Indeed the two omissions at the last row have the common
remote turn $(D_L-D_\infty)(t+2Rh)$ plus $T_i=O(1/B)$.
Apply the omission law of §2 to the translated progression,
for instance with signed sine greater than $.2$.
Taylor expansion of the full first gain using (18) gives
$$
 N g_{0,p}=2\pi a_{R,0}\sin(2\pi U_{R,0})
               +O(2^{-2h}|a_{R,0}|+|a_{R,0}|^2).
$$
The two error terms follow by summing the geometric bounds
on the earlier rows and on the quadratic remainders.
Thus at (20), $g_{0,p}\gg |a_{R,0}|/N\gg H_0$.

If $\Xi$ is identically one the same calculation gives
$g_{1,p}\gg H_0$ there and $H_1\le H_0$. Otherwise some
residue modulo $2h_0$ has $\Xi(t)=e(\xi)$ with
$\|\xi\|\ge1/3$. Indeed $\Xi$ is periodic and squares on
each ordinary step. If every norm were less than $1/3$
the centered lifts would double exactly around a whole
period and vanish. Choose the progression in (20) above
this residue, possible since $2Nh\le4T$. Along it (18) and
the omission mean give
$$
            g_{1,p}=\rho(1-\cos(2\pi\xi))+o(1)>1.25
$$
since $3\rho/2>1.25$.

In each case (19), $J_i\le H_i/2$ and boundedness of
$\Lambda$ give both inequalities (2) for $c_X$ small enough.
This contradicts the chosen failure, including if $H_0=0$.
The theorem for rows through $R-1$ follows.

## 7. The last row on blocks of integer scales

The endpoint $R$ can dominate $H_0$ by a factor of order $N$
in (18). Instead of using (19) for it, we rule out the
persistence of (16) across scales of the actual arithmetic.

For every row the series $S$ of §1 gives
$$
 Y_{r,i}(t)\equiv
        -2^t(2^G-1)(2^h-1)(2^{2rh}-2^{ih})S\pmod1.            \tag{21}
$$
Indeed
$V(n)=n F_P(n)-\mathbf1_{(n,\Pi)=1}-\varphi(n)$ for $n>1$
by summing totients over divisors before removing the two
endpoints. The first two terms together are affine along
each $h$ progression. Their contribution to $D_\infty$ is
constant there and cancels in $Y_{r,i}$. Dropping integer
prefixes from the remaining series gives (21), as in
[Disjoint §2](paired-disjoint.md#2-disjointness-and-exact-cancellation).
If $S$ is rational, the order of two modulo the odd part of
its denominator eventually divides $G$ by the lcm condition.
The power of two in the denominator divides $2^t$. Hence
all discrepancies vanish and the result follows. If $S$ is
irrational all these distances are nonzero.

Suppose now that $S$ is irrational and the endpoint assertion
fails for some fixed $\gamma$ in §1. For every positive
integer $j$ and every sufficiently large integer $X_0$ there
would be a scale $X\in[X_0,\gamma X_0]$ with a gap for which
more than an $\eta$ proportion of primes fail (2) at
$c=1/j$ on the full scan, with $\lambda=1$ and the endpoint
allowed. Take increasing integer thresholds tending to
infinity for these statements. Starting above the first
threshold, use the largest available $j$ at each $X_0$ and
then restart at $X_0=X+1$ after each chosen failing scale.
We obtain an increasing sequence of failing scales with
$c_X\to0$ and successive terms satisfying $X'\le\gamma(X+1)$.

Choose $\delta>0$ sufficiently small that
$$
            \gamma(2.556+\delta+.075)<2.634-\delta .
$$
Apply §§2–5 on this sequence with fixed $\epsilon$ sufficiently
small that $.078\sigma/2<\delta$. The full scan has length
$.078X+O(1)$, and the trimming after $J_0$ costs $o(X)$.
Thus (16) holds both at $t$ and at $t+2Rh$ throughout
$$
 u_X=\lceil(2.556+\delta)X\rceil\le t\le
 v_X=\lfloor(2.634-\delta)X\rfloor
$$
since $2Rh=O(T)=o(X)$. Take any one retained prime at each
scale and put $Q_X'=(2^G-1)(2^h-1)(2^{2Rh}-1)$.
By (3), (16) and (21),
$$
          \|2^t Q_X'S\|=d_R^0(t)<1/3,\qquad
                   \log_2 Q_X'\le .075X+o(X).
$$
Successive nearest integers to $2^tQ_X'S$ double exactly,
since the difference from twice the previous integer is an
integer of absolute value less than one. Thus some integer
$b_X$ satisfies
$$
          \left|S-\frac{b_X}{2^{u_X}Q_X'}\right|
                          \le\frac1{3\cdot2^{v_X}Q_X'} .
$$
Clear $2^{u_{X'}}Q_X'Q_{X'}'$ from the difference of the
approximants at successive scales. The resulting integer
has absolute value at most
$$
       \frac13\left(2^{u_{X'}-v_X}Q_{X'}'
                         +2^{u_{X'}-v_{X'}}Q_X'\right)=o(1).
$$
For the first term use $X'\le\gamma(X+1)$ and the strict
inequality defining $\delta$. For the second use $X\le X'$
and $2.556+\delta+.075<2.634-\delta$. The rational
approximants eventually coincide and converge to $S$,
a contradiction. This proves the endpoint assertion.
