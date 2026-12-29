# Seven disjoint sums at many complete inputs

In the [disjoint trial](paired-disjoint.md#1-the-statistic) we select
about $(\ln\ln X)/8$ inputs at each base. On every selected input
we use **all the original proper divisors**, in seven disjoint groups.
The weighted sums have joint Haar law on every fixed set of coordinates.
Their original signed total also has vanishing first harmonic, even
against the true omission and with a further band of actual terms
included at every early slot. This leaves a complement whose effect
modulo one is unknown.

## 1. The trial and the estimates

Use $e(x)=\exp(2\pi i x)$, $\Delta_a f(x)=f(x+a)-f(x)$ and
$$
 A=\ln X,\quad B=\ln A,\quad m=\lfloor\log_2 X\rfloor+1,
 \quad P=m/10,\quad \Pi=\prod_{p\le P}p.
$$
Here and below products indexed by primes use each prime once.
Take any strict gap $G$ of the disjoint trial and any allowed prime
$p_*\in[m^3,2m^3]$ dividing none of $G+e'$ for $|e'|\le3m$.
The physical step, number of rows and remote depth are
$$
 h=2p_*\Pi,\quad N=\lfloor X^{.8}\rfloor,\quad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt{\ln m}/4)}\right\rfloor .
$$
Draw $t$ uniformly from the consecutive scan of the integers $3n-3+j_0$
with $4\mid n$, $.852X\le n\le .878X$, $0\le j_0\le11$, and $r$
independently from the integers in $[N,2N)$. The ten bases used below are
$$
 \underbrace{t+2rh+\{0,h,G,G+h\}}_{\text{four remote}},
 \qquad
 \underbrace{t+\{0,h,2h\}+\{0,G\}}_{\text{six reference}} .
$$
Their pairwise separations exceed $3m$ by the choice of $p_*$ and
the size of $h$. All slots are within $[2X,3X]$ with room for $O(m)$
extra shifts, since $G\le .075X$ and $Nh=X^{.8+.1/\ln2+o(1)}$.

For $n>1$ put
$$
 V(n)=\sum_{\substack{1<d<n,\ d\mid n\\(n/d,\Pi)=1}}\varphi(d)
     =nF_P(n)-\chi_P(n)-\varphi(n),
 \qquad
 F_y(n)=\prod_{p\le y,\ p\mid n}(1-1/p),\quad
 \chi_y(n)=\mathbf1_{(n,\prod_{p\le y}p)=1}.
$$
The identity follows by first including both endpoints when allowed
and summing the totients. Define
$$
 D_k(x)=\sum_{j=1}^k2^{-j}\Delta_G\Delta_h V(x+j),\qquad
 A_i=D_L(t+2rh)-D_m(t+ih),\qquad
 U_i=A_i-D_\infty(t+2rh)+D_\infty(t+ih)\quad(i=0,1).
$$
Thus $U_i$ is the true finite reading minus its infinite continuation.

### A selection independent of the Fourier coefficients

Set
$$
  T=A^{.70},\qquad R=T/B^2,\qquad u=B^2 A^2/T^2.
$$
Take primes $p\in\mathcal P$, $q\in\mathcal Q$ in the complete
dyadic intervals $(2^a,2^{a+1}]$ within the respective ranges
$$
       [e^{A/B-T/2},e^{A/B-T/2+u}],\qquad
       [e^{A-A/B-T/2},e^{A-A/B-3T/8}].
$$
At each base select **every** integer slot $R\le j\le2R$ at which
the input $n$ (base plus $j$) has the form
$$
                      n=Dpq.                                    \tag{1}
$$
Since $u=o(T)$ we have $.8T\le\ln D\le1.1T$ and both primes
exceed $D$. The representation is unique. Write
$F(D)=\varphi(D)$, $C(D)=DF_P(D)$, $H(D)=C(D)-F(D)$.
At each such slot record the seven turns obtained by multiplying
the following vector by $2^{-j}$.
$$
 \big(F(D),\ H(D)-\chi_P(D),\ (p-1)F(D),\ (p-1)H(D),
        \ (q-1)F(D),\ (q-1)H(D),\ (p-1)(q-1)H(D)\big).          \tag{2}
$$
Indeed the admissible divisors have form $d'p^a q^b$ for $d'\mid D$,
$(D/d',\Pi)=1$, $a,b\in\{0,1\}$. The sum of $\varphi(d')$ over
such $d'$ is $C(D)$, of which $F(D)$ comes from $d'=D$. For
$(a,b)=(0,0)$ the endpoint one is excluded, and for $(1,1)$ the
endpoint $n$ is excluded. This proves disjointness and shows that the
entries before weighting sum to $V(n)$.

Let $Z$ be the array of these turns at the four remote bases and $Z'$
the array at the six reference bases, ordered by slot within each base.
Keep the original signs in the Fourier coefficients.

### Laws with extra observations

At each base the number of selections is
$$
                        (1+o_{\Pr}(1))B/8.                       \tag{3}
$$
For either array use its whole random length, with an integer
coefficient vector prescribed for each possible vector of base counts.
Require the coefficients to be bounded by $\exp(T^{.40})$ and the
vector to be nonzero whenever all those counts lie in $[.12B,.13B]$.
In particular one can use any nonzero vector on just the first
$\lfloor B/9\rfloor$ selections per base, putting zero on later
selections and using an arbitrary default on failure.

Take $W=\lfloor c\sqrt A\rfloor$ for a sufficiently small fixed
$c>0$, and $K_0=\lceil3T\rceil$. At the four remote bases let
$\mathcal H$ consist of the following data.

* Record all selected slot indices, and $t+2rh\bmod 2^{K_0}$.
* At the first $W$ slots of the four bases record every prime
  $P<p_0\le e^W$ dividing each input.
* Also record the same prime divisibilities on the four remote bases
  at slots $L-W+1,\ldots,L+\lfloor W/2\rfloor$.

At the six reference bases record the first two items only in
$\mathcal H'$, using
$t\bmod2^{K_0}$ in place of the remote residue and including $t\bmod\Pi$.
For coefficients $b,b'$ as above, designate within each array the
first selected slot with nonzero seven-vector of coefficients.
Enlarge each record by the exact labels $D,p$ and all seven turns
modulo one at **every other selected slot of that array**. If the
seven coefficients at the designated slot are all equal and nonzero,
include even its $D$. If there is no designated slot make no
enlargement.

Then for integers $|l_0|,|l_1|\le e^{W/5}$,
$$
 \boxed{\begin{aligned}
 \mathbb E_t\left|\mathbb E_r
      \xi(t,\mathcal H)e(b\cdot Z+l_0U_0+l_1U_1)\right|^2&=o(1),\\
 \mathbb E_t \xi'(\mathcal H')e(b'\cdot Z')&=o(1).
 \end{aligned}}                                                 \tag{4}
$$
The estimates are uniform over functions $\xi,\xi'$ of modulus at most
one, prescribed coefficient choices, omitted multipliers, gap and
legal step. The choice of trial precedes the average over starts.
In particular we may take $\xi$ to cancel the argument of the
conditional Fourier mean given $t,\mathcal H$. This gives
$$
   \mathbb E_{t,r}\left|\mathbb E\left[
        e(b\cdot Z+l_0U_0+l_1U_1)\mid t,\mathcal H\right]\right|=o(1)
$$
by Cauchy–Schwarz, and likewise for $Z'$ given $\mathcal H'$ without
the omitted multipliers.

In probability over starts, fixed-dimensional projections of the
remote array have product Haar law over rows,
independent of the true omissions. The omission limit on the two
coordinates is $(U,U)$, where $U$ has mass
$\rho=\exp(-1/(8\ln2))$ at zero and the rest Haar, by
[Poisson (1)](paired-poisson.md#1-statements) and the uniform
$O(1/\ln m)$ reference tail in [Disjoint (5)](paired-disjoint.md#2-disjointness-and-exact-cancellation).
In the joint sampling of $t,r$ the fixed-dimensional weak limit holds
on the ten bases together. Indeed a nonzero remote vector allows
arbitrary reference rotations through $\xi$. With only a reference
vector and fixed omitted multipliers, the omitted Fourier mean over
rows converges uniformly to a constant, so the second line of (4)
applies.

At the first $W$ slots of every list let the early band consist of
the original terms whose complementary divisor has a prime factor
in $(P,e^W]$. Their sum at an input is exactly
$$
       n(F_P(n)-F_{e^W}(n))-\chi_P(n)+\chi_{e^W}(n).             \tag{5}
$$
Each denominator in the difference of products has two-part at most
two. Thus the recorded divisibilities, including the small ones known
from $t$ on the remote row, and the binary residue of $n$ determine
(5) modulo $2^j$ for $j\le W$. In particular (4) applies with the
early band added to the complete selected inputs, which are at
disjoint later slots. Write $A_i^*$ for that combined sublist with
the original weights, signs and references. For each fixed integer
$k\ne0$,
$$
       \mathbb E_t\left|\mathbb E_r
           e(k A_i^*+l_0U_0+l_1U_1)\right|^2=o(1).             \tag{6}
$$
It also holds without the early band, and in both versions we may
include **every original term in the final $W$ slots** of each list.
For the remote final slots (5) with a frozen linear factor approximates
the full contribution as in §5. The references depend only on $t$.
At $k=1$ the omitted cosine
mean minus the sublist cosine mean therefore tends in probability to
$\rho$. The same difference for $A_i$ is open. Even the deterministic
bound $O(X2^{-W}+XAe^{-W})$ on the remaining absolute mass, obtained
by the geometric tail and $\sum_{p>e^W,\ p\mid n}1/p\le A e^{-W}$
for large $X$ in this range, permits many turns.

## 2. Counting residue classes with exclusions

We give a short upper sieve for the supply proof. For finitely many
primes $p$ let $h_p$ distinct classes be forbidden, $0<h_p<p$.
Put $a(p)=h_p/p$, $g(p)=a(p)/(1-a(p))$ and extend both functions
multiplicatively to squarefree products of these primes only.
If $D_0>1$ and $\sum a(p)\ln p\le(\ln D_0)/2$, the number of
integers in an interval of length $M$ avoiding all the forbidden classes
is at most
$$
                 2M\prod_p(1-a(p))+O(D_0^6).                   \tag{7}
$$
Indeed $G_0=\sum_{d\le D_0}g(d)$ is at least half the unrestricted
sum $\prod_p(1-a(p))^{-1}$. Under the normalized unrestricted weights
the mean of $\ln d$ is $\sum a(p)\ln p$, so this follows by Markov.
For each integer $j$ let $P(j)$ be the product of primes where it is
in a forbidden class. Majorize survival by
$$
 \left(\sum_{d\mid P(j),\ d\le D_0}\lambda_d\right)^2,\qquad
 \lambda_d a(d)=\frac{\mu(d)}{G_0}\sum_{d\mid v,\ v\le D_0}g(v).
$$
Here $\lambda_1=1$ and $|\lambda_d|\le D_0$. The mean over independent
uniform residues is
$$
 \sum_{d,e\le D_0}\lambda_d\lambda_e a([d,e])
 =\sum_{u\le D_0}\frac{1}{g(u)}
       \left(\sum_{u\mid d,\ d\le D_0}\lambda_d a(d)\right)^2
 =1/G_0,
$$
by expanding $1/a((d,e))$ and using Möbius inversion. The brackets
denote least common multiple. Counting each joint residue with error
at most one costs $O(D_0^6)$ since there are $\le D_0^2$ pairs and
at most $[d,e]\le D_0^2$ classes per pair. This proves (7).

## 3. Supply in the short selection interval

Here we prove (3). We adapt the method of
[Density §§2–5](paired-mobius-density.md#2-prime-bands)
and [Mass §2](paired-mobius-mass.md#2-local-counts-without-auxiliary-weights)
to primes of very different sizes. The smaller prime is chosen large
enough for the pointwise prime estimate below but small enough that
all the selected smaller primes together fit in the available row range.

Put
$$
 \alpha=\left(\sum_{p\in\mathcal P}1/p\right)\left(\sum_{q\in\mathcal Q}1/q\right)
      \sim \frac{BuT}{8A^2}=\frac{B^3}{8T},\qquad
 \tau=R\alpha\sim B/8
$$
by the prime number theorem. For $M=X\exp(o(T))$ the number of
integers $Dpq\asymp M$ with a given $D$ is
$$
                         \ll M\alpha/(TD).                     \tag{8}
$$
Indeed at fixed $p$ use the prime upper bound $O(M/(DpA))$ for $q$
since $\ln(M/(Dp))\sim A$ on the support. In particular (8) divided
by $X$ with $M=X$ bounds the probability of each label at one slot,
uniformly in the base for any fixed row.

### Auxiliary weights and mean squares

Fix a large constant $T_1$ independent of $X$. Define auxiliary
logarithmic bands by
$$
 a_1=e^{-T_1}(\ln\tau)/1000,\quad b_i=e^{T_1+2i^2+1}a_i,
 \quad a_{i+1}=100(i+1)^4 b_i .
$$
Stop at the first $I$ with $a_I\ge200\ln A$. Thus
$I=O_{T_1}((\ln\ln A)^{1/3})$ and
$\sum b_i\le(\ln A)^{1+o(1)}$, by the cubic growth of
$\ln(a_i/a_1)$ and $a_{I-1}<200\ln A$. Use primes of complete
dyadic intervals in $(e^{a_i},e^{b_i}]$, with reciprocal mass
$\lambda_i=T_1+2i^2+1+O(1/a_i)$ by Mertens. Write $\omega_i(D)$ for
the number of distinct prime factors in this band and
$f(D)=\prod_i\omega_i(D)/\lambda_i$. We have
$$
                \sum_{D\le e^{2T}}\frac{|f(D)-1|}D
                           \ll T T_1^{-1/4}.                    \tag{9}
$$
In the Euler product with local weights $p^{-v}$ through $e^{2T}$,
total mass $O(T)$, the normalized prime indicators are independent
with probabilities $1/p$. Hence $f$ has mean one and variance at most
$\prod_i(1+1/\lambda_i)-1\ll T_1^{-1/2}$. Apply Cauchy–Schwarz.

Delete the $i$-th factor of $f$ to get $f_i$. Put
$g(D)=f_i(D)(1+\omega_Y(D))^k$, where $k=0$ or, for $i\ge2$,
$1\le k\le C(T_1)e^{10i^2}$ and $\omega_Y$ counts prime factors
in one dyadic interval $(Y,2Y]$ of band $i-1$. For $w(d)=d/\varphi(d)$,
$$
       \sum_{D\le e^{2T}}g(D)^2w(D)^8/D
                        \ll T\exp(O(k\ln(2+k))).                \tag{10}
$$
In the same Euler product multiply local weights for $v>0$ by
$w(p)^8$, retaining total mass $O(T)$. The probabilities become
$1/p+O(1/p^2)$. The second moments of $\omega_j/\lambda_j$ are then
$\le1+O(1/\lambda_j)$ with bounded product. For band $i-1$ use
Cauchy–Schwarz with the bounded fourth moment of its normalized count
(by factorial moments) and $\mathbb E\exp(\omega_Y)\ll1$, which
bounds the $4k$-th moment of $1+\omega_Y$ by $\exp(O(k\ln(2+k)))$.

For a polynomial $H_0(t')=\sum_{n\asymp M}c_n n^{-1-it'}$ on one
dyadic interval supported on $n=Dpq$ with $|c_n|\le g(D)$ we claim
$$
 \int_{-V}^V|H_0(t')|^2dt'
       \ll \exp(O(k\ln(2+k)))(\alpha^2+V\alpha/M),\quad V\ge1. \tag{11}
$$
The diagonal sum of $|c_n|^2$ is $\ll M\alpha\exp(O(k\ln(2+k)))$
by (8) and (10). For pairs at a positive shift $s\ll M$ discard
$n$ divisible by a prime $p\in\mathcal P$ dividing $s$, at total
weighted cost $\ll M e^{-A/(2B)}$ at this shift. There are $O(B)$
such primes, and $g(D)\le(1+O(A))^{I+k}=\exp(o(A/B))$.
In the remaining pairs $n+s=D'p'q'$ we have $p\ne p'$.
For fixed $D,D',p,p'$ put $d=(D,D')$. Necessarily $d\mid s$ and
$(Dp,D'p')=d$. The equation
$$
                         D'p'q'-Dpq=s
$$
puts $q,q'$ on a line of slopes $D'p'/d,Dp/d$ and determinant up
to sign $s/d$. The parameter lies in an interval of length
$O(Md/(DD'pp'))$. At primes $\ell\le M^{.0001}$ not dividing
$2DD'pp'$ it must avoid two classes, or one if $\ell\mid s/d$,
since $q,q'$ are larger primes. Apply (7) with $D_0=M^{.005}$
using $\sum_{\ell\le y}(\ln\ell)/\ell\sim\ln y$ over primes.
The resulting bound by Mertens is
$$
 \ll\frac{Md}{DD'pp'A^2}w(D)^2 w(D')^2 w(s/d)+O(M^{.03}).
$$
The excluded primes $p,p'$ have bounded $w$-factors. Summing the
errors with weights costs $M^{.03+o(1)}$ because $D,D',p,p'=M^{o(1)}$.
Sum $1/p$ and $1/p'$ at cost $O((Bu/A)^2)$ and use
$\sum_{s\le V',\ d\mid s}d w(s/d)\ll V'$ by the divisor expansion
$w(n)=\sum_{u\mid n}\mu(u)^2/\varphi(u)$. By (10) and
Cauchy–Schwarz we obtain
$$
  \sum_{s\le V'}\sum_n |c_n c_{n+s}|
          \ll V'M\alpha^2\exp(O(k\ln(2+k)))\quad(1\le V'\ll M).
$$
For (11) majorize the integral by a constant times the one with
weight $(\sin(t'/V)/(t'/V))^2$ on the whole line. Its transform is
$O(V)$ supported on $[-2/V,2/V]$, so only shifts $O(M/V)$ enter.

### High frequencies

Take $\psi$ smooth supported in $(1/2,6)$ and equal to one on $[1,4]$.
Set
$$
 S(t')=\sum_{D,p,q}f(D)\psi(Dpq/X)(Dpq)^{-1-it'},\qquad
 V_0=\exp(3A^{1/3}).
$$
For some $c_1=c_1(T_1)>0$ we have
$$
 \int_{V_0\le|t'|\le V}|S(t')|^2dt'
        \ll_{T_1}\tau^{-c_1}\alpha^2(1+VR/X),
                \qquad V_0\le V\le X^{1.01}.                   \tag{12}
$$
For each band $i$ extract one of its prime factors from $D$. For
a dyadic interval $(Z_0,2Z_0]$ in it and $v\in\mathbb Z$ write
$$
 U_{Z_0,v}(t')=\sum_{Z_0<p_0\le2Z_0}
                 p_0^{-1-it'}e(v\ln(p_0/Z_0)/4).
$$
Then
$$
          S=\lambda_i^{-1}\sum_{Z_0,v} U_{Z_0,v} H_{Z_0,v}
$$
where $H_{Z_0,v}$ is supported on $n=Dpq\asymp X/Z_0$ with
coefficients before $n^{-1-it'}$ bounded by
$O((1+|v|)^{-5} f_i(D))$. Indeed expand $\psi(e^x Z_0 n/X)$ in a
period-four Fourier series after multiplying by a smooth cutoff
supported on $(-1,2)$ equal to one on $[0,\ln 2]$. The derivatives
through order five are uniformly bounded.

Put $\gamma_i=(1-1/(i+1))/1000$. Say band $i$ is small at $t'$ if
$|U_{Z_0,v}|\le Z_0^{-\gamma_i}(1+|v|)^2$ for every $Z_0,v$ in it.
Where the first band is small, apply (11) to $H_{Z_0,v}$ with $k=0$.
Here $Z_0\le\tau^{.021}\le R\alpha$ by the choice of $b_1$.
Summing the norms over $Z_0,v$ costs
$O(e^{-\gamma_1 a_1})\alpha\sqrt{1+VR/X}$, enough for (12).

Where the first small band is $i\ge2$, band $i-1$ fails at some
$(Y,w')$. With $k=\lceil\ln Z_0/\ln Y\rceil$ the absolute value
of the summand before normalization is at most
$$
 Z_0^{-\gamma_i}(1+|v|)^2 Y^{k\gamma_{i-1}}(1+|w'|)^{-2k}
                       |U_{Y,w'}^k H_{Z_0,v}|.
$$
This last polynomial has support from a constant times $XY^k/Z_0$
up to a constant times $2^k XY^k/Z_0$, hence $O(1+k)$ dyadic
pieces with $M\gg X$ and $M=X\exp(o(T))$. Indeed
$k\le1+b_i/a_{i-1}\le C(T_1)e^{10i^2}$.
Its coefficients are bounded by $O((1+|v|)^{-5}g(D))$, since the
ordered prime choices including repetitions cost at most
$\omega_Y(D)^k$ and $f_i$ is nondecreasing under divisibility.
By (11) the norm of the summand on this set is
$$
 \ll \alpha\sqrt{1+VR/X}(1+|v|)^{-3}(1+|w'|)^{-2}
    Z_0^{-\gamma_i}Y^{k\gamma_{i-1}}\exp(O(k\ln(2+k))).
$$
The last three factors are $\le Z_0^{-c_2/i^2}$ for some $c_2>0$.
In fact $\gamma_i-\gamma_{i-1}=1/(1000i(i+1))$ and
$k\ln Y\le\ln Z_0+b_{i-1}$ with
$b_{i-1}\le(\ln Z_0)/(100i^4)$. Also
$k\ln(2+k)\ll_{T_1}i^2(\ln Z_0)/a_{i-1}=o((\ln Z_0)/i^2)$ uniformly.
Sum the norms over $v,w'$ and the $O(b_{i-1})$ choices of $Y$.
The sum of the powers of $Z_0$ is
$O(i^2e^{-c_2 a_i/i^2})$. Summing also in $i$ gives a fixed power
saving in $\tau$ since $a_i/i^2$ grows at least geometrically and
$i^2 b_{i-1}\le a_i/i^2$.

If there is no small band the last band fails. The set $E$ of these
frequencies in (12) has measure at most $X^{.02}$. For fixed $Z_0,v$
in the last band use the power $k=\lfloor A/\ln Z_0\rfloor$.
Here $\ln Z_0\ge200\ln A$ and $\ln Z_0\le(\ln A)^{1+o(1)}$, so
$k!\le X^{1/200}$ and $Z_0^k=X^{1-o(1)}$. The squared coefficient
sum including reciprocal weights for $U_{Z_0,v}^k$ is at most
$k!(\sum_{Z_0<p_0\le2Z_0}p_0^{-2})^k\le X^{-1+1/200+o(1)}$.
The ordinary Dirichlet polynomial mean value bound gives measure
$\ll X^{.01+1/200+.002+o(1)}(1+|v|)^{-4k}$ of failure, enough after
summation. For this bound one may simply expand the square. The
off-diagonal integral kernel for length $M'$ is
$O(M'/|m'-n'|)$ and $M'\le(2Z_0)^k=X^{1+o(1)}$.

For any translate $E'$ of $E$ we have
$$
         \int_{E'}\left|\sum_{q\in\mathcal Q}q^{-1-it'}\right|^2dt'
                                                        \ll A^3 .
$$
For a dyadic interval $n\asymp Y=X^{1-o(1)}$ the map
$(a_n)\mapsto\sum a_n n^{-it'}/\sqrt Y$ into $L^2(E')$ has squared
norm $O(A)$. The kernel of its product with its adjoint at frequency
difference $v$ is $Y^{-1}\sum_{n\asymp Y}n^{iv}$. For
$|v|\le X^{.15}$ use integral comparison with error $O((1+|v|)/Y)$.
For $X^{.15}<|v|\le3X^{1.01}$ the second derivative estimate gives
$O(\sqrt{|v|}/Y+1/\sqrt{|v|})$. Thus the kernel is
$O((1+|v|)^{-1}+X^{-.04})$, with absolute integral $O(A)$ in
each variable. This proves the norm bound. Take $a_n=\sqrt Y/n$
on the desired primes and zero otherwise, and sum over $O(A)$
dyadic intervals.

Now apply Fourier inversion to $\psi(e^x)$, having restricted
$D\le e^{2T}$ before inversion. For the shift $|v|\le V_0/2$ in
this inversion,
$$
   \sum_{p\in\mathcal P}p^{-1-i(t'-v)}\ll_C A^{-C}
      \qquad (t'\in E)
$$
for every fixed $C$, by
[Teräväinen, Lemma 8](https://arxiv.org/pdf/1510.06005#page=9).
At each full dyadic scale $Y$ here $\ln Y\sim A/B$,
$\exp((\ln Y)^{1/3})\le |t'-v|\le Y^{3\ln\ln Y}$.
The saving $\exp(-(\ln Y)^{1/10})$ absorbs the $O(A)$ dyadic
sum. For $|v|>V_0/2$ use the trivial bound and rapid Fourier decay.
Since $\sum_{D\le e^{2T}} f(D)/D\ll T$ by (9), the triangle
inequality in $L^2(E)$ and the bound on $E'$ give
$\int_E|S|^2\ll_C A^{-C}$. This completes (12).

### Passage to integer slots

At $|t'|\le V_0$ compare $S$ with the Fourier transform of
$g_0(x)=\alpha\psi(e^x/X)$ using the kernel $\exp(-it'x)$.
Extract one prime from each auxiliary band, with reciprocal masses
normalized to one. The free multiplier has scale
$X/(pq\prod p_i)\ge e^{T/2}$ since $\sum b_i=o(T)$.
Replacing its sum by the integral costs
$O((1+|t'|)e^{-T/2})$ times the reciprocal weights, giving overall
error $O(e^{-T/3})$. With $w_0=R/X$, for any fixed smooth compactly
supported $J_0$, Plancherel therefore gives
$$
  \int_{\ln(2X)}^{\ln(3X)}
      \left|\sum_{n=Dpq}\frac{f(D)}{nw_0}
       J_0\left(\frac{x-\ln n}{w_0}\right)
             -\alpha\int J_0\right|^2dx=o_{T_1}(\alpha^2).
$$
Indeed the cutoff is one on the contributing range. On higher
frequencies through $X^{1.01}$ apply (12) up to $1/w_0$ and on
successive dyadic blocks above that with the rapid decay of
$\widehat J_0(w_0t')$. Beyond $X^{1.01}$ the trivial bound on $S$
suffices by the same decay.

For the base $x_0$ use $x\in[\ln x_0,\ln(x_0+1))$ and set
$s_0=x_0/X$. On the relevant range $n=x_0+O(R)$,
$$
  1/(nw_0)=1/(Rs_0)+O(1/X),\qquad
  (x-\ln n)/w_0=-(n-x_0)/(Rs_0)+O(1/R+R/X).
$$
At fixed row the logarithmic intervals of the different bases
$x_0$ as the start varies are disjoint for each fixed translate,
with lengths $\asymp1/X$. By (8) and (9) the expected sum of
$f(D)$ over $O(R)$ adjacent slots is $O(\tau)$. Use
$J_0(y)=s_0 j_0'(-s_0 y)$ for a fixed smooth compactly supported
$j_0'$, first on a finite mesh of $s_0\in[2,3]$. The replacement
cost in expected absolute value after dividing by $\alpha$ is
$O_{j_0'}(\text{mesh size})+o(1)$ by the last expectation. Sending the
mesh size to zero gives
$$
       R^{-1}\sum_{n=Dpq} f(D) j_0'((n-x_0)/R)
                  =\alpha\int j_0'+o_{\Pr}(\alpha).
$$
Smooth nonnegative majorants and minorants give the assertion for
$j_0'=\mathbf1_{[1,2]}$. By (8) and (9) the cost of removing $f$
is $O(\alpha T_1^{-1/4})$ in expected absolute value. Let $T_1$
tend to infinity after $X$. This proves (3).

## 4. Simultaneous regularity on one array

All statements in this section hold outside a set of probability
$o(1)$ in the original joint sampling, and for the reference array
over $t$. We do not condition on these statements when applying
upper bounds. By (3) assume the counts are in $[.12B,.13B]$ at
each base. Put $J=\lfloor W/3\rfloor$.

* At every advanced start $t+v$, $0\le v<J$, the selected physical
  inputs are unchanged. Indeed the expected number of selections
  within $J$ slots of either endpoint, including exterior slots,
  is $O(J\alpha)=o(1)$ by (8). The new slots are $j-v$, so all
  selected angles advance by exact doubling at each step, and
  the coefficient prescriptions stay fixed.

* Every selected $D$ has largest prime $z>e^{5R}$, no repeated
  prime above $e^{T^{.60}}$ and another prime $z'>e^{T^{.60}}$.
  The harmonic mass of $D$ with no such $z$ is $O(R)$ by the Euler
  product through $e^{5R}$. Those with a repeated large prime have
  mass $O(T e^{-T^{.60}})$. With $z$ but no $z'$ and no repetition,
  the mass is $O(T^{.60}\ln B)$ by the Euler product through
  $e^{T^{.60}}$ and the reciprocal sum on $e^{5R}<z\le e^{2T}$.
  Multiply all these bounds by $O(R\alpha/T)=O(B/T)$ from (8).

* For every divisor $v$ of a selected $D$,
  $v_2(F(v))\le T^{.20}$. To see this, exclude $D$ with
  $\Omega(D)>C\ln T$ or $\Omega(p_0-1)>C\ln T$ for some
  $p_0\mid D$, where $\Omega$ counts primes with multiplicity.
  The harmonic mass is $O(T^{-4})$ for large absolute $C$ since
  $\sum_{v\le e^{2T}}(3/2)^{\Omega(v)}/v\ll T^{3/2}$ by the
  Euler product. For the second exclusion charge $O(T/p_0)$ to
  each bad prime and apply the same bound at $p_0-1$.
  On the remainder $v_2(F(v))=O((\ln T)^2)$.

* With $d=D/z$ we have
$$
         v_2(b_0F(v)+c_0 H(v))\le T^{.46},\qquad v=D,d,        \tag{13}
$$
  simultaneously for every nonzero integer pair $(b_0,c_0)$ of
  size at most $10e^{T^{.40}}$. Write $v=v_0p_0$, with $p_0=z$
  or $z'$ respectively. The expression equals
$$
      p_0(b_0 F(v_0)+c_0 H(v_0))+(c_0-b_0)F(v_0).
$$
  For $b_0=c_0$ use $v_2(C(v))\le v_2(F(v))$, since the primes
  larger than $P$ left unchanged in $C$ are odd. Otherwise the
  constant term has valuation $O(T^{.40})$. A violation of (13)
  places $p_0$ in at most one class modulo
  $2^{\lfloor T^{.46}/2\rfloor}$ by dividing out the common
  two-part. If the slope is zero there is no violation. Even
  counting all integers on that class above $e^{T^{.60}}$ through
  $e^{2T}$, the reciprocal sum is
  $O(T2^{-\lfloor T^{.46}/2\rfloor}+e^{-T^{.60}})$.
  The other factors cost $O(T^2)$ harmonically and the union over
  $\exp(O(T^{.40}))$ pairs remains negligible by (8).

* No two inputs on the same array share a prime from $\mathcal P$.
  At any two candidate slots it would divide their fixed nonzero
  difference, of size $O(X)$. There are $O(B)$ such candidate
  primes per pair, each $\ge e^{A/(2B)}$. Count multiples and sum
  over all the pairs. Also let $\mathcal R$ contain all primes
  through $P$, the step prime $p_*$, and the prime divisors of
  the nonzero differences of all candidate input offsets in the
  array. We may suppose
$$
          \sum_{\text{selected }D}\sum_{p_0\in\mathcal R}
                   v_{p_0}(D)\ln p_0\le T^{.30}.                \tag{14}
$$
  Indeed $\sum_{p_0\in\mathcal R}(\ln p_0)/(p_0-1)\ll B$
  by splitting at a sufficiently large fixed power of $A$, since
  $\sum_{p_0\in\mathcal R}\ln p_0=A^{O(1)}$. The harmonic sum
  of the inner quantity through $e^{2T}$ is $O(TB)$, so (8)
  gives expectation $O(B^2)$ for the left side.

## 5. The records used in a shifted test

Open the square in the first line of (4) with independent rows $r,r'$.
The reference parts of the omissions cancel. Average this expression
also over shifts $t\mapsto t+v$, $0\le v<J$, at cost $O(J/X)$ in
the original mean. At boundary points extend bounded weights
arbitrarily using the same allowed data. Work at fixed $t,r'$,
leaving only $r$ free in the upper counts. For the second line
of (4) shift the expectation directly and leave $t$ free.

### Omissions and moving weights

At each of the four bases of the free row use prime divisibilities
at $P<p_0\le e^W$ through the first $W+J$ slots and at offsets
$L-W+1,\ldots,L+J+\lfloor W/2\rfloor$. At any prime these are
at most $14W$ distinct classes of the moving variable $r$, or
fixed answers if $p_0\mid2h$. All smaller primes are known from $t$.
For the free reference array only the first $W+J$ slots of the
six bases are needed, at most $8W$ classes per prime. Here
take $t\bmod\Pi$ as a separate record. These enlarged reports
give all the early and late records under each of the shifts.

The remote tail after depth $L$ at every shifted start is fixed
up to $O(e^{-.30W})$ by this information and $t$. In the first
$\lfloor W/2\rfloor$ omitted slots use (5), replacing $n$ in its
linear prefactor by $n-2rh$. The linearization costs $O(Nh2^{-L})$.
The remaining terms there cost $O(X2^{-L}A e^{-W})$ by the
reciprocal sum over prime divisors above $e^W$. The subsequent
infinite tail costs $O(X2^{-L-\lfloor W/2\rfloor})$ by $V(n)\le n$.
These bounds suffice because $X2^{-L}=e^{o(W)}$. Even after
multiplication by $l_0,l_1$ the error is $o(1)$.

For the last $W$ slots through depth $L$ the same replacements
approximate the **full** contribution by a function of
$t,\mathcal H$ at the initial start. The total error is
$$
       O\big(2^{W-L}(Nh+XAe^{-W})\big)=O(e^{-.30W}).
$$
This proves the assertion after (6) by including the resulting
rotation in $\xi$. Reference terms through depth $m$ are already
allowed without approximation.

Record also the common dyadic residue of §1. On the event of §4
it and the initial selected slots give the shifted dyadic residues
and shifted selected slots exactly. The designation is stable
because it uses only the counts and the ordering within each array.
The extra labels at the other selected slots are unchanged, and the
extra turns at those slots advance by doubling. Thus the weighted integrands
after both replacements in the shifted average have form
$$
        J^{-1}\sum_{0\le v<J}\gamma_v e(2^v x),\qquad
            |\gamma_v|\le1,                                   \tag{15}
$$
where $x=b\cdot Z$ or $b'\cdot Z'$ on the free array at the
initial start. In the square the whole second row, including its
shifted angles and omissions, goes into $\gamma_v$. All these
multipliers are determined by the records just specified and the
fixed data, including the extra labels and turns permitted in §1.
The discarded events cost $o(1)$ by boundedness.

### Label conditions and the free progression

Specify the selected slots in the free array. For each selected input
prescribe its $D$ and its $p$, except that at the designated slot
we may omit the prescription of $p$. We will use one prime, either
the prescribed $p$ there or a prime $z$ in its $D$, as a variable
in §6. Write $\prod' p$ for the product of prescribed primes.
Let $Q_1=1$ on the remote array and $Q_1=\Pi$ on the reference
array. Before imposing the enlarged reports at primes above $P$,
the dyadic record, small-prime record and conditions $Dp\mid n$
(or just $D\mid n$ where applicable) specify at most one class
of the free variable. Its modulus is
$$
       M_0=Q/(Q,d_0),\qquad Q=[2^{K_0},Q_1,\{D\}]\prod' p ,
$$
where $d_0=2h$ on the remote array and $d_0=1$ on the reference
array. The prescribed primes are distinct and exceed all cofactor
sizes. By (14),
$$
 M_0\ge e^{-O(T^{.30})}2^{K_0}Q_1\prod D\prod'p.                \tag{16}
$$
All duplicated factors between cofactors divide a difference of
candidate offsets, and the losses against the dyadic record,
$Q_1$ and the step are covered by (14) apart from the bounded
two-part of $2h$.

The upper counts of §4 give $Q\le X^{.52+o(1)}$ remotely and
$Q\le X^{.78+.1/\ln2+o(1)}$ at the references, since
$\ln p\sim A/B$ and the remaining cost besides $Q_1$ is $O(BT)$
for the cofactor and binary records. The class therefore has
$\gg X^{.06}$ terms in the available interval in both cases.
Its probability is bounded by
$$
            \frac{\exp(O(T^{.30}))}
                 {2^{K_0}Q_1\prod D\prod'p}.                   \tag{17}
$$
All primality and selection conditions not imposed by this class
can be dropped in upper counts once we fix the proposed labels.
The values of the seven turns at a given full label $D,p$ are
determined by the common dyadic record, because it gives
$pq=n/D\bmod 2^j$ when $K_0\ge j+v_2(D)$ and $p$ is odd.

### A common law for the enlarged reports

On each class just obtained, the law of the enlarged reports is
within $e^{-\Omega(W)}$ in total variation of independent uniform
residues at each reporting prime not fixed by that class. This is
[Early Band §2](paired-intact-early-band.md#2-a-distribution-estimate-for-many-simultaneous-prime-observations)
with $\epsilon=.05$ and the class allowance increased to $14W$
as justified below. Crucially the comparison law is **the same**
as the designated prime varies with the other labels fixed. That
prime is always $>e^W$. At primes dividing the modulus with it
removed, the prior constraints alone determine the reports. At other
primes use independent uniform residues of the original free variable.
The residue class of that variable modulo the designated prime
has no effect on the comparison law.

For completeness, group the reporting primes by
$W2^{-a-1}<\ln p_0\le W2^{-a}$, $a\ge0$. In each of $O(\ln W)$
groups the sum of the local hit probabilities is $\le C W$ by
Mertens. Discard patterns with more than $D_1=2\lceil C'W\rceil$
hits in a group, for large fixed $C'$. The independent probability
per group is bounded by $(CW)^{D_1}/D_1!$ and the interval
probability by twice this, by the CRT and $e^{D_1W}\ll X^{.05}$.
For each retained pattern impose hits and upper bound no hits by
even inclusion-exclusion through order $D_1$ separately in each
group. Each factor is nonnegative. Its independent excess on the
unhit primes is $\le(CW)^{D_1+1}/(D_1+1)!$ by Bonferroni, while
the independent survival probability is $\ge e^{-2CW}$ since
$14W/P=o(1)$. Thus the product bound has relative excess
$e^{-\Omega(W)}$ under independence. Each expansion term uses a
modulus $\le\exp(4D_1W)$ and each modulus permits
$(28W)^{O(D_1\ln W)}=e^{o(W^2)}$ descriptions by labeling its
prime factors as prescribed or expansion hits and specifying their
classes. Taking $c$ small, the total number of terms over all
retained patterns is $\le X^{.01}$. Each term costs $O(X^{-.05})$
in normalized CRT rounding. Summing the positive excesses proves
the claimed total variation bound.

## 6. A varying prime and a dyadic angle

Fix a tolerance $\epsilon>0$. For any fixed multipliers in (15)
the set of $x$ where its modulus exceeds $\epsilon$ can be covered by
$$
           O_\epsilon(2^{J+c_3} e^{-c_4 J})
$$
dyadic intervals of level $J+c_3$, for fixed $c_3=c_3(\epsilon)$
and $c_4=c_4(\epsilon)>0$. Indeed truncate $2^vx$ modulo one to
its first $c_3$ binary digits. This changes the average by at most
$2\pi 2^{-c_3}<\epsilon/2$. For uniform $x$, within each class of
$v\bmod c_3$ the truncated exponentials are independent with mean
zero since their digit blocks are disjoint. Hoeffding's inequality
on the two components and a union bound give exceptional probability
$O_\epsilon(e^{-c_4J})$. All truncated tests are constant on the
indicated intervals using terminating expansions at dyadic points.

We will use the following elementary collision bound. On odd classes
modulo $2^s$ the map
$$
                  u\longmapsto a_0u+b_0/u                        \tag{18}
$$
with at least one of $a_0,b_0$ odd has collision probability
$O(s2^{-s})$ for independent uniform odd inputs. Inversion here and
below is modulo the specified power of two. For opposite parities
the map is injective by factoring the difference as
$(u-v)(a_0uv-b_0)/(uv)$. Otherwise a collision requires, for some
$0\le a\le s$,
$$
        u\equiv v\pmod{2^a},\qquad uv\equiv b_0/a_0\pmod{2^{s-a}}.
$$
Thus $u^2\equiv b_0/a_0$ at precision $\min(a,s-a)$, giving at
most four classes there. Indeed relative to any one solution the
ratio squares to one, so one of its differences from $1,-1$ is
divisible by $2^{\min(a,s-a)-1}$ when the precision is at least
two. For each $u$, the input $v$ then occupies at most one class
at precision $\max(a,s-a)$. Multiplying and summing proves the bound.

Consequently if $x$ is a fixed rotation plus (18) divided by $2^s$
with $s\ge J+c_3$, the proportion of odd residues in the exceptional
set is $O_\epsilon(\sqrt{s}e^{-c_4 J/2})$. Use Cauchy–Schwarz and
the collision bound on the $O_\epsilon(2^s e^{-c_4J})$ possible
bad output residues. This also bounds, up to an absolute constant,
the sum of $1/u$ over exceptional odd integers in any dyadic interval
of length at least $2^s$, by counting periods.

### Choice of the varying prime

Choose the first selected slot in the ordered free array with a
nonzero vector $(c_1',\ldots,c_7')$ of coefficients. For readability
write these coefficients as $c_j'$ with index $1\le j\le7$, and
let $j_*$ be the slot of the designated input. All other selected
turns are fixed by the records and full labels. At this input set
$$
 C_p=c_3' F(D)+(c_4'-c_7')H(D),\qquad
 C_q=c_5' F(D)+(c_6'-c_7')H(D).
$$

* If either coefficient pair defining $C_p,C_q$ is nonzero,
  prescribe the prime $p$ in (17) and vary this prescription while
  holding $D$ and all other data fixed. The common binary record
  fixes the odd class $P_0=pq\bmod2^{j_*}$. On expanding (2), the
  varying part of the weighted sum is
$$
                2^{-j_*}(p C_p+P_0 C_q/p).
$$
  The common two-part valuation of the two coefficients is
  $\le T^{.46}$ by (13). Removing this power gives (18) with
  $u=p$ and $R-T^{.46}\le s\le2R$.

* Otherwise $c_3'=c_5'=0$ and $c_4'=c_6'=c_7'$. Do not prescribe
  $p$ at this slot. Write $D=dz$ holding $d$ fixed and vary
  the largest prime $z$ of $D$. The dyadic record gives the odd class
  $P_1=n/d=pqz\bmod2^{j_*}$. The unweighted combination is
  $c_7'(pq-1)H(D)+c_1'F(D)+c_2'H(D)-c_2'\chi_P(D)$.
  Since $F(D)=(z-1)F(d)$, $H(D)=zH(d)+F(d)$ and
  $\chi_P(D)=\chi_P(d)$, the varying part after weighting is
$$
 2^{-j_*}\left(z\big(c_1' F(d)+(c_2'-c_7')H(d)\big)
                                + c_7' P_1 F(d)/z\right).
$$
  If $c_7'\ne0$, use the valuation bound on $F(d)$ and the size
  of $c_7'$ for the inverse coefficient. Otherwise apply (13) to
  the nonzero pair $(c_1',c_2')$. Again (18) results with
  $u=z$ and $R-T^{.46}\le s\le2R$.

In the second case $z$ is simple and divides no other selected
cofactor by (14), since $\ln z>5R>T^{.30}$. In both cases the
varying prime is coprime to the remaining progression modulus
and the step, and exceeds all reporting primes. The inverse
coefficients, rotation and $s$ are fixed independently of this
prime for each assignment of the other data. The extra information
in §1 also stays fixed. All other slots have fixed full labels, and
equal nonzero coefficients at the designated slot always give the
first case, where $D$ too is fixed. Restrictions such as
(13) are needed only for assignments that actually occur among
the retained arrays. The two dyadic ranges for the varying prime
are above $e^{A/(2B)}$ or $e^{5R}$ respectively, so every dyadic
interval meeting the range has length $>2^s$ for large $X$.
Also $s\gg R\gg J$ with $R/J\to\infty$.

### Summing the upper counts

For each candidate choice in (17), the total variation estimate
in §5 permits computing the probability that (15) exceeds
$\epsilon$ using the independent reports, at additive cost
$e^{-\Omega(W)}$ **inside** the bound (17). Here we enlarge the
event to the full progression with those records, evaluating
(15) by the displayed label formulas even if omitted primality
or selection conditions fail. On each retained original input
the formulas are exact for the selected contributions. Since
the independent report law is common to all choices of the varying
prime, fix its outcome before summing over that prime. Then
$\gamma_v$ is fixed throughout the sum. The harmonic factor in (17)
for this prime is $1/p$ or $1/z$. By (18) and the exceptional-set
bound the sum over its permitted values is
$$
                 O_\epsilon(A\sqrt{2R}\,e^{-c_4J/2}),
$$
using $O(A)$ dyadic intervals and allowing all odd integers as an
upper count. The analogous sum for the additive total variation
error is $O(A e^{-\Omega(W)})$. Now integrate over the common
report law.

The $2^{K_0}$ possible dyadic records and $Q_1$ possible small-prime
residues cancel their denominators in (17) exactly. There are
$O(B)$ selected slots, each with $O(R)$ possible indices. The
harmonic sums over all remaining labels $D$ (or $d$) and prescribed
primes cost at most $O(A)$ per factor, even counting integers.
The choices of counts and slots and these sums together cost
$\exp(O(B\ln A))$. Including the overlap loss in (17) the total
factor is $\exp(o(J))$. Hence the probability that (15) exceeds
$\epsilon$ is $o(1)$. Boundedness and then $\epsilon\downarrow0$
give both assertions of (4).

In particular the full sum on the selected slots cannot concentrate
against the omission using the early records alone. Under exact
agreement $A_i\equiv U_i\pmod1$, the unselected terms outside
the early band would have to cancel this entire sum against the
omission. No estimate here rules out that dependence.
