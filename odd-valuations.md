# A divisibility bound for totient carries at fixed odd primes

Let $p$ be any fixed odd prime, $\kappa=1/(p-1)$, $X$ a large integer,
$L=\ln\ln X$, and $I=(X,2X]\cap\mathbb Z$. All logarithms are natural.
Write $v(n)=v_p(\varphi(n))$, with $v_p(0)=+\infty$.
Consider $C_X,\ldots,C_{2X}\in\mathbb Z_p$ satisfying
$$
 C_n=\lambda_n C_{n-1}-u_n\varphi(n)
 \qquad(n\in I\setminus\mathscr E)
 \tag{1}
$$
for arbitrary $p$-adic units $\lambda_n,u_n$. The initial value
and the values at defects $n\in\mathscr E$ are unrestricted.
Assume $|\mathscr E|\le D X/(\ln X)^\kappa$ with $D$ fixed.

**Theorem.** Uniformly over all such choices and $1\le T\le\sqrt L$,
$$
 \frac1X\#\{n\in I:v_p(C_n)>T\}
 \ll_{p,D}\min\left(1,\frac{\ln\ln L}{\ln(T+2)}\right).
 \tag{2}
$$
In particular $T=L^\epsilon$ gives $o(X)$ exceptional positions
for every fixed $\epsilon>0$. For any prescribed exceptional fraction
$\eta>0$ we can take $T=(\ln L)^A$ for sufficiently large fixed
$A=A(p,D,\eta)$. Bound (2) by itself requires a growing exponent
$A$ to give a vanishing exceptional fraction at this latter scale.

For example the integral prefix $-\sum_{j\le n}2^{n-j}\varphi(j)$
satisfies (1) with $\lambda_n=2$ and $u_n=1$. If
$S=\sum_{n\ge1}2^{-n}\varphi(n)$ is rational with odd denominator
part $q$, then $qT_n=q\sum_{j\ge1}2^{-j}\varphi(n+j)$ is integral
eventually and follows the same recurrence with $u_n=q$. For
$e=v_p(q)>0$ the estimate holds with threshold $T+e$. Indeed,
divide $qT_n$ by $p^e$ if the initial valuation is at least $e$,
and otherwise its valuation stays constant. With defects this
argument applies separately on each uninterrupted run. On a run
of constant valuation below $e$, define the divided trajectory
instead by starting from zero and using (1) with $u_n=q/p^e$.
Then every original valuation above $T+e$ still contributes to
the new count above $T$.

We first bound how
many nearby pairs of totients have small valuations. Then we use
a short interval theorem of Matomäki and Radziwiłł to locate enough
of these low valuations inside regions of high carry divisibility.
In what follows implied constants may depend on $p,D$.

## 1. Simultaneous bounds at all levels

Let $\mathcal P$ consist of primes $\ell\equiv1\bmod p$, put
$w_\ell=v_p(\ell-1)$ for $\ell\in\mathcal P$, and define
$$
 g(z)=\sum_{\substack{\ell\le X\\\ell\in\mathcal P}}\frac{z^{w_\ell}}\ell,
 \qquad
 A_j=e^{-\kappa L}[z^j]\frac{\exp(g(z)+Cz/(1-z))}{1-z}
 \quad(j\ge0)
 \tag{3}
$$
with $C$ a sufficiently large constant. Here $[z^j]$ denotes
coefficient extraction.

**Counting lemma.** For $j\ge0$ and $1\le d\le X$,
$$
 \begin{aligned}
 \#\{n\in I:v(n)\le j\}&\ll X A_j,\\
 \#\{n\in I:v(n),v(n+d)\le j\}&\ll X A_j^2 S(d),\\
 S(d)&=\prod_{\substack{\ell\in\mathcal P\\\ell\mid d}}(1-2/\ell)^{-1},
 \qquad \sum_{1\le d\le R}S(d)\ll R .
 \end{aligned}
 \tag{4}
$$
The final bound follows by expanding the product and summing
over multiples, with convergent majorant
$\prod_{\ell\in\mathcal P}(1+2/(\ell(\ell-2)))$.

For the other bounds let $r=1$ or $2$, using offsets $0$ or
$0,d$ respectively, and take $d=1$ when $r=1$. Each prime
$\ell\in\mathcal P$ dividing one of the arguments contributes
$w_\ell$ to its valuation. Ignore primes dividing $d$, so each
remaining prime can hit at most one argument. Call such a prime
active if it hits.

### 1.1. A sieve in one progression

Take a small absolute $\alpha>0$ and $y_0=X^\alpha$.
Suppose we prescribe one class modulo $Q\le X^{1/8}$ and forbid
$r$ classes at each prime $\ell\in\mathcal P$ with $\ell\le y\le y_0$
and $\ell\nmid dQ$. Then the count of surviving $n\in I$ is at most
$$
 \frac{2X}{Q}
 \prod_{\substack{\ell\in\mathcal P,\ \ell\le y\\\ell\nmid dQ}}(1-r/\ell)
 +O(X^{6/100}).
 \tag{5}
$$
We verify the upper bound by the Selberg sieve. Take $B=X^{1/100}$ and define multiplicative functions
$a(\ell)=r/\ell$, $b(\ell)=a(\ell)/(1-a(\ell))$ on squarefree products
of the sieving primes. The mean of $\ln m$ under weights $b(m)$
on all such products is $\sum_\ell a(\ell)\ln\ell\ll\ln(2y_0)$.
For small $\alpha$, at least half the weight lies on $m\le B$.
Writing $G=\sum_{m\le B}b(m)$, use sieve weights $\rho_l$ defined by
$$
 \sum_{m\mid l,\ l\le B}\rho_l a(l)=\mu(m)b(m)/G\quad(m\le B).
$$
Inversion gives $\rho_1=1$ and $|\rho_l|\le1/a(l)\le l$.
The square of the sum of $\rho_l$ over products $l$ of primes
seeing a forbidden residue majorizes the survival indicator.
Expanding on the progression gives main term
$$
 \frac XQ\sum_{l,k}\rho_l\rho_k a([l,k])
 =\frac XQ\sum_{m\le B}\frac1{b(m)}
            \left(\sum_{m\mid l}\rho_l a(l)\right)^2
 =\frac X{QG}
$$
by $1/a((l,k))=\sum_{m\mid(l,k)}1/b(m)$. For each pair $l,k$
the counting error before applying weights is at most
$r^{\omega([l,k])}\le lk$ by the Chinese remainder theorem.
Here $[l,k]$ is the least common multiple, $(l,k)$ the gcd
and $\omega$ counts distinct prime divisors. The total error
is $O(B^6)$, proving (5).

### 1.2. Keeping the recorded product small

Use $y_i=X^{\alpha 2^{-i}}$ for $i\ge0$, with $\alpha<1/16$.
For a given $n$ record active primes up to $y_0$ in increasing
order, specifying the argument they hit, stopping **before**
the first prime that would make the product exceed $X^{1/8}$.
Write $Q$ for the recorded product.

* If no prime causes a stop, use $i=0$ and sieve through $y_1$.
* Otherwise let $\ell_*$ be that next prime and choose $i$ with
  $y_{i+1}<\ell_*\le y_i$. All recorded primes are at most $y_i$,
  $Q>X^{1/8}/y_i\ge X^{1/16}$, and all unrecorded eligible
  primes through $y_{i+1}$ are inactive.

For each $i$ and each record there is one residue modulo $Q$,
and (5) applies through $y_{i+1}$. We do not specify $\ell_*$.
There are $O(\ln\ln X)$ relevant $i$ since $y_i\ge7$.
The number of records per $i$ is at most
$\sum_{Q\le X^{1/8}}2^{\omega(Q)}\ll X^{1/8}\ln X$, by summing
the divisor function. Total errors from (5) are $o(Xe^{-L})$,
absorbed in (4) since $A_j\ge e^{-\kappa L}$ and $2\kappa\le1$.

The [prime number theorem in fixed progressions](https://kskedlaya.org/ant/chapter-11.html)
and partial summation give
$\sum_{\ell\le y,\ \ell\in\mathcal P}1/\ell=\kappa\ln\ln y+O_p(1)$
for $y\ge2$. Thus the main bound for a record is
$$
 \ll X e^{-r\kappa L}2^{ir\kappa} S(d)
        \prod_{\ell\mid Q}\frac1{\ell-r}.
 \tag{6}
$$
In the stopping case insert the factor
$\exp(-2^i/(16\alpha))Q^{1/\ln y_i}\ge1$.
The exponential pays for summing the $2^{ir\kappa}$ over $i$.
In the no-stop case we may simply insert $Q^{1/\ln y_0}$.

Each argument can have recorded weights summing to at most $j$.
Allowing separate, even overlapping, choices of primes for each
argument bounds the remaining product sum by the $r$-th power of
$$
 [z^j]\frac1{1-z}
 \prod_{\substack{\ell\le y_i\\\ell\in\mathcal P}}
      \left(1+\frac{\ell^{1/\ln y_i}}{\ell-r}z^{w_\ell}\right)
 \le e^{\kappa L} A_j .
$$
Passing to the exponential of the sum of nonconstant terms
gives a coefficientwise majorant. In this sum, replacing
$\ell^{1/\ln y_i}/(\ell-r)$ by $1/\ell$ costs at most a constant
in total absolute weight, since
$\sum_{\ell\le y_i}(\ln\ell)/(\ell\ln y_i)\ll1$ and
$\sum_\ell \ell^{-2}\ll1$. Thus $Cz/(1-z)$ in (3) dominates the
excess coefficientwise. Substitution into (6) proves (4).

## 2. Short intervals inside a region of divisibility

For $0<t\le1/4$ define the nonnegative multiplicative function
$$
 f_t(n)=t^{v(n)},\qquad M(t)=\exp(-\kappa L+g(t)).
$$
We use three bounds uniformly in $t$.
$$
 \begin{aligned}
 \sum_{j\ge0}t^j A_j&\ll M(t),\\
 \frac1X\sum_{n\in I} f_t(n)&\gg M(t),\\
 \mathcal H(t):=\prod_{\ell\le X}\left(1+\frac{(1-f_t(\ell))^2}{\ell}\right)
     &\ll\exp(\kappa L-g(t)).
 \end{aligned}
 \tag{7}
$$
The first follows from (3). For the third use
$(1-t^{w_\ell})^2\le1-t^{w_\ell}$ and the reciprocal prime sum.
For the second take $n=m\ell$ with $m\le X^{1/4}$ and
$X/m<\ell\le2X/m$ prime and $\ell\equiv2\bmod p$. These
representations are unique, $f_t(\ell)=1$, and the prime
number theorem gives
$$
 \frac1X\sum_{n\in I}f_t(n)
 \gg \frac1{\ln X}\sum_{m\le X^{1/4}}\frac{f_t(m)}m.
$$
Restrict the last sum to squarefree $m$ with prime factors at most
$X^\alpha$. As in Section 1.1, at least half of the full product
$\prod_{\ell\le X^\alpha}(1+f_t(\ell)/\ell)$ remains by the mean of
$\ln m$, decreasing $\alpha$ if needed. The logarithm of this product
is $(1-\kappa)L+g(t)+O_{p,\alpha}(1)$ since the omitted reciprocal
sum through $X$ is $O_\alpha(1)$. This proves (7).

For an integer $s$ with $(\ln L)^2/2\le s\le\sqrt L$, take
$$
 t=s/(10L),\qquad H=\left\lceil\exp(\kappa L-s/(100p))\right\rceil .
$$
Primes with $w_\ell=1$ occupy the $p-1$ reduced classes
$1+kp\bmod p^2$ for $1\le k\le p-1$, giving
$g(t)\ge t(L/p-O_p(1))\ge s/(20p)$ for large $X$.
Consequently $H/\mathcal H(t)\gg e^{s/(100p)}$.
By [Matomäki and Radziwiłł, *Multiplicative functions in short
intervals II*, Theorem 1.11](https://arxiv.org/pdf/2007.04290#page=9),
for all but $O(Xe^{-c s})$ integer $x\in I$,
$$
 \sum_{x<n\le x+H} f_t(n)\gg H M(t)
 \tag{8}
$$
with $c=c(p)>0$. To check uniformity, their Definition 1.8
holds with $\alpha=1/2$ there since $f_t(\ell)=1$ outside
$\mathcal P$. The reciprocal prime sum outside $\mathcal P$
on $(w,z]$ is at least half the unrestricted sum minus
$O_p(1/\ln w)$ by the fixed-modulus prime number theorem. The
implied constant is independent of $t$. Use their $\theta=1/20$,
$\epsilon=1/4$ and $h_0=H/\mathcal H(t)$, which satisfies
$2\le h_0\le X/\mathcal H(t)$. This proves (8) by (7).

## 3. Forcing a decrease despite defects

For integers $j\ge0$ write
$$
 E_j=\{n\in I:v_p(C_n)>j\},\qquad \beta_j=|E_j|/X .
$$
Take $s_i=\lfloor(\ln L)^{2i}\rfloor$ for
$1\le i\le \lfloor\ln L/(4\ln\ln L)\rfloor$, and $s_0=0$.
Write $s=s_i$, $s'=s_{i-1}$ at any stage and let $t,H$ be as
in Section 2. By (3) evaluated at $z=1/L$, and by just the
coefficient of $z$ for the lower bound,
$$
 A_j\ll e^{-\kappa L+j\ln L}\quad(j\ge0),
 \qquad A_j\gg L e^{-\kappa L}\quad(j\ge1).
 \tag{9}
$$
In particular the number of $x\in I$ with some $x<n\le x+H$
in $I$ for which $v(n)\le s'$ is
$$
 \ll X H A_{s'}\ll X e^{-c s}
$$
by (4), since $s'\ln L=o(s)$ uniformly. Discard these $x$,
those with $x+H>2X$, and the exceptions in (8). Also discard
all $x$ with a defect in $(x,x+H]$, costing at most
$H|\mathscr E|\ll_D Xe^{-s/(100p)}$. This loses $O(Xe^{-cs})$
points overall, allowing $c>0$ to decrease.

At every remaining $x\in E_{s'}$, (1) keeps all $x<n\le x+H$
in $E_{s'}$ since $v(n)>s'$ throughout this interval. Sum (8)
over these $x$ and use multiplicity at most $H$ to get
$$
 \sum_{\substack{n\in E_{s'}\\v(n)>s'}} f_t(n)
 \ge (c_1\beta_{s'}-O(e^{-cs}))X M(t)
 \tag{10}
$$
with $c_1>0$. The portion with $v(n)>s$ is
$$
 \ll X\sum_{j>s}t^jA_j
 \ll X2^{-s} M(2t)\ll Xe^{-c s}M(t),
$$
using $g(2t)\le 2t(\kappa L+O_p(1))\le s/9$ for large $X$.
By (7) and (10), whenever $\beta=\beta_{s'}\ge 1/\ln L$
there exists $s'<j\le s$ such that
$$
 \#\{n\in E_{s'}:v(n)=j\}\gg \beta X A_j.
 \tag{11}
$$
Otherwise all the terms in (10) with $s'<v(n)\le s$ together
would be too small.

Take $R=\lfloor c_2\beta/A_j\rfloor$ for a sufficiently small
$c_2>0$. By (3) and (9), $1\le R\le e^{\kappa L}$ and
$R\gg\beta/A_j$. The number of positions in (11) with another
position of valuation $v\le j$ in $I$ within distance $R$ is by
(4) at most
$$
 O\left(X A_j^2\sum_{d\le R}S(d)\right)
 \ll c_2\beta X A_j .
$$
Each unordered pair accounts for at most two endpoints.
Discard these and positions within distance $R+1$ of the
boundary of $I$, the latter costing $o(\beta X A_j)$ by (9).
The remaining $\gg\beta X A_j$ positions are mutually separated
by more than $R$. Now discard those with a defect at distance
at most $R$, including the position itself. Each defect rules out
at most three of the separated positions. Their total loss is
$O_D(Xe^{-\kappa L})=o(\beta X A_j)$ since $j\ge1$ and
$\beta\ge1/\ln L$. This step allows the defects to be chosen
after seeing every valuation.

At any remaining $n$, both $C_{n-1}$ and $C_n$ are divisible
by $p^{s'+1}$ since $v(n)=j>s'$ and $n\in E_{s'}$.
They cannot both be divisible by $p^{j+1}$, by (1).
Choose one of these two values with valuation at most $j$.
If it is $C_n$, take indices $n,\ldots,n+\lfloor R/2\rfloor$.
If it is $C_{n-1}$, take $n-\lfloor R/2\rfloor,\ldots,n-1$.
All chosen values retain that valuation since each intervening
increment is divisible by $p^{j+1}$ and each multiplier is a unit.
This gives $\gg R$ positions in $E_{s'}\setminus E_s$. The chosen
intervals are disjoint by separation. Consequently
$$
 \beta_s\le\beta_{s'}-c_3\beta_{s'}^2
$$
for some $c_3>0$ whenever $\beta_{s'}\ge 1/\ln L$. If that
condition ever fails, all subsequent proportions are below
$1/\ln L$. Otherwise taking reciprocals gives $\beta_{s_i}\ll1/i$
until the first zero, after which the proportions stay zero.
Taking $i=\lfloor\ln T/(2\ln\ln L)\rfloor$ when positive and
using monotonicity proves (2). When $i=0$ the trivial bound suffices.

## 4. A transition for the actual weighted columns

Consider the integer
$$
 W(n,d)=\sum_{j=1}^d 2^{d-j}\varphi(n+j)
$$
with $1\le d\le X$ fixed during the sampling of $n\in I$.
Up to division by two this is a column from
[the local lattice criterion](experiments/local.md). Division by
two leaves all odd prime valuations unchanged. Write
$$
 M=(\kappa L-\ln d)_+,\qquad (x)_+=\max(x,0).
$$

**Transition theorem.** For every fixed $\epsilon>0$, uniformly
in $d$, at all but $o(X)$ positions we have
$$
 (1+M)L^{-\epsilon}
 \ \le\ 1+v_p(W(n,d))\ \le\ (1+M)L^\epsilon .
 \tag{12}
$$
In addition, for any fixed $\delta>0$, if
$d\le(\ln X)^{\kappa-\delta}$ then
$v_p(W(n,d))\gg_{p,\delta} L$ at all but $o(X)$ positions.
If $d\ge(\ln X)^\kappa$ the upper bound in (12) gives
$v_p(W(n,d))\le L^\epsilon$ at all but $o(X)$ positions.
Thus at $p=3$ the transition occurs at exponent $1/2$ in $\ln X$.
At every fixed odd prime, the local irrationality test is on the
long side of this transition.

### 4.1. Lower bounds

The sieve upper bounds (4) hold on any translate of $I$ in
the positive integers. The proof counts residue classes and
only uses primes up to $X^\alpha$. Likewise its two-argument
bound works at every positive separation, with the same $S(d)$.
By a union bound the probability that any summand of $W$
has valuation at most $j$ is $\ll d A_j$. When
$M\ge L^{\epsilon/2}$ use (9) with
$j=\lfloor M/(2\ln L)\rfloor$. This gives $O(e^{-M/2})$
and proves the lower bound. For smaller $M$ the bound follows
from nonnegativity for large $X$.

For the stronger assertion with $\delta$ fixed, it suffices to
take $0<\delta<\kappa$. Fix $0<t<1/4$ with $t\kappa<\delta/4$.
Equation (7) gives $A_j\ll t^{-j}\exp(-\kappa L+g(t))$ with
$g(t)\le t(\kappa L+O_p(1))$. Taking
$j=\lfloor \delta L/(4\ln(1/t))\rfloor$ gives $dA_j=o(1)$.

### 4.2. Upper bounds and possible cancellations

The crucial issue is that the terms of smallest valuation might
cancel. Use the exact recurrence
$$
 W(n,d)=2W(n-1,d)-2^d\varphi(n)+\varphi(n+d).
 \tag{13}
$$
The multiplier $2^d$ is a unit at $p$. We modify Section 3 so
the second totient has large valuation around each position
used to force a decrease. In fact the argument below applies to
any initial value, with the coefficients of the previous state
and $\varphi(n)$ arbitrary $p$-adic units, and the coefficient
of $\varphi(n+d)$ any $p$-adic integer. This variant is only for
the range of Section 4.2. Defects as in (1) are allowed there. We will use this uniformity for integer linear combinations.

For any $1\le R<d\le X$,
$$
 \sum_{|a|\le R} S(d+a)\ll_p R+L^{2\kappa}.
 \tag{14}
$$
The primes $\ell>(\ln X)^2$ in $S$ have product contribution
$O(1)$ to each term since $d+a\le 2X$. Expand the remaining
factors as $1+2/(\ell-2)$. Counting multiples of each squarefree
product $b$ costs $(2R+1)/b+O(1)$. The first part sums to $O(R)$
as in (4), and the second to
$\ll\prod_{\ell\in\mathcal P,\ \ell\le(\ln X)^2}(1-2/\ell)^{-1}
\ll_p L^{2\kappa}$ by the fixed-progression prime estimate.

Take $0<\epsilon<1/2$. First suppose $1+M\le L^{1-\epsilon/2}$.
Run Section 3 with
$$
 s_0=0,\qquad s_i=\lfloor (1+M)(\ln L)^{2i}\rfloor,
 \qquad 1\le i\le
 \left\lfloor\frac{\epsilon\ln L}{8\ln\ln L}\right\rfloor .
$$
The largest $s_i$ is at most $(1+M)L^{\epsilon/4}
\le L^{1-\epsilon/4}$. Equation (8) holds unchanged over this
extended range as its proof only requires $s\ge(\ln L)^2/2$,
$s=o(L)$, and the given choice $t=s/(10L)$. We still have
$s'\ln L=o(s)$, and $s\ln L=o(L)$ uniformly. When discarding
intervals with a position of low valuation $v(n)\le s'$,
also discard those with $v(n+d)\le s'$ anywhere in the interval.
This costs another $O(X H A_{s'})=O(Xe^{-c s})$ by the translated
one-argument bound. Thus the persistence of $E_{s'}$ and the proof
of (10) still hold for the new recurrence.

In selecting $j$ in (11) we may insist on
$$
 A_j\ge\exp(-\kappa L+s/(40p)).
$$
Indeed the terms with smaller $A_j$ cost in total at most
$O(X\exp(-\kappa L+s/(40p)))$ by (4) and the geometric sum of
$t^j$. This is negligible in (10) when $\beta\ge1/\ln L$,
since $g(t)\ge s/(20p)$. Consequently the same
$R=\lfloor c_2\beta/A_j\rfloor$ satisfies
$$
 \exp(\kappa L-o(L))\le R\le \exp(\kappa L-s/(40p))<d ,
$$
using (9) and $s/(40p)>M$ eventually.

In addition to excluding nearby low valuations in the first
argument, exclude a selected $n$ if $v(n+d+a)\le j$ at **any**
$|a|\le R$, including zero. By (4) and (14) this loses at most
$$
 O_p\left(X A_j^2 (R+L^{2\kappa})\right)\ll_p c_2\beta X A_j .
$$
Thus choosing $c_2$ sufficiently small still leaves
$\gg\beta X A_j$ positions. At each one the increment in (13)
has valuation exactly $j$, and all other increments out to
distance $R$ have valuation greater than $j$, after the same
boundary and defect deletions as in Section 3. The decrease
$\beta_s\le\beta_{s'}-c_3\beta_{s'}^2$ follows unchanged.
The number of stages tends to infinity uniformly. This proves
the claimed upper bound, including the uniform variant, in the
range $1+M\le L^{1-\epsilon/2}$.

### 4.3. A bound for every length from nearby endpoints

We show, uniformly for all $1\le d\le X$, that for any fixed
$\gamma>0$,
$$
 \Pr(v_p(W(n,d))>L^{1+\gamma})=o(1).
 \tag{15}
$$
Taking $\gamma=\epsilon/4$ suffices in the remaining range
$1+M>L^{1-\epsilon/2}$ of (12).

First we need two elementary estimates, uniform in distinct
$0\le u,v\le X+O(1)$ for the offsets here. The valuation of
$\varphi(n+u)$ has mean $O_p(L)$, and
$$
 \Pr(v_p(\varphi(n+u))=v_p(\varphi(n+v)))=o(1).
 \tag{16}
$$
We include the details because the offsets need not be fixed.
Write $y=X^{1/L^2}$. In each valuation retain just the contributions
$w_\ell$ from primes $\ell\in\mathcal P$ up to $y$ dividing
that argument. The expected omitted contribution is $O_p(\ln L)$.
The power of $p$ in the argument itself contributes $O(1)$ in
mean by counting multiples. For primes $\ell\le 4X$ the
probability of divisibility is at most $5/\ell$. By the
[Brun–Titchmarsh inequality](https://encyclopediaofmath.org/wiki/Brun-Titchmarsh_theorem)
and partial summation,
$$
 \sum_{\substack{y<\ell\le 4X\\\ell\equiv1\bmod p^a}}\frac1\ell
 \ll_p \frac{1+\ln\ln(4X)-\ln\ln y}{p^a}
 \qquad (p^a\le\sqrt y).
$$
In fact $\ln(t/p^a)\ge(\ln t)/2$ for $t\ge y$.
For $p^a>\sqrt y$ use $O(\ln(4X)/p^a)$ by summing over
all integers $1+kp^a$ with $k\ge1$. Summing over $a\ge1$
proves the omitted-mean estimate. To bound the full mean use
the same prime bound from $p^{2a}$ on, and the elementary
$O_p(a/p^a)$ for the part below $p^{2a}$. This gives $O_p(L)$.

For the two truncated valuations the joint hit records have
total variation distance $o(1)$ from those obtained with independent
residues modulo the primes. Here are details for the records of which of the two
arguments, if any, each prime hits. Coincident classes count as
one possible hit. The expected hit count in the independent model
is $\le 2L+O(1)$. Keep at most $B=\lceil 100L\rceil$ hits.
The discarded probability is at most $(2L+O(1))^B/B!=o(1)$
by the factorial moment bound, which transfers to the integer
sample with error at most $(2y)^B/X$. For each retained pattern
specify its positive hits exactly, and enforce no further hit
by the two Bonferroni sums through orders $B-1,B$. The total
difference of those sums in the independent model, over all
patterns, is at most
$$
 \exp(2L+O(1)) (2L+O(1))^B/B!=o(1)
$$
by summing the weights of the positive hits and the $B$ extra
hits. Each expanded term transfers with error at most $1/X$
by the Chinese remainder theorem, at total cost at most
$(B+1)^2(2y)^{2B}/X=o(1)$.

In the model restrict attention to $\ell$ with $w_\ell=1$ and
$\ell\nmid u-v$. Their reciprocal sum is $\gg_p L$ by the
prime estimate modulo $p^2$, since the prime factors of $|u-v|$
have reciprocal sum $O(\ln L)$ by splitting at $(\ln X)^2$.
Their contributions to the valuation difference are independent
and equal $+1,-1$ with probability $1/\ell$ each, zero otherwise.
The maximum point probability for their sum is $O_p(L^{-1/2})$.
Indeed by Fourier inversion it is at most the integral over
$[-1/2,1/2]$ of the product of the nonnegative factors
$1-2(1-\cos(2\pi t))/\ell$, bounded by $\exp(-c_p L t^2)$.
The other primes are independent, so the same bound holds after
adding their contributions. The probability of a difference
$\le 2L^{1/4}$ in absolute value is therefore $o(1)$.
By Markov's inequality each omitted part exceeds $L^{1/4}$
with probability $o(1)$. This proves (16).

Now fix a positive integer $h$. The difference
$$
 W(n+h,d)-2^h W(n,d)
$$
consists of two disjoint lists of $\min(h,d)$ shifted totients
with coefficients signed powers of two. Indeed every common
argument cancels identically. By (16) and the mean bound, with
probability $1-o(1)$ all the valuations in these lists are
distinct and below $L^{1+\gamma}$. The least one occurs once,
so it is also the valuation of the difference. Thus the event
in (15) cannot occur at both $n$ and $n+h$ except with probability
$o(1)$. Applying this to every distance below a fixed integer
$A$ shows the event has upper density at most $1/A+o(1)$ by
averaging over $A$ consecutive positions. Letting $A$ grow
proves (15), finishing the transition theorem.

### 4.4. The leading constant at shorter lengths

Let $\mu_p=p/(p-1)^2$. For every fixed $\delta>0$,
$$
 v_p(W(n,d))\le (\mu_p+\delta)L
$$
apart from $o(X)$ positions, uniformly in $1\le d\le X$.
Moreover, if $\ln d=o(L)$ then
$$
 v_p(W(n,d))=(\mu_p+o(1))L
$$
outside $o(X)$ positions.

Indeed, in the independent model of Section 4.3 a truncated
single valuation has mean $(\mu_p+o(1))L$ by the prime number
theorem for each fixed $p^a$ and
$\sum_{a\ge1}1/\varphi(p^a)=\mu_p$. Passage to the limit
is justified by the same Brun–Titchmarsh estimate, which bounds
the contribution at level $a$ by $O_p((L+a)/p^a)$. The variance
is at most the sum of $w_\ell^2/\ell$ over the retained primes.
Writing $w^2=\sum_{1\le a\le w}(2a-1)$ shows this is $O_p(L)$.
By Chebyshev's inequality, transfer of the hit records and the
omitted-mean estimate, the single valuation divided by $L$
converges in probability to $\mu_p$. The endpoint proof of
(15) therefore works with $(\mu_p+\delta)L$ in place of
$L^{1+\gamma}$, adjusting the strict inequalities by using
$\delta/2$ for the single terms.

For the reverse inequality let $0<\delta<\mu_p$ and take
$j=\lfloor(\mu_p-\delta)L\rfloor$. At any fixed $0<t<1$,
(3) gives $A_j\ll_{p,t} e^{-\kappa L+g(t)}t^{-j}$.
The primes of weight $a$ have reciprocal sum
$L/p^a+O_{p,a}(1)$ by the prime number theorem modulo $p^{a+1}$.
Thus $g(t)/L\to t/(p-t)$ by summing a geometric series, with
the same majorant as before. For $\ln d=o(L)$ it follows that
$$
 L^{-1}\ln(dA_j)
 \le -\kappa+\frac{t}{p-t}-(\mu_p-\delta)\ln t+o(1).
$$
The main expression is zero at one with derivative $\delta$.
Taking $t$ fixed just below one gives $d A_j=o(1)$, proving
the lower bound by the union bound in Section 4.1.

Nothing here excludes a rational denominator for $S$. In
particular the estimates do not give comparable behavior at two,
where the previous state in (13) is multiplied by a nonunit.
