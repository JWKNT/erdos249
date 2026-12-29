# A common set of rows for the last whole inputs

For one physical input at every start, all its proper-divisor
terms together have vanishing Fourier coefficients on a common
set of at least $.99998$ of the rows, from depth $.94m$ up to
$m-(\ln m)^{13}$. Starting at $.92m$ we can retain at least
$.998$. This includes the true omitted unit as a multiplier.
We also give the law to the last depth $L$, where an atom
becomes important.

The proof gives a lower bound on the probability of each prime
record, up to summable rounding errors. For the first unwanted
hit we use an upper square on all smaller primes that must miss.
The support of the square varies with the primes already specified.

## 1. Statement

Use [Late Deletions §1](paired-intact-late-deletions.md#1-statement).
Write $e(x)=\exp(2\pi\mathrm i x)$ and
$$
 \begin{gathered}
 m=1+\lfloor\log_2 X\rfloor,\quad B=\ln m,\quad P=m/10,\quad
 \Pi=\prod_{q\le P}q,\quad h_0=2\Pi,\quad h=p h_0,\\
 N=\lfloor X^{.8}\rfloor,\quad
 L=\left\lfloor\log_2\frac{X}{m\exp(\sqrt B/4)}\right\rfloor,\qquad
 F_z(n)=\prod_{q\le z,\ q\mid n}(1-1/q).
 \end{gathered}
$$
Here $p$ is a legal step prime in $[m^3,2m^3]$ and $q$
runs over primes. Take $d_0=2h$ or $2h_0$ and any input
$n=n_*+d_0r\in[X,5X]$ on an interval of $N$ consecutive
integer rows sampled uniformly. On an original remote column
$d_0=2h$, $N\le r<2N$ and $n_*=t+uh+vG+j$ with
$u,v\in\{0,1\}$. Put
$$
            V(n)=\sum_{\substack{1<a<n,\ a\mid n\\(n/a,\Pi)=1}}
                          \varphi(a).
$$
Let $\mathcal R$ report prime divisibilities through $m^5$
at any $O(B)$ prescribed integer affine forms of the row.
They may include $n$. A prime dividing the slope gives
a deterministic test at that form.

**Theorem.** For either line of the following table there
is a set $\mathcal E$ of the original rows of probability
at least $1-\epsilon$, common to all the indicated depths,
harmonics and multipliers at this input and record.

| Lower depth $\gamma m$ | $\epsilon$ |
| ---: | ---: |
| $.94m$ | $.00002$ |
| $.92m$ | $.002$ |

For $\gamma m\le j\le m-B^{13}$, every integer
$1\le |k|\le X^{.0001}$ and every $|w(\mathcal R)|\le1$,
$$
 \boxed{\displaystyle
       \mathbb E_r \mathbf1_{\mathcal E}\,w(\mathcal R)
                           e(k2^{-j}V(n))=o(1).}                \tag{1}
$$
Thus the full-row modulus is at most $\epsilon+o(1)$.
The set may depend on the physical input and the list of
reports. All bounds are uniform. The upper depth in (1)
can be replaced by any cutoff with
$\ln(X2^{-j})/B\to\infty$ uniformly on the allowed depths.

For the extension to $L$ use reports on $O(B)$ other inputs
$n_{a,*}+d_0r\in[X,5X]$ distinct from $n$. They need not
be mutually distinct. Let $n_{\rm b}$ be the tested input
at the first row of the interval. Write
$$
 \begin{aligned}
     y&=|k|X2^{-j},\qquad b=B/\ln y,\\
     \theta_j&=2^{-j} n_{\rm b} F_P(n_{\rm b})
                        \mathbf1_{p\mid d_0,\ p\mid n_{\rm b}}/p .
 \end{aligned}
$$
For $\gamma m\le j\le L$ with the same harmonics,
$$
   \mathbb E_r \mathbf1_{\mathcal E}w(\mathcal R)
        \big(e(k2^{-j}V(n))-b\,e(k\theta_j)\big)=o(1).          \tag{2}
$$
For fixed nonzero $k$ we can use $b=B/\ln(X2^{-j})$.
Thus by trigonometric approximation the law of $2^{-j}V(n)$
on the retained rows, in fixed continuous tests, is given
up to $o(1)$ by
$b\delta_{\theta_j}+(1-b)\operatorname{Haar}$ independently
of $\mathcal R$.

For example, on the original rows take either true omission
$U_i$ and any prescription $S$ of Late Deletions leaving
the tested address unchanged. With $\sigma=(-1)^{u+v}$,
$R_S$ the removed turn, $a_S=\prod_{S(u',v',l)\ne0}
B/\ln(X2^{-l})$ and $\rho=\exp(-1/(8\ln2))$, we have for
fixed nonzero $k$
$$
 \mathbb E_r e(U_i-R_S-k\sigma 2^{-j}V(n))
    =\rho\,a_S\frac B{\ln(X2^{-j})}e(-k\sigma\theta_j)+E,
       \qquad |E|\le\epsilon+o(1).                            \tag{3}
$$
In fact for $\ln(X2^{-j})=o(\ln X)$ we have $E=o(1)$.
We prove the full-row estimates in §6. The other terms
of the intact actual phase remain uncontrolled here.

## 2. An independent model and its limiting density

Use the following parameters, with $s\le g/\alpha$.

| $\gamma$ | $\alpha$ | $g$ | $s$ | $u$ | $t$ | $v$ | $c$ |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| .94 | .0602 | .789 | 13.10 | 7.3 | 1.4 | 2 | 3 |
| .92 | .0802 | .774 | 9.65 | 5.7 | 1.2 | 1.7 | 2.85 |

Partition the rows into consecutive blocks $I$ of length
$\sim X^{g+.001}$. Adjoin to $\mathcal R$ all prime
divisibilities of $n$ through $U=X^\alpha$. If $n_0$
is the input at the first row of a block, this enlarged
record determines the tested turn to uniform error $o(1)$
via
$$
           k2^{-j}V(n)=\Phi+o(1),\qquad
           \Phi=k2^{-j}n_0\big(F_P(n)-F_U(n)\big).
$$
Indeed [Disjoint (2)](paired-disjoint.md#2-disjointness-and-exact-cancellation)
gives $V(n)=nF_P(n)-\varphi(n)-\mathbf1_{(n,\Pi)=1}$.
The indicator costs $y/X$, the omitted Euler factors
cost $O(ym/U)$ since $n$ has $O(m)$ prime divisors, and
freezing costs $O(y d_0|I|/X)$. These tend to zero because
$y\le X^{\alpha-.0001}$ and
$\alpha+g+.001+.1/\ln2<1$.

At each prime remove any deterministic tests. In particular
at primes $q\le P$, divisibilities of $n$ are fixed. Adjoin
the entire residue of $r$ modulo $Q_0=\prod_{q\le B^2}q$
to the record. This takes $Q_0=X^{o(1)}$ possible values
and covers any random tests at these smallest primes.

Write $\mathbb P$ for the uniform row law on $I$.
In the model $\nu$ use independent uniform residues of
$r$ at all the reporting primes, with a single residue
for all tests at each prime. Keep all deterministic tests
unchanged. For $q>B^2$ let $I_q$ indicate that at least one random
report at $q$ is positive, merging coincident classes.
A hit specifies one residue and its entire list of
positive tests at that prime. Put
$$
     a_q=\mathbb E_\nu I_q,\qquad H=\prod_{I_q=1}q,\qquad
     Z=\frac{\ln H}{\ln U},\qquad
     J(t)=\int_0^1\frac{e^{tx}-1}{x}\,dx
                  =\sum_{l\ge1}\frac{t^l}{l\,l!}.
$$
For a fixed $C$ we have $a_q\le(1+CB\mathbf1_{q\le m^5})/q=o(1)$.
Above $m^5$ the hit probability is $1/q$.
The model distribution of $Z$ converges to the law of a
nonnegative variable $D$ of moment generating function
$M(t)=\exp J(t)$. In fact for fixed real $t$,
$$
   \ln\mathbb E_\nu e^{tZ}
      =\sum_q a_q(q^{t/\ln U}-1)+o(1)=J(t)+o(1).
$$
The quadratic error is $O_t(B^2\sum_{q>B^2}q^{-2})=o(1)$
by the prime number theorem.
The small labels cost $O_t(B^2/\ln U)$ and partial
summation using $\sum_{q\le z}(\ln q)/q=\ln z+O(1)$ gives
the main term. Tightness and uniqueness of Laplace transforms
give existence and convergence, with convergence of moments
of the exponentials by the same bounds at doubled arguments.

As $(tM(t))'=e^tM(t)$, the law of $D$ equals that of
$V_0(1+D)$ with $V_0$ independent uniform on $[0,1]$.
Consequently $D$ has density
$$
         f(x)=\mathbb E\big[\mathbf1_{x<1+D}/(1+D)\big],
                            \qquad x\ge0 .
$$
It is bounded by $f(0)$, with equality on $[0,1)$.
For $x\ge1$ it is at least
$f(0)-\int_0^{x-1} f(0)/(1+w)\,dw=f(0)(1-\ln x)$.
Integrating through $e$ gives $f(0)\le1/(e-1)<.583$.
In particular the model distribution functions converge
uniformly.

## 3. A lower bound for complete records

For $0\le z\le u$ define
$$
  L_x(z)=\Pr\left(D>\frac{s-z-x}{2x}\right),\qquad
  F(z)=\int_0^1\frac{L_x(z)}{1-L_x(z)}\,\frac{dx}{x^2},
  \qquad
  \lambda(z)=\max(1-F(z),0).
$$
Take $\lambda(z)=0$ for $z>u$. The function is nonincreasing.
The denominators are bounded away from zero, since
$(s-u-1)/2>0$ and $D$ has positive density near zero.
The moment bound at $t=1$ gives exponential decay in $1/x$
near zero. Thus $F$ is continuous on $[0,u]$.

For a complete enlarged record $A$ write $H_0=H(A)$,
$z=\ln H_0/\ln U$. We show that
$$
          \sum_A\big(\lambda(z)\nu(A)-\mathbb P(A)\big)_+
                                                        =o(1). \tag{4}
$$
We need only consider $H_0\le U^u$. Fix the positive hit
classes and the residue modulo $Q_0$. Together they impose
one residue modulo $Q_0 H_0$. To obtain $A$, all remaining
reporting primes above $B^2$ must miss. Subtract from the
prescribed residue the cases of a **first** additional hit,
in increasing prime order.

### An upper square at the first additional hit

For such a hit at $q$ put
$$
      R_q^2=\frac{X^g}{H_0q},\qquad
      \mathcal Q_q=\{l:B^2<l<q,\ l\nmid H_0,\ a_l>0\}.
$$
Here $R_q>1$ since $(u+1)\alpha<g$. On $\mathcal Q_q$ set
$$
          Y_l=\frac{a_l-I_l}{1-a_l},\qquad
          w_l=\frac{a_l}{1-a_l}.
$$
Use multiplicative products on squarefree $d$ supported
on $\mathcal Q_q$, including empty products one. The square
$$
       S_q=\left(\frac{\sum_{d\le R_q}Y_d}
                           {\sum_{d\le R_q}w_d}\right)^2
$$
is one when every such $l$ misses and is everywhere
nonnegative. Under $\nu$ the $Y_l$ are independent and
centered with second moment $w_l$. Hence
$\mathbb E_\nu S_q=1/\sum_{d\le R_q}w_d$. Also
$$
  \left(\prod_{l\in\mathcal Q_q}(1-a_l)\right)
      \sum_{d\le R_q}w_d
     =\nu\left(\prod_{l\in\mathcal Q_q:I_l=1} l\le R_q\right)
     \ge 1-T_q(z)
$$
where, with $x_q=\ln q/\ln U$,
$$
     T_q(z)=\nu\left(
       \frac{\sum_{B^2<l<q}I_l\ln l}{\ln U}>
                       \frac{s-z-x_q}{2}\right).
$$
Indeed the distribution in the last expression adds back
the independent tests at the primes of $H_0$, and
$\ln R_q/\ln U\ge(s-z-x_q)/2$.

Multiply the square by the prescribed residue indicator and
the hit indicator at $q$. Its independent mean exceeds the
exact first-hit probability by at most that probability times
$T_q(z)/(1-T_q(z))$. Dividing the first-hit probability by
$\nu(A)$ gives $a_q$ times the reciprocal miss product over
the unresolved primes $\ge q$. The total model excess
divided by $\nu(A)$ is therefore at most
$$
          \sum_{B^2<q\le U}
             a_q\left(\prod_{q\le l\le U}(1-a_l)^{-1}\right)
                         \frac{T_q(z)}{1-T_q(z)} .             \tag{5}
$$

### CRT rounding

Each product up to $X$ has $O(\ln X/B)$ distinct prime
factors, by counting the primes up to $m$ and using their
size above $m$. Each $Y_l$ expands into a constant and
$O(B)$ residue indicators of bounded coefficient. The two
sums in the square therefore cost
$O(R_q^2 X^{o(1)})$ in absolute coefficients, including the
choices of hit classes at $q$. Each compatible product of
residue indicators specifies a single CRT class, costing
at most $1/|I|$ in rounding. There are at most $X^{o(1)}$
choices of positive classes and of the residue modulo
$Q_0$ at fixed $H_0$. Summed over $H_0$ and $q$, the
transfer error is at most
$$
      \frac{X^{o(1)}}{|I|}
       \sum_{H_0\le U^u}\left(1+\sum_{q\le U}
                                     \frac{X^g}{H_0q}\right)
                                                       =o(1).
$$
The term one includes the initial prescribed residue.

### The limit of the excess

Expression (5) is at most $F(z)+o(1)$ uniformly on
$0\le z\le u$. For $x_q\ge\eta>0$ fixed away from zero,
the moment argument of §2 up to $q$ instead of $U$ gives
$$
     T_q(z)=L_{x_q}(z)+o_\eta(1),\qquad
     \prod_{q\le l\le U}(1-a_l)^{-1}
                             =(1+o_\eta(1))/x_q .
$$
These are uniform by the continuity of the distribution
of $D$ and Mertens' theorem. The sum with $a_q=1/q$
converges to the corresponding integral over $[\eta,1]$
by partial summation, uniformly in $z$ by continuity.

For $q\le\exp(B^3)$ take the exponential moment of
$\sum_{B^2<l<q}I_l\ln l$ at $1/B^3$. Its logarithm is $O(1)$
by the same prime-sum estimate. Hence
$T_q(z)\ll\exp(-c_0\ln U/B^3)$ for some $c_0>0$.
This absorbs the whole reciprocal miss product
$\exp(O(B\ln B))$ and the sum of the $a_q$.
For $q>\exp(B^3)$ use the moment at $1/\ln q$ instead.
It gives $T_q(z)\ll\exp(-c_0/x_q)$ and the reciprocal
miss product is $O(1/x_q)$. Thus the remaining sum for
$x_q<\eta$ tends uniformly to zero with $\eta$, by dyadic
subdivision in $x_q$ and the bounded reciprocal prime sum
on every such piece.

The model probability of the initial prescription less the
exact first-hit probabilities is $\nu(A)$. Subtracting the
upper squares instead, using (5), the summed rounding bound
and nonnegativity of the actual probabilities, proves (4).

## 4. The mass of the lower bound

Since $D$ has a density, $\mathbb E_\nu\lambda(Z)$ tends
to $\mathbb E\lambda(D)$. We verify the strict inequalities
$$
       1-\mathbb E\lambda(D)<\epsilon.                          \tag{6}
$$
Throughout let $D'$ be an independent copy of $D$.
Under exponential tilting by $a>0$, the moment generating
function of $D$ becomes $M(a+z)/M(a)$. The tilted law
is that of $D$ plus an independent compound Poisson
variable with finite intensity measure
$(e^{ax}-1)\,dx/x$ on $(0,1]$. Indeed its additional log
moment generating function is
$$
    J(a+z)-J(a)-J(z)=
             \int_0^1(e^{zx}-1)(e^{ax}-1)\,\frac{dx}{x}.
$$
Convolution preserves the density upper bound $C=.583$.
The tilted law of $D+2xD'$ thus has density at most
$C/(2x)$, by applying the tilt $2ax$ to $D'$ and scaling.
Integration against $e^{-aw}$ on $w>z$ gives
$$
 \begin{aligned}
    \Pr(D>z)&\le (C/a)e^{J(a)-az},\\
    \Pr(D+2xD'>z)&\le
      \min(1,C/(2ax))\exp\big(J(a)+J(2ax)-az\big).
 \end{aligned}
$$
The factor one uses the elementary moment bound.

Bound $1-\lambda(D)$ by $\mathbf1_{D>u}+
\mathbf1_{D\le u}F(D)$. The first term costs at most
$(C/c)e^{J(c)-cu}$. For $0<x\le 1/5$ use the elementary
moment bound at 3, giving
$$
  L_x(u)\le\exp(J(3)+3/2-3(s-u)/(2x)).
$$
Let $q_0$ be the right side at $x=1/5$. Integrating after
dividing by $1-q_0$ gives an upper bound
$2q_0/(3(s-u)(1-q_0))$ for this part of the second term.

On each interval $((i-1)/20,i/20]$ for $5\le i\le20$
increase $x$ to $x_i=i/20$ in the numerator and denominator
of $L_x(z)/(1-L_x(z))$ at fixed $z\le u$. Use
$1-L_{x_i}(u)$ as a lower bound for the denominator. For
the numerator we can now drop the restriction $D\le u$
in its mean, giving $\Pr(D+2x_iD'>s-x_i)$. The integral
of $dx/x^2$ on this interval is $20/(i(i-1))$.

Here is the full rational check of (6). In the two cases
the upper bounds are below $.000012$ and $.00176$.
For $J$ the ratio of consecutive terms past term 20 is
at most $3/21$. For a negative exponent use the reciprocal
of a partial exponential sum at its absolute value as an
upper bound.

~~~python
from fractions import Fraction as F
from math import factorial as fac
T=F(583,1000)
def J(x):
    assert 0<=x<=3
    return sum(x**k/(k*fac(k)) for k in range(1,21))+F(7,6)*x**21/(21*fac(21))
def E(x):
    a=sum(abs(x)**k/fac(k) for k in range(41))
    if x<0: return 1/a
    assert x<=1
    return a+2*x**41/fac(41)
for args in [("13.1","7.3","1.4","2","3",".00002"),("9.65","5.7","1.2","1.7","2.85",".002")]:
    s,u,t,v,c,eps=map(F,args)
    q=E(J(F(3))+F(3,2)-F(15,2)*(s-u))
    loss=T/c*E(J(c)-c*u)+2*q/(3*(s-u)*(1-q))
    for i in range(5,21):
        x=F(i,20)
        a=F("1.8") if i<=12 else F("1.5") if i<=16 else t
        p=min(F(1),T/(2*x*a))*E(J(a)+J(2*x*a)-a*(s-x))
        r=T/v*E(J(v)-v*(s-u-x)/(2*x))
        assert r<1
        loss+=F(20,i*(i-1))*p/(1-r)
    print(float(loss))
    assert loss<eps
~~~

## 5. A common event and angular cancellation

For each pattern $A$ on a block take any
$$
       \left\lfloor |I|\min\big(\mathbb P(A),\lambda(z)\nu(A)\big)
                                                  \right\rfloor
$$
of the rows realizing that pattern. This is possible by
definition. The number of patterns of positive weight is
at most $U^u X^{o(1)}=o(|I|)$ by the count in §3. Let
$\mathcal E$ consist of the chosen rows on all blocks.
By (4), for every test $|J_0|\le1$ of the enlarged record
on this block,
$$
      \mathbb E_{\mathbb P}\mathbf1_{\mathcal E}J_0
             =\mathbb E_\nu \lambda(Z)J_0+o(1).                 \tag{7}
$$
Thus (6) gives the stated lower bound on the retained
fraction. This choice precedes the depth, harmonic and
multiplier at the given physical input. Also the full
enlarged record on each block has total variation distance
at most $\epsilon+o(1)$ from $\nu$. Indeed (4) bounds
$\sum_A(\nu(A)-\mathbb P(A))_+$ by
$1-\mathbb E_\nu\lambda(Z)+o(1)$.

### The first hit in an interior interval

Suppose $\ln y/B\to\infty$. Fix $0<\eta<1/4$. All primes
in
$$
                 \mathcal J=(y^\eta,y^{1-\eta}]
$$
then exceed $m^5$ and are within the cutoff $U$. At each
such prime there is just the independent test of the input
$n$ with hit probability $1/q$. By Mertens the probability
of no hit there is $\eta/(1-\eta)+o(1)$.

On the event of at least one hit, remove the least one
in $\mathcal J$. For any residual pattern $R$ the eligible
primes to add back are precisely those in $\mathcal J$
strictly below the next hit there, if any. Adding $q$ back
multiplies the independent probability of $R$ by
$1/(q-1)$. It leaves the small record unchanged, increases
$Z$ by $\ln q/\ln U$, and adds $A_R/q$ to $\Phi$, where
$$
              A_R=k2^{-j}n_0 F_U(R).
$$
Here $F_U(R)$ denotes the product from the residual tests
of $n$, including the fixed primes. Uniformly in the pattern,
$y/\ln U\ll |A_R|\ll y$ by Mertens. Since
$\ln\ln U=O(B)=o(\ln y)$, on dyadic pieces $q\asymp Q$
in $\mathcal J$ the ratio $|A_R|/Q$ lies between two fixed
positive powers of $Q$ depending only on $\eta$.

By [Carry Density Lemma 1](carry-density.md) the sum of
$e(A_R/q)$ over any such prime subinterval is
$O_\eta(Q^{1-\xi})$ for some $\xi>0$. The weight
$\lambda(Z(R)+\ln q/\ln U)/(q-1)$ is nonnegative and
nonincreasing, so partial summation and the geometric
sum over dyadic pieces give
$$
     \sum_{q\text{ eligible}}
         \frac{\lambda(Z(R)+\ln q/\ln U)}{q-1}\,
                      e(A_R/q)=o_\eta(1).
$$
Summing against the model probabilities of the residual
patterns costs at most one in total weight. Letting
$\eta\downarrow0$ gives
$\mathbb E_\nu\lambda(Z) w(\mathcal R)e(\Phi)=o(1)$.
Apply (7), restore the $o(1)$ freezing error and average
over blocks. This proves (1) and the case of (2) where
$b=o(1)$, even if the small record contains the tested
input.

## 6. The atom at the last depths

It remains for (2) to treat subsequences where $\ln y/B$
is bounded, with the distinct-label assumption there.
We may give the model statuses of $n$ at $P<q\le U$,
$q\nmid d_0$, by independent Bernoulli tests of means
$1/q$, independent of the whole small record, at total
variation cost $o(1)$. This is automatic above $m^5$.
Below that cutoff first ignore hits of $n$ for $q\le mB^4$
and at primes dividing any difference with another input.
The first reciprocal sum above $P$ is $O(\ln B/B)$.
The latter primes above $mB^4$ have reciprocal sum
$O(B\ln X/(m B^4\ln m))=o(1)$ since all the differences
are nonzero and $O(X)$ in size. Elsewhere the hit of $n$
is disjoint from the other positive classes and making it
independent costs $O(B/q^2)$ per prime, summable to $o(1)$.
Restore the ignored tests in the independent copy.

Choose a fixed $C_1$ large enough that $m^{C_1}>\max(m^5,y)$
on the subsequence. In $\lambda(Z)$ we may omit all primes
up to $m^{C_1}$ with mean error $o(1)$. Indeed their expected
contribution to $Z$ is $O(B^2/\ln U)=o(1)$, $\lambda$ is
continuous except possibly at $u$, and the model limit
has no atom there. The resulting weight is independent
of the small record and of all the tested input's random
hits through $y$. In $\Phi$ remove all random hits above
$y$ at expected absolute cost
$O(y\sum_{q>y}q^{-2})=o(1)$. Keep all deterministic factors.

In the independent model, no random hit in $(P,y]$ has
probability $\ln P/\ln y+o(1)=b+o(1)$ by Mertens. On
this event the remaining turn is $k\theta_j+o(1)$ since
$y d_0 N/X=o(1)$. To handle the event of a hit use
$$
        \mathcal J=(\max(P,y^\eta),y^{1-\eta}]
                                  \setminus\{p\}
$$
in the proof of §5. Omitting $p$ from the sum costs
$O(1/p)$, also when it is random. The probability of
no hit in $\mathcal J$ is at most
$\max(\ln P/\ln y,\eta)/(1-\eta)+o(1)$ by Mertens,
also valid if the interval is empty. Thus hits through
$y$ with none in $\mathcal J$ cost $O(\eta)+o(1)$.
In the reciprocal phase estimate we now have
$y/\ln y\ll |A_R|\ll y$, using the remaining primes
through $y$ and at most one extra fixed prime. The same
partial summation gives $o_\eta(1)$ on the event of a
hit in $\mathcal J$. Let $\eta\downarrow0$. Restoring
the weight and using (7) proves (2).

### The full row law at subpower cutoffs

Whenever $\ln y=o(\ln X)$, the same assertion as (2)
holds without the indicator of $\mathcal E$. Indeed
use only the prime record through
$Y=\max(m^5,ym^4)=X^{o(1)}$ at $n$. Its truncation and
freezing errors are $o(1)$ on all $N$ rows, by §2.
The full record is within $o(1)$ in total variation of
the independent model. To see this take $R=X^{.1}$.
The expectation of $\ln H$ in the model is
$O(\ln Y+B^2)=o(\ln X)$. Thus $\nu(H>R)=o(1)$.
For each prescribed pattern with $H_0\le R$ majorize
all remaining misses together by the square of §3
with support $R$. Its model mean with the positive
prescription is at most the exact pattern probability
divided by $1-\nu(H>R)$. The summed CRT error is
$O(R^3 X^{o(1)}/N)=o(1)$. For any event the row mass
of that event on $H\le R$ is thus at most its model
mass plus $o(1)$. The row probability of $H>R$ is also
$o(1)$ by Markov, since ordinary counting adds at most
$O(BY\ln Y/N)=o(1)$ to the bound for the mean of $\ln H$.
This proves the variation estimate.

Apply the angular arguments with weight one. For
$\ln y/B\to\infty$ the lower bound on the reciprocal
numerator uses $\ln Y$ in place of $\ln U$. For bounded
$\ln y/B$ use the distinct-label argument just given.
This proves the full-row assertion.

Finally [Late Deletions §2](paired-intact-late-deletions.md#2-late-prime-observations)
approximates $e(U_i-R_S)$ by a bounded function of
$O(B)$ other input reports through $m^5$ with uniform
error $o(1)$. Its mean is $\rho a_S+o(1)$, including
the empty prescription. To see uniformity for growing
prescriptions, free a fixed number of changed labels from
all remaining reports as there. Each changed label has
limiting multiplier mean at most $1/c_-<1$, with $c_-$
the lower exponent in Late Deletions. If the number
changed diverges let the number freed tend to infinity.
For bounded numbers the product law there applies directly.
The labels used for the omission and the changed addresses
are distinct from the tested one by the original
disjointness and the hypothesis on $S$.

For $\ln(X2^{-j})=o(\ln X)$ this gives (3) with $E=o(1)$.
Otherwise pass to a subsequence on which the ratio to
$\ln X$ is bounded below. The proposed main term is then
$o(1)$, and (1) bounds the modulus on the full rows by
$\epsilon+o(1)$. This proves (3) by subsequences.
