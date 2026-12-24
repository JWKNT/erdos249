# Mixing prime residue classes in bins of forward tails

Write
$$
 a_n=\varphi(n)/2,\qquad s_i=\sum_{j\ge1}2^{-j}a_{i+j},\qquad
 I=[2.4X,2.7X],\quad L=\ln X,\quad B=\ln L .
$$
We compare the prime classes in [the one-bin test](prime-bin.md).
All the classes have the same distribution of real tails, up to
a vanishing error in total variation, when binned at the resolution
below. The resolution needed in that test is much finer.

## 1. A uniform comparison

Fix $A\ge1$. Let $q$ be any power of two in $[2,L^A]$ and let
$0\le r\le L^A$ be an integer. For each odd class $a\bmod q$,
sample a uniformly random prime $p\in I$ in this class. Put
$$
                         Y_p=s_{p+r}/X .
$$
For a sufficiently small $c>0$ put $\delta=\exp(-c\sqrt L)$.
Partition the real line into half-open bins of width $\delta$,
with arbitrary common origin.

**Theorem.** Uniformly in the parameters and the origin, the
distribution of the bin of $Y_p$ is within $o(1)$ in total
variation of the bin distribution of the following model, the
same for every $a$. Take $u$ uniform on $[2.4,2.7]$, independent
of uniform nonzero residues $U_\ell$ at all primes $\ell$, themselves
independent. Use
$$
       F_j=\prod_{\ell:\ U_\ell=-r-j\bmod\ell}(1-1/\ell),
       \qquad Z_r=\sum_{j\ge1}2^{-j}F_j,\qquad Y=uZ_r/2.       \tag{1}
$$
In particular at each large scale, for uniform $p$ among all
the primes in $I$, the joint law of the bin and $p\bmod q$
is within $o(1)$ of the product of the model bin law and
uniform odd residues. This last assertion follows by mixing
the individual bounds and using Siegel–Walfisz.

There is a local version. Let $w\ge0$ be a fixed smooth function
supported inside $(2.4,2.7)$ with integral one. For a set of
tail values use the measure
$$
    \mu_a=\frac{\varphi(q)}{X}
        \sum_{p\equiv a\bmod q}(\ln p)w(p/X)\,\delta_{Y_p},
$$
where $\delta_y$ denotes a point mass and the sum is over primes.
Give $u$ density $w$ in (1), and write
$$
                   g_{r,w}(y)=\mathbb E\frac{2}{Z_r}
                                            w(2y/Z_r).
$$
Uniformly for $y\in\mathbb R$ and $1/4\le v\le 2$,
$$
              \mu_a([y,y+v\delta))
                    =v\delta\big(g_{r,w}(y)+o(1)\big).        \tag{2}
$$
The constant $c$ can be chosen independently of $w$.
The density may vary with the shift $r$.

## 2. The implication for the prime test

Set $E=LB$, $k=\lceil\log_2(LB^2)\rceil$,
$b=\lfloor2B-20\sqrt{2B\ln B}\rfloor-1$, $d_0=b-k$.
Take $r=k$ and $q=2^{d_0+1}$. Retain the primes as in
[Section 1 of the test](prime-bin.md#1-the-test-with-no-correction-terms).
The comparison in total variation still holds uniformly in the
class for the retained sample. Indeed the removals are
$$
                 O(Xb/L^2)+O(XB^3/(LB^{40}))+O(b).
$$
For clarity, the second term here uses the one-shift
[lower-tail bound](prime-collisions.md#2-a-lower-tail-bound-with-a-prime-center-allowed).
The resulting power saving in $B$ alone need not absorb the
number of classes. One can apply that bound **in each class**
with the additional factor $1/\varphi(q)$ in the main term.
In its proof the progression count becomes $|I|/(qd)+O(1)$
for squarefree products $d$ of the sieving primes, all of
which exceed $\exp(B^2)$. The same absolute rounding error
is negligible, and the sieve factor $1/q$ suffices.
The isolation and boundary costs even for all primes combined
are $o(X/(L\varphi(q)))$ since $q=L^{2\ln2-1+o(1)}$.
This proves the assertion after conditioning on retention.

The truncated, masked forward value in that test differs
from $Y_p$ after normalization by $O(E/X)$. Binning either
value at scale $\delta$ gives the same comparison. For the
smooth sample use (2) at each boundary with a strip of width
$\epsilon\delta$, by subtracting two intervals of comparable
length, and sum over $O(1/\delta)$ boundaries. The cost is
$O_w(\epsilon)+o(1)$, and $\epsilon$ may be arbitrarily small.
The same approximation by smooth samples as in Section 5
gives the uniform-prime assertion.

Here is a consequence that does not require estimating the
rate of the $o(1)$ in (2). There is an interval of length
$\gg1$, possibly depending on $X$, where $g_{k,w}\gg1$ for
one fixed $w$. Indeed the densities have integral one, fixed
bounded support and uniformly bounded derivative by Section 3.
In this interval take the middle half of each coarse bin of
width $\delta$. Before the prime screen every such half contains
$\gg\delta X/(L\varphi(q))$ primes of **each** odd class, by
(2) and boundedness of $w$. After screening, for all but
$o(1/\delta)$ of these bins a proportion $1-o(1)$ of the
classes still have this lower bound with a smaller constant.
This follows by counting deleted primes and Markov's inequality.
For either fixed class modulo four, almost all these bins
retain $\gg\delta X/L$ primes of that class. The masked and
truncated values at the retained sites still lie inside the
same coarse bin, well away from its boundaries.

Thus if the fine bins of width $E/2$ in **unnormalized** units
never mix two odd classes modulo $q$, reading the occupied fine
bins in real order must exhibit $\gg\varphi(q)/\delta$
changes of class. If they never mix the two classes modulo
four, there must be $\gg1/\delta$ changes even of that single
bit. Indeed each of the indicated middle halves supplies at
least one fine bin per represented class, and different coarse
bins use disjoint lists. The two classes modulo four give
$A_{k+1}(p+k)=0$ and $2^k$, respectively, with common
$A_k(p+k)=0$ by the prime screen.

More generally, any rule guessing the odd class from $Y_p$
or the masked value, constant on intervals with only
$o(1/\delta)$ changes, succeeds on at most
$1/\varphi(q)+o(1)$ of the retained primes. Only $o(1/\delta)$
coarse bins meet a change. They have total mass $o(1)$ by
the comparison and the uniform density bound for (1). On
the remaining bins apply the joint total variation estimate.
The argument allows the rule to be chosen after seeing the
data. A lookup table at the fine resolution may have far
more changes than this estimate allows.

## 3. The two Fourier ranges

Write $e(t)=\exp(2\pi it)$. Use the characteristic functions
$\widehat\mu_a(t)=\int e(ty)\,d\mu_a(y)$ and $\widehat g_{r,w}$
with the same sign. For every fixed $D>0$,
$$
        \mathbb E Z_r^{-D}\le 2^D\mathbb E F_1^{-D}
          \le 2^D\prod_\ell
          \left(1+\frac{(1-1/\ell)^{-D}-1}{\ell-1}\right)
          \ll_D1.                                             \tag{3}
$$
This also guarantees positivity of the factors almost surely.
It gives the asserted uniform smooth density bounds and, by
integration by parts in $u$,
$|\widehat g_{r,w}(t)|\ll_{D,w}(1+|t|)^{-D}$.
For uniform $u$ the density is still bounded by (3).

Take $R=B^C$ for a sufficiently large fixed $C$ specified below.
We show, uniformly in $r,q,a$, for some small $c_1>0$,
$$
 \begin{aligned}
  \widehat\mu_a(t)&=\widehat g_{r,w}(t)+O_{A,w}(R^{-10})
                      &&(|t|\le R),\\
  |\widehat\mu_a(t)|&\ll_{A,w}|t|^{-4}
                      &&(R\le |t|\le \exp(c_1\sqrt L)).
 \end{aligned}                                                 \tag{4}
$$
Use $T=\max(R,|t|)$,
$J=\lceil64\log_2 T\rceil$, $Y_0=T^{64}$. In (1) truncate
at $j\le J$ and primes up to $Y_0$, calling the result $Z$.
In the prime sample the residues are $p\bmod\ell$.
Replacing $Y_p$ by $(p/X)Z/2$ costs $O(T^{-40})$ in (4).
In fact replacing linear numerators by $p$ costs $O((r+1)/X)$
before multiplication by $|t|$ and the tail costs
$O(2^{-J}(1+(r+J)/X))$. For $\ell\le X^{1/200}$, the
[progression bound](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient)
applied modulo $q\ell$ gives mass $O_w(1/(\ell-1))$
for $\ell\mid p+r+j$ when $\ell$ is odd. The mass is zero
if the required prime residue is zero. Summing the costs
$1/\ell$ over $\ell>Y_0$ up to this cutoff gives $O_w(1/Y_0)$.
Larger primes cost $O(LX^{-1/200})$ pointwise by counting
the prime factors of each argument. The model error follows
from the same truncation and $\sum_{\ell>Y_0}1/(\ell(\ell-1))$.

### Keeping the factor $p/X$

Choose a smooth cutoff $\psi$ supported in $(1,4)$ equal to
one on $[2.4,2.7]$. For $z\in[0,1]$ use the period-four series
$$
 \psi(u)e(tuz/2)=\sum_m c_m(z)e(mu/4),\qquad
 c_m(z)=\frac14\int_0^4\psi(u)e(tuz/2-mu/4)\,du .
$$
The coefficients are bounded and the tail $|m|>8T$ is
$O(T^{-40})$ in absolute sum by integration by parts.
Use the prime transfer proof with weight
$w_m(u)=w(u)e(mu/4)$. Its
[summable primitive twist bound](prime-transfer.md#1-a-summable-estimate-for-primitive-twists)
costs at most an extra factor $O_w((1+|m|)^6)$, by the same
six integrations by parts in the Mellin transform. For
bounding a positive error use the original nonnegative $w$.

For clarity we give the details of conditioning on the
progression. The odd primes through $Y_0$ have exactly the
records of [the transfer proof](prime-transfer.md#2-a-comparison-by-maximum-fourier-coefficient),
using the reduced residues among $-r-j$, $1\le j\le J$.
The residue at two is fixed modulo two. In the model include
independently the uniform odd class modulo $q$. For
$F=c_m(Z)$ use the polynomials $P$ and $B_0$ of that proof
with error parameter $2$, so
$$
 |F-P|\le B_0,\qquad
 \mathbb E B_0\ll e^{-2J},\qquad
 Q_0=\exp(C_2J\ln Y_0).
$$
They involve only the odd-prime records and have Fourier support
on conductors $\le Q_0$. Multiplying both by
$\varphi(q)\mathbf1_{p\equiv a\bmod q}$ increases conductors
to at most $qQ_0$ and leaves the mean of the error majorant
unchanged. Each Fourier coefficient of the resulting
approximating polynomial is bounded by
$$
 \max_{\chi:\,\operatorname{cond}\chi\le Q_0}
              |\mathbb E F\overline\chi|+O(e^{-2J}),            \tag{5}
$$
using characters of the odd-prime group. Indeed the
normalized residue indicator has coefficients of modulus
one. The argument applies to complex coefficients by a
constant rescaling. Choose $c_1$ small so $qQ_0\le X^{1/100}$
throughout. The primitive twist bound now applies term by
term, including to the error majorant. This costs no power
of $q$.

For $T=R$ the conductors are at most $L^{A+1}$ since
$J\ln Y_0=O((\ln B)^2)=o(B)$. By
[Siegel–Walfisz](https://kskedlaya.org/ant/chapter-11.html)
and partial summation, the weighted prime mean of each
nonprincipal primitive twist is
$O_{D,w}((1+|m|)L^{-D})$ for any fixed $D$, allowing dependence
on $A$. The principal mean equals $\int w_m$ with the same
error. There are at most $O(L^{2A+2})$ twists. Each character
of the record group is induced by one primitive character,
and the sampled primes exceed the primes in the records.
The constant term for the polynomial is $\mathbb E F+O(e^{-2J})$.
Summing over $|m|\le8R$ and undoing both truncations gives
the first estimate of (4).

## 4. Large frequencies and the moving offset

Let $T=|t|\ge R$. We bound (5) by $O(T^{-20})$.
By the integral defining $c_m$ it suffices to treat
$e(tuZ/2)$ for each $1\le u\le4$, uniformly. We spell out
the changes to the
[marked prime argument](gap-two.md#2-fourier-decay).

Fix $\alpha>0$ sufficiently small that the reciprocal sum of
primes in $(T^\alpha,T^{1/2}]$ eventually exceeds 210, by
Mertens' theorem. Omit prime divisors of the conductor and
of $\prod_{j=1}^J(r+j)$. This costs
$$
       O_A\big(T^{-\alpha}((\ln T)^2+JB)\big)
                        =O_A(T^{-\alpha/2})
$$
on taking $C>4/\alpha$. Thus the remaining reciprocal sum is
above 200. Fix the residues outside this band, fixing the
character. Every band prime $\ell$ is larger than $2J$ and
can hit each of the $J$ shifts with probability $1/(\ell-1)$,
hitting at most one. Its weight for a specified hit relative
to no hit is $w_\ell=1/(\ell-1-J)$.

Put $J_1=\lfloor(\log_2 T)/4\rfloor$. For any fixed integer
$l>0$, the probability of fewer than $l$ occupied shifts in
$[1,J_1]$ is at most
$$
          O_l(J_1^l)\exp(-200(J_1-l))=O_l(T^{-40})
$$
by allowing at most $l$ shifts to receive all the hits.
The total number of hits is $O_\alpha(\ln T)$ outside probability
$O(T^{-40})$ by the binomial moment bound for independent
indicators of total mean $O_\alpha(J)$. Mark one prime uniformly
at each of the first $l$ occupied early shifts. Remove those
labels, replacing their hits by blanks. When summing over
restorations at these shifts the marking weights depend only
on the counts, not the prime names. Each restored factor is
$$
             w_\ell e(-v_j/\ell),\qquad
 v_j=(tu/2)2^{-j}F_j^{\rm rest},\qquad
       T^{3/4}/(C_3\ln T)\le |v_j|\le2T ,
$$
where the remaining product omits the marked factor. The
lower bound follows from the Mertens product estimate.

For some $\beta\in(0,\alpha/2)$ the sum of each factor over
available labels is $O(T^{-\beta})$. Indeed apply the
[reciprocal prime sum estimate](carry-density.md#2-an-exponential-sum-over-primes)
on dyadic intervals, then partial summation. There
$|v_j|/\ell$ lies between $T^{1/4}/(C_3\ln T)$ and $2T$,
within a fixed polynomial range in the prime scale. The
omitted primes above, the $O_\alpha(\ln T)$ occupied primes
and the replacement of $1/\ell$ by $w_\ell$ cost in total
$O_A(T^{-\alpha/2})$. For distinct restorations use
inclusion-exclusion. A block of $b\ge2$ equal labels costs
$\sum_\ell w_\ell^b\ll_b T^{-\alpha(b-1)}\ll_b T^{-\beta b}$.
Thus a list of $l$ shifts costs $O_l(T^{-\beta l})$ after
summing the remaining record probabilities, of total at most
one. The number of lists is $O_l(J_1^l)$. Taking $\beta l>30$
gives (5) with the claimed saving. The cost of the prime
weights $w_m$ and summing the $O(T)$ frequencies is
$O_w(T^7)$, which proves the second estimate of (4).

## 5. Local probabilities and total variation

The estimates in (4) imply
$$
  \int_{|t|\le T_*}|\widehat\mu_a(t)-\widehat g_{r,w}(t)|\,dt
             =o(1),\qquad T_*=\exp(c_1\sqrt L).
$$
Take $c=c_1/2$. Test the two laws against a fixed smooth
function of $(Y_p-y)/\delta$. By Fourier inversion the
difference of the integrals, divided by $\delta$, is $o(1)$
uniformly in $y$. Indeed on $[-T_*,T_*]$ use the last display.
Outside this interval use bounded total mass and the rapidly
decreasing transform, at cost $O(\delta^{-1}(\delta T_*)^{-3})$.
The model integral divided by $\delta$ is the integral of
the test function times $g_{r,w}(y)$ up to $o(1)$, uniformly
by the derivative bound. Smooth lower and upper approximations
to the indicator of $[0,v)$ give (2), using a finite mesh
of $v$ values for uniformity.

For fixed $w$, sum (2) over the $O(1/\delta)$ bins meeting
the bounded supports. The error in replacing the density by
its value at the left endpoint is $O_w(\delta^2)$ per bin.
This gives the total variation assertion for the smooth weight.
Approximate the uniform density on $[2.4,2.7]$ in $L^1$ by such
weights. For each fixed approximation the corresponding
total variation cost on primes is bounded by the same $L^1$
error up to $o(1)$, uniformly in $a,q$, by Siegel–Walfisz
and partial summation. The prime logarithms can be replaced
by $\ln X$ at relative cost $O(1/L)$. The model costs at
most the $L^1$ error as well. Taking that error arbitrarily
small proves the theorem.

This shows fine interleaving would be necessary under absence
of mixing. It does not establish mixing at width $E/2$ or
a split at the indicated bit.
