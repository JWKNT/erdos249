# A bounded number of individually strict pairs

We can keep the number of two-position summands in
[the strict test](chen-sums.md) bounded, at the expense of a
weaker error estimate. We prove a high moment estimate for
a sieve upper bound on the distribution of the first increments.
This permits sums over a fixed number of edges. As before the
unresolved part is visibility of the **combined** return.

## 1. Statement

Use $L=\ln X$, $B=\ln L$, $D=\lfloor .9X\rfloor$,
$R_0=\lfloor2B-B^{4/5}\rfloor$ and the same $P,A,W,T$ as
in [the previous test](chen-sums.md#1-result). Put
$$
                  M=2^{\lceil\log_2(XL^{1.2})\rceil}.
$$
There are absolute constants $C<\infty$ and $\lambda>0$ such
that at every sufficiently large scale we have a nonempty
signed sum $y$ of at most $C$ disjoint edges $e=[n]-[v]$
with $2.4X\le v<n\le2.7X$ satisfying
$$
 \begin{gathered}
   W(e)=0,\quad R_0<m(e)\le D,\quad
           1+v_2(A(e))<R_0-B/3,\quad
        X/L^{1+\lambda}<|T(e)|\le X/L^\lambda,\\
   W(y)=0,\qquad M\mid P(y),\qquad 0<|A(y)|\ll X .
 \end{gathered}                                                    \tag{1}
$$
All coefficients have magnitude one. Each edge has the strict
three-level pattern. For the sum the full levels are
$$
       m,\quad 1+v_2(A(y)),\quad m+2,\qquad m=1+v_2(P(y)),
$$
with a drop of at least $1.2\log_2 L-O(1)$, and equal normalized
endpoint errors of magnitude $O(L^{-1.2-\lambda})$. At any
designated site the current half-totient is odd and all others
even at $\gg X/L$ legal depths, by the
[translated-prime sieve](pair-split.md#4-obtaining-the-odd-pairing).
Thus the full sum and the individual edge at that site have
odd pairing together. The same positions work at the three
depths $K,K+1,K+2$.

As in the previous test, $m\le D$ in (1) at unbounded scales
is equivalent to irrationality of $S=\sum_{n\ge1}\varphi(n)2^{-n}$.
One can take the same unbounded scales for all choices in (1)
in the irrational case. This conclusion uses only the
[visibility determinant and the rational obstruction](chen-sums.md#1-result).
The support constant below is very large. We do not prove that
one edge suffices.

## 2. The two samples and the majorants

Keep the notation and construction of
[Sections 3–4 of the growing-support proof](chen-sums.md#3-two-supplies-with-coprime-odd-factors),
including $\epsilon=10^{-4}$, $s=\lfloor B/8\rfloor$ and the two
values of $G=2^s G_o$ with coprime odd parts. For the edge
selection replace $U$ by $L^\lambda$, with $\lambda$ any fixed
number in $(0,1)$. The same Cauchy–Schwarz lower bound and
window estimates apply. In each sample there are
$\gg E_0/L^\lambda$ edges satisfying the first line of (1),
with incidence probability at any one site $O(X^{-.2})$
under uniform choice. Here $E_0=XG\mathfrak P^2/L^4$ has its
own value for each sample. The lines retained have
$\ell\ne\ell'$, $D_0\ne0$ and all the properties of Section 4
there. Each edge is given its orientation $n>v$.

The notation on one line is
$$
 \begin{aligned}
       D_e&=2A(e)/G=D_*+zE_*/g,\\
       E_*&=a t(t'-1)-b t'(t-1),\quad
                a=U_0V'_0,\quad b=U'_0V_0,\\
       V&=Xg/(GHH'),\qquad |E_*|\gg L^{-2\epsilon}HH'.
 \end{aligned}
$$
Here $z$ ranges over an interval of length $O(V)$ and $V\ge X^\delta$.
The integer $D_*$ is the value at parameter zero. The
reciprocal sum estimate used in (4)–(5) there gives
$$
                 \sum_{\rm lines}V\ll E_0 L^4 B^{O(1)}.       \tag{2}
$$
Indeed $g$ sums with weights $1/(tt')$ to $B^{O(1)}$
at each pair of earlier tuples. This estimate counts entire
lines before sifting their four prime forms.

On each line replace all restrictions by the nonnegative
[upper sieve for the four forms](chen-collision.md#2-the-one-dimensional-sieve),
on the original parameter interval. Sum the resulting measures
on $A=(G/2)D_e$, dividing by $E_0$, and call the result $\nu$,
with subscripts 1 and 2 for the two samples. This dominates
the uniform probability measure $\mu$ on the selected edge
increments in the sense
$$
                      \mu\le O(L^\lambda)\nu.
$$
In particular repetitions of an increment are counted with
their multiplicities. We will prove for some fixed integer $k_0$
$$
 \int_0^1|\widehat\nu_1(\alpha)\widehat\nu_2(\alpha)|^{2k_0}
                                     d\alpha\ll L^{.14}/X,     \tag{3}
$$
using the Fourier transform with kernel $\exp(2\pi i\alpha A)$.
All constants in (2)–(3), including $k_0$, can be fixed before
$\lambda$. The upper bounds use no tail restriction.

## 3. Fourier estimate on one line

Fix $0<\gamma<\delta/20$. Use the product of even Bonferroni
truncations in the cited upper sieve, with cutoff $X^\sigma$
for a sufficiently small fixed $\sigma>0$. Take $\sigma$ small
enough that all moduli and the total number of terms, counting
classes separately, are $\le X^{\gamma/4}$. The four actual
prime values exceed the cutoff. The independent mean is
$\ll L^{-4+o(1)}$ uniformly. Indeed omit primes through eight
and divisors of the slope and determinant product as in the
cited proof. Write the resulting weight as $w(z)$.

For $\theta=\alpha (G/2)E_*/g$ use a reduced Dirichlet approximation
$$
 \theta=c/d+\zeta,\qquad d\le V/X^\gamma,\qquad
                  |\zeta|\le 2X^\gamma/(Vd).
$$
We claim
$$
 \left|\sum_z w(z)e^{2\pi i\theta z}\right|
 \ll V L^{-4+o(1)}
           \frac{d^{-1/2}}{1+V|\zeta|}+O(VX^{-\gamma/2}).      \tag{4}
$$
For a term on a progression of modulus $l$ not divisible by
$d$, $\|l\theta\|\ge1/(2d)$ since $l\le X^{\gamma/4}$.
The geometric sum costs $O(d)$ and summing these terms fits
the error. When $d\mid l$ the rational phase is constant on
the class. The sum of $\exp(2\pi i\zeta z)$ there is
$1/l$ times the common integral over the interval, up to
$O(1+V|\zeta|)$ by summation against the bounded discrepancy
of the progression. The total error is $O(X^{5\gamma/4})$,
again sufficient. The integral has magnitude
$O(V/(1+V|\zeta|))$.

It remains to bound the signed coefficient of this integral.
It is zero unless $d$ is squarefree and composed of sieved
primes. For every $p\mid d$ prescribe one of the four hit
residues. The rational phase depends only on these prescriptions.
In any band meeting $d$ the prescribed primes consume that
many places of the truncation degree, with coefficient zero
if the degree is exceeded. The remaining signed sum in that
band is bounded in absolute value by
$\prod_{p\text{ in band}}(1+4/p)=O(1)$, while its original
independent mean was bounded below by an absolute positive
constant. Bands not meeting $d$ keep their original means
exactly. Multiplying the prescribed factors $4/p$ gives an
upper bound $L^{-4+o(1)} C_1^{\omega(d)}/d$ for an absolute
$C_1$. Since $C_1^{\omega(d)}\ll d^{1/2}$ this proves (4).
In particular (2) gives $\|\nu\|_1\le L^{o(1)}$.

## 4. A uniform divisor average

We need a power saving in the denominator on averaging the
steps. Let $\mathbb E_*$ denote the sum over the two tuples
prior to $t,t'$, using the weights $1/(cdZ_*c'd'Z_*')$
divided by $\mathfrak P^2$, as in
[the gcd exclusion](chen-sums.md#small-denominators).
Here $d$ in the weight denotes the original multiplier. The
total mass is $O(1)$. For every positive integer $q$ we have
$$
                 \mathbb E_* (q,a)^{1/2}
                              \ll L^\epsilon q^{.01}.          \tag{5}
$$
We include details to allow denominators as large as a small
fixed power of $X$.

In $a=Cu c'b'$ remove $\ell$ and $\ell'-1$ at a cost
$O(L^\epsilon)$ after taking the square root. Also drop the
bounded powers of two coming from $d$ and the slots specified
to have a fixed two-part. For the remaining product $a_*$,
$$
             \mathbb E_* \mathbf1_{m\mid a_*}\ll m^{-.9}.
$$
To see this, first condition on the allocations to the
multiplier slots, before the bounded-cost coprimality deletions,
and drop auxiliary restrictions for upper bounds. Each of the
$O(s)$ ordinary slots in $a_*$ contributes either its prime or
its rough residual, just one of the two. These variables are
independent under the reciprocal choice given the allocations.
For a nonunit divisor $l$ assigned to a residual all its prime
factors exceed $L^{100}$. The reciprocal probability is
$O(BL/l)$ by summing $1/(1+2u_i l h)$ over positive $h$
and dividing by the slot mass. For an assigned divisor of
a slot prime it is at most $O(B e^{6s}/l)$, since it must
be the prime itself. These bounds are $\le l^{-.97}$
eventually. For any given part $m_1$ of $m$ assigned to
the ordinary slots, there are at most
$(O(s))^{\Omega(m_1)}\le m_1^{.01}$ ways of assigning its
prime factors with multiplicity, since they all exceed $L^{100}$.

There are only a bounded number of other slots, contributing
$z_h$ or $z_h'-1$. The total reciprocal cost of $l$ dividing
one such slot is $O(l^{-.98})$. For $z_h'-1$ use
Brun–Titchmarsh when $l\le X^{\epsilon_h/3}$, costing
$O(1/\varphi(l))$, and the integer harmonic sum $O(L/l)$
otherwise. For $z_h$ itself use $1/l$ if $l>1$. The number
of assignments to these slots and the single part $m_1$ is
$O(m^{.01})$ by the fixed-order divisor bound. This proves
the displayed estimate, including the case of multiple prime
powers split over several slots. Finally sum
$l^{1/2}\mathbf1_{l\mid a_*}$ over $l\mid q$ and use
$\tau(q)\ll q^{.01}$ to obtain (5).

## 5. From individual progressions to the whole sample

Choose a sufficiently small fixed $\rho>0$ depending only on
the earlier exponents. For every $L^{.01}\le R\le X^\rho$
we claim that
$$
            |\widehat\nu(\alpha)|\ll L^{o(1)} R^{-1/300}       \tag{6}
$$
except within $O(L^{2\epsilon} R^{1/32}/X)$ of rationals
with denominator dividing $qG/2$ for some $1\le q\le R$.

By (2) and (4) we need only estimate the weight of lines
with $d\le R^{1/64}$ and $V|\zeta|\le R^{1/64}$.
Indeed the other lines save at least $R^{-1/128}$ in the
main term of (4). For the remaining lines
$$
        \|h\beta E_*\|\ll R^{1/32}GHH'/X,\qquad
             h=d\le R^{1/64},\quad \beta=\alpha G/2.
$$
Use the reduced approximation $b_*/q_*$ to $\beta$ in
[the resonant step proof](chen-sums.md#6-how-often-a-line-can-have-a-resonant-step).
For $q_*\ge T_{\min}^{.1}$ the same dyadic box count saves
a fixed power of $X$ even after summing over $h$. Explicitly
replace $L^\epsilon$ by $R^{1/32}$ in the thickness there.
The count of integers $z$ in that proof is
$O((1+Yh/q_*)(1+q_*\rho_*))$, with
$\rho_*\ll R^{1/32}Y(G/X+1/(q_*X^{1-\delta/2}))$.
Relative to the former bound this and the sum over $h$
cost at most $O(R^{1/8})$. Choose $\rho$ so small that
$X^\rho\le T_{\min}^{.001}$ for both types. The fixed power
saving absorbs $g$, divisor losses and the dyadic boxes as
before, and is stronger than (6).

For $q_*<T_{\min}^{.1}$ we again obtain $q_*\mid hE_*$
and $|\beta-b_*/q_*|\ll R^{1/32}L^{2\epsilon}G/X$.
Indeed the error after multiplying by $q_*$ remains $o(1)$,
and the slope lower bound is unchanged. Thus if $q_*\le R$
we have the claimed rational approximation to $\alpha$.

Otherwise fix $h$ and set $Q_*=q_* /(q_*,h)>R^{63/64}$.
The [small denominator count](chen-sums.md#small-denominators)
before discarding large gcds gives, for each pair of earlier tuples,
$$
  \sum_{t,t':\,Q_*\mid E_*}\frac{g}{tt'}
      \ll B^{O(1)}\tau(Q_*)\frac{(Q_*,a,b)}{Q_*}.
$$
Here the sum is over contributing lines with $D_0\ne0$.
This uses only the class counts modulo $mQ_*$ for
$m=g/4\mid |D_0|$, still inside the stated modulus range.
Bound the gcd ratio by $((Q_*,a)/Q_*)^{1/2}$ and use (5).
Since $\tau(Q_*)\ll Q_*^{.01}$ the average is at most
$B^{O(1)} L^\epsilon Q_*^{-.48}$. Summing over $h$ costs
$R^{1/64}$, and $L^\epsilon\le R^{.01}$. By (2) and the
zero-frequency bound in (4) this is more than sufficient
for (6).

## 6. A fixed moment and distinct sites

Let $\mathcal A(R)$ be the intersection of the two exceptional
sets of arcs in Section 5. Each pair of intersecting arcs
has the same rational center modulo one. Indeed the product
of the two denominators is $\le X^{2\rho+o(1)}$ and the radii
are $O(X^{-1+\rho/32+o(1)})$. As in
[the two-sample intersection](chen-sums.md#7-intersecting-the-two-frequency-sets),
the total number of centers is $O(2^s R^4)$. Consequently
$$
             |\mathcal A(R)|\ll X^{-1} L^{(\ln 2)/8+2\epsilon}
                                      R^{4+1/32}.               \tag{7}
$$
At $R=L^{.01}$ the exponent of $L$ on the right is less than
$.128$. On this set use $\|\nu_i\|_1\le L^{o(1)}$. Double
$R$ up to $X^\rho$, using (7) at the upper endpoint of each
band and (6) at its lower endpoint for at least one factor.
On the final complement use (6) at $X^\rho$. For instance
$k_0=\lceil1000/\rho\rceil$ suffices to make the band sum
convergent and the last term $o(X^{-1})$. This proves (3).

Take $k=k_0+40$ and $\lambda=1/(1000k)$. For each sample
independently draw $N=\lceil X^{.05}\rceil$ edges with
replacement. With probability $1-o(1)$ the entire collection
is site-disjoint by the incidence bound. From each sample
choose a uniform $k$-subset of its slots, and sum the increments
over the resulting $2k$ edges. We claim the expected conditional
collision probability of this integer sum is $O(L^{.15}/X)$.

Indeed compare two independent choices of the subsets, with
the same underlying draws. The probability of more than 40
common slots in either sample is $O_k(N^{-41})=o(X^{-1})$.
Otherwise the comparison after cancellation uses at least $k_0$
unmatched slots on each side from each sample. Conditional on
the **index sets only**, all those increments are independent.
Fix every term beyond $k_0$ on each side from each sample.
For any fixed desired difference the remaining probability
is bounded by the corresponding coefficient for the nonnegative
majorants times $O_k(L^{4k_0\lambda})$. Fourier inversion and
(3) bound this by $O(L^{.144}/X)$. This proves the claim.

Choose site-disjoint draws with conditional collision probability
$O(L^{.15}/X)$ by Markov's inequality. Their sums therefore
give $\gg X/L^{.15}$ different integers, while the prefixes give
at most
$$
        M/2^{R_0}=X L^{1.2-2\ln2+o(1)}=o(X/L^{.15})
$$
values modulo $M$. Two choices give the same prefix and
different increments. Their difference, after cancellation,
is (1) with at most $4k$ edges. This completes the proof.
