# A sharp slope for doubling and the crossed first harmonics

Use [Crossed Steps §§1,7](paired-intact-crossed-steps.md) at
the original frequency, with the same four finite readings,
gap, step prime, cofactor and selected intervals of depths.
For either choice of cutoffs,
$$
       \boxed{\displaystyle
          \min_{s,y}|\langle F_{s,y}\rangle|<.79081}            \tag{1}
$$
with probability $1-o(1)$ in the prime $d$. At the remote
cutoffs the four individual omissions have means
$\rho+o(1)$ with $\rho=.83498887\ldots$, so some
reading has a gap above $.04417$ even after an arbitrary
constant rotation of its actual unit. Averaging the four
absolute values also gives strict separation, even with
certain independent depth-dependent rotations in §4.
The original reference still permits cancellation in
the signed comparison.

## 1. A sharp slope bound

Let $\nu$ be a probability on the circle of turns invariant
under doubling and put $\mu=\int e(x)\,d\nu(x)$ with
$e(x)=\exp(2\pi\mathrm i x)$. Then
$$
     |\Im\mu|\le c(1-\Re\mu),\qquad
     c=\frac{\sum_{j\ge1}\sin(2\pi/2^j)}
                  {\sum_{j\ge1}(1-\cos(2\pi/2^j))}
                    =.73087065\ldots .                         \tag{2}
$$
The constant is optimal. In fact the uniform probability
on the orbit of $1/(2^n-1)$ gives ratios tending to $c$.
Its $n$ points are $2^{-j}/(1-2^{-n})$ for $1\le j\le n$.
Sum both functions there and pass to the limit using the
summable majorant $O(2^{-j})$.

We give verification details for the numerical bounds.
With $S,D$ the numerator and denominator in (2),
$$
  2.4810499193<S<2.4810499194,\qquad
  3.3946498021<D<3.3946498022 .
$$
For example, sum through $j=42$ with
$3.14159265358979<\pi<3.14159265358980$ and the Taylor
polynomials through degree 32, with errors at most
$\pi^{33}/33!$ per term. The remaining absolute errors
are at most $2\pi\,2^{-42}$ each. We only need $0<c<.73088$.

Put
$$
  h(x)=\sin(2\pi x)-c(1-\cos(2\pi x)),\qquad
  P(t)=\sum_{j\ge1}h(t/2^j)\quad(0\le t\le2).
$$
We have $P(0)=P(1)=P(2)=0$ and $P(2x)=P(x)+h(x)$
for $0\le x\le1$. The key claim is
$$
                          P(t+1)\le P(t)\qquad(0\le t\le1).
$$

In this difference separate the term $j=1$, giving
$$
    P(t+1)-P(t)=-2\sin(\pi t)-2c\cos(\pi t)+R(t).
$$
Thus $R(0)=2c$, $R(1)=-2c$ and, by termwise
differentiation and the sine difference formula,
$$
  \frac12\|R''\|_\infty
     \le\sqrt{1+c^2}\sum_{j\ge2}(2\pi/2^j)^2\sin(\pi/2^j)
     \le\sqrt{1+c^2}\,\frac{\pi^2}{3\sqrt2}<2.9.
$$
Linear interpolation bounds $R(t)$ above by
$2c(1-2t)+2.9t(1-t)$. Also
$\sin(\pi t)\ge\pi t(1-t)$ by symmetry and the cubic
Taylor lower bound on the first half. We have
$\cos(\pi t)\ge1-2t-2t(1-t)$, since
$1+\cos(\pi t)=2\sin^2(\pi(1-t)/2)\ge2(1-t)^2$.
The claim follows from $2\pi-4c>2.9$.

Extend $P|_{[0,1]}$ periodically as $\widetilde P$.
Then $h(x)\le\widetilde P(2x)-\widetilde P(x)$.
Integration and reflection prove (2).

## 2. The crossed comparison

On the intervals of Crossed Steps, take any joint limit
of the four readings along a sequence on which the
conclusions of its §§6–7 hold with vanishing errors.
The limiting law of each unit is invariant under squaring
by the one-step estimate there and the negligible endpoints.
Write $\mu$ for the mean with smallest real part
$x\le341/441$. By (2) and the last inequality of Crossed
Steps §7,
$$
      |\mu|^2\le
          \min\{x^2+.73088^2(1-x)^2,\,1/(3-2x)\}.
$$
For $x\le .7$ the second bound is at most $.625$.
For $x\ge .7$ the first increases and at $341/441$
is less than $.79081^2$. This proves (1) by compactness,
since the errors tend to zero in probability.

## 3. The average of all four absolute harmonics

The sharp slope also gives, with the same conventions as in (1),
$$
    \boxed{\displaystyle
       \frac14\sum_{s,y}|\langle F_{s,y}\rangle|
                      \le .83375+o(1)<\rho .}                  \tag{3}
$$
Thus the comparison survives averaging the readings
even with unrelated arbitrary rotations constant on
each window. We use either original cutoff as in
Crossed Steps, with all fixed-step uniformity there.

It suffices to show $4^{-1}\sum_i|\mathbb E U_i|\le.83375$
for four simultaneously squaring-invariant units with
Haar product. Apply this to each limit law after
conjugating two entries according to $\mathcal Q$
in Crossed Steps (2).
Write $D(U)=1-\Re U$, $\mu_i=\mathbb E U_i$,
$x_i=1-|\mu_i|$ in decreasing order, and
$d_i=1-\Re\mu_i$. Put
$$
   C=1.05,\qquad A=1+.73088^2,\qquad
   g(x)=\frac{1-\sqrt{A(1-x)^2-(A-1)}}A .
$$
For each $0\le x_i\le.38$ we have $d_i\le g(x_i)$.
Indeed
$$
    (1-x_i)^2\le 1-2d_i+A d_i^2,\qquad
    d_i\le \tfrac12\big((1-x_i)^{-2}-1\big)
$$
by the sharp slope and the variance bound. The
second upper bound is $<.801$ here whereas the
larger root of the quadratic is $>.805$, both
by evaluating at $.38$. The smaller root $g$ is
increasing and convex on $[0,.38]$, with $g(0)=0$
and $g(.38)<.499$. In particular $g(x)\le1.32x$.

Suppose $\sum_i x_i\le.665$. The improved pair
inequality of Crossed Steps §7 gives
$\mathbb E D(UV)\le C(\mathbb E D(U)+\mathbb E D(V))$,
using conjugation. Applied twice, since the full
product is Haar, this forces
$\sum d_i\ge C^{-2}>.907$. Thus $x_1>.38$.
Write $s=.665-x_1\in[0,.285]$ and
$V=U_2U_3U_4$. Pairing the last two first gives
$$
 \begin{aligned}
  \mathbb E D(V)
    &\le C g(x_2)+C^2(g(x_3)+g(x_4))\\
    &\le H(s)=\max\{ C g(s),(C+C^2)g(s/2),(C+2C^2)g(s/3)\}.
 \end{aligned}
$$
Indeed the ordered nonnegative triples with sum
at most $s$ form the simplex with vertices zero
and the equal allocations to the first one, two or
three coordinates. Apply convexity.
Now $H$ is convex with $H(0)=0$, $H(.285)<.343$
by $g(.285)<.326$, $g(.1425)<.150$ and $g(.095)<.098$.
Taking a constant unit $\lambda$ rotating $\mu_1$
to a nonnegative real, we obtain
$$
  1.335+s-H(s)
   \le|\mu_1|+\Re\mathbb E V
   \le\mathbb E|\lambda U_1+\overline V|
   =4/\pi.
$$
This is impossible since the left hand side is
concave in $s$ with both endpoint values above
$1.277$. This proves (3).

## 4. Independent depth-dependent rotations

List the four readings as $F_i(j)$ in the order of
Crossed Steps §1. The rotations in (3) can vary with
depth. Allow unit factors $P_i(j),B_i(j)$ selected
after observing the entire experiment. Assume
$$
 \begin{aligned}
   |J|^{-1}\sum_{j,j-1\in J}
       |P_i(j-1)-P_i(j)|&=o(1),\\
   |J|^{-1}\sum_{j,j-1\in J}
       |B_i(j-1)-B_i(j)^2|&=o(1),\\
   \left\langle|\mathcal Q(B)-1|\right\rangle&=o(1),
       \qquad \mathcal Q(B)=\frac{B_2/B_1}{B_4/B_3}.
 \end{aligned}                                                 \tag{4}
$$
All errors here and in the conclusion are in probability
over $d$. Then
$$
     \boxed{\displaystyle
        \frac14\sum_{i=1}^4
             |\langle P_i B_i F_i\rangle|\le .83375+o(1).}      \tag{5}
$$
For example each $P_i$ may use an arbitrary constant
on each of $o(|J|)$ consecutive blocks with data-dependent
endpoints. Each pair of readings may independently have
a common doubling factor, taking $B_1=B_2$ and $B_3=B_4$.
Either family of rotations may be omitted by taking it
identically one.


For a proof consider any limiting joint empirical law
of $P_i$ and $B_i F_i$ along a sequence with the indicated
errors tending to zero. By (4) and Crossed Steps §6
the law is invariant under fixing all the $P_i$ and
simultaneously squaring the four other units. Conjugate
the first and fourth of the latter units so their product
$Z$ has Haar law by Crossed Steps (2) and (4) here.

Conditioned on $P=(P_1,P_2,P_3,P_4)$, the four units
are still jointly invariant under squaring, and their
product still has Haar law, almost surely. Indeed
invariance passes to the conditional laws by testing
against arbitrary bounded functions of $P$ and a
countable dense family of continuous functions of
the other four coordinates. For the second assertion,
for each integer $k\ne0$ and bounded $f$ we have
$$
   \mathbb E f(P)Z^k
       =\mathbb E f(P)\frac1b\sum_{j=0}^{b-1} Z^{2^j k}.
$$
The last average of powers has $L^2$ norm $b^{-1/2}$
by orthogonality. Let $b\to\infty$. All conditional
nonconstant Fourier coefficients thus vanish.
Apply §3 conditionally and use the triangle inequality
after multiplying the four means by their respective
unit factors. This proves (5) on every such limit,
hence in probability by compactness as in §2.

For the original reference subtraction, the four
reference factors themselves can have an oscillating
quotient. In particular (4) gives no automatic way to
use those references as the $B_i$.
