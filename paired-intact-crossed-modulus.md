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
constant rotation of its actual unit. The rotation may
be chosen separately for each of the four readings.
The original reference depends on depth, which still
permits cancellation in the signed comparison.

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
