# A single block can detect two orders at once

Keep the [two signed positions](short-block-pairs.md#2-keeping-the-odd-pairing)
fixed. For each offset compute just **one integer** from two blocks
of equal length. Reduce it using three nested odd moduli.
We prove a finite implication from one hit to two simultaneous hits.
The implication does not require any hypothesis on $S$.

## 1. The test

Let $X\ge1$ be an integer, $j=\lceil\log_2 X\rceil$, $g\ge1$ an
integer and
$$
 L=4g\left\lceil\frac{j+4g+10}{4g}\right\rceil,\qquad
 M_k=\frac{2^L-1}{2^k-1}\quad (k=g,2g,4g).
$$
Then $M_{4g}\mid M_{2g}\mid M_g$ and $M_{4g}\ge1024X$.
For integers $e<f$ use
$$
 C_t=\sum_{i=1}^L2^{L-i}
       \big(\varphi(f+t+i)-\varphi(e+t+i)\big).
$$
Write $R_k(t)$ for the test $\|C_t/M_k\|\ge1/8$, with distance
to the nearest integer. Call $t$ a joint hit if
$$
           R_{2g}(t)\quad\text{and}\quad
                \big(R_g(t)\ \text{or}\ R_{4g}(t)\big).           \tag{1}
$$
Both tests thus use the same $t$, positions and depth change $L$.
Here the word order refers to the parameter $k$ in $2^k-1$,
as in [the finite scan](experiments/adjacent/short_blocks.md#four-choices-of-the-order-parameter).

**Finite implication.** Suppose $X\ge10$, $X\le e<f$ and
$f+t+2g+2+L\le3X$ with $t\ge0$. Whenever $R_{2g}(t)$ holds,
there is a joint hit at one of the offsets
$$
        t+i+b,\qquad 0\le i\le2,\qquad b\in\{0,1,g,2g\}.          \tag{2}
$$
In particular a solitary middle hit cannot stay isolated from
both its neighboring tests for more than $2g+2$ steps.

## 2. Proof by four comparisons

Put $S=\sum_{n\ge1}2^{-n}\varphi(n)$, $D=(2^f-2^e)S$, and
on the circle put
$$
 x_t=2^t(2^g-1)D,\qquad y_t=2^t(2^{2g}-1)D,\qquad
 z_t=2^t(2^{4g}-1)D.
$$
Each doubles in one step and
$$
              y_t=x_t+x_{t+g},\qquad z_t=y_t+y_{t+2g}.          \tag{3}
$$
By [the block identity](short-block-pairs.md#1-what-would-settle-the-problem),
the three tested fractions are within $7/1024$ of these points
respectively. Indeed each of the two tail differences has magnitude
at most $3X+2$. Set $\delta=1/8+7/1024<2/15$. A norm at least
$\delta$ guarantees the corresponding test, while a middle hit
guarantees $\|y_t\|\ge1/8-7/1024>1/12$. Within $i\in\{0,1,2\}$
steps the latter yields $\|y_{t+i}\|\ge1/3$, since doubling maps
$[1/6,1/3]$ in distance into $[1/3,1/2]$.

Write $s=t+i$. Suppose there is no joint hit at
$s,s+1,s+g,s+2g$. At $s$ we must have both
$\|x_s\|<\delta$ and $\|z_s\|<\delta$. We claim
$\|x_{s+g}\|>2\delta$.

* If $\|y_s\|>3\delta$, this follows directly from (3).
* Otherwise $\|y_{s+1}\|=1-2\|y_s\|\ge1-6\delta>\delta$.
  Thus $\|x_{s+1}\|<\delta$. Since $\|x_s\|<1/4$ we obtain
  $\|x_s\|<\delta/2$. Now (3) gives
  $\|x_{s+g}\|>1/3-\delta/2>2\delta$.

Consequently $\|y_{s+g}\|<\delta$. A second use of (3) gives
$$
 \|x_{s+2g}\|\ge\|x_{s+g}\|-\|y_{s+g}\|>\delta,\qquad
 \|y_{s+2g}\|\ge\|y_s\|-\|z_s\|>\delta.
$$
This is a joint hit at $s+2g$, proving (2).

## 3. Equivalence and the initial two-position split

Choose $g=(\max(3,\lfloor\sqrt{\log_2 j}\rfloor))!$ so that
$L=(1+o(1))\log_2 X$. As before, if $S$ is rational all three
tests eventually fail everywhere in the range of Section 1.

If $S$ is irrational, at unbounded scales **every**
$2.499X\le e<f\le2.602X$ has a joint hit at some
$0\le t\le\lfloor0.215X\rfloor$. Indeed apply the
[successive fraction argument](short-block-pairs.md#1-what-would-settle-the-problem)
to $R_{2g}$ up to $H'=\lfloor0.215X\rfloor-2g-2$.
Its multiplier is $(2^{2g}-1)(2^{f-e}-1)$, whose logarithm
to base two is still at most $0.103X+o(X)$. The endpoint
variation is unchanged and $H'/X\to0.215$, so both comparison
errors still tend to zero relative to the separation. Apply
(2) to the resulting middle hit. For a growing finite set of
parameters $g$ with maximum $o(\log X)$ the same necessity
argument applies to all of them on the same scales, allowing
the offset to vary.

We may therefore preselect the
[equal incoming totient pairs](fiber-depths.md), retaining their
initial split, exact doubling and odd pairing. For positions
$u=e-K,v=f-K$ the very same two coefficients $+1,-1$ give
the tested difference of sums at $K+t+L$ and $K+t$ after
converting half-totients to full totients and reducing modulo
either modulus. The initial equality of incoming totients
need not recur at the testing offset. We still need a proof
that any of these arithmetic hits occur at unbounded scales.

In the [finite check](experiments/adjacent/paired_orders.md),
69,819 isolated middle hits required looking at later offsets.
All had a joint hit at one of the offsets in (2). For the reason
to allow a choice of neighboring tests, see the
[avoidance examples](joint-avoidance.md#4-moving-factorial-orders-at-one-fixed-gap).
