# A logarithmic block test on the same two positions

Take $S=\sum_{i\ge1}2^{-i}\varphi(i)$. We use a difference of
two blocks of totients. Each block has $(1+o(1))\log_2 X$ entries.
The starting pair can be chosen **before** doing any of the tests,
including by the [equal incoming totient construction](double-fiber.md).
Only its two signed positions will be used, at every depth.

For an integer $X\to\infty$ put
$$
 \begin{aligned}
 j&=\lceil\log_2 X\rceil,\qquad
 g=(\max(3,\lfloor \sqrt{\log_2 j}\rfloor))!,\\
 L&=g\left\lceil\frac{j+g+6}{g}\right\rceil,\qquad
 M=\frac{2^L-1}{2^g-1},\qquad H=\lfloor0.215X\rfloor .
 \end{aligned}
$$
Here $\log_2 g=O(\sqrt{\log_2 j}\log_2\log_2 j)=o(\log_2 j)$,
so $g=j^{o(1)}$. Also $g\mid L$, $L=j+O(g)$, and $M\ge64X$.
For $e<f$ define the residue test
$$
 C(e,f)=\sum_{i=1}^{L}2^{L-i}\big(\varphi(f+i)-\varphi(e+i)\big),
 \qquad
 \text{hit if}\quad \|C(e,f)/M\|\ge1/8,                      \tag{1}
$$
where $\|\cdot\|$ denotes distance to the nearest integer.

## 1. What would settle the problem

* If $S$ is rational, eventually there are **no hits** for any
  $X\le e<f\le3X$.
* If $S$ is irrational, at unbounded integer scales $X$, **every**
  $2.499X\le e<f\le2.602X$ has a hit at $(e+t,f+t)$ for some
  $0\le t\le H$. The offset can depend on the pair.

Thus a single hit at unbounded scales suffices. Conversely, even if
we preselect one pair in the smaller interval by an arbitrary rule
at every scale, testing all its indicated offsets is an equivalent
criterion. The maximum delay in this implication is linear. A hit
at offset zero alone would be sufficient, and we do not know how
to prove that it recurs.

**Proof.** Write $F_n=\sum_{i\le n}2^{n-i}\varphi(i)$ and
$T_n=2^nS-F_n$, so $0<T_n\le n+2$. With $d=f-e$,
$$
 \begin{aligned}
 C(e,f)&\equiv F_{f+L}-F_{e+L}-(F_f-F_e)\pmod M,\\
 \frac{C(e,f)}M&\equiv w_d2^e S+
       \frac{T_f-T_e-T_{f+L}+T_{e+L}}M\pmod1,\\
 w_d&=(2^g-1)(2^d-1).
 \end{aligned}                                                 \tag{2}
$$
Indeed $2^L\equiv1\bmod M$. For the larger interval in the first
claim the tail correction has magnitude at most
$2(3X+L+2)/M<7/64$. If $S$ is rational, the odd part of its
denominator divides $2^g-1$ eventually because the order of two
modulo that odd part eventually divides the factorial. The power
of two divides $2^e$. Thus (2) proves the first claim.

Now suppose at every large $X$ there is some $e_X<f_X$ in the
smaller interval for which all offsets miss. All shifted endpoints
are in the larger interval. Write $w_X=w_{f_X-e_X}$ at this scale.
By (2),
$$
  \|w_X 2^{e_X+t} S\|<1/8+7/64<1/4\qquad(0\le t\le H).
$$
The signed errors from nearest integers double exactly. Indeed twice
one error minus the next is an integer of absolute value below $3/4$.
Thus we have integers $p_X$ such that
$$
 \left|S-\frac{p_X}{2^{e_X}w_X}\right|
                          <\frac{2^{-e_X-H}}{4w_X}.             \tag{3}
$$
Any two distinct successive fractions are separated by at least
$2^{-\max(e_X,e_{X+1})}/(w_X w_{X+1})$. Divide the first error
in (3) by this separation. The ratio is at most
$$
       \tfrac14\,2^{\max(e_X,e_{X+1})-e_X-H}
                            \,w_{X+1}\le 2^{(-0.009+o(1))X},
$$
since the endpoint variation costs at most $0.103X+O(1)$ bits and
$\log_2 w_{X+1}\le 0.103X+o(X)$. The same estimate holds in reverse.
Hence the fractions stabilize, forcing rationality. This proves
the second claim.

## 2. Keeping the odd pairing

Write $a_i=\varphi(i)/2$ for $i\ge3$ and
$W_K(u)=\sum_{i=1}^K2^{K-i}a_{u+i}$. For
$X\le K\le1.03X$, $u=e-K$, $v=f-K$, the two positions are legal
through depth $K+H+L$ for the smaller endpoint interval. Indeed
$e-2K\ge0.439X>H+L+3$ and $f\le 3K+2$.
Let $Y_K=2(W_K(v)-W_K(u))$. Then
$$
 C(e+t,f+t)=Y_{K+t+L}-2^L Y_{K+t}
            \equiv Y_{K+t+L}-Y_{K+t}\pmod M .
$$
Consequently the test uses two depths with coefficients $+1,-1$
at each, after converting half-totients to full totients. Any
odd pairing $a_u-a_v$ persists automatically. In particular we
can use the [prime translate sieve](pair-split.md#4-obtaining-the-odd-pairing)
to get $\gg X/\ln X$ such choices of $K$ for each fixed pair.

In [the two-neighbor proof](double-fiber-count.md#2-four-sets-of-products-and-one-free-interval)
the constructed centers satisfy $2.5X<n+1\le2.5(1.01)^4X$.
Thus either choice of the split, at $n-2$ or $n$, lies in the
smaller interval for large $X$. We may restrict the
[common depths](fiber-depths.md) to starts in $[X,1.02X]$
so even the delayed choice is at most $1.03X$. At the initial
depths $K,K+1$ we still have exact doubling and consecutive
midpoint levels. The test can then be run at later depths without
changing either position. The theorem does not require the
incoming totients to agree at the later offset.

## 3. Short misses

Equation (2) gives a quantitative necessary condition for a run
of misses of length $h+1$. If all the endpoints remain in the
larger interval, then
$$
        \|(2^g-1)(T_f-T_e)\| < 2^{-h}/4 .                       \tag{4}
$$
Indeed $T_f-T_e\equiv 2^e(2^d-1)S\bmod1$, so the doubling argument
applies directly. This suggests looking at fractions with denominator
$2^g-1$ for the **actual tail difference** in the equal-neighbor family.
For the converse direction, $\|w_d 2^e S\|<2^{-h}/64$ already
forces all these misses by (2).

The [experiment](experiments/adjacent/short_blocks.md) uses both
sides of the earlier equal-neighbor scan. All but four of the
45,775 pairs with certified odd pairing hit at least once in the
first 13 offsets. These are highly dependent tests by (2).
The factorial is still $6$ on the entire finite range.

## 4. Testing a growing set of small orders

There is a version avoiding the factorial. Choose any positive
integer function $G(X)\to\infty$ with $G(X)=o(\log X)$.
Use **all** $1\le g\le G(X)$ separately in the definitions of
$L$ and $M$. Each block still has length $(1+o(1))\log_2 X$.
Then the following is equivalent to irrationality.

At unbounded scales, for every pair in the smaller interval
and every $g$ in that range there is a hit with $0\le t\le H$.
Here $t$ may depend on $g$ as well as the pair.

Indeed, under rationality let $q$ be the odd part of the
denominator. The fixed order of two modulo $q$ is eventually
included (take $g=1$ for $q=1$), so for this $g$ there can be
no hits. In the converse proof we can choose a possibly different
failing $g_X$ along with $e_X,f_X$ at each scale. The error
comparison uses only $\log_2 w_X\le0.103X+o(X)$ and is unchanged.
The same reasoning allows any finite sets of $g$ at each scale,
provided their maxima are $o(\log X)$ and eventually each set
contains a multiple of each given fixed order.

In particular, unbounded scales with one chosen pair and a hit
for each $g$ would suffice. In a numerical check one may impose
a common offset for several choices of $g$. The necessity proof
here permits separate offsets.
