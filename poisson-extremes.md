# A minimum with a linear penalty in the compound Poisson model

Let $L\to\infty$. Independently for each integer $i$, let $Z_i$
be a sum of a Poisson($L$) number of independent positive weights
with $\Pr(w=j)=2^{-j}$ for $j\ge1$. All logarithms are natural. Put
$$
 \sigma=\sqrt{6L},\qquad b=\frac{\sigma}{\sqrt{\ln L}},\qquad
 a=2L-b\left(\ln L-\ln\ln L+\frac12\ln(3/\pi)\right).
$$
The mean and variance of $Z_i$ are $2L$ and $\sigma^2$. Define
$$
 Y_s=Z_{-s}+s\quad(0\le s\le\lfloor3L\rfloor),\qquad
 M=\min_s Y_s .
$$
Let $G$ be the second smallest $Y_s$ minus the smallest, counting
multiplicities, and $S$ the least minimizing index.

**Theorem.** For fixed $h,r,t\ge0$ and $u\in\mathbb R$,
$$
 \Pr\left(
    G>hb,\ S\ge rb,\quad
    Z_i>M+ub\quad(1\le i\le\lfloor tb\rfloor)
 \right)
 \longrightarrow
 \frac{e^{-r}}{e^h+t e^u}.
 \tag{1}
$$
In particular $G/b$ tends in distribution to a mean-one exponential
variable. The minimum is unique with probability tending to one,
and $G>d_L$ with probability tending to one for **every**
deterministic $0\le d_L=o(b)$. Also,
$$
 \Pr\left(Z_i>M\quad(1\le i\le\lfloor tb\rfloor)\right)
 \longrightarrow\frac1{1+t}
 \tag{2}
$$
uniformly for $t\ge0$. These conclusions persist under perturbations
of size $o(b)$ in all entries, even chosen after observing the
entire array. The precise stability statement is in Section 3.

## 1. A single exponential tilt

Write $p(k)=\Pr(Z_0=k)$ and $F(k)=\Pr(Z_0\le k)$ for integer $k$.
With $x_k=(k-a)/b$, uniformly on every fixed compact range of $x_k$,
$$
 p(k)=(1+o(1))b^{-2}e^{x_k},\qquad
 F(k)=(1+o(1))b^{-1}e^{x_k}.
 \tag{3}
$$
For all integers $k$ the corresponding upper bounds hold with an
absolute constant in place of $1+o(1)$.

Indeed, the cumulant generating function for real $z<\ln2$ is
$$
 K(z)=L\left(\sum_{j\ge1}2^{-j}e^{jz}-1\right)
     =L\left(\frac{e^z}{2-e^z}-1\right).
$$
Take $\theta=-1/b$ and $p_\theta(k)=e^{\theta k-K(\theta)}p(k)$.
Taylor expansion gives
$$
 \begin{aligned}
 K(\theta)&=-2L/b+3L/b^2+O(L/b^3),\\
 \mu_\theta=K'(\theta)&=2L-6L/b+O(L/b^2),\\
 K''(\theta)&=6L+O(L/b).
 \end{aligned}
$$
Thus $L/b^3=o(1)$, $|a-\mu_\theta|=o(\sigma)$, and
$$
 e^{K(\theta)+a/b}=(1+o(1))\sqrt{2\pi}\,\sigma/b^2.
 \tag{4}
$$

For clarity, Fourier inversion for the tilted law gives uniformly
$p_\theta(k)\ll 1/\sigma$ for every $k$ and
$p_\theta(k)\sim 1/(\sqrt{2\pi}\sigma)$ for $|k-a|=O(b)$.
To see this, the modulus of its characteristic function for
$|v|\le\pi$ is
$$
 \exp\left(L\sum_{j\ge1}2^{-j}e^{\theta j}(\cos(jv)-1)\right)
 \le \exp\big((L/2)e^\theta(\cos v-1)\big)
 \le e^{-cLv^2}.
$$
For fixed $y$, the characteristic function at $v=y/\sigma$
after centering by $\mu_\theta$ tends to $e^{-y^2/2}$ by Taylor
expansion, since the third derivative of $K$ is $O(L)$ in a fixed
complex neighborhood of zero. In the inversion integral for
$\sigma p_\theta(k)$, the extra phase
$e^{-iy(k-\mu_\theta)/\sigma}$ tends to one uniformly when
$|k-a|=O(b)$. The Gaussian bound just proved dominates the integral
on $[-\pi\sigma,\pi\sigma]$ after rescaling. This proves both local
estimates. Undo the tilt with (4) to obtain the claim for $p$.

Summing $p(k-m)$ over integers $m\ge0$ gives the global bound for
$F$ by a geometric series. For compact $x_k$ and fixed $A>0$,
the part $0\le m\le Ab$ is asymptotic to
$b^{-1}e^{x_k}(1-e^{-A})$, and the rest is
$O(b^{-1}e^{x_k-A})$. Letting $A$ grow proves (3).

## 2. The minimum and the next values

Write $N=\lfloor3L\rfloor$. For fixed $r\ge0$ and compact $x_k$,
(3) and its global bound give, uniformly,
$$
 \begin{aligned}
 \sum_{\lceil rb\rceil\le s\le N} p(k-s)
   &=(1+o(1)) b^{-1} e^{x_k-r},\\
 \sum_{0\le s\le N}F(k-s)&=e^{x_k}+o(1),\qquad
 \max_{0\le s\le N}F(k-s)=O(1/b).
 \end{aligned}
 \tag{5}
$$
For the sums first restrict to $s\le Ab$, $A>r$, and use Riemann
sums for $e^{-s/b}$, then use the geometric bounds on the remaining
terms. Here $N/b\to\infty$. Independence implies
$$
 \Pr(M>k)=\prod_{s=0}^N(1-F(k-s))=\exp(-e^{x_k})+o(1).
 \tag{6}
$$
The logarithmic expansion error is bounded by a constant times the
maximum in (5) times the sum. In particular $(M-a)/b$ is tight.

For the event in (1), condition on the unique minimum being $k$
at $s$. More explicitly, for each $k$ its contribution is
$$
 \left(1-F(k+\lfloor ub\rfloor)\right)^{\lfloor tb\rfloor}
 \sum_{\lceil rb\rceil\le s\le N}
 p(k-s)\!
 \prod_{\substack{0\le v\le N\\ v\ne s}}
 \left(1-F(k+\lfloor hb\rfloor-v)\right).
 \tag{7}
$$
The gap condition is strict, so this expression already excludes
ties when $h=0$. For compact $x_k$, the product with one factor
omitted equals $\exp(-e^{x_k+h})+o(1)$ uniformly in $s$, by (5)
and (6). The future factor tends uniformly to
$\exp(-t e^{x_k+u})$ by (3). Thus (7) is
$$
 b^{-1}e^{x_k-r}\left(\exp\big(-(e^h+t e^u)e^{x_k}\big)+o(1)\right).
$$
Sum on compact normalized intervals and use tightness from (6)
to let the intervals exhaust the line. The resulting integral is
$$
 e^{-r}\int_{\mathbb R} e^x\exp\big(-(e^h+t e^u)e^x\big)\,dx
 =\frac{e^{-r}}{e^h+t e^u},
$$
as claimed. Taking $h=r=t=0$ gives uniqueness with probability
tending to one. Taking $r=t=0$ and then $h\downarrow0$ proves
the assertion for every $d_L=o(b)$. Dropping the gap condition
at $h=0$ costs at most the tie probability, proving (2) pointwise.
For fixed $h,r,u$ the convergence in (1) is uniform in $t\ge0$
by monotonicity, continuity of the limit, and its decay to zero.
Indeed a finite grid gives uniformity on bounded intervals and
the value at a large fixed endpoint bounds the remaining tail.
This argument also applies to (2).

## 3. Simultaneous perturbations

Write $\widetilde Z_i=Z_i+\Delta_i$ and define the perturbed
minimum, gap and least minimizing index using the same penalties.
Suppose that for every fixed $A>0$,
$$
 \max_{-\lfloor3L\rfloor\le i\le\lfloor Ab\rfloor}
 |\Delta_i|/b \ \xrightarrow{\Pr}\ 0 .
 \tag{8}
$$
The perturbations can be real and may depend arbitrarily on all
the entries. For fixed $t\le A$, on the event that the maximum
in (8) is at most $\epsilon$,
$$
 |\widetilde M-M|\le\epsilon b,\qquad
 |\widetilde G-G|\le2\epsilon b .
$$
These follow from the same bound for each order statistic.
Also $\widetilde S=S$ with a unique perturbed minimizer whenever
$G>2\epsilon b$. The perturbed future inequalities in (1) hold
if the original inequalities hold with $u+2\epsilon$, and imply
the original inequalities with $u-2\epsilon$.

For a lower bound on the perturbed probability in (1), use
$h+2\epsilon$ and $u+2\epsilon$ in the original event. For an
upper bound use $\max(0,h-2\epsilon)$ and $u-2\epsilon$, adding
$\Pr(G\le2\epsilon b)$ to allow a change of minimizer. In both
bounds allow the failure probability in (8). Let $L\to\infty$
and then $\epsilon\downarrow0$. This proves (1) for the perturbed
array, including the claims about uniqueness and separation, and
(2) follows as before. Uniformity in $t\ge0$ still follows by
monotonicity for a single perturbed array. If all perturbations
are bounded by a common deterministic $d_L=o(b)$, the conclusion
is uniform over all such arrays and all $t\ge0$ directly by the
same comparisons.

The same estimates allow a separate error of size $o(b)$ in each
past penalty or in the future comparison threshold, by adding
these errors to the corresponding entry perturbations.
