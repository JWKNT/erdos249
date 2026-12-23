# Recovering real coefficients on shorter intervals

Use $a_n=\varphi(n)/2$ for $n\ge3$, forward shift $E$, and $e(x)=\exp(2\pi i x)$. Let $K$ be sufficiently large, $J=\log(2K)$, $3\le B\le\lceil N/2\rceil$. There are absolute constants $C,C'$ such that, for every polynomial $W$ of degree at most $K+1$ and
$$
 N\ge C K J^2,
$$
we have
$$
 \boxed{\displaystyle
 \|W\|_2\le\max_{|z|=1}|W(z)|
 \le \exp(C'\sqrt{K/J})\,N^{-3/2}
       \|W(E)a\|_{\ell^2[B,N-1]} .}
 \tag{1}
$$
Here $\|W\|_2$ is the Euclidean coefficient norm. The exponential loss is subexponential in $K$, which suffices to preserve the exponential rates in the [dual lattice argument](dual_structure.md). For the stronger conclusion of sharp prediction error we still use [the longer interval](near-linear-distance.md).

## 1. Concentration near a maximum

Let $W$ be nonzero and choose $x_0$ maximizing $w(x)=\log|W(e(x))|$ on the circle of length one. Put $w_*=w(x_0)$. Reflect the exterior roots of $W$ into the disk as in [Section 1 of the sampling proof](near-linear-distance.md#1-roots-and-the-set-of-frequencies), and call the resulting roots $\rho_i$. Two estimates at this point are
$$
 \#\{i:|e(x_0)-\rho_i|\le r\}\ll Kr,\qquad
 \int_{\|x-x_0\|\le r}(w_*-w(x))\,dx\ll Kr^2
 \quad (0<r\le1/2).
 \tag{2}
$$
For the first use a polynomial $F$ with roots $\rho_i$ and boundary absolute values equal to those of $W$. Its absolute value on the disk of radius $1+2r$ is at most $e^{w_*}(1+2r)^{\deg W}$ by the reversed maximum principle. Averaging $\log|F|$ on the circle of radius $2r$ around $e(x_0)$ gives $w_*$ plus the sum of $\log^+(2r/|e(x_0)-\rho_i|)$, by the mean value formula for each linear factor. This proves the first bound.

For the second let $P_r$ be Poisson convolution at radius $e^{-r}$. Equation (13) of [the sampling proof](near-linear-distance.md#51-a-bound-weighted-by-the-root-concentration) gives $w_*-P_r w(x_0)\le r\deg W/2$. That identity holds pointwise away from boundary roots by continuity there. Alternatively, each reflected factor has Poisson average $\log|e(x_0)-e^{-r}\rho_i|$, and $|1-e^{-r}z|^2\ge e^{-r}|1-z|^2$ for $|z|\le1$. The Poisson kernel is $\gg1/r$ on the indicated arc and $w_*-w\ge0$, proving (2).

## 2. Enough separated samples near the maximum

Take $Q=\lfloor\sqrt{A KJ}\rfloor$ for a large absolute constant $A$ to be fixed. Write $\delta=C_0/Q$ for a sufficiently large absolute $C_0$. The arc of radius $\delta$ centered at $x_0$ contains $\gg\delta Q^2$ distinct reduced fractions $\alpha$ with squarefree denominator $q_\alpha\le Q$.

Indeed, count all fractions in the arc with squarefree denominator $Q/2<q\le Q$, before reduction. There are $\gg Q$ such denominators by a union bound over square divisors, and each gives at least $2\delta q-1$ points. After reduction the denominator is still squarefree. Reduced denominators $D\le d<2D$ give at most $1+8\delta D^2$ distinct points in the arc by separation, each counted at most $Q/D$ times. Summing this over dyadic $D\le cQ$ costs $O(Q+c\delta Q^2)$. Choose $c$ sufficiently small and then $C_0$ sufficiently large. The remaining fractions have multiplicity at most $1/c$, proving the assertion. Denote the set of samples by $\mathcal A_0$.

Let
$$
 S_Q(x)=\sum_i\frac1{\max(Q^{-2},|e(x)-\rho_i|)}.
$$
The average of $S_Q(\alpha)$ over $\mathcal A_0$ is $O(KJ)$ with a constant independent of fixed $A$ for sufficiently large $K$. Indeed the $O(K\delta)$ roots within $4\pi\delta$ of $e(x_0)$ each cost $O(Q^2\log Q)$ summed over all samples by $Q^{-2}$ separation, exactly as in equation (7) of the sampling proof. For farther roots the distance at a sample is at least half the distance at $x_0$. Each dyadic distance range costs $O(K)$ by (2), and $\log Q\ll J$.

Thus at least half the samples have $S_Q(\alpha)\le C_1 KJ$. Choose $A>2C_1$ so no term is truncated at any such sample. Write $S(\alpha)=\sum_i|e(\alpha)-\rho_i|^{-1}=S_Q(\alpha)$. For $\|y-\alpha\|\le1/(4Q^2)$ the factorwise triangle inequality gives
$$
 w(y)\le w(\alpha)+2\pi\|y-\alpha\| S(\alpha)\le w(\alpha)+O(1).
$$
These arcs are disjoint, have total measure $\gg\delta$, and lie within $2\delta$ of $x_0$. By the second estimate in (2) there is at least one such $\alpha$ with
$$
 w(\alpha)\ge w_*-O(1+K\delta).
 \tag{3}
$$

## 3. A single localized test

For the sample from (3) we have $S(\alpha)\le\eta N/\log(2N)$ and $q_\alpha^2\log(2N)/N$ arbitrarily small by choosing $C$ sufficiently large after fixing $A$ and the absolute $\eta$ in [Section 2 of the sampling proof](near-linear-distance.md#2-a-polynomial-test-at-each-good-frequency). These two inequalities are the only size conditions used for an individual test in Sections 2–3 there, apart from $N\ge K+1$ and $N$ large. In particular the leakage $O(\log(2N)|W(e(\alpha))|)$ is absorbed by the main term of size $\gg N|W(e(\alpha))|/q_\alpha^2$. The test coefficients have norm $O(1/\sqrt N)$ by (9) there and Parseval. Hence
$$
 |W(e(\alpha))|\ll q_\alpha^2 N^{-3/2}\|W(E)a\|_{\ell^2[B,N-1]} .
$$
Since $K\delta\ll\sqrt{K/J}$ and $\log Q\ll J$, (3) proves (1). The initial coefficient norm inequality is Parseval.
