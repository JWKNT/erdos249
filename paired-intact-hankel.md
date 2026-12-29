# Singular values of the finite remainders at every start

For each complete input, consider all the finite lists obtained by
changing its coefficient while leaving the other inputs alone.
Form a matrix of consecutive overlapping pieces of each list of
row values. We bound the total concentration of their singular
values using the original intact signed gains. All the matrix
statistics on the right of (2) are finite. The left uses the
exact true omissions.

Use [Routes §1](paired-intact-routes.md#1-result-at-the-original-cutoffs)
and the angular weight from
[Centered Grades](paired-intact-centered-grades.md).
Keep the odd pairing and all original rows. Put $e(x)=\exp(2\pi i x)$ and
$$
 \begin{aligned}
 A_i(t,r)&=D_L(t+2rh)-D_m(t+ih),\\
 Y_i(t,r)&=D_\infty(t+2rh)-D_\infty(t+ih),\qquad U_i=A_i-Y_i,\\
 g_i(t)&=\Re\mathbb E_r(e(U_i)-e(A_i)),\qquad
 H_i(t)=\mathbb E_r\|Y_i\| .
 \end{aligned}
$$
Here $\|x\|$ is distance to the nearest integer and the row
average is uniform on $N\le r<2N$. Use $\langle\cdot\rangle$
for normalized $\lambda$ averages over starts and
$\langle\cdot\rangle_\omega$ for normalized $\lambda\omega$
averages, with central plateau $[2.557X,2.633X]\cap\mathbb Z$.

## 1. Statement

There is an absolute $0<\sigma<.00001$ for which the following
holds. Put
$$
 M=\lfloor N X^{-\sigma}\rfloor,\qquad D=N-M+1,\qquad
 K=\lfloor X^\sigma\rfloor .
$$
For any unit-valued list $F(r)$ use the rectangular Hankel matrix
$$
 \mathcal H(F)_{u,v}=\frac{F(N+u+v)}{\sqrt{MD}}
       \qquad(0\le u<M,\ 0\le v<D).
$$
Its squared Frobenius norm is one. Write $s(F)$ for the square root
of the sum of the largest $K$ squared singular values.
Equivalently $1-s(F)^2$ is the minimum squared Frobenius error
for rank at most $K$.

At each start take one remote input
$$
 R(r)=\epsilon_b 2^{-j}V(t+2rh+b+j),\qquad
 \epsilon_0=\epsilon_{G+h}=1,\quad \epsilon_G=\epsilon_h=-1,\qquad
                 .04m\le j\le .94m .
$$
Put $F_k=e(A_i-kR)$ for integer $k$. Thus $F_0$ is intact and
$F_1$ deletes just the indicated input. Changing $i$ rotates
the list by a constant, preserving all singular values.
Write
$$
       K_j=\lfloor\min(X^{.255},2^j X^{-.0005})\rfloor.
$$
For $(x)_+=\max(0,x)$ define the finite statistic
$$
 \mathcal B(t)=\max_{b,j}\ \sum_{1\le |k|\le K_j}
                         (s(F_k)^2-.000381)_+ .
$$
All changes in this sum use the same input. Its choice can vary
with the physical start. Uniformly in legal gaps and steps,
$$
 \boxed{\displaystyle
      s(F_0)^2+\mathcal B(t)\le1+o(1)\quad(t\in I),}              \tag{1}
$$
and
$$
 \boxed{\displaystyle
 \left\langle\frac{g_0+g_1}{2}\right\rangle_\omega
  \ge \frac{1.6708}{4.5}
       \left(1-\sqrt{1-\min(1,\langle\mathcal B\rangle)}\right)
         -o(1).}                                                \tag{2}
$$
In (2) we can also use $1-s(F_0)^2$ in place of $\mathcal B(t)$.
Under exact agreement $e(Y_i)=1$ at every row, the intact matrix
has $s(F_0)=1-o(1)$, while **every** $F_k$ in the sum has
$s(F_k)^2\le .000381+o(1)$. We have no contradiction to this possibility.

## 2. From a matrix to a row function

For any $M$ by $D$ complex matrix $Z$ of Frobenius norm one
and rank at most $K$, put
$$
       a_Z(r)=\frac N{\sqrt{MD}}\sum_{N+u+v=r} Z_{u,v}.
$$
Then, with Frobenius inner product linear in its first argument,
$$
 \langle\mathcal H(F),Z\rangle_{\rm F}
       =\mathbb E_r F(r)\overline{a_Z(r)},\qquad
        \mathbb E_r |a_Z(r)|^2\le N/D=1+o(1).
$$
The second assertion follows by Cauchy since at most $M$ pairs
occur at a row. With $\widehat a(n)=\mathbb E_r a(r)e(-nr/N)$
for $0\le n<N$, we have
$$
          \sum_n |\widehat a_Z(n)|\le
              \frac N{\sqrt{MD}}\sqrt K\ll X^\sigma .           \tag{3}
$$
Indeed for a rank-one unit matrix the transform is the product
of the two unnormalized length-$N$ transforms of its unit
factors divided by $\sqrt{MD}$. Use Cauchy and Parseval on the
zero-padded factors. For general $Z$ sum the singular coefficients,
whose sum is at most $\sqrt K$. By singular value decomposition
the maximum absolute inner product with the allowed matrices is $s(F)$.

## 3. Simultaneous changes

By the common selection in [Twisted Slots §§1 and 9](paired-intact-twisted-slots.md)
there is a set $S$ of rows of mass at least $1-\delta$, $\delta=.0003809$ with
$$
   \sup_{\beta\in\mathbb R}
   |\mathbb E_r\mathbf1_S e(lR+\beta r)|\ll X^{-\kappa}
                   \qquad(1\le |l|\le 2K_j)
$$
for an absolute $\kappa>0$. Indeed take $\zeta=.0004$
in Twisted Slots (15). Then $2K_j\le X^{.4-.1/\ln2-\zeta}$
and $j-v_2(l)\ge\zeta m$ in the displayed range.
Also $\mathcal D(5)<.0003808$ by
[the integer bound](paired-intact-giant-early.md#6-size-of-the-remaining-smooth-branch)
and monotonicity. Fix $\sigma$ above smaller than $\kappa/4$.
Take any set of at most $K$ distinct nonzero changes from §1
and include $k=0$. Choose a maximizing matrix $Z_k$ separately
for each $F_k$. In row space with inner product given by uniform
average take the vectors
$$
   b_0=a_{Z_0},\qquad b_k=\mathbf1_S e(kR)a_{Z_k}\quad(k\ne0).
$$
For $k\ne0$ write $n_k=\|b_k\|_2$. Restrict the chosen changes
to ones with $s(F_k)^2>.000381$. Then $n_k$ is bounded below
by a positive absolute constant. Indeed by Cauchy on the
excluded rows, writing $f_k=|\mathbb E F_0\overline{b_k}|$,
$$
 s(F_k)\le f_k+\sqrt{\delta}\sqrt{N/D-n_k^2},
                    \qquad f_k\le n_k.
$$
Use the strict slack between $\delta$ and $.000381$.
The same inequality by Cauchy on its two terms gives
$$
             s(F_k)^2\le (N/D)((f_k/n_k)^2+\delta).
$$
Replace each $b_k$ with $k\ne0$ by $b_k/n_k$. The squared norms
are now at most $N/D$. By (3) and the selection, off-diagonal
inner products are $O(X^{2\sigma-\kappa})$, since every
nonzero difference lies in the harmonic range. The Gram
matrix has norm at most $1+o(1)$ by its absolute row sums.
Testing against $F_0$ gives
$$
     s(F_0)^2+\sum_{k\ne0}(f_k/n_k)^2\le1+o(1)
$$
for the chosen changes. Each summand is bounded below by a
positive absolute constant. Thus the total number of changes
above threshold is bounded independently of $X$, since we can
take any $K$ of them if that many are available. Take all
of them together and maximize over the input, proving (1).

## 4. Converting concentration into intact signed gain

Put $\mu(t)=\mathbb E_r e(Y_i)$. Its modulus is independent
of $i$. We claim
$$
                         |\mu(t)|\le s(F_0)+o(1).               \tag{4}
$$
Indeed the true unit $e(U_i)$ is approximated in mean square
by $X^{o(1)}$ row exponentials. To see this, take $J=\lceil
(\ln m)^2\rceil$ in [Slot Rank §§6–7](paired-intact-slot-rank.md).
The record predicts the unit with uniform $o(1)$ error. Apply
the record expansion there including the dyadic split, with
$O(\exp(O(J^2)))$ residue terms of moduli at most $\exp(O(J^2))$.
The positive error majorant has second moment $o(1)$ in
independent residues. Its square costs $\exp(O(J^2))$ after
expansion, so the row mean differs by $X^{o(1)}/N$. Each
residue indicator is a sum of at most $X^{o(1)}$ exponentials.
Each exponential has Hankel rank one. The matrix error has squared
Frobenius norm at most $N/D$ times the row mean squared error.
The resulting approximant thus has Frobenius norm $1+o(1)$
and rank at most $K$. Its inner product against $\mathcal H(F_0)$
equals $\mu(t)+o(1)$, since the distribution of $N+u+v$ differs
from uniform in total variation by $O(M/N)$. This proves (4).

The elementary sharp inequality
$$
 1-\cos(2\pi x)\le 4.5\|x\|+
       (1.5-\pi/\sqrt3)(\|2x\|-\|x\|)
$$
follows for $\|x\|\le1/4$ from the chord bound $4\|x\|$
by convexity. For $1/4\le\|x\|\le1/2$ use the tangent at
$1/3$ by concavity. Equality along the orbit of $1/3$ shows
that $4.5$ cannot be decreased. Since
$Y_i(t+1,r)\equiv 2Y_i(t,r)\pmod1$ exactly, the last term
telescopes in tapered average with error $O(1/X)$ by the
bounded variation of $\lambda$ and the length of the plateau.
Consequently
$$
  4.5\langle H_i\rangle\ge
   1-\langle|\mu|\rangle-o(1)
     \ge 1-\sqrt{\langle s(F_0)^2\rangle}-o(1).
$$
Apply Centered Grades (1) in its normalized form. Its boundary
error is $o(1)$ here since $Nh=o(X)$. This proves the variant
of (2) with $1-s(F_0)^2$, and (1) gives (2) by continuity.
Under exact agreement (4) gives the asserted conclusion for
the intact matrix, and (1) then gives the bound for every change.

## 5. An upper bound without weighting starts

Here alone write $[f]$ for the ordinary mean over the entire
scan $I$. Set $\rho=\exp(-1/(8\ln2))$. For each reference
separately the **unweighted intact cosine** satisfies
$$
 \boxed{\displaystyle
 \left[\Re\mathbb E_r e(A_i)\right]\le
           \frac{1+\rho}{2}\,[s(F_0)^2]+o(1)
       \le \frac{1+\rho}{2}\,(1-[\mathcal B])+o(1).}            \tag{5}
$$
In particular $[g_i]\ge \rho-(1+\rho)[s(F_0)^2]/2-o(1)$.
Thus a mean squared error of the best rank-$K$ approximation
above $.09$ at arbitrarily large scales would give a
fixed strict margin at both references in scan average,
since $.91(1+\rho)/2<\rho$. We have no such lower bound.

Put
$$
   a(t)=e(D_L(t)),\quad z(t)=e(D_\infty(t)),\quad
   w(t)=a(t)\overline{z(t)},\quad b(t)=\mathbb E_r a(t+2rh).
$$
An average over starts of a bounded function changes by $o(1)$
under a translation of size $O(Nh)$, since $Nh=o(X)$.
Use the same definitions on the required enlargement of the scan.
Fix an integer $J_0\ge2$ and put $R_*=\lfloor N/J_0\rfloor$.
Write
$$
              Pf(t)=\frac1{R_*}\sum_{u=0}^{R_*-1}f(t+2uh).
$$
The reference rotation differs from $\overline{z(t+ih)}$
by $o(1)$ by [Disjoint (5)](paired-disjoint.md).
Since $|b(t+2uh)-b(t)|\le2u/N$ for $0\le u<R_*$, averaging
over these translations gives
$$
 \begin{aligned}
 [\Re\mathbb E_r e(A_i)]
   &\le [|b|^2]^{1/2}[|Pz|^2]^{1/2}+O(1/J_0)+o(1)\\
   &\le \tfrac12[|Pa|^2+|Pz|^2]+O(1/J_0)+o(1).
 \end{aligned}
$$
Indeed $b(t)=\mathbb E_r Pa(t+2rh)+O(1/J_0)$, so the last
step follows by Jensen, translation and the arithmetic mean bound.

Partition the rows into $J_0$ consecutive intervals $E$ of
length $R_*$, leaving fewer than $J_0$ rows. On each interval
the mean of $w(t+2rh)$ is $\rho+o(1)$ uniformly by
[Poisson (1)](paired-poisson.md). In row space use the
$2J_0$ vectors
$$
     \sqrt{N/R_*}\mathbf1_E,\qquad
     \sqrt{N/R_*}\mathbf1_E\, w(t+2rh).
$$
Their Gram norm is $1+\rho+o(1)$ by the two-by-two blocks.
Their correlations against $a(t+2rh)$ are $\sqrt{R_*/N}$
times the means of $a,z$ on the respective intervals.

Every unit vector in this span is uniformly bounded at fixed
$J_0$, with bounded coefficients since the least Gram eigenvalue
is $1-\rho+o(1)$. Its Hankel matrix admits a rank-$X^{o(1)}$
approximation to $o(1)$ in Frobenius norm.
Indeed $w(t+2rh)$ differs from $e(U_i)$ by a constant unit.
First replace each matrix mask $\mathbf1_E(N+u+v)$ by
$\mathbf1_E(N+v)$ on the bounded true terms. The fraction
of affected entries is $O_{J_0}(M/D)=o(1)$. Now apply the
approximation in §4, since restricting columns does not
increase rank or Frobenius error. As in (4) the projection
of $a(t+2rh)$ onto the span thus has norm at most
$s(F_0)+o(1)$, by testing against the unit vector in the
direction of the projection. This argument uses the matrix
formula also for bounded lists, with the same normalization.

The Gram inequality gives
$$
 \frac{R_*}{N}\sum_E\big(
       |Pa(t+2h\min E)|^2+|Pz(t+2h\min E)|^2\big)
     \le (1+\rho)s(F_0)^2+o(1).
$$
Average over $I$ and translate each term back. Since
$J_0R_*/N=1-o(1)$, the desired bound follows on sending
$J_0$ to infinity. The last inequality in (5) is (1).

## 6. Using the squared loss directly

With the common weight of [Cosine Loss](paired-intact-cosine-loss.md),
bounded between $.58$ and $4.42$, one has the stronger form
$$
  \boxed{\displaystyle
  \left\langle\frac{g_0+g_1}2\right\rangle_\omega
   \ge .48455\left\langle1-s(F_0)^2\right\rangle-o(1)
   \ge .48455\langle\mathcal B\rangle-o(1).}                    \tag{6}
$$
The averaging step here applies to the complete comparison itself.
In fact, for each reference,
$$
  \left|\left\langle\mathbb E_r e(Y_i)\right\rangle\right|
      \le \langle s(F_0)^2\rangle+o(1).
$$
Repeat §5 with $z$ in both positions of the correlation,
replacing $b$ by $\mathbb E_r z(t+2rh)$. The same translation
bounds hold under the central taper since its variation is
bounded and its mass is $\gg X$. Thus the left side is at most
$\langle|Pz|^2\rangle+O(1/J_0)+o(1)$. In the projection argument
keep only the second vector for each interval. They are
orthonormal and their squared correlations against $a$ sum to
at most $s(F_0)^2+o(1)$. Translate back and send $J_0$ to
infinity as before. Now apply Cosine Loss (1) and then (1)
above to obtain (6).
