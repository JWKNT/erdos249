# Simultaneous comparisons at the same start

Use [the block theorem](paired-intact-block.md) with the
original odd pairing and cutoffs. Take any $5Nh$ consecutive
starts $[a,b]$ in the scan. Put $B=\ln m$, $D=\lceil\log_2(8B)\rceil$,
$R=2N-1$ and
$$
        J=[a+(2D+2)h,\,a+Nh-(2D+12)h)\cap\mathbb Z .
$$

**Theorem.** At every sufficiently large scale, for every
permitted gap and step, either

* **each** $C_i$ has a value at most $500/B$ on $[a,b]$,
  possibly at different starts, or
* at least $(1/4-o(1))|J|$ starts $t\in J$ have

  $$
                  C_i(t)\le C_i^o(t)\qquad (i=0,1)             \tag{1}
  $$

  **simultaneously**, at frequency one on the original $N$ rows.

The comparisons in the second alternative are both strict on
the counted starts unless all phases agree identically on $J$.
A strict comparison may be arbitrarily small. We do not exclude
exact agreement.

## 1. The two classes to compare

Suppose some $i$ has $C_i>500/B$ throughout $[a,b]$.
Use the notation $y,\beta,q$ of the block proof. If $q>1$,
Section 3 there gives simultaneous strict comparisons for
both references on $(1-o(1))|J|$ starts.

Suppose $q=1$, so $y(t+2h)=y(t)$. If $\beta=0$ the retained
reference has exact agreement. This forces $S$ rational.
For any fixed rational $S$ with odd denominator part $d$,
we have $d\mid 2^G-1$ eventually by the condition on $Q_X$.
Hence agreement holds eventually for both references by
[the full phase formula](paired-disjoint.md#2-disjointness-and-exact-cancellation).
We may thus take $\beta\ne0$.

Write $\ell_t=\operatorname{ctr}(y(t+h)-y(t))$. If it vanishes,
the real lifts in Section 4 there apply to both references and
give a common strict gain on $(1/2+o(1))|J|$ starts. Otherwise
$$
 \ell_{t+h}=-\ell_t,\qquad
     (2^h+1)^{-1}\le|\ell_t|<1/2,
$$
since multiplying $\ell_t$ by $2^h$ negates it modulo one.
By equation (4) of the block proof
$$
  A_{r,1}(t)-U_{r,1}(t)\equiv-\ell_t+O(2^{-8h})\pmod1.
$$
For reference zero, $x_{r,0}=\operatorname{ctr}(A_{r,0}-U_{r,0})$
is the exponentially small real lift with sign
$\sigma=\operatorname{sgn}(\beta)$. In particular, by
[the last-row expansion](paired-intact-point.md#3-comparison-of-the-means),
$$
 \frac{N(C_0^o-C_0)}{2\pi x_{R,0}}=\sin(2\pi U_{R,0})+O(2^{-2h}).
                                                               \tag{2}
$$

We pair the classes $c,c+h$ modulo $2h$ inside $J$, for
$0\le c<h$. On these two classes $\ell_t$ has opposite
signs and the same magnitude. We will couple the true omitted
phases, then count the starts with two positive gaps.

## 2. The omitted remote mean on each class modulo $h$

Write $W_r=D_L^t(2r)-D_\infty^t(2r)$, $W(t)=\mathbb E_r e(W_r)$, $T_i=D_\infty^t(i)-D_m^t(i)$. For each $c\bmod h$ there exists a complex $\Lambda_c=\rho+o(1)$ with
$$
             W(t)=\Lambda_c+O(m^{-6})\qquad (t\in J,\ t\equiv c\bmod h).       \tag{3}
$$
To prove this, use $K=\lceil 20B\rceil$ omitted slots and primes $P<p\le m^{10}$, retaining the products in
$$
 V(n)=n F_P(n)\Big(1-\prod_{p>P,\ p\mid n}(1-1/p)\Big)-\chi(n)
$$
without linearization. The $\chi$ terms cancel across $h$. The slot tail is $O(m^{1+o(1)}2^{-K})$. The mean absolute prime truncation error is
$$
 \ll m^{1+o(1)}\big(m^{-10}+B/N\big),
$$
using the reciprocal-square bound and CRT rounding. Freeze the linear $n$ in each term at any common base within $O(Nh)$ for this class at cost $O(m^{1+o(1)}Nh/X)$. The factors $F_P$ and the entire $p_*$ record are fixed under translation by $h$.

For all other retained primes use independent uniform residues as the model for the common translation. In each prime record the subset of hit labels, allowing coincidences. Its distribution is independent of $t$ since changing $t$ translates the uniform residue. The true full record differs from this model by $o(m^{-10})$ in total variation. Indeed there are $O(B)$ labels per prime, with expected number of nonempty prime records $O(B)$ in the model. For a bounded test of absolute value at most one, expand on subsets of nonempty records by inclusion-exclusion before order $u=\lceil B^2\rceil$. For $H$ nonempty records the coefficients at order $j$ are bounded by $2^j$, and the remainder by $(1+3^u)\binom H u$, since for $H\ge u$ one has $\binom H j\le\binom H u\binom u j$ for $j\le u$. The model expectation of $\binom H u$ is at most $(O(B))^u/u!$. Each prescription of nonempty labels at distinct primes corresponds to one congruence or is impossible. CRT gives total rounding error $\exp(O(B^3))/N$ through order $u$, including the remainder estimate, since at each prime there are at most $O(B)$ possible nonempty records. These bounds prove the stated accuracy. Taking the model expectation gives (3), with the limiting value from the omitted law.

## 3. Coupling the last row and reference tails

Take $t,t'$ uniform in the opposite classes $c,c+h$ of $J$
modulo $2h$, respectively. Couple them so that with probability $1-o(1)$,
$$
  |W_R(t)-W_R(t')|+\sum_{i=0}^1|T_i(t)-T_i(t')|\le m^{-5}.     \tag{4}
$$
Indeed apply Section 2 to the four remote and six reference columns
together. Each variable runs over $\asymp N$ starts of step $2h$.
The fixed divisibilities at primes dividing the step agree. At
every other prime use the same uniform residue of the physical
start for both model records. The total variation estimates allow
both true records to match this one with probability $1-o(1)$.
The expected absolute errors from truncation and freezing are
$O(m^{-6})$, so (4) follows by Markov.

Two marginal facts suffice, uniformly in these classes. First,
$$
              \Pr\{\sigma\sin(2\pi U_{R,0}(t))>m^{-1/2}\}
                          =1/2+o(1).                          \tag{5}
$$
This is the [last-row sign proof](paired-intact-point.md#2-the-sign-of-the-last-omitted-row)
on one class. The step $2h$ is invertible at every prime above
$P$ except $p_*$. That prime has no bounded-cost hit and costs
$O(X2^{-L}/p_*)$ remotely and $O(1/p_*)$ in the reference.
The omitted Fourier estimate in that proof is already applied
on one such class at a time.

Second, uniformly in real $z$,
$$
                    \Pr\{|T_1(t)-z|\le m^{-3}\}=o(1).        \tag{6}
$$
Apply the same one-sided first-prime argument to the four
columns of $T_1$, with slots $m+j$ in place of $L+j$.
The minimum cost $v$ has limiting survival function
$\exp(-2v^2/\ln2)$ on $v\ge0$.
The winning term has size between constant multiples of
$B^{-1}m^{-1}e^{-v\sqrt B}$ and $m^{-1}e^{-v\sqrt B}$,
since $X2^{-m}\asymp1$. Restrict first to bounded costs and
a fixed positive gap from the second cost. The mesh and
Markov bounds in the sign proof make the remaining terms
negligible relative to the winner, with the $p_*$ contribution
$O(m^{-3})$. Removing the restriction as there gives
$$
       -\ln(m|T_1|)/\sqrt B=v+o_{\Pr}(1)
$$
outside an event of probability $o(1)$ including exact zeros.
In particular $|T_1|\ge m^{-2}$ with probability $1-o(1)$.
On this range each sign part of an interval of length $2m^{-3}$
maps to an interval of length $O(1/(m\sqrt B))$. Convergence
to the continuous cost law gives (6).

## 4. The simultaneous inequality

By (2), (4) and (5), on an event of probability $1/2+o(1)$
$C_0<C_0^o$ at **both** $t,t'$.
To test reference one write
$\Lambda_c=|\Lambda_c|e(z_c)$ with $z_c=o(1)$.
With $l=|\ell_t|$ and $s=\operatorname{sgn}\ell_t$ we have
$$
 C_1^o(t)-C_1(t)
 = 2|\Lambda_c|\sin(\pi l)
       \sin\big(2\pi(l/2-s(z_c+T_1(t)))\big)
        +O(lm^{-6}+2^{-8h}).
$$
Indeed take the real part of $W(t)e(T_1(t))(1-e(-\ell_t))$
and use (3). At $t'$ the sign $s$ reverses.
By (6), $|z_c+T_1(t)|>m^{-3}$ except with probability $o(1)$.
By (4) the corresponding expression at $t'$ has the same sign
and magnitude at least $m^{-3}/2$. One of the two arguments
in turns in the second sine is therefore between $m^{-3}/2$
and $1/4+o(1)$, using the uniform $O(1/B)$ reference tail.
This yields a positive gap $\gg lm^{-3}$ there since
$l\ge(2^h+1)^{-1}$.

Consequently on an event of probability at least $1/2-o(1)$,
one or both of the two coupled starts give two strict gains.
Only the marginal probabilities enter the expected count.
Since the two classes have sizes differing by at most one,
the proportion giving two strict gains in their union is at
least $1/4-o(1)$. This holds uniformly in $c$, proving (1).
