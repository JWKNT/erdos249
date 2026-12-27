# A common arithmetic lift for different auxiliary primes

Keep a single legal gap $G$ and a common left endpoint $a$.
Write $h_0=2\Pi$, $h_p=ph_0$ for each admissible auxiliary
prime $p$, $B=\ln m$ and $D=\lceil\log_2(8B)\rceil$. Suppose **two
distinct** primes each have at least one retained reference
on their respective $5Nh_p$ starts beginning at $a$, as in
[the block theorem](paired-intact-block.md). We allow
different retained references. Here $H$ denotes the larger step of
the two, and put
$$
      s=a+(2D+2)H,\qquad
      J_*=[s,a+NH-(2D+12)H)\cap\mathbb Z .
$$

**Theorem.** Both models have the same least period $k$ in
steps of $h_p$, hence the same $q=k/\gcd(k,2)$ in steps of
$2h_p$. On $J_*$ every admissible $h_p\le H$ inherits a
model of this period, even without retention at that step.

When $q=1$, all these steps have the same sign of the real
error in reference zero. If $k=1$ this holds jointly for both
references. The [finite sign rule](paired-intact-sign.md)
applies to the indicated references at every smaller step
on **all** of $J_*$, at both lengths. If $k=2$ then in
every $h_0$ consecutive starts of $J_*$ there is one common
start where reference one has $C_1<-.7099$ at **all** these
steps. The real error can still vanish exactly.

## 1. Descending the denominators

Put $M=2^{h_0}$ and
$$
        \eta=2^s(2^G-1)S,\qquad
        A_h(t)=h\sum_{j\ge1}2^{-j}
             (F_P(t+G+j)-F_P(t+j)).
$$
For step $h=h_p$ the infinite phase at the base satisfies
$$
                 d_p(s)=A_h(s)-(M^p-1)\eta\pmod1 .
$$
This follows from [the proper-divisor identity](paired-disjoint.md#2-disjointness-and-exact-cancellation)
since $\Pi\mid h$ cancels the small-prime indicator and slope
terms except the displayed affine increment. Each summand
coefficient $h(F_P(t+G+j)-F_P(t+j))$ is integral and periodic
in $j$ modulo $\Pi$, so $(M-1)A_h(t)$ is integral.

For each of the two retained models let $k_p$ denote the
least period of its $y_p$ in steps of $h_p$. Thus $k_p\le2D$.
At $s$, (4) of the block proof gives
$$
       \|d_p(s)-y_p(s)\|\le 2^{-(5N-6D-8)h_p}.
$$
Indeed $s-u\le(4D+6)h_p$ since $H\le2h_p$.
The denominators of $A_h(s)$ and $y_p(s)$ divide
$M^{pk_p}-1$. Thus for
$$
                    L_p=(M^p-1)(M^{p k_p}-1)
$$
there is a rational $\alpha_p$ of denominator dividing $L_p$
with
$$
       A_h(s)-(M^p-1)\alpha_p=y_p(s)\pmod1,\qquad
                |\eta-\alpha_p|\le 2^{-(5N-6D-8)h_p}.
$$
These rationals coincide, since the error is much smaller
than the reciprocal product of the two denominators. Write
$\alpha$ for their common value, $\beta=\eta-\alpha$.

Let $g$ be the gcd of the two $k_p$. Then
$$
        \gcd(L_p,L_{p'})=(M-1)(M^g-1).
$$
Indeed $\gcd(pk_p,p'k_{p'})=g$ since the distinct primes
exceed $2D$. For a common prime factor $\ell$ of the two
denominators the order of $M\bmod\ell$ divides $g$.
Choose the index $p$ for which $\ell\nmid p k_p/g$.
Then $(M^{pk_p}-1)/(M^g-1)$ is nonzero modulo $\ell$,
and $(M^p-1)/(M-1)$ is also nonzero there. For the latter
use either $M=1\bmod\ell$ and $\ell\nmid p$, or that an
order dividing $g$ and exceeding one cannot divide $p$.
This proves the upper divisibility and the reverse is immediate.

Consequently $(M-1)\alpha$ has denominator dividing $M^g-1$.
Each $y_p(s)=A_h(s)-(M^p-1)\alpha$ therefore has period
dividing $g$ in the stated steps. Minimality gives $k_p=g$
for both. Denote this value by $k$.

## 2. The resulting profiles

For **every** admissible $p$ with $h_p\le H$ put
$$
       W_j=M^j(M-1)\alpha\pmod1,\qquad
       T_{p,j}=\sum_{l=0}^{p-1} W_{jp+l}.
$$
The sequence $W$ has period dividing $k$, and
$T_{p,j}=M^{jp}(M^p-1)\alpha$. The ideal infinite phase at
$t+jh_p$ is
$$
                      2^{t-s}(A_{h_p}(s)-T_{p,j})\pmod1 .
$$
Its period in $j$ is exactly $k$. First $W$ has least period
$k$ by either given model. Write $V_n=\sum_{l<p,\ l\ge0}W_{n+l}$.
Sampling $V$ at $jp$ preserves its least period since $(p,k)=1$.
If $V$ has period $d\mid k$, then $W_{n+d}-W_n$ is constant.
Use $V_{n+1}-V_n=W_{n+p}-W_n$ and $(p,k)=1$. That constant
is killed by both $p$ and $k$, so it is zero. Thus $d=k$.
Multiplication by $2^{t-s}$ is injective on these differences
because the denominators are odd.

The exact correction in the trial is
$$
 \begin{aligned}
 A_{r,i,p}(t)-U_{r,i,p}(t)
    &\equiv 2^{t-s}(T_{p,i}-T_{p,2r})+x_{r,i,p}(t)\pmod1,\\
 x_{r,i,p}(t)
    &=-2^{t-s}(2^{h_p}-1)(2^{2rh_p}-2^{ih_p})\beta .
 \end{aligned}                                                  \tag{1}
$$
To bound the second line as a **real** number, use the
larger retained step. At $s$ the error $-(2^H-1)\beta$ is
exactly the centered difference between the true and model
angles there. The estimate before the last inequality of
(4) in the block proof bounds this real error multiplied by
$2^{v-s}$ by $2^{-8H}$ throughout
$s\le v\le a+5NH-1-(2D+9)H$. This includes $v=t+2RH$
for every $t\in J_*$, where $R=2N-1$. Thus
$$
 |x_{r,i,p}(t)|\le 2^{-8H} 2^{-2R(H-h_p)}
          \qquad(h_p\le H,\ t\in J_*).
$$
The same estimates apply to the errors of the individual
model angles for the remote and reference inputs.

## 3. The one-point case

If $k=1$, the first term of (1) vanishes for both references.
If $k=2$, it vanishes for reference zero, and the first term
at reference one is
$$
             u_t=2^{t-s}(W_1-W_0)\pmod1
$$
since $p$ is odd. This is the same at every step.
Reference one cannot be retained in this case by the
[one-point argument](paired-intact-block.md#4-the-one-point-case).

Wherever the first term vanishes, there is a real lift of
sign $-\operatorname{sgn}\beta$. For $h_p<H$ we have
$H-h_p\ge h_p/(2m^3)$, so
$2R(H-h_p)>3h_p\lceil m^2\exp(\sqrt B)\rceil$.
Both sections of the [finite sign proof](paired-intact-sign.md)
apply directly with no trim, using this bound in place of
doubling to the right endpoint. If $\beta=0$, the formula
for $\eta$ forces rationality and these comparisons are ties.

When $k=2$, in **every $h_0$ consecutive starts** of $J_*$
one start has the simultaneous upper bounds
$$
   C_1^{(l),L}(t)\le\rho\cos(14\pi/17)+o(1),\qquad
   C_1^{(l),m}(t)\le\cos(14\pi/17)+o(1)
                 \qquad\text{for every legal }l=h_p\le H .
$$
Here the superscript indicates the step and remote length, and
$\rho=\exp(-1/(8\ln 2))$. Since the period is exactly two,
$u_t$ is nonzero. We have $u_{t+h_0}=-u_t$ and $u_t$ doubles on the circle.
The magnitudes $\|u_t\|$ are periodic with period $h_0$, and their maximum
is at least $7/17$. Otherwise the minimum exceeds $3/17$,
since a minimum must come from the upper branch of the tent
map. An index of magnitude $v<1/4$ is followed by $2v>1/4$
and then $1-4v<5/17$. This last magnitude must be below
$1/4$ since otherwise its successor exceeds $7/17$.
Equality at $1/4$ is impossible. Thus either every index is
large or they alternate large and small by periodicity.
Since $4\mid h_0$, in either case the sign reverses an even
number of times in $h_0$ steps, contradicting $u_{t+h_0}=-u_t$.
The upper bounds follow from (1) and the omitted mean at each
length. No short-interval prime law at the base step $h_0$
is needed.
