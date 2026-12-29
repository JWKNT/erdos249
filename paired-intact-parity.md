# Two integer bits of the intact comparison

Compare two adjacent bits of the original finite turn after
subtracting an integer from its first $m-L$ inputs.
The frequency of unequal bits determines the mean
discrepancy to within a factor three. A short sequence
of these tests determines it to **relative** $o(1)$,
up to the scan boundary. There is no absolute approximation
error from the missing tails. The resulting signed gains
use every original row, the odd pairing and frequency one.

A single unequal pair of bits at unbounded scales would
suffice for irrationality. We do not prove such an occurrence.

## 1. The test

Use [Routes §1](paired-intact-routes.md) at any legal gap
$G$ and step $h$, with $N=\lfloor X^{.8}\rfloor$,
$m=1+\lfloor\log_2X\rfloor$, $B=\ln m$,
$L=\lfloor\log_2(X/(m e^{\sqrt B/4}))\rfloor$, and put
$q=m-L$. Use [Charge §1](paired-intact-charge.md)
with its central plateau, fixed sufficiently large taper
constant, $T=Nh$ and boundary ratio $\mathcal B$.
An overline averages over the consecutive scan $I$ with
this taper and uniformly over $N\le r<2N$.
Fix either reference $i=0,1$. Write $x=t+2rh$, $s=t+ih$,
and use the signed proper-divisor inputs
$$
 \begin{aligned}
  D_n(t)&=\sum_{k=1}^n 2^{-k}\Delta_h\Delta_G V(t+k),\\
  A(t)&=D_L(x)-D_m(s),\qquad Y(t)=D_\infty(x)-D_\infty(s),\\
  F(t)&=\Delta_h\Delta_G V(s+1)-\Delta_h\Delta_G V(x+1).
 \end{aligned}
$$
Dependence on $r,i$ is suppressed. With $\|\cdot\|$
denoting distance to the integers let $d(t)=\|Y(t)\|$,
$\bar H_i=\bar d$. Write $c(y)=\cos(2\pi y)$ and
$g_i(t)=\mathbb E_r(c(A-Y)-c(A))$.

Compute the integer and bit
$$
 \begin{aligned}
     M(t)&=\lfloor A(t+q)\rfloor-\sum_{k=1}^q2^{q-k}F(t+k-1),\\
     \xi(t)&=\mathbf1_{\{\text{bits }q,q-1
                              \text{ of }M(t+1)\text{ differ}\}}.
 \end{aligned}                                                   \tag{1}
$$
Use residues modulo $2^{q+1}$ with bit positions starting
at zero. Thus (1) needs just the low $q+1$ bits of the
integer part of the **real** finite turn and the first
$q$ paired inputs at the earlier start. For instance if
$2^{k+1}\mid F(t+k)$ throughout $1\le k\le q$, compare
the two bits of $\lfloor A(t+1+q)\rfloor$ directly.

For $1\le n\le m$ form
$$
     Q_n(t)=\sum_{j=1}^n 2^{-j}\xi(t+j-1)
                          \prod_{k=0}^{j-2}(1-2\xi(t+k)).
$$
The same finite formulas apply to translates just past
the right endpoint. We have
$$
 \boxed{\begin{aligned}
 (1-O(1/T))\bar H_i-O(\mathcal B/T)&\le\bar\xi
                 \le (3+O(1/B))\bar H_i+O(\mathcal B/T),\\
 \overline{|Q_n-d|}&\ll (B^{-1}+2^{-n})\bar H_i+\mathcal B/T.
 \end{aligned}}                                                  \tag{2}
$$
In particular for $n\to\infty$ the **same** bounded
weight of [Four Advances](paired-intact-four-advances.md)
gives simultaneously at both references
$$
        [g_i]_\omega\ge (2.57-o(1))\bar Q_n-O(\mathcal B).
$$
To use only translates in $I$ omit the last $q+n+1$ starts
of these bit statistics, at additional cost
$O((q+n+1)\mathcal B/T)$.


## 2. Recovering distances and signs

As in [Rounded §2](paired-intact-rounded.md),
$$
             Y(t+1)=2Y(t)+F(t),\qquad F(t)\in2\mathbb Z .
$$
Indeed the paired difference cancels the affine and
coprimality terms of [Disjoint (2)](paired-disjoint.md),
leaving a signed sum of eight even totients.
By Disjoint (4)–(5) the real omission satisfies
$|A-Y|\ll 2^q/B$ uniformly. This uses
$\sum_{p\mid a,\ p>m/10}1/p\ll1/B$ for $a=O(X)$.
Consequently
$$
        |2^{-q}M(t)-Y(t)|\le\epsilon,\qquad \epsilon=O(1/B)
$$
by iteration, including the floor error. Put
$R(t)=\lfloor2^{-q}M(t)+1/2\rfloor$ and
$E(t)=R(t)-Y(t)$. We have
$$
 d(t)\le |E(t)|\le1/2+\epsilon,\qquad
           |E(t)|\le(1+O(\epsilon))d(t)
$$
since a change of nearest integer requires
$d(t)\ge1/2-\epsilon$. Therefore
$$
  J(t)=R(t+1)-2R(t)-F(t)=E(t+1)-2E(t)\in\{-1,0,1\}.
$$
Its modulus is the parity of $R(t+1)$, exactly (1).
Average $2|E(t)|-|E(t+1)|\le\xi(t)\le2|E(t)|+|E(t+1)|$
to get the first part of (2). Here translating a bounded
nonnegative function by $j\le m$ costs a taper ratio
$1+O(j/T)$ and an additive error $O(j\mathcal B/T)$.

The bit $\xi(t)$ is the nearest integer parity for a
value within $\epsilon$ of $2Y(t)$. It agrees with
$\mathbf1_{d(t)>1/4}$ unless $|d(t)-1/4|\le\epsilon/2$.
In particular a single active bit forces
$d(t)\ge1/4-O(1/B)$, precluded under rationality
by [Disjoint (3)](paired-disjoint.md). The two possible
preimage distances of $d(t+1)$ are $d(t+1)/2$ and
$(1-d(t+1))/2$. Where the bit is ambiguous these differ
by at most $\epsilon$. Hence
$$
  \left|d(t)-\tfrac12(\xi(t)+(1-2\xi(t))d(t+1))\right|
                                              \ll\epsilon d(t).
$$
Iterate $n$ times. The resulting error is at most
$O(\epsilon)\sum_{j=0}^{n-1}2^{-j}d(t+j)+2^{-n}d(t+n)$,
giving (2) by the same translation estimate.

One extra sign at each active bit gives exponential
precision. Indeed $P_n(t)=\sum_{j=1}^n2^{-j}J(t+j-1)$
equals $Y(t)-R(t)+2^{-n}E(t+n)$. Thus
$$
         \overline{\|P_n-Y\|}
            \ll 2^{-n}(\bar H_i+(n/T)\mathcal B).
$$
The finite comparison using $c(A-P_n)$ in place of
$c(A-Y)$ incurs at most this order of error even with
the bounded weight $\omega$. At $n=m$ the coefficient
of $\bar H_i$ is $O(X^{-1})$.


## 3. Stability under consistent deletions

One can test (1) after deletions, still controlling the
**unmodified** gain. In each row and column allow any
sublist of proper-divisor terms to be deleted at each
physical input. Keep the choice fixed on every visit to
that input in that column, independently of depth or start.
Write $Z_j$ for the removed turn at common depth $j$,
including all signs, and put $Y^*=Y-Z_\infty$.
Use (1) on the remaining terms, including the correction
with the remaining increment $F^*(t)$. If $F^*(t)$ is
odd, complement the resulting bit at $t$. No complement
is needed when divisor two is retained throughout.
Use these bits in $\xi^*,Q_n^*$.

Take $p=\overline{\|Z_m\|}$. One may instead use the
mean fractional cost on the original unequal lists
of depths $L,m$ if all removed remote indices are
$\le X^{1-\alpha}$ for fixed $\alpha>0$. For $n\to\infty$
in the same range as before,
$$
 \boxed{\begin{aligned}
 |\bar H_i-\overline{Q_n^*}|
    &\le(1+o(1))p+o(\bar H_i)+O(\mathcal B/T),\\
 [g_i]_\omega &\ge(2.57-o(1))\overline{Q_n^*}
                      -(2.57+o(1))p-O(\mathcal B).
 \end{aligned}}                                                  \tag{3}
$$
If all the individual fractional costs are at most
$1/3-c_0$ for fixed $c_0>0$ on the scan, (3) holds
with **zero** in place of $p$. Then any $\xi^*(t)=1$
at least $m$ places before the right endpoint forces
$d(t)\ge1/4-o(1)$.

Indeed $Y^*$ still doubles modulo one, with integer
increment $F^*$. The proof of (2) applies since the
complement accounts for the parity of this increment
in both $J$ and the choice of preimage. The same real
omission bound holds by positivity. Thus it suffices to
bound $\overline{z}$ where $z(t)=\|Z_\infty(t,r)\|$.
The real difference between $Z_\infty$ and either
allowed finite change is $O(1/B)$ uniformly, again by
positivity. For the alternative budget the remote
portion past $L$ through $3m$ contributes at most
$O(2^{-L}X^{1-\alpha+o(1)})$ by the divisor bound.

Take $w=\lfloor\log_2 B\rfloor-O(1)$ so $2^{-w}$
bounds the real difference. Since $Z_\infty$ doubles
modulo one,
$$
 \min(z(t),2^{-w})
   \le 2^{-w}\left(2z(t)+\sum_{j=1}^{w-1}z(t+j)\right).
$$
For $w=1$ this is equality. For $w\ge2$ and $z(t)\ge1/4$
the first two terms inside the parentheses sum to one.
Otherwise use induction at the next shift with
$z(t+1)=2z(t)$. Thus the loss in going from $\bar z$
to $p$ is at most $O(w2^{-w})\bar z+O(\mathcal B/T)$,
by translation. This proves (3) by the triangle
inequality and Four Advances. Under the pointwise
hypothesis $z<1/3$ throughout the scan. At any place
before the end a value $\ge1/4$ would send the next
value above $1/3$. Hence the distances double at each
step and $z(t)\le2^{t-\max I}$, giving
$\bar z=O(\mathcal B/T)$ and the assertion about one bit.
