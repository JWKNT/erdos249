# Redirecting the signed transfer to the neighboring reference

Use [Routes §§1–3](paired-intact-routes.md) for every legal gap
and step, with all original rows of both intact references.
A common physical weight $\omega$ specified below gives
$$
 \boxed{\displaystyle
 \sum_I\lambda\omega(g_0+g_1)\ge
   1.6337\sum_I\lambda(H_0+H_1)-O(T e^{-R_0/(C_0T)}).}
$$
The weight is between $.48$ and $4.07$ and uses only finite
quantities. A shorter variant gives $1.6292$. Both estimates
hold also with the normalizations and the unbounded-scale
central plateau conclusion of Routes (1). Neither excludes zero
discrepancy.

The gain $g_i$ is the omitted cosine minus the actual cosine,
averaged over all the rows. The mean discrepancy $H_i$ uses
circular distance in turns. The estimate applies to their sums
over the two references. For bounds at each reference
separately see [Twenty Intervals](paired-intact-bins.md).

Call an omission quiet in the limiting model if it comes from
the atom at one. Each omission is a ratio of two column units.
If it is nonquiet, at least one neighboring ratio must also
be nonquiet, up to null sets. We
implement this property exactly by taking products of one-column
tests. The signed transfer can then be paid from either of the two
parities. In particular much of its cost goes to starts with both
references nonquiet. Only three-edge paths on the full row interval
are needed.

## 1. One-column tests and start weights

In this note $p$ as an index in $\{0,1\}$ denotes
a parity. The legal step prime remains fixed.
Use $Z_L,Z_m$ of [Weighted §1](paired-intact-weighted.md).
Put
$$
 P(s)=\frac1J\sum_{j=1}^J
    \mathbf1_{\max_{|v|\le j}\|(Z_L-Z_m)(s+v)\|\le\eta},
 \qquad Q(s)=P(s)P(s+h),\qquad D(s)=1-Q(s).
$$
In the rest of this proof $Q,D$ refer to these new tests.
Keep the quantities $W,W_0,S_0,k_*=1.066,c_e=.396/\rho$ of
Routes §2. In particular when $Q(s)>0$ we have
$|1-W(s)|\le4\pi\eta+o(1)$.

To specify polynomials in the $P$ values, assign independent bits
$x_j$ of success probabilities $P(s+jh)$ for $-2\le j\le3$.
Write $q_j=x_jx_{j+1}$. A pair beginning at $s+jh$ has grade
$G_j=q_j+q_{j+1}$ in the base version. In the core version
raise grade two to three when also $q_{j-1}=q_{j+2}=1$.
Only $j=0,-1$ are needed. The vertex label $A$ is the pair of
grades $(G_0,G_{-1})$, numbered from zero in the order below.
$$
 \begin{array}{c|l}
 q_0=1 &(1,1),(2,1),(1,2),(2,2),\quad(3,2),(2,3),(3,3)\\
 q_0=0 &(1,0),(0,1),(0,0).
 \end{array}
$$
Omit the last three pairs on the first line in the base version.
Indeed $q_{-1}=q_1=1$ forces $q_0=1$. Let $\mathcal Q,\mathcal D$
be the first and second lines and $a_p(A)$ the indicated grade at
reference $p=0,1$. Write $L_A(s)$ for the polynomial giving this
label's probability, and $\mu_A$ for its value with all bit
probabilities $\beta=\sqrt\rho$. Thus
$\sum_{A\in\mathcal Q}L_A=Q$ and $\sum_{A\in\mathcal D}L_A=D$.

Use either [core](experiments/paired_intact_redirect_core.csv) or
[base](experiments/paired_intact_redirect_base.csv), dividing all numerical
weights in the table by $10^{14}$. The first line gives raw
weights $w_0,w_1,\ldots$ on grades. Normalize them to
$u_j=w_j/\sum_A\mu_A w_{a_0(A)}$. Use
$$
 \omega(t)=
    \sum_A u_{a_0(A)}L_A(t)
     +c_e\max_{s=t,t+h} D(s)(1-S_0(s)).
$$
At either reference $s=t+ph$ the first term is **exactly**
$\sum_A u_{a_p(A)}L_A(s)$, since both describe the grade at
$t$ using the same bit probabilities. All these weights vary
by $O(1/J)$ under ordinary advances.

On the progressions of Routes (3) we have, up to
$O(\eta)+o(1)$,
$$
 \mathbb E_s L_A(s)=\mu_A,\qquad \mathbb E_s\omega(s)=1,\qquad
 \mathbb E_s L_A(s)W(s)=0\quad(A\in\mathcal D).
$$
Indeed Weighted §2 gives independent raw units, each with an
atom of mass $\beta$ and otherwise Haar. Up to $O(\eta)$ the
bits just detect these atoms, since the ordinary test window
is entirely quiet on the atom and a nonatom passes the central
test with probability $2\eta$. On any pattern with $q_0=0$ the
ratio at $s$ has at least one independent Haar factor. Also
$\mathbb E_s(1-S_0(s))=o(1)$ as in Routes. The same argument
on two disjoint sets of six columns gives
$\mathbb E_s L_A(s)L_B(s+d)=\mu_A\mu_B+O(\eta)+o(1)$ for any
$d\in h\mathbb Z$ with $T\le|d|\le5T$.

## 2. The transfer uses both outgoing parities

Write $\ell_p(r)=(2r-p)h$, $\mathsf M=\sum_I\lambda\omega(g_0+g_1)/2$,
$\mathsf P=\sum_I\lambda(H_0+H_1)/2$. Use $\mathcal E$ as in
Routes §2 with $\mathsf P$ as the relative measure. For $p=0,1$ put
$$
 E_{ABp}=\frac1{\mu_A\mu_B}\sum_s\lambda_p(s)
   \mathbb E_r L_A(s)L_B(u)n(s,u),\qquad u=s+\ell_p(r).
$$
Thus $\mathsf P=\tfrac12\sum_{A,B,p}\mu_A\mu_B E_{ABp}$.
The next three lines of the table specify coefficients $x_{ABp}$
one line per $A\in\mathcal D$ in order, and within each line
$p=0,1$ inside each $B\in\mathcal Q$. Put
$$
 \begin{aligned}
 \Lambda_A&=\frac1{2k_*}\sum_{B\in\mathcal Q,p}\mu_B x_{ABp},\\
 F_{A,p}&=\sum_{B\in\mathcal Q}\frac{x_{ABp}L_B}{k_*\Lambda_A},
 &F'_{A,p}&=(k_* F_{A,p}+c_e Q)/1.462 .
 \end{aligned}
$$
Both have mean $1+O(\eta)+o(1)$ evaluated at $v=u+\ell_p(r')$
with **independent uniform** $p=0,1$ and $N\le r'<2N$
for each fixed $u,A$.

Start in Routes §3 at incoming reference $i$, $s=t+ih$,
$u=s+\ell_i(r)$, with weight $\Omega_i(s)=\omega(s-ih)$.
Keep the $Q(u)$ contribution as there, and split the $D(u)$
contribution by $L_A(u)$ for $A\in\mathcal D$. On that term insert
$$
             S_0(u)F_{A,p}(v)+(1-S_0(u))F'_{A,p}(v).
$$
This costs $\mathcal E$ after averaging over both $p,r'$.
The term involving $1-\overline{z(s)}z(v)$ is $\mathcal E$
by conditioning on $s,i,p,r+r'$. Indeed the endpoints are fixed,
and $L_A(u)W(u)$ times either $S_0(u)$ or $1-S_0(u)$ has
small mean on all long middle progressions by §1. On pieces of
length below $\epsilon N$ use the two successive chords and
the restrictions on $r'$ and $r$ exactly as in Routes. The second
chord now belongs to the original row family of reference $p$,
so after translating the taper it also costs
$O(\epsilon+1/N)\mathsf P$ plus boundary error.

For the other term apply Weighted §§3,8 as in Routes §3.
All products are nonnegative bounded weights multiplying the
respective signed tests, varying by $O(1/J)$ on ordinary advances.
One may divide them by any required fixed constant first.
The charge against $d(u,v)$ on this branch is
$$
 \Omega_i(s)L_A(u)
       [k_* F_{A,p}(v)+c_e(1-S_0(u))Q(v)].
$$
Translate the taper to $\lambda_p(u)$ and average $\Omega_i(u-\ell_i(r))$
over $r$ using §1. Its mean is $1+O(\eta)+o(1)$ independently
of $i$. Averaging over $i$ thus leaves just the uniform factor
$1/2$ on each outgoing parity $p$. The allowance in $\omega$
pays the $c_e$ cost after summing $A$. The remaining coefficients
against $L_A(s)L_B(u)d(s,u)$ on the original families are
$$
 v_{ABp}=
 \begin{cases}
 0 & B\in\mathcal D,\\
 u_{a_p(A)} & A,B\in\mathcal Q,\\
 u_{a_p(A)}-x_{ABp}/\Lambda_A
          & A\in\mathcal D,\ B\in\mathcal Q .
 \end{cases}
$$
All are nonnegative. Applying Weighted (5) and its §8 bound
$1/k_n>3.39464$ gives
$$
          \mathsf M\ge\frac{3.39464}2
               \sum_{A,B,p}\mu_A\mu_B v_{ABp} E_{ABp}
                 +\mathcal E .                                  \tag{1}
$$

## 3. Three edges of arbitrary parities

For any labels $A,B,J,K$ and $p=a\oplus b\oplus c$, where
$\oplus$ is addition modulo two, we have
$$
 \begin{aligned}
 E_{ABp}&\le E_{AJa}+E_{JKb}+E_{BKc}+\mathcal E,\\
 E_{ABp}&\le E_{JAa}+E_{JKb}+E_{KBc}+\mathcal E .
 \end{aligned}                                                    \tag{2}
$$
This is Routes (6) with one change in the middle row index.
Use $s,u=s+\ell_p(r)$ and
$$
           w=s\pm\ell_a(r'),\qquad v=u\pm\ell_c(r')
$$
with common sign. The path is $s,w,v,u$ and the middle displacement
is $v-w=\ell_b(r+[b-p\pm(a-c)]/2)$. The shift of $r$ is an
integer of absolute value at most one.

Apply the triangle inequality to the four-point expression
with normalized factors $L_A(s)/\mu_A,L_J(w)/\mu_J,L_K(v)/\mu_K,
L_B(u)/\mu_B$. At fixed $s,u$ the other two factors average to
one up to the errors of §1 over $r'$. For each retained leg
translate the taper to its lower endpoint minus the corresponding
reference shift. On either outside leg the unused pair averages
over $r$, and on the middle leg over $r'$ at fixed $w,v$. In
each case the pair moves on a progression of step $\pm2h$ with
separation in the range in §1. Thus only its product mass enters.

For completeness, any fixed middle displacement here costs
$O(\mathsf P)$ plus boundary error in an unmarked tapered sum.
Take a uniformly chosen legal step of parity $b$, subtract it
from the fixed displacement and express the remainder $2jh$,
$|j|\le N+1$, as the sum of three such multiples with index of
absolute value at most $N/2$. Each is the difference of two
legal steps of parity zero. Choose their row indices uniformly
subject to that difference, so each has marginal mass at most
$2/N$ per row. Use the triangle inequality and translates of
the taper by $O(T)$ on the resulting seven edges. This proves
the bound, also for bounded marks. Thus the possible endpoint
row change costs $O(\mathsf P/N)$ plus boundary error. All
taper changes and progression errors in (2) are relative as
asserted.

## 4. Rational check

Run the [verifier](experiments/paired_intact_redirect.py) with assertions enabled.
It encloses $\ln2$ by the first 25 terms of $2\operatorname{arctanh}(1/3)$
with tail less than $3^{-50}$, then $\beta$ by alternating
Taylor bounds. It enumerates all 64 bit patterns and checks
the weight and insertion normalizations.

Take $c=1.63374$ in the core case or $c=1.62928$ in the base case.
Start from the linear expression
$$
          \frac12\sum_{A,B,p}\mu_A\mu_B
                     (v_{ABp}-c/3.39464) E_{ABp}.
$$
Number a variable by $2(\#\text{labels}\cdot A+B)+p$.
Each line $e,f,g,h,w$ after the first four adds
$10^{-14}w(E_e-E_f-E_g-E_h)$ with $w>0$, checking one of
(2). Thus every addition is bounded above by $\mathcal E$.
The verifier checks that every coefficient after all additions
is positive using rational lower bounds. There are 151 such
paths in the core case and 84 in the base case.

This proves $\mathsf M\ge c\mathsf P+\mathcal E$ by (1).
Choose relative errors small enough for the stated constants
with strictly positive slack even after normalization.
Routes §5 then gives the central plateau assertion.
