# Displacing just the reference below the primorial scale

At one prime entry we obtain a simultaneous lower bound for
the signed gains after shifting the original reference by **any
nonzero number of consecutive starts** below a given scale. Both
odd differences, signs and individual rows are retained. At
each prescribed row the comparison averages over the whole
scan. Alternatively a positive gain occurs for the original
trial on one of the two scales. The original trial itself
uses displacement zero, where the two actual readings can
share a rotation and the argument gives no separation.

## 1. Statement

Use [Entry Rows §1](paired-intact-entry-rows.md) with $m=10p$,
$p$ prime, $X=2^{m-1}$, $B=\ln m$ and $\sigma=.1/\ln2$.
Fix any common legal gap $G$ with $p\nmid G$ and any common
legal step prime $q$. Use the same step prime at both scales.
For each $0<\epsilon<\sigma$ consider every integer $j$ with
$$
                       1\le |j|\le X^{\sigma-\epsilon}.
$$
At each original upper row $r$ and either reference $i=0,1$
define
$$
 g_{i,j}(t,r)=\Re\left[
       e(U(t,r)-U_i^*(t+j))-e(A(t,r)-T_i(t+j))\right].
$$
Here $A,T_i$ are the original remote and reference readings
and $U,U_i^*$ their omissions. Use the central tapered start
$t$, restricting both $t,t+j$ to the original scan at
negligible boundary cost.

**Theorem.** There exists $c_\epsilon>0$ such that for every
sufficiently large scale at least one of these holds.

* Both lower signed gains exceed $c_\epsilon/B$.
* Both upper signed gains exceed $c_\epsilon/B$.
* $\mathbb E_t g_{i,j}(t,r)>c_\epsilon/B$ simultaneously at
  every indicated $j,r,i$.

The first two alternatives use every original row and the
common weight of [Four Advances](paired-intact-four-advances.md)
at their respective scales.

## 2. Arithmetic variance of the lag

Use the explicit correction $C$ in
[Entry All §1](paired-intact-entry-all.md), $P_0=2\Pi_-$,
$h_-=qP_0$, $h_+=ph_-$ and $s=2h_-$. Thus
$$
  C(t)=-P_0\sum_{n\ge1}2^{-n}
    \Delta_G(\mathbf1_{p\mid y}F(y))_{y=t+n},
  \qquad F(y)=\prod_{\ell<p,\ \ell\mid y}(1-1/\ell)
$$
over old primes $\ell$. Use $\Delta_b C(t)=C(t+b)-C(t)$.
The unconditional arithmetic input is
$$
 \boxed{\kappa_j:=
     \mathbb E_{a\bmod\Pi_-}\left(1-
            |\mathbb E_{t\bmod p} e(q\Delta_s\Delta_j C(t))|^2
                \right)\gg_\epsilon 1/B .}                     \tag{1}
$$
The inner average holds $t\equiv a\bmod\Pi_-$ fixed.
The exponent $\sigma$ is sharp for (1), since $C$ has period
$\Pi_+=p\Pi_-=X^{\sigma+o(1)}$.

As $C(t+1)=2C(t)$ modulo one, for $1\le|j|\le3m$ use
Entry All §4 with multiplier $2^{|j|}-1$.
For negative $j$ translate by $j$ and conjugate. Now assume
$3m<|j|\le X^{\sigma-\epsilon}$. We use the two old primes
of Entry All, choosing the smaller prime class first.

### Restricting the mixed collision pattern

Truncating at $m$ gives exponentially small error even after the
$R=\lceil7\log_2m\rceil$ doublings in Entry All §4. For each
$t\bmod p$ take the list of all labels divisible by $p$ among
$$
       y=t+i s+bG+u j+n,\qquad
       i,b,u\in\{0,1\},\quad 1\le n\le m.
$$
There are at most eighty. Across all lists the index differences
belong to a single set $\mathcal D$ of bounded cardinality
since each pair of coordinates determines its difference
modulo $p$. Include zero and both signs in $\mathcal D$.

Put $\mathcal E=(\mathcal D-\mathcal D)\cup
2(\mathcal D-\mathcal D)$, where $2$ denotes dilation, so
$|e|\le4m$ for $e\in\mathcal E$. Among primes
$m^{.05}\le v\le m^{.10}$ discard those dividing a nonzero
difference of two elements of $\mathcal E$. Their reciprocal mass
is negligible. Each remaining $v$ admits **at most one**
$e\in\mathcal E$ with $v\mid2j+e$. Choose a maximal
reciprocal-mass class $\mathcal V$ indexed by that $e$ or
absence of any such $e$. Its mass is bounded below by an
absolute constant by Mertens.

Take primes $w\in[\xi m,p)$ with
$0<\xi<\min(.01,\epsilon\ln 2/2)$. In the first case discard
every $w\mid 2j+e$ for this one $e$. The number discarded is
at most
$$
         \frac{\ln(2|j|+4m)}{\ln(\xi m)}
            \le (.1-\epsilon\ln 2+o(1))m/B,
$$
since $2j+e\ne0$. No discard is necessary in the absence case.
The surviving pool has $\gg_\epsilon m/B$ primes by the prime
number theorem.

Thus, for all pool pairs $v,w$, no simultaneous divisibility
by $v,w$ of $2j+e$ occurs for any $e\in\mathcal E$. Call
two selected labels coupled when they coincide modulo both
primes. On each side $b$ the labels are distinct for this
test. Indeed if $u$ differs then simultaneous divisibility
of $j+n_1-n_0$ would be needed. If $u$ agrees then $v$ alone
forces equal indices, and the $p$ congruence then forces
equal $i$ since $p\nmid s$.

Across gap sides a coupling requires
$$
            vw\mid G+b' j+e',\qquad
            b'\in\{0,\pm1\},\qquad e'=n_1-n_0\in\mathcal D.
$$
There is at most one possible pair $(b',e')$ for fixed $v,w$,
even across all lists. Different $b'$ would give simultaneous
divisibility of $2j+e$ for $e\in\mathcal E$ by subtraction and
normalization, and equal $b'$ force equal $e'$ by the choice
of $v$. Refine $\mathcal V$ to a maximal mass class with
the truth values of all $v\mid G+b'j+e'$ fixed. This costs
at most an absolute factor since there are boundedly many
tests. The coupling type at each $w$ is now fixed throughout
$\mathcal V$. Retain a largest pool $\mathcal W$ of $w$ of
one type, including no possible coupling as a type. Its size
is still $\gg_\epsilon m/B$.

With no coupling take any target. If $b'\ne0$ take the time
$u$ on side zero for which $u+b'\notin\{0,1\}$. This target
has no coupled companion. If $b'=0$, there can only be a
companion at the same time, so use the rule in Entry All §2.
For $e'\ne0$ take the earlier side. For $e'=0$ choose side
zero and the coordinate $i$ without a possible companion by
$p\nmid G$. The potential companion is unique and when present
has index $n+|e'|>n$, with relative coefficient of absolute
value at most $1/2$.

### Completing the estimate

Use the linear interval of target indices $n$ ending at
$\log_2 P_0$ as in Entry All §2, with sufficiently small
length $cm$ depending on $\epsilon$, restricting to a contiguous
subinterval of length $\gg cm$ with companion presence fixed.
Let $y$ be the target, $y'$ the possible companion and
$\gamma$ its signed relative coefficient or zero.

Apply Entry All §§3–4 with these two pools and the full lists.
In particular at fixed $n,w,v$ there are still only
$O(1+m/v)$ forbidden indices $n'$ in the second list, by
the bounded difference set and the congruence to the first
target at $w$ or $v$. On every other pair of lists the four
assignments have the same probability lower bounds as there.
The individual hit at $v$ or $w$ may now also affect other
labels, but in their mixed difference **only** the target and
its coupled companion can occur. Thus at doubling $\ell$
the surviving turn is, up to sign,
$$
     \frac{2^\ell}{wv}qP_0 2^{-n}
                  (F^o(y)+\gamma F^o(y')),
$$
with $F^o$ using the outside old primes. The estimates in
Entry All §3 apply to $\kappa_j$ after averaging the
conditional variance over old residues. For every outside
assignment the target factor exceeds $.6$ at a positive
fraction of $n$ by the same odd-position count as in §4
there, so the bracket exceeds $.1$. The binary cell argument
in that section needs only the indicated cardinality of
$\mathcal W$, reciprocal mass and range of $\mathcal V$ and
choice of small $c$. It gives a constant lower bound on the
average squared norm over $n,v,w,0\le\ell\le R$. The mean of
the conditional variance over old residues is unchanged
by any ordinary translation. This proves $\kappa_j\gg_\epsilon
1/B$.

## 3. Transfer at each remote row

Use $\eta_\pm=\min_i\eta_{\pm,i}$ from Entry Rows. Put
$\rho=\exp(-1/(8\ln2))$. We show
$$
   \mathbb E_t g_{i,j}(t,r)
      \ge (\rho-o(1))\kappa_j/8-4\pi\eta_-
                      -(8\pi+o(1))\eta_+ -O(1/(mB)).           \tag{2}
$$

Use the complete unit and its mean loss
$$
 \begin{aligned}
  Z(t)&=e(D_{+,\infty}(t+2rh_+)-D_{+,\infty}(t+j+i h_+)),\\
  J_*&=\mathbb E_t(1-\Re Z(t)).
 \end{aligned}
$$
Applying [Entry Shift (6)](paired-intact-entry-shift.md)
to the two terms approximates $Z(t+s)\overline{Z(t)}$
by $e(-q\Delta_s\Delta_j C(t))$ within
$16\pi\eta_-+O(X^{-.05})$ in mean chord. This uses periodicity
of $C$ under $h_+$, and all translated starts change the central
taper by $O(X^{-.05})$ in total variation. The mean square chord
of the approximant from one is at least $\kappa_j-O(X^{-.05})$
by replacing the start by its uniform residue modulo $\Pi_+$
and using $2-2\Re u\ge1-|u|^2$ at each old residue.
Thus
$$
   8J_*+O(X^{-.05})
      \ge \mathbb E_t|Z(t+s)-Z(t)|^2
      \ge \kappa_j-32\pi\eta_- -O(X^{-.05}),
$$
comparing both units to one for the first inequality.
Also $\mathbb E_t|1-Z|\le 2J_*+O(X^{-.05})$ by the exact
doubling $Z(t+1)=Z(t)^2$ and
$|1-Z^2|\ge2|1-Z|-|1-Z|^2$.

By [One Sign §2](paired-intact-one-sign.md), the displaced
reference omission costs $O(1/(mB))$ in mean chord. What
remains of the gain is
$$
           \Re\mathbb E_t(1-Z(t))e(U(t,r)).
$$
Translate $t$ by $2u h_+$ over $J=\lceil\exp(B^3)\rceil$
consecutive values of $u$ with $|u|\le J$ and $r+u$ in
the original row range. The overlap bound of One Sign §6
applied to each of the two complete terms allows us to leave
$Z(t)$ unshifted at cost at most
$(8\pi+o(1))\eta_++O(X^{-.05})$. Now the translated omission
unit averages to $\rho+o(1)$ uniformly by
[Poisson (1)](paired-poisson.md) on this short row interval.
The uniform error costs $o(1)J_*+O(X^{-.05})$ by doubling.
Together these estimates prove (2).

For example, put $\kappa_*=\min_j\kappa_j$ over the indicated
nonzero displacements. If a lower and an upper weighted signed
gain are both at most $10^{-3}\kappa_*$, Four Advances gives
$\eta_\pm\le10^{-3}\kappa_*$ for large $m$ by (1). Thus every
displaced gain in (2) exceeds $.06\kappa_*$ since
$\rho/8-.001\cdot12\pi>.066$. This proves the theorem.
