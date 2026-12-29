# Independent rotations on short intervals at a prime entry

Use the original odd pairing on both sides of a prime
entry. At every common legal step prime, either both
lower weighted gains reach order $1/m$, or the individual
upper readings undergo arbitrarily many independent uniform
rotations in a precise limiting sense. The comparison
uses intervals of consecutive starts of length
$R=(\ln m)^{6/5}$ occupying a fraction $\asymp R/m$
of the central scan. The step, row and gap are prescribed.

The same lower assumption gives a joint law for a remote
reading **together with its physical reference**. The
common rotation cancels in their quotient. Thus independence across translates alone does
not establish irrationality.

## 1. Result

Take [Entry Rows §1](paired-intact-entry-rows.md) with
$m=10p$, $p$ prime, $X=2^{m-1}$, $X_+=X$, $X_-=X-1$,
any common strict gap $G$ with $p\nmid G$ and any
common legal step prime $q$. Write
$$
 P_0=2\Pi_-,\qquad h_-=qP_0,\quad h_+=p h_-,\qquad
 B=\ln m,\qquad R=B^{6/5}.
$$
Use the central tapers, $\eta_-=\min_i\bar H_{-,i}$ and
$e(v)=\exp(2\pi\mathrm i v)$. Choose $1\le a<p$ so that
$$
                     s=2a h_-\equiv2\pmod p .
$$
Fix any positive integer $d$. For a side
$\sigma\in\{0,G\}$ specified in §2 put
$$
 \mathcal K=[\log_2 P_0-2R,\log_2 P_0-R]\cap\mathbb Z .
$$
Take $y$ uniform among odd multiples of $p$ with
$y-\sigma\in I=[2.557X,2.633X]$. On its interval put
$$
        t=y-\sigma-u,\qquad t_j=t+js
           \quad(0\le j<d,\ u\in\mathcal K).
$$
All are physical starts in the upper scan. Fix any one
original upper row $r$ and reference $i=0,1$. With
$L=L_+$ write
$$
 \begin{aligned}
   F_j&=e(D_{+,L}(t_j+2rh_+)),&
   W_j&=F_j e(-D_{+,\infty}(t_j+2rh_+)),\\
   T_j&=e(D_{+,m}(t_j+ih_+)),&
   V_j&=T_j e(-D_{+,\infty}(t_j+ih_+)).
 \end{aligned}
$$
These are the remote and reference units and their
respective true omissions. Write $Z$ for $d$ independent
Haar units and $U$ for $d$ independent units with law
$\rho\delta_1+(1-\rho)\mathrm{Haar}$,
$\rho=\exp(-1/(8\ln2))$, independent of $Z$.

**Theorem.** Along any sequence on which $m\eta_-\to0$,
the empirical laws in $u$ satisfy, weakly in probability
over $y$,
$$
   (F,W)\ \longrightarrow\ (ZU,U),\qquad
   (T,W)\ \longrightarrow\ (Z,U),\qquad V\to\mathbf1.           \tag{1}
$$
Products of vectors here are coordinatewise. The
omission laws hold without any discrepancy hypothesis.

If also $m\eta_{+,i}/R\to0$, the joint empirical law is
$$
                (F,T,W,V)\ \longrightarrow\
                      (ZU,Z,U,\mathbf1).                      \tag{2}
$$
Here $\eta_{+,i}=\bar H_{+,i}$. Even with no such
extra assumption the complete ratios
$F_j V_j/(T_j W_j)$ differ from the ratio at $j=0$
by $o(1)$ in mean under the lower hypothesis alone.

In particular fix any tolerance $\epsilon>0$. At every
sufficiently large crossing either both weighted lower
signed gains exceed $c_{\epsilon,d}/m$, or on at least
$1-\epsilon$ of the intervals all $d$ individual upper
remote and reference means have modulus below $\epsilon$
and their true omission means differ from $\rho,1$
respectively by less than $\epsilon$. This follows
by contradiction from (1) and
[Four Advances](paired-intact-four-advances.md).
One can require any fixed finite list of moments in (1)
to the same accuracy, changing the constant. All estimates
are uniform in the prescribed parameters.

## 2. Joint Euler characters with the old residue given

Put
$$
 C(v)=-P_0\sum_{n\ge1}2^{-n}
     \Delta_G(\mathbf1_{p\mid z} f(z))_{z=v+n},\qquad
 f(z)=\prod_{w<p,\ w\mid z}(1-1/w)
$$
over old primes $w$. Let $T(v)$ indicate that
$v+\sigma+u$ is an odd multiple of $p$ for some
$u\in\mathcal K$. There is at most one such $u$.
Thus $\Pr(T=1)=|\mathcal K|/(2p)$ under uniform
residues modulo $\Pi_+$. Use $v$ distributed by this
law conditioned on $T=1$.

For every fixed nonzero $k\in\mathbb Z^d$ we prove
$$
   \mathbb E\left|\mathbb E\left[
        e\left(q\sum_j k_j C(v+js)\right)
                 \ \middle|\ v\bmod\Pi_-\right]\right|^2=o(1). \tag{3}
$$
This extends the single-target argument of
[Crossed Window](paired-intact-crossed-window.md).

Truncate at $m$ with exponentially small error. On the
list at $v+js$, the active labels have the form
$v+js+\tau+n$, $\tau=0,G$, $1\le n\le m$, with the
label divisible by $p$. Across all these lists the
possible differences $n'-n$ lie in a bounded set because
each pair of coordinates and sides determines the
difference modulo $p$. As in
[Crossed Steps §§3–4](paired-intact-crossed-steps.md)
take old primes $w$ between $\exp(B^{.95})$ and $m^{.1}$.
Discard those dividing nonzero members of this difference
set or nonzero differences between members. Classify
the rest by the unique possible $e'=n'-n$ with
$w\mid G+e'$ or by absence. A largest class in reciprocal
mass has sum $\asymp_d\ln B$. Choose $\sigma=0$ for
absence or $e'\ge0$, and $\sigma=G$ otherwise.

Write $v=y-\sigma-u$. At each active coordinate $j$
of $k$ the label
$$
             y+j(s-2)\quad\text{at depth }u-2j
$$
is odd and divisible by $p$. Within a side no other
label can coincide with it modulo a retained $w$,
since $w\mid s$ and equal depths force equal indices
$j$ by $s\equiv2\bmod p$.
A companion on the other side has depth $u-2j+|e'|$
and $j'-j$ in a **single** residue class modulo $p$.
For large $p$ this allows at most one difference in
$[-d+1,d-1]$. If this difference is positive choose
the greatest $j$ in the support of $k$, if negative
the least. Thus for our target any contributing
companion has the same $j$. It must be strictly later
since $p\nmid G$.

Expand the square in (3) using two copies with the same
old residue. Given parity, their depths $u,u'$ are
independent uniform in the corresponding parity class
of $\mathcal K$. The old odd residues of $y$ are independent
uniform and the second copy uses $y'=y+(u'-u)$ at
these residues. For fixed $b=u'-u$, delete from our
prime class the primes at which the chosen target can
coincide with **any** second-copy label. Each $w$
excludes only $O_d(1)$ differences $b$ since the possible
relative depths $n'-u'$ are a bounded set and $2R<w$.
Thus the expected reciprocal mass deleted is
$O_d((\ln B)/R)$. Except for a vanishing probability
we retain mass $M\gg_d\ln B$.

For clarity, overwrite a prime chosen with weights
$1/(wM)$ by a hit at the chosen target. This changes
the law of the old residues by $O(M^{-1/2})$ in total
variation since the new density is the hit count
divided by $M$, and its numerator has variance at most
$M$. With probability $1-o(1)$ the chosen prime initially
misses all $O_d(1)$ labels in both copies.

For fixed parity and $b$ partition the permitted $u$
into boundedly many intervals on this parity where all
relative label sets are fixed, as in Crossed Steps §4.
The changed character equals the old one times
$e(D_* 2^{-u}/w)$, where $D_*$ is up to sign
$qP_0 k_j 2^{2j}$ times the old Euler factor of the
target, minus the same multiple of the possible
companion factor times $2^{-|e'|}$. The coefficient
is independent of $w,u$. The bracket has magnitude
at least $\exp(-B^{1.1})$ with probability $1-o(1)$
by Crossed Steps (6) and its proof. Indeed the same
oddness, nonvanishing and mean log denominator bounds
apply after translating the target by $j(s-2)$.

Consequently for distinct $u,u'$ in this last interval
of summation the logarithm of
$|D_*(2^{-u}-2^{-u'})|$ is $\asymp R$. Apply Cauchy
to the average in $w$ of the absolute value of the
sum over this interval normalized by $R$. Extend the
nonnegative squared sum to the full band of primes.
The diagonal costs $O_d(1/R)$ and the off-diagonal is
$o(1)$ by Crossed Steps (7), with $1/w$ in place of
$1/(w-1)$ at negligible cost. The unconditional weight
of each pair of depths at the given parity is $O(R^{-2})$.
Summing the resulting $o(R)$ bound on the inner sum
over the $O(R)$ possible differences $b$ proves (3).

## 3. Cost on the selected starts

Write $D=D_{-,\infty}$. By the exact Euler identity
of [Entry Shift (4)](paired-intact-entry-shift.md),
$$
 D_{+,\infty}(x)=g(x)+q C(x),\qquad
                   g(x)=\sum_{l=0}^{p-1}D(x+l h_-).
$$
The distribution of $t$ in §1 is uniform on the
selected starts in $I$ up to $O(m^2/X)$ total variation.
Write $\mathbb E_*$ for this expectation and
$E=\eta_-+X^{-.05}$. The overlap of the lower row
interval with any of its shifts $b$, $|b|\le N_-/2$,
gives
$$
       \mathbb E_{v\in I}\|D(v+2b h_-)-D(v)\|\ll E            \tag{4}
$$
by comparing the two rows with the minimizing reference
and translating back, as in Entry Shift §5.
Further translations by $O(N_+h_+)$ cost $O(X^{-.05})$
by interval length. Thus for any such fixed translation
$c$ and the same range of $b$,
$$
    \mathbb E_*\|g(t+c+2b h_-)-g(t+c)\|\ll p E .              \tag{5}
$$
Indeed in the sum over $l$ translate to the same site
$v=t+c+l h_-$, at the same negligible cost per term
before restricting to the selected set. The translated
indicators sum to at most $|\mathcal K|$ since $h_-$ is
invertible modulo $p$. Divide by the density
$|\mathcal K|/(2p)$ and apply (4).

In (5) take $2b h_-=js$. Since $C$ has period $h_+$,
for the remote and reference complete units the Euler
factor $e(qC(t+js))$ is identical. This proves the
assertion on ratios under $m\eta_-\to0$.

We next show that for either $c=2rh_+,ih_+$ and fixed
$k\ne0$,
$$
 \left|\mathbb E_* e\left(\sum_j k_j D_{+,\infty}(t_j+c)\right)
        \right|\ll_{k,d} p E+o(1).                             \tag{6}
$$
Average the integrand over replacements of $t$ by
$t+2b h_-$, $0\le b<p$, retaining exactly the replacements
with $T(t+2b h_-)=1$, with equal normalized weights.
This preserves the selected law up to negligible
end effects. Indeed at each parity it averages over
all allowed residues modulo $p$ once, and the shifts
are $O(p h_-)$. Their number is $|\mathcal K|/2+O(1)$.
Only $O(R)$ different $b$ can ever occur since
$2b h_-$ must be a difference of two depths modulo $p$.
Thus (5) allows us to leave all $g$ terms unshifted
at cost $O_{k,d}(pE)$. The remaining average is precisely
the inner conditional mean in (3). Under $\mathbb E_*$
the selected residue law modulo $\Pi_+$ differs from
the exact one by $O(p\Pi_+/X)$. Apply Cauchy to (3)
to prove (6).

## 4. Inserting the true omissions

The characters of $W$ may be inserted in (6) with
the same conclusion. Average over translations
$t\mapsto t+2v h_+$ with $1\le v\le\lceil\exp(B^3)\rceil$.
These preserve $T$ and $C$ exactly, and the distribution
of starts up to negligible endpoints. For the complete
units pay (5) with $b=pv$ to ignore the translation.
For $l\in\mathbb Z^d$ the translated mean of
$W^l=\prod_j W_j^{l_j}$ is uniformly
$$
                 \rho^{|\{j:l_j\ne0\}|}+o(1).                 \tag{7}
$$
Indeed apply [Poisson §§2–4](paired-poisson.md) as in
[Prime Hits §4](paired-intact-prime-hits.md) with the
$d$ distinct translates $js$. More explicitly,
between any two retained labels the difference is
$$
       (j-j')s+v_1h_++v_2G+e,\qquad
             |v_1|,|v_2|\le1,\quad |e|\le3m .
$$
For $v_2\ne0$ use legality modulo $q$. Otherwise
$h_->3m$ forces $e=0$ for equality, and then $p\nmid2a$
forces $j=j'$ and $v_1=0$. The small Euler products are
constant under the averaging translation. There are
$O_d(K)$ distinct differences for $K$ retained slots
per column. These are the same collision and size bounds
needed in that proof. Now (7) and (6) give the claim,
also yielding (7) for the unconditioned mean over the
selected starts alone.

## 5. Typical intervals

First the average of $W^l$ over $u$ tends to (7) in
mean square over $y$. For its second moment use two
depths $u,u'$ and discard $|u-u'|\le 30B$, at cost
$O(B/R)$. At fixed depths the same averaging translation
as in §4 preserves the law of $y$ up to negligible end
effects. Apply (7) jointly to both copies, retaining
$\lceil10B\rceil$ slots in each omission. The later
terms cost $O(m^2 2^{-10B})$ pointwise by the geometric
bound. The extra difference $u'-u$ still keeps $|e|\le3m$,
and the two retained slot ranges are disjoint. Thus
the second moment tends to the square of (7).
Also $V\to\mathbf1$ uniformly by
[Disjoint (5)](paired-disjoint.md).

Now let $M(t)$ be the product of $W^l$ with the
character of complete units in (6), $k\ne0$. For every
fixed $b\ge0$,
$$
           \mathbb E_*|M(t+b)-M(t)^{2^b}|=o(1).
$$
Complete units square exactly. For $W$ a single advance
costs $o(1)$ in mean by averaging over the translations
of §4 and applying the entering-slot estimate of
[Adaptive §2](paired-intact-adaptive-weight.md).
Indeed with $Y_*=X2^{-L}$, at a single outgoing
address primes $p<w\le Y_*$ hit with probability
$O(B^{-1/2})$ by Mertens and row counting, and the
remaining contribution in absolute turns is
$O(Y_*\sum_{w>Y_*}w^{-2}+Y_*/q)+o(1)=o(1)$
by Disjoint (4). The rounding term in counting hits
is $O(Y_* B/\exp(B^3))$. Fixed further advances follow
by iteration.

Assume $m\eta_-\to0$. Replace $M(t)$ in the interval
average by the mean of $M(t+b)$ over $0\le b<H$ for
any fixed $H$, at cost $O(H/R)$. By Jensen the resulting
second moment is at most
$$
      \mathbb E_*\left|H^{-1}\sum_{b<H}M(t)^{2^b}\right|^2
              +o(1)=H^{-1}+o(1)
$$
by (6) with omissions inserted, since all off-diagonal
complete characters are nonzero. Let $H\to\infty$.
This proves (1) by Fourier approximation.

For (2), at $j=0$ the mean complete discrepancy for the
fixed row on $I$ is $O(\eta_{+,i}+X^{-.05})$ by
[Entry All §7](paired-intact-entry-all.md). Restricting
to the selected starts costs $O(m/R)$. Hence the ratio
at zero tends to one in mean, as do all others by §3.
Combining with (1) proves (2).
