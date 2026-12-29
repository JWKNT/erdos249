# A common set of inputs for all nonempty deletions

At every legal gap and step, one can keep a fixed set of
$\lfloor\sqrt m/\ln m\rfloor$ indices in a longer list of
complete remote inputs. The indices are common to the entire
scan. Outside $o(X)$ starts, **every nonempty deletion**
from this set gives both ordinary signed gains
$\rho+o(1)$, where $\rho=\exp(-1/(8\ln 2))$.
The subset to delete may depend on the row through the
record of positions and cofactors. We can even add back a
signed choice of other complete inputs from a fixed menu.

The proof gives joint uniform angles after several linearly
independent changes, with the intact angles still present in
the test. It leaves the empty deletion uncontrolled. In
particular it is consistent with exact agreement between
the intact and omitted angles.

## 1. The common indices

Use [Many Density §§1,8](paired-intact-many-density.md)
at any legal gap and step, any one remote column and any
block origin. As there, $m=1+\lfloor\log_2 X\rfloor$,
$t=t_0+s$ in a block of $w$ consecutive starts and
$N\le r<2N$ runs over the original rows. Put
$$
 k=\lfloor\sqrt m/\ln m\rfloor,\qquad
 M=\lfloor\sqrt m/(\ln m)^{3/4}\rfloor,\qquad
 w=\lfloor .01m/M\rfloor .
$$
Use **$M$ marks** in Many Density (1), with any selection
on success fixed through the block. The event $E$ is
success with all $M$ marks, false in partial blocks. Then
$\mathbb E_t\Pr_r(E)=1-o(1)$ on the unweighted scan, since
$Mw\le .01m$, $w/\sqrt{m\ln m}\to\infty$ and
$w(\ln m)^3=o(m)$. The individual marked turns without
sign, at their original positions, are
$$
            P^{(d)}=2^{s-j_d} V(z_d),\qquad 1\le d\le M .
$$
Here $z_d=t_0+2rh+\sigma+j_d$ with the original column
offset $\sigma$ and proper-divisor label $V$.
Use the record $\mathcal R$ of [Many Cofactors §1](paired-intact-many-cofactors.md)
for the entire list of $M$ marks. It can include the row
modulo $D\le X^{.01}$, the specified omitted prime hits
and an arbitrary message fixed through the block, with
any prescribed alphabet size bound $\exp(o(w))$.

Take the intact angles $A_i$ and true omissions $U_i$
of Many Cofactors, $i=0,1$. A change on an index set $S$
means
$$
            P=\sum_{d\in S} b_d P^{(d)},\qquad
            b_d\in\{-1,0,1\},\quad b\ne0
$$
on $E$, and zero otherwise. At each start the coefficients
may be any function of the record. Using the original sign
on a nonempty subset deletes its inputs from $A_i$.

**Theorem.** For all but an $o(1)$ fraction of the $k$-subsets
$S\subseteq\{1,\ldots,M\}$ we have
$$
       \mathbb E_t \sup_P
           \left|\mathbb E_r e(A_i-P)\right|=o(1)
                     \qquad(i=0,1),                              \tag{1}
$$
where $e(x)=\exp(2\pi\mathrm i x)$. The same $S$ works
uniformly in all the permitted disclosures. For any such
disclosure, outside $o(X)$ starts, simultaneously for both
references and all choices of $P$,
$$
        \mathbb E_r\big(\Re e(U_i)-\Re e(A_i-P)\big)
                                      =\rho+o(1).
$$
Indeed use Markov in (1) and the uniform omitted estimate
of [Poisson (1)](paired-poisson.md) and
[Disjoint (5)](paired-disjoint.md). The exceptional starts
may depend on the disclosure. All these statements keep
the original odd pairing and use all the rows. No further
restriction of $E$ is needed.

## 2. Joint law and signed replacements

Before choosing $S$, prescribe any fixed finite list $Z(t,r)$
of angles, for example $(A_0,A_1,U_0,U_1)$. For fixed $l\ge1$
take changes $P=(P_1,\ldots,P_l)$ whose coefficient vectors
are linearly independent over the rationals at each record
on $E$. Disjoint nonempty deletions suffice. Then for every
continuous test $J$ on the product torus,
$$
 \mathbb E_t\sup_{P,\,|f|\le1}
 \left|\mathbb E_r\mathbf1_E f(\mathcal R)
     \left(J(Z,P)-\int_{\mathbb T^l}J(Z,y)\,dy\right)\right|=o(1).
 \tag{2}
$$
Here $\mathbb T=\mathbb R/\mathbb Z$ has uniform probability,
and $f$ too can be chosen separately at each start. The same
sets $S$ work in the sense of (1), for all fixed $l,J$.
If $A_i$ is included in $Z$, we may replace each $P_j$
by $A_i-P_j$ in (2) by changing the test function.

In particular, include in $Z$ any fixed number of prescribed
replacement turns. Each can be an arbitrary signed sum of
other complete inputs at their actual positions, varying with
the start and row. The prescriptions can use the whole original
table and the full selection of $M$ marks, made before $S$ is
chosen. At each start choose a replacement $B$ from this menu
as a function of the record. Both conclusions of §1 apply to
$A_i-P+B$, uniformly in this choice. Indeed test (2) with the
corresponding exponential for each menu entry, using $f$ to
restrict to its selection event. Sum the bounds and add the
negligible mean probability of $E^c$, where the trial is
unchanged. The menu cannot be chosen afterwards to include
each deletion as its own replacement.

## 3. Proof by disjoint groups of indices

Take $J(Z,P)=e(\nu\cdot Z+\lambda\cdot P)$ with fixed
integer vectors and $\lambda\ne0$. Partition the indices
into $n=\lfloor M/k\rfloor$ disjoint groups of $k$ indices
each, leaving fewer than $k$ unused. In normalized space
on $(t,r)$ take
$$
          F=e(\nu\cdot Z),\qquad
          v_a=\mathbf1_E\overline{f_a(\mathcal R_a)}
                                  e(-\lambda\cdot P_a)
$$
for each group $a$, with $P_a$ the vector of $l$ changes
on that group. Independently in each group optimize (2),
including over the disclosure. The inner suprema can be
approached simultaneously for every start. Absorb rotations
depending on $t$ into $f_a$ so that $\langle F,v_a\rangle$
gives the resulting mean of the absolute correlations.

Uniformly for $a\ne b$ we have $|\langle v_a,v_b\rangle|=o(1)$.
Indeed combine the two records in each block. The residue
modulus is their lcm, at most $X^{.02}$, and the two messages
together have $\exp(o(w))$ possibilities. The coefficient
vector in $\lambda\cdot(P_a-P_b)$ is nonzero on every
successful record by independence within each group and
disjointness between groups. Its entries are bounded by
$\sum_j|\lambda_j|$. Split by the largest common power of
two dividing them. There are boundedly many cases, determined
by the combined record at each start. In each, divide by
that power and use it as the fixed harmonic in
[Many Density (7)](paired-intact-many-density.md#8-conditional-uniformity-and-gains-on-the-whole-successful-set).
The divided vector has an odd entry. Off its case use any
admissible vector and take the averaging function zero.
This gives the required estimate after averaging over
blocks. The diagonal is at most one.

By the Gram bound,
$$
          \frac1n\sum_{a=1}^n |\langle F,v_a\rangle|^2
                            \le 1/n+o(1)=o(1).
$$
Indeed the largest eigenvalue of the Gram matrix is bounded
by its maximum absolute row sum. The estimate is uniform
in the partition. Applying it to a uniform random permutation
of the $M$ indices proves the same mean square bound over
uniform $k$-subsets. Markov and a slow diagonal over the
countably many fixed frequencies and dimensions give a
family of proportion $1-o(1)$ on which all those errors
tend to zero. Trigonometric approximation gives (2), since
the modes with $\lambda=0$ cancel. Equation (1) follows
by taking $Z=(A_0,A_1)$ and adding $\mathbb E_t\Pr_r(E^c)$.

## 4. Keeping almost all the indices for fixed coefficients

If each coefficient vector is fixed throughout the whole
scan, (2) holds on a single set of **$M-o(M)$** indices,
moving the supremum over $P$ outside the average over $t$.
The exceptional starts can now depend on the tested vector.
The other choices, including the optimizing functions of
the record at each start, remain unrestricted as in §3.

Indeed fix $\nu$ and a constant integer $C$. To each
nonzero $b\in[-C,C]^M\cap\mathbb Z^M$ attach the correlation
$$
 \sup_{\mathcal R}\mathbb E_t\sup_{|f|\le1}
  \left|\mathbb E_r\mathbf1_E f(\mathcal R)
                e(\nu\cdot Z+\textstyle\sum_j b_j P^{(j)})\right|
$$
where $P^{(j)}$ is the individual marked turn without its sign.
Only $O(\epsilon^{-2})$ such vectors can have this correlation
above any fixed $\epsilon>0$ at large scales. In the proof of
§3 take comparison vectors for each such $b$. Disjointness is
no longer needed, since $b-b'$ is a fixed nonzero vector of
height at most $2C$ whenever the two choices differ. Thus the
same off-diagonal estimate applies uniformly. If $n$ vectors
are exceptional, the Gram inequality gives
$\epsilon^2<1/n+o(1)$ when $n>0$, as claimed.

Remove one index from the support of every exceptional vector.
Take a slow diagonal over $\epsilon\downarrow0$, $C\uparrow\infty$
and $\nu$, keeping the number removed $o(M)$. On the retained
set every nonzero fixed Fourier combination of the allowed
independent changes gives a nonzero $b$ with bounded entries.
The same trigonometric approximation as in §3 finishes the proof.

## 5. Pruning within each record

A second way to keep $M-o(M)$ indices is to **fix the
disclosure** beforehand. At each pair $(t,\mathcal R)$
on success, one can then select indices to keep, as a
function of that pair only, so that (2) holds with the
supremum over changes inside the expectation over starts.
One can thus delete any nonempty subset of the retained
indices at the very same good starts. Alternatively the
retained set may be constant through the block if the
coefficient vectors are constant through the block as
functions of the record.

Indeed condition on the record on successful rows. For
each fixed $C$, at all but $o(1)$ probability of $(t,\mathcal R)$
on the scan and rows,
$$
       \max_{0\ne b\in[-2C,2C]^M\cap\mathbb Z^M}
       \left|\mathbb E\left(e(\textstyle\sum b_j P^{(j)})
                           \mid t,\mathcal R,E\right)\right|=o(1).
$$
Choose the maximizing $b$ as a function of the record at each
start, and let $f$ align these conditional means. As in §3,
split according to the common power of two and apply Many
Density (7) before Markov. Now apply the Gram argument of §4
to the pure units in conditional row space, at each such pair.
It removes at most $O(\epsilon^{-2})$ indices per test.
The same diagonal as in §4 gives (2), with arbitrary
retention on the exceptional pairs. For the version constant
through a block, condition on $(t_0,\mathcal R,E)$ instead,
average the last maximum over the advances, and use the Gram
argument in conditional space of rows and advances with one
constant rotation for each advance. These choices need not
be computable from the marks in isolation. They may use the
conditional means of the finite table when designing the
function of the record.

## 6. Replacing deletions by other marks

The following stronger form of (1) works on the original
$M$-mark list. Write $\sigma_0\in\{-1,1\}$ for the original
column sign and $n=\lfloor M/k\rfloor$. At each start and
record perform these operations on $E$.

* Delete any nonempty set of marks in $S$.
* Add one more copy of **any subset** of the other marks
  outside $S$ with their original sign.
* Optionally delete up to $q$ more marks outside $S$,
  disjoint from the added ones, for any prescribed $q=o(n)$.

All the conclusions of (1) hold uniformly and simultaneously
for these operations, including their signed gain conclusion.
The added marks can be completely unrestricted in number.
If no extra deletions are used, one may in particular replace
each removed input by another complete input with the same
sign, provided the added inputs are distinct and outside $S$.

Indeed for a group $a$ in §3 write $Q_a$ for the total turn
subtracted, and $u_a$ for its vector of coefficients after
factoring out $\sigma_0$. Each $u_a$ has at least one positive
entry in its own group and at most $q$ positive entries outside.
Use $v_a=\mathbf1_E\overline{f_a} e(Q_a)$, with $F=e(A_i)$.
For a pair of groups the difference $u_a-u_b$ may vanish
on part of the record. On the complement of this event the
argument of §3 gives correlation $o(1)$, by including the
indicator of inequality in the averaging function. On every
successful row at every start at most $q+1$ groups can have
the same vector, since any such vector must have a positive
entry in each of those groups. This remains true if the
record is different in each group. Consequently
$$
      \left\|\frac1n\sum_a v_a\right\|_2^2
                          \le (q+1)/n+o(1).
$$
After aligning the correlations separately as in §3, Cauchy
bounds their mean by $o(1)$. Averaging over permutations
and applying Markov proves the claim. The finite menu of §2
can still be used in addition by the same proof with $F$
replaced by its product with each menu phase.

## 7. How many arbitrary replacements can be offered

Suppose the extra message has at most $\exp(O(M\ln m))$
possible values. For (1), allow the menu of §2 to have
$L=o(n)$ entries, $n=\lfloor M/k\rfloor$, all prescribed
before $S$. Its entries may themselves be arbitrary arrays
of angles on starts and rows. The choice from this menu can
still depend on the record at each start. The conclusions of
(1) continue to hold. This also works with the unrestricted
additional copies in §6, with no extra deletions there.

For the proof, in §3 the off-diagonal correlations at any
fixed test frequency are $O(1/n)$. Indeed the total logarithmic
cost for the list and two messages in
[Many Cofactors §§3–4](paired-intact-many-cofactors.md#4-averaging-over-advances)
is $O(M\ln m)=O(w/n^2)$. Use the exceptional-row bound
$O(\exp(-\eta^2 w/5))$ there with $\eta=C/n$ for a sufficiently
large constant $C$. The product error is still negligible
since the estimate (7) there and its proof in Many Density
are uniform in this parameter. This proves the stated rate,
including after restriction to any event of the combined
record at each start.

Let $B_j$ denote menu entry $j$. Write $v_a$ as in §6
and $j_a$ for the chosen menu index at each start and
record of group $a$. Put
$$
        W_j=\frac1n\sum_a v_a\mathbf1_{j_a=j}.
$$
The mean of the aligned correlations across groups is at most
$$
  \left|\sum_{j=1}^L\langle e(A_i+B_j), W_j\rangle\right|
             \le \left(L\sum_{j=1}^L\|W_j\|_2^2\right)^{1/2}
             \ll\sqrt{L/n}.
$$
Indeed after summing the squared norms the off-diagonal
terms are correlations of $v_a,v_b$ restricted by
$j_a=j_b$. This is a single indicator of the combined
reports. The diagonal contributes at most $1/n$.
The same averaging over permutations proves the claim.

For changes in §2 the argument also proves (2) with $P$
replaced by $P-B_j$, now using one menu of $L$ prescribed
$l$-tuples and selecting the tuple as a whole. At a fixed
Fourier test use $e(\nu\cdot Z-\lambda\cdot B_j)$ in the
display and the $v_a$ of §3. The same diagonal for fixed
tests works with these menus prescribed in advance.

This scale of menu size is sharp for obtaining the joint
test (2) with menu replacements on a proportion $1-o(1)$
of sets. For $L\sim c n$ with $c>0$, offer the individual
marked turns with their original sign at $L$ fixed indices.
A uniform $k$-subset intersects those indices with probability
$1-e^{-c}+o(1)$, by the product formula for the probability
of avoiding them. On every intersecting set a single change
can then be exactly undone. In (2) use the test comparing
the resulting angle to the intact angle, whose difference
is identically zero. The obstruction concerns arbitrary
menus, which can include the very input being deleted.
It does not give an obstruction for disjoint replacements
as in §6.
