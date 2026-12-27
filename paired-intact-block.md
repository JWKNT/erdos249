# A comparison on half the starts, or a value tending to zero

Use [the same-start comparison](paired-intact-point.md) at the
original cutoffs $L,m$. The gap $G$, step $h$, pairing and all
$N$ rows are fixed. Put
$$
 B=\ln m,\qquad D=\lceil\log_2(8B)\rceil,\qquad
 \rho=\exp(-1/(8\ln 2)),\qquad
 E_i(t)=\mathbb E_r[1-\cos(2\pi(A_{r,i}(t)-U_{r,i}(t)))].
$$
Here $C_i,C_i^o$ are the actual and true omitted cosine means.
Every comparison is at frequency one with the same start for
both means.

**Theorem.** Fix any interval $[a,b]$ of $5Nh$ consecutive
starts in the scan. Retain each reference $i$ for which
$$
                       \min_{a\le t\le b}C_i(t)>500/B.
$$
Every excluded reference thus has a gap $C_i^o-C_i\ge\rho-o(1)$
somewhere. If any reference remains, put
$$
             J=[a+(2D+2)h,\,a+Nh-(2D+12)h)\cap\mathbb Z .
$$
One of the following holds simultaneously for the retained references.

1. All individual phases agree with their omissions on $J$.
2. Both strict signs of $C_i^o-C_i$ occur, each on
   $(1/2+o(1))|J|$ common starts. The gaps are exponentially small.
3. In **every** block of $D$ consecutive starts in $J$, on all
   but $O(\ln\ln B)$ common starts,
   $$
        C_i^o(t)-C_i(t)=(\rho+o(1))E_i(t),\qquad
                        E_i(t)\ge (\ln B)^4/B.                \tag{1}
   $$
   On every such block $I$ we also have
   $$
       \sum_{t\in I}(C_i^o(t)-C_i(t))
          =(\rho+o(1))\sum_{t\in I} E_i(t),\qquad
                        \sum_{t\in I}E_i(t)\ge 1/5.          \tag{2}
   $$
   At one common start in each such block the gap is greater
   than $.3529$ for **both** references, even if only one was retained.

Thus each reference separately has a value at most $500/B$
or an exact non-strict comparison on at least $(1/2-o(1))|J|$
starts. The first case would imply rationality. We cannot
exclude it.

## 1. A periodic approximation to all the rows

Use $d(s)=D_\infty^s(0)\bmod 1$, so $d(s+1)=2d(s)$ on the
circle and
$$
     A_{r,i}(t)-U_{r,i}(t)\equiv d(t+2rh)-d(t+ih)\pmod1.
$$
Choose one retained reference $i_*$. By the
[moving arc argument](paired-bootstrap.md#2-moving-arcs-and-gaps),
for every $a+i_*h\le s\le b+i_*h-2Dh$ the points
$$
                d(s+2jh),\qquad 0\le j\le D
$$
lie on an arc of width at most $1/2-1/(\pi B)$.
Indeed write $M(t)=\mathbb E_r e(D_L^t(2r))$, $e(x)=\exp(2\pi i x)$.
This mean changes by at most $2D/N$ under the indicated
translations, and the reference tail costs at most $120\pi/B$
in projection. Thus for any retained reference $i$,
$$
 \Re(M(t)e(-d(t+(2j+i)h)))>100/B
                  \quad(a\le t\le b-2Dh,\ 0\le j\le D).       \tag{3}
$$
The moving arc argument gives two labels $j,j+p$ with
$p\ge1$, $j+p\le D$ and
$$
 u=a+(i_*+2j)h,\qquad
 \|d(u+2ph)-d(u)\|\le 2^{D-(b-a-2Dh)} .
$$
Round $(2^{2ph}-1)d(u)$ to the nearest integer and divide by
$2^{2ph}-1$ to obtain $\xi$. For $s\ge u$ put
$y(s)=2^{s-u}\xi\bmod1$. This model has period dividing $2ph$,
and
$$
 \|d(s)-y(s)\|\le\frac{2^{s-u+D-(b-a-2Dh)}}{2^{2ph}-1}
              \le 2^{-8h}\qquad(u\le s\le b-(2D+9)h).        \tag{4}
$$
This covers every reference and every remote evaluation for $t\in J$.

Let $q$ be the least positive period in steps of $2h$ of
$y(s)$. Thus $q\mid p$ and at every time the $q$ points
$$
            F_s=\{y(s+2jh):0\le j<q\}
$$
are distinct, since doubling permutes the residues of the odd
denominator. By the arc bound and (4) on a full period, these
sets at all times have width at most $1/2-1/(4B)$.

Write $Z_s=q^{-1}\sum_{v\in F_s}e(v)$ and
$\lambda_s=\mathbb E_r e(D_L^s(2r)-D_\infty^s(2r))$.
Uniformly on $J$,
$$
 \lambda_s=\rho+O(\ln B/\sqrt B),\qquad
                      M(s)=\lambda_s Z_s+O(B^{-10}).         \tag{5}
$$
The first estimate is the [omitted-prime law](paired-poisson.md#1-statements).
For the second use the [smooth class estimate](paired-smooth-means.md#1-bounds)
on the $q$ residue classes of $r$, with $q\le D<P$.
Each unnormalized omitted sum is $N\lambda_s/q+O(X^{o(1)})$,
and the model phase $e(y(s+2rh))$ is constant in each class.
This gives (5) by (4).

## 2. A small cluster and its previous time

Fix a retained $i$, and suppose $q>1$. Let $\Delta_s>0$ be
the length of the shortest arc containing $F_s$. We show
$$
                          \Delta_s\gg 1/\sqrt B               \tag{6}
$$
at **all** model times. For any local argument involving at
most $2D+2$ consecutive times and their $h$-translates we may
move the model by whole periods into $J$, and there use (3)–(5).
The model period is at most $2Dh$ and $|J|\sim Nh$.

Take a time $s$ of minimum width $\Delta$. First,
$\Delta\ge 1/(2B)$. Indeed the distance $v$ between any
two distinct labels follows $v'=\min(2v,1-2v)$ periodically,
with $v\le1/2-1/(4B)$. A positive minimum must come from
the second branch. We may suppose $\Delta<.001$.

If $i=1$, every point of $F_{s+h}$ is within $O(\Delta)$
of $y(s)$. To see this, take
$k=\lfloor\log_2(.001/\Delta)\rfloor\le D$.
For $0\le j\le k$,
$$
          |M(s+j)-\rho e(2^j y(s))|\le 2\pi\cdot .001+o(1)
$$
by (5). Therefore (3), (4) give $\|2^j(v-y(s))\|<.26$ for every
$v\in F_{s+h}$. There is no wrap in these doublings since
$3\cdot.26<1$, giving the claim.

Let $\zeta$ be one of the two square roots of $e(y(s))$.
At time $s-1$ the points $e(v)$ for $v\in F_{s-1}$ are
within $\pi\Delta$ of $\zeta$ or $-\zeta$, and both groups
are nonempty. A single group would put the whole set in
an arc of width $\Delta/2$, violating minimality.
Set $w=s-1+ih$. All points of $e(F_w)$ are within
$O(\Delta)$ of these same two directions, by the previous
paragraph when $i=1$.

Now (3) at $w$ with reference $i$ tests $M(w)$ against **both**
groups of $F_{s-1}$, since $F_{w+ih}=F_{s-1}$. By (4),
$$
 \frac{1}{B}\ll\Delta|M(w)|,\qquad
             |\Re(M(w)\overline\zeta)|\ll\Delta |M(w)|.
$$
On the other hand $Z_w=\gamma\zeta+O(\Delta)$ for a real
$\gamma\in[-1,1]$, the difference in proportions in its
two groups. Since $\Re\lambda_w>\rho/2$, (5) shows
$|\gamma|\ll\Delta+B^{-10}$ and then $|M(w)|\ll\Delta$.
This proves (6).

## 3. Quantitative comparison when $q>1$

When $\Delta_t<1/4$ it doubles at the next time. Take
$\eta=(\ln B)^3/\sqrt B$. By (6), any run below $\eta$ has
length $O(\ln\ln B)$. Between two such runs there are at
least $\log_2(1/(4\eta))$ times at or above $\eta$ since
the width must reach $1/4$ before the next drop.
Thus every $D$ consecutive times have $O(\ln\ln B)$ exceptions
to $\Delta_t\ge\eta$.

For $t\in J$ put
$$
        H_i(t)=1-Z_t e(-y(t+ih)),\qquad F_i^*(t)=\Re H_i(t).
$$
We have $|H_i|^2\le 2 F_i^*$ and, uniformly,
$$
 \begin{aligned}
      E_i(t)&=F_i^*(t)+O(B^{-10}),\\
      C_i^o(t)-C_i(t)&=\rho F_i^*(t)+
          O\left(\frac{\ln B}{\sqrt B}\sqrt{F_i^*(t)}+B^{-10}\right).
                                                               \tag{7}
 \end{aligned}
$$
Indeed the first line uses (4) and class sizes $N/q+O(1)$.
For the second, before taking real parts, the difference is
$$
 e(D_\infty^t(i)-D_m^t(i))
      \left(\lambda_t-M(t)e(-d(t+ih))\right).
$$
The prefactor is $1+O(1/B)$. Using (4)–(5) proves (7).

The endpoints of the arc of $F_t$ give
$F_i^*\gg\Delta_t^2/q$ by the triangle inequality for chordal
distances, since $F_i^*$ averages half the squared distance
to the reference. This proves (1) whenever $\Delta_t\ge\eta$.
For odd $q$ this holds everywhere for large $B$. Indeed at a
minimum below $\eta$ the proportions in Section 2 would give
$1/q\le|\gamma|\ll\eta+B^{-10}$, impossible.

Further,
$$
 F_i^*(t)\ge 1-|Z_t|\ge(1-|Z_t|^2)/2
     =\frac1{2q^2}\sum_{v,v'\in F_t}(1-\cos(2\pi(v-v'))).
$$
Each distinct pair has distance at least $1/(2B)$ at every
time. It must reach distance at least $1/4$ in every $D$
times by doubling. Summing gives
$\sum_{t\in I} F_i^*(t)\ge (q-1)/(2q)\ge 1/4$.
Since $D\ln B/\sqrt B=o(1)$, (7) proves (2).
Both (1) and (2) in fact hold for **both** references in
this case, since (7) tests against either direction.

### A fixed deficit somewhere in every block

At one common start in **each** block $I$ of (2),
$$
       C_i^o(t)-C_i(t)\ge \rho(1-1/\sqrt3)-o(1)>.3529,
                           \qquad i=0,1.                      \tag{8}
$$
Fix a retained index $i$. Two distinct labels in $F_{t+ih}$
reach distance at least $1/4$ in the first $D-1$ times of $I$,
since otherwise their initial distance at least $1/(2B)$
would double $D-2$ times. Use $t$ for such a time.

By (3)–(4), both points have positive projection on the
direction of $M(t)$, and both doubled points have positive
projection on the direction of $M(t+1)$. We claim that
$$
                \Re(M(t+1)\overline{M(t)}^{\,2})\le0.
$$
Otherwise the direction at $t+1$ differs from twice the
direction at $t$ by some $w$ in $(-1/4,1/4)$ in turns.
For either label take its centered offsets $v,v'$ from
the two respective directions. Both are in $(-1/4,1/4)$.
Since $2v-w-v'$ is an integer of absolute value less than
one, $v'=2v-w$. Subtracting the two labels' identities,
the difference of their offsets has doubled as a real
number. It was at least $1/4$ in absolute value and is
now less than $1/2$, a contradiction.

Thus $\Re(Z_{t+1}\overline{Z_t}^{\,2})\le o(1)$ by (5).
Averaging $(e(v)-Z_t)^2$ over $v\in F_t$ gives
$$
        |Z_{t+1}-Z_t^2|\le 1-|Z_t|^2 .
$$
Squaring yields $2|Z_t|^2+|Z_{t+1}|^2\le1+o(1)$.
At one of these two times $s$, (5) gives
$C_j(s)\le |M(s)|\le\rho/\sqrt3+o(1)$ for both $j$.
Since $C_j^o(s)=\rho+o(1)$, this proves (8).

## 4. The one-point case

Now suppose $q=1$. We have $y(t+2h)=y(t)$. If reference
one remains, (3)–(5) imply $\|y(t+h)-y(t)\|<.26$ for a
whole model period and hence forever. Doubling in this
interval forces zero, since $.26<1/3$.

Write $\beta=\operatorname{ctr}(d(u)-\xi)$ with $u$ as in
(4). The bound before the last inequality in (4) applies to
$2^{s-u}|\beta|$ as a **real** number. Consequently for $t\in J$
and each retained reference,
$$
   x_{r,i}(t)=\operatorname{ctr}(A_{r,i}(t)-U_{r,i}(t))
           =2^{t-u}(2^{2rh}-2^{ih})\beta .
$$
If $\beta=0$ the phases agree and
[the infinite phase formula](paired-disjoint.md#2-disjointness-and-exact-cancellation)
forces rationality. Otherwise these lifts have one common
sign and are $O(2^{-8h})$. The
[last-row sign proof](paired-intact-point.md#2-the-sign-of-the-last-omitted-row)
applies unchanged, since $J$ differs from its interval by
$o(Nh)$ starts. The last row dominates the Taylor expansion
as there, giving the second case.

The proof uses a lower bound on the observed means to obtain
the model. It gives no unconditional occurrence of a nontrivial
period or a nonzero $\beta$.
