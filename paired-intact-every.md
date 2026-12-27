# One exceptional mask across every gap and every individual step

Use the full physical scan and trials of [the disjoint calculation](paired-disjoint.md), with both original lengths and all $N$ rows. Fix $J=\lfloor c\sqrt m\rfloor$ for sufficiently small fixed $c>0$. A mask $S$ deletes the proper divisors in the [dyadic bands](paired-intact-bands.md) with indices in $S\subset[J,2J]\cap\mathbb Z$, keeping all the original cofactor conditions on the remaining divisors. The empty mask is the true uncut trial. One may also use the initial band $1<d\le2^{J-1}$ as an independent choice. Use $C_{i,S}$ for the finite cosine means. This strengthens the simultaneous part of [the common exception result](paired-intact-cross.md) to every prime step. The possible exception can be taken common to the two results, as explained in §6.

**Theorem.** At every sufficiently large scale, apart from at most **one mask in the entire cube**, for **each** legal strict gap and **each** legal step there are $\gg X$ starts where
$$
                       \max_{i=0,1} C_{i,S}<.8319.             \tag{1}
$$
The mask exception is common to all gaps and steps. The successful starts can depend on the mask, gap and step. The two means beat their respective omitted means by more than $.003$ for large scales, since the full omitted means are $\rho+o(1)$ with $\rho=\exp(-1/(8\ln2))$ and the removed omitted part costs $O(2^{4J-L})$.

The result uses the signs of the two actual projections. It does not assert the same threshold for the remote modulus. The empty mask could still be the unique exception.

The key bound is less than $1/4$ bit of conditional entropy per spatial increment and ordinary advance. We condition on the actual omitted phases. At vertices where an omission has a uniform angle we charge the probability of passing at least one adjacent projection test. Elsewhere we use [the inactive-position bound](paired-intact-inverse.md). All logarithms in the proof are natural. Angles are in radians.

## 1. Four patches and one conditional Haar identity

Suppose two distinct masks $S_1,S_2$ each have a gap $G_i$ and step $h_i=p_i h_0$, $h_0=2\Pi$, such that (1) holds on only $o(X)$ starts. We argue on this contrary sequence. Use $I_0=[2.557X,2.558X]$ and the patches $I_0+dG_{3-i}$ for trial $i$ and $d=0,1$. All lie a fixed positive fraction of $X$ inside the scan since $G_i\le.075X$.

Choose large fixed integers $n,T$. Take
$$
 V=\{a p_1+b p_2:0\le a,b<n\}
$$
for distinct primes and the single path $\{a p_1:0\le a<n\}$ otherwise. In the first case all indices are distinct for large $m$. In each direction we have separate paths with $n$ vertices and $n-1$ edges. Put $R=2h_0\prod p$ over the distinct tested primes. Take $y$ uniform in $I_0$, $0\le k<X^{.2}$ uniform integral independently, $y'=y+Rk$. For each patch and vertex take the base
$$
           s=y'+dG_{3-i}+v h_0,\qquad v\in V .
$$
Write $Z_i,Z_i^\infty$ for the raw finite length-$L$ and complete lists, **before** taking the gap difference, with mask $S_i$. Use vertex angles
$$
 U_{i,d,v}=2\pi\Delta_{G_i} Z_i^\infty(s),\qquad
 w_{i,d,v}=2\pi\Delta_{G_i}(Z_i-Z_i^\infty)(s)
                                  \pmod{2\pi}.
$$
All vertices and patches use the same $y,k$. Let $\Theta_v=U_{1,1,v}-U_{1,0,v}-U_{2,1,v}+U_{2,0,v}$. This is exactly the signed band sum with $\Delta_{G_1}\Delta_{G_2}$ applied at $y'+v h_0$.

Work in a subsequential joint weak limit at fixed $n,T$, including all the unit variables below and any required fixed ordinary advances. We use the following facts.

* The vector $\Theta$ has independent Haar entries conditional on all $w$ and all the coefficient variables defined on **untranslated** $y$ below. Use the least-column argument in [the common exception proof, §4](paired-intact-cross.md) in the variable $k$. Here are the adaptations. Keep the first $20J$ slots at all columns and $\lceil5\log_2m\rceil$ slots after $L$, including all their valuation records as in that proof. Apply the coupling with $X^{.2}+O(1)$ choices of $k$ and stride $R$. The extra step primes in the stride are at most two in number. They remove at most two positions at the chosen base among the first $2J$ slots, since each such prime exceeds $2J$. The compulsory-part bound at this base holds on average in $y$, by the same first-moment argument. For every nonzero Fourier vector take its least active $v$. The base slots there are isolated from every other active early column since the gaps and $h_0$ exceed $20J$. The signed band estimate applies regardless of overlaps elsewhere. The conditional mean of that character given the low-prime records thus tends to zero in mean absolute value over $(y,k)$. This remains true after multiplying by any bounded test of $y$ and independent row draws. The omission turns are approximated from the records through $m^4$ on the late slots and $y$, just as in §5 of the common exception proof. Freezing the numerical prefactor before the translation costs $O(2^{-L}RX^{.2})=o(1)$. Finite Fourier approximation gives the stated independence in the limit.
* On **each single path of each patch** the $w_j$, indexed by vertices $j=0,\ldots,n-1$, are independent with law $\beta\delta_0+(1-\beta)\mathrm{Haar}$, $\beta=\sqrt\rho$. This law holds conditional on the untranslated coefficient variables. Use [the omission law at translated vertices](paired-intact-many.md#1-the-vertices-on-the-common-progression) in $k$. The extra stride primes exceed the active range and cost $O(X2^{-L}/m^3)=o(1)$ deterministically. The path translates respect the noncollision condition by legality of this step. In particular $|G_i+(j-j')h_i|>3m$. The calculation is uniform in the original $y$, with $X^{.2}$ samples, and the low bands have negligible omissions. No independence across paths or patches is required.
* At ordinary advance $t$ the complete angles are exactly $2^t U$. On the fixed paths the omitted angles are $2^t w$ in the limit. The latter follows by the entering-slot estimate of [the threshold proof §2](paired-intact-threshold.md), or by averaging the chord cost of each incoming term over $y$. The successors for the finite remote averages use the same estimate over the original rows.

All these assertions concern only boundedly many vertices. The coupling modulus has logarithm $O_n(J^2)$, so $c$ can be chosen sufficiently small after fixing $n$. The quantitative contradiction below takes $n,T$ sufficiently large constants before sending the arithmetic scale to infinity.

## 2. What the absence of a crossing gives on one path

Suppress the patch and trial indices. Let $M(s)$ be the complex finite remote mean before applying a reference phase, averaging the $N$ shifted finite edge values. For edge $j$, joining vertices $j,j+1$, put
$$
 X_{j,t}=2^t(U_{j+1}-U_j),\qquad
 Y_{j,t}=X_{j,t}+2^t(w_{j+1}-w_j)\pmod{2\pi}.
$$
The complex coefficient at the actual base $s_j+t$ is unchanged in the limit upon replacing $y'$ by $y$ since $|M(z+2h)-M(z)|\le2/N$. On this path write $m_{e,t}e^{i\sigma_{e,t}}$ for that limiting coefficient on parity $e=j\bmod2$. Draw an independent uniform $r\in[N,2N)$ common on the path. Write $m'_{e,t}e^{i\gamma_{e,t}}$ for the coefficient at the corresponding **preceding** base with shift $-2rh$, again using untranslated $y$. Include these data at all fixed subsequent times in the limiting coefficient variables. For every such time the contrary assumption and the $O(1/\ln m)$ uniform length-$m$ reference tail give, for $b=.8319$,
$$
 m_{e,t},m'_{e,t}\ge b,\quad
 r_{e,t}=\arccos(b/m_{e,t})<.59,\qquad
 \min\{d(X_{j,t},\sigma_{e,t}),d(X_{j+1,t},\sigma_{e,t})\}\le r_{e,t}
                                                              \tag{2}
$$
for each adjacent pair of edges with first parity $e$. Here $d$ is circular distance. The distributions of each parity's current and preceding coefficients are the same, also jointly over any fixed times. The two parities have the same marginal law. Indeed all these shifts cost $o(X)$ at the boundaries of the patch.

We use the exact averaged identity
$$
 \mathbb E\Re\{a\,e^{i Y_{j,t}}\}
     =\mathbb E\Re\{a\,m'_{e,t} e^{i\gamma_{e,t}}\}             \tag{3}
$$
for any continuous function $a$ of the preceding coefficient sequence alone. To see it first replace the untranslated preceding coefficients by the ones using $y'$ at cost $o(1)$ by sliding. Change variable to the physical source $s_j-2rh$, with $o(1)$ boundary cost, and then average over $r$. This gives exactly the remote mean at the indicated time. No independence is asserted for $Y_{j,t}$. We also use (3) at $t+1$ with the same $a$.

### Shadowing on the same parity

Set $\delta_{e,t}=\arg \exp(i(\sigma_{e,t+1}-2\sigma_{e,t}))$ and $\delta'_{e,t}$ similarly for $\gamma$. Both are smaller than $.364$ in absolute value. Indeed centering the squared finite row values gives $|M(z+1)-M(z)^2|\le1-|M(z)|^2+o(1)$, so the cosine of the direction error is at least $(3b^2-1)/(2b^3)$.

Each sequence $\sigma$ has a doubling orbit $\psi$ with
$$
 \sigma_t=\psi_t+\epsilon_t,\qquad
 \epsilon_t=-\sum_{l\ge0}2^{-l-1}\delta_{t+l}.
$$
The same orbit works for $\gamma$ on the same parity. To see this, insert intermediate positions between the two bases by dividing $r$ into $32$ integral steps of size at most $N/16+1$ in row units. Each corresponding sequence also has modulus at least $b$ at every fixed advance in the limit, by translating the contrary assumption. Consecutive complex coefficients differ by at most $1/8$ by sliding, hence consecutive angles by less than $.16$. The corresponding shadow orbits stay within $.16+2(.364)<2\pi/3$ forever and therefore coincide by doubling. These intermediate coefficients can all be taken on untranslated $y$. Countably many times are legitimate by diagonal extraction, or by letting the number of extra fixed times tend to infinity.

Let $u=.65$ and set the test directions
$$
                  \zeta_{e,t}=\gamma_{e,t}-u\delta'_{e,t}.
$$
Use real lifts of $\sigma_e-\zeta_e$ at each time given by
$z_e=\epsilon_e-\epsilon'_e+u\delta'_e$. Averaging over the two parities and over the limiting law,
$$
            \mathbb E z_e^2\le (2+u)^2\mathbb E\delta_e^2 .     \tag{4}
$$
This uses Minkowski and the identical laws of the errors at every fixed time. We omit the index $t$ where unambiguous.

Call a time overlapping when $d(\sigma_0,\sigma_1)\le r_0+r_1$. There define $d_e$ modulo $\pi$ by
$$
                 d_e=\sigma_e-(\zeta_0+\zeta_1)/2\pmod\pi,
                       \qquad |d_e|\le\pi/2 .
$$
If $\Delta$ is the signed shortest difference $\sigma_0-\sigma_1$, representatives before reduction are $(z_0+z_1\pm\Delta)/2$. Thus
$$
 \mathbf1_{\rm overlap}\frac{d_0^2+d_1^2}{2}
        \le\frac{z_0^2+z_1^2}2+\frac{r_0^2+r_1^2}2.            \tag{5}
$$
In particular (4) pays for the angular discrepancy without requiring the two spatial parities to have the same shadow orbit.

## 3. A reverse probability on the dyadic bits

Use the constants
$$
 s=1.398,\quad a=.97,\quad
 g=\frac{s\tanh(sa)}{4a}=.315442155\ldots,\qquad
 f=\ln\cosh(sa)-(2a^2-1)g=.449040570\ldots .
$$
For an edge at a time put $x=Y_{j,t}-\zeta_{e,t}$. Given the next complete edge, the two inverse branches differ by $\pi$. Give a branch weight
$$
     Q(x)=\tfrac12\exp(s\cos x-f-g\cos2x).
$$
Their sum $B(x)=\cosh(s\cos x)\exp(-f-g\cos2x)$ is at most one by the tangent bound for $\ln\cosh(s\sqrt y)$ in $y$ at $y=a^2$. The corresponding normalized probability of the branch is
$$
             P(x)=(1+\exp(-2s\cos x))^{-1}\in(.0575,.9425).
$$

Condition on all the $w$ and coefficient variables, collectively $\mathcal R$. Use $T$ successive inverse draws along each edge separately, starting at an arbitrary terminal point, multiplying the weights $Q$. The expected negative log weight of the actual path per edge-time is
$$
 \ln2+f-\mathbb E\left[
       s m_t\cos(u\delta_t)-g m_{t+1}\cos((1+2u)\delta_t)
                         \right].
$$
Indeed apply (3) first to $e^{-i\zeta}$ and then at the next time to $e^{-2i\zeta}$, and use the equality of preceding and current laws. The sign of the displacement in $\zeta$ is important. The last cosine has argument $2.3\delta$.

By $m_t=b/\cos r_t\ge b(1+r_t^2/2)$ and stationarity, this cost is at most
$$
 \ln2+f-(s-g)b-.434\,\mathbb E r^2-.408\,\mathbb E\delta^2 .
                                                               \tag{6}
$$
In detail the coefficient of $\mathbb E r^2$ saved is at least $b(s\cos(.364u)-g)/2>.434$. That of $\mathbb E\delta^2$ is at least
$$
 b\left[g\frac{1-\cos(2.3\cdot.364)}{.364^2}-su^2/2\right]>.408 .
$$
These inequalities and $f-(s-g)b+\tfrac34\ln2<.06833$ follow directly by the Taylor bounds at the indicated arguments.

### How the log mass of the restrictions improves (6)

Write $H_T$ for the conditional entropy given $\mathcal R$ of the first $T$ binary digits of the complete edge angles divided by $2\pi$, taken jointly along this path. To use a finite alphabet also record $k$ extra digits on each edge at cost $k\ln2$ each. Given these terminal digits, round down the point at time $T$ to that grid and draw the inverse bits. Every actual word still satisfies the tests with radii enlarged by $2\pi 2^{-k}$. The log weights change by $O(n2^{-k})$ in total because the error contracts geometrically backwards. Hence
$$
 H_T\le (n-1)k\ln2+\mathbb E\sum_{j,t}-\ln Q(x_{j,t})
              +\mathbb E\ln Z+O(n2^{-k}),                    \tag{7}
$$
where $Z$ is the total product weight of the union over witness assignments consistent with the original arcs, allowing the enlarged radii only after fixing the assignment, or any upper bound uniform over terminal states. In particular a pair of disjoint original arcs cannot be assigned to the same edge even if rounding would create overlap. This follows by comparison with the normalized weights on the restricted words, conditionally on the terminal digits and $\mathcal R$. Below we bound $-\mathbb E\ln Z$. The enlarged radii cost $o_k(1)$ per edge-time in these bounds, using the explicit radius margins in §5. The order of parameters permits $k$ large followed by $T\gg k$. Here $k$ is a precision parameter unrelated to the earlier random translation index.

## 4. Omission centers and adjacent tests

On the path, call a vertex active if $w_j\ne0$. These indicators are iid Bernoulli with parameter $\alpha=1-\beta$. Select active interior vertices from left to right unless their immediate predecessor was selected. The incident pairs of edges of selected vertices are disjoint. In the limit of long paths the following are densities in expectation.
$$
 \begin{array}{ll}
 \text{selected} & A+B_*=\alpha/(1+\alpha)=.0793785\ldots,\\
 \text{selected with two inactive neighbors} &
                    A=\alpha\beta^2=.0719950\ldots,\\
 \text{other selected} & B_*=.0073834\ldots .
 \end{array}
$$
The first follows by the recursion $p_j=\alpha(1-p_{j-1})$. The second pattern is always selected. These statements hold on either parity separately and conditionally on the coefficient data. End effects are $o_n(1)$.

Use the test (2) centered at each selected vertex. At overlapping times put $r=r_e$ where $e$ is the parity of its left edge, allowing the vanishing enlargement in (7). For an angular center $v$, write
$$
 p_r(v)=\max_{d(x,v)\le r}P(x),\qquad B_r(v)=\max_{d(x,v)\le r}B(x),
$$
and let
$$
 F_r(v,w)=\max\{p_r(v)B_r(v),p_r(w)B_r(w),
    B_r(v)B_r(w)(p_r(v)+p_r(w)-p_r(v)p_r(w))\}.
$$
The total reverse weight for the two edges to pass is at most $F_r(v,w)$, with $v,w$ the target angles of their respective $x$ variables. If only one edge is eligible, at most one of its two roots works. If both are eligible, use the union probability under the two independent normalized draws and multiply by the two normalizing masses. This is uniform in later values of the edges. Thus it multiplies over the times even though the omission angles evolve deterministically.

For the first selected type, at any one time the two centers are
$\sigma_e-\zeta_e+W,\sigma_e-\zeta_{1-e}-W$ with $W$ uniform modulo $2\pi$. For the other selected type they are independent uniform, because at least one of the neighbors also has an independent Haar omission. This remains true given the active indicators, with no claim of independence across pairs. Define
$$
  L(r,d)=-\int_{-\pi}^{\pi}
           \ln F_r(d+w,d-w)\,\frac{dw}{2\pi}.
$$
The function is even in $d$ with period $\pi$. For independent uniform centers the corresponding expected cost is $(2/\pi)\int_0^{\pi/2} L(r,d)\,dd$. Section 7 proves for $0\le r\le.60$ that
$$
 L(r,d)\ge .797-.85r-.80d^2\quad (|d|\le\pi/2),\qquad
 \frac2\pi\int_0^{\pi/2}L(r,d)\,dd\ge.474-.70r .              \tag{8}
$$

At a disjoint time the two witness arcs are disjoint before any rounding. A given edge cannot serve both adjacent tests, since their centers have opposite spatial parities. Thus choices of left or right witnesses have no adjacent right-then-left pattern. There are at most $n$ choices of the dividing point and all but one edge are assigned an arc. In (7) take a union over these assignments and enforce them on selected edges alone. This costs at most $\ln n$ per time and the one free edge costs $O(1)$. On each assigned selected edge its incident omission difference is uniform given the active indicators. Its expected negative log cost is at least
$$
  \mathbb E\min_{d(x,W)\le.60}[-\ln Q(x)]
       \ge \ln2+f-\frac{2s\cdot.60}{\pi}>.60 .
$$
Indeed $-\ln Q$ decreases as a function of $\cos x$ since $4g<s$. At the minimizing folded argument $(|W|-.60)_+$ the expected cosine is $(.60+\sin(.60))/\pi$ and the expected double cosine is $(.60-\sin(1.20)/2)/\pi\ge0$.

The expected cost remains valid with $o_n(1)$ loss per edge even for the best dividing point chosen using the omissions. Conditional on indicators and coefficient data the costs of the forced edges of each orientation are bounded, and those on either parity involve disjoint endpoints and are independent. The maximal discrepancy of the two prefix sums on either parity is $O(\sqrt{n\ln n})$ in expectation by Hoeffding and a union bound. Consequently the two forced edges per selected vertex more than pay both constants in (8) at disjoint times. We may set $d_e=0$ there. This argument enforces nothing extra on the unused edges, whose adjacent tests are kept at every time.

## 5. Total entropy bound for the path

On the spatial edges outside the selected pairs keep all the tests (2) for which both edges are outside. Use the normalized probabilities $P$ and bound their extra normalizing masses by one. By [the inactive-position argument](paired-intact-inverse.md) the cost in $-\ln Z$ on these sites is at least the sum over surviving adjacencies and times of
$$
 c(r)=
 \begin{cases}
 .01390&r<.196,\\
 .01089&.196\le r<.392,\\
 .00733&r\ge .392
 \end{cases}
$$
up to $O(n)$ at time endpoints. The slightly lowered radius cutoffs allow the enlarged arcs of (7) for all large $k$. Each selected pair removes at most three adjacencies. The expected survival fraction at either parity is at least $1-3(A+B_*)-o_n(1)>.76-o_n(1)$, independently of the coefficient data. This part and the selected-pair costs multiply because they concern disjoint spatial edges in the reverse draws.

Combine (4), (5), (7), (8) and the inactive bound. The angular loss from the selected pairs is at most
$$
     .8A\left(\mathbb E r^2+(2.65)^2\mathbb E\delta^2\right).
$$
The $\delta^2$ term is absorbed by (6), since $.8A(2.65)^2<.405$. After using $.07199<A<.072$, $.00738<B_*<.00739$, the remaining saving per edge-time beyond $\ln2+f-(s-g)b$ is at least the expectation of
$$
 .07199\cdot.797+.00738\cdot.474+.76c(r)
       +(.434-.8\cdot.072)r^2
       -(.85\cdot.072+.70\cdot.00739)r .                       \tag{9}
$$
This exceeds $.06850$ on all three ranges, by minimizing the quadratic on each. Thus
$$
 \frac{H_T}{(n-1)T}
 \le \frac{\ln2}{4}-.00017+o_n(1)+o_k(1)+O((k+1)/T).
                                                               \tag{10}
$$
The expectation in (9) uses the common marginal over the two parities and all ordinary times.

## 6. The contradiction

The first $T$ digits of the $|V|$ entries of $\Theta$ have entropy $T|V|\ln2$ conditional on $\mathcal R$. For each of the four fields, the vertex angles at precision $T$ can be recovered up to $O(1)$ choices per vertex by using the edge words in its own direction and the first vertex on each path. Specifically, give each edge and path origin $\lceil\log_2 n\rceil+3$ extra low bits at cost $O(|V|\ln n)$ per field. The accumulated rounding error is then at most $2^{-T}/8$ turns along a path. Combining the four fields likewise costs $O(|V|)$ extra bits for the final rounded $\Theta$. Each field has $|V|/n$ path origins. Subadditivity and (10) therefore give
$$
 \ln2\le \frac{4\ln2}{n}
       +4\left(\frac{\ln2}{4}-.00017+o_n(1)+o_k(1)
                                     +O((k+1)/T)\right)
       +O((\ln n)/T).
$$
Choose $n,k$ sufficiently large then $T$ sufficiently large for a contradiction. As usual a uniform positive proportion follows by excluding a sequence of two failures with the proportions tending to zero. This proves (1) with one common mask exception.

To keep the exception common with the individual assertions of
[the cross-gap estimate](paired-intact-cross.md), take $c$ small
enough for both arguments and the implied count in (1) no larger
than $.0007X$. If a mask fails a conclusion of that estimate,
every other mask has at least $.0007X$ starts with both means
below $.58$ at every gap and step. That mask can serve as the
sole possible exception here too. If no mask fails there, only
the exception in the present proof is needed.

## 7. Integer certificate for the single-clock loss

Run [the checker](experiments/paired_intact_every.cpp) from the repository root.

    c++ -std=c++17 -O3 experiments/paired_intact_every.cpp -o /tmp/paired_intact_every
    /tmp/paired_intact_every

It prints the lower bounds $7982,4778$ in units $10^{-4}$ for the constants in (8). Here are details for checking the rounding. Put $M=2048$, $\Delta=\pi/M$. Partition $w\in[0,\pi]$ and $d\in[0,\pi/2]$ into cells of width $\Delta$. Symmetry gives the full $w$ average. With cells indexed by $w_0,d_0$ from zero, the midpoint arguments in units of $\Delta$ are $w_0+d_0+1$ and $w_0-d_0$ after reflection. For $h\Delta\le r\le(h+1)\Delta$ enlarge both midpoint radii to $(h+2)\Delta$ and use the left endpoints for the positive corrections $.85r,.70r,.8d^2$. The $400$ radius cells include $.60$.

Fold angles into $[0,\pi]$. The largest $P$ on such an interval is at its left endpoint. For $J(x)=-\ln B(x)$ take the smallest lower grid bound throughout the interval and subtract $.0001$, capped below at zero. This covers the continuous minimum since $|J''|\le 4g+s+s^2<5$, all interval endpoints are grid points and $5\Delta^2/8<.0001$. The arrays of negative log probabilities give the required minimum over the three upper bounds in $F$ after taking negative logs, rounding down at every sum divided by the number of cells.

The integer scale is $10^{14}$. The cosine and exponential Taylor polynomials use terms through degree 40 at arguments of absolute value at most $\pi$. Per-term errors from the recursion are bounded by $2 i e^\pi 10^{-14}$ at step $i$, already sufficient with the Taylor remainder. The fixed $f,g$ in the checker differ from the true constants by less than $10^{-8}$. The displayed decimal enclosures can be checked from the same exponential series and the logarithm series in $(x-1)/(x+1)$. Thus adding $10^{-6}$ to the computed $P,B$ covers all rounding errors, including the error below $10^{-14}$ in $\pi$. For the negative log of an upper probability bound the checker uses the largest integer $l$ whose rounded-down $(1-10^{-4})^l$ still dominates this upper bound. This is a lower bound in units $10^{-4}$, and probabilities may first be capped at one. All products before rescaling use 128-bit arithmetic where needed.
