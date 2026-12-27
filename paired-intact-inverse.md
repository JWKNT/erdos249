# Bounding the probability of adjacent projection tests

This supplies the bound for the remaining edges in [the every-step argument, §5](paired-intact-every.md). It uses the exact squaring of complete edges and arbitrary target angles. **No smallness of the target-angle advance errors is needed.** Write $\arg$ and angular distances in radians in this note.

## 1. A conditional bound

Take a path of consecutive spatial edges $j$, and retain any fixed subset of its edges called inactive. Write $\mathcal E$ for the spatial adjacencies $(j,j+1)$ with both edges inactive. Time runs from $0$ to $T-1$. Let the complete edge phases satisfy $F_{j,t+1}=F_{j,t}^2$ for unit complex $F_{j,t}$. Impose, for $(j,j+1)\in\mathcal E$, the tests
$$
  \min\{d(F_{j,t},D_{j,t}),d(F_{j+1,t},D_{j,t})\}\le r_{j,t},
               \qquad 0\le r_{j,t}<\pi/4,
$$
where $D_{j,t}$ is an arbitrary unit target and $d$ is angular distance. The targets, radii and inactive set must be fixed before the backward root draws. We may condition on any outside variables doing this, including omission phases, whenever the next hypothesis on the normalized integration law holds.

Suppose in this law the inverse roots of $F_{j,t+1}$ at each step are chosen independently for different inactive $j$ given all strictly later data, and each of the two roots has probability at least $p_0=.0575$. The terminal state $F_{j,T}$ is arbitrary, with the first inverse draw made at $T-1$. In particular this lower bound works for a pair of weights proportional to $e^{s x},e^{-s x}$ with $|s|\le1.398, |x|\le1$, since $(1+\exp(2.796))^{-1}>.0575$. We can equally draw a sign of an edge rotated by a known omission phase.

The probability of passing all the tests is at most
$$
    \exp\left(O(|\mathcal E|)-
       \sum_{(j,j+1)\in\mathcal E}\sum_{t<T}
                       c(r_{j,t})\right),
\qquad
    c(r)=
      \begin{cases}
        .01390 & r<\pi/16,\\
        .01089 & \pi/16\le r<\pi/8,\\
        .00733 & \pi/8\le r<\pi/4 .
      \end{cases}                                             \tag{1}
$$

In particular $c(r)\ge .01390-.079r^2$ or $c(r)\ge .01089-.024r^2$ on the whole range. If a density at most $.080$ of centers was used for disjoint active incident pairs, each pair deletes at most three spatial adjacencies. Thus per **original** edge-time the saving in negative log is at least
$$
        .01056-.079\,\mathbb E r^2-o(1)
 \quad\text{or}\quad .00827-.024\,\mathbb E r^2-o(1),             \tag{2}
$$
where the mean is over all adjacencies and times. This uses long spatial paths and $T\to\infty$ to suppress ends. The count also works in expectation with that bound on expected density. If just $p_0=.057$ is available, the constants in (1) can be taken as $.01370,.01073,.00722$ in that order.

## 2. A single bad bit dominates the test

At each anchor $(j,t)$ take $\ell=\ell_{j,t}=3,2,1$ on the three ranges in (1), respectively. Keep only anchors with $t\le T-4$. A passing coordinate in the test must have positive projection on $D_{j,t}^{2^i}$ at every time $t+i$, $0\le i\le\ell$, because $2^\ell r_{j,t}<\pi/2$. At each of those times and either spatial coordinate, call the nonpositive projection bad for this anchor. Thus no two positions in opposite spatial columns of the anchor and within that time interval can both be bad for it. Sign ties can be declared bad at both roots. The key is that a position may have **different** bad tests for different anchors.

For an upper bound we may now replace all incidences of bad at a position by the same independent Bernoulli variable of parameter $p_0$, with independent variables at different positions. More precisely we bound the probability of satisfying every no-double-bad condition above by the corresponding probability in that Bernoulli model. Eliminate inverse draws starting at time zero and proceeding forward. At a single position fix all later values, the other values at the same time, and all earlier independent replacements. Each forbidden pair has at most one endpoint at the current position. Thus if the conditions elsewhere have survived, the requirement at the current position is that a specified subset of incidences all be good. If the subset is nonempty this has probability at most $1-p_0$, since even a single incidence rules out at least one root. The common replacement bit attains $1-p_0$. If no incidence is required the replacement is harmless too. Conditional independence ensures the remaining same-time draws retain the hypotheses. This proves the comparison by induction.

## 3. A four-cycle gives an upper bound on the probability

On each spatial adjacency $j,j+1$ keep only the prohibitions of a bad bit at time $t$ on one coordinate and another in $[t,t+\ell_{j,t}]$ on the other, in either orientation. These are among §2's conditions. Put $\nu$ equal to the product Bernoulli law on length-$T$ strings. The compatibility indicator of this remaining test on the two strings is a symmetric kernel $K_j$ on $L^2(\nu)$. For each run of consecutive adjacencies the probability is the inner product of the corresponding operator product between two constant unit vectors. Disjoint runs use independent strings. Consequently the full probability is bounded by
$$
                 \prod_{j:\,(j,j+1)\in\mathcal E}
                          \|K_j\| \ \le\
                 \prod_{j:\,(j,j+1)\in\mathcal E}
                          \operatorname{tr}(K_j^4)^{1/4}.
$$
The last estimate follows by summing the fourth powers of the eigenvalues. The trace equals the probability that four independent strings pass the same adjacency test along a cycle of length four. This graph is complete bipartite on two vertices per side. Hence the test just checks two strings, each obtained by a pointwise OR on its side. The two resulting strings are independent Bernoulli of parameter
$$
                       q_0=1-(1-p_0)^2.
$$
Set $a=(1-q_0)^2$ and $b=q_0(1-q_0)$. Process times in increasing order. Simultaneous ones are forbidden. Record a state $k=0,1,2,3$ counting how many remaining times the opposite side is forbidden because of previous ones. The identity of the side need not be recorded in the probabilities, by symmetry. A stretch of current prohibitions must all be from the same side, since as long as any is active, only that side can acquire another one.

The transition applied to a function $v$ of this state is
$$
    (T_\ell v)(k)=a v((k-1)_+)+(1+1_{k=0})b
                       v(\max\{k-1,\ell\}).
$$
Indeed the next site can have both bits zero, or one on a permitted side, which imposes the next $\ell$ prohibitions. The last three times can be dropped after processing the first $T-3$ anchors. For
$$
                  v=(1,.917107,.847956,.790270)
$$
componentwise division gives the following upper bounds, rounded outwards.
$$
\begin{array}{c|ccc}
 \ell&1&2&3\\ \hline
 \max_k (T_\ell v)(k)/v(k)&.971076&.957355&.945907
\end{array}
$$
Each is at most $\exp(-4c(r))$ for its range, for example by the cubic Taylor lower bound on the exponential. Since $\mathbf1\le 2v$, iteration bounds the trace by $2\exp(-4\sum_{0\le t\le T-4}c(r_{j,t}))$. Taking fourth roots proves (1). For the version with $p_0=.057$ use $v=(1,.917663,.848885,.791433)$ instead.

This proof may also use a fixed number of discarded anchor locations per spatial path or an $o(1)$ proportion. At each missing anchor simply omit all associated prohibitions. The transition with no new restrictions maps $v$ to $v((k-1)_+)$ and costs a bounded factor. All estimates survive with an extra bounded cost per missing adjacency-time.
