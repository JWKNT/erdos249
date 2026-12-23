# Erdős #249 · Research checkpoint

The target is $S=\sum_{n\ge1}\varphi(n)/2^n$. **Unresolved.** See the [problem and research survey](https://erdosproblems.ai/wiki/problems/irrationality/E0249). These are working proofs and reproducible calculations. They have no external peer review or claim of priority.

## How many signed columns are needed?

[One prescribed residue](eleven-test.md) gives a bounded-support test. Put $M=2^{\lfloor2\log_2 K\rfloor}$. At depth $K$, use the $K$ columns beginning at $K+3$ and require an odd current pairing. The series is irrational if and only if at unbounded depths at most **11** distinct columns with coefficients $\pm1$ can give $M/2\bmod M$ in the weighted sum. At height two, [eight positions](halfway.md) suffice for the equivalent test. Under rationality with odd denominator part $q$, the number of positions at height one would eventually exceed $K^2/(2q(3K+4))$.

[Powers of two](adjacent-criterion.md#4-an-unconditional-construction-at-powers-of-two) give an unconditional exact midpoint with odd pairing at $n=2^j$ and $m=j-1$. The normalized error is at most $1/2$, with sublinear coefficient height along a subsequence. The [integer scan](experiments/adjacent/dyadic.md) beat $1/j$ in 36 of 40 cases with multipliers through $j$, including an error below $0.000275$ at $j=32$. A single phase explains why the error stayed above $0.4586$ at $j=41$.

[An exact test on adjacent positions](adjacent-criterion.md) makes irrationality equivalent to an exact midpoint with odd pairing and absolute weighted tail error $\le(\ln n)^{-b}$ at unbounded endpoints, for any fixed $b>0$. The coprime coefficients have height $O(n(\ln n)^b)$ and $m\le\lceil\log_2 n\rceil$. Allowing $(\ln n)^\alpha$ extra bits gives an equivalent test with sublinear height and vanishing normalized error. A single estimate on rational approximations to $2^d S$ controls a whole interval of adjacent pairs.

[Four adjacent midpoints](adjacent-runs.md) use the **same** two adjacent positions with odd current pairing at four consecutive depths. At endpoints starting with $2p$ for a prime $p$ the precisions are $m,m,m+1,m+2$. Each actual tail difference has the same prescribed strict sign and magnitude at most $2p\,2^{-d}$, for any chosen $1\le m\le d=\lfloor c\sqrt{\ln X}\rfloor$. Four is maximal from this starting point with errors $o(p)$. Starting at $bp$ with a suitable fixed multiplier gives any fixed run length.

[Two positions a triple logarithm apart](short-unit.md) give an equivalent test for irrationality. For each fixed accuracy $2^{-d}$, ask for an approximate midpoint with unit coefficients and normalized tail difference $\le 2^{-d-2}$ at unbounded scales. The gap can be limited to $C_d\ln\ln\ln X$ and the precision to $[\lceil\log_2 X\rceil-B_d,\lceil\log_2 X\rceil-d]$. The proof prescribes a finite set of discounted tail values using only Euler products. A [comparison sequence](short-unit-limit.md) shows why smaller gaps would require more information. It keeps all prime powers, arbitrarily many fixed low bits and a sparse set of prime laws.

[Power bounds for unit pairs](power-pairs.md) give exact midpoints with odd pairing, gap $\le X^\eta$, $m>\mu\log_2 X$ and actual tail difference $\le X^{1-\rho}$ for **any** $\mu,\rho>0$ with $\mu+\rho<\eta/2$, at every large scale. One of almost every two consecutive endpoints has many such levels. At scales with bounded ratios the exponent sum can exceed $\eta/2$. In particular with unrestricted gaps we get an absolute difference $O(X^{1/2-c})$ for some $c>0$ while keeping $m\gg\ln X$. The proof also bounds the number of successful endpoints when the gap cap grows arbitrarily slowly.

[Runs of exact midpoints with a power saving](power-runs.md) use the same two positions of gap $\le X^\eta$ and coefficients $+1,-1$ at $h$ consecutive depths. For any fixed $h\ge2$ the precision is now of order $\log X$, with $|s_{e+i}-s_{f+i}|\le X^{1-c\eta/h^2}$ throughout the run. One prime position has $X^{\Omega(\eta/h)}$ even partners at a common starting precision. The construction also allows growing $h$ up to $\sqrt{\eta\log_2 X}/1000$.

[Adjacent pairs at doubled primes](doubling.md) give the exact midpoint with coefficients $+1,-1$ and odd current pairing at **gap one**. For any chosen $m\le d=\lfloor c\sqrt{\ln X}\rfloor$, at least $X^{0.99}$ primes $p\asymp X$ have the midpoint at $n=2p$ against $n-1$, with $0<|s_n-s_{n-1}|\le n2^{-d}$ and either prescribed sign. The same prime can work simultaneously at $n_k=2^kp$ for $1\le k\le8192$ with precision $m+k-1$ and separately chosen depths. The first level has a proof by hand. The longer run uses an [integer certificate](experiments/adjacent/doubling.py). With a fixed odd factor depending on the length, the proof works for any fixed run length.

[Prescribing the low bits at gap two](gap-two-labels.md) gives every residue modulo $2^d$ with coefficients $+1,-1$, odd current pairing and $0<|s_p-s_{p-2}|\le X2^{-d}$, where $d=\lfloor c\sqrt{\ln X}\rfloor$. For **each** residue and either sign there are at least $X^{0.99}$ prime endpoints at every sufficiently large scale. This gives the exact midpoint at any chosen precision through $d$, with different pairs allowed.

[Short gaps with either orientation](experiments/adjacent/free_gap.md) gave $|s_e-s_f|/2^m<0.000604$ at every tested $X=2^j$, $11\le j\le25$, with $m\le j$ and gap $\le j^2$. At gap one, 14 of the 15 winners for $m=1$ had $f=2p$ for a prime $p\equiv3\bmod4$ and $e=f+1$ divisible by three. All 135 winning pairs and their current parities were checked by direct summation and trial division.

[A limitation of transfer by small conductors](transfer-limit.md) shows why it is difficult to push the prime argument to smaller real errors. Even exact uniform character averages through conductor $\exp(c_\epsilon\ln^2 T)$ are compatible with zero hits in $T^{1-\epsilon}$ prescribed windows of radius $1/T$ for the finite Euler products. This rules out a class of lower bounds based on those averages alone.

[Checking short gaps](experiments/adjacent/close_one.md) found unit coefficients with absolute tail error below one at all 15 powers $X=2^j$, $11\le j\le25$, with gap $\le j^2$ and the one-bit midpoint. With gap $\le j$ the count drops to six scales. Height three raises it to nine, including three successes on adjacent positions. All 90 minima and counts were independently verified.

[A gap of two](gap-two.md) suffices unconditionally for the exact one-bit midpoint, odd pairing, and $|s_p-s_{p-2}|\le X\exp(-c\sqrt{\ln X})$. There are $\gg X\exp(-c\sqrt{\ln X})/\ln X$ such primes with each sign of the difference. The proof gives a smooth limiting density strictly positive at zero, using a [comparison of Euler factor records at prime arguments](prime-transfer.md). With a later prime, gap one is impossible at this error scale.

[Two weighted tails within one](one-bit-unit.md) gives an unconditional bound of $1$ on $|A s_p-B s_i|$ at the exact one-bit midpoint with odd pairing, coprime positive $A,B=O(X^2)$ and gap $X^{o(1)}$. For rational $S$ with odd denominator part $q$, the eventual minimum at this height is exactly $1/q$. [Allowing a choice of bits](one-bit-unit.md#5-an-absolute-bound-of-one-at-linear-height-with-a-choice-of-bits) through $\lceil\log_2 X\rceil$ keeps the absolute bound of one at **linear** height. The [prescribed prime test](two-heights.md) makes vanishing error equivalent to irrationality at slightly greater than quadratic height and a larger gap.

[Trading height for precision](height-precision.md) gives an exact midpoint criterion on two positions up to $M\le\lceil\log_2 X\rceil$ bits with height $O(X^2/(2^M\epsilon))$ and absolute weighted tail error at most $\epsilon$. Allowing $(\ln X)^\alpha$ extra bits with $0<\alpha<1$ gives sublinear height and vanishing relative error.

[Comparing the valuations of nearby totients](valuation-words.md) gives unconditional exact two-position midpoints through a precision of order $\sqrt{\ln X\,\ln\ln X}$ for any fixed run length. At one starting depth a single prime position has at least $\exp(10D)$ even partners, where $D=\lfloor c_\eta\sqrt{\ln X\,\ln\ln X/h}\rfloor$ for runs of length $h$. Each pair works in many disjoint runs as depth increases, with initial precision between $2D$ and $2D+2D^{3/4}$. The absolute tail difference is at most $X2^{-2D}$.

[Exact midpoints with matched future factors](matched-chain.md) hold unconditionally at every sufficiently large scale. The same two positions with coefficients $+1,-1$ and odd pairing work at **every** precision $1\le m\le d=\lfloor c_\eta\sqrt{\ln X}\rfloor$ as depth increases in step. Their gap is at most $X^\eta$. Matching the prime divisors through $2^{4d}$ on the following $5d$ shifts bounds the actual tail difference by $X2^{-2d}$. That bound still exceeds the modulus.

[Two unit coefficients below logarithmic precision](unit-pairs.md) give an equivalent test with $+1,-1$, odd current pairing and gap $\le X^\eta$ divisible by any fixed integer. Conditional on irrationality, for each fixed $d$ we can save $\Omega_{\eta,d}(\sqrt{\ln X})$ bits below $\log_2 X$ and get within $2^{-d}$ of the normalized midpoint, with the actual tail difference much smaller than the modulus. The [joint estimates for shifted tails](offset-tails.md) rule out a finite list of possible digit strings. The argument allows the saving constant to shrink with the requested accuracy.

[Measuring the actual tails](experiments/adjacent/tail_pairs.md) found exact two-position midpoints at all 57 tested scale and precision combinations, including one bit. At $X=2^{31}$ the one-bit example has opposing endpoint parities, odd current pairing and real tails differing by less than $0.000451$.

[Rescaling one endpoint](rescaled-pairs.md) saves order $\sqrt{\ln X}$ bits below $\log_2 X$ in a two-position criterion. The pair agrees at the small primes and has nearly equal weighted Euler products over the next $O(\sqrt{\ln X})$ shifts. Conditional on irrationality, a unit difference then gives separation from zero, and an odd multiplier $\le\exp(O(\sqrt{\ln X}))$ brings a difference within $O(1/\sqrt{\ln X})$ of the normalized midpoint.

[Matching the small prime divisors](matched-gaps.md) lowers the absolute midpoint error to $O_\eta(X/\ln\ln X)$ at the first precision, conditional on irrationality. The same pair with gap $\le X^\eta$, $0<\eta<1$, has mean error $O_\eta(X/\ln X)$ across a logarithmic list of precisions with the depth moving in step. Requiring a common residue modulo a product of small primes gives an equivalent test even at a modulus $o(X)$.

[Exact tests with primorial gaps](experiments/adjacent/gap_scan.md) found matches at the lower precision at all 22 powers of two from $2^{11}$ through $2^{32}$ and at the original precision at 21 of them. At $2^{32}$ both tests have witnesses separated by multiples of 30,030 with verified odd pairing.

[Prescribing every prime at the first precision](experiments/adjacent/prescribed.md) gives 191,904,958 prime–depth cases at $X=2^{20}$. The median best error is 10 and the worst is 208. About 9.75% of cases have an exact midpoint.

[Two positions with any prescribed prime](prescribed-pair.md) give an approximate midpoint test equivalent to irrationality. If $S$ is irrational, at unbounded scales $X$ every depth in $[X,1.05X]$ admits a list of $O(\ln\ln X)$ even partners serving every prime $3\bmod4$ in an interior interval. The relative error is $O(1/\ln\ln X)$ at some $r+1\le m\le r+\sqrt{\ln X}$. At $m=r+1$ every such prime in a common interval works in every block of $\lceil\sqrt{\ln X}\rceil$ depths with absolute error $O(X)$. [Nine extra even columns](prescribed-pair.md#5-an-exact-consequence-with-nine-correcting-positions) give exactness for every prescribed prime in every block of length $(\ln X)^C$ for a fixed $C$.

[More than half the logarithmic levels](many-splits.md) work with the **same prime** and coefficients $+1,-1$. At scales $Y$ with bounded ratios, a positive fraction of depths in every block of length at least $Y^\gamma$, $1/15<\gamma<1$, have primes working at $(1/2+\delta)\log_2 Y$ different levels up to $\lceil\log_2 Y\rceil$. Each level has at least $Y^\delta$ even partners for some fixed $\delta>0$. The levels can have gaps.

[Adjacent positions with a prime and odd pairing](experiments/adjacent/adjacent.md) give an unconditional midpoint at $d=\lfloor c\sqrt{\log_2 X}\rfloor$ with coefficients $+1,-1$. With the [averaged prime estimate](experiments/adjacent/pools.md#6-consequences-for-nearby-positions), for $c<0.66649$ gap one works at all but $O_A(X/(\ln X)^A)$ depths in $[X,1.05X]$. [A bounded gap](experiments/adjacent/positive.md) works up to $c<0.79706$ with the same exception bound. [Every depth](experiments/adjacent/every.md) works for $c<0.66649$ at gap $O_c(\sqrt{\ln\ln X})$. The shorter precision leaves $2^d=o(X)$.

[A prime-only test for the missing bit](experiments/adjacent/prime_forks.md) asks for primes $p\equiv3$ and $q\equiv1\bmod4$ whose next $r$ weighted half-totients agree modulo $2^{r+1}$. Their own totients then force the required midpoint. This worked at every tested power of two from $2^{15}$ through $2^{25}$. The largest scale gave 1,064 pairs and a smallest gap of 198. Section 2 gives an exact mean-square test including both prime classes.

[Averaging over independent prime divisors](experiments/adjacent/pools.md) gives matching records in both prime classes through $\lfloor c\sqrt{\log_2 X}\rfloor+1$ low bits, $c<0.66649$, at the full record length. [Other congruences](experiments/adjacent/odd.md) can include a growing odd factor when one start is composite. The prescribed dyadic precision is still out of reach.

[Low harmonics of the prime record](experiments/adjacent/resonance.md) give a sufficient test at the full length. Rationality forces a positive fraction of the first $\ln\ln X$ odd harmonics to have large correlations with the prime class. A comparison explains why some frequencies can be invisible. [A separate prediction](experiments/adjacent/translate-rank.md) uses only exterior data to construct $N-o(N)$ independent signed identities on $N$ omitted prime records. Under rationality these would hold simultaneously at more than any fixed power of $\ln X$ translations.

[Two positions through the penultimate bit](prime-pair-candidates.md) give at least $X(\ln X)^{2\ln2-1-o(1)}$ candidate pairs per depth at almost every depth, even locally in any block of polynomial length. One position is prime $3\bmod4$, the other has even half-totient, and the labels agree through $r=\lceil\log_2(X\ln\ln X)\rceil$. One disagreement at $r+1$ at unbounded scales would prove irrationality.

[An exact binary rank calculation](first-bit-rank.md) gives $N-d$ independent equations for failure on $N$ endpoints with $d$ distinct low records. Multiplicativity gives $d=o(N)$. Inputs satisfying the equations at every large integer scale have packing dimension zero. This does not exclude the specific input $S$. At $X=2^{20}$ the [certified digits](experiments/adjacent/bit_rank.tsv) give 15,209 disjoint violations.

[Multiplicative changes at sparse primes](prime-toggle.md) can force the exact first-bit pattern at every sufficiently large integer scale while preserving every $v_2(\varphi(n))$ and every odd pairing. Only $O(\ln X)$ primes through $X$ need to be changed for one hit per scale. These are different multiplicative functions. [A separate comparison](near-full.md) has opposite outcomes with identical low words through $j-14$ bits at $X=2^j$, the true prime powers and the full doubling law. Requiring even one fixed odd-prime law in that second comparison recovers the actual totients.

[Frequent six-position midpoints](frequent-midpoints.md) give a sharper equivalent test for irrationality. Take $\alpha>6/25$ and $1/15<\gamma<1$, with $\alpha<1$. At unbounded scales $X$, require success at a positive fraction of depths in **every** block of length $\lceil X^\gamma\rceil$ in $[X,1.05X]$. Use at most six balanced signed positions with exactly one odd entry and any of the $\lceil X^\alpha\rceil$ precisions immediately above $\lceil\log_2(X\ln\ln X)\rceil$. The precision can vary with the depth.

[Two positions at just the first allowed bit](experiments/adjacent/first_bit.md) suffice at all 104,452 depths in the eight tested intervals $[X,1.05X]$ for $X=2^{13},\ldots,2^{20}$. The largest minimum gap is 1,631. The test requires one prime $3\bmod4$ and one even current entry.

[An explicit certificate](experiments/adjacent/tuple.md) gives $\eta=1/42{,}000{,}000$ beyond the half power for individual labels at one of 53 specified scales. A [separate construction](targeted-scales.md) gives a gain on a set of lower logarithmic density arbitrarily close to one, with the exponent depending on the density. For an irrational $S$ of finite irrationality exponent the two-positive-position test would also improve by a fixed power. The argument leaves a Liouville alternative.

[Counting all common neighbors](neighbor-energy.md) gives at least $X^{19/25-o(1)}$ distinct differences and $X^{17/25-o(1)}$ distinct sums on every fixed interior interval at scale $X$, even with $o(X)$ positions removed. With odd pairing these exponents hold at [a positive proportion of depths in every block](short-blocks.md) of length $\lceil X^\gamma\rceil$ for $1/15<\gamma<1$, separately for each sign. The [adjacent prime factor argument](joint-edges.md) uses the joint Dickman law for consecutive integers.

[Why two adjacent equations can be insufficient](edge-obstruction.md) gives a model with $X^{1/2+o(1)}$ labels. It realizes both exact totient equations at almost all centers of the subpower multiplier sample and can retain the true low $o(\log X)$ bits on the whole interval after thinning. It leaves out the full recurrence between windows and the exceptional small multipliers.

[A power gain from consecutive totients](consecutive-growth.md) gives at least $K^{3/4+\epsilon}$ distinct differences on **two** positions with odd pairing at unbounded depths, for some absolute $\epsilon>0$. Two positive terms give $K^{2/3+\epsilon}$, possibly at other depths. One position is a prime $3\bmod4$ and the other has even current entry. The argument forces a fixed ratio of consecutive totients and uses the resulting three neighboring labels. The improvement over a half power for individual labels holds on at least one scale in every interval $[X,CX]$ for a fixed, potentially very large $C$.

[Three positions below the fourth-root exponent](three-growth.md) strengthen the growth test. At precision $\lceil K^\alpha\rceil+O(\ln K)$, irrationality is equivalent to unbounded growth of the residue count divided by $K$ for any $\alpha>8/33$ with three positive positions, or $\alpha>6/25$ with signs $+,+,-$. One entry is odd at a positive prime $3\bmod4$. The latter exponent also works for the six-position midpoint test. Under irrationality, [placing the prime in the short interval](short-prime.md) gives this growth at all but $O_B(X/(\ln X)^B)$ depths at unbounded scales $X$ for every fixed $B>0$.

[Two or three positive positions give a growth criterion](positive-growth.md). Irrationality is equivalent to the number of residues divided by $K$ being unbounded with one positive prime $3\bmod4$ and the remaining positive entries even. Three positions use at most $(K\ln K)^{1/4}+O(\ln K)$ bits and two use $(K\ln K)^{1/2}+O(\ln K)$, both with a further saving in the proof. The experimental modulus below is much smaller.

[Three positive entries suffice for every residue](experiments/support/fixed_signs.md) modulo $K^2$ at all six tested powers of two $1024\le K\le32768$. One position is a prime $3\bmod4$ and the two others have even current entries. At $32768$ the [same prime 32887](experiments/support/positive.tsv) also works at all 30 midpoints, with the other two positive positions varying.

[A single odd column works at all precisions](experiments/support/midpoints.md) at every $6\le K\le65536$ when we allow two additional signed even columns. The first odd column works at 61,783 of the 65,533 depths from four through 65,536. [Three fixed signed positions plus six variable ones](odd-adjustment.md#4-nine-terms-with-the-same-three-initial-positions) provably cover every midpoint with $2^m\le(9-\epsilon)K$ at all sufficiently large depths.

[Four signed columns with exactly one odd entry](four-count.md) give at least $cK$ distinct residues at **every** large depth, uniformly for powers of two $K\le M\le 2^K$. The odd position may be a positive prime $3\bmod4$. Five suffice with any prescribed odd position. Using semiprime endpoints gives a uniform bound on the number of pairs at each nonzero difference. At support $4\le d\le K$ the residue count is $\gg\min(M,dK)$. A superlinear count at bounded support would settle irrationality.

[Three positions at almost every depth](typical-four.md) give at least $(K/\ln K)\exp((0.8178146\ldots+o(1))(\ln\ln\ln K)^2)$ distinct residues unconditionally, with signs $+,+,-$ and just the positive prime entry odd. This holds simultaneously for dyadic $4K\le M\le 2^K$. If $S$ is irrational the four-position growth bound below holds at all but $o(X)$ depths in $[X,1.05X]$ for unbounded $X$.

[Controlling the exceptional depths](exceptional-depths.md) reduces both exceptional sets to $O_A(X/(\ln X)^A)$ for every fixed $A$. The three-position result extends to all dyadic $K\le M\le 2^K$. The argument limits how often any position can be used in each role of a triple.

[Four positions give a growth criterion](four-growth.md). The ratio of the number of distinct residues modulo the quadratic power of two to $K$ is unbounded if and only if $S$ is irrational. Here the signs are $+,+,-,-$ and the first position is a prime $3\bmod4$, with all other current entries even. Under irrationality the gain over $K$ is at least $\exp((0.8178146\ldots+o(1))(\ln\ln\ln K)^2)$ along a sequence. The proof puts the odd prime in the three-term correction so that the separated position can be even.

[What prime spacing would imply about the digits](prime-spacing.md) distinguishes large subsets of prime labels from the full set. Irrationality alone gives arbitrarily many mutually separated prime labels at some depths. Failure to find large enough dispersed subsets for the four-column bound forces a fixed period outside a sparse set of binary digits.

[A local four-column bound](local-four.md) shows that a linear upper bound forces almost all distinct odd labels into boundedly many arcs of length about $K/20$. At most $o(\ln K)$ distinct odd labels can be outside those arcs. The local estimate also controls prescribed low digits in short intervals near translates of a cluster.

[How far apart are the prime labels?](four-count.md#6-a-quantitative-gain-from-separated-prime-labels) At every tested power of two from $128$ through $8{,}388{,}608$, all labels at prime anchors are distinct modulo $K^2$ and every arc of length $2K$ contains at most four. Proving that even the fraction of close pairs tends to zero at unbounded depths would give superlinear growth for the four-column count.

[With exactly two or three positions](experiments/support/counts.md), a positive prime anchor and negative even terms give at least $K^{3/4}/(\ln K)^C$ and $K/(\ln K)^C$ residues respectively for some absolute $C$ at every large depth and every dyadic $4K\le M\le2^K$. [A second argument](experiments/support/elementary.md) gives $\gg K/(\ln K)^{5/4}$ with three positions at a positive proportion of depths.

[Varying the gap between two columns](five-count.md) gives $\gg K$ residues with at most five signed positions at both quadratic and full precision. The two columns can be within $\lceil(\ln\ln K)^2\rceil$ positions of each other in the small-difference-set case. [A finite check](experiments/support/gap_audit.py) includes cases where the lifted labels wrap around the modulus.

[Six signed columns](six-count.md) with exactly one odd current entry give $\gg K$ distinct residues at every sufficiently large depth, uniformly for dyadic $K\le M\le 2^K$. The odd position can vary. This uses primes $p\equiv3\bmod4$ for which $K+p$ or $K+2p$ has no small prime factor. A superlinear count at unbounded depths would prove irrationality.

[At most $0.5867K$ signed columns](experiments/support/quadratic.md) suffice for every residue with odd pairing at every power of two $M\le K^2$ for sufficiently large $K$. Ordering the actual tails gives a limiting cost function. The [integer calculation](experiments/support/quadratic.py) bounds the contribution of all primes above 13 by a conditional variance estimate.

[Every residue with odd pairing](experiments/support/capacity.md) is attainable at every sufficiently large depth through $M\le (15/\pi^2)K^2-O(K\ln K)$. For $F_0=1$ the range includes $M\le0.600K^2$ at even depths and $M\le0.336K^2$ at odd depths. Away from the feasibility boundary a real linear program using the actual tails gives the minimum support to additive error $O(\ln(2+M/K))$.

[Reaching almost all $K$ bits of precision](experiments/support/full-width.md) gives a different equivalence. If $S$ is irrational, on any prescribed sequence with bounded gaps, there are unbounded depths at which every residue through $K-\lceil4K\exp(-\sqrt{\ln K})\rceil$ bits is attainable on the original $K$ positions, including with prescribed integer values in several early or scattered rows.

[A smaller loss of precision](experiments/support/power-loss.md) reduces the unused width in this equivalence to $\lceil K^{1-\delta}\rceil$ with exact pairing one for any fixed $0<\delta<1/26$. The proof counts composite arguments in the multiplicative identities and uses primes in progressions only after reducing the candidate denominators.

[Two columns cover a vanishing fraction of the quadratic modulus](experiments/support/pair-budget.md). For the actual labels the fraction is at most $(\ln K)^{-0.33378\ldots+o(1)}$ even without parity restrictions, and at most $(\ln K)^{-1.02588\ldots+o(1)}$ with odd pairing. [The low-valuation count](experiments/support/anchor-tails.md) also gives the fraction of prime anchors with few candidates per high word. This leaves the midpoints themselves open.

[Keeping the actual low bits at every position](experiments/support/anchor-phase.md) gives matching image exponents for almost every binary phase in the comparison. The fraction of prime anchors failing at one or more midpoints then has exponent $-0.33378\ldots$ on $\ln K$. The actual phase $S$ might be exceptional.

[Two positive columns with a common prime](experiments/support/prefix.md) reach all midpoints through $\lfloor c\sqrt{\log_2 K}\rfloor$ bits at almost every depth for $c<0.79789888$ using [two-variable differencing](experiments/support/dual-box.md). Every prime anchor works at every sufficiently large depth if $c<0.64066$. [Counting the branching levels](experiments/support/branches.md) gives one prime with a signed companion for more than half the first $\log_2 K$ precisions at many depths. These levels can have gaps.

[Testing every prime anchor](experiments/support/anchor_scan.md) reveals a dependence on the low bits of $W_K(p)$. At $K=131072$, **62 of 564** prime anchors with odd $W_K(p)$ cover all 34 midpoint precisions with up to two additional even columns, compared with **4,272 of 4,351** when $4\mid W_K(p)$. All these anchors have odd current pairing.

[Every dyadic midpoint at a common depth](all-midpoints.md) gives another equivalent test. At unbounded $K$, require at most **13** signed columns with exactly one odd entry for each $1\le m\le\lfloor2\log_2 K\rfloor$. For $2^m\le K\exp(c(\ln K)^{1/9})$ the bound drops to **11**. Consequently one may prescribe any sequence of powers of two $M(K)\le K^2$ with $M(K)/K\to\infty$ and test just its midpoint.

[A shared positive prime column](shared-anchor.md) works across **all** these precisions in the equivalent 13-column test, including the lower range with 11. Under irrationality there would be $\gg K/\ln K$ choices for the common prime at each of the selected depths. The proof uses simultaneous prime gaps. [The prime-only scan](experiments/support/midpoints.md#requiring-a-prime-anchor) succeeds with just two additional entries at every depth from 33 through 65,536. A [verified list at $K=65536$](experiments/support/shared_certificate.tsv) uses the prime 65,539 and at most two even entries per precision.

[With exactly one odd current entry](odd-adjustment.md), **12** signed columns give all $|z|\le(2.49-\epsilon)K$ at the quadratic modulus at every large depth. **Nine** give every $|z|\le(4.5-\epsilon)K$ up to modulus $K\exp(c(\ln K)^{1/9})$, including every residue for $M\le(9-\epsilon)K$. This uses a prime current index or twice one, and an arithmetic progression among the preceding labels.

[Nine signed columns with every current entry even](even-nine.md) give every integer $|z|\le0.99K$ modulo the quadratic power of two, at **every sufficiently large depth**. This preserves the parity of any earlier choice of columns and allows $K^{1-o(1)}$ prescribed exclusions. The proof forces small divisors at four current indices while retaining enough prime pairs.

[With exact pairing one](experiments/linear_unit/exact.md), the quadratic midpoint at unbounded depths is equivalent to irrationality with at most **85 signed columns**. Unconditionally, at almost every depth on one progression, 83 columns give $F_0=1$ and any residue within $1.5K$ of zero at the same modulus. This includes zero itself. The proof combines a multiplicative identity for the current pairing with the weighted adjustment before removing repetitions.

[An exact lower limit for minimum support](experiments/support/law.md) uses any dyadic moduli with $M/K\to\infty$ and $M/K^2\to0$. If $D$ counts the fewest signed columns for the midpoint with $F_0=1$, then $\liminf KD/M$ is zero under irrationality and $1/(3qB)$ under rationality with odd denominator part $q$. The same holds for the hardest residue. The [calculation of $B$](experiments/support/sharp.md#1-the-constant) gives $1/(3B)=0.42669173720766421977\ldots$.

[Rare depths can double the cost of exact pairing](experiments/support/rare.md). Under rationality put $c=1/(3qB)$ in the preceding limit. The scaled minimum for $F_0=1$ has upper limit $2c$, attained when $K+1$ is a primorial. With $F_1=0$ as well it reaches $4c$. The proof uses [bounded simultaneous corrections at every large depth](experiments/support/correction.md) and explains [how the totients surrounding a maximal tail behave](experiments/support/maxima.md).

[A formula at the actual binary phase](experiments/support/phase.md) estimates the minimum support without assuming rationality. For $M\asymp K^2$, sublinear support at the midpoint is equivalent to the absence of a bounded odd denominator approximating $2^{2K+2}S/M$ within a specified exponentially small tolerance. The proof combines a short binary expansion with exact integer corrections. A linear program also bounds the cost when a positive fraction of the positions is needed.

[A finite convex optimization](experiments/support/profile.md) gives the leading upper bound at every depth from the residues of $K$ at primes up to $\ln(K^2/M)/20$. Under rationality the bound with the denominator correction is sharp. With $F_0=1$, every value in $[c,2c]$ above would occur as a subsequential limit, and almost all depths approach $c$. The [next term at favorable depths](experiments/support/second-order.md) separates an exact unit from arbitrary odd pairing by the Mertens product constant $e^{-\gamma}$.

[With odd pairing alone](experiments/support/odd.md), every sufficiently large depth admits every residue with at most $(1/(3B)+\epsilon)M/K+O_\epsilon(1)$ signed columns for $M\le c_\epsilon K^2$. Under rationality the scaled midpoint cost above converges at all depths, and the whole profile of support versus residue is determined by $q$. [With exact pairing one](experiments/support/sharp.md) the unconditional bound holds on a fixed progression.

[Three columns cover every residue](experiments/support/coverage.md) with odd pairing at all 12 tested powers of two $K=16,\ldots,32768$ modulo $K^2$. At $K=32768$ the first seven odd anchors suffice for all 1,073,741,824 targets. With two columns the same depth covers 231,900,675 targets. At $M=2^{\lfloor1.5\log_2 K\rfloor}$ even one fixed positive odd anchor plus up to two even columns works at every power of two tested through 131,072.

[Coverage thresholds in the random phase model](experiments/support/thresholds.md) match this pattern. Almost surely the largest fully covered modulus has order $K^2/(\ln K)^2$ with two signed columns or $K^2/\ln K$ with a fixed positive odd anchor and up to two signed even terms. At the quadratic modulus $\Theta(\ln K)$ anchors are necessary and sufficient for this construction. The model agrees with the actual labels at $S$, which may be exceptional.

[Exact signed witnesses and minimum counts](experiments/halfway.md) use two terms at five of the 17 powers of two from $64$ through $4{,}194{,}304$ and three at the other twelve. Only the last $\lfloor2\log_2 K\rfloor$ totients per column enter this test. Proving even a sublinear count at unbounded depths would settle the problem.

[Fixing one of three endpoints at $5X/2$](experiments/fixed_center/README.md) still gives the quadratic midpoint and odd pairing at 13 of 19 scales $X=2^s$, $8\le s\le26$. All 29 hits work at some $K\in[X,X+20]$.

[Two-column coverage through $K=33{,}554{,}431$](experiments/odd_pairs/README.md) finds a difference with odd pairing at some depth in **every** quadratic precision band $m=5,\ldots,49$. At 12,068,741 depths one or two signed columns suffice. Exactly 23 depths give $F_0=1$, including $5{,}338{,}993$ and $31{,}876{,}017$ beyond the previous scan.

[Two labels cover all allowed residues in a free phase model](pair-cover.md) outside probability $\exp(-\Omega(D))$, where $D=(\ln K)^{2\ln 2-o(1)}$ is a common divisor of most labels. For a prescribed target the probability of missing it is $\exp(-\Theta(D))$. The model gives exact divided labels at the input $S$, which could be exceptional.

[An odd-frequency fourth moment](spectral.md) gives a sufficient condition for four distinct columns at the quadratic modulus. In a comparison with a free binary phase, the measure of the exceptional set is at most $\exp(-K^{1/2+o(1)})$. The estimate leaves the actual phase of the totient sum unresolved.

[Two columns within $0.99K$ of the midpoint](folded-pair.md) give an equivalent test at the same quadratic modulus. The previous approximation allowed $4.2K$ of error. Following one close pair backwards through changes of precision gives the stronger bound and allows gap at most $0.502K$ between columns.

[Nine signed columns correct every integer error up to $0.99K$](eleven-test.md#1-an-unconditional-correction-by-nine-columns) for all sufficiently large $K$. Combining this with the two-column approximation reduces the previous [thirteen-column bound](thirteen.md) to eleven. The proof uses [three-term progressions](eleven.md) and [overlapping prime triples](colors.md) to handle repeated labels. Finding the initial approximation infinitely often is still open.

[Many independent solutions](disjoint-nine.md) follow from the same proof. If $S$ is irrational, at unbounded depths there are $K^{1-o(1)}$ independent eleven-term solutions with two common columns supplying the odd pairing and disjoint supports elsewhere. Unconditionally we can prescribe $K^{1-o(1)}$ simultaneous corrections of size at most $0.99K$, each using its own nine columns.

[Sparse exact interpolation](sparse-interpolation.md) gives **$F_0=1$ and $F_1=\cdots=F_d=0$ unconditionally** on every fixed proportional interval $[aX,bX]$ for large $X$. For fixed $d$, the number of signed columns is bounded independently of $X$. For $d\le\exp(c\ln\ln X/\ln\ln\ln X)$ with $0<c<(\ln 2)/2$, at most $(\ln X)^{4c/\ln 2+o(1)}$ suffice. In fact any integer target list of size $O(X)$ per coordinate is possible.

[Adding the halfway residue](sparse-halfway.md) on the original $K$ columns gives an equivalent irrationality test with the same support bounds. The adjustment from any pair within $O(K)$ of the midpoint works at selected depths. Finding such a pair there at unbounded scales remains open.

[Exact minima with pairing one](experiments/unit_halfway/README.md) are four, five and six terms at $K=512$ when requiring respectively zero, one and two early shifts to vanish in addition to the halfway residue. At $K=256$ the four signed columns $[361]-[293]+[294]-[414]$ already have $F_0=1$, $F_1=0$ and the required residue $32768$ modulo $65536$.

[Consecutive depths](experiments/unit_scan/README.md) test the proposed $d+4$ bound for the same exact target. It holds for all $K=9,\ldots,2048$ when $d=0$, $K=73,\ldots,1024$ when $d=1$, and $K=105,\ldots,256$ when $d=2$. Each range is preceded by a failure. At $K=165$ the four terms $-[179]+[215]+[226]-[250]$ suffice even for $d=2$.

[Bounded differences of totients](experiments/bounded_pairs/README.md) give a fixed $1\le r\le69$ and $1\le g\le366$ with $|\varphi(n+g)-\varphi(n)|=2r$ infinitely often. A 50-form certificate lowers the bound 154 of Ford and Konyagin to 138. The same $r,g$ give two signed columns with $F_0=r$ and the midpoint at $\lfloor c\sqrt{\log_2 K}\rfloor$ bits for $0<c<0.79706$ at unbounded depths. The certificate leaves the parity of $r$ open.

[Forcing oddness with two columns](experiments/bounded_pairs/odd.md) gives a fixed odd $F_0=r$ and fixed gap at the same lower precision. One construction gives equal cototients with $r=2^d-1$ and column gap $2r$. A second attains the smallest possible worst-case $r$, namely $2^{47}+1$, for a method that must handle every pair in a 50-form tuple.

[Four more bits with 39 signed columns](experiments/linear_unit/larger.md) give exact $F_0=1$ and every residue modulo every power of two $M\le 67K/4$. Almost every depth on one fixed progression works. This is close to the $18K+19$ ceiling for three corrections of this form with a fixed initial vector. The progression is enormous.

[Allowing the support to grow](experiments/linear_unit/growing.md) gives every residue with $F_0=1$ for $M\le cK^2$ for a fixed $c>0$. The support is at most $\max(39,19+(144/67)M/K)$. To rule out rationality it would suffice to achieve the midpoint with $o(M/K)$ columns along some sequence.

[Thirty-nine signed columns at the full linear modulus](experiments/linear_unit/full.md) give $F_0=1$ and **every residue at the same depth** modulo every power of two $M\le K$. Almost all large depths in a fixed arithmetic progression work. [The first version](experiments/linear_unit/README.md) loses 20 bits and has a much simpler progression. Both use three copies of a four-pair identity and remove repetitions by matching equal-totient pairs. The progression for the full bound is extremely large. The ratio $M/K$ is still bounded.

[Correcting errors of up to $67K/8$](experiments/linear_unit/forty.md) at the depths of the four-bit improvement keeps $F_0$ exactly unchanged. This costs 36 signed columns up to $M=K^2/(\ln K)^{13}$ and **40 signed columns at the quadratic modulus**. The [earlier argument](experiments/linear_unit/corrections.md) also gives 60 columns for $M\le K^{3-\epsilon}$.

[A positive fraction of depths for any prescribed residue](experiments/translated_unit/average.md) give $F_0=1$ and $W_K\equiv t\bmod 2^{\lfloor\alpha\log_2 K\rfloor}$. For each $t$ we obtain [41 signed columns](experiments/translated_unit/forty-one.md) for $0<\alpha<0.04099949$ or [42 signed columns](experiments/translated_unit/README.md) for $0<\alpha<0.04488519$. The identities leave only 15 or 14 endpoint terms in the weighted sum. Averaging four primes and replacing repeated positions in pairs gives the result.

[Three columns with a prescribed pairing](experiments/prime_frames/three.md) give any integer $|F_0|\le X/100$, including **exactly one**, at $\lfloor c\sqrt{\log_2 X}\rfloor$ bits for $0<c<0.67117$ by [counting nearby frequencies](experiments/prime_frames/precision.md). Each endpoint triple works at $\gg X/(\ln X)^3$ depths $K\asymp X$. At the full quadratic modulus, the [three-column experiment](experiments/three_shapes/README.md) finds 581 exact units at 581 depths below $2^{19}$. Just 21 different endpoint patterns supply them.

[Classification of three-column prime multipliers](experiments/prime_frames/multipliers.md) shows exactly which ones can preserve a unit under common translations. In addition to powers of two, pairs such as $(6,3)$ and $(14,21)$ work. Every family in the classification admits the same lower-precision midpoint theorem.

[All powers of two as multipliers](experiments/dyadic_triples/README.md) yield 780 three-column units at the full quadratic modulus below $2^{17}$, up from 108 in the same range with both multipliers fixed to two. An elementary bound explains why none has $F_1=0$. All odd shifts have a prescribed sign while the shifted columns remain below the product of the odd primes through 79.

[The first shift of a translated unit](experiments/prime_frames/first.md) cannot vanish for any of the classified multipliers while the shifted positions are below $204{,}963{,}260{,}862{,}830{,}470$. For fixed multipliers and any fixed pattern of gaps, at most $O(X(\ln\ln X)^{12}/(\ln X)^6)$ prime translations at scale $X$ give $F_1=0$. This rules out keeping the original number of translations per pattern with an exact first cancellation.

[Prescribing the first shifts of a three-column unit](experiments/prime_frames/profiles.md) shows the finite sign restriction eventually disappears. For any fixed $d$, at lower midpoint precision one may impose $F_0=1$, choose the signs of $F_1,\ldots,F_d$ independently, make them as small as desired relative to the column size, and require each to be a multiple of any fixed integer.

[Translated prime pairs](experiments/prime_frames/README.md) give 208,631 four-term solutions with $F_0=1$ through $K=32767$ at the quadratic modulus. Multipliers at most four cover every $K=28281,\ldots,32767$. One fixed set of endpoints works at 20 different depths.

[Four prime columns at lower precision](experiments/prime_frames/large-sieve.md) give $F_0=1$ and the midpoint unconditionally for $m=\lfloor c\sqrt{\log_2 X}\rfloor$ bits at many depths $K\asymp X$. The [four separate blocks](experiments/prime_frames/translated.md) allow $c<0.59034$ with $\gg X/(\ln X)^4$ depths per endpoint set. A [bounded middle prime gap](experiments/prime_frames/triples.md) allows $c<0.67117$ with fewer guaranteed translations by the [same improvement](experiments/prime_frames/precision.md). Both bounds average the auxiliary prime choices. [A simpler argument](experiments/prime_frames/averaging.md) averages over prime gaps alone.

[Two-column search with exact pairing one](experiments/unit_pairs/README.md) exhausts $4\le K\le 2^{22}$ at the quadratic modulus. Exactly 21 depths work, the last observed at $61{,}670$. Of the 9,258,594 endpoint and depth combinations giving the weighted residue with opposite signs, 9,113,493 are at $K\ge65536$. None in that range gives a unit.

[Three signed columns past half precision](centers.md) give the midpoint and exactly one odd current entry unconditionally. With $s=\log_2 X$, the range $s/2\le m\le s/2+0.7688\sqrt s$ works simultaneously for almost all depths $K\in[X,1.05X]$ in the five classes $0,1,2,4,5\bmod8$. This still has $2^m=o(K)$.

[Eight signed columns with $(1+o(1))\log_2 X$ bits](eight-split.md) give an equivalent test if the precision can vary just above $\log_2(X\ln\ln X)$. It uses the number of distinct totients on a proportional interval and replaces a doubled label at two different precisions simultaneously.

[Optimizing the six-position test](tilted-records.md) gives upper precision $X^{1/4}(\ln X)^{-(2\ln2-1)/4}\exp((0.574673\ldots+o(1))\sqrt{\ln\ln X})$. Only three entries of the two records need extra divisibility. A simultaneous estimate at the predecessor of a prime allows a rarer pattern with a larger power of two.

[Six signed columns](paired-records.md) suffice for an equivalent test with maximum precision $o(X^{1/4})$. Two rows each contain a prime-related endpoint and two independent auxiliary endpoints. The combined record determines the choices at high precision, so just one row of a collision suffices.

[The obstruction at six columns](six.md) forces $|A|\ll M(L/h)^2$ and $|A\pm A|\ll ML/h$ for the usable endpoint labels at a separated scale, while $A-2\cdot A$ must contain many more distinct values than either pair set. Here $M$ is the starting modulus, $h$ the number of extra bits and $L=\ln\ln X$.

[Two-column pairings close to one](experiments/pair_translation/README.md) strengthen the variable-precision test below. At scale $X$ we may impose $0<F_0\le2X^{0.932}$ and $F_0\equiv1\bmod 2^{\lfloor0.068\log_2 X\rfloor}$ at the same time. With no size constraint [more low bits](experiments/pair_translation/modular.md) can be prescribed, even with several early shifts zero modulo the same power of two.

[A shorter two-column test](rare-pairs.md) starts at $r=\lceil\log_2(X\ln\ln X)\rceil$ bits. A match is guaranteed, and irrationality is equivalent to a split at unbounded scales by precision $X(\ln X)^{-2\ln 2}\exp((\kappa+o(1))\sqrt{\ln\ln X})$, where $\kappa\approx1.169718$. The proof counts a triangular pattern of divisibility, allowing less at each earlier totient.

[Short periodic segments](periodic.md) would cover almost all the tested binary digits if every two-column match persisted even to $Xe^{-c\sqrt{\ln X}}$ bits. Under irrationality, failure at that precision would require long intervals in which almost all the starting labels occur only once.

[Two columns suffice when the modulus can vary](pair-split.md). At scale $X$ scan the endpoint labels with $r=\lceil\log_2(X\sqrt{\lfloor\log_2 X\rfloor})\rceil$ bits. A repetition is guaranteed within $H=\lfloor X/\sqrt{\lfloor\log_2 X\rfloor}\rfloor$ positions for all large $X$. Irrationality is equivalent to the first repeated pair differing by precision $2H$ at unbounded scales. Its first differing bit gives the halfway residue with coefficients $+1,-1$ and we can arrange an odd current pairing. [Twelve finite checks](experiments/pair_split.md) needed just one to eight extra bits.

[Using the odd prime divisors too](short-split.md) shortens the guaranteed search window to $X\exp(-(1+o(1))L\ln L)$ positions, where $L=\ln\ln X$. The two positions become two copies of the same binary pattern with opposite signs. One can require prime centers. The [common-divisor calculation](common-profile.md) gives the typical log gcd of $\asymp L\ln L$ consecutive totients up to $o(L)$, including the constant in its term of order $L$.

[Equal totients at two dilations](dilated-split.md) give an equivalent test using four columns at two consecutive depths. For example $\varphi(3n)=\varphi(4n)$ when $(n,12)=1$, so the weighted sum doubles exactly at the next depth while the odd pairing stays fixed. One can select a match using two disjoint intervals. [Prescribed residues modulo powers of three](odd-dilations.md) give further restrictions on which real differences must repeat if the series is rational.

[Repeated slopes built from products of primes](prime-products.md) give a fixed signed identity cancelling **any fixed number** $d$ of consecutive shifts. The number of terms depends only on $d$ and the permitted slope ratio. One can force any one current entry odd and all others even. [Removing composite divisors](composite-divisors.md) bounds the term count, slopes and progression modulus by $\exp(\exp(e^{-\gamma}d+O(\sqrt d\ln d)))$. Applied to the split test, the same ternary vector then works through $d+1$ consecutive depths. For three depths an [explicit eight-term construction](consecutive.md) suffices.

[A run of growing length](long-run.md) keeps the same vector for $\lfloor K/(250\log_2 K)\rfloor$ extra depths, with $W_{K+j}=2^jW_K$ exactly. Irrationality is equivalent to a halfway residue at a precision $m>K/250$ with this run and odd pairing for unbounded $K$. One can require at least $2^{K/250}$ different vectors at the same $K,m$.

[A two-dimensional lattice predicts an omitted block](outside-lattice.md) from equally long lists of totients on either side. Under rationality it recovers the exact weighted sum at almost every start. Under irrationality some logarithmic intervals have no correct predictions, even with the true residue supplied. [Finite tests](outside-lattice.md#6-finite-checks) distinguish missing lattice points from points giving the wrong integer.

[Omitting a block beginning at a prime](omitted-blocks.md) forces exact equalities between differences of weighted sums under rationality. The prime centers are selected using the prime list and off-block totients. With just one term omitted a weighted left sum and the right truncation predict a congruence on each screened prime, independently of the unknown denominator.

[Translated intervals](rectangles.md) give another consequence of rationality. Many disjoint intervals would have exactly the same weighted sum as a translate by one shared gap. The endpoints of both intervals may all be prime when the two copies of the binary pattern are used. [Affine pair estimates](affine-pairs.md) exclude most endpoints on any prescribed family of up to $\exp(c\sqrt{\ln X})$ lines. The repeated gaps could still depend on the endpoints.

[A construction modulo powers of three](three-lifts.md) forces all three lifts of a single residue to occur in bounded clusters of composite positions, for every starting state of the prefix recurrence. Under rationality the actual tails would give integer differences of any prescribed fixed 3-adic valuation at such positions.

[One subset sum modulo $2^g-1$](mersenne.md) gives two adjacent copies of the same ternary pattern with opposite signs. A match is guaranteed since there is one more mask than residues. A split by bit $g$ at unbounded scales is equivalent to irrationality, and an even reduced denominator certifies a split. [The first matches](experiments/mersenne.txt) split within five bits at every tested power of two from $2^{10}$ through $2^{27}$.

[Matching subsets](modular-masks.md) lets the initial precision be just one bit by imposing two more congruences. The reduced denominator of a fraction computed from a match on $(2+o(1))\log_2 X$ consecutive totients is unbounded if and only if $S$ is irrational.

[Matching nearby truncated sums](near-masks.md) gives an equivalent split test with exactly four signed columns on a width $\sqrt X/(\ln X)^{\ln 2-o(1)}$. The match uses forward sums as well as a one-bit backward label. With $2t$ signed columns the width becomes $(X/(\ln X)^{2\ln 2-o(1)})^{1/t}$ for fixed $t$. At a positive proportion of depths $K$ in each search interval we can choose many [disjoint matches with odd pairing](near-masks.md#many-odd-pairings-at-a-common-depth) at the same $K$.

[The first four-term match at the prescribed depth](experiments/four_near.md) is an equivalent test on the original columns starting at $K+3$. It keeps the odd current pairing in the search itself. [All 25 searches](experiments/four_near.txt) at powers of two from $2^8$ through $2^{32}$ split by bit six. At $2^{32}$ the minimum prefix meeting the three conditions has 1,379 positions. A [lower bound for sparse patterns](scattered.md) excludes prefixes of length $\exp(c\sqrt{\ln K})$ at almost every depth for some $c>0$.

[Affine restrictions on four-term matches](lines.md) show that in every window at the four-term width most matches avoid a prescribed list of lines, even if the lines are chosen after seeing the data. The [common-divisor exclusion](large-gcd.md) also rules out very large shared factors between pairs of nearby totient arguments in most matches.

[Four signed columns in a logarithmic window](four-split.md) give an unconditional halfway residue and odd pairing. Here an additional congruence involving the same columns is needed for the irrationality test. It uses only $\log_2 b$ consecutive totients plus an arbitrarily slowly growing excess at scale $b$.

## How the minimum coefficient changes with width

[A bounded absolute drop](target-step.md#4-a-bounded-absolute-drop) suffices. At depth $K$ start at $K+3$ and let $M_j$ be the minimum peak coefficient for an odd current pairing and zero weighted sum on $j$ columns. Irrationality is equivalent to having unbounded $K$ with
$$
 j=K-2\log_2 K+O(1),\qquad 2\le M_j-M_{j+1}=O(1).
$$
[Under rationality](gap.md) each drop at linear widths would eventually be at most one or at least a constant times $2^K/K^6$. [The distribution of the increments](step-law.md) puts all but an arbitrarily small fraction on the scale $2^K/K^3$ in that case.

[Nine exact triples](experiments/folding.md) give $4\to2\to1$ on three consecutive widths, through depth 65,630. All three witnesses in each triple share a binary moment. [The shortening theorem](folding.md) proves this pattern for the same moment at all sufficiently large linear widths when the starting ternary witness has moment between three quarters and a fixed fraction below full capacity. The global minimum also requires excluding other moments.

[A second test uses the rounding error](gap.md#3-rounding-when-a-small-odd-denominator-is-available). If $S$ is rational, a minimum one unit above the rounded relaxation can eventually occur only when the real optimum is within $O_\epsilon(K^{-1+\epsilon})$ of its ceiling. The [certified examples](experiments/rounding.md) have much larger slack than $K^{-2/3}$ at three finite depths. Proving that this happens infinitely often would settle the problem.

[Binary subset spacing](packing.md) gives a test without parity. At width $j=K-\lceil2\log_2K\rceil-4$, the $2^j$ subset sums of the weighted row have minimum cyclic gap at least $2^{K-j}/16$ modulo $2^K$ at unbounded depths if and only if $S$ is irrational. [The exact gaps](experiments/packing.md) pass this threshold at all 14 powers of two from 128 through 1,048,576. For a proof, it would suffice to show distinctness at unbounded depths using only $\lceil\log_2 K+\log_2\log_2 K\rceil$ columns.

[Seven nonzero entries](seven.md) of magnitude one suffice to give $\gg K$ distinct residues of the weighted sum modulo $2^K$ with the current pairing odd, at every large depth. We can fix the one odd position in advance. Rationality would bound this count by $O_S(K)$, so any unbounded improvement of the factor multiplying $K$ would suffice.

[Allowing up to $d$ signed columns](grow.md) gives $\gg dK$ distinct residues with odd pairing, uniformly for $7\le d\le K$. For $d\ge 8\log_2 K$ and enough even current entries we can even fix the support and vary only the signs.

[Growing coefficients on consecutive columns](tradeoff.md) give an unconditional separation result. For $h^2\ln(2H)=o(\ln K)$, almost all depths have all $(H+1)^h$ sums distinct modulo $2^K$ with digits from $0$ to $H$. At fixed width this includes every subpolynomial height. At width three, near-collisions with zero binary moment occur at a provably different frequency from those with nonzero moment.

[Sparse groups](sparse.md) allow $\lceil\log_2(AK)\rceil$ independent binary choices at every large depth, for fixed $A>0$. Each choice uses a bounded number of distinct columns with signs, and the initial parity of every group can be prescribed. [The rank bound](rank.md) controls the whole space spanned by ternary collisions on consecutive columns. In codimension one its primitive normal typically has size at least $K^{1-o(1)}$. At [logarithmic widths](log-gcd.md) the gcd of the neighboring totients is typically a power of two of size $(\ln K)^{o(1)}$, sharpening this to $K/(\ln K)^{o(1)}$.

[A unique pair up to sign](unique-pair.md) gives another equivalent test. For some $j=K/2+O(1)$, ask for an integer cap at which only one projected pair fits and some real lift of it lies strictly under the cap. No estimate of the integer minimum is needed. [The finite certificates](experiments/rounding.md) at depths 512 and 1,536 still give uniqueness with the rounded cap increased by 50%. [Counting nearby witnesses](local-count.md) also gives an asymptotic formula for the number of integer solutions within one of any given solution under rationality.

[One extra column](relative-saving.md#4-a-test-using-just-one-additional-column) gives an equivalent test for irrationality. It suffices that for unbounded $K$ there is some $K/2\le j<\lfloor3K/4\rfloor$ with $5M_j\ge6M_{j+1}$. Under irrationality at least $K/200$ such steps occur simultaneously at unbounded depths. Rationality would force the ratios to tend uniformly to one. [Finite checks](experiments/steps.md) classify every step in this range at depths 96, 128 and 160.

[Three consecutive columns](three-columns.md) suffice to test irrationality. Take any prime $P\equiv3\bmod4$ with $P\ge7$ and start at $d=P-1$ with depth $d$. A relation with odd pairing always exists on $d,d+1,d+2$. If $S$ is rational the minimum peak coefficient has $d+O(\log d)$ bits. If $S$ is irrational it has $d/2+o(d)$ bits along an unbounded sequence, and adding $o(d)$ columns preserves this rate. The proof uses $\varphi(2P)=\varphi(P)$ to make a two-by-two matrix invertible with odd determinant. Section 4 gives an unconditional relation between the costs of the two parity choices at every width from 3 through $d$.

[The relative saving](dual-saving.md) from three to $d$ columns has normalized upper limit at least $0.32163$ if the sum is irrational. [Three successive intervals](successive-intervals.md) improve this to $0.326$. Under rationality it saves only $O(\log d)$ bits. The proof follows one rational approximation at a time between depths where the wider minimum is small.

[The height product](height-product.md) bounds the product of the odd minimum and the even minimum with odd first digit between $d2^d/(8g)$ and $3d2^d/g$, where $g$ is the gcd of the three weighted columns. At almost all these primes, every nonzero relation has height above $\exp(c\sqrt{\ln d})$. An improvement beyond every constant times $d^2$ along any unbounded sequence would prove irrationality.

[Bounded runs of consecutive primes](prime-clusters.md) give an unconditional power bound at selected starts. For any fixed number of columns $h\ge3$, every nonzero relation has peak above $X^c$ at each prime of many such runs in $(X,2X]$, for some $c>0$. The odd minimum there is at most a constant times $2^d X^{1-c(h-2)}/g_h$. The proof eliminates two tails using three nearby primes, then separates the remaining totients by varying a prime divisor.

[The experiment on three and four columns](experiments/three.md) compares exact minima at every eligible prime through 4,096 and measures the cost through width 64. At depth 1,030 the best pair costs 1,039 bits, all three columns cost 520 bits, four cost 510 and 64 cost 477. The combined improvement for the two parities at the fourth column is governed by a ratio of lattice areas.

[A drop in the gcd of the minors](four-columns.md) shows that adding the fourth column increases the index of the old two-column endpoint lattice in the new one by more than $X^{0.138}$ at a positive proportion of primes in $(X,2X]$. The gcd of the weighted columns also enters the height calculation and could offset this gain.

[One-unit rounding](one-unit.md) determines the minimum peak coefficient at any linear width to within one for all sufficiently large depths $K$, on the original columns starting at $K+3$. Keep the two integer parameters for the binary moment and the odd numerator, then allow real digits in the remaining constraints. If the resulting minimum is $R_*$, the true minimum is either $\lceil R_*\rceil$ or $\lceil R_*\rceil+1$. The last unit matters when testing height one. [A finite example](experiments/steps.md#a-real-optimum-that-rounds-one-short) certifies $\lceil R_*\rceil=433$ and $H=434$. [Three larger examples](experiments/rounding.md) certify the same one-unit gap through depth 1,536 with an exact score calculation whose number of arithmetic operations is independent of the height.

[Testing a proposed moment at height one](ternary-hull.md) gives a sufficient condition for converting the convex hull of its signed expansions to an exact ternary solution. For almost every moment the test works up to a thin layer at the boundary. The moments giving the right approximation could still all be exceptional.

[Spacing of starts](spacing.md) gives an unconditional lower bound of $2^{(1/2-o(1))d}$ for the peak coefficient at almost every prime start $P\equiv3\bmod4$ in $(X,2X]$, for widths $o(\ln X)$ and $\ln X=o(d)$ with $d\le X$. This also applies at the [first feasible width](first-odd.md) for a prescribed depth in that range.

## A height-one criterion

[The weighted equation](ternary-scalar.md) has a two-way criterion. The full sum is irrational if and only if at unbounded depths $K$ one can use coefficients $y_n\in\{-1,0,1\}$ on $K+3\le n\le CK$ with
$$
 F_0(y)\text{ odd},\qquad \sum_{j=1}^K 2^{K-j}F_j(y)=0,
 \qquad F_j(y)=\sum_n y_n\varphi(n+j)/2 .
$$
The proof uses multiplication by two and three and an exact two-dimensional subset sum result.

[Pointwise widths](pointwise-width.md) compare the fewest columns needed for an odd pairing and for a pairing of one at any given height and depth. For height one, let $f(e)=\sum_{p\nmid e}p^{-2}$ over primes. Width $O(2^{K/2}/\sqrt{f(e)})$ always suffices, with $e=K$ for odd pairing and $e=2\lceil K/2\rceil$ for pairing one. [The asymptotic formula](superlinear-width.md) shows that rationality would make both bounds sharp up to constants. In particular the ratio of the two minimum widths, unit over odd, would tend to infinity when $K+1$ runs through primorials.

[Prescribing the pairing](width-unit.md) strengthens the criterion to **$F_0=1$**. The same depths and width $K+o(K)$ suffice for every prescribed odd value $|F_0|\le K^{7/4}$ and every allowed partition in the compressed cube result below, with a separate vector for each. Even targets in this range are achievable unconditionally at every large depth. All limiting width formulas for odd pairings below also hold with the target fixed to one.

[Several weighted blocks](aligned-blocks.md) gives the same equivalence with **any fixed number of blocks** and **at most $(1+\epsilon)K$ consecutive columns** for any fixed $\epsilon>0$. Split the $K$ shifts into equal blocks and impose the weighted equation separately on each. A Vandermonde identity for translations isolates individual totient values using their multiplicativity. [Four nearby dilations](tight-support.md) gives a direct proof for one block.

[A growing number of blocks](growing-blocks.md) reaches $d\asymp\log K/\log\log K$ separately cancelled blocks, each of length $K/d$, with support ending at $(2+d^{-\nu})K$ for any fixed $\nu>0$. [Arbitrary cuts](cube.md) permits every partition into at most $(1/2-\epsilon)\log_2\log K$ blocks at the same unbounded depths, with a separate vector for each partition. In particular, one can require the first few shifts to vanish individually. The remaining step is to exhibit witnesses at unbounded depths without assuming irrationality.

[Corrections inside the interval](inside-width.md) proves the equivalence with width $K-2\log_2 K+O(1)$ at height two. One can keep all but $O((\log K)^{10})$ digits ternary while saving $\log_2 K$ columns. For height one, the same method works for all but a vanishing fraction of the possible binary moments that encode the signed digits, provided the phase condition holds. The exceptional set could contain all moments meeting that condition.

[Quadratic residues](quadratic-residues.md) give a larger **unconditional height-one** construction. On any fixed interval $[aK,bK]$ with $0<a<b$ we can attain $F_0=1$ and cancel every individual shift through
$$
 d(K)=\left\lfloor\exp\left(c\frac{\log\log K}{\log\log\log K}\right)\right\rfloor
 \qquad (0<c<(\log 2)/2)
$$
for all sufficiently large $K$. The proof uses signed sets of points with equal counts on lines of many slopes. Multiplicativity then isolates a single term. A weighted condition on the remaining shifts would still be needed for irrationality.

[Lifting to prime squares](prime-squares.md) goes beyond the endpoint $c=(\ln 2)/2$ in the preceding construction. One may use more than $2^{R/2}$ consecutive shifts, where $R$ is the largest number of initial odd primes whose product is at most $\ln K$. The proof counts projections modulo prime squares and controls all rational approximations by a common denominator. Section 5 treats a growing number of additional arbitrary shifts.

[The earlier construction](compressed-cube.md) uses a different encoding of the same multiplicative identities. On any fixed proportional interval $[aK,bK]$ with $0<a<b$, one can achieve $F_0=1$ and $F_j=0$ for $1\le j\le d(K)$ **unconditionally at height one**, where $d(K)$ grows faster than every fixed power of $\log\log K$. This number of cancelled shifts is still far too small relative to the column indices for an irrationality proof.

[A limit on aligning arguments](affine-limit.md) shows that cancelling proportional arguments within each class cannot on its own yield the short odd witnesses above. For polynomial indices and cost $2^{(1-\delta)K}$ or less, at least $\gg_\delta K/\log\log K$ classes must cancel against other classes in the weighted sum. The proof still applies if all arguments with a bounded number of prime factors are treated separately.

[Proportional cancellations at logarithmic depth](narrow.md) show that even slopes as large as $2^d$ cannot make all $d$ shifts cancel within proportionality classes at relative width $c\sqrt{\ln d}/d$. The weighted version allows different shifts to cancel against each other with a further $\ln\ln d$ loss at bounded multiplicity per slope.

[At least $(2-o(1))d$ signed columns](two-per-shift.md) are necessary at **any** relative width when cancellation uses only proportional classes, with slopes at most $\exp(Cd)$. This allows $d/(\ln\ln d)^2$ exceptional classes and arbitrarily many offsets per slope. The [initial count](anchor-count.md) gives nearly one column per shift. Grouping close offsets and requiring an opposite sign for isolated terms doubles the bound.

[Grouping by large prime factors](rough-groups.md) removes all factors from primes up to $K^\theta$ before grouping equal remainders. Even then, at least $\gg K/\log K$ groups have distinct subset sums modulo $2^K$, separated by at least $2^{(1-\delta/2)K}$. These groups must use other groups for cancellation. For any fixed $w$ they can all be required to have more than $w$ distinct large prime factors by taking $0<\theta<1/(w+2)$.

### Counting ordinary subsets

[Binary subset sums](binary-sums.md) counts distinct pairs $(F_0,W_{0,K})$ from ordinary subsets of the columns $K+3,\ldots,N$, where $N=K^4$. For rational $S$ the count is $N^{6+o(1)}$. For irrational $S$ it is of order $2^K N^4$ at unbounded depths, with **every** lattice point in any fixed central contraction of the convex hull attained. Subtracting two adjacent points gives $F_0=1$ and weighted sum zero at height one. Which growth rate holds is open.

[Several blocks on shorter intervals](dense-blocks.md) proves the full counting asymptotic for any fixed number of weighted blocks on columns $K+3,\ldots,N$ with $N=\lceil K(\ln K)^C\rceil$, with $C$ sufficiently large. Under irrationality the missing fraction of lattice points tends to zero at unbounded depths. Every lattice point in a fixed contraction of the difference body then has a ternary representation. [Full binary coverage](full-dense.md) then shows that the binary sums themselves fill every lattice point in any fixed central contraction of the convex hull at unbounded depths under irrationality alone. With finite irrationality exponent, all large depths work. [A direct proof of full coverage](shorter-binary.md) for one block works at unbounded depths with $N=\lceil K^{5/3+\epsilon}\rceil$ under irrationality alone.

## Individual cancellations at height one

[A small nonzero pairing](ternary-kernel.md) gives exponentially many ternary vectors with **every** $F_1,\ldots,F_K$ zero and $1\le F_0\ll_\epsilon K\log K$. Each fits in a translated block of length at most $(1+\epsilon)K\log_2 K$ on columns from $K+3$ through $(4+\epsilon)K\log_2 K$. The argument guarantees an odd pairing somewhere at or before the current position. It leaves open whether the pairing at the current position can be odd. Section 6 reaches $F_0=1$ with a gap of $\lceil\log_2 K\rceil+O(1)$ and weighted cost $o(2^K)$ on linear support, without prescribing the remaining binary residue.

## Individual cancellations with a prescribed gap

[Exact interpolation with a prescribed residue](gap-residue.md) gives an unconditional vector with $F_0=1$ and **every** $F_1,\ldots,F_K$ zero outside a gap of $\lceil(\log K)^2\rceil$ shifts. Its peak coefficient is at most $\exp(O(K/\log K))$ and it satisfies the binary congruence forced by rationality. Changing just the highest bit of that congruence has sharply different costs depending on $S$. If rational, it requires $2^K$ up to polynomial factors. If irrational, the subexponential bound works at infinitely many depths. The argument identifies a rational approximation to $S$ whenever the latter target is expensive.

[Bounding the remaining values](bounded-gap.md) also keeps all gap pairings $O(K^2\log^2 K)$. With **no gap** it gives a nonzero current pairing of magnitude $O(K\log K)$ and peak coefficient $\exp(O(\sqrt K\log K))$ at every sufficiently large depth. Its parity is unknown. Section 3 gives a single divisor governing which small current pairings can be attained at each precision, up to polynomial factors in the peak bound.

[Shifting backward](backward.md) recovers the **full constant term** of the common denominator as the divisor, including repeated prime factors, at all but $O(K\log K)$ starting positions from $K+3$ through $K^4/3$. At fixed positive exponential rate the upper and lower heights differ by a polynomial factor. The proof gives exact intermediate divisors for the underlying congruences and leaves the parity of that constant term open.

[The exact lattice of initial blocks](prefix.md) gives all short prescribed blocks $(F_0,\ldots,F_g)$ followed by zeros, up to a quantified loss in height. At a good starting position the first gap permitting odd $F_0$ is the index of the first odd coefficient of $Q_B$. The first permitting $F_0=1$ is the first index where the coefficients up to that point have gcd one. Section 4 determines exactly when the extra binary residue is possible at this scale.

## What the minimum width would tell us

[Width versus rational approximation](width-rate.md) gives exact expressions for the lower and upper limits of the shortest width divided by $K$. These limits agree across three problems, from one weighted equation with coefficients up to $2^{o(K)}$ to ternary solutions for every partition into a slowly growing number of blocks.

* Irrationality is equivalent to bounded width divided by $K$ along some unbounded sequence. A bound at **all sufficiently large depths** is equivalent to irrationality with finite irrationality exponent.
* If $S$ is algebraic irrational, the minimum width divided by $K$ tends to one. A fixed positive percentage saving infinitely often would imply transcendence.

The proofs leave the approximation exponents of the actual $S$ undetermined.

[Choosing the depths in advance](deleted-width.md) shows that for any increasing sequence with $R=\limsup K_{i+1}/K_i<\infty$, irrationality is equivalent to $\liminf_i m(S,K_i)/K_i\le 2R-1$. In particular, one can look just at powers of two and allow width $(3+o(1))K$ along a subsequence. The same note relates widths after deleting prime powers to the arithmetic of $S$.

## What can be proved on logarithmic intervals

[Unconditional separation](local-injective.md) gives distinct subset sums modulo $2^D$ at almost every start $n$ for the first $\lfloor c\sqrt{\ln X}\rfloor$ weighted columns of the local test, with a fixed small $c>0$ and the length fixed on each dyadic interval $[X,2X)$. The proof varies one large prime factor after the last occupied digit. The test for irrationality needs a longer list of order $\log n$.

[The smallest signed sum](tail-minimum.md) identifies the exponential rate on these shorter lists. With $h=\lfloor c\sqrt{\ln X}\rfloor$ consecutive tails normalized by the starting index, the minimum absolute sum over nonzero ternary vectors is $3^{-h+o(h)}$ at almost every start. This remains true with the binary moment restricted to multiples of any fixed odd integer. Rationality would force this rate for the smallest modular gap too. [Exact experiments](experiments/tail-min.md) check 960 minima through $h=20$.

[Uniform estimates on short intervals](short-tail-windows.md) give an unrounded test using $\lceil\log_2 n\rceil+(\ln\ln\ln n)^{1+o(1)}$ consecutive totients. Take the median normalized gap over nearby endpoints. Rationality forces this median to decay as $3^{-h+o(h)}$ at every sufficiently large start, for the slower choice of $h$ there. Irrationality is equivalent to the median exceeding one at unbounded starts. Section 4 constructs exceptional intervals by prescribing large prime factors.

[Rounding the columns](rounded-local.md) gives a different test using only $(1+o(1))\log_2 n$ consecutive totients. It also explains a limitation. On windows just below length $\log_2 n$, identical values and any fixed finite set of prime laws permit both rational and irrational completions along a subsequence.

[Joint high words](high-words.md) proves that one can read $\gg\ln X/\ln\ln X$ bits from a list of nearby tails and get a joint distribution approaching uniform in total variation. With a fixed spacing the entropy reaches $\gg\ln X$ bits. A high word of length $\lfloor c\sqrt{\ln X}\rfloor$ is asymptotically independent of the weighted prefix modulo the large common divisor in the repetitions argument. The proof varies prime factors at many shifts simultaneously.

[Entropy of middle bits](middle-entropy.md) proves that any sufficiently long consecutive $w$-bit window of the integer part of an actual tail has at least $w/2-o(w)$ bits of entropy at a random start. Two adjacent tails have at least $w-o(w)$ jointly. This applies also to the bottom windows of the local weighted sums. It leaves the fractional part undetermined.

## Current experiments

[A test on a logarithmic interval](experiments/local.md) drops the parity condition entirely. Irrationality is equivalent to **absence** of nonzero ternary relations modulo $2^D$ for the indicated weighted columns at unbounded starts $n$. The test uses only $(3+o(1))\log_2 n$ neighboring totients. At $n=10^{12}$, 146 totients certify distinct residues for all $2^{46}$ ordinary subsets modulo $2^{100}$ by a two-dimensional lattice calculation.

[Modular heights](modular-height.md) gives the exact minimum peak coefficient $\lceil Q/(2^h-1)\rceil$ at width $h$ for the weighted equation modulo a large common divisor with odd pairing. For typical prime starts $P\equiv3\bmod4$ and sampled depths the order $Q$ uses almost the whole modulus on a logarithmic scale. [Exact comparisons](experiments/modular_height.md) show how far the corresponding integer equations can be from their modular versions.

[The first feasible width](first-odd.md) gives an exact two-column test for the full integer equation at prime starts $P\equiv3\bmod4$, allowing arbitrary coefficient size. For $P$ uniform in $(X,2X]$ and $4\ln\ln X\le d\le X$, put $L=\ln\ln X$ and $b=\sqrt{6L/\ln L}$. The first feasible offset $J$ has $\Pr(J>tb)\to1/(1+t)$. At $d=\lceil2\log_2 X\rceil$ even the best coefficients at this first width typically grow at least as fast as $\exp(c\sqrt{\ln X}/J)$. [Finite checks](first-odd.md#5-finite-checks) compare the exact test and the endpoint rule on 8,320 prime starts.

[Exact unit pairing](experiments/unit.md) gives ternary vectors with $F_0=1$ and every shift through $K$ zero at all depths through **22**. At $K=22$ only 63 digits are nonzero. At $K=23$ a verified unit pairing uses a single $-2$, with all other digits ternary. At $K=128$ the verified peak is 126. Leaving shifts 1–8 free, the two opposite residue targets each have a verified peak of 97 on the same 384 columns. The larger heights are upper bounds.

[Exact minimum widths](experiments/minwidth.md) for the weighted equation with height one are **less than $K$** at all ten tested powers of two from $128$ to $65536$. For $K=65536$ the shortest interval starting at $K+3$ has **65,508 columns**. The [verifier](experiments/minwidth.py) checks the vectors and excludes every shorter interval by enumerating a two-dimensional lattice and optimizing over all signed expansions.

[Exhaustive scan](experiments/outliers/README.md) over $50\le K\le5000$ shows the largest saving $K-m$ is 31 columns at $K=4281$. Relative to the benchmark $K-2\log_2 K$, depth $2149$ has the largest saving, about 7.86 columns. An autocorrelation calculation proves a parity effect in the quadratic bound used for the test.

For the stronger condition $F_1=\cdots=F_K=0$, [small odd witnesses](experiments/README.md) contains integer vectors and the independent check `python3 experiments/verify.py`. Coefficients of magnitude at most one suffice at every depth through 22. Verified upper bounds extend to depth 128, where the best height found is 58. [Exact enumeration](experiments/exact.py) also gives minima through depth 20 on intervals of exactly $2K$ columns.

[Counting parity tests](parity.md) gives a short odd witness at every sufficiently large depth if we leave $\lceil\log_2 K\rceil+C$ intervening shifts free. With a variable gap, a positive proportion of gaps through $(1+\epsilon)K\log_2 K$ admit witnesses of height one. Section 4 reduces this to **one free shift** when the future equations are combined with their binary weights. Section 5 gives a cheap construction for that weaker problem and explains why the remaining residue modulo four matters.

[Successive minima](minima.md) gives a necessary condition for rationality. The geometric mean of the coefficient heights needed to span the integer kernel modulo two is $O(\sqrt K)$ on the experimental columns, yet rationality would force a jump between consecutive heights by a factor of at least $2^{(1/2-o(1))K/\log_2 K}$. [Rank certificates](experiments/profiles) verify that at depth 128, coefficients at most 96 suffice to span all 256 directions modulo two on 384 consecutive columns.

## Where to continue

[Integer interpolation](interpolation.md) proves full integer span of length-$k$ shifted normalized totient vectors already on a linear interval ending at $\max(2B+5k,32k)$ for starting index $B$. The [odd-prime argument](odd-interpolation.md) reduces the recurrence order each time it uses a new prime. [Determinants](determinants.md) improves the corresponding coefficient estimate and derives a bound across integer bases. For the binary question, the key gap is the cost of an integer combination that cancels the next $K$ shifts and has odd pairing at the current position. An absolute weighted cost $o(2^K)$ for unbounded $K$ would suffice. [Binary rank](binary-rank.md) proves existence on exactly the $3K$ experimental columns for every $K$, and the improved determinant bound gives cost at most $(C K)^K$. [Simultaneous binary rank](affine-rank.md) proves independence over $\mathbb F_2$ on a linear interval even when all shifts at slope three are included alongside the original rows. The [prediction estimate](short-distance.md) shows that on those same columns a peak coefficient of $o(2^K/K^{3/2})$ at unbounded depths would suffice.

[Jumps at typical depths](typical-jumps.md) strengthens the [selected-depth result](slope-jump.md). For every fixed $A>1$ take the full interval $t+3\le n\le t^A$ with shifts $0,\ldots,t$. Rationality would force both the ordinary and mod-two successive minima to have an adjacent ratio with logarithm $\gg_A t\sqrt{\log\log t}/\log t$, at the same index, for all $t$ outside a set of logarithmic density zero.

[The cost of the odd pairing](typical-parity.md) identifies the exponential growth rate of the least peak coefficient at the same depths, up to an error tending to zero outside a set of logarithmic density zero. For any fixed $A>1$ it is the largest $\log M(R)/\deg R$ among the even-constant irreducible factors of the accurate dual approximations defined there, or zero if absent. Including odd constant terms as well gives the rate for spanning the entire kernel. Rationality would give the permitted factor $2-x$.

The following arguments study what could make every odd witness expensive.

* [Smith normal form of the carry rows](carry-lattice.md) gives an exact consequence of rationality. On long enough intervals the integral carry would map the cancellation lattice onto $\mathbb Z$. The note determines the invariant factors for arbitrary subsets of the shifted rows and carry rows.
* [Sharp real approximation](carry-distance.md) proves that predicting $T_{n+K}$ from the first $K$ shifted totient rows has least Euclidean error of order $N^{3/2}/\sqrt K$ on long intervals. The [nearly linear estimate](shorter-sampling.md) gives both bounds for $N\ge C K\log^3(2K)$, improving the [quadratic threshold](quadratic-distance.md). This sharpens the necessary size of an odd witness under rationality by a factor of $\sqrt K$ in Euclidean norm.
* [Dual lattice structure](dual_structure.md) shows that exponentially accurate approximations to integer rows share a recurrence of degree $O(\log K)$. [Coefficient recovery](recovery.md) extends this to right endpoints as small as $C K\log^2(2K)$. The recurrence $2-x$ remains possible asymptotically.
* [Testing the binary factor](binary-factor.md) reduces its occurrence to one rational approximation with polynomial losses. The finite certificate excludes exact relations containing $2-x$ for $32\le K\le499900$ with denominator degree at most $4\lceil\log_2 K\rceil$ and the explicit $K^6$ size bounds of Section 3. Through depth 9,600 the polynomial coefficients can be arbitrarily large. Through 3,900 the degree bound can also be relaxed to $K$.
* [Persistence across scales](cross-scale.md) characterizes recurring fixed factors. A factor can supply the parity constraint at its optimal rate if it persists and has even constant term. Even sporadic occurrences of $2-x$ at infinitely many depths with a fixed positive rate would force $S$ to be rational or Liouville.
* [Short intervals](short-distance.md) proves an $O(K)$ upper bound on the same error on the experimental $3K$ columns, down from $O(K^{3/2})$. The [finite intervals](experiments/distance.txt) give both sides numerically, with the error divided by $K$ ranging from 0.7514 to 1.0427 at the 11 tested depths.
* [Distribution of tails](carry-density.md) proves a smooth limiting density for $T_n/n$, jointly for fixed distinct dilations. On $X\le n<2X$ the finite Fourier estimates reach frequencies $\exp(c\sqrt{\log X})$. The frequency needed to contradict a fixed rational denominator is of order $X$.
* [Dyadic frequency bands](bands.md) give cancellation for almost every $k\in[l,2l]$ at frequencies $2^k$ of the normalized tail and finite prefix when $(\ln\ln X)^2\le l=o(\ln X)$. At each such $l$ a block of $l$ bits also has entropy $l-o(l)$, even after conditioning on a short binary orbit. The estimate is uniform over starting values of the recurrence, which limits what it can prove about the actual sum.
* [A rational comparison](grid-comparison.md) preserves the low residues almost everywhere, agrees with the totient at all integers having at most a prescribed number of distinct prime factors, and approximates the normalized tail even at frequencies $o(X/G)$, where $G$ is the common power of two in the repeated-tail argument. It can keep [infinitely many exact prime identities](grid-infinite.md) for any set of primes with counting function $o(\ln X)$.
* [Dilated carries](dilations.md) uses averages over arithmetic progressions to separate direct combinations of dilated tails from the original shifted rows, even when the first tail is included in the span. [All offsets](all-offsets.md) extends this to arbitrary integer coefficients on every offset through $K$ and classifies the exact dependencies.
* [Parity from one occurrence](finite-parity.md) shows how an even constant term in a single factor forces expensive odd witnesses later on the remaining interval. Section 5 expresses the limiting growth of the minimum peak coefficient above a fixed threshold in terms of the factors, for all but countably many interval exponents $A>4$.
* [Counting factors across depths](history.md) bounds the degree of the least common multiple over all depths through $X$ at any fixed accuracy rate $c>0$. On the $K^4$ intervals this degree is at most $(4/(3c)+o(1))\log X$.
* [Limits of the small-prime identities](comparison.md) constructs comparison sequences that obey a growing set of prime identities and have full integer span but require very large odd witnesses.
* [Other algebraic arguments](other-values.md) shows that even the exact prime identities for any fixed finite set of primes, all prime-power values and the residues modulo four permit a dyadic binary sum while every other nonzero algebraic argument in the disk gives a transcendental value.
* [Modular identities](modular.md) expresses the algebraically independent Eisenstein values using infinite sums over higher bases. It also rules out finite linear identities expressing a nonzero combination of dilations, twists and derivatives as a sum of holomorphic quasimodular forms and a rational function.

## Prescribed divisibility and binary digits

[Divisibility at odd primes](odd-valuations.md) finds a transition for the actual weighted column $W(n,d)=\sum_{j=1}^d 2^{d-j}\varphi(n+j)$. For any fixed odd prime $p$, a block of length at most $(\ln X)^{1/(p-1)-\delta}$ typically retains order $\ln\ln X$ factors of $p$. At lengths from $(\ln X)^{1/(p-1)}$ to $X$ the valuation is at most $(\ln\ln X)^\epsilon$ at almost every start for every fixed $\epsilon>0$. The same small upper bound holds for the full weighted prefix.

[Higher moments of nearby pairs](valuation-moments.md) strengthen this to a bound $O_k(T^{-k}+(\ln\ln X)^{-k/2})$ for the probability of valuation above $T\ge1$ at any fixed odd prime, for the prefix and for blocks at least $\ln X$ long. Thus any threshold tending to infinity works. A uniform extension to growing primes bounds the mean number of extra digits used by the common modular witness.

[Repeated tails at primes](prime-collisions.md) gives a necessary condition for rationality involving the full series. For almost every prime $P\in[X,2X]$, the exact tail $T_{P-1}$ would occur at least $(\log X)^{2\log 2-1-o(1)}$ times among prime centers in this interval. A particular sum of nearby tails would have multiplicity greater than every fixed power of $\log X$.

[Keeping both ends of the coefficients](edge-bits.md) proves irrationality when the top and bottom groups of bits of each totient are retained with their original place values. For $m=\lfloor\log_2 n\rfloor$ the top count may be $1+o(\sqrt m)$, fixed per dyadic block, and the bottom count may be $\lfloor c\sqrt{\log_2 n}\rfloor$ for any fixed $0<c<\sqrt{13/15}$. The middle bits remain the gap.

[Improved prime bounds](harman.md) raise the cutoff for individual low-bit truncations to any fixed multiple below $0.97324\ldots$ of $\sqrt{\log_2 n}$, and give linear independence for consecutive fixed offsets at any positive rate below $0.66977\ldots$. [Prescribed words at primes](prime-bits.md) simultaneously controls high and low bits of the central totient and divisibility at adjacent indices. Even after these prescriptions the high words of the two surrounding sums have joint min-entropy within a constant of their total length.

[Counting congruence classes](crt-density.md) builds on [oubagaku's truncation bounds](https://github.com/JWKNT/erdos249/pull/1). For every fixed $\gamma>15/13$ and $X=2^{\gamma K^2}$, at least $X\,2^{-K^2/2-O_\gamma(K\log K)}$ integers $n\in[X,2X]$ have $2^j\mid\varphi(n+j)$ throughout $1\le j\le K$. [Conditional high digits](conditional-bits.md) allows arbitrary words of length proportional to $K$ in the high bits of the integral block and the following tail, simultaneously. The low bits remain uncontrolled.

[A single selected bit](single-bit.md) can come from any position, including the top bit, if its position is fixed within each dyadic interval. With unit weight, the resulting series is irrational whenever the selected bits are nonzero infinitely often. [Bounded valuation errors](rough-endpoint.md) prove linear independence for some families of growing truncations spaced a fixed number of bits apart.

[Isolating one value](isolated-residues.md) classifies the sums of bounded integer functions of the lowest $o(\log n)$ bits, with functions fixed on each dyadic block. The extension to growing observations uses [primes with prescribed neighboring divisibility](prime-center.md). It permits consecutive offsets in the linear independence theorem for truncations at $\lfloor c\sqrt{\lfloor\log_2 n\rfloor}\rfloor+j$, $0<c<13/(15\sqrt2)$ and $j\ge0$.

[Growing truncations](truncations.md) proves irrationality and linear independence for families retaining a growing number of low bits. Its last section shows the exact obstruction to extending that argument to all bits. [Möbius approximants](mobius.md) bounds how well two classes of finite Lambert sums can approximate the full value even after denominator reduction.

[Omitting primes in the Möbius sums](omissions.md) gives an unconditional separation estimate. For either normalization of the Möbius sum, omitting the multiples of a large prime $p$ changes the value by a number whose distance after multiplication by any $1\le q\le\exp(c2^p)$ from the nearest integer is at least $\exp(-Cp2^p)$. Section 5 proves algebraic independence for the differences between the two normalizations across primes. These conclusions still allow rationality of the original sum.

## Deleting prime powers

[Finite prime supports](smooth.md) proves algebraic independence of the sums over integers with a prescribed finite nonempty set of prime divisors, including polynomial weights. The complementary totient sums retain a density-one set of terms. They are jointly algebraically independent over $\overline{\mathbb Q}(S)$ with at most one exception. If $S$ is algebraic there is no exception. Section 7 gives an elementary effective bound for prime powers alone.

[A test via a single deletion](deleted-powers.md) puts $C_p=S-1/2-\sum_{r\ge1}\varphi(p^r)2^{-p^r}$. Then $S$ is irrational with finite irrationality exponent if and only if **some** prime $p\ge3$ gives irrational $C_p$ with $\mu(C_p)<p$. For $p=5$, rational $S$ would give $\mu(C_5)=5$ and algebraic irrational $S$ would give $\mu(C_5)\le7/2$. The actual exponent remains unknown.

## Reproduce the finite exclusion

Run `python3 certificate.py 1000000` from this directory. It uses only the standard library. The recorded [output](certificate.txt) identifies the integers by their bit lengths and SHA-256 digests of the unsigned big-endian bytes.

For $N=2{,}000{,}128$ let $t=\sum_{n=1}^N\varphi(n)2^{N-n}$. Then
$$
 t<2^N S<t+N+2
$$
by bounding the tail with $\sum_{j\ge1}(N+j)2^{-j}=N+2$. The script searches for integers $u>0,v$ and verifies by integer arithmetic that
$$
 0<ut-2^Nv<u(t+N+2)-2^Nv<2^{N-1{,}000{,}000}.
$$
Thus $0<uS-v<2^{-1{,}000{,}000}$. If $S=a/b$, multiplying by $b>0$ gives a positive integer, so $b>2^{1{,}000{,}000}$. The search algorithm needs no accuracy assumption because the final verification checks both integer endpoints. The script also checks $\gcd(u,v)=1$ and the size of $u$. This gives $|qS-p|>2^{-1000050}$ whenever $1\le q\le2^{999999}$, by the [determinant argument](binary-factor.md). These finite bounds leave irrationality open.
