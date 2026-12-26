# A local restriction and the frequency of large signed residues

The [leading constant](paired-boundary.md) for the maximum leaves a natural question. Can one get a discrepancy by accounting for the fact that the smaller positive tail cannot be zero? We give a sharper upper bound under avoidance and an unconditional lower bound which again meets it. There is also a restriction at **each individual start**, and a count showing how rare the largest allowed residues must be.

We work with exactly the signed sum of odd proper divisors from the [single-start test](paired-one.md#1-the-test), with the original odd pairing. Use the strict gaps of [the strengthened gap lemma](paired-gap-primes.md#4-bringing-the-cutoff-closer-to-the-prescribed-primes), including its final choice of $Q$. In particular
$$
 X=2^{m-1},\qquad B=\ln m,\qquad W=\ln B,\qquad
             p\le .005B\ \Longrightarrow\ p\mid G
                      \quad(p\ \text{prime}).
$$
As in the [boundary calculation](paired-boundary.md), let $2m\le J\le m^{1.04}$ be divisible by twelve, $A=3n+J$, and use the starts $n\equiv0\bmod4$ in that calculation. Write $R(n)$ for the signed representative of the integer numerator modulo $2^{J+3}$, and $M_X=\max_n |R(n)|/X$. A start hits if one of the five full readings gives $3,4,5$ during $n,\ldots,n+J+2$.

## 1. A family of thresholds

Set
$$
 \begin{gathered}
 b=\ln 2,\qquad K=\sqrt{2W/b},\qquad H=12\lceil 2K/12\rceil,\qquad
 \lambda_p=\ln(p/(p-1)),\qquad C_0=\sum_p\lambda_p/p,\\
 d_m=\exp(-bK-b/2-C_0),\qquad u_0=W-\ln W .
 \end{gathered}
$$
For $z\equiv0\bmod12$ put $a_j(z)=2^{-j}\prod_{p\le H,\ p\mid z+j}(1-1/p)$ for $1\le j\le H$. Define
$$
 \begin{aligned}
  P_z(u)&=\max_{\substack{x_j\ge0\\\sum x_j\le u}}
                      \sum_{j=1}^H a_j(z)(1-e^{-x_j}),\\
  P(u)&=\max_{z\equiv0\bmod12} P_z(u).
 \end{aligned}                                                    \tag{1}
$$
The outer maximum uses only residues through $H$. The inner one is solved by a single real equation in Section 3. Here $x_j$ measures the logarithmic loss of a totient ratio at one slot.

**Maximum.** For every sufficiently large scale,
$$
 \begin{aligned}
  M_X&\ge 2.64P(u_0)-o(d_m) &&\text{unconditionally},\\
  M_X&\le 2.64P(u_0)+o(d_m) &&\text{if the scan has no hits}.
 \end{aligned}                                                    \tag{2}
$$
In terms of the [previous constant $C$](paired-boundary.md#1-the-constant-and-a-computable-upper-bound),
$$
        P(u_0)=C-d_m\left(K+\ln W+O((1+\ln\ln K)^2)\right).        \tag{3}
$$
The first loss $K d_m$ is the [minimum size of a single normalized positive tail](small-tail-pairs.md#1-the-answer) to leading order. The additional loss $d_m\ln W$ comes from the small primes shared by the two arguments. Such primes cannot selectively shrink just one side of a difference.

**Frequency.** For fixed $0<\theta<1$ let $F_X(\theta)$ be the fraction of the eligible starts satisfying
$$
                    |R(n)|/X>2.64 P(u_0+\ln\theta).               \tag{4}
$$
For every sufficiently small fixed $\delta>0$ and all sufficiently large scales,
$$
 \begin{aligned}
        F_X(\theta)&\ge \exp(-m^{\theta+\delta})
                                          &&\text{unconditionally},\\
        F_X(\theta)&\le \exp(-m^{\theta-\delta})
                                          &&\text{if the scan has no hits}.
 \end{aligned}                                                    \tag{5}
$$
The lower threshold in (4) differs from $2.64P(u_0)$ by $(2.64\ln(1/\theta)+o(1))d_m$. The thresholds use the finite formula (1), since the expansion (3) alone does not resolve this difference.

**Individual test.** For (4) to hold at a nonhitting start, the following is necessary for any fixed $0<\delta<\theta$ and all large scales. Choose the side
$$
        a=\begin{cases} A & R(n)>0,\\ A+G & R(n)<0 .\end{cases}
$$
At least $m^{\theta-\delta}$ **distinct primes** $p$ between $m^{\theta-\delta}$ and $m^2$ with $p\nmid G$ must divide
$$
                              \prod_{j=1}^H(a+j).               \tag{6}
$$
They must be on this particular side even when the other side has many such primes. One violation at each of unbounded scales would give irrationality. A frequency exceeding the second bound in (5) would also suffice. We have no such violation.

## 2. An upper bound using only the primes on one side

For an integer $a$ equal to $A$ or $A+G$, define
$$
  x_j(a)=\sum_{\substack{p\mid a+j\\p\nmid G}}\lambda_p,\qquad
  U(a)=\sum_{j=1}^H x_j(a).
$$
For large $m$ all these primes exceed $.005B>H$, so they occur at most once per side. Use the side $a$ from the individual test. At any nonhitting start with nonzero residue,
$$
 \frac{|R(n)|}{X}
 \le\frac{A}{X}\sum_{j=1}^H a_j(A)(1-e^{-x_j(a)})
          +O\left(2^{-H}+\frac{G+H}{X}\right)
 \le 2.64 P_A(U(a))+o(d_m).                                    \tag{7}
$$
Indeed [the individual prediction (3)](paired-boundary.md#1-the-constant-and-a-computable-upper-bound) replaces $R(n)$ by $T(n)$ to exponentially small absolute error. In the first $H$ terms replace each argument multiplying its totient ratio by $A$, at the displayed error after scaling. In the direction of the sign of $R(n)$, the difference of ratios at slot $j$ takes the form
$$
           \prod_{p\mid G,\ p\mid A+j}(1-1/p)\,
                         (e^{-x_j(a')}-e^{-x_j(a)}),
$$
where $a'$ is the other side. This is at most $2^j a_j(A)(1-e^{-x_j(a)})$, even if the original difference was negative. This step prevents charging common factors in the budget. The discarded tail has size $O(2^{-H})$ after scaling, and $G/X\ll(\ln X)^{-1/24}$ in the strict grouping. Both are $o(d_m)$.

For every start and either side we have
$$
                    U(a)\le W-\ln W+o(1)=u_0+o(1).              \tag{8}
$$
For primes through $m^2$ one must use a more precise break than $m^2$. Count first those through $m H$, using [Mertens' estimate](https://terrytao.wordpress.com/2013/12/11/mertens-theorems/) and $\lambda_p=1/p+O(p^{-2})$. Their total loss is at most
$$
  \ln\ln(m H)-\ln\ln(.005 B)+o(1)=W-\ln W+o(1).
$$
Above $mH$, the logarithm of (6) is $O(mH)$, so the sum of losses is $O(1/\ln m)$. This proves (8). More generally the primes through $m^\nu$ for fixed $0<\nu\le1$ have total loss at most
$$
                            u_0+\ln\nu+o(1).                    \tag{9}
$$

## 3. Optimizing the losses

For $u>0$ let $\sigma=\sigma_z(u)$ solve
$$
              \sum_{j=1}^H(\sigma+\ln a_j(z))_+=u .             \tag{10}
$$
The left side is continuous, strictly increasing once positive and tends to infinity. The maximizing $x_j$ are $(\sigma+\ln a_j(z))_+$. In fact all positive coordinates have marginal derivative $e^{-\sigma}$, and every unused coordinate has initial derivative at most that value. Concavity proves optimality. Thus
$$
     P_z(u)=\sum_{j=1}^H (a_j(z)-e^{-\sigma})_+,\qquad
                     P_z'(u)=e^{-\sigma}.                      \tag{11}
$$
The derivative formula also follows by taking the one-sided derivatives between changes of the positive set.

We record the precision needed for (2) and (5). Uniformly in $z$ and $u=u_0+O(1)$,
$$
 \begin{aligned}
    \sigma_z(u)
       &= bK+b/2+C_0-\frac{\ln W}{K}
                         +O\left(\frac{(1+\ln\ln K)^2}{K}\right),\\
    P_z'(u)&=(1+o(1))d_m .
 \end{aligned}                                                   \tag{12}
$$
To see this put $k=\lfloor K\rfloor$ and $f_j=2^j a_j(z)$. Each prime through $H$ occurs $k/p+O(1)$ times among the first $k$ slots. Hence
$$
          \sum_{j\le k}\ln f_j=-kC_0+O(1+\ln\ln K),
          \qquad |\ln f_j|\ll 1+\ln\ln K .
$$
Here the omitted tail of $C_0$ times $k$ is bounded by summing $O(k/p^2)$. At $\sigma_0=bK+b/2+C_0$, the sum in (10) through $k$, without positive parts, is $W+O(1+\ln\ln K)$ since $b(kK-k^2/2)=W+O(1)$. Restoring the positive parts and including the later slots changes this by $O((1+\ln\ln K)^2)$, since only that many units of loss can lie within $O(1+\ln\ln K)$ places of the cutoff. The slope of (10) is $K+O(1+\ln\ln K)$ throughout $[\sigma_0-1,\sigma_0+1]$. This proves (12).

Consequently for bounded $s<t$,
$$
     P(u_0+t)-P(u_0+s)=(t-s)d_m(1+o(1)) .                     \tag{13}
$$
Use (12) at a maximizing residue for each endpoint to get both bounds. Also $\sum_{j\le H}\min(a_j(z),e^{-\sigma})=e^{-\sigma}(K+O(1+\ln\ln K))$, since the terms beyond $k$ sum to $O(2^{-k})$. The maximum total $\sum_{j\le H}a_j(z)$ differs from $C$ by at most $2^{-H}$. Subtracting the uniform loss using (12) proves (3), including the $\ln W$ term. Equations (7), (8) and (13) give the upper bound in (2).

## 4. From a large residue to many prime factors

Suppose (4) holds at a start without a hit. Equations (7) and (13) imply
$$
                          U(a)\ge u_0+\ln\theta-o(1).
$$
Apply (9) with $\nu=\theta-\delta$. The primes in $(m^\nu,m^2]$ on that side must contribute at least $\ln(\theta/\nu)-o(1)$, since the larger primes have negligible mass as in (8). Each contributes at most $(1+o(1))m^{-\nu}$. To obtain the claimed count with coefficient one, first apply this argument at $\nu=\theta-\delta/2$, then enlarge the interval to begin at $m^{\theta-\delta}$. This proves the individual test.

For the frequency bound apply the individual test with $\delta/2$ in place of $\delta$. Put $s=\lfloor m^{\theta-\delta/2}\rfloor$. Count all $n\in I_X$ on either side with $s$ distinct such primes dividing (6). Each prime specifies at most $H$ classes of $n$ and the classes at distinct primes combine by the Chinese remainder theorem. Dividing by the number $\gg X$ of eligible starts, the fraction is at most
$$
   O\left(\frac{(H\sum_{m^{\theta-\delta/2}<p\le m^2}1/p)^s}{s!}
                    +\frac{(Hm^2)^s}{X}\right)
                        \le\exp(-m^{\theta-\delta}).
$$
Indeed the prime sum is bounded in terms of $\theta,\delta$ and $s\ln m=o(m)$. This also bounds the proportion of starts satisfying (4) **without a hit**, even in a scan containing hits.

## 5. Obtaining the opposite bounds on the same gaps

We prove an unconditional supply, for each fixed $0<\gamma\le1$, of starts with
$$
               |R(n)|/X\ge2.64P(u_0+\ln\gamma)-o(d_m).         \tag{14}
$$
Take $y=m^\gamma$ for $\gamma<1$ and $y=m/(\ln m)^2$ for $\gamma=1$. The primes
$$
                   BW^4<p\le y,\qquad
                   p\nmid G+e\quad(-H\le e\le H)
$$
have total $\lambda_p$ equal to $u_0+\ln\gamma+o(1)$. Indeed $\ln\ln(BW^4)=\ln W+o(1)$, and the [gap lemma (4)](paired-gap-primes.md#4-bringing-the-cutoff-closer-to-the-prescribed-primes) bounds the cost of the exclusions by $O(H W^{-4})=o(1)$.

Choose a budget $u'=u_0+\ln\gamma-o(1)$ below both the target and this available sum, reserving $2H/(BW^4-1)$ extra mass for rounding. Take $z$ and $x_j$ realizing $P(u')$. Select $n$ with
$$
       .88-2d_m^2 \le n/X\le .88-d_m^2,\qquad
       A+G\equiv z\bmod\operatorname{lcm}(12,\prod_{p\le H}p).
$$
These conditions on $n$ give an interval and one class of two-part four. Assign disjoint groups of the available primes to the lower slots $A+j$, stopping for each slot as soon as the assigned $\lambda_p$ sum reaches $x_j$. The reserve covers all overshoots. Force the primes to divide their assigned arguments. None hits any upper slot by the exclusions. At every remaining prime in $(H,y]$ choose a class missing every upper slot. Here $p>H$ provides such a class, and additional hits on the lower side are harmless.

The progression has modulus $\exp(O(y))$ and two-part four. The interval has length $X d_m^2$, and so it contains $Z\ge X\exp(-O(y))$ candidates. For each upper slot the mean of the lost reciprocal sum over primes above $y$ is $O(1/y+m/Z)$ by [counting on the progression](paired-boundary.md#3-making-the-boundary-sum-large). Thus on all but $o(Z)$ candidates the sum of the losses over the $H$ upper slots is $o(d_m)$, by Markov's inequality. We can also exclude $D\mid3n+i$ through $i=J+H$ at cost $O((J+H)(1/D+1/Z))=o(1)$ in proportion.

Both $A$ and $A+G$ now have exactly the chosen prime factors through $H$ at the corresponding slots, since these primes divide $G$. Thus the first $H$ terms of the boundary sum satisfy
$$
                     T_H(n)/X\ge 2.64 P(u')-o(d_m).
$$
This uses $G/X=o(d_m)$, $A/X=2.64+o(d_m)$, and the upper bound $2^j a_j(z)e^{-x_j}$ on each lower ratio. The [finite shift identity (5)](paired-boundary.md#2-a-finite-identity-giving-a-lower-bound) applies with shift $H/3$ even though $H$ grows, since $2^H X=o(2^J)$. As $2^{-H}=o(d_m)$, it gives (14) for $n$ or $n+H/3$ using (13). Each resulting start is counted at most twice.

For $\gamma=1$ this gives the first line of (2) on $X^{1-o(1)}$ starts. For $\theta<\gamma<\min(1,\theta+\delta)$, (13) gives a fixed positive multiple of $d_m$ in slack over the threshold in (4). The number of starts is at least $X\exp(-O(m^\gamma))$, proving the lower bound of (5).

The large residues obtained by this proof are consistent with the necessary prime factors in (6). The remaining question is whether a large residue can occur on the wrong side of this local test or without the required prime mass.
