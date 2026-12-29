# Recovering the numerator extends the Fourier bound to all upper ranks

The leading bound of [Incidence](paired-intact-incidence.md)
extends up to the full row count $N$. We also get a lower bound
on the Fourier mass left after deleting the largest coefficients
at a selectable rank. For consecutive starts the estimates use
only the two intact first harmonics of the original odd pairing.

The proof compares a fixed target fraction with several others.
Even when their differences have many possible values, each
comparison recovers some residues of the original numerator
given the others. Reading the comparisons in reverse order then
recovers the numerator itself.

## 1. Statements

Keep the notation, legal parameters and either factorization of
[Incidence §1](paired-intact-incidence.md#1-statements).
In particular $m=1+\lfloor\log_2 X\rfloor$, $B=\ln m$,
$T=\sqrt B$, $N=\lfloor X^{.8}\rfloor$ and
$j=\lfloor\log_2(X/(m\exp(uT)))\rfloor$ for fixed $u>0$.
At $u=1/4$ this is the original cutoff $L$.
Write $a_j(t,b)=e(D_j(t+2hb))$ at $N\le b<2N$.
The lists $g_i$ are either
$$
 \begin{aligned}
  d=3 &: \quad a_j(t,\cdot),\ a_j(t,\cdot),\
                              \overline{a_j(t+1,\cdot)},\\
  d=2 &: \quad a_j(t,\cdot),\ \overline{a_{j+J}(t,\cdot)}
                                  \qquad(J\ge1).
 \end{aligned}
$$
Write $c_l(g)$ for the normalized row Fourier magnitudes in
nonincreasing order, and set
$$
      E_r(g)=\sum_{l>r} c_l(g)^2,\qquad
      R_r(g)=\sum_l\min(l,r)c_l(g)^2 .
$$

Fix $V_0>0$. For every integer rank
$$
 \exp(m e^{-V_0 T})\le n\le N,\qquad
 v=T^{-1}\ln(m/\ln n),\quad q=(u+v)/T,\quad Q=q\ln n ,
$$
the following estimates hold uniformly. For any fixed $0<\delta<1$,
$$
 \boxed{\begin{aligned}
 \max_{\substack{1\le i\le d\\1\le r\le n}}
     \left(\tfrac12\ln R_r(g_i)-(1-\delta)q\ln r\right)
                              &\ge(\delta/d-o(1))Q,\\
 \max_{\substack{1\le i\le d\\1\le s<n}}
     \left(\tfrac12\ln(s E_s(g_i))-(1-\delta)q\ln s\right)
                              &\ge(\delta/d-o(1))Q.
 \end{aligned}}                                                 \tag{1}
$$
We use $\ln0=-\infty$. As in Incidence, some
$r\ge n^{\delta/(2d)}$ satisfies
$\tfrac12\ln R_r(g_i)\ge(1-\delta)q\ln r$ at large scales,
increasing $r$ to $\lceil n^{\delta/(2d)}\rceil$ if necessary.
For the tail estimate the rank $s$ need not be the same.

There is also an individual coefficient bound. Take any
$\lambda=\lambda(X)\to\infty$ with $\lambda=o(T)$, and put
$$
             \tau=\lambda/T,\qquad
             n_*=\min(n,\lfloor N^{1-\tau}\rfloor).
$$
Either some $\tfrac12\ln R_n(g_i)>2Q$ or there are ranks
$1\le r_i\le n$ such that
$$
 \boxed{\begin{aligned}
      \sum_i\ln r_i&\ge\ln n_*-20Q-o(Q),\\
      \sum_i\ln(r_i c_{r_i}(g_i))
                   &\ge q\sum_i\ln r_i-o(Q).
 \end{aligned}}                                                 \tag{2}
$$
This retains the original rank product estimate up to $N^{1-\tau}$
and gives $\prod_i r_i\ge n^{1-o(1)}$ throughout the range.
The individual tail substitution of Incidence (2) still applies.
The estimates are compatible with the omission predictions.
They do not prove a strict gain for the intact lists.

## 2. Targets and conditional draws

First suppose $n\le N^{1-\tau}$. We can restrict to $n>N^{2/3}$
by [Incidence Range](paired-intact-incidence-range.md).
Here $\ln n\asymp m$. We verify the argument with the slightly
larger exception threshold $\tfrac12\ln R_n(g_i)>5Q/2$ for (2).
If this holds, the first bound of (1) is immediate at $r=n$,
so we assume it fails for all factors.

Use Incidence Range §§1–2 with
$$
    Y_0=X2^{-j} B^{10},\qquad
    k=\left\lfloor\frac{\ln n-20Q}{B+(2u+v)T}\right\rfloor .
$$
The target denominators are products of $k$ distinct primes in
$(Y_0,2Y_0]$. Its §1 still applies. Indeed the relative loss from
deleting close targets is at most
$m^{O(1)}(n/N)\exp(-16Q+o(Q))=o(1)$.
For the smoothed tests use the explicit
[Wiener (4)](paired-intact-wiener.md) error, whose proof is
unchanged by the bounded variation weight as in
[Energy §3](paired-intact-wiener-energy.md#3-many-separated-tests-after-smoothing).
The summed error is at most
$$
     N^{-1+(u+o(1))/T}\sum_{\mathcal D}D
             \le N^{-1+(u+o(1))/T} n\exp(-18Q+o(Q))=o(1).
$$
The larger threshold above only changes $6Q$ to $7.5Q$
in the product truncation and frequency restriction bounds
of Incidence §3. In particular the summed truncation error
is at most $\exp((-10+7.5+o(1))Q)=o(1)$.
The entropy bounds there and in Incidence Range §2 still give
$\mathcal I=O(Q)$ and $\ln r_i-H_i=O(Q)$.

Recall the law of the tuple $\mathbf X=(X_1,\ldots,X_d)$ of
grid indices constructed in Incidence §3. The tuple determines
a target with prime set $\mathcal D_0$ and denominator $D_0$.
For fixed $i$, write $Z=X_i$, $Y^0=(X_j)_{j\ne i}$,
$H_i=H(X_i)$ and take a subsequence on which
$H_i/\ln n\to a\in[0,1]$. By Incidence Range §1 it suffices
to prove
$$
                    I(Z:\mathcal D_0)\ge q H_i-o(Q).             \tag{3}
$$
Use the sampling rule of its §2 with
$b=\lceil T/\sqrt\lambda\rceil$ rounds. Thus
$bQ=o(\ln n)$ and $b\tau\to\infty$.
In round $l$ choose $C_l\subseteq\mathcal D_0$ from previous
data. Draw $Y^l$ independently of these data given $(Z,C_l)$
using the conditional law of $Y^0$ given $(Z,C_l)$ **including
the selection rule**. The new tuple $(Z,Y^l)$ determines
a target $\xi_l$ of denominator $D_l$ with prime set
$\mathcal D_l\supseteq C_l$. Write $\xi_0$ for the original
target. On revealing
$$
       \mathcal R=\big((Y^l,\mathcal D_l)_{0\le l\le b},
                       (C_l)_{1\le l\le b}\big)
$$
the number $M$ of possibilities for $Z$ satisfies
$$
              M\ge n^{a-o(1)}
                    \quad\text{with probability }1-o(1)         \tag{4}
$$
by Incidence Range (3), since its proof uses only
$bQ=o(\ln n)$ for the number of rounds.

## 3. Recovering the numerator in reverse order

Begin with $S_0=\mathcal D_0$. At round $l$ let $A_l$ consist
of the smallest $\min(|S_{l-1}|,\lfloor ak\rfloor)$ primes of
$S_{l-1}$. Choose
$$
        C_l=\mathcal D_0\setminus A_l,\qquad
        B_l=\mathcal D_0\setminus\mathcal D_l\subseteq A_l,
$$
where $B_l$ is formed after the draw. Let $U_l$ consist of the
smallest $\min(|B_l|,\lfloor\tau k/2\rfloor)$ primes of $B_l$.
Remove just these primes,
$$
                        S_l=S_{l-1}\setminus U_l .
$$
Thus primes absent from a new denominator may stay in $S_l$.
All these sets are determined by $\mathcal R$.

For a set $V$ of primes write $P_V=\prod_{p\in V}p$. Given
$\mathcal R$, we claim that the numerator $u_0$ of
$\xi_0=u_0/D_0$, $0\le u_0<D_0$, is uniquely determined by
its residues at the primes of $S_b$.

Indeed suppose we know all residues on $S_l$, starting at
$l=b$. Subtract Incidence (3) at the original and $l$th
tuples. The term in $Z$ cancels. Multiplying by $D_l$ clears
the $l$th target and gives
$$
      \|D_l u_0/D_0-\theta_l\|\le 2m^2D_l/N,\qquad
      \theta_l=\frac{D_l}{N}
           \left(\sum_{y\in Y^0}y-\sum_{y\in Y^l}y\right),     \tag{5}
$$
where the sums run over the entries of the indicated tuples.
The reduced denominator of $D_l/D_0$ is exactly $P_{B_l}$.
Since $B_l\setminus U_l\subseteq S_l$, we already know the
residues there. Varying the residues on $U_l$ therefore gives
distinct candidates for $D_l u_0/D_0$ modulo one, equally spaced
on a translate of the grid of denominator $P_{U_l}$.
No residue outside $S_{l-1}$ is needed. But
$$
             D_l P_{U_l}\le (2Y_0)^{k(1+\tau/2)}
                     \le n^{1+\tau/2}<N/(4m^2).
$$
The last step uses $(1-\tau)(1+\tau/2)\le1-\tau/2$.
At most one candidate satisfies (5). This recovers the
residues on $S_{l-1}$, proving the claim by induction.

Once $u_0$ is known, Incidence (3) with $Y^0$ leaves only
$O(m^2)$ possibilities for $Z$. Hence
$$
       M\ll m^2 (2Y_0)^{|S_b|},\qquad
       |S_b|\ge(a-o(1))k\quad\text{with probability }1-o(1)
$$
by (4) and $k\ln(2Y_0)\sim\ln n$.
Consequently $\mathbb E|C_l|\le(1-a+o(1))k$ uniformly.

## 4. Information and ranks

Since $\sum_l |U_l|\le k$, some deterministic round $l$
satisfies
$$
      \mathbb E|\mathcal D_0\setminus\mathcal D_l|
          =\mathbb E|B_l|\le(3/\tau)\mathbb E|U_l|
                    \le3k/(b\tau)=o(k),
$$
using $\tau k\to\infty$. As in Incidence Range §4 the
two prime sets are conditionally independent given $(Z,C_l)$.
Thus
$$
 \begin{aligned}
 H(\mathcal D_0\mid Z)
   &\le H(C_l)+H(\mathcal D_0\mid Z,C_l,\mathcal D_l)\\
   &\le (1-a)Q+o(Q).
 \end{aligned}
$$
Indeed the part in $\mathcal D_l$ costs $O(k)=o(Q)$ to encode.
The subset entropy bound of Incidence §4 gives $o(Q)$ for
the difference and $(1-a)Q+o(Q)$ for $C_l$. Since
$H(\mathcal D_0)=Q+o(Q)$, this proves (3). The argument works
along each convergent subsequence, so the conclusions are uniform.
Incidence §5 gives (2) and the first line of (1) when $n=n_*$.

If $n>n_*$, apply these results at $n_*$ with parameters
$q_*,Q_*$. We have $q_*=(1+o(1))q$, $Q_*=(1+o(1))Q$ and
$Q_*\le Q$ for large scales, the last by differentiating
$Q$ with respect to $\ln n$. The first line of (1) transfers
since $|q-q_*|\ln n=o(Q)$. For (2) under
$\tfrac12\ln R_n(g_i)\le2Q$ for every $i$ we have
$\tfrac12\ln R_{n_*}(g_i)\le 5Q_*/2$. Hence the strengthened
threshold in §2 gives the claimed rank and coefficient bounds.

Finally, Parseval gives for $r\ge2$
$$
     R_r(g)=1+\sum_{s=1}^{r-1} E_s(g)
       \le1+(1+\ln r)\max_{1\le s<r}s E_s(g).
$$
At a maximizing rank in the first line of (1), $R_r(g_i)$
tends to infinity and so $r\ge2$. Take a maximizing $s$ in
the last display for that list. Since
$\ln(1+\ln r)=o(Q)$ and $\ln s\le\ln r$, the second line
of (1) follows.
