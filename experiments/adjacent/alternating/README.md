# Two cycles of a drop and an extra jump

Scan $2^j\le v<n<2^{j+1}$, $9\le j\le19$, with $5n\le7v$
and $\varphi(n)=\varphi(v)$. Write $a_i=\varphi(i)/2$,
$P_2=0$, $P_i=2P_{i-1}+a_i$, $s_i=\sum_{l\ge1}2^{-l}a_{i+l}$
and $M_i=1+v_2(P_{n+i}-P_{v+i})$.
Choose $1\le d_1<t_1<d_2<t_2\le16$ with
$M_d<M_{d-1}$ at both drops and $M_t>M_{t-1}+1$ at both jumps.
Minimize
$$
    \max_{t=t_1,t_2} |s_{n+t}-s_{v+t}|/2^{M_t}.
$$
Write $\Delta f_i=f_{n+i}-f_{v+i}$ and
$B_{t,w}=\sum_{i=t+1}^w 2^{w-i}\Delta a_i$.
The nonzero version requires $B_{t_1,t_2}\ne0$.
The positive version requires $\varphi(n+i)>\varphi(v+i)$
for every $1\le i\le t_2$. All versions require a depth
$K\ge\lfloor n/3\rfloor+1$, $2K+21\le v$, with $a_{n-1-K}$
odd and $a_{v-1-K}$ even.

Of 15,703,905 starting pairs, the counts **before** the depth
check and the best verified results **after** it are

| Version | Pairs | Quadruples | Best $(n,v,K)$ | $(d_1,t_1,d_2,t_2)$ | Upper bound |
|---|---:|---:|---|---|---:|
| Unrestricted | 10,863,117 | 142,522,088 | 1397, 1333, 477 | 2, 6, 10, 14 | 0.00104517 |
| Nonzero | 10,862,971 | 142,519,188 | 9657, 9417, 3229 | 5, 9, 14, 16 | 0.00279998 |
| Positive | 681,886 | 6,096,465 | 5733, 5031, 1918 | 2, 4, 5, 6 | 0.06061865 |

The modes in [alt.tsv](alt.tsv) are 0, 1 and 2 in table order.
Only 2,900 of the 142,522,088 quadruples have $B_{t_1,t_2}=0$.
Five unrestricted winners ($j=9,10,11,12,16$) have exactly
equal scores at the two jumps. The signed sum
$\sum_{i=t_1+1}^{t_2}2^{t_2-i}(a_{n+i}-a_{v+i})$ is zero,
so both differences scale by $2^{t_2-t_1}$. This includes the
overall winner. Positivity rules out this cancellation.
The scan gives no asymptotic conclusion.

For the unrestricted winner the positions are $919,855$ and
$\varphi(1397)=\varphi(1333)=1260$. The two jump levels are
$6,14$. The intervening half-totient differences are
$$
          (-48,116,24,-228,128,168,-152,208).
$$
Weighting them by $128,64,\ldots,1$ gives zero. The nonzero
winner uses positions $6427,6187$ and levels $13,4$. It has
$B_{9,16}=-2936$. The first normalized error is below $0.0028$
and the second below $0.000866$. Here the first jump has high
precision and the second has a small absolute tail difference
below $0.014$.

## Why two small errors often coincide

This observation works for any pair and any two offsets $t<w$.
Set $U_i=2^{-i}\Delta s_i$ and $L_i=2^{M_i-i}$. Thus the
normalized error is $e_i=U_i/L_i$. The recurrences give
$$
 2^w(U_t-U_w)=B_{t,w}=\Delta P_w-2^{w-t}\Delta P_t.
$$
If $B_{t,w}=0$ then $U_t=U_w$, $L_t=L_w$ and $e_t=e_w$.
Otherwise
$$
 |U_t-U_w|\ge\tfrac12\min(L_t,L_w).
$$
Indeed each of the two prefix contributions divided by $2^w$
is an odd multiple of its own $L_i/2$. When the scales agree
the lower bound improves to $L_t$. In particular equal scales
and both $|e_i|<1/2$ force exact cancellation.

More generally if both $|e_i|\le\epsilon<1/4$ and $B_{t,w}\ne0$,
$$
 \frac{\max(L_t,L_w)}{\min(L_t,L_w)}
      \ge \frac1{2\epsilon}-1,\qquad
 \max(|U_t|,|U_w|)\ge
        \left(\frac1{2\epsilon}-1\right)\min(|U_t|,|U_w|).
$$
The first inequality follows by bounding the difference by
$\epsilon(L_t+L_w)$. The second uses
$\min(L_t,L_w)\ge\min(|U_t|,|U_w|)/\epsilon$.
Thus distinct nonzero magnitudes at small-error slots must
be widely separated. For example at $\epsilon=1/16$ the ratio
is at least seven, and the dyadic scales differ by at least
three bits.

On the run in [the logarithmic-jump theorem](../../../power-ties.md)
the increments are positive and all $|U_i|$ are comparable
to one common positive quantity with constants depending on
$k$ alone. Thus **at most one** offset on that run can have
$|e_i|<c_k$ for a sufficiently small fixed $c_k>0$.
To pursue vanishing error on that construction one needs
just one exceptional peak.

## Certificate and reproduction

In [alt.tsv](alt.tsv) the last three columns are in units of
$2^{-100}$. They bound the winning pair's minimum from below
and above, then bound every other eligible pair from below.
The last value exceeds the upper bound on every row.
The [scanner](alt.cpp) only tries depths on potential improvements.
It counts each pair once per version, and counts all times by
multiplying the numbers of admissible drops for each jump pair.
It uses unsigned prefixes modulo $2^{64}$ and stops on any
level above 52. The largest observed level was 34.

With $N=2^{20}+116$, the scanner starts at $T_N=0$ and sets
$T_i=\lfloor(T_{i+1}+2^{48}a_{i+1})/2\rfloor$ backwards.
The scaled error $2^{48}s_i-T_i$ lies in $[0,2)$ at all tested
indices. Rounding contributes less than one in total, and
$2^{48+i-N}s_N\le2^{48-100}(N+2)/2<1$. Thus adding or
subtracting two units to the absolute difference suffices.
The [independent check](check.py) verifies all saved witnesses by
trial division and 180-term tail intervals, including every
alternative quadruple on each winning pair. Global counts and
competitor bounds require rerunning the scanner.

~~~sh
clang++ -std=c++17 -O3 -Wall -Wextra alt.cpp -o alt
./alt | cmp - alt.tsv
python3 -B check.py
~~~
