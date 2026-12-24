# Four choices of an extra jump from one anchor

The [construction with prime predecessors](../../close-prime-ties.md)
selects partners after observing the valuation at the anchor.
We tested this rule for centers below $2^{26}$. In 157 cases
one anchor had four partners giving four different third levels,
with a single common depth for odd pairing.

## One example

Use $K=19322134$ and anchor $n=54107454$. All five centers $w$
have $\varphi(w)=16473600$ and $w-1$ prime. Write
$a_i=\varphi(i)/2$ for $i\ge3$. The positions are $w-1-K$.

| Center $w$ | $v_2(\varphi(w+1))$ | Position | Current $a_{w-1-K}$ | Levels with anchor |
|---:|---:|---:|---:|:---|
| 54107454 | 3 | 34785319 | 17392659 | anchor |
| 57966348 | 8 | 38644213 | 18185376 | 1, 2, 4 |
| 52510824 | 11 | 33188689 | 16594344 | 1, 2, 5 |
| 51706944 | 15 | 32384809 | 16181858 | 1, 2, 6 |
| 52516944 | 8 | 33194809 | 16148808 | 1, 2, 7 |

Take $+1$ at the anchor and $-1$ at **one** partner. Their
difference in the fourth column is odd. The same positions
give the levels in the last column at depths $K,K+1,K+2$.

## Residue test

Put $P_2=0$, $P_i=2P_{i-1}+a_i$,
$s_i=\sum_{l\ge1}2^{-l}a_{i+l}$ and $\Delta P_i=P_{n+i}-P_{v+i}$.
For anchor $n$ use $m=v_2(\varphi(n+1))-2$. For each requested
maximum gain $G$, require
$$
 P_{w-2}\equiv0\bmod 2^{m+G-1}\quad\text{at all centers},\qquad
 v_2(\varphi(v+1))\ge m+3+G\quad\text{at every partner}.
$$
Given equal totients and prime predecessors, the exact identity is
$$
 2\Delta P_1=16\Delta P_{-2}+4(n-v)+\varphi(n+1)-\varphi(v+1).
$$
Thus for each $r=1,\ldots,G$ we want
$$
       v_2(n-v+\varphi(n+1)/4)=m+r .
$$
This forces $v_2(n-v)=m$ and gives levels $m,m+1,m+2+r$,
where a level is $1+v_2(\Delta P_i)$. The residue classes are
disjoint as $r$ varies.

## Counts and real errors

For each partner the score is an upper bound on
$|s_{n+1}-s_{v+1}|/2^{m+2+r}$. We take the maximum over the $G$
chosen partners. The last column gives the smallest such bound
found across all scales, rounded **up**.

| $G$ | Scales with examples | Successful anchors | Best maximum score |
|---:|---:|---:|---:|
| 1 | 15 | 302,610 | 0.109963 |
| 2 | 12 | 66,224 | 4.38114 |
| 3 | 6 | 7,555 | 608.778 |
| 4 | 2 | 157 | 2146.811 |
| 5–8 | 0 | 0 | — |

The same anchor can count at several values of $G$. The 157
four-partner anchors break down as 28 at $j=25$ and 129 at
$j=26$. These examples test the choice of jump. The
[less restrictive single-pair search](single_pair.md) found
far smaller real errors. Neither calculation gives an
asymptotic estimate of how often small errors occur.

## Reproduction

The [scanner](tie_partners.cpp) groups centers with prime
predecessors by totient inside $[2^{j-1},2^j)$ for $12\le j\le26$.
It tries $1\le m\le16$, $1\le G\le8$ and $10|v-n|\le n$.
For each $r$ it chooses the partner with least score, breaking
ties toward smaller $v$. The 48-term truncation of $s_{w+1}$
leaves a positive remainder at most $(w+51)/2^{49}$, so the
difference needs just the larger remainder bound. All comparisons
use integers.

For the selected partners let $k_0=\lfloor(\max w+1)/3\rfloor$.
We try $k_0\le K\le k_0+10000$ with $2K+6\le\min w$.
Require $n-1-K$ prime and $3\bmod4$, and all $a_{v-1-K}$
even. An anchor counts if its chosen partners pass this depth
test. We do not retry with other partners after a failed test.

The [table](tie_partners.tsv) saves the best successful set per
$(j,G)$ with its count. Rerunning the scanner checks the counts.
The [trial-division verifier](check_tie_partners.py) checks all
35 saved sets, including the exact levels on all 65 pairs.

~~~sh
clang++ -std=c++20 -O3 -Wall -Wextra tie_partners.cpp -o /tmp/tie_partners
/tmp/tie_partners > /tmp/tie_partners.tsv
cmp tie_partners.tsv /tmp/tie_partners.tsv
python3 -B check_tie_partners.py
~~~
