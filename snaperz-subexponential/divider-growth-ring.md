# Diagonal pulse histories and a cyclic divider

In the [ordinary base-four divider](frontier-divider.md), write
$f_r(t)=[z_r(t)=3]$ and $f_0(t)=1$. Digit $z_r$ decrements modulo four
on each old pulse $f_{r-1}$. The evolution is a permutation, so we take
time on all of $\mathbb Z$.

Consider a **diagonal of pulses** $f_{r+i}(u+i)=1$ for $0\le i\le n$.
In particular, a block of $n$ initial zeros after rank $r$ supplies one.
Take $u$ to be the first nonnegative time with $f_r(u)=1$. The first
pulse that enters each fresh zero digit changes it to three, supplying
the next pulse one tick later. This includes the all-zero start with
$r=u=0$.

Two consequences follow.

* The pulse gap ending this diagonal is at least $\max(4,6n-5)$ for
  $n\ge1$. For a zero prefix it is at least $6n-2$. In particular
  a bounded-period family has bounded runs of initial zeros.
* If two ranks distance $d>0$ apart agree for $H$ ticks starting
  at their respective diagonal pulses, then $H\le D(2^{v_2(d)})$.
  Here $D$ is finite and we compute its first five values below.
  An indefinitely repeating future along the diagonal is impossible.

## Backward from the diagonal

Every pulse gap is $1\bmod 3$. Every finite maximal run of ones
also has length $1\bmod 3$, and each run of zeros has length a
positive multiple of three. Indeed, at each digit successive active
lengths are selected gaps of its input, separated by the sum of
the next three gaps. Start the induction with the unit input gaps
at rank zero.

Read the past as $b_i(q)=f_{r+i}(u+i-1-q)$, $q\ge0$. The known
diagonal pulses fix the new digit phase. For $0\le i<n$,

$$
b_{i+1}(q) =
  \left[\sum_{h=0}^{q-1} b_i(h) \equiv 3\pmod4\right].
$$

For $i\ge1$, let $t_i$ be the first index with $b_i(t_i)=1$,
and $L_i$ the indicator that the first run of ones has length at
least four. Since $b_i(0)=0$, this first run is complete. It
has length one when $L_i=0$. We have $t_1\ge3$ and

$$
t_{i+1}-t_i \ \ge\ 6+3(L_{i+1}-L_i).
$$

Indeed $t_{i+1}$ comes one tick after the third pulse of $b_i$.
If $L_i=1$, this costs three ticks and the fourth pulse immediately
ends that output run, so $L_{i+1}=0$. If $L_i=0$, the second pulse
is at least four ticks after the first. The total delay is at least
six. For $L_{i+1}=1$, the second pulse must also be isolated, since
a run of four there would put the third and fourth pulses adjacent.
This raises the minimum delay to nine.

Summing gives the claimed lower bound on $t_n+1$, the final
gap. When $f_r(u-1)=0$, the preceding input gap is at least four,
so $t_1\ge6$. When $r=0$, $L_1=0$. Either condition improves the
bound to $6n-2$. This lower bound applies to the least period of
the last pulse word and hence to the full state period as well.

## Forward along the diagonal

Write $w_i(s)=f_{r+i}(u+i+s)$ for $0\le s<H$. Every history starts
with one. The new digit, active at its diagonal pulse, sees the
next input tick at that same time. Therefore $w_{i+1}=T(w_i)$ with

$$
T(w)(s) = \left[\sum_{h=0}^s w(h)\equiv1\pmod4\right].
$$

The map $T$ on these finite words is triangular. Given the earlier
input bits, each output bit copies, complements or forgets its input
bit. Every cycle has length a power of two by induction on $H$.
After a lap of the shorter prefix, the last bit follows a function
on two points, so any period can at most double. It follows that
$T^d(w)=w$ iff $T^{2^{v_2(d)}}(w)=w$.

We can characterize the entire fixed set. On a ring of $d$ digits
in $\mathbb Z/4$, indexed starting at zero, define

$$
F(c)_i=c_i-[c_{i-1}=1]\pmod4
$$

using cyclic indices. A node at depth $H$ in the zero basin first
reaches zero after exactly $H$ applications of $F$. For $H>0$,

$$
\{w\in\{1\}\times\{0,1\}^{H-1}:T^d(w)=w\}
\ \longleftrightarrow\
\{c:\text{depth}(c)=H\}.
$$

Given a fixed word, take $w_i=T^i(w)$ and
$c_i(t)=\sum_{s<t}w_i(s)\bmod4$ for $0\le t\le H$. Then
$w_i(t)=[c_{i-1}(t+1)=1]$ so $F(c(t+1))=c(t)$. Since $c(1)$ is
all ones and $c(0)$ all zeros, this yields a node $c(H)$ at depth
$H$. Conversely reverse the forward orbit from a depth-$H$ node
to get these $c(t)$. The only preimages of zero are zero and
all ones, so $c(1)$ is all ones. The differences recover the
histories and the defining relations for $T$.

In particular the maximal depth $D(d)$ is finite, at most
$4^d-1$. Every node in this basin at width $d$ is the repetition
of a node at width $2^{v_2(d)}$ with unchanged depth. This gives
the stated obstruction to repeated histories. These are exact
depths for the finite-word problem. An arbitrary fixed finite word
need not occur in an actual divider.

## Enumeration

A preimage of $c$ has the form $c+b\bmod4$, where the cyclic binary
sequence $b$ satisfies $b_{i+1}=[c_i+b_i=1]$. At a binary digit
this sends $b_i$ to $b_i\oplus c_i$. Each digit two or three
resets to zero. A nonbinary vector therefore has a unique preimage,
a binary vector of even weight has two, and one of odd weight
has none. Traverse this tree from the all-ones vector. Every
positive-depth node has a unique parent, so no visited set is needed.

| Width | Positive-depth nodes | Binary nodes | Leaves | Maximal depth | Longest leaf |
| ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 1 | 1 | 1 |
| 2 | 7 | 3 | 2 | 4 | 2 |
| 4 | 119 | 15 | 8 | 29 | 13 |
| 8 | 12,879 | 223 | 112 | 607 | 47 |
| 16 | 506,307,311 | 10,591 | 5,296 | 1,766,093 | 4209 |

The last column encodes one deepest leaf as $\sum_i c_i 2^i$.
The [C++ program](divider_growth_ring.cpp) verifies each by literal
forward iteration. To reproduce the table, run

    g++ -std=c++17 -O3 divider_growth_ring.cpp -o /tmp/divider_ring
    /tmp/divider_ring

For the long unbranched parts it computes the unique preimage in
$O(\log d)$ word operations. Store the digit planes $\ell,h$ and
form $g=\ell\land\neg h$, $p=\neg h$ in $d$ bits. Then
$b_{i+1}=g_i\oplus(p_i\land b_i)$. A parallel step composes
each run of length $s$ with the one immediately preceding it,

$$
(g,p) \gets
\big(g\oplus(p\land\operatorname{rot}_s g),
           p\land\operatorname{rot}_s p\big),
$$

where rotation moves bit $i$ to $i+s$. Double $s$ from one until a
full lap is covered. Then $p=0$ and $b=\operatorname{rot}_1g$.
The preimage has planes $\ell\oplus b$ and $h\oplus(\ell\land b)$.

The [reference implementation](divider_growth_ring.py) and
[tests](test_divider_growth_ring.py) compare direct ring preimages,
fixed histories, the reduction in width and actual pulse gaps.
