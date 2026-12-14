# Two halves with their own site histories

The [support counter](support-mirror.md#counting-from-support-words)
would take subexponential work if its factor ratio were
subexponential. Here is a necessary and sufficient test using
**two consecutive intervals at a single site**. If the bound
fails, the following configuration must occur at unbounded widths.

* Both halves of one long interval have exponentially many
  length-k factors missing from the opposite half, **after
  division by k**. The site and k are the same in both halves.
* The particles producing the observation in each half start
  at the same rank as in the entire interval. Only a **bounded**
  number of particles can be omitted from the right, independent
  of n. Either half can also use the whole range.
* This interval can be required to resist copying from shorter
  intervals on **any site**, simultaneously at every time scale.
  The same restriction applies to copies using fewer particles.

The bounds below quantify these statements, including what happens
when the rank loss is zero. The test only uses the packed lap. Its
growth is open.

## The interval and its particles

Use outputs 1 through p of the ordinary packed lap and the word
\(W_j=(S,U,LS)\) of [three support bits](rank-gap-simple.md)
at site j. For an interval I of outputs let \(A(I,j,k)\) be
the set of **nonconstant** length-k factors wholly inside I.
Write \(D(I,j,k)=|A(I,j,k)|/k\). Take B to be the maximum of
one and D over sites and lengths on the full lap. Including the
constant words changes this maximum by at most eight. Reversing
time preserves factor counts, and dropping the packed output
changes the maximum by at most one.

Whenever D is positive there is a unique component of particles
responsible for this observation. Join adjacent ranks meeting
at least once on I, with a meeting meaning a gap at most one.
The site must be occupied at least once, since while it stays
empty the right support persists. A cut free throughout I
separates the particles at a fixed empty site. Indeed the first
particle on the right stays at a fixed q and the last on the
left stays at or below \(q-2\). Thus every visit to j is in
the same component. Even the neighboring supports in the
observation can be read using only that component, padding by
zeros. See the [free boundary argument](rank-gap-simple.md#the-sampling-condition).

Write \((a,b]\) for these ranks and \(w(I,j)=b-a\) for their
width. On a subinterval with a nonconstant factor at j, the
component can only shrink. Also, a subinterval of length at
least \(4^d\) that loses fewer than d particles has the same
left endpoint. Otherwise its left cut i remains free that
long but meets somewhere on I while a stays free. The
[two directions of the closing bound](rank-gap-descent.md#how-far-back-in-rank-the-parent-must-start)
give fewer than \(4^{i-a}\) such consecutive free outputs.

## A maximum that controls all copies

Fix an integer \(q\ge1\). Over all intervals, sites and positive
lengths with D positive maximize
\[
                 \frac{D(I,j,k)}{(|I|\,2^{w(I,j)})^{1/q}}.        \tag{1}
\]
One may instead use just the full lap and the intervals obtained
by repeated bisection into consecutive floor and ceiling halves.
In this version all comparisons of intervals below must use that
same family. Either way the full lap is available. If \(B>1\),
the maximum is at least \(B2^{-3n/q}\) since \(p<4^n\).

Use T, w, A and D for the maximizing interval's length, width,
factor set and ratio. For **any** permitted interval J and site i
put
\[
         c(J,i)=\left(\frac{|J|}{T}\,
                        2^{w(J,i)-w}\right)^{1/q}.
\]
Use zero if the observation is constant. By maximality, for
every positive m we have \(D(J,i,m)\le D c(J,i)\). In particular
for any list of copies, overlapping or otherwise,
\[
  \left|A\setminus\bigcup_{(J,i)} A(J,i,k)\right|
       \ \ge\ |A|\left(1-\sum_{(J,i)} c(J,i)\right).            \tag{2}
\]
No estimates for the number of row types or for other orbits
enter this inequality.

Take the two halves of I at j. For \(T\ge3\) each costs at
most \(r=(2/3)^{1/q}<1\), because its width cannot increase.
At most \(k-1\) starts cross the seam. Thus **each** half has
at least
\[
              (1-r) D-1                                        \tag{3}
\]
private factors divided by k. In fact the same bound holds
after replacing the opposite half's dictionary by its union
with any other lists of total *combined* cost at most r.
When \(D\ge2/(1-r)\), put \(u=(1-r)/2\). Each half has ratio
at least uD and therefore loses at most
\[
                C_q=\left\lfloor q\log_2(1/u)\right\rfloor       \tag{4}
\]
particles by (1). When \(\lfloor T/2\rfloor\ge4^{C_q+1}\)
both losses are entirely at the right.

## A two-interval criterion

For fixed nonnegative C, bisect the packed lap recursively as
above. At each split and each j,k count the smaller of the two
private factor counts divided by k. Use only splits for which
both components at j have the parent's left endpoint and lose
at most C particles each. Let \(H_C\) be the largest result,
taking zero for an empty test. Then
\[
      B=2^{o(n)}
      \quad\Longleftrightarrow\quad
      1+H_C=2^{o(n)}\ \text{for every fixed C}.                 \tag{5}
\]
Indeed \(H_C\le B\). Conversely if \(B\ge 2^{\epsilon n}\)
along a subsequence choose one integer \(q>6/\epsilon\).
The maximizer on the bisection tree has
\(T\ge D\ge2^{\epsilon n/2}\). For all sufficiently large n
on that subsequence (3) and (4) give \(H_{C_q}\ge uD\).

This is a sufficient test for the exact counter from n alone.
The bisection tree serves only in the proof. There is no need
to generate the lap to run the counter. Large private counts
by themselves say nothing about a lower bound for the running
time of other possible algorithms.

## Measuring the two halves

The [scanner](rank_gap_novel.cpp) prints the breakpoints of
\(H_C\) for the bisection tree. It starts at C equal to zero
and reports a further row only for a strict improvement.
Starts are one-based output numbers and sites are zero-based.
The two private counts are for the winning common k.

| n | C | Start | Length | Site | k | Left only | Right only | Widths, left and right |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 19 | 0 | 1 | 468 | 11 | 17 | 152 | 148 | 19, 19 |
| 25 | 0 | 1 | 469 | 11 | 17 | 153 | 149 | 25, 25 |
| 26 | 0 | 1 | 586 | 10 | 21 | 172 | 162 | 26, 26 |
| 26 | 10 | 3226 | 294 | 11 | 10 | 83 | 80 | 26, 16 |
| 29 | 0 | 1 | 11279 | 23 | 17 | 560 | 564 | 29, 29 |
| 29 | 1 | 5640 | 5640 | 20 | 13 | 453 | 759 | 28, 29 |
| 31 | 0 | 57660 | 57659 | 23 | 21 | 10731 | 11627 | 31, 31 |
| 35 | 0 | 1 | 201661 | 24 | 26 | 19606 | 19563 | 35, 35 |
| 50 | 0 | 1 | 219911 | 26 | 34 | 42359 | 49952 | 50, 50 |
| 69 | 0 | 562506 | 562506 | 28 | 37 | 107085 | 72512 | 69, 69 |

In these examples the parent always uses all n particles.
Even the exact range restriction gives a ratio of about 1960
at width 69. Allowing a bounded loss can matter, as at widths
26 and 29. These measurements do not distinguish the possible
asymptotic growth rates.

For each site and split concatenate the halves with a separator
and build a [suffix array](local_history_measure.h). Each suffix
owns exactly the factors longer than its common prefix with the
previous suffix, up to its own half's end. Also discard lengths
up to its initial constant run and up to its longest common
prefix with a later suffix from the opposite half. For the latter
it suffices to check the nearest such suffix in sorted order,
using a running minimum of adjacent common prefix lengths.
Every remaining length contributes one private factor. Accumulate
these intervals of lengths by differences. This costs linear
time per word, or \(O(np\log p)\) over the complete tree.

The [tests](rank_gap_novel_tests.py) compare all maxima with
literal substring sets through width 14 and verify the winning
witnesses at widths 19, 26 and 29.

    g++ -std=c++17 -O3 rank_gap_novel.cpp -o /tmp/snaperz-novel
    /tmp/snaperz-novel 19 25 26 29 31 35 50 69
    python3 -m unittest rank_gap_novel_tests
