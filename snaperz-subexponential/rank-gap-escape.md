# Ignoring sampled cycles with short individual periods

Consider the [arc test](rank-window-arcs.md) on adjacent pairs
of K-output blocks. The following **one-sided** refinement works
for counting from n alone. It uses the
[support counter](support-mirror.md#counting-from-support-words),
so it does not have to bound the number of rank endpoints J.

Take the whole packed lap, and separately each maximal free gap
at each cut on that lap, observing the particles to its right.
Use a fixed global grid for each K. At the end of each pair
contained in the interval, sample the normalized row of its
first component as in the arc test. Ignore singletons.

For each sampled row consider its own periodic isolated orbit.
At each site let S denote its support bit, L and U the supports
on its left and right, using zeros outside the row. Write
\[
           W=(S,U,LS),\qquad
           P=\max_{\text{one site}}\text{primitive period of }W.
\]
Let \(B^+(I,K)\) count the fewest centers of orbit arcs of
radius K that cover the samples **retained** under this rule.

* **Discard** a sample if \(P<2K\).
* One may also discard a sample if every individual binary
  support has period less than \((2K)^{1/3}\). This is implied
  by the first rule since each W period divides the product
  of three support periods.

**Theorem.** A sufficient condition for subexponential counting
is that for each fixed rational \(0<\alpha\le2\), with
\(K=2^{\lceil\alpha n\rceil}\),
\[
                  1+\max_I B^+(I,K)=\exp(o(n)).
\]
In particular even a sample on an exponentially long isolated
orbit with polynomial periods at its individual sites may be
ignored at every such scale. The
[hidden products](rank-gap-sensors.md) have this property.
No upper bound of the required growth on the retained samples
is known. The site periods, grids and covers are analysis tools,
not inputs to the counter.

## What must be absent in a proper prefix sample

Suppose the first component on a pair is **smaller** than the
first component of the whole interval I. On the sampled orbit
let R be the highest site ever occupied. Then the sample pair
misses site R throughout, and even the **binary** support of site
R has period greater than \(2K\).

Indeed if the pair has b particles in its first component,
cut b is free over the pair but meets somewhere in I. The right
particle stays at q throughout the free stretch in I, in the
coordinates of the isolated prefix. The left last particle stays
at most at \(q-2\). At the next contact it reaches \(q-1\)
by an unblocked move, if this contact is in I. Otherwise use the
preceding contact in I. The isolated inverse includes the row at
that contact by [free-output recovery](rank-gap-descent.md#a-closing-row-recovers-the-preceding-gap).
There too the left last particle was at \(q-1\) by unit speed.
Consequently \(R\ge q-1\), proving the claim about the missed
site. It is occupied somewhere on the orbit, so a period at most
\(2K\) cannot suffice.

Hence the discard rule can only affect the single isolated
orbit of the first component of I. Its samples can still occur
at exponentially many phases spread over many arcs. A complete
cycle contained in a sample must be on this orbit, whether or
not its normalized terminal site is active.

## Clip by finite periods before splitting

Use the [finite recursion](rank-gap-finite.md) with one change.
For each connected input C, take its full finite word of
ordinary outputs. Write \(e_j\) for the least positive shift
agreeing throughout the overlap of its W word at site j.
Take only the first
\[
                       m=\max_j e_j
\]
outputs, instead of shortening just at the joint return.

Each W word is a prefix of copies of its first \(e_j\) letters.
Consequently all sites used anywhere are used within m outputs.
This suffices for connectedness of the shortened input. Otherwise
a cut free throughout those outputs would leave a site always
empty immediately before the stationary right particle. An
always empty site between two nonempty parts separates fixed
masses throughout the whole input, contradicting connectedness.
This is the [activation identity](carry-return-activation.md#the-particle-and-site-ranges).
Also \(m\le P\le p_C\) for the joint period \(p_C\), so the m
rows are distinct. This clipping rule applies at the packed
root too, always starting with ordinary outputs 1 through p.

Let D(C) be the largest individual W factor ratio over the
given finite input, taking at least one, and let \(C'\) denote
the first m outputs. Then
\[
                        D(C)\le D(C')+1 .
\]
For a single site, any length-k factor can start in the first
\(e_j\) positions after reduction modulo \(e_j\). Among those
starts at most \(k-1\) can run past m. Thus restoring the
omitted suffix costs only one in the ratio, regardless of the
joint period. This step does not bound the number of missing
joint rows.

In \(C'\) every whole pair of blocks gives a retained sample.
For a proper component use the missed-site argument. For a
full sample use \(2K\le m\le P\). Since all exteriors of a
selected problem are free, the row is also the first-component
sample on the same pair in the enclosing genuine gap at its
left cut, or on the packed lap if there is no left cut.
Choose the same absolute grid. The arc covering number on
\(C'\) is therefore at most \(B^+(I,K)\) for that enclosing I.

## Charging support factors

Build the [finite graph](rank-gap-finite.md#clip-the-left-boundary-and-collect-the-final-queues)
on \(C'\). For each distinct nonleaf vertex select one copy of
each nonsingleton right piece as a child problem, as in the
usual recursion. Continue clipping each child independently.

A free split has a fixed right head q. Positions on the left
stay at most \(q-2\). Thus each W word is obtained from just
one side throughout this split, with one constant exception.
At \(q-1\) the word is constantly \((0,1,0)\), since the factor
S erases the variable left neighbor. At \(q-2\) the right
support is zero and at q the left support is zero. This argument
works at each further free split. Hence every fixed site of a
vertex either uses the concatenated left child words, gives a
constant word, or reads a word in one right piece.

For M vertex types the finite graph takes at most \(4M\)
distinct binary time joins. For one site there are at most M
terminal words, including single letters at leaves, constants
and references to right pieces. Each length-k factor is in a
terminal word or crosses one of those joins in at most \(k-1\)
ways. Thus
\[
         D(C)\le(5M+1)\max\big(\{1\}\cup\{D(B):B
                           \text{ a child problem}\}\big).
\]
Write \(F_i\) for the largest prefix endpoint count in one
clipped problem at depth i, taking at least one. The
[finite type bound](rank-gap-finite.md#clip-the-left-boundary-and-collect-the-final-queues)
gives \(M\le3nF_i\). A child whose width drops by d has
at most \(4^d\) outputs by the
[closing bound](rank-gap-finite.md#intrinsic-blocks-and-child-lists).
On a path of h steps one drop is at most \(n/h\), and lengths
never increase. Consequently
\[
                D(\text{root})\le 4^{n/h}
                    \prod_{i=0}^{h-1}(16nF_i),\qquad 1\le h\le n .
\]

The [arc inequality](rank-window-arcs.md#the-offset-is-free-in-the-growth-estimate)
and the hypothesis bound each fixed-depth \(F_i\) by
\(\exp(o(n))\). In fact one only needs the arc hypothesis on
the clipped inputs at each fixed depth, in which case every
sample there is retained. Let h grow after taking the upper
limit of \(\log D(\text{root})/n\). This proves the claimed
subexponential bound. Omitting the return and reversing time
cannot increase the factor ratio used by the support counter.

All the arguments also apply to ordinary single-site occupancy
words in place of W, with the maximum individual occupancy
period in the filter and the [site counter](local-history.md)
at the end.

## Silent terminals inside actual packed gaps

A full isolated cycle with an always empty terminal really can
occur. The [scanner](rank_gap_escape.py) takes genuine gaps of
length at least eight and the first nonsingleton component
starting immediately to the right of that cut over the whole
gap. Count a gap only if at least one complete isolated cycle
fits. Each occurrence counts separately.

| n | Complete | Terminal always empty | Largest such period |
|---:|---:|---:|---:|
| 14 | 11 | 4 | 6 |
| 25 | 251 | 146 | 14 |
| 31 | 9702 | 5359 | 430 |
| 35 | 17224 | 9292 | 434 |
| 50 | 50790 | 22440 | 894 |
| 69 | 175141 | 59705 | 894 |

At width 50 the example of period 894 starts at output 156069
at cut 24. The gap lasts 917 ticks. The first 22 particles
on its right have maximum normalized position 17, leaving the
last four sites always empty. The same row starts a gap at
output 156088 at width 69.

In every complete case in this table some **single binary
support** has the full joint period. This stronger property
is an observation only. The [tests](rank_gap_escape_tests.py)
check finite clipping on all Catalan starts through width six,
free splits and window exclusions through width seven, and a
complete erodible example where the joint period 438 exceeds
the longest individual occupancy period 219.

    python3 rank_gap_escape.py 14 25 31 35 50 69
    python3 -m unittest rank_gap_escape_tests
