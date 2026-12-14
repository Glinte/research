# Repetition on one side of a particle

Use the notation of the [joint history bound](rank-factor-runs.md).
On three consecutive ranks X, Y, Z the word S records the consecutive
positions of Y. At a stay, A tests whether X ends at Y and B tests
whether Z starts strictly ahead of Y. Other ticks carry neither mark.

Define H as the least positive integer with the following property
on the packed lap, using ticks 1 through \(p-1\). Whenever an interval
of S has period d, trim \(Hd\) ticks from each end. In the remainder
**either A or B** must have period \(qd\) for some \(1\le q\le H\).
The choice may vary with the interval. A period at least the remaining
length qualifies. Use all triples, including both parities of width.
As in the [separation census](rank-alignment-census.md), the second
rank and, at even widths, all even ranks, have B identically zero.

With W the adjacent position factor ratio, the period, midpoint bit
and pulse count take deterministic \(\operatorname{poly}(n,W,H)\) bit
work from n alone. This is the one-piece special case of the joint
history bound. The [split rank counter](rank-factor.md) needs no
information about H. A proof that W and H are subexponential is
still missing.

## Measurements

The [scanner](rank_alignment_census.cpp) obtained H equal to **one**
at widths 1 through 46, 48, 50, 52, 56 and 69, except for the following
four where it obtained **two**. The first and last ticks of each
listed interval are included. Trimming d at both ends leaves
neither mask d-periodic.

| Width | p | Rank of Y | First | Last | d |
|---:|---:|---:|---:|---:|---:|
| 42 | 185444 | 37 | 65914 | 65939 | 6 |
| 52 | 1527300 | 33 | 441596 | 441616 | 6 |
| 56 | 926640 | 27 | 418220 | 418265 | 10 |
| 69 | 1125011 | 29 | 454630 | 454655 | 8 |

These are the same exceptional widths as for
[separation](rank-alignment-census.md#results). The conditions differ.
For instance on the [silent prefix](rank-alignment-orbits.md) at
rank 23, a repeated S of period six gives masks of period eighteen
however long the lap. This keeps H bounded at that rank while
separation needs a scale linear in the lap length.

For a fixed d it suffices to check maximal d-periodic intervals.
Restricting to a smaller interval preserves the condition, as does
increasing the trial bound. An interval needs more than \(3d\)
ticks to cause a failure. The [block search](rank-alignment-census.md#all-shifts-in-near-linear-time-per-rank)
enumerates every relevant interval before any edge filtering.
Keep a running bound c, initially one. After trimming \(cd\) ticks at
each end, test periods \(d,2d,\ldots,cd\) on both masks, increasing
c upon failure and repeating the test on that interval. Comparing
two shifted mask substrings uses exact power-of-two names. This costs
\(O(Hp\log^2(2+p))\) word operations per rank and includes reading
the literal lap.

    g++ -O3 -std=c++17 rank_alignment_census.cpp -o /tmp/snaperz-repeats
    /tmp/snaperz-repeats --repeats $(seq 1 46) 48 50 52 56 69
    python3 -m unittest test_rank_alignment_census

The columns are n, p, rank, H, first tick, last tick and d. Zeros
denote absent witnesses. The [tests](test_rank_alignment_census.py)
compare with literal scans, including variable period multipliers,
and independently check the first width-42 witness.

## How many positions does one mark need?

The following sufficient condition works for any legal rank
trajectory. Pick an interval of T ticks with S of period d,
renumbering the ticks from 1 to T. Include the initial positions
at time zero. We may assume \(T\ge d\). All positions of Y have
period d on these \(T+1\) times.

Use the ranks strictly to the left of Y for A or strictly to the
right for B. At phase \(u\bmod d\), call rank i variable if its
positions at times of this phase in the interval are not all
equal. Mark a subset of the variable rank-phase pairs as follows.

1. For A start with the variable positions of X at phases ending
   a stay of Y. For B use the variable positions of Z at phases
   starting a stay.
2. Whenever a marked position is an input or output of its own
   rank's update, mark all variable positions used in that update.
   Repeat to closure. For the update of rank i ending at t, the four
   positions are
   \[
     P_{i-1}(t),\quad P_i(t-1),\quad P_i(t),\quad P_{i+1}(t-1).
   \]
   Indices in time are modulo d. Y and the exterior are fixed.
   It is safe to include dependencies for a phase even at a
   truncated endpoint of the interval.

Call these marked positions live. Choose a section consisting of
one integer time \(s_i\) for each rank on the chosen side, with
\(s_i-s_{i+1}\) always zero or one. Let r count the live positions
on the section, and s be the difference of its extreme times.
The mask on this side has a period \(qd\) on the **whole interval**
with
\[
  1\le q\le 1+\lceil s/d\rceil+\binom{n-1+r}{r}.
\]
The product of the numbers of distinct observed values at the r
live phases can replace the binomial coefficient.

**Consequence.** It suffices that every relevant repeated interval
admit a section with \(r=o(n)\) on one of the two sides, uniformly
in the interval and d. Then H is subexponential since \(s<n\) and
\(\log\binom{n-1+r}{r}=O(r\log(1+n/r))\) for positive r. One may
also take the minimum with the trivial multiplier \(\lceil T/d\rceil\).
In particular, to contradict subexponential H requires exponentially
many repetitions and a linear number of live positions on **every**
section on **both** sides along a subsequence of widths.

### Proof

With its neighbors fixed the [rank gate](rank-history.md#result)
is an involution on the allowed positions. Put \(x=P_{i-1}(t)\)
and \(z=P_{i+1}(t-1)\), using n as the exterior on the right.
The gate interchanges x and \(x+1\) if \(x<z\) and fixes all
other choices in \([x,z]\). The first rank is fixed at zero.

Translate the section by multiples of d, retaining only those
copies lying wholly in times 0 through T. Two copies agreeing on
their r live values imply equality of the mask at every pair
of times separated by their translation and still in the interval.
To see this, compare the trajectories on the common time range
after translating. Constant phases already agree. At each rank,
propagate agreement of live positions forward from its section
time, in increasing order of time and then rank. For a required
output at \(t>s_i\), the left control is available since
\(s_{i-1}\le s_i+1\le t\), and the right control since
\(s_{i+1}\le s_i\le t-1\). In reverse order use the same gate to
recover the input at \(t-1\) for \(t\le s_i\). Now
\(s_{i-1}\ge t\) and \(s_{i+1}\ge t-1\). All required variable
positions belong to the closure. This proves agreement in both
directions, covering the whole overlap. Reading the initial marked
phases gives the claim for the mask.

Positions on the section are weakly increasing. For adjacent ranks
sampled at different times this follows from
\(P_i(t)\le P_{i+1}(t-1)\). Hence the r selected positions form an
ordered multiset from n sites, with at most the stated binomial
number of choices. The alphabet product gives another upper bound.

For either state count B, if there are at least \(B+1\) copies,
the first \(B+1\) include two equal selections and supply \(q\le B\).
Otherwise there are at most B translates, so
\(T+1-s<(B+1)d\). The displayed larger multiplier already covers
the full interval. This proves the bound without any transient
before a repeated state.

### Nearby ranks and narrow gaps

If another particle at distance b ranks from Y also has period d
on this interval, it blocks the closure, so \(r\le b-1\) on that
side. There is a second bound independent of rank distance. If
their positions differ by h at just one phase, take an ordinary
horizontal section at that phase. Every intervening particle
lies between the two prescribed sites. The section has at most
\(\binom{h+b-1}{h}\) choices. Thus a gap \(h=o(n)\) at one
phase suffices too. When the second particle has period \(md\)
use \(md\) in the argument and multiply the resulting bound by m.
This still works for \(m=\exp(o(n))\).

The [measurement code](rank_repeat.py) computes the closure and
two optimal sections. Start next to Y with every possible phase.
On adding an outward rank try the same phase and the neighboring
phase allowed by the section rule. Minimize the count or alphabet
product at each new phase, breaking ties by span. This uses
\(O(nd)\) entries and \(O(n(T+1))\) operations on positions and
polynomial-bit integers, including computing the alphabets.

On rank 23 of the silent prefix, with d six and 32 full laps,
horizontal sections need at least eight live ranks for A and
eleven for B. Staggered sections reduce these to six and ten.
The minimum alphabet products are 64 and 1024. The actual
multiplier three is smaller. The [tests](test_rank_repeat.py)
compare with all section choices and check the full-overlap
conclusion on repeated samples of this orbit and small packed laps.

    python3 -m unittest test_rank_repeat
