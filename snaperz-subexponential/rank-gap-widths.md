# What the widths of prefix marks can tell us

Use the [widest-letter word](rank-gap-word.md) Z of one gap I.
Write \(W_t=|Z_t|\) and \(h_t\) for the normalized head pile,
the number of zero positions in the letter. Either W alone or
\((W,h)\) gives a sufficient observation for the counting bound
below if it identifies the central letter with low ambiguity
at one suitable scale. The scale can be selected from W alone.

There are genuine packed gaps where **both observations together**
lose a factor of two in period, even if supplied for the entire
two-sided isolated cycle. Allowing all erodible cycles, there
can be exponentially many possible central letters with exactly
the same histories of all first-component widths on all windows,
even within the alternating even sectors. This last result pools
different cycles. It does not settle the alphabet bound on any
one packed gap.

## A scale read from widths

Index the D outputs from 1. At a tick t of width \(w>1\), let
\(t_-\) be the \((w-1)\)-th preceding occurrence of **exactly**
this width. Use zero if missing. Define \(t_+\) analogously
with default \(D+1\). Put
\[
             \Delta_t=\max(t-t_-,t_+-t).
\]

**Coverage.** Any interval containing \(w-1\) letters of width
w has contacted every cut inside the first w ranks. In fact if
a cut there stays free, each such mark has a witness beginning
before the interval. Some internal cut makes its first contact
in that witness at the mark. It must therefore be the first
contact at that cut inside the interval. These cuts are distinct
and exclude the free cut, leaving at most \(w-2\).

In particular \(t-t_-\) bounds every witness duration of that
width ending at t, clipped to start inside I. If there are enough
earlier occurrences, all internal cuts have contacted between
\(t_-\) and \(t-1\) inclusive. For a history with a periodic
width word of period d and maximum width w, every interval of
\((w-1)d\) outputs already covers the first w particles.
This bounds the duration of a full-width witness even if the
underlying cycle has a much longer period.

## Counting by central ambiguity at just one scale

Let O denote either observation, and H its factor ratio on I.
For each occurrence of a nonsingleton letter choose one dyadic
\(k\le\Delta_t\), for example the largest. For each pair
\((w,k)\) choose any positive integers q and R. Classify just
the occurrences assigned to this pair by their O context of
radius \(Rk\) inclusive, augmented by tick modulo q. Use
a distinguished padding symbol outside I.

Let \(M_{w,k}\) be the maximum number of **distinct central
letters** in any one class, zero if there are no occurrences.
Then the marked alphabet satisfies
\[
  \sigma \ \le\
    1+\sum_{w,k}2(w-1)(2R+1)(qH+2)\,M_{w,k}.                 \tag{1}
\]
It even suffices to select one occurrence per distinct letter
before classifying, retaining the spacings in the original W.

For the proof fix \(w,k\). For each different selected central
letter use the k observed words of length \((2R+1)k\) that
put its center in their middle k positions. If \(k\le t-t_-\)
its slot is one of the first \(w-1\) occurrences of w in that
middle block. Otherwise it is one of the last \(w-1\).
There are at most \((2R+1)k(qH+2)\) different observed words
including phase, since there are at most twice their length in
starts touching padding. The observed word and slot identify
the center offset and hence its context. There are at most
\(M_{w,k}\) letters there. Each selected letter charged k
distinct pairs of word and offset. Cancel k to get (1).

Since \(\log D=O(n)\), uniformly subexponential H and
\(RqM_{w,k}\) on individual gaps suffice for the
[merge count](rank-gap-descent.md). Conversely \(H\le\sigma\)
by projection, and \(M_{w,k}\le\sigma\) with \(R=q=1\).
Compared with [head visibility](rank-gap-visibility.md),
one need only separate single letters at one scale each, and
different letters can use different scales. No growth bound
on these quantities has been proved.

## Even all window widths can miss a phase

For \(1\le i\le m\) in the connected isolated first component
of width m, let \(F_i(t)\) be the maximum length of the
current consecutive run of free outputs among cuts strictly
inside the first i particles. Take \(F_1=0\). In the
two-sided cycle every internal cut makes contact somewhere.

The first component on d outputs ending at t has width
\(\max\{i:F_i(t)<d\}\). For \(i>1\) the first i particles
are first covered on the last output precisely when
\[
                  F_i(t)<d\le 1+F_i(t-1).
\]
To require isolation also impose \(d\le F_{i+1}(t)\) when
\(i<m\). Consequently the vector F at all times specifies
every qualifying prefix width with all its witness durations.
Also
\[
                 W_t=\max\{i:F_i(t)\le F_i(t-1)\}.
\]
Indeed if an internally qualifying prefix has exterior contact
in the witness, extend it to the whole first component on the
same witness. Its last first contact still lies inside.

The [checks](rank_gap_widths_tests.py) run ordinary sweeps
from each packed root. The cut is the number of ranks removed.
The first output after the root is numbered one. The isolated
cycle has primitive period p. The last three columns give
observation periods. The pair \((W,h)\) has the same period
as \((F,h)\) in these examples.

| n | Cut | First output | D | m | p | Alphabet | W | h | \((F,h)\) |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 39 | 28 | 99784 | 6275 | 11 | 23 | 23 | 1 | 23 | 23 |
| 43 | 16 | 137844 | 435 | 9 | 42 | 23 | 21 | 21 | 21 |
| 50 | 16 | 199264 | 435 | 24 | 120 | 45 | 60 | 60 | 60 |

Within a gap call r sufficient if equal observation windows
of length \(2r+1\) force equal letters at their centers,
using only windows wholly inside the gap and no phase tags.
These are the **least** sufficient radii.

| n | W | h | \((W,h)\) | \((F,h)\) | Offsets witnessing failure for W at one less |
|---:|---:|---:|---:|---:|---:|
| 39 | 3137 | 7 | 7 | 3 | 3136, 3137 |
| 43 | 205 | 205 | 205 | 205 | 204, 225 |
| 50 | 183 | 183 | 183 | 183 | 182, 242 |

Offsets count from zero. The final two pairs also witness
failure for the richest observation. At these centers even
clipping all witnesses to I leaves the distinct letters intact.

The [calculation](rank_gap_widths.py) checks both contacts
delimiting the gap, the free exteriors and the entire isolated
history. To minimize the radius consider shifts 1 through
\(p-1\), since a larger shift can be reduced modulo p without
losing either margin, and an exact multiple gives equal
letters. For each starting phase only the center nearest the
middle of the overlap can maximize the available margin.
Check the observations out to that margin or one period,
whichever is shorter. Agreement out to a period guarantees
agreement forever on the two-sided extension.

## Exponential ambiguity across erodible cycles

Take all binary messages of length k in either row of this
table. Prepend the given fixed symbols in the indicated
[period-26](period26-code.md) or [period-64](period64-code.md)
construction. Use the two-particle ending for period 64.

| Period | Prepend | Total width n | Width g through the fixed prefix | \(F_g(t)\) |
|---:|---|---:|---:|---|
| 26 | 25 copies of 1 | \(1191+47k\) | 1191 | 24 |
| 64 | 32 copies of 0 | \(1456+44k\) | 1454 | 52 even, 53 odd |

For each row and k these are \(2^k\) distinct erodible cycles
with identical histories of \((F,h)\). At time zero all their
marks are full rows, hence pairwise different by determinism.
In the first row W equals n **at every tick**. In the second
it equals n at every even tick. This second family lies in
the alternating even sectors. A restriction to messages with
\(\lfloor k/2\rfloor\) ones also makes the terminal and erasure
duration histories identical by the code formulas.

Here is the finite verification. For each fixed prefix scan
one warmup and one measured lap of its particle tables to get
the displayed \(F_g\). The head cannot involve any later
particle by the height bounds in the code constructions.
For every next table take its first through last particles,
prepend the preceding table's last particle, and align the
preceding table **backwards** by its weight, translating its
last position by minus its width. Measure the maximum free age
on these cuts, including the join. There are four pairs of
binary tables, and in the second row two more joins into the
ending. All these ages are at most the last column. In period
64 all weight shifts are even so the parity in this comparison
is unchanged. Thus every prefix longer than g keeps exactly
\(F_g\), while all shorter prefixes are fixed. The formula
for W proves the claims.

The exponential ambiguity concerns an observation shared
between cycles. Each individual cycle in that construction
has at most 64 distinct marks. The packed examples instead
show lost phases inside single genuine gaps, without producing
an asymptotic lower bound there.

    python3 rank_gap_widths.py
    python3 -m unittest rank_gap_widths_tests rank_gap_word_tests
