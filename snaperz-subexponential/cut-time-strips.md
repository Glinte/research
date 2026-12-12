# Finite intervals across eleven consecutive even ranks

The [eleven-rank obstruction](cut-time-depth.md) has a local
version. Let k,R=k+20 be even, 2<=k and R strictly below the
width of a native erodible trajectory. Consider a finite interval
of its steps, allowed to wrap around the lap. Suppose every
**complete** JJ block inside the interval at any of the eleven
even ranks k,...,R has a nonempty arch.

**Decomposition.** Split the interval into at most 2000 R pieces.
On each piece one of these statements holds.

1. At some even rank in the band there is no J. The projection
   up to that rank evolves by ordinary sweeps for the whole piece.
2. The rank-R motion word is a factor of the repetition of
   one of the following five words.

       JJUD     JJDUDU     JJUUDD     JJDUUUDDDU     JJUDJJDUUDDU

**Recurrence bound.** If moreover each interval of D consecutive
steps inside the original interval sees each of the eleven
particles at its maximal site at least once, the original
interval has length at most

    512 D + 5 R.                                                 (1)

Here D>=1 and observations are pre-step. Thus any longer interval
without a complete empty-arch block contains a D-step lapse of
contact at some rank in the band. During that lapse the cut
immediately before the maximal site has strictly positive surplus.

The [code](cut_time_strips.py) checks the finite graph and finds
a minimum partition on an explicit eleven-rank trace. The theorem
does not give a procedure to find the endpoints of the pieces
without such a trace. If the upper rank is the penultimate even
one, the five periodic cases also give periodic terminal observations
away from the end blocks by the [native pair rule](cut-time-native-blocks.md).

## Keeping the transient vertices

Use the [ten labels and finite transducer](cut-time-depth.md).
This time keep all transient vertices. Start anywhere and use
the same determinization and merging. Every finite path in the
product therefore has its output accepted from the initial
deterministic vertex. For the next product we again permit
arbitrary starting vertices.

| Updates | Vertices | Edges |
|---:|---:|---:|
| 0 | 1 | 10 |
| 1 | 6 | 44 |
| 2 | 10 | 54 |
| 3 | 13 | 57 |
| 4 | 14 | 46 |
| 5 | 16 | 51 |
| 6 | 19 | 59 |
| 7 | 23 | 66 |
| 8 | 25 | 73 |

Run `python cut_time_strips.py`. The final graph has 16 strongly
connected components, each with at most one sign of nonzero base
displacement on its internal edges. On deleting D and E edges,
the cyclic components are simple cycles. Their labels up to
rotation, with multiplicities, are

    A (3), B (1), BF (3), C (3), G (1).

## Aligning the ends

First discard the two possible partial blocks at rank k. At any
step from one rank to the next start with a contiguous interval
of complete proper input blocks. The word at the next rank
there consists of the slot patterns of the
[cover rule](cut-time-cover.md#active-blocks-and-the-level).
At the boundaries between input blocks the output finishes with
a U and resumes with a D, so every JJ output within the interval
comes from an active block.

If there are at most three active blocks, set aside the whole
interval. Otherwise keep from the start of the **last** JJ in
the second active block to the start of the last JJ in the
penultimate active block, half open. Both of these active blocks
and all in between have a preceding and a following output JJ
inside the supplied interval. This is enough for all the local
slot and bridge rules. In particular a candidate early return
to a crest can be rejected using a complete output block.

The retained word is exactly the emitted sequence on starting
the product immediately after the second active block and
processing up to and including the penultimate one. It starts
with a bridge. The actual register state after the second active
block is among the allowed starts. In the first two rank changes
use just the block formulas, giving slopes at most one and then
the ten-letter alphabet. In the remaining eight changes use the
finite products above. If no interval remains, all the discarded
pieces still have the following bounds.

At each rank change at most four individual active blocks and
five stretches of passive blocks have been set aside, counting
partial blocks too. In a passive stretch there is no J at the
output rank. An individual input block has only its initial two
J steps, so it requires at most two pieces. Any two-letter motion
word occurs in at least one of the five periodic cases. The
ordinary projection claim on J-free intervals follows from
[the particle rule](controlled-peak-recursion.md), since the
only changed arrows in the projection are suppressed advances.
This accounts for at most 134 pieces including the initial two
possible partial blocks.

## Splitting a finite graph path

In the final path one visits each component at most once.
The base site b starts at H-d in each block and changes by d-e.
Within a component it is monotone, so there are at most R
nonzero changes there. Set aside these blocks and the blocks
crossing between components. Their total number is at most
16 R+15. Each requires at most two pieces as above.

In each remaining segment pass to the graph without D,E edges.
The segment meets at most 25 components of that graph. A
transition between them needs at most two pieces. Within each
cyclic component the top-rank words are exactly the indicated
periodic cases, including partial repetitions. Indeed half
lengths one and two determine the primitive arches. For G,
the [mandatory-boundary argument](cut-time-depth.md#excluding-all-five-cases)
excludes the second length-six option even locally.
Each remaining segment therefore needs at most 25+2(24)=73
pieces. Together the total is at most

    134 + 2(16 R+15) + 73(16 R+16) <= 2000 R.

On a supplied trace, greedily take the longest admissible next
piece. Both kinds of piece are closed under taking factors, so
an optimal partition can be shortened past the new first cut
without increasing its number of pieces. This proves minimality
and gives the linear-time splitter.

## Estimating time under the contact hypothesis

At a given even rank the maximal site can be seen at most twice
within any one JJ block. Its JJ pair is below the maximal site,
and all interior positions of an arch are below the crest.
Consequently any part of one block in the given interval has
length less than 3D. A J-free stretch satisfies the same bound,
being confined to one block of that rank. The alignment losses
therefore cost at most (2+10 times 9)3D=276D.

On the final path the at most 15 transitions between components
cost at most 45D. Within each component the base is monotone and
at most R-2. At b<R-2 even the crest is below the maximal site
R-1, since d<=1. This entire low stretch costs at most D.
There can also be one block decreasing the base from R-2. It
has d=0 and can be included in the low stretch. Thus only one
contiguous interval of constant base R-2 per component remains.

These constant-base intervals are in disjoint original components.
Across all of them there are at most 25 components of the graph
without D and E, and at most 24 transitions between them. The
transitions cost at most 72D. Inside the cyclic components use
the following bounds.

* B and C never reach the maximal site. At this base F would
  have a half-length-two arch at the maximal site, impossible
  even locally by the terminal-gap argument in the depth proof.
* Any consecutive A labels come from one active block in the
  previous rank. A bridge never produces A. This costs at most 3D.
* A run of g G labels has duration 10g. Between the forced
  boundaries in each two successive G blocks the previous rank
  must itself have a G block. Hence g-1 consecutive such blocks
  occur there, including when descending below the original
  band. Rank two cannot have any. So g<=R/2-1. There is only
  one cyclic component for G.

Adding the costs gives at most
(276+45+16+72+75)D+5R, proving (1).

Run `python -m unittest test_cut_time_depth test_cut_time_strips`
for both finite graph calculations and the partition checks.
