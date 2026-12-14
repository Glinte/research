# The split language on a period-six stretch

Consider an odd rank Y with both neighbors in the
[native even sectors](native-arch.md#1-one-walk-for-each-pair-of-particles),
including the even packed orbits. Let the positions of Y at times
0 through \(6k\) be
\[
             \big(h,h,h,h,h-1,h-1\big)^k\,h .
\]
This is the [width-42 and width-52 pattern](rank-alignment-census.md#results)
that puts different marks on the same phase of consecutive copies.
The [straight-valley identity](rank-periodic-valleys.md) equates the
split on one peak's last stay and the next peak's first stay. Using
six followers gives a stronger restriction.

For each of the k peaks at h, label where the follower is strictly
ahead on the input to a stay. Write N for never, L for only the
first stay, R for only the last, and D for both. The middle stay
cannot split.

**Theorem, computer assisted.** Discard the first peak. The remaining
word is a factor of one of
\[
 N^\infty,\qquad D^\infty,\qquad (RL)^\infty,\qquad
 (\mathrm{NRL}\mid\mathrm{NRLRL})^\infty ,
\]
where the last option allows independent choices in each block. Thus
if both split and unsplit peaks occur, successive unsplit peaks have
spacing **three or five**. A blocked stay requires an unsplit peak,
since all stays at one peak have the same J or F type.

Every listed word occurs in the relaxed six-follower test below.
In that relaxation, even the fourth language alone admits arbitrary
compressed disjointness instances and exponentially large
[shift tables](rank-shifts.md#a-bound-independent-of-the-grammar) in terms of grammar
size. Actual orbits impose further constraints, including the evolution
of the exterior ranks.

## Finite proof

Translate positions by \(-h\). The rise of Y ending at time 6
requires its even partner to be at h at time 5, a split. Thus the
original time at normalized tick zero plus h is even, by the native
pair parity. In normalized coordinates a move of an even rank from x
ending at t requires \(t+x\) even. An even rank has gap at most one
from its predecessor, and a gap of one at time t requires \(t+x\)
odd at its new position x. In particular at time 1 the partner of
Y cannot be at 1. This rules out a split on the middle stay.

Number followers starting from one. Retain the first six, stopping
earlier at the end or immediately before a follower i whose initial
position exceeds i. This clipping is valid. Every retained i stays
at most i because it advances only from the updated site of its
predecessor, bounded by \(i-1\). The first omitted follower exceeding
its bound stays frozen, forever separated from the last retained
one on this stretch. As odd-numbered followers have even rank,
they cannot exceed their bound before their partners do. A truncated
strip therefore has length 1, 3 or 5 and an untied right exterior.
At length 6 allow either value for the outside tie on each tick.

The [enumeration](rank_periodic_six_tests.py) uses the following
graph. Enumerate ordered starting positions in \([0,i]\) at each
retained i subject to the native pair and parity constraints above.
Update six times by the [rank gate](rank-history.md#result) with
the given new positions of Y. Forbid free stays on even ranks and
enforce the move parity. The stay of Y ending at tick 5 is J since
it follows a descent. Its rise at tick 6 needs a gap. Impose these
two conditions on the first follower. Put one edge from each starting
row to each possible ending row with the peak label read at times
0, 1 and 2. There are 102 distinct labelled edges.

To discard the first peak, keep only edges whose sources were the
targets of some edge. Use a second graph with four disjoint parts,
one for each of the displayed languages. The first three parts are
cycles spelling N, D and RL. The fourth starts with an NR path
from u to v, with two return paths from v to u spelling L and LRL.
A path can start and end anywhere in this graph.

Start at each source in the retained graph with all nine possible
vertices of the second graph. After each edge, replace this set by
the destinations reachable on its label. Exhaustion reaches 122
pairs of a row and a set, never the empty set. This proves inclusion
for every length. For sharpness the tests check cycles with labels
N, D and RL and two cycles with common starting row 000014 spelling
NRL and NRLRL. Each digit gives one normalized follower position.
For these last cycles the successive rows before the closing return
are
\[
 \begin{array}{ll}
 \mathrm{NRL}&000014,\ 001333,\ 111333,\\
 \mathrm{NRLRL}&000014,\ 001335,\ 111444,\ 001444,\ 111333 .
 \end{array}
\]

## Encoding separate masks in the local test

Keep three further ranks P, V, X to the left of Y. Their old positions
at the beginning of each six-tick block are all \(-1\). Allow a
prescribed left exterior. The following two sets of updated positions
force Y's peak stays to be blocked or free as desired.

| Type | P | X |
|---|---|---|
| J | \(-1,-1,0,-1,-1,-1\) | \(0,0,0,-1,-1,-1\) |
| F | \(-2,-3,-3,-3,-2,-1\) | \(-2,-3,-2,-1,-1,-1\) |

Take V's updated position to be the minimum of the old and new X,
and the updated left exterior to be the minimum of the old and new P.
Direct substitution verifies the three gates and the native move
conditions inside the strip. Both choices restore the same start.
The gate for Y holds exactly when type J occurs only on N peaks.

Given arbitrary binary words a and b of equal length, use eight peaks
per bit. On the left choose J only at offset 3 counting from zero,
and there only for a one of a. On the right concatenate the two cycles
in order NRL then NRLRL for a zero of b, and in reverse order for a
one. Peak 3 splits exactly on a one of b. Hence the strip passes
exactly when no index carries two ones. These are fixed-length
substitutions of the individual words, so they cost linear additional
grammar size. This reduction uses two independent exterior controls.
It supplies neither an orbit nor a lower bound for packed counting.

## Large forbidden shift words

The [grammar-independent shift bound](rank-shifts.md#a-bound-independent-of-the-grammar)
can be large on a valid controlled strip even when its joint history
is small. For \(q=2^m\ge2\) take \(6q^2\) bits with ones in a at
indices 0 modulo q and ones in b at indices 1 modulo q. The joint
strip has a grammar of size \(O(m)\) by doubling, since a period
consists of two exceptional blocks followed by \(q-2\) ordinary blocks.

Take a left factor x of 48 ticks and a right factor y of
\(48q^2\) ticks starting at the same bit index \(2q^2\).
They have margins at least \(|y|\) throughout all the shifts
\(\delta=48t\) for \(0\le t<q^2\). The shared transition word
of Y has period six. Hence these shifts lie in the admissible
progression and their ordinals there form an arithmetic progression.
In x the only blocked peak is number 3. The lower stays at \(-1\)
never meet a split. Thus the forbidden bits sampled on these
shifts are exactly the \(q^2\) bits of b beginning at \(2q^2\).

Sampling on a progression preserves any period as a possible period
in sample coordinates. A piece of period below q in the sample
cannot contain two ones, since a second one would force another
strictly between consecutive ones spaced by q. The sample contains
q ones, so either the number of pieces or the largest period is at
least q. This concerns the maximum over arbitrary factors in the
shift bound. It does not force a particular run of the counter to
visit this pair.

    python3 -m unittest rank_periodic_six_tests
