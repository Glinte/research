# One packed lap by increasing particle ranks

Let g(x) be the [shortest controlled distance](pulse-lift-reverse.md)
from the all-zero position word R to x. Take an ordinary F trajectory
starting from R. For each jump from x stop at

    T(x) = min { t>0 : g(F^t x)<t }.                         (1)

The end is always a positive change of the lifted clock s-g(F^s R).
Each jump can be evaluated by a sequence of first-passage queries on
**strictly fewer particles**, with the queried widths increasing
strictly at threshold one. All additional power queries are on
strictly smaller independent blocks. The last-rank visit count is
included. No invocation of a g oracle is needed.

This is a position-space counterpart of [old-cut jumps](../../../clock-lift-dual.md).
The two stopping rules can differ substantially. At physical width 50
the present method has 43 jumps and the old-cut method has three.
Neither the number of jumps nor the cost of the longest smaller queries
is known to be subexponential.

## 1. Propagating the distance along all prefixes

Use the [position sweep](pulse-lift-extension.md) on m ranks with
positive thresholds k_1,...,k_(m-1) and B_j=k_1+...+k_j. Any ones
must come first as in the backward minimum theorem. Write H for
clamping at the current last position. Every prefix of a packed-cycle
state has finite g since its projected history uses F or H.

For a trajectory x(t) let g_j(t) be the distance for its prefix
through rank j, starting the indices at zero. Then

    g_j(t) = 0                          if x_j(t)=0,
             1+g_(j-1)(t)                on a positive tie to the left,
             1+g_j(t-1)                  otherwise.            (2)

Indeed on a positive tie, (3) of the backward theorem shifts the last
position's trajectory back one tick relative to the preceding position.
A strict last gap forces a unique predecessor even with the two
controls allowed. This proves (2) also for arbitrary switching of a
packable input.

In particular s-g(F^s x) is nondecreasing. This follows directly by
extending a shortest path by one F step. It increases by the period
over a full lap. Starting from a phase before the next R, the distance
is zero at R, so (1) stops at or before that phase. Every jump has
positive length. Iterating from R until the first return therefore
counts exactly one lap.

## 2. A Boolean mark and an increasing sequence of ranks

Within a jump, mark rank j old at time t when

    t+j-g_j(t) <= m-1.

All ranks start old. By (2), a zero position sets the mark to the
test t+j<m. A positive tie copies the new mark immediately to its
left. A strict gap retains its former mark. Stop when the last
rank ceases to be old. This is exactly (1).

Inspect the first m steps directly, stopping early if required.
From then on every zero position loses the mark. The remaining old
ranks are a suffix. To see the suffix property, if rank j is
positive, every controlled history from R reaching the prefix
through j+1 begins with at least one step leaving the prefix
through j packed, since all ranks except the final one are initially
blocked by a tie to the right. The subsequent projection realizes
a path to the given shorter prefix. Thus g_(j+1)>=1+g_j for
positive rank j and the test propagates to the right.

Let j be the first old rank. It is positive and has a strict gap
to its left by the mark rule. In a step it is replaced by the first
rank at or after j with a strict left gap in the new row. If none
exists the jump is complete. There can be no earlier old mark
since each new mark is inherited from the same rank or one to its
left, and zeros are new.

Write the current word as u followed by the position y=x_j and
the remaining ranks. While y-p(u)>k_j, hold y fixed. The prefix u
evolves independently by F. Ask for the first time its end reaches
y-k_j. The time is finite because the rank is active in the
[common basin](pulse-lift-basins.md). It is an exact hit since
the end advances by at most one. Throughout this wait j remains
strict, so the mark boundary is unchanged.

At a gap at most k_j take a single full step. It either gives a
tie, moving the boundary to a strictly larger rank or ending the
jump, or increases y by one. At threshold one only the tie case
can occur, since the incoming gap was strict. In general there
are at most B_j such steps and at most B_j first-hit calls while
rank j is the boundary, since y was positive and never decreases
without a tie. Hence a jump uses at most

    m + sum_(j=1..m-1) B_j

full steps and at most that sum of smaller waits. At unit thresholds
these bounds improve to 2m-1 and m-1, respectively. All prefix
queries concern ranks strictly before j. At larger thresholds the
query widths are nondecreasing, with repetitions possible.

## 3. Suffix powers and visit counting

During a wait the suffix starting at j evolves with fixed first
rank y. Translate by y to start it at zero. This need not yet
be an admissible position word for the shorter threshold list.
Split just before its first violation of the translated rank
bound, translate the new block by its own first rank and continue.

For a block beginning at r, every rank i before the next split is
at most x_r+B_i-B_r. At the split i one has x_i>x_r+B_i-B_r.
Thus rank i stays farther than k_i from its predecessor forever
in this autonomous process. The preceding block remains admissible,
and its last rank sees a strict right gap just as with its ordinary
wall. Indeed an endpoint at its own maximum could only stay or copy,
since its incoming gap is then at least its threshold. This proves
block independence by induction.

Raise each such block to the power given by the prefix wait. The
last block records visits to absolute position B_(m-1) after each
step. A singleton stays in place. For a larger block the implementation
stops on the first repetition if earlier than the requested end,
then evaluates the remaining exponent and the visit count using
division and one final partial replay. The full steps outside waits
also contribute their terminal visits. Every power query uses at most
m-j<m particles. If the total block domain size is N, each such power
uses at most min(wait,2N) sweeps of the block.

For uniform threshold one use m=n. For even n one may instead use
threshold two and m=n/2, multiplying the period by two and retaining
the terminal count. In fact even the jump counts agree. For duplicated
and split rows D x and E x from [the wall identities](../../../wall-returns.md),
with the unrestricted right wall,

    g_1(D x)=2g_2(x),        g_1(E x)=1+2g_2(x).

The first assertion follows from L_1^2 D x = D L_2 x and the
intermediate split row ending at p(x). The second uses L_1 E x=D x
and the fact that E x is nonpacked. On the even cycle the lifted
clock is thus constant across every step from D to E, and twice
the smaller clock on D rows. Rule (1) takes exactly twice the time
at each corresponding jump.

## 4. Measured work

The [counter](../../../pulse_lift_jumps.py) charges all smaller sweeps.
Its optional memo stores only exact first-hit queries keyed by
initial prefix, thresholds and target. Each row below starts
with an empty memo. The full, prefix and cached columns sum to
the elapsed F period. Suffix sweeps are additional work. Entries
count sweeps of varying widths, so these numbers alone are not
a speed comparison in bit operations.

| n | Threshold | Jumps | Wait calls | Largest prefix | Longest wait | Full | Prefix | Cached | Suffix |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 31 | 1 | 116 | 1292 | 30 | 7981 | 4903 | 61678 | 48737 | 44951 |
| 35 | 1 | 94 | 1191 | 34 | 13099 | 4488 | 139354 | 57819 | 38151 |
| 42 | 1 | 173 | 2121 | 40 | 25769 | 9387 | 112103 | 63954 | 71243 |
| 42 | 2 | 173 | 1665 | 20 | 12884 | 5754 | 55513 | 31455 | 33552 |
| 50 | 1 | 43 | 646 | 48 | 71141 | 2796 | 362858 | 74168 | 26265 |
| 50 | 2 | 43 | 536 | 24 | 35570 | 1721 | 181221 | 36969 | 12451 |
| 69 | 1 | 3 | 69 | 68 | 293543 | 276 | 831154 | 293581 | 20986 |

At n=69 the three jumps account for 1125011 elapsed sweeps and
791548 terminal visits. Only 276 sweeps act at the original width,
but a single smaller wait still costs 293543 literal sweeps.
In particular a strictly decreasing width on calls does not
bound either total work or memo size.

Run `python -m unittest pulse_lift_jumps_tests` for direct comparisons
against shortest distances, independent block checks and full counts
through n=34. To reproduce the rows run

    python -c 'from pulse_lift_jumps import lap
    for n in (31,35,42,50,69):
        for r in (1,2):
            if n%r==0: print(n,r,lap((r,)*(n//r-1)))'
