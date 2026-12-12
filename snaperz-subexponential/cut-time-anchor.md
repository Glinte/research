# Ordinary mass projections from an arbitrary starting phase

Suppose an ordinary Snaperz sweep A acts on a Catalan source x of
width n=m+k, with m,k positive. Let P_m retain the first m particles,
in width m. Write u=P_m x. Agreement through H means

    P_m A_n^t x = A_m^t u,       0 <= t <= H.                  (1)

Here are two extensions of [the adjacent-cut algorithm](two-cut.md).
The first works even when neither cut is balanced at the initial
phase. The second includes every lower cycle whose terminal bit is
permanently zero.

* Given x and the positive-time last positions of the isolated lower
  orbit through H, find the first failure of (1), or certify agreement.
  Output the upper last-position word through the final agreeing tick
  and the last k particle positions at that endpoint. An endpoint query
  on the lower orbit now recovers the full upper endpoint.
* Given m,k and just those lower last positions for one primitive
  **state** period, count all upper cycles projecting compatibly to
  this lower cycle, by their primitive period and number of terminal
  visits.

With a supplied binary concatenation program of size s and expanded
length H, both costs are at most

    4^k poly(n,s,log(H+2)) bit operations.                       (2)

The forward output word is itself a concatenation program within the
same bound, so terminal visits and their parity are available too.
This gives a subexponential construction for k=o(n), s=exp(o(n)) and
log H polynomial in n. It leaves open constructing the lower program,
finding lower endpoints, and crossing many failures on a canonical lap.

## An anchor and an ordered forest

Use zero-based spatial positions and one-based particle ranks. Let
r,s be the positions of particles m and m+1 in an agreeing row.
Pick any c with

    r <= c <= s,       c <= m-1,       r<c implies s>c.            (3)

For a deterministic initial choice take c=max(r,s-1), valid since
s<=m. Introduce a particle at c, followed by the last k particles of
the row, and translate these k+1 positions by -c. The occupancies y
in width n-c have positive head. The full row is recovered from its
lower row u by

    x = u[:c] || (u_c + y_0 - 1) || y[1:].                       (4)

There is no bound of one on u_c. The condition u_c=0 implies y_0=1.
Every suffix of y has mass at most its width. This follows from the
upper Catalan condition for proper suffixes, and k+1<=n-c for y.
Conversely these suffix bounds, positive head, mass k+1 and the stated
head restriction suffice in (4) for a lower row with r<=c. Prefixes
through length c inherit the lower bound from u and longer ones
follow from the suffix bounds.

The [descending-record decomposition](reset-coupling.md) is therefore

    y = v_0 || 0 || v_1 || 0 || ... || 0 || v_D,
    D = m-1-c,              sum |v_i| = k+1.                     (5)

Each v_i is Catalan, possibly empty except for v_0. A separator is
the first step to a new negative level of the prefix mass minus its
width. Between successive such steps the surplus returns to its
starting level without crossing below it. The final segment has the
same property by the suffix bounds. The two gates bordering a separator
are idle in an ordinary sweep, since a swept Catalan terminal is zero
or one. We call v_0 active and the other factors passive.

For the deterministic initial choice, |v_0|>=2. In fact this is
equivalent to c=max(r,s-1) under (3). The first two particles of y
lie in its first two cells exactly when y_0>1 or y_1>0, which says
that the first factor has width at least two.

## The exact update

Read only the next **isolated** lower last position R. The following
table updates the anchor and y, except on the first failure. Sweeps
in the table act on the displayed widths, including deficient words.

| R | condition | new c | new y |
| --- | --- | --- | --- |
| c | any | c | A y |
| <c | y_0=1 | c | (1) concatenated with A(y[1:]) |
| >c | y_0=1 | c+1 | A((y_1+1) concatenated with y[2:]) |
| <c | y_0>1 | c-1 | (y_0,0) concatenated with A(y[1:]) |
| >c | y_0>1 | | first failure |

To prove this, use the [ordered-particle rule](controlled-peak-recursion.md).
Only a rise of the lower last particle can be suppressed by the added
particles, and precisely when the next particle shares its old site.
This is the last line since y_0>1 implies r=s=c. All other rows agree.

For R=c, the isolated sweep has exactly one particle at c after the
gates strictly to its left. Indeed it arrived by one push or stayed
as a singleton. A larger residual would push farther, impossible also
at a terminal by the Catalan bound. No pull from c occurred. Thus the
actual sweep on the suffix starts exactly on y. For R<c, the lower
suffix at c and beyond is empty after the left gates. With y_0=1
the extra particles simply sweep starting at c+1. If y_0>1, a pull
from c has taken all y_0-1 extra particles to c-1, leaving c empty.
The new auxiliary particle at c-1 restores the displayed y_0.
Finally R>c requires R=c+1 and a push from c. With y_0=1, this
adds one to y_1 and advances the anchor. Each updated pair satisfies
(3), directly from the displayed formulas.

After the first decrease of c, particles m-1,m,m+1 coincide at the
new c. A pull left again keeps all three together. The isolated last
particle cannot stay as long as it shares its old site with particle
m-1. Thus the first subsequent isolated rise fails, after at most
m-1 total decreases. Until the first decrease the anchor simply takes
the running maximum of its initial value and the lower last positions.
There are at most m-1 increases. Both bounds occur together for
x=(4,1,0,0,0), m=4. Its first failure is at tick 13.

On unchanged-anchor ticks the active factor uses the two partial maps

    T_1(v)=A v,             T_0(1 || w)=1 || A w                 (6)

with bit [R=c]. Every passive factor takes an independent A step.
For T_0 the word w is Catalan or empty, so separators are again idle.
An accepted increase consumes just the first separator. If v_0=1||w,
form w||0, increment its first entry, append v_1, and sweep the
**combined** word. This is the new active factor. Indeed incrementing
the head of w||0 makes it Catalan, including the empty-w case, so
the first unconsumed separator is still idle. Later factors take
independent A steps. This is a one-way use of the forest until the
final short descent.

## Computing a window

For each program node, anchor c and active Catalan state of width at
most k+1, store whether the whole node runs at this anchor. On success
store the resulting state and an output node for the last positions
of the active factor, shifted by c. Compose left to right with a
lookup at the intermediate state. This takes at most O(ns 4^k)
entries. The [code](cut_time_anchor.py) fills them on demand.

Traverse the program, skipping successful nodes and splitting failed
ones until reaching an individual anchor change or disagreement.
Each exceptional letter accounts for at most s ancestors, so at most
O((m+1)(s+1)) nodes are visited outside table construction. On a
skipped node advance each passive state by its ordinary power. One
can read at most one lap of at most 4^k ticks, then express the output
as repetitions and a prefix in the same concatenation format. Use
the absolute last-position word from the rightmost nonempty factor.
If only the active factor is nonempty it contains at least two
particles, so this rule never accidentally reads the auxiliary particle.
On a single anchor change read the final occupied site directly.
The last k absolute positions of the final y complete the output.

All counts fit O(n+log(H+2)) bits. Indexed tables with Catalan ranks
or ordered dictionaries give (2). The reference implementation uses
tuple and node keys. Its grammar traversal uses explicit stacks.

## All compatible cycles

Let p be the primitive lower state period and let c be the maximum
last position on the lower lap. At a phase attaining c every compatible
lift admits this anchor by (3), even if s>c+1. No increase can ever
occur and a decrease would force failure. Thus the whole cycle
admits this same c, with a fixed factorization by widths in (5).
Here the active width may be one.

Conversely compose (6) for the p positive-time bits [R=c] at any
fixed lower phase. This gives a partial injection V on each active
width. Both operations are injective on their domains. On a q-cycle
of V the initial head restriction is automatic since the incoming
last bit equals the starting bit. The lower row with this active
cycle gives one joint cycle of period pq. Returning requires a
multiple of p, and at that stride one must return on the q-cycle.
The passive factors can be chosen independently, up to their widths
summing with the active width to k+1. Equations (4) and (5) prove
uniqueness. This classifies every compatible cycle.

If D=0 use the q active paths to count positive-time terminal visits
directly. If D>0 all upper terminal visits come from v_D, with none
for an empty v_D. Moreover every such lift misses the balanced cut
m-1 throughout, since particle m is always at most m-2. The separator
after the active factor supplies a permanent independent cut.

For an exact census at D>0, accumulate a table keyed by used width
w and period P, starting with the active choices of periods pq.
For each successive passive factor, pair an entry with every ordinary
cycle of width j<=k+1-w, length l and terminal count a. An empty
factor contributes one cycle with l=1 and a=0. Each pairing contributes

    gcd(P,l) cycles of period L=lcm(P,l).

Indeed the product has Pl states and each joint orbit has length L.
On the final factor require w+j=k+1 and record aL/l terminal visits.
At width w the period P is divisible by p and P/p<=4^w by multiplying
the Catalan bounds of all factors used. Hence there are at most 4^w
period keys, each paired with at most 4^j choices at width j.
Summing under the width budget proves (2), even with many empty factors.
For example (2,2,0,0) has lower last-position lap (2,2,1). At k=3
the four lifts have (period, visits) equal to (3,0), (3,3), (6,3)
and (15,6).

Run `python -m unittest test_cut_time_anchor`. The tests compare
windows for every mass and source through width eight, complete cycle
censuses through width nine, and a compressed lower lap repeated
10^400 times.
