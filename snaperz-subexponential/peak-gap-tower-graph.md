# Eleven is the first bounded increment giving arbitrarily wide compatible towers

Consider [towers](peak-gap-tower.md) from the singleton to an erodible
Catalan state. Each level projects compatibly to the previous level.
Let K be the maximum number of particles added at any single step.
No bound on terminal-word segmentation is imposed here.

**Theorem, computer assisted.** For K at most 10 the largest possible
width is 57. At K=11 every width occurs and the number of such states
of width n is
\[
                    \Theta(2^{n/19}).
\]
Yet every primitive state period is at most **9760**, with equality
only at widths 94 and 95. At a given width the complete terminal
history determines the primitive state period. In fact at widths
above 75 this period always equals the primitive terminal period.

The last conclusion requires the tower promise. For general
erodible states even with both root colors zero, the
[period aliases](peak-gap-alias.md) give the opposite conclusion.
The packed root cannot itself have these towers when n>12, since
its first nontrivial projection violates the two-cut condition.

## Graph

A vertex is a primitive positive-time terminal driver w, taken up
to rotation. Use its least cyclic rotation. Start with `1`. For
each 1 <= k <= K take all cycles of the [two-cut](two-cut.md)
partial product on an active word with k+1 cells driven by w.
Keep exactly those visiting every balanced active cut. A cycle of
length q for the whole-word product gives a directed edge to the
primitive terminal driver of its output. The edge records k, q, an
initial active rank and the ordinary phase shift that normalizes
the output word. The upper state period on this edge is

    lcm(lower state period, q times length of w).

An output with cyclic factor `010` has no outgoing edges. Indeed
the first zero starts and ends with active head one. The next one
sweeps the active row, giving head at least two by the Catalan
bound on its second cell. The next zero rejects. Include such
outputs as possible endpoints, omitting them from the queue.

Every path is realizable by choosing the indicated active word at
each step, joining and advancing the specified number of ordinary
sweeps. Conversely, rotate a compatible tower to put the current
driver at its normalized phase. The active word must be on one of
these product cycles and must pass the contact test. The next edge
is independent of the lower period and of any hidden choice of state
at that driver. Thus this graph counts attainable widths and periods
exactly. Different paths can still represent the same upper state.

## Certificate

Run the [C++17 generator](peak_gap_tower_graph.cpp),
[analysis](peak_gap_tower_graph.py) and
[tests](peak_gap_tower_graph_test.py) with

    g++ -O3 -std=c++17 peak_gap_tower_graph.cpp -o /tmp/tower-graph
    python3 peak_gap_tower_graph.py /tmp/tower-graph 11
    python3 -m unittest peak_gap_tower_graph_test

The generator ranks Catalan words lexicographically, starting at rank
zero. With t cells and u particles remaining the count is
\(C(t,u)=\sum_{j=0}^{\min(t-1,u)} C(t-1,j)\) and C(0,0)=1.
For each width through K+1 it builds the ordinary permutation, its
cycles with direct phase access, and a balanced-cut mask at each
rank. The active ranks starting with one are exactly the first
C(k,k) ranks. Removing this leading one preserves rank in the
smaller space.

Except for `1`, the normalized drivers begin with zero and end with
one. Test the product on those C(k,k) starts. Each run pair
\(0^a1^b\) takes one ordinary power on the smaller space and one
on the larger, followed by a check that the head is one. That last
check also applies at the final run, since a cycle must restart
the driver. For the singleton take all ordinary permutation cycles.
Each product is a partial injection, so a traversal marking visited
ranks cannot miss a cycle. On each cycle replay every individual
bit to test contacts and read out the upper terminal word. A resource
limit would raise an error. The stated run finishes with the queue
exhausted.

The graph for smaller K is obtained by restricting edges and
recomputing reachability. Here drivers exclude the stopped outputs,
edges include all possibilities, continuing counts edges with
non-stopped outputs, decorated counts reachable (driver, state
period) pairs at the retained vertices, and recurrent counts edges
on directed cycles. Width is the maximum over the whole tower and
period the maximum primitive state period.

| K | Drivers | Edges | Continuing | Decorated | Recurrent | Width | Period |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 1 | 1 | 1 | 0 | 1 | 0 | 2 | 2 |
| 2 | 3 | 5 | 2 | 3 | 0 | 5 | 5 |
| 3 | 3 | 7 | 3 | 3 | 0 | 5 | 6 |
| 4 | 4 | 12 | 4 | 4 | 0 | 9 | 26 |
| 5 | 14 | 44 | 20 | 14 | 0 | 17 | 48 |
| 6 | 16 | 59 | 26 | 16 | 0 | 17 | 78 |
| 7 | 28 | 108 | 42 | 28 | 0 | 22 | 128 |
| 8 | 63 | 277 | 103 | 63 | 0 | 27 | 525 |
| 9 | 86 | 410 | 136 | 86 | 0 | 36 | 700 |
| 10 | 245 | 1243 | 375 | 245 | 0 | 57 | 1760 |
| 11 | 932 | 4976 | 1480 | 934 | 4 | unbounded | 9760 |

Widths on the acyclic graphs follow by longest path with edge
weights k, adding one for the singleton. The decorated graph is
finite even with directed cycles, since periods divide the lcm of
the finitely many edge contributions. The tests independently replay
all 4976 reported edges with Python's ordinary Catalan enumeration
and uncompressed updates. They check exhaustiveness by literal
product orbits through K=6 and replay full ordinary states attaining
the width and period maxima.

For exact widths keep sets S(n) of attainable (normalized driver,
state period) pairs, now including stopped outputs. Start with
S(1) containing only (`1`,1). Apply each edge from S(n) to insert
in S(n+k). For K=11 the program verifies

    S(n+209) = S(n)      for n = 103, ..., 113.

This propagates forever since each layer depends only on the previous
eleven. Through width 323 every positive width is attained and no
set contains the same driver with two different periods. The last
shorter terminal period occurs at width 75. Period 9760 occurs
exactly at 94 and 95 in that check. Thus the finite tests suffice
for the assertions about all widths.

## Counting states

Write a step as (k, active rank, output phase advance). The first
recurrent component has driver `0^7 1^20`, reached at width 11 by
(10,2028,16). Its only internal edge is (11,58628,8).

The other has drivers

    H = 0^7 1^15 0^7 1^151
    J = 0^163 1^17.

Reach H at width 52 and primitive state period 180 by

    (11,585,33), (10,4516,34), (11,2229,22), (9,100,131), (10,2643,126).

The only internal edges are H to J via (8,671,19) and J to H via
either (11,10309,64) or (11,17387,59). All four recurrent edges
across the graph have q=1. Each complete lap at H adds 19 cells
and independently encodes one bit. Distinct bit choices give
different cycles. Project to the two consecutive levels at the
first differing return to H, normalize the H output phase and read
the driver at the preceding J level. Its relative advance 64 or 59
can be recovered since J is primitive of length 180. Further
extensions preserve both projections up to the same phase shift.

The check from H through 28 additional cells finds at least one path
of length in each residue modulo 19, measuring length by added
width. After any number of binary laps use the same chosen path
for a given residue. Projection still distinguishes the messages.
This gives the lower bound for all sufficiently large n.

For the upper bound there are only finitely many ways to traverse
the acyclic part and to enter and leave the two cyclic components.
In a fixed such choice, taking j complete laps at H contributes
at most \(2^j\) paths. Once j and the other fixed pieces are
specified, the number of complete laps at the period-27 vertex is
fixed by width if visited. Summing the geometric series to n/19
gives \(O(2^{n/19})\) paths, even allowing both components in one
path. A fixed edge can multiply the number of cycles over one
lower cycle by at most q by the two-cut return formula. All
recurrent edges have q=1, so the total multiplicative loss is
bounded independently of n. Each final cycle has at most 9760
states. This proves the matching upper bound.
