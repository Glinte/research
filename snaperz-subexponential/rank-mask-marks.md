# Two shifted drops supply the marks on one collision mask

Work in inverse time on a Catalan cycle of width n.
Number the sites from zero. Write \(A_j\) for the
**plain** collision mask of the edge entering j and
\(D_j(t)=A_j(t)(1-A_j(t+1))\) for its run ends.
Use exterior zero masks and cyclic indices. An occupied
episode at a receiving site ends exactly on a D tick.
Use the [two marks](rank-wait-positive.md) on the first
tick t of each run of \(A_j\).

* P records a positive wait before the first hit.
* Q records a visible episode of duration greater than one.

**Drop identities.** At every such tick
\[
 \begin{split}
        P &= [j>1]\,(1-A_j(t-2))(1-D_{j-2}(t-2)),\\
        Q &= A_j(t+1)\lor D_{j+1}(t-1).                   \tag{1}
 \end{split}
\]
The left observation skips an edge. In particular P
requires neither the intervening collision mask nor
a search through a long gap. The right drop is needed
only at a single-hit run with P one. At any length
of run it also records a visible episode if present.

## Why the two drops work

Use the [inverse rule](local-history.md#1-enough-local-information).
At a positive pile x with left and right supports L and U
the new value is \(1-L+xU\). At an empty site it is the
excess over one of the preceding pile, floored at zero.
A positive left neighbor persists as long as the center
is occupied and into its first empty tick.

At site one P vanishes because the head never empties.
At \(j>1\) call \(j-1\) the sender. A positive wait means
the sender is empty at \(t-1\). In this case \(A_j(t-2)\)
must vanish by persistence. The sender's birth at t needs
a pile of at least two at \(j-2\) on tick \(t-1\), so
that site cannot have dropped at \(t-2\).

Now suppose the wait is zero and \(A_j(t-2)=0\).
The site j is empty at \(t-1\) and must have been empty
at \(t-2\) as well, since a drop requires a hit. For
its birth at t the sender has at least two at \(t-1\).
Any positive sender at \(t-2\) would have faced an empty
right neighbor and reset to at most one. Thus this sender
pile was just born, with site \(j-2\) positive at \(t-2\).
As the sender still has to be positive at t, its left
neighbor is empty at \(t-1\). This forces the drop two
sites left. This proves P even when the initial gap is
long enough for the [short-gap rule](rank-flux-sole.md#a-short-gap-rule)
to leave it undecided.

If \(A_j(t+1)=1\) the hit continues and Q is one.
Otherwise the episode at j drops at t. In case its right
neighbor drops one tick earlier, j was occupied then
and the episode is visible and long. Conversely in a
visible episode of positive wait ending at t, the right
neighbor cannot be empty at \(t-1\). Such a discharge
before the last must send positively and would prevent
the drop at t. Indeed a unit pile discharging before the
last hit would keep discharging silently. Tracing back
the unit pile through the wait then gives an invisible
episode. Thus the right neighbor drops at \(t-1\).

## A projection for the right mark alone

The Q bit can also be kept at the **last** hit, since
a run of hits has length at most n. With this choice
the full binary word with ones at the ends carrying Q
is a projection of \(A_{j+1}\) alone. Join its runs
across single zeros. Every group ends just one tick
before the corresponding Q drop, by the
[group rule](rank-flux-erasure.md#keep-the-visible-episodes-first).
These ends are detectable by a hit followed by two
zeros. Thus by (1) the two short observations on raw
masks suffice for single-episode decisions, while a
whole projected Q word can be obtained even without
marking the central runs.

## Checks

The [checker](rank-mask-marks.py) compares both formulas
with the actual piles and intervening supports. It checks
33,098 first hits on all 825 cycles in widths 2 through
10. On the packed laps below it uses the short-gap rule
first. The left column counts gaps of length at least six.
The right column counts single hits with positive wait.
The columns can overlap.

| Width | First hits | Left queries | Left drops | Right queries | Right drops |
|---:|---:|---:|---:|---:|---:|
| 25 | 11,987 | 2,114 | 713 | 935 | 402 |
| 29 | 38,050 | 7,564 | 2,589 | 3,631 | 1,734 |
| 31 | 439,817 | 77,487 | 28,947 | 61,638 | 30,022 |
| 35 | 875,746 | 151,841 | 59,544 | 118,842 | 55,157 |
| 37 | 1,766,735 | 290,336 | 107,865 | 250,578 | 114,394 |

    python3 rank-mask-marks.py 25 29 31 35 37

The identities do not by themselves bound how the
separate projected words combine in time.
