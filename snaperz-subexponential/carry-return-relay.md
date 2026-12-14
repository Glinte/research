# Discovering local choices of Fredkin windows

At each place one can change the width of a
[colored pattern window](carry-return-colors.md) or pass a pair of its
incoming bits on to a later gate. There is a deterministic counter
polynomial in \(n\) and the best local history bound over compatible
layouts. The number of layouts can be exponential. The counter needs
neither a favorable layout nor the history bound as input.

## Two gates with known outputs

Consider three successive width-three windows starting at \(j\). The
five tape bits there, just before the first gate, are \(a,b,c,d,e\).
When \(a=0\) the first two gates finalize \(0,b\). The third window
has bits
\[
           (u,v,e) = \begin{cases}
           (c,d,e)& b=0,\\
           (d,c,e)& b=1.
           \end{cases}
\]
Choose when to use this observation according to the incoming pair
and the prefix mass \(x\) strictly before gate \(j\). A qualifying
window can be recognized by its own key. The stack length and unseen
suffix length give the unseen mass, and subtracting the masses of
that suffix and the window from \(n\) gives \(x\).

On a qualifying tick, suppress the first two keys and attach a flag
carrying \(b\) to the third. Otherwise expose three ordinary keys with
no flag. A flagged key specifies all three original keys. If the
third stack is \(S\), prepend \(e\) for the second stack and \(d\)
for the first one using the [stack update](carry-return-colors.md#a-suffix-invariant).
The original patterns are \(0bc\), \(bcd\) and \(uve\).

Every virtual ordinary indicator is a sum of a bounded number of
exposed binary indicators. For the third window there are at most
three flag choices. For either earlier window there is at most one
direct indicator, at most four choices of omitted bits and a bounded
number of stack preimages under at most two pushes or pops. In
particular no grammar for the virtual sum is constructed.

Run the ordinary projection tests on these sums by substitution. They
are nonnegative integers. The [variable-width proof](carry-return-colors.md#varying-the-width-by-site)
therefore gives exactly one true virtual key per window. If the first
key qualifies, no direct indicator can supply it. The receiver has
to bear the flag prescribed by this key, and its own ordinary key is
forced. Conversely a flag would emit a qualifying first key, so none
can occur when the first key does not qualify. This proves uniqueness
of the exposed records, including the case of simultaneous attempts
to change several flags. The true sweep satisfies the tests. Prefix
matching and midpoint lookup work via the same reconstruction.

## Layouts

A tile is one ordinary window at position \(j\) of width at least
three, or three consecutive width-three windows with a common choice
of forwarding rule. For the latter the [implementation](carry_return_relay.py)
allows any of the following.

| Mode | Qualifying condition |
|---|---|
| 00 | \(a=b=0\) |
| 01 | \(a=0,b=1\) |
| both | \(a=0\) |
| wall | \(a=0,b=1,\ 2x-j=1\) |

Concatenate tiles starting at zero. Adjacent window widths differ
by at most one, and the last window ends at tape length \(2n\).
As in the variable-width construction the remaining gates after the
last window starts are evaluated inside it. The palette and its rule
are fixed for all tiles.

Write \(S_f\) for the number of exposed keys on one lap at tile \(f\)
and \(Z_f\) for its largest ratio of distinct length-\(k\) factors
to \(k\), over its individual indicators and all \(k\). The parameter
is
\[
           K=\min_{\text{layouts }P}\ \max_{f\in P}
                          \{1,S_f,\lceil Z_f\rceil\}.
\]
Each of these individual quantities depends only on the indicated
tile. In particular a neighboring width can change the projections
used for verification without changing the letters of any of its
histories. This independence permits the following search.

## Eliminating local choices

Use a doubling budget \(B\), keeping a set of excluded tiles within
each budget. Choose any compatible layout avoiding them. A backwards
table indexed by start and width suffices. For each tile check whether
it ends at the boundary or can be followed by a feasible width differing
by at most one. If there is no layout, double \(B\) and clear the set.
Otherwise start a compressed count at the packed root with the chosen
layout. Stop the attempt if any tile has more than \(B\) observed keys
or any of its predictors has more than \(B\) phrase anchors. Exclude
this tile and repeat. If the attempt finds the return, use its answer.

For fixed alphabet size and polynomial-cost color evaluation this
costs \(\operatorname{poly}(n,K)\) bit work. Indeed there are \(O(n^2)\)
tiles and every unsuccessful attempt eliminates a fresh one. An
attempt within budget has \(O(nB)\) histories and the
[predictor analysis](local-history.md) bounds the number of copy
requests, truncations and literals polynomially in \(n,B\). The
[linear tests](carry-return-linear.md) still use boundedly many
terms, so the cost of each round is polynomial too. Even the tick
that first exceeds a budget adds at most one new key per window.
No attempt runs beyond four periods by the
[usual termination argument](carry-return-patterns.md#discovery-and-termination).

For a minimizing layout, every tile has at most \(K\) keys. Its own
words have factor ratio at most \(K+1\) on any attempted prefix.
The anchor bound is polynomial in \(n,K\) regardless of its partners
in the layout or the points where other predictors truncated offers.
At a budget polynomial in \(n,K\) none of these tiles can be excluded.
There is then always at least one feasible layout until the count
succeeds. The same elimination proof works with any polynomially
enumerable family of choices with local bounds of this type and a
polynomial feasibility test after deletions.

~~~python
from carry_return_relay import Relay

counter = Relay(initial_budget=1)
print(counter.packed(7))
print(counter.attempts, counter.doublings, counter.tiles)
~~~

The [tests](test_carry_return_relay.py) check every projected key on
small Catalan inputs, compare feasibility to exhaustive layout searches,
corrupt flags, and compare the adaptive counts with literal sweeps.
