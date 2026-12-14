# Reading a trajectory split by arbitrary local states

A state history can have jumps in both directions and need not be a
walk on a line or a tree. Here is a way to read its separate lists of
visits. It uses contexts at logarithmically many scales. The visits do
not carry timestamps or elapsed times.

## 1. Streams available online

Take any path on labels 0 through m−1, padding to a power of two.
Give each visit any payload. A node at height k with index j contains
the labels v with floor(v/2^k)=j. The path in a node is the subsequence
of visits in that node, in time order. Remember the first label at
each nonempty node.

At each label v keep a visit list. For each internal node S containing
v also keep an exit list. After v has been seen in S, the next visit
in S to any label w appends w to the S exit list of v. In particular
there is one fewer exit than visits at the last label in S. Writing
an exit at its destination means we never have to predict the future.

At each visit to v, append its payload and the following fields to
its visit list, for all internal S containing v.

* The preceding label in S.
* The exit after the **previous** visit to v in S.
* In each direction between the two children of S, the ordered pair
  on the latest crossing completed strictly before this visit.

Use distinguished null symbols for missing values. If an exit has this
very visit as its destination, count it for the second field but
exclude it from the third. The second field simply duplicates the
exit list with a lag of one visit. In particular a grammar for the
visit list gives a grammar for each exit list by projection, dropping
the initial null and possibly appending one final letter.

## 2. Selecting a time prefix

Given the first labels and exit lists as concatenation grammars, one
can select prefixes through time T with cost

    poly(m, grammar size, log(T+2)) (1+log(T+2))^O(log(m+1)).

In fact the visit lists are not needed for this part. Always continue
a missing exit by a stay, even on a malformed proposal. This defines
a virtual path in each node. A leaf repeats its label. An internal
node starts with the child containing its first label, taking the
left child by default. It takes the next event of that child's virtual
path and looks up the next exit from the event's label in this node.
It switches children exactly when the exit belongs to the opposite
child. The exit names are verified separately. Only the child choices
matter here.

To select T events from the stable merge of the two child paths, give
the j-th event of child A the key

    2 (number of switches out of A on its first j−1 events)
        + [A is not the starting child].

These keys are nondecreasing within each child and have opposite
parities between children. Their merge implements exactly the
alternating runs above. It works even when one run is infinite.
Compute one key from the label counts in a prefix of one child,
summing counts of switches in the corresponding exit prefixes.
A grammar needs a subtotal at each rule and one descent for a prefix.

Binary search for the number l drawn from the left child. If key
l+1 there is below key T−l on the right, take more on the left.
Then recurse on both selected prefixes to recover all label counts.
There are O(1+log(T+2)) recursive calls per level and O(log m)
levels, giving the bound. Applying this procedure separately at each
node with one fewer event identifies the node's final label and
therefore the exact numbers of completed exits.

All choices through T use only completed exits in the prefix.
Indeed at any internal node the switch after its last selected
event has no bearing on the selected events. This applies inductively
to both children. Computations during binary search may read later
exits without making the result dependent on them.

The [reader](carry_return_stacks.py) and [tests](test_carry_return_stacks.py)
check prefix selection, including with all later exits removed, and
a periodic example of more than 2^79 events.

## 3. Checking the order without interleaving lists

For a path on arbitrary labels, the first label and lists of exits
determine a walk, but simply matching each kind of edge in order does
not verify claimed **incoming** labels. For instance, an arrival at v
from u can be falsely attributed to another predecessor w. Here the
internal nodes let us check all such claims within the selection
bound. The caller supplies the known first labels where needed.
Payloads are still unrestricted.

Select the prefix lengths from Section 2 and reject any shortage.
On a visit to v write a,b for the preceding and following labels in S,
using null at the endpoints. Get a directly from the annotation. Get
b from the delayed field of the next record at this same v. For the
last record take the remaining exit, or null if v ends the path in S.
Check that these b values, omitting only the final null at the last
label, are exactly the selected exit prefix. Check the initial null
delays. Thus b uses only consecutive records plus one final adjustment.

Work up the tree. A leaf has just one possible ordering. Let S have
children A and B whose ordered paths are already verified, including
the neighbor labels along each path. Check that the preceding label in
S is null just at the first event of the given initial label. Require
all labels to lie in the stated domains. Consider one child A.

1. For successive visits in A, with labels u,v, either b at u and
   a at v are v,u respectively, or both are in B. Call the latter
   a break. At the ends of A the exterior labels must be null or
   in B. These tests are made by filtering by ordered edge (u,v)
   in A, comparing the lists of break bits on the two ends of the
   edge. Each such edge has a known position in both lists by the
   child induction.
2. On A's path, start with both crossing markers null. At a visit
   to u, update one marker to (a,u) if a is in B and the other to
   (u,b) if b is in B. Require the result to be the markers just
   before the next A visit, using the same ordered child edges.
   An outgoing crossing has completed before the next A visit. A
   crossing back to A, if needed, completes at that next visit, so
   is excluded from its prior markers.
3. On the A side, for each fixed pair (u,v) from A to B, project
   the occurrences of u whose b is v onto the prior A-to-B marker.
   On the B side take the occurrences of v whose a is u, projecting
   onto the prior A-to-B marker there. Require equality. Do the
   same for B-to-A.

For the third test, the two ordered lists of crossings in one
direction have **the same sequence of pairs**. Indeed for each pair
the sequence of its predecessors agrees. This determines the last
pair by subtracting the predecessor multiplicities from the pair
multiplicities, unless both lists are empty. Read backwards from
there, using the next unused predecessor at the back of the current
pair's list. This determines both sequences identically.

To see sufficiency, break both child paths into runs at their
respective breaks. Each run has an incoming crossing except the
unique initial run and an outgoing crossing except the unique final
run. The two directions have matching numbers of departures and
arrivals. Consequently the runs alternate from the initial run
through the final one, exhausting both lists. The ordered pair tests
give exactly the required edges between runs. Empty children are
allowed. This proves the claimed predecessor and successor labels
throughout S, as well as both prior markers. By induction the
verified path has the prescribed visit lists in the right order.
It is the path selected by Section 2 because its controlled exits
make exactly the stated switches.

Every test uses projections on consecutive letters, with a final
auxiliary letter if needed. Project a grammar by combining the child
images with the output at their seam. The implementation groups the
images by channel, for example by the ordered crossing pair.
There are polynomially many channels and each projection takes
polynomial grammar work. Equality uses the [compressed string
operations](local-history.md). The last records and final exits
also determine the online recorder's state for continuation.

The tests cover altered predecessor, exit, delayed and crossing
records, continuation at every prefix and more than 190000 events
given by repeated blocks.
