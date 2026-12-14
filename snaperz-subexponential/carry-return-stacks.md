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
