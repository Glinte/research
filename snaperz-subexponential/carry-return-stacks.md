# Reading a trajectory split by arbitrary local states

A state history can have jumps in both directions and need not be a
walk on a line or a tree. Here is a way to read its separate lists of
visits. It uses contexts at logarithmically many scales. The visits do
not carry timestamps or elapsed times.

## 1. Streams available online

Take any path on labels 0 through m−1, padding to a power of two
of at least two.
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

## 4. Counting the packed lap with a state machine at each site

Run the inverse sweep at times 1 through p−1 from the packed root,
omitting both copies of the root. Give each site any deterministic
machine with at most m states. On its first tick it uses a distinguished
initial predecessor. On each tick it sees

    pile x_i, right support s_(i+1), incoming flux f_(i−1),

where s_i is positive support and

    f_i = x_i (1−s_(i+1)) − s_i,    x_i' = x_i + f_(i−1) − f_i.

Take outside support and boundary flux zero. The machine chooses its
state from the previous state and these three fields. Use that state
as the label of the current event. The payload is the three fields
plus both neighboring labels on this tick and on the preceding tick.
Give missing labels their own null value. Store separate visit lists
with the annotations from Section 1. No exit lists enter the following
size parameter.

Let D be the largest of one and d/r over all positive r and all such
visit lists, with d the number of distinct length-r substrings in one
list. Assume computing the machines and their transitions costs
poly(n,m) bit operations. The [counter](carry_return_counter_stacks.py)
finds the packed period, midpoint bit and pulse count **from n alone**
in deterministic bit work

    poly(n,m,D) (n+1)^O(log(m+1)).

Thus one can use polynomially many states per site, or even
log(m+1)=o(n/log(n+1)), and still obtain subexponential work if
D is subexponential. This growth bound for the packed orbit is open.

### Synchronizing the sites

For each site verify the proposed prefixes from Section 3 through
the requested time. Check its first pile against the first inverse
sweep. Check the state transitions locally. Reject head n anywhere
and enforce both outside boundaries. For every directed step between
two labels at one site, compare

* on the source, the next pile computed by the inverse rule and the
  present neighbor labels,
* on the target, the pile and the preceding neighbor labels.

The verified order at that site identifies both ends of each such
step. The first preceding neighbor labels must be null.

Now take adjacent sites i and i+1. For each fixed pair of labels
project the records showing that pair on both sites. On the left emit
the preceding pair, right support and outgoing flux. On the right
emit the preceding pair, own support and incoming flux. Require
equality. The predecessor argument of Section 3 shows that the two
sites have **the same ordered list of pairs**, so the exchanged
messages match at every tick. Induction on time now gives the true
inverse trajectory and labels. These tests are necessary as well.
Hence a successful test through T implies success at every shorter
positive length.

### Discovery and cost

Give each visit and exit list an independent [copy predictor](local-history.md).
On a literal tick all the required letters can be computed immediately,
including the delayed fields. A new list starts by a literal. For a copy
trial append each predictor's offer to its existing history and verify
these cumulative prefixes. The known first labels suffice because no
previously unseen state has a proposed visit. A trial with agreement
on the first new tick can binary search for its longest valid prefix.
An upper bound is the smallest total number of offered and existing
visits at one site. Section 2 identifies every consumed prefix. The
last labels, last crossing markers and latest exits also restore the
recorder for the next literal without replay.

A maximal copy either exhausts some offered list or reaches a tick
where a predictor failed or a literal is needed. A literal on that tick
charges one such predictor, unless it is the first return. This is
the [unequal clock accounting](level-history.md). The largest substring
ratio on the exit lists is at most D+1 since each exit list projects
from one delayed field with at most one extra final letter. Thus the
number of rounds and the sizes of the raw visit and exit grammars are
polynomial in n,m,D, using log p=O(n). Each verification builds its
projections from the raw grammars. Projections are never used as
future copy sources. The only extra factor in the displayed bound is
the recursive selection in Section 2.

Stop at the first literal return to the root. The stored duration
plus one gives p. Counting positive terminal visits by sums on the
terminal visit grammars gives the [midpoint bit](counting-results.md)
modulo two for n>=2. For n=1 take zero. The physical answer is
(1+epsilon)p−n+1.

### Choices and checks

    from carry_return_counter_stacks import SiteStacks

    print(SiteStacks.piles(3).packed(16))
    print(SiteStacks.contexts(2).packed(11))

The first groups piles as 0,1,2,3 or more. The second keeps the last
two support bits. The [tests](test_carry_return_counter_stacks.py)
compare period and pulse counts, check continuation from unequal
prefixes, reject a passed return and corrupt each kind of message.
At n=16 the four pile labels give p=466 and 451 pulses, with only
one copied tick in this small example.

The one-state case includes the [ordinary site criterion](local-history.md).
Indeed all neighbor labels are then trivial except at the ends. The
right support can be adjoined by that criterion's local decoding.
The incoming flux is the next pile minus the current one plus the
outgoing flux, using the final root at the end. Thus all payloads
come from projections on consecutive letters. For larger alphabets
the neighbor labels are extra information and could substantially
increase the complexity. A counter can run several choices, including
the one-state case, in parallel until one finishes.

## 5. Splitting a link into two copies

It is possible to choose arbitrary site machines while keeping
separate grammars for adjacent sites. Give each edge i a deterministic
machine of at most m states on the shared message

    M_i = (s_(i+1), f_i).

Put a copy at each of its ends. At a physical site use the labels of
its own edge copies as the neighbors in Section 4. At each edge copy
use the same visit and exit encoding. Its payload is M_i and the
current and previous labels of its attached physical site.

    def link(old, edge, support, flux):
        return ((old + 1) * 2 + support - flux) % 4

    counter = SiteStacks.piles(3).ports(link)
    print(counter.packed(11))

Check consistency within each edge copy just like one physical site,
including the transition of its machine and continuity of the reported
physical label. Check the physical site against its own copies by the
same label pair projections as in Section 4. Across the two copies,
for each edge machine label compare the list of predecessor labels
and shared messages. This forces the same chronological label path and
hence the same message sequence. This proves correctness with the
same complexity bound as Section 4, using the largest ratio over both
types of visit lists. Each literal step can compute all labels from
the previous ones and the new physical row.

**Comparison.** Suppose each individual site occupancy history has a
grammar of size at most G. Then the new visit lists have grammars of
size at most

    poly(n,G) (m+1)^O(log(m+1)).

Indeed [the individual site decoder](local-history.md) adjoins right
support. A single site's grammar now supplies its pile and both incident
messages, since the incoming flux is the next pile minus the current one
plus the outgoing flux. This works even at the last tick by supplying the
final root. Thus it supplies the input to all three machines at this
site, without consulting the histories at other physical sites.

To emit one fixed label's visit list, track the state of each of the
three machines and just the ancestors of that label in the relevant
tree. At each ancestor store the most recent label, two crossing pairs
and the pending or completed exit from the chosen label. This is
O(log(m+1)) fields from alphabets of size O(m+1). The resulting
finite transducer is applied to a grammar by tabulating the output
and final state at each rule separately for each input state. At a
concatenation the first child's final state chooses the second child's
table entry. The outputs at each leaf have length at most one. This
proves the bound.

For log(m+1)=o(sqrt(n)) any such choices preserve a subexponential
ordinary site size bound. The converse is not known on packed laps.

## 6. Separate streams at different levels

The factor depending on log m in the grammar comparison of Section 5
can be removed. At a visit to v write a different record for each
internal ancestor at level k. Keep these fields only.

* The predecessor and delayed exit at levels k and k−1, ignoring
  level zero.
* Both prior crossing pairs at level k.
* The payload at the top level only.

    counter = SiteStacks.piles(7).ports(link).windows()

Here the label range is 0 through 7 and link can be the example from
Section 5. There are three lists for visits to each label, all on the
same clock. Selection is unchanged. Check equality of the duplicated
fields on each pair of successive levels by projection. All checks
at the merge in Section 3 now read just level k. The flag for a first
visit to v can be read from its null delayed exit at level k, since
this field is independently verified against the exits. Only the top
lists are used for the site and edge machine tests. This proves the
same construction and counting bound as before, now with D taken
over these smaller records. Each new list projects from one of the
original lists, so D cannot increase.

For two copies of each edge machine, **a size G grammar at each
ordinary site gives size poly(n,m,G) grammars for all these lists**.
The transducer proving Section 5 now keeps only two levels at once.
This applies throughout the permitted range log(m+1)=o(n/log(n+1)).
No comparison of the joint histories of neighboring site machines is
needed. The tests include altered fields in a lower level.

## 7. A separation for abstract paths

Consider any q>=4 and three pairwise coprime numbers

    r_0=q,    r_1=q+1,    r_2=2q+1,    Q=r_0 r_1 r_2.

At each round j=1,...,Q visit 0,1,2 in order, repeating label i
once extra if r_i divides j. The payload is the label. With three
separate states every annotated visit list of Section 1 has substring
ratio O(1). Even the lists with all levels together have this bound.
With **any** assignment of these three symbols to two states, keeping
the original payload, some list has ratio Omega(q).

Indeed, at every internal node the same ordered set of labels is
present in every round. Repetitions add no crossings. After two
initial rounds, all annotations at i depend only on whether this is
the first or second visit to i in the round. In particular the
delayed exit at a first visit is from the final visit of i in the
previous round. So the list has a bounded initial part and thereafter
a constant letter with one extra letter every r_i rounds. A factor
of length b either avoids the extra letter or starts within b visits
of one. Periodicity bounds its possibilities by O(b), also counting
the initial part.

For two states choose a,b assigned the same state. At the start of
each of the first r_a r_b rounds read 6(2q+2) letters of that state's
list. There is room because at least two labels occur per round and
Q>=q r_a r_b. The payload identifies the beginnings of rounds by
the fixed order of the retained labels. In particular the first
2q+1 rounds show both residues modulo r_a and r_b. Thus all these
factors differ, giving the asserted lower bound.

This is an exponential separation in log Q for general paths. The
example concerns fixed assignments from individual symbols to states,
and does not assert such a separation on a Snaperz orbit.
