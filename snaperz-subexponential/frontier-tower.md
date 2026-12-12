# Counting by temporary completions of physical prefixes

A shorter ordinary trajectory can sometimes retain a literal
prefix of sites of a longer one at every phase. This gives
a test on the supplied state alone. No chain of prefixes or
intermediate words needs to be specified.

Fix positive integers \(K,B\) and nonnegative integers \(C,R\).
Starting with the empty prefix, at each step retain \(k>0\)
additional sites and append \(c\) temporary sites, where
\[
                  k+c\le K,\qquad c\le C.
\]
Discard the previous temporary sites. Require that the new word
be Catalan and that its orbit agree at the previously retained
sites at all times. The final step retains the entire input
and uses \(c=0\). For all other steps impose a compression
bound at the new cut, defined below.

**Theorem.** [The algorithm](frontier_tower.py) recognizes
exactly the inputs admitting such a chain in
\(4^{O(K)}\operatorname{poly}(n,B,R)\) bit operations.
On success it gives the primitive period, the primitive
terminal period, erodibility, and a representation answering
two queries within the same bound times a polynomial in
the bit length of the requested time.

* `at(t)` gives the complete state after \(t\) inverse sweeps,
  allowing negative \(t\).
* `visits(t)` counts terminal ones at times \(0,\ldots,t-1\)
  in inverse time.

In particular, choosing \(K=o(n)\) and
\(B,R\le\exp(o(n))\) gives a subexponential exact counter
on the recognized class. Finding such bounds for the packed
root would require an additional theorem.

## Signals and the compression bound

Use the [inverse-time replacement rule](frontier-divider.md).
With occupancies \(a,b\) at the cut, the signal is a wildcard
if \(a=0\), minus one if \(a,b>0\), and \(a-1\) otherwise.
Use virtual \(b=0\) if the temporary suffix is empty.
A wildcard allows any first occupancy of the replacement row,
minus one requires a positive occupancy, and any nonnegative
signal requires zero. In particular zero differs from the
wildcard. At the empty prefix use only wildcards.

This signal can be recovered solely from the retained sites.
The signed flux equals the drop of retained mass in one
inverse sweep. The current last retained site determines
whether zero flux is a wildcard. Thus all replacements that
preserve the retained trajectory must obey the same signal.
Conversely obeying it preserves the entire retained trajectory
by the local update rule. The new row \(y\) updates by
\[
                 y\longmapsto I y+f e_0,
\]
where \(I\) is the isolated inverse sweep and \(f\) is the
prescribed flux, zero for a wildcard. Each fixed symbol acts
as a partial injection.

The compression condition is that **one primitive lap of the
signal from the current phase** split into at most \(R+1\)
pieces, each a prefix of a periodic word of period at most
\(B\). The final terminal word has no partition requirement.

## Following a replacement

For a departing prefix of width \(m\), let \(P\) denote the
period of its **retained sites**, and \(d\) the primitive period
of its signal. Then \(d\mid P\). Both start at one. Fix the new
row of width \(s=k+c\), loading the next \(k\) input sites
and then the chosen temporary cap. Simulate it for whole
laps of the signal, rejecting on any undefined update.

The total flux on one lap vanishes, since repeating the lap
\(P/d\) times gives zero. At each lap boundary the row has
the same initial deficit \(h=s-\sum y\). As a suffix of a
Catalan word, its own suffix masses are bounded by their
lengths. Hence \(y+h e_0\) is Catalan of width \(s\). The
row returns or fails within \(\operatorname{Catalan}(s)\)
laps by partial injectivity. Write \(q\) for the first
positive returning lap on success.

Record the \(k\) new retained sites as a tuple before each
step. The resulting trace has length \(dq\). Simultaneously
record the next signal, using terminal occupancy in the
final step. For each new cut mark whether the suffix to
its right ever has mass equal to its length. This detects
all its contacts because the local row repeats. All retained
contacts persist through later steps, as they are determined
by the corresponding physical prefixes. Thus the union test
over the chain decides [erodibility](periodic-contact-transfer.md).

If \(l\) is the primitive length of the tuple trace, the
new retained period is
\[
              P'=\operatorname{lcm}(P,l),\qquad l\mid dq.
\]
Indeed a return of the retained trajectory must preserve
each of its two parts. At the final step the retained
trajectory is the full ordinary orbit, for which a repeated
state is equivalent to a return of the trajectory.
Temporary sites can carry extra phases. Keeping only \(l\)
here avoids counting any such phases that are discarded.
The new signal period divides both \(P'\) and \(dq\).

## Compressed evaluation

A piece of period \(b\le B\) acts by repeating a partial
injection. Simulate until failure, the end of the piece, or
a return of the starting row at a multiple of \(b\). At most
\(b\operatorname{Catalan}(s+1)\) ticks are needed, since
\((h+1,y)\) is Catalan even with varying deficit \(h\).
This gives one periodic piece each of the tuple trace and
signal, the full contact mask, and the final row by modular
indexing. There are at most \(q(R+1)\) pieces of each kind.

The word operations of [the compatible tower
algorithm](peak_gap_tower.py) work on arbitrary finite
alphabets. For a candidate period compare the compressed
word with its cyclic shift. Each overlap of pieces needs
at most the product of their local periods in comparisons.
Prime divisors of \(dq\) are available by retaining those
of all previous factors \(q\) and trial dividing the new
factor. Test repeated prime deletions to minimize the word.
For a proper outgoing signal, greedily take the longest
prefix of period at most \(B\), using the same comparison
without wraparound for each lag. This minimizes piece count
since deleting a prefix of a periodic piece leaves a periodic
piece. Reject if the compression bound fails.

All word lengths have polynomial bit size. For example
\(P'\mid Pq\) and each step uses
\(q\le 4^K\). The saved tuple traces give random access
by independent modular indexing and concatenation. Counting
terminal ones in repeated pieces uses quotient and remainder.

## Finding a chain

At retained width \(j\), the cap must have deficit
\(h=\sum_{i<j} x_i-j\), in zero-based notation. Enumerate
all caps of each permitted length \(c\) by deleting the
first entry from Catalan words of width \(c+1\) starting
with \(h+1\). Try them from every reachable previous width
\(m<j\) and cap with \(j-m+c\le K\). Save one successful
path per pair of width and cap. This pruning is exact
because that pair fixes the entire temporary word and
therefore its ordinary orbit and future extension tests.
There are \(n4^{O(K)}\) pairs, and each extension test
has the asserted cost.

## Eight-site rows suffice for the base-four family

[The divider](frontier-divider.md) visibly has \(K=14,C=2\).
In fact take \(K=8,C=2\). Split the ten retained seed sites
after four and the twelve retained sites of each digit after
six. For each of these extra cuts the temporary cap at a slot
boundary is \((0,0)\) for the seed and even digits, and
\((1,1)\) for odd digits, including all three phases of one.
Across all eleven slot transitions, retaining just the first
part and this cap preserves those sites at every tick and
produces the indicated next cap. This finite identity gives
the extra intermediate trajectories, using the same slot
offsets as before. In the last step retain the final two
actual sites as well. This statement concerns row sizes.
The signal partition bound still has to be chosen separately.

Run `python -m unittest test_frontier_tower` for the eleven
checks, comparison against direct matching of periodic
prefix trajectories through width six, a case requiring
a second temporary site under the given bounds, and a
divider jump at a 121-digit time.
