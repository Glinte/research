# Repeated endpoint pairs give a linear period bound

In the [binary delay equation](rank-section-endpoints.md) give
just two bits per section, indicating a long first gap and a
long last gap. Leave the counts and all interior gaps unspecified.
Let s be the delay in gaps, with \(s\ge2\).

**Theorem.** If the pairs repeat a block of length p for at
least \(s+1\) full copies, the gap word has a unique infinite
continuation with that drive. It is periodic from the start
with least period in whole blocks **at most s**. This order of
growth is attained. Given the first s Z bits, a grammar of G
rules specifying one block suffices to find the period, or to
reject infinite repetition, in polynomial time in s and G.
A finite nonrepeating grammar also allows verification and
random access to individual sections.

This complements the [count-driven bound](rank-section-lift.md).
The two inputs give different information. Both results concern
the marker equation on a stretch, with no bound assumed on the
size of a description of the actual packed drive.

## A circular queue measured in units of weight

As usual remove Z and append Y at each gap. A long bit x in
this queue is now coded as the word
\(1\,0^{h+dx-1}\), with \(x=0\) for short and \(x=1\)
for long. There are exactly s ones. For prescribed first and
last weights A and B one section has three operations.

1. Require a code of length \(h+d\) at the head. Remove it
   and append a code of length A.
2. Rotate left by \(438-A-B\) **cells**. Require that the new
   head is a one.
3. Require a code of length B at the head. Remove it and
   append a code of length \(h+d\).

To require an exact length also check the next one, which
exists because \(s\ge2\). The rotation may go around the
circle several times. A one at the end of the rotation
certifies that the interior has consumed whole gaps of
exactly the required total weight. Interior bits are copied
unchanged. This proves equivalence to the delay equation
and gives uniqueness. Reversing the original gap queue
and interchanging A with B gives the inverse on valid
transitions, since reversing gaps exchanges Z with Y.

The queue weight stays in \([hs,(h+d)s]\). Its net change
in a section is \(A-B\). Thus after \(s+1\) valid copies
of a block its change per block must be zero.

## Surviving cells

Write W for the initial weight and suppose the block has
zero drift. The block acts on W positions, subject to tests
of specified cell values. Each output cell is a constant or
a copy of one input cell. No input is copied twice and
the copied cells keep their cyclic order. These facts hold
for each operation, hence for a whole block.

Draw an arrow from each copied input position to its output
position. We obtain cycles on a set C and disjoint directed
paths on its complement, allowing isolated vertices as paths.
Let t be the largest number of vertices of a path. There is
at least one such vertex since the initial code is removed.
After t blocks all cells outside C are independent of their
initial values and fixed under further applications of this
same formal action. On C the action is a rotation of the
cyclically ordered set, since it is an order-preserving
bijection.

Here the number of **gaps** bounds both the transient and the
rotation. Given \(s+1\) valid blocks, a cell with no outgoing
arrow is lost on the first block, its predecessor on the
second, and so forth. Distinct loss times up to \(s+1\)
must belong to distinct initial gaps. Indeed a surviving
code always stays whole until it is removed, by the tests
on the rotations. A longest path would give \(s+1\) distinct
loss times if \(t>s\), which is impossible. Thus \(t\le s\)
and at least t initial gaps are lost by then.

If C is empty, the queues at t and \(t+1\) agree. Otherwise
C is a proper subset. Choose a cell of C with cyclic predecessor
outside C. At **every** block boundary followed by t valid
blocks, C is exactly the union of the intact codes surviving
these t blocks. Our chosen cell must therefore be a one at
all times \(0,\ldots,s+1-t\) in block units. Originally C
contains at most \(s-t\) ones. Following the predecessors
of the chosen cell under the rotation shows that its orbit
has length at most \(s-t\), or it would require more such
ones. All orbits of a rotation have this same length r.
Thus the queues at t and \(t+r\) agree.

In either case cancel the first t transitions using injectivity.
The initial queue has now returned within s blocks. Determinism
proves infinite continuation, including agreement with any
further partial block. The least queue period equals the least
period of the gap word in whole blocks since the future gaps
and their boundaries determine the queue.

For tightness in order take \(h=4,d=2\) and both endpoints
long. Form a circular list of k sections, \(k-1\) consisting
of 73 sixes and one consisting of 70 sixes, three fours and
a final six. Set \(s=73k+1\). Z and Y agree and repeat the
entire list. The least section period is k.

## Verification on a grammar

Use a terminal \(2a+b\) for long indicators a and b, or a
concatenation of two earlier rules. The last rule gives the
word. Add sizes and net weight changes upwards. Then pass
the initial weight down, collecting at each rule the set of
weights at its occurrences. Reject a weight outside the
allowed interval. There are \(O(s)\) weights per rule.

For each needed pair of rule and weight compute the list of
cell sources or constants, plus a table of required input
bits. A terminal uses the three operations above. Composition
substitutes the left output into both the right output and
its tests, rejecting contradictory requirements. This costs
\(O(Gs^2)\) small-index operations in total, apart from the
arithmetic on sizes and shifts of \(O(G)\) bits. Applying the
root to the supplied queue verifies the word. For a section
query descend the grammar, applying the left map when moving
right. For a repeated block check zero drift and try at most
s copies of the root map to find the least positive return.
An earlier return already certifies compatibility.

The [implementation](rank_section_tape.py) and
[tests](test_rank_section_tape.py) check all queues through
delay seven for one and two sections, both branching examples
with \(2^{140}\) copies, invalid extensions and the linear
lower bound above.

    python3 -m pytest -q test_rank_section_tape.py
