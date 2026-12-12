# Linear sweep width for a space-bounded machine

**Theorem.** Fix a deterministic machine using S binary tape cells.
Assume its computation halts at the leftmost tape cell and leaves
an output in designated tape bits. One can recover that output
from a single ordinary Snaperz primitive period at width O(S).
The constructed word is Catalan of mass its width, with cap eight
and terminal occupancy always zero. The initial word and the
conversion parameters are computable in polynomial time in S.

This strengthens the [polynomial-space reduction](frontier-complexity.md).
In particular, primitive period comparison for specified balanced
inputs is complete for deterministic linear space under polynomial-time
reductions of linear output length. The same holds with the silence
and cap restrictions. This is a reduction for variable initial
states, outside the canonical packed-root component.

We use a reversible traversal of the machine's configuration tree.
The traversal tick is implemented by a bounded number of spatial
passes of local reversible gates. The [circuit simulation](frontier-circuit.md)
then costs linear width.

## 1. Ports on configurations

Use Q nonhalting states, numbered 0,...,Q-1, and one halting
state Q. A rule for state q and scanned bit x specifies the next
state, a bit to write, and a displacement in {-1,0,1}. A move
outside the S cells has no successor. This convention is irrelevant
on the given halting path.

Vertices are all (tape,head,state) configurations. Use an edge for
each valid successor arc, regarded as undirected for traversal.
At each vertex keep D=2Q+1 ports, numbered 0,...,D-1. The outgoing
arc uses port 0. For a transition from (q,x) the port at the other
endpoint is 1+2q+x. This identifies the predecessor uniquely, since
one can undo the displacement, check the written bit and destination
state, and restore x and q. An incoming port is unused when those
checks fail.

Let M pair the ports across each edge, fixing unused ports, and
let R rotate the ports at each vertex by one. Both are permutations.
Consider the weak component C of the starting configuration.
It is a tree with one halting root. Indeed endpoints of an edge
eventually reach the same sink if either does, so every vertex of
the component reaches that same halting configuration. Each other
vertex contributes one edge and the root none.

The permutation R M is a single cycle on all D|C| ports in this
component. With no pairings R has one cycle per vertex. Add the
edges of the tree in any order. Each new pairing composes the
permutation on the right with a transposition of ports in different
cycles, joining them. This proves the cycle claim, including the
extra unused ports.

## 2. A delay one can separate from the unknown component size

Choose an even c>=2 with

    c >= 1 + bit_length(D(Q+1)),        B=2^(cS).

Then D|C|<=D(Q+1)S·2^S < B, using S<=2^(S-1). The integer
output Z is read from the halting tape using a fixed mask,

    Z=sum_(i=0..S-1) mask_i · tape_i · 2^i.

Unselected cells may contain arbitrary workspace. Packed output
can be recovered by extracting the selected bits.

Adjoin a delay register d of (c+1)S bits, initially zero.
Perform the following tick.

1. If port 0 is at the leftmost cell in state Q, increment d
   on [0,BZ] cyclically, fixing values above BZ. Use the current
   tape to compute Z.
2. Apply M.
3. Apply R except that rotation at the leftmost cell is disabled
   when d is nonzero.

Each operation is reversible. On the given component the first
operation is enabled at just the halting root's outgoing port.
That port is unused, so M fixes it. While d is nonzero this whole
configuration waits, and the next rotation occurs when d returns
to zero. Every other port advances as in Section 1. Starting with
d=0 the primitive tick period is exactly

    T = D|C| + BZ.                                            (1)

The only extra visits have nonzero d. Taking the integer quotient
of T by B recovers the answer even though |C| is unknown.

## 3. A linear spatial circuit

The [machine compiler](frontier_rotor.py) assigns each tape cell
a symbol bit, a tag and a constant number of delay bits and
work bits. Tag 0 denotes no head. Tag 1+qD+p denotes state q
and port p. Only one head is present in the encoding of a
configuration.

**Port pairing.** For each source cell i and rule (q,x) with
destination cell j in range, perform the transposition between
the two patterns of this edge. Initially i has symbol x and
head (q,0). At the other endpoint i has the written symbol,
and the destination has the head with the next state and port
1+2q+x. For i distinct from j, the other tag in either pattern
is zero. The symbol at j in that case is left alone. All these
transpositions act on at most two neighboring cells. On any
single-head configuration at most one applies, and the resulting
configuration matches only the reverse of the same transposition.
Consequently doing them once each in spatial order implements M.

**Rotation.** At each cell and state q compose the swaps of
port 0 with ports 1,2,...,D-1 in that order. This gives R.
For cell zero use the additional control [d=0], computed
along the counter and uncomputed after the local rotation.

Every local transposition of bit patterns has a constant-size
NOT, controlled NOT and Toffoli implementation. Follow a path
from one pattern to the other, changing one differing bit at
a time. Apply the adjacent swaps along the path and then back
along all but its last edge. Each adjacent swap toggles the
changed bit conditioned on a fixed pattern of all other local
bits. A conjunction with complemented controls uses clean
temporaries that are cleared in reverse order. Thus these
operations are reversible even on unused encodings.

**Delay.** Lay out the bits of d in increasing significance,
one track of S bits at a time, reversing direction on alternate
tracks. The first c tracks end at the leftmost cell since c is
even. The high track aligns with the S tape bits. Consequently
each bit of the upper bound BZ is either a local tape bit or
zero, and consecutive delay bits are in the same or adjacent
cells.

The bounded increment and its inverse are Boolean circuits with a
constant number of spatial passes. In increasing order propagate
the following one-bit signals.

* The enable predicate from the leftmost tag.
* The carry for increment, or borrow for decrement, giving the
  candidate at each position.
* The comparison of the prefixes of d and BZ, with the most
  significant differing bit seen so far deciding the order.

In reverse order broadcast whether to update and whether to wrap.
For increment an enabled value at the bound wraps to zero. For
decrement an enabled zero wraps to the bound. Values above the
bound and all disabled values are unchanged. This computes each
new bit locally from the signals, the old bit and the candidate.

Use the [reversible copy and cleanup](frontier-complexity.md#2-a-small-reduction-from-counting-models)
on these Boolean formulas. Temp wires for each signal are placed
where it is computed. A propagated flag is copied through neighboring
cells. The forward circuit writes the next value into a clean
register and uncomputes its temporaries. The inverse formula
clears the original register, after which local swaps restore
the wire convention. Each direction costs a fixed number of
spatial sweeps and constant storage per cell. The [tests](test_frontier_rotor.py)
also exercise wrap, noninjective tape updates, both directions
of head motion and missing predecessor ports.

## 4. Width and threshold

For a fixed machine the number of logical wires and gates are
both O(S). Group wires in cell order. Each gate touches a bounded
neighborhood and the sequence of gate locations has total movement
O(S). Therefore the total backward movement of the B addresses
in [the circuit schedule](frontier-circuit.md#3-address-layout-and-gate-implementations)
is O(S) as well. This gives ordinary width N=O(S), with explicit
clock factor K so that the ordinary primitive period P satisfies

    P = K T,                   Z = floor(P/(K B)).

The factor K is computed from counts of the four instruction
types by `Circuit.clock()`. A literal initial ordinary word can
be produced in polynomial time by expanding the instruction list
and section code, then decoding.

A deterministic linear-space computation on a length-n input
has S=O(n) in this model. A fixed finite tape alphabet can be
encoded in fixed-length binary blocks. Additional tapes and the
input can be represented as a constant number of tracks with
head markers, using successive scans of the encoded tracks to
simulate each step. Boundary markers allow the machine to
return to the leftmost position on halting. For a decision
problem it suffices to write one designated acceptance bit at
a fixed tape position and select that bit in the mask. Thus
acceptance is equivalent to P>KB-1, and the reduction has
linear output length. The reverse space bound uses the unary
encoding of a mass-N word with N-1 separators and a period
counter of at most 2N+1 bits, as in the
[direct simulation](frontier-complexity.md#1-upper-bound).

In particular a uniform subexponential counting algorithm on
these arbitrary balanced inputs would yield subexponential time
for every deterministic linear-space language. This implication
does not by itself rule out such an algorithm.

## 5. Reproduction

```python
from frontier_rotor import Machine

# Both symbols cause a write of 1 and an immediate halt.
machine = Machine((((1, 1, 0), (1, 1, 0)),))
rotor = machine.compile(1)
clock = rotor.circuit.clock()
assert rotor.scale == 16
assert clock.width == 342051685623013
assert clock.counts(25).period == 11697365730128267699825
```

The example has a three-vertex tree, three ports per vertex,
and Z=1, giving 25 circuit ticks from (1). The period and width
calculations keep the ordinary program compressed. Run
`python -m unittest test_frontier_rotor test_frontier_circuit`.
