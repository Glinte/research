# Iterated reversible circuits in the ordinary sweep

**Theorem.** Let F be a reversible Boolean circuit on n>=1 bits with
g gates drawn from NOT, controlled NOT and Toffoli. Given the circuit
and an input v, there is an explicit ordinary Snaperz state with

* width N=O(n(g+1)), mass N and every prefix at least its length,
* maximum occupancy eight or less and terminal occupancy zero at
  every sweep,
* primitive period K times the primitive period of v under F.

The scale K depends only on the circuit. The [compiler](frontier_circuit.py)
computes K and the initial section code in polynomial time. For fixed local circuits repeated along a
one-dimensional array the width is O(n), including a bounded
number of left-to-right or right-to-left layers.
At the exact ordinary time K the new state is the encoding of F(v).
In particular this is a simulation under indefinite iteration.
The construction is within the silent balanced shell. The packed
root belongs to a different component.

We use the [bounded counter scanner](frontier-counter.md), a
one-bit tape and a two-bit register. A relative shift between
register and tape positions lets the same instruction act at a
prescribed time on selected pairs of bits.

## 1. Four finite instructions

Index the register by bits (a,b), using these physical shapes from
the counter proof.

| a | b | Shape |
| --- | --- | --- |
| 0 | 0 | 20401 |
| 1 | 0 | 31021 |
| 0 | 1 | 1400011 |
| 1 | 1 | 240001 |

The queue will contain instructions with one mutable bit x each.
Read the instruction at the front and append it at the end with
its output bit. For each of two lanes A,B we have an ordinary
exchange and a controlled exchange, denoted below by A*,B*.
The three outputs are the new register and the appended bit.

| Instruction | Output (a',b',x') |
| --- | --- |
| A | x,b,a |
| B | a,x,b |
| A* | x XOR (a AND b),b,a |
| B* | a,x XOR (a AND b),b |

Here is the complete [finite certificate](frontier_register.py).
Use the same spacing 213 and 643+a price per letter a as in
[the counter](frontier-counter.md#3-implement-a-symbol-with-ordinary-sweeps).
A list like [p,q,r] in the following table denotes the word
0^p 1 0^q 1 0^r, with a single letter 1 between consecutive
runs. For each instruction take its left word, then

    (1+x) 0^d (2-x),

then its right word.

| Instruction | Left | d | Right |
| --- | --- | --- | --- |
| A | [0] | 1347892 | [50945,50945] |
| B | [68924,44333,57769] | 1347892 | [34205,25315,27428,48589] |
| A* | [59744,625,38410,302200] | 65949970 | [24006,5727,5727,1407] |
| B* | [25334,6133,44290,302200] | 65949970 | [62601,1053111,1010815,40002] |

The instruction length and mass are independent of its bit.
Append a marker of 71145000 zeros after the instruction list.
Scanning the marker restores every register shape.

For each of 32 choices of instruction and (a,b,x), the finite
check initializes the indicated register shape. It processes each
positive letter u and intervening zero run j by

    y = A_s^642 J^u(0 || Z),        emit y_0,     Z = A_s(y[1:]),
    Z = A_s^(643 j) Z,              emit j zeros.

Here A_s is the ordinary sweep and J adds one to the first
occupancy then sweeps. The code checks the full emitted word
against the instruction with x' and the final shape against the
output register. The check pads controller shapes to their own
mass, checking the Catalan inequalities at the boundaries of
runs, and verifies all intermediate masses and the return for
each power on at most nine sites. This proves the instruction
table by the same finite local calculation as in the counter
proof. For the marker one checks just four more powers.
The longest zero run is unique on the circular tape, since
even the sums of the final and initial zero runs of adjacent
instructions are smaller than the marker.

## 2. Two streams and a clock

Take two arrays A and B of length L. At the start the register
holds A_0,B_0 and the tape has L-1 instructions of each lane,
in some interleaving. The A instructions carry A_1 through
A_(L-1) in order, and the B instructions likewise. One pass
is a full traversal of these instructions and the marker.

Index passes r from zero. Suppose an instruction has p previous
A instructions and q previous B instructions within its pass.
Immediately before it, the two register bits are the current

    A_(p-r), B_(q-r)                    (indices modulo L).

For an A instruction the bit read from the tape is A_(p-r+1).
The ordinary exchange advances the register one position on A.
The controlled version first performs

    A_(p-r+1) XOR= A_(p-r) AND B_(q-r).

The B version instead targets B_(q-r+1). The old register bit
is appended in the same lane. These statements follow by induction
within a pass. At its end both registers have advanced L-1 places,
giving the -1 shift for the next pass. The ordered tape bits of
each lane again follow its register position. Thus after L passes
the position convention is restored.

We can program a list of controlled exchanges with desired
address pairs (u_i,v_i), where 0<=u_i<=2 and 0<=v_i<=8n-4.
For h such exchanges, set r_0=v_0=0, then choose

    r_i = r_(i-1)+4+max(0,v_(i-1)-v_i),        1<=i<=h,
    L = r_h+8n+8.

For exchange i choose the site with previous lane counts

    p=r_i+u_i,       q=r_i+v_i.

Both counts increase strictly, with sufficient room before the
end. Fill all intervening and remaining positions by ordinary
exchanges to give exactly L-1 of each lane. At pass r_i the site
reads A_(u_i),B_(v_i) as desired. Over L passes it sees each aligned
pair (A_j,B_k) with j-k=u_i-v_i modulo L exactly once. The next
section arranges that only the desired pair and at most one
neighbor can have an effect.

## 3. Address layout and gate implementations

Use A=(1,a,b,0,...) where a,b are temporary bits initially zero.
At B positions starting at t_i=8i for i=0,...,n-1 put

    (1,x_i,0,0,1,0,0,0).

All remaining positions are zero. Thus B consists of four-site
groups, alternating data groups and dummy groups. Potentially
active alignments for the group starting at t have differences in
[-t-1,2-t]. These intervals are disjoint even modulo L. Thus each programmed
difference selects just one B group. Within the group, the
following table accounts for all possible effects. A row is
used only under the indicated conditions.

| Instruction and pair | Effect | Condition |
| --- | --- | --- |
| A* at (0,t_i+1) | a XOR= x_i | |
| A* at (1,t_i+1) | b XOR= a AND x_i, then a XOR= 1 | |
| A* at (0,t_i+4) | a XOR= 1 | |
| B* at (0,t_i) | x_i XOR= 1 | a=b=0 |
| B* at (1,t_i) | x_i XOR= a | b=0 |
| B* at (2,t_i) | x_i XOR= b | |

For example, difference -t_i in the second row has two alignments.
At its designated pass the register holds A_1,B_(t_i+1), giving
the intended update of b. One pass later the register holds
A_0,B_(t_i), flipping a. The third row is an unconditional
correction at the dummy group immediately following data group i.
For the fourth and fifth rows
the other possible alignment would update B_(t_i+2), but the
relevant A bit is zero by the stated condition. The remaining
rows have just one active alignment. No action targets A_0.
The possible extra alignments are within one pass of the chosen
time, with the schedule keeping these windows separated.
In particular no operation writes outside the specified layout.

This gives a direct translation of each Boolean gate, with a=b=0
on entry and exit.

* NOT on k uses the fourth row.
* Controlled NOT from i to k loads a by the first row at i, uses
  the fifth row at k, then clears a by repeating the first row.
* Toffoli from i,j to k first loads a from i. Use the second row
  at j followed by the third row to put x_i AND x_j in b and
  restore a. Use the sixth row at k. Repeat the same second and
  third rows to clear b, and finally clear a by the first row.

The gate indices within each gate are distinct. These operations
therefore leave their controls unchanged until the temporary bits
have been cleared. This proves by induction on the list of gates
that L passes simulate one application of F. We have h<=7g,
so L=O(n(g+1)). More precisely, if V is the sum of all downward
jumps in the B addresses v_i then L=8n+8+4h+V. A bounded number
of layers of fixed gates on consecutive bits in spatial order have
h=O(n) and V=O(n), including the wrap from one layer to the next.
Such circuits therefore have linear sweep width.

## 4. Exact period

Let D be the total number of queue letters, including the marker,
and C their total mass. Both depend only on the circuit. Use the
initial register and tape bits from Sections 2 and 3. For the
ordinary [section code](frontier-counter.md#4-initial-state-balance-and-occupancy)
take these parameters.

    m = D-1,         d = m+C+6.

Write the queue as x_0,...,x_m and pad the register shape Z to
length d. The code is

    (2+x_0,1^213,...,2+x_(m-1),1^213,0,x_m,K^(-1) Z),

where K here denotes the tail triangle. The same prefix and
retiming arguments as for the counter apply, with each register
shape of mass seven, intermediate shapes Catalan on masses
six through eight, and injections on at most nine sites.
As in the counter, the incoming residual triangle is on the
previous local orbit. Each power check verifies an occupancy
bound of eight even for the nine-site orbits. Any shorter
injection has total mass at most eight. This gives a silent
Catalan cycle of occupancy at most eight and

    N = 215m+C+9 = O(n(g+1)).

A physical return requires an active scan boundary by the code
head. The zero pattern of the queue rotates by one per scan,
and the unique longest run at the marker forces a whole number
of passes. At a pass boundary the register and the ordered tape
bits are recoverable from the queue and controller shape.

The initial A stream has only A_0=1 and this bit never changes.
If the pass index is nonzero modulo L, that bit occupies a tape
position at which the initial A bit was zero. Hence a return
requires a whole multiple of L passes. At precisely these times
the encoded state has advanced by the corresponding number of
circuit applications. Every pass costs 643D+C ordinary sweeps
and 214D head-one returns. Consequently the two exact factors
multiplying the primitive circuit period are

    K = L(643D+C),            K_head = 214LD.

The scale K in the theorem is the first of these factors.

## 5. Checks

```python
from frontier_circuit import Circuit

# Increment a three-bit register, low bit first.
f = Circuit(3, ((0, 1, 2), (0, 1), (0,)))
p = f.compile()
assert p.counts(8).period == 8*p.period_factor
assert sum(len(u)*r for u, r in p.code_parts((0, 0, 0))) == p.width-1
```

The [register checks](test_frontier_register.py) use literal
local ordinary sweeps. The [circuit checks](test_frontier_circuit.py)
iterate the resulting individual tape instructions, comparing the
compiled map on all inputs of several small circuits and testing
primitive closure for the three-bit increment. The section codes
are stored by runs of repeated units. Run
`python -m unittest test_frontier_register test_frontier_circuit`.
