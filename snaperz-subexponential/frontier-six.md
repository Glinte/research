# Universal computation at occupancy six

**Theorem.** The ordinary sweep simulates an arbitrary iterated
NOT, CNOT, Toffoli circuit on a Catalan cycle with terminal entry
zero and all entries at most **six** throughout. The width is
linear in the number of wires and gates plus the total address
movement. As before, each circuit iteration takes a known number
K of ordinary sweeps and the primitive period is K times the
primitive circuit period. The
[period reductions](frontier-complexity.md) and
[linear-width machine simulation](frontier-rotor.md) therefore hold
even with this occupancy bound.

This concerns general balanced inputs. The packed-root cycle is
outside the family. Here is also a direct exponential example.
For each integer b>=2 the [compiler](frontier_six.py) gives width

    N = 117008621244 b - 93815922150

and primitive period

    2^b L (1627 D + C),
    L = 583 b - 470,         D = 215485460 b - 172773312,
    C = 16464 b - 13199.

## 1. A smaller register

Use [the two streams and instructions](frontier-circuit.md#1-four-finite-instructions)
A, B, A*, B*. Let u be the selected register bit, v the other
one and x the input bit on the tape. Each instruction appends u
and preserves v. It replaces u by x at ordinary exchanges, or
by x XOR (u AND v) at starred exchanges.

Use the [ordinary scanner](frontier-counter.md#3-implement-a-symbol-with-ordinary-sweeps)
with spacing 541, price 1627+a for a letter a, and the following
register shapes at index A+2B.

| Index | Shape |
| --- | --- |
| 0 | 1212 |
| 1 | 22101 |
| 2 | 3012 |
| 3 | 2112 |

The four compressed instruction words and the finite check are
in [frontier_six_register.py](frontier_six_register.py). In each
tuple, positions numbered from zero alternate between zero-run
lengths at even indices and literal positive letters at odd indices.
The two changing letters are 1+x and 2-x. Between them are 177559
zeros for an ordinary exchange, or 260354 zeros, one literal 1 and
107090 zeros for a starred exchange. The other parts of each
instruction are fixed.

| Instruction | Letters | Mass |
| --- | ---: | ---: |
| A | 177706 | 6 |
| B | 179122 | 21 |
| A* | 368961 | 26 |
| B* | 368974 | 22 |

Append 262500 zeros at the end of the instruction tape as a marker.
All four register shapes return under that many zero letters.
No other run of zeros on the circular tape is as long, including
any run crossing between instructions.

Here is a reproducible finite proof of the register properties.
For each of 32 choices of instruction and input triple, take the
given register shape Z. For each zero run j, emit j zeros and
apply the ordinary sweep S raised to 1627j to Z. For each positive
letter a compute

    y = S^1626 J^a(0 || Z),        emit y_0,       Z = S(y[1:]).

J adds one to the first entry then applies S. For each power
pad the input with zeros to its own mass and check the Catalan
inequalities. This uses at most nine sites. Search for the first
return within 500 sweeps, recording the maximum entry over the
whole local orbit. Reduce the exponent modulo the return.
Also record the maximum entry after each partial injection.
Leading zeros are retained. Extra trailing zeros are inert on
these Catalan blocks. In particular J initially makes (1,Z)
prior to its sweep, and each additional increment with one more
trailing zero again gives a Catalan input.

The check compares the emitted word with the instruction encoding
u and the final shape with the required register. The maxima are
at most six except for one case at each starred instruction,

    (u,v,x) = (0,1,1).

For this case the local test gives seven. The next layout avoids
both exceptions. The four marker checks also have bound six.

## 2. A layout avoiding the exceptional input

Use streams A and B of length L with the
[same shifting convention](frontier-circuit.md#2-two-streams-and-a-clock).
At a circuit boundary use

    A = (1,1,a,b,0,...),          a=b=0.

For each wire i put a data block starting at t=20i in B, followed
at t+10 by another such block with the bit fixed to one. The block
for bit x is

    (1,x,0,0,0,1,0,0,0,0).

All remaining B positions are zero. For blocks beginning at s let
X_s denote their data bit. Use the following three operations.
A starred exchange at (u,v) is scheduled to see A_u and B_v at
its assigned pass. The table lists exchanges in time order.

| Operation | Exchanges | Effect | Condition on entry |
| --- | --- | --- | --- |
| Load(s) | A* at (1,s+1), A* at (0,s+5) | a XOR= X_s | |
| Multiply(s) | A* at (2,s+1), A* at (1,s+5) | b XOR= a AND X_s | b<=a |
| Write(t) | B* at (3,t) | X_t XOR= b | a=0 |

Here and below addresses are read modulo L. Each exchange at
(u,v) sees each pair (A_j,B_(v+j-u)) once during L passes, in
decreasing j order. A starred update targets the successor of
the selected bit. We must exclude both unintended changes and
the exceptional input on *all* these visits.

For A* only j=-1,0,1,2,3 need attention, since otherwise A_j
and A_(j+1) both vanish. Among these positions the first exchange
of Load encounters possible positive B bits precisely at j=1,0.
It reads A_1=1 to toggle a by X_s, then one pass later reads
A_0=1 and flips A_1 to zero. The second exchange has a positive
B bit only at j=0, where it reads A_0=1 and restores A_1.
All these selected bits are one, so the exceptional case is absent.

The first exchange of Multiply similarly acts at j=2,1. At j=2
the selected bit is a and its successor b. The condition b<=a
rules out the exception, and b receives the desired update.
At j=1 the selected bit is one, so a is flipped. The second
exchange acts only at j=1 to restore a, again with selected bit
one. The spacing between blocks ensures that none of the other
B addresses seen for -1<=j<=3 can be positive.

For Write only j=0,1,2,3 can have nonzero A_j. At j=3 the selected
B bit is the leading one of the block, so X_t receives the desired
update. At j=2 the condition a=0 handles the address t-1 where
the next B bit is one. At j=0,1 both the selected B bit and its
successor vanish. This proves safety and the stated effects.

To schedule h starred exchanges at addresses (u_i,v_i) take
r_0=v_0=0 and

    r_i = r_(i-1)+6+max(0,v_(i-1)-v_i),
    L   = r_h+20n+8

for n wires. Place exchange i after r_i+u_i A instructions and
r_i+v_i B instructions. Fill gaps with ordinary exchanges up
to L-1 of each lane. These counts increase strictly and fit
before the end. At pass r, exchange i sees j=r_i+u_i-r. For A*,
0<=u_i<=2 gives r_i-3<=r<=r_i+3. For B*, u_i=3 gives
r_i<=r<=r_i+3. In the possible shared boundary pass for two
successive sites, the earlier instruction executes first. No
such range wraps around the L passes. This justifies applying
the previous checks in the specified order.

To toggle the wire at t by X_i AND X_j use

    Load(i), Multiply(j), Load(i), Write(t),
    Load(i), Multiply(j), Load(i).

Here i,j,t are block addresses. Controls are unchanged and
neither control is the target. For CNOT use j=t+10. For NOT
use i=j=t+10. Thus even a one-wire gate uses only nearby
addresses. The first multiplication has b=0 on entry and
the second has b=a AND X_j, so both obey b<=a. At Write the
bit a has been cleared. The final Load restores a=b=0.
There are exactly 13 starred exchanges per gate, and the
sum of downward address changes is linear in gate count
plus total wire-address movement. This preserves the linear
width of the machine simulation.

## 3. Period and occupancy

Let D be the number of letters including the marker and C their
mass. Write the tape including the marker as x_0,...,x_m with
m=D-1. Set d=m+C+5. In the
[section coordinates](frontier-counter.md#4-initial-state-balance-and-occupancy)
use the code

    (2+x_0,1^541,...,2+x_(m-1),1^541,0,x_m,K^(-1) Z)

with the register shape for A_0=B_0=1 padded to length d.
Here K denotes the tail triangle. The same prefix argument
makes this a Catalan state of mass and width

    N = 543m+C+8.

The retiming proof in the linked section applies verbatim to
the active and inactive scans. Before the fixed zero its tests
give at most six. Starting at the fixed zero they use ordinary
shifts of the preceding and current local scan orbits, the
partial injections and entries no larger than x_m+2. The
finite check covers all these cases for the entire cyclic
sequence of instructions by Section 2. Thus no occupancy
exceeds six and the last occupancy stays zero.

A physical return requires an active scan boundary. The support
pattern has a unique longest zero run, forcing whole tape passes.
A return after a number of passes congruent to r modulo L would
place the unchanged A_0 at position r of the original stream.
For 2<=r<L that position was zero. For r=1 the original A_1=1
is at position 2, also originally zero, since there is no
nonlinear activity in the first pass. Thus a return requires
a multiple of L passes. Each L passes applies exactly one circuit
iteration to the initial form of the state. Each pass has cost
1627D+C, proving the primitive factor K=L(1627D+C). There are
542LD head-one returns per circuit iteration.

## 4. Explicit binary counter

Use 2b-1 interleaved wires for b data bits, low bit first, with
a carry bit in each gap. Start with all wires zero. Compute the
carries from left to right as prefix ANDs of the data bits.
The first carry is a copy of bit zero. Each subsequent one is
the preceding carry AND the intervening data bit. Descending
from bit b-1 to bit one, toggle each data bit by its incoming
carry then undo the computation of that carry, whose sources
are unchanged. Finally toggle bit zero. This adds one modulo
2^b and restores all carries to zero. The primitive period
is exactly 2^b.

There are g=3b-2 gates. To check L, each gate starts and ends
its B addresses at i+1 and i+5. Its internal downward variation is

    2 max(0,i-j+4)+2 max(0,j-i+4)+max(0,i-t+5)+max(0,t-i-1).

This is 87 for every gate except the final NOT, which contributes
31. Between gates the downward variation occurs during the
descending part before the final NOT. The first control address
descends from 20(2b-3) to zero over 2b-3 transitions, each
adding another four. Hence the total variation is 309b-302,
giving L=583b-470. There are L-1 instructions of each lane,
including 12g copies of A* and g of B*. Substitution in the
instruction size table gives the displayed D, C and N.

```python
from frontier_six import clock, compile_six, increment

f = increment(8)
c = clock(f)
assert c.width == 117008621244*8 - 93815922150
assert c.counts(256).period == 256*c.period_factor
p = compile_six(f)
parts = p.code_parts((0,)*f.wires)
assert sum(len(unit)*copies for unit, copies in parts) == p.width-1
```

Run `python -m unittest test_frontier_six_register test_frontier_six`
for the [finite certificate](test_frontier_six_register.py) and
[compiler checks](test_frontier_six.py), including all passes on
all inputs of several small gate sequences.
