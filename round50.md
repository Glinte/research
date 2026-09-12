# Round 50: testing shared registers for neighboring gates

Date: 2026-09-14.

The authorized Round 49 experiment starts with actual cyclic registers
made of paths of alternating switches. The local register supports both
increment and decrement with persistent memory and treewidth one. The
unresolved component is a rotor controller connecting these registers
into the prescribed pair updates. A reference program that chooses its
next operation outside the switch graph is not an ARRIVAL encoding.

## 1. A register with two entries and two exits

For a modulus M>=2, take M-1 switches in a path. Each even port points
left and each odd port points right, with separate absorbing exits at
the two ends. Encode j in 0,...,M-1 by j initial one bits followed by
zero bits. An invocation at the leftmost switch increments j modulo M;
an invocation at the rightmost switch decrements it modulo M.

| Command | Condition | New value | Exit |
| --- | --- | --- | --- |
| Increment | j<M-1 | j+1 | left |
| Increment | j=M-1 | 0 | right |
| Decrement | j>0 | j-1 | right |
| Decrement | j=0 | M-1 | left |

**Proof.** For an increment with j<M-1, the token travels right across
the initial ones, turning them to zeros. At the first zero it turns
left, making that bit one; it then returns across the cleared prefix,
restoring its ones, and exits left. The result has j+1 leading ones.
With all bits one, the token crosses the whole path to the right exit,
leaving all zeros. Reflecting the path and complementing its bits gives
the decrement cases. Every invocation halts and preserves the stated
encoding, so arbitrary successive increment/decrement commands are valid.
The underlying graph including both exits is a path, of treewidth one.
QED.

`rotor_register.py` implements the graph, arithmetic encoding, and exact
reference invocation. The two entries access the same physical bits.
This elementary rotor counter is a building block, not a claim of a new
general-purpose memory model.

## 2. A precise initial coupling template

Use three registers of modulus B+1, each with B switches, and one clock
switch. The clock's two boundary phases represent g_0 and g_1. Every
invocation begins at the clock and ends at one common exit. The expected
boundary memory has the updated three register values and the opposite
clock phase. There is no auxiliary memory in this initial template.

Only eight ports are unspecified: the two exits of each register and the
two clock successors. Each port can lead to any of the six register
entries, the clock, or the common exit. All 8^8 wirings are candidates;
self-loops and extra visits to the clock are allowed. Register interiors
are fixed bidirected paths. The Python constructor is
`shared_register_graph`.

The first test uses B=3 and all five length-three Catalan states in both
clock phases. This includes the actual changing masses on the canonical
orbit without requiring isolated repetition of g_0 or arbitrary invalid
input orders. Both gates preserve this state set. Thus correctness on
these ten encoded boundaries implies correctness of all successive
scheduled invocations within this initial domain.

An exhaustive failure would reject only this wiring template with this
encoding and absence of auxiliary memory. It would not reject the larger
class of polynomial-size, small-treewidth scheduled encodings in Round 49.
