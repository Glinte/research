# Round 50: testing shared registers for neighboring gates

Date: 2026-09-14.

The authorized Round 49 experiment starts with actual cyclic registers
made of paths of alternating switches. The local register supports both
increment and decrement with persistent memory and treewidth one. The
unresolved component is a rotor controller connecting these registers
into the prescribed pair updates. A reference program that chooses its
next operation outside the switch graph is not an ARRIVAL encoding.

The first exhaustive wiring test fails. A separate proof rules out every
fixed-entry reusable encoding whose boundary memory is a unique data
encoding plus an independently encoded gate clock, even on the canonical
length-three orbit. This is stronger than the finite wiring failure, but
does not rule out persistent memory depending jointly on data and clock.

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

`rotor_shared_search.cpp` completes this exhaustive test: none of the
16,777,216 wirings works. The first four checks leave 11,470 candidates;
the fifth, g_0 on (1,1,1), rejects all of them. The saved histogram is
`results/round50-shared-wiring-search.json`. Native execution was checked
against the independent Python invocation code on 202 wirings and 2,020
individual invocations, including nonterminating cases.

## 3. A linear rotor charge

Restrict a reusable single-entry, single-exit graph to its entry-reachable
switches. As shown in Round 48, indefinite successful calls imply that
every such switch has a path to the exit. Let

    L = 2I-M^T,      K = Z^R / L Z^R,

where M_(u,v) counts ports from u to v. Write e_v for the coordinate
vector at a switch, and e_exit=0. For a rotor memory vector r define

    C(r) = [sum_v r_v (e_v-e_even(v))] in K.

**Charge lemma.** Each invocation from the fixed entry o to the exit
increases C by g=[e_o]. This is a linear function of the literal rotor
bits, without assumptions about how they encode data.

**Proof.** Add the charge [e_token] of the token's current vertex. An
even-port step changes the rotor term by e_v-e_even(v) and the token
term by its negative. An odd-port step changes their sum by
e_even(v)+e_odd(v)-2e_v, which is minus column v of L and hence zero
in K. A complete invocation removes token charge e_o, so it adds that
charge to memory. QED.

The order of g in K is the least D with D*L^(-1)e_o integral. By the
common-period theorem in [Round 48](round48.md), this D is exactly the
primitive period of every recurrent invocation cycle. That theorem uses
[Pham's rotor-router orbit theorem](https://arxiv.org/pdf/1403.5875).

## 4. A separated data/clock encoding is impossible

**Theorem.** No finite rotor graph with fixed entry and exit faithfully
implements indefinitely repeated g_0,g_1 calls on the length-three
canonical orbit if its complete boundary memory has the form

    E(x,c) = (data(x), clock(c)).

Here data and clock can use arbitrarily many bits and arbitrary unique
codes; data may encode the whole triple rather than separate cells.
All other memory must be constant or already included in these codes.
The gate phase is c=0 or 1. The theorem requires only the prescribed
canonical execution, not isolated gate repetitions or invalid orders.

**Proof.** The ten successive boundary states are:

| t | Triple x | Next gate c |
| ---: | --- | ---: |
| 0 | (3,0,0) | 0 |
| 1 | (2,1,0) | 1 |
| 2 | (2,1,0) | 0 |
| 3 | (1,2,0) | 1 |
| 4 | (1,1,1) | 0 |
| 5 | (2,0,1) | 1 |
| 6 | (2,0,1) | 0 |
| 7 | (1,1,1) | 1 |
| 8 | (1,2,0) | 0 |
| 9 | (3,0,0) | 1 |

They return to t=0 after ten calls and are pairwise distinct. A unique
faithful encoding therefore gives a primitive rotor boundary cycle of
length ten. Thus g has order ten.

Let r_t=E(x_t,c_t). Separation of data and clock gives an exact equality
of integer bit vectors:

    r_1 - r_2 - r_3 + r_8 = 0.

The data terms cancel because x_1=x_2 and x_3=x_8; the two differences
of clock codes cancel as well. Applying the linear charge and using
C(r_t)=C(r_0)+t*g yields

    (1-2-3+8)*g = 4*g = 0.

This contradicts the order ten of g. QED.

The result covers arbitrarily large graphs of any treewidth under this
memory interface. It explains why adding more wires to the first
template cannot repair it. Persistent auxiliary states that depend on
both the data and gate phase, or different data encodings at different
phases, fall outside the theorem. They must be explicitly included in a
surviving construction.

The finite relation is independently checked in
`rotor_clock_obstruction.py` and saved in
`results/round50-clock-certificate.json`.

## 5. A specific auxiliary-memory candidate

One extra bit can remove the preceding algebraic contradiction. Along
the ten boundaries, assign the bit

    eta = (0,0,0,0,0,1,1,1,1,0).

The arithmetic charge

    P(a,b,c,clock,eta) = 2*(b+c) + 9*clock + 4*eta  (mod 10)

takes the values 0,1,...,9 on those boundaries. In particular the
previous four-term relation now has auxiliary coordinate one instead
of zero. This is a necessary consistency check, not a construction of
a switch graph or a general initializer. The ten-bit list defines only
the test domain; it must not be promoted to an all-length phase table.

The second wiring experiment adds this persistent switch to the same
three registers and clock. There are ten unknown outgoing ports, each
with nine choices: six register entries, the clock, the auxiliary switch,
and the exit. Its domain consists of the ten boundary encodings above,
including the specified auxiliary bit. It tests all 9^10 complete
wirings, using lazy assignment: once a partial wiring already fails a
boundary check, all its completions are rejected together. The auxiliary
bit must take its prescribed next value after each call; it is not reset.

This explicitly tests a memory interface outside section 4's theorem.
It does not enumerate arbitrary auxiliary encodings or controllers with
more switches. The search is implemented in `rotor_controller_search.cpp`.
