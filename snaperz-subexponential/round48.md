# Round 48: fixed-mass rotor gates and the reusable interface

Date: 2026-09-14.

**Later recurrent-readout update:** if a reusable canonical simulator
supplies internal root/section observables, their exact mean rates give
p_n and v_n by polynomial-time rational linear algebra. The
[new theorem](recurrent-rotor-counting.md) allows telescoping marker
corrections and exp(o(n)) total graph size. It does not supply the required
construction. Its companion charge argument also excludes affine
occupancy registers augmented only by autonomous binary clocks.

**Later construction and readout update:** a clock of modulus
lcm(1,...,B) with a static mass label now gives a matching O(B)-switch
isolated positive-pair gadget. Its arithmetic decoder does not supply a
rotor read port. The [readout obstruction](rotor-readout-obstruction.md)
proves linear switch requirements for finite repeated reads and excludes
indefinitely reusable reset/forward reporting across different masses.
Changing neighboring masses and composing the gadgets remain unresolved.

**7 November 2026 budget update:** the verified
[cube-root ARRIVAL algorithm](arrival-budget-update.md) permits quadratic
total size without a treewidth restriction. The Omega(B) component bound
below remains valid, but no longer excludes a quadratic construction by
size alone. Such a construction and its shared-occupancy interface are
still missing; the lower bound is not a constructive upper bound.

**Later algorithmic-budget update:** [Round 49](round49.md) identifies a
treewidth-dependent ARRIVAL solver that was omitted here. The size lower
bound below remains valid, but polynomial-size components could still be
useful if a faithful encoding has sufficiently small treewidth. Statements
about exceeding the budget in this round refer to the original general
2^O(sqrt(N) log N) solver.

The first component of Round 47 has a positive answer at fixed mass:
the positive Snaperz pair gate has an alternating-switch realization
using exactly ceil(log2 s) switches for every fixed s>=2. This includes
the reset (1,s-1)->(s,0) and arbitrarily many calls with persistent memory.
The graph depends on s. It does not yet implement changing pair mass,
the a=0 branch, neighboring transactions, or a full Snaperz computation.

The variable-mass version has a size obstruction under an explicitly
reusable interface: one fixed-entry, single-exit gadget supporting every
positive mass up to B needs at least ceil(log2 lcm(1,...,B))=Omega(B)
reachable switches, even with persistent scratch and nonunique encodings.
This closes the private O(log n)-switch pair-gadget route. It does not
settle globally scheduled or shared-memory ARRIVAL encodings.

## 1. Model and fixed-mass construction

A switch has two ordered successors and one bit. A token follows the
successor indexed by the old bit, then flips that bit. Each invocation
starts at vertex 0 and stops at a single exit. Bits persist between calls;
there is no external reset or rewriting of the graph.

For a+b=s and a>=1, the gate is

    G(a,b) = (a-1,b+1)  if a>=2,
             (s,0)      if a=1.

Thus its s positive states form one cycle. Let k=ceil(log2 s).
If s=2^k, use the ordinary ripple counter: each even port exits, and
each odd port goes to the next bit, with the last odd port also exiting.

Otherwise write the k bits of s from most to least significant as
b_0,...,b_(k-1). Vertex i has the following successors. Here next is i+1,
except that next at the last vertex means vertex 0.

| Bit b_i | Even successor | Odd successor |
| --- | --- | --- |
| 1 | exit | next |
| 0 | next | vertex 0 |

This is the topology of a binary comparison that accepts a smaller word
and retries on a greater or equal word. Its execution is deterministic.
Every vertex has a path to the exit. Therefore every invocation halts,
from every bit configuration: in an infinite walk, a vertex visited
infinitely often sends infinitely many tokens along both of its ports;
following a path to the exit would contradict nontermination.

## 2. Arithmetic invariant and exact decoding

For a non-power of two, assign the vertex potentials

    w_i = 1 + floor(s / 2^(k-i)),   w_exit=0.

In particular w_0=1. Work modulo s. If b_i=1 then
w_next=2*w_i; if b_i=0 then w_next=2*w_i-1. At the last vertex these
identities hold modulo s, because the formal next value is s+1 and
the actual next is vertex 0. Consequently

    2*w_i = w_even(i) + w_odd(i)  (mod s).

Set alpha_i=w_i-w_even(i), explicitly alpha_i=w_i for b_i=1 and
alpha_i=1-w_i for b_i=0. For a memory mask r define

    P(r) = sum_i alpha_i*r_i  (mod s).

One token step preserves P(r)+w_token: on an even departure the change
of P is alpha_i; on an odd departure it is -alpha_i. These are precisely
the negatives of the corresponding changes in token potential.
A complete invocation therefore increases P by 1 modulo s.

For s=2^k the same argument holds with w_i=alpha_i=2^i and exit
potential zero. Decode every mask by

    a(r) = 1 + ((-P(r)) mod s),    b(r) = s-a(r).

Increasing P by 1 gives exactly G, including its reset branch. The
argument applies to every bit configuration, so no hidden scratch
condition or reset is needed for subsequent calls. Distinct masks may
represent the same logical state.

Initialization also takes O(log s) arithmetic operations, with no state
enumeration. For a non-power of two, let p_i=floor(s/2^(k-i)), so that
p_0=0 and p_(i+1)=2*p_i+b_i. The absolute weight is

    |alpha_i| = p_i+b_i = p_(i+1)-p_i.

The preceding absolute weights sum to p_i, and the new weight is at
most p_i+1. Inductively their subset sums cover every integer from 0
through s. For powers of two the usual binary weights cover 0 through
s-1. In either case a descending greedy algorithm represents every
integer in the covered interval: after deciding a weight, the remaining
target lies between zero and the sum of the remaining weights.

Let Z be the sum of the absolute values of the negative alpha_i.
Represent T=(1-a+Z) mod s using the absolute weights, and complement
the selected bit at each negative weight. The resulting signed sum is
T-Z=1-a modulo s, as required. Construction, initialization and decoding
each take O(log s) arithmetic operations on O(log s)-bit integers.
One invocation has at most k*2^k token steps, by absence of a repeated
token-and-memory configuration.

The switch count is optimal for this interface: s different decoded
values require at least s memory configurations, hence at least
ceil(log2 s) bits. The trivial s=1 positive gate is an identity and
needs no switches; the implementation takes s>=2.

For s=5, starting with mask 0, one logical cycle is

    masks: 0 -> 1 -> 6 -> 7 -> 5 -> 3
    pairs: (1,4) -> (5,0) -> (4,1) -> (3,2) -> (2,3) -> (1,4).

The final mask differs from the initial mask. Requiring a unique
encoding or restoring scratch would unnecessarily exclude this valid
implementation.

## 3. Validation and remaining interface question

`rotor_pair.py` constructs the graph and supplies its arithmetic decoder
and initializer. `invoke` is a reference simulator retaining switch
memory. Tests compare the actual token walk against the independent
scalar Snaperz gate for every mask at every mass 2 through 128, and
check repeated calls from every positive pair at selected masses.
Initialization is also checked at large masses including s=2^256,
where enumeration is infeasible.

```sh
.venv/bin/python -m pytest -q test_rotor_pair.py -W error
```

This is an infinite family of fixed-mass gadgets, not an infinite family
of fast canonical pulse computations. A neighboring Snaperz gate changes
the mass of a given pair, so choosing its topology once from its initial
mass is insufficient. The following theorem bounds the cost of supporting
all masses with one fixed topology.

## 4. Every recurrent invocation cycle has one common length

**Interface.** Fix a finite graph of binary alternating switches, a single
entry o, and a single exit. Each invocation injects one token at o and
stops on reaching the exit, preserving all switch bits. No token remains
inside between calls. Topology, entry, exit, and decoding are fixed.
All auxiliary memory is included in the switch bits. We allow transient
memory states and multiple encodings of a logical state.

**Common-period lemma.** If indefinite repeated invocations halt from at
least one initial memory state, then every recurrent cycle of the
invocation map has the same primitive length D. With R entry-reachable
switches, D<=2^R. More explicitly, let M_(u,v) count the two ports from
reachable switch u to reachable switch v, and solve

    (2I-M^T) h = e_o.

Then D is the least common multiple of the denominators of h in reduced
form. Unreachable memory bits have no effect on D.

**Proof.** Over infinitely many completed invocations, the entry fires
infinitely often. Alternation propagates infinitely many visits to every
entry-reachable switch. Such a switch must have a path to the exit;
otherwise some invocation would enter a region from which it cannot
return. Conversely, this path condition guarantees termination from every
memory configuration, by the infinite-visits argument of section 1.

Discard unreachable switches and give the exit a deterministic return
edge to o. The resulting directed multigraph is strongly connected.
We use Pham's rotor-router theorem: on a strongly connected digraph,
every recurrent rotor orbit traverses each outgoing edge of v exactly
pi_v times, where pi is the primitive positive integer vector in the
kernel of the transposed graph Laplacian. This vector is independent of
the recurrent orbit. See [Pham, Theorem 1 and its proof](https://arxiv.org/pdf/1403.5875).
Our next-port convention differs from its last-port convention only by
relabeling each rotor phase.

The exit has one edge, so a primitive closed orbit contains exactly
pi_exit returns through it. These are precisely the invocation boundaries;
a repeated boundary memory is the same closed-walk state at the exit.
Thus the invocation period is D=pi_exit on every recurrent orbit.
Conservation at the switches gives

    (2I-M^T) pi_switches = pi_exit * e_o.

The reduced matrix is invertible because all vertices reach the exit.
Hence h=pi_switches/pi_exit. Primitivity of the whole integer vector
implies that the lcm of these denominators is pi_exit. Finally a boundary
memory cycle contains at most 2^R configurations. Restoring unreachable
bits merely supplies fixed labels and cannot change any period. QED.

`rotor_period.py` computes this D by exact rational elimination. It
computes a switch-gadget period, not the Snaperz canonical period.

## 5. Variable-mass lower bound

**Theorem.** Suppose a gadget with the preceding interface has an
invariant set of admitted memory states and a fixed decoder into positive
pairs (a,b), with 2<=a+b<=B. Every such pair has an encoding, and every
invocation decodes to G(a,b), with all subsequent isolated invocations
also admitted and terminating. Then

    lcm(1,...,B) divides D,
    R >= ceil(log2 lcm(1,...,B)) >= B-log2(B+1).

In particular the gadget needs Omega(B) reachable switches. The theorem
does not assume a unique encoding, restoration of scratch, or immediate
periodicity of an initial encoding.

**Proof.** For each s in 2,...,B, repeatedly invoke any encoding of a
positive mass-s pair. The logical states have primitive period s. The
finite underlying memory eventually enters a recurrent cycle, of length
D by section 4. Since the decoder is fixed, s divides D. Taking the lcm
over s and using D<=2^R proves the first two assertions.

For an elementary linear bound, put L=lcm(1,...,B). Every binomial
coefficient C(B,j) divides L. Indeed, the exponent of a prime p in
C(B,j) is

    sum_(t>=1) (floor(B/p^t)-floor(j/p^t)-floor((B-j)/p^t)).

Each summand is zero or one, and terms vanish when p^t>B. The exponent
is therefore at most floor(log_p B), exactly the exponent of p in L.
At least one of the B+1 binomial coefficients is at least 2^B/(B+1),
because their sum is 2^B. Thus L>=2^B/(B+1), giving the claimed bound.
This is an all-B argument, not a fit to finite experiments. QED.

Some exact lower bounds are:

| Maximum mass B | Bits for one fixed mass B | Required reachable switches for all masses <=B |
| --- | ---: | ---: |
| 8 | 3 | 10 |
| 16 | 4 | 20 |
| 32 | 5 | 48 |
| 64 | 6 | 90 |
| 128 | 7 | 184 |
| 256 | 8 | 363 |

These are necessary bounds, not constructions attaining the last column.
Allowing the a=0 branch cannot remove an obstruction already present on
the positive states.

## 6. What this resolves, and what remains open

The fixed-mass reset is implementable in logarithmic space. The proposed
standalone variable-mass component is not: n private gadgets each required
to support all masses up to n would already need Omega(n^2) switches.
That size fails Round 47's budget sqrt(N) log N=o(n) for transferring the
known ARRIVAL runtime. There is no reason to build a full solver for
that component architecture.

The lower bound has specific hypotheses. It does **not** apply directly
to transactions that are valid only in a global clock schedule, enter
through state-dependent ports, share memory with neighboring gates, or
admit only a restricted canonical family. In such a design, repeating
one isolated pair transaction may be invalid; our use of all its mass-s
cycles would then be unjustified. Nor does the theorem rule out a
one-shot reduction that computes the final answer without maintaining a
reusable pair representation.

Any continued ARRIVAL attempt must supply an explicit shared or scheduled
invariant that escapes these hypotheses, while accounting for all control
and memory switches. Merely calling the mass register binary does not
evade the theorem. This round supplies no such invariant and no fast
Snaperz pulse-count algorithm; the Round 47 counting reduction remains
available if a sufficiently small faithful encoding is later found.

## 7. Reproduction of the period audit

```sh
.venv/bin/python rotor_period.py > results/round48-rotor-audit.json
.venv/bin/python -m pytest -q test_rotor_pair.py test_rotor_period.py -W error
```

The graph audit enumerates all 4,181 ordered switch graphs through three
switches with entry 0 (arbitrary entries are covered by relabeling). It
includes self-loops, duplicate port destinations, and unreachable traps.
Of these, 2,917 have every reachable switch connected to the exit. For
each, it simulates every initial memory mask and extracts every cycle of
the invocation map. All 6,695 cycles have exactly the period calculated
by the rational formula. The audit covers 23,086 initial masks.

The 288 new tests also check the fixed-mass arithmetic invariant through
mass 128, direct initialization through mass 2^256, repeated logical
calls, and the exact lcm bounds. Finite tests check implementation and
small cases; the proofs above establish the infinite-family statements.

The complete repository suite passes: 848 tests with warnings treated
as errors (`.venv/bin/python -m pytest -q -W error`).
