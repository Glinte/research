# Canonical membership can support counting without phase coordinates

**New counting identity.** Let O_n be the canonical root orbit, p=|O_n|,
and M the number of its states ending in one. For n>=2,

    epsilon = M mod 2,
    pulses = (1+(M mod 2)) p - n + 1.                    (1)

Width one has p=M=1 and pulses=1, with epsilon=0 by convention.
Thus two **static cardinalities** of the canonical membership set suffice
for the complete physical count. Neither phase ordering, a time-bounded
membership predicate, nor reconstruction of the midpoint is required.

This makes the user's membership direction a sufficient counting route
if its representation also supports efficient cardinality. A fast test
of one supplied state alone does not provide such an aggregation algorithm.
The subexponential constructor remains open.

## 1. Proof of the terminal-section parity identity

The [root-anchored reflection](round46.md) is an explicitly defined
permutation K with

    K A = A^-1 K,       K(R_n)=R_n.

The [terminal-preservation identity](eroding-prefix-invariant.md#8-reflection-does-not-supply-a-second-core-invariant)
gives `K_(m+1)(y||1)=I_m K_m(y)||1`. Hence K takes the entire terminal-one
section bijectively to itself and preserves the terminal bit on C_n.
These statements hold at all widths and do not depend on an enumerated
canonical cycle or a conjecture that K is globally an involution.

On the root cycle, write b_t=(A^t R_n)_last. Root anchoring gives

    K(A^t R_n)=A^-t R_n,       b_t=b_(-t mod p).

Pair the phases t and -t. Their contribution to sum b_t is even unless
the phase is fixed. Phase zero is fixed and has b_0=0 for n>=2. For odd p
there are no other fixed phases, so M is even and epsilon=0. For even p
the only other fixed phase is p/2, whose bit is exactly epsilon. This
proves (1).

In particular the midpoint bit is an observable of the **unordered
canonical orbit**. The previous three-count marked-interval reduction
remains correct, but its time-restricted counting interface is stronger
than necessary for this problem.

## 2. What an exact membership representation must supply

Suppose chi_n(x) is one exactly for x in O_n and zero for every other
Catalan state. Then the sufficient queries are

    p = sum_(x in C_n) chi_n(x),
    epsilon = sum_(x in C_n, x_last=1) chi_n(x) mod 2.    (2)

A compact decision diagram or an acyclic finite-state recognizer can
support both sums by dynamic programming. For a representation allowing
arbitrary invalid words, its contract must either reject them or supply
an efficient Catalan-domain intersection. For non-deterministic or
weighted representations, the values must count states once, rather
than count potentially multiple accepting paths.

All construction, domain restriction, intermediate sizes, and integer
bit costs must be included in a complexity bound. Enumerating C_n and
calling a polynomial membership test on every word remains exponential.
Building the recognizer from an already enumerated orbit still pays for
that enumeration. An invariant superset containing R_n also fails the
contract: its counts can include other cycles.

## 3. Implemented consequences

[static_orbit_counts.py](static_orbit_counts.py) implements the exact
two-count reduction and a constant-storage scalar control. The control
counts M during its first root lap and therefore executes exactly p
sweeps, including for even p. The original scalar reference retains its
independent midpoint replay for verification. This saves half a lap on
even periods; it is a constant-factor improvement, not a subexponential
bound.

The existing [symbolic aggregate counter](aggregate.py) now counts its
completed canonical set and its terminal-one subset directly. It no
longer calls a powered midpoint. Its global-power constructor is still
the old expensive constructor; this change does not remove its known
scaling problem. The tests forbid midpoint access and check the entire
represented set as well as both cardinalities.
