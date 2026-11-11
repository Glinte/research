# Counting fixed-period states inside the erodible domain

**Follow-up:** the [particle transfer](particle-contact-transfer.md) improves
the period dependence to exp(O(t)). The explicit
[period-21 family](period21-erodible-family.md) proves unbounded erodible
width at that period, without contradicting the small-period exclusions
below. Canonical feature and suspension compatibility remain separate.

The fixed-period spatial transfer can enforce erodibility exactly. It can
also count states by the size of their surviving prefix. For each supplied
temporal period t, both computations take polynomial time in the maximum
spatial width, with exp(O(t log(t+1))) dependence on t. They do not require
erasure simulation or enumeration of Catalan states.

A separate finite graph certificate proves the complete, all-width
erodible counting polynomials for t=1,...,14. None of those periods admits
erodible states at arbitrarily large widths. This rules out extending a
fixed-period witness with period at most fourteen indefinitely while
preserving erodibility. It does **not** prove this for arbitrary fixed t,
or give a subexponential canonical counter. In particular it does not
resolve the promised-domain gap in the static triple-filter obstruction.

Implementation: [erodible_short_cycles.py](erodible_short_cycles.py).
Independent checks: [test_erodible_short_cycles.py](test_erodible_short_cycles.py).

**Uniform follow-up:** the [prefix-contact theorem](periodic-contact-transfer.md)
fixes every erodible cut's height from its periodic flux. It constructs a
finite spatial graph for every supplied t, so the erodible width series is
always rational and its finite-versus-infinite support is decidable. This
supersedes the potential nontermination of the reverse-height construction
below; it does not prove the finite outcome for every t.

## 1. A forbidden spatial return is exactly a surviving prefix

Use the [fixed-period transfer](short-cycle-counting.md). Its frontier
is (f,e): the outgoing t-vector of fluxes and the requirements that the
preceding gate imposes on the next temporal occupancy column. The initial
frontier is

    q0 = (0^t, (-1)^t),

where -1 means unspecified. The spatial height after i columns is their
time-zero mass minus i. A complete Catalan state is an accepting path at
height zero, never passing below zero. Temporal periodicity is already
part of every transition.

**Lemma.** A nonempty prefix of a successful transfer path ends at (q0,0)
if and only if it is a balanced shielded prefix: a Catalan prefix whose
ordinary cycle has terminal coordinate zero at every phase.

For the forward implication, its outgoing fluxes are all zero. The last
gate has no next-cell requirement at any time. The local rule says that
this combination is possible only when its pre-gate occupancy is zero:
occupancy one would impose a requirement, even when it pulls zero mass;
occupancy at least two would emit flux one. Its output occupancy is
therefore zero at every phase. With no flux across the boundary, the
prefix follows its own closed sweeps and is fixed by t sweeps. Height
zero makes it balanced. Conversely, a balanced prefix with a permanently
zero terminal cell has an inert boundary against every suffix. Its
outgoing frontier is exactly q0 and its height is zero.

The [erasure-core characterization](eroding-prefix-invariant.md#3-the-all-width-invariant)
states that c(x) is the length of the longest shielded balanced prefix.
Consequently

    c(x)=0  iff  the path never revisits (q0,0) after its start.    (1)

This forbids returns at intermediate positions and at the final position.
It does not forbid visiting q0 at positive height. Forgetting the height
would impose a different condition.

Deleting precisely those returns from the existing transfer DP proves
the exactness of `erodible_fixed_counts`. In particular, the promise is
enforced by the spatial representation itself; no period-length erasure
bound is being assumed.

## 2. Using the existing core decomposition to refine counts

For a supplied t, let F_n(t) count all states fixed by A^t, let Q_n(t)
count the shielded ones, and let E_n(t) count the erodible ones. Include
the empty state in all three counts at width zero.

The [terminal-observation factor](terminal-observation.md#1-a-factor-that-does-preserve-the-whole-observation)
already gives the unique decomposition

    x = u || v,

where u is the state's longest shielded balanced prefix and v is erodible.
The first part may be empty. The shielded boundary makes the two ordinary
sweeps independent. If v had a nonempty shielded balanced prefix w, then
u||w would contradict maximality. Conversely, appending an erodible v
to a shielded u cannot extend the shielded prefix. Any longer balanced
prefix splits after u into a balanced prefix of v, and independence
would make that prefix shielded too.

The whole state is fixed by A^t exactly when both factors are. Its
primitive period is the least common multiple of their primitive periods,
with the empty factor assigned period one. Hence, for every n,t,k,

    #{x in C_n : A^t x=x and c(x)=k} = Q_k(t) E_(n-k)(t),
    F_n(t) = sum_(k=0)^n Q_k(t) E_(n-k)(t).                    (2)

Equivalently F_t(z)=Q_t(z)E_t(z) as formal power series. Q is counted by
acceptance at (q0,0), without the return exclusion. Equation (2) is the
implementation of `core_refined_counts`. It is a counting identity, not
an independent fast construction of the unknown canonical component.

The temporal graph has exp(O(t log(t+1))) frontiers and transitions under
the existing generator's elementary enumeration bound. Heights at width
at most N are at most (t-1)N. The DPs use O(t E(t) N^2) integer additions
and O(t S(t) N) integer storage; the counts have O(N) bits. The core
convolution adds O(N^2) integer products. Thus fixed t gives polynomial
bit complexity in N. A growing canonical period is not a small parameter
in this algorithm.

## 3. When a finite graph proves an all-width statement

Begin reverse search at every accepting configuration (q,0), q!=q0.
Generate every predecessor of nonnegative height. When (q0,0) is reached,
record it but do not expand its predecessors: a valid path starts there
and never returns. If this search finishes, the resulting finite set B
contains every configuration on every successful path satisfying (1),
at every width.

Retain only the configurations forward-reachable from the initial
configuration within B, and prohibit edges back into that initial
configuration. Every retained vertex has a path to acceptance. There
are then two possibilities:

* If the graph is acyclic, its weighted path polynomial is the complete
  E_t(z). Its largest accepted path length is the largest possible width.
* If it has a directed cycle, a path into that cycle and a path from it
  to acceptance can be joined with arbitrarily many repetitions. All
  edges add one spatial cell. There are therefore erodible fixed states
  at infinitely many widths.

These conclusions use a completed predecessor closure, not an observation
that a counting sequence has remained zero for a while. If the reverse
configuration cap is reached, the implementation reports
`configuration_budget` and makes neither conclusion. The temporal graph
is constructed first; its exponential dependence on t remains part of
the cost and is not covered by that later configuration cap.

## 4. Certified small periods and their research implication

The complete polynomials, with the constant term representing the empty
state, are:

| t | E_t(z) |
| ---: | --- |
| 1, 3, 7, 9 | 1+z |
| 2, 4, 8 | 1+z+2z^2 |
| 5 | 1+z+5z^3+5z^4+5z^5 |
| 6 | 1+z+2z^2+6z^4 |
| 10 | 1+z+2z^2+5z^3+5z^4+5z^5 |
| 11 | 1+z+11z^5 |
| 12 | 1+z+2z^2+6z^4+12z^6+12z^7 |
| 13 | 1+z+13z^5+13z^6+13z^7 |
| 14 | 1+z+2z^2+14z^6+14z^7+28z^8+14z^9+28z^10+14z^12+14z^13+14z^14 |

Thus every erodible state of width at least fifteen has primitive period
at least fifteen. This last numerical bound is limited; it is not a
proof that period is at least width for all erodible states. Nor do these
fourteen completed closures prove that every temporal period has a finite
erodible width bound.

The useful decision procedure for the proposed obstruction is now
concrete: a completed spatial graph with a directed cycle would supply
an infinite erodible fixed-period family. The small periods give a
rigorous negative answer. Any subsequent family must still be checked
against the canonical feature tables and the sixteen-zero suspension;
erodibility and a short period alone do not supply those properties.

Finally, do not replace this argument by H(x)<=period(x). That inequality
already fails for x=(1,1), with H=3 and period two. More strongly, the
erodible five-cycle through (1,1,2,0,1) has erasure times 8,7,11,10,9:
every phase takes more than a whole period to empty. The previously
proved H(R_n)<=p_n uses the special form of the canonical root.

## 5. Verification

The tests independently enumerate all Catalan states through width ten,
compare their first eight sweep powers and erasure cores against every
entry of (2), and verify that summing over cores recovers the existing
unrestricted transfer counts. They also check the all-width polynomials
through period eight, finite-prefix counts through width fifteen, and
the configuration-budget semantics.

The complete period-1-through-14 run is reproducible with
`erodible_short_cycle_audit.py`; its compact result is in
[results/erodible-short-cycles.json](results/erodible-short-cycles.json).
This audit records graph sizes, predecessor work, successful-path work,
and direct source hashes. It does not claim a general canonical complexity
bound from these finite temporal periods.
