# Exact global filters for a small number of modular pulses

The [flow grammar obstruction](flow-grammar-obstruction.md) shows why an
arithmetic word such as n+A-B' should sometimes remain an expression.
This note gives an exact check for local expressions depending on k
single-residue modular pulses. Its cost is exponential in k, polynomial
in the encoded integers, and independent of the number of time positions
apart from their bit length. It does not construct canonical histories.

## 1. Count the truth patterns, not the time positions

Let P_j(t)=[t=r_j mod m_j], j=0,...,k-1, and restrict integer time to
[L,H). For every subset J compute the intersection of its congruences.
The generalized Chinese remainder algorithm gives either an empty set
or one progression t=r_J mod M_J. Moduli need not be coprime. Its count is

```
S[J] = floor((H-1-r_J)/M_J) - floor((L-1-r_J)/M_J).
```

The empty intersection is the entire interval. All 2^k intersections
can be constructed by adding the least set bit to an already computed
subset; only 2^k-1 CRT merges are required. No residues modulo the
possibly enormous common multiple are enumerated.

If E[M] is the number of times with **exactly** truth mask M, then

```
S[J] = sum_(M containing J) E[M].
```

Upper-subset Möbius inversion obtains every E[M] in k 2^(k-1) integer
subtractions. Each count is exact. Intersections have moduli whose bit
length is at most the sum of the supplied modulus bit lengths, so the
bit complexity is 2^k poly(input size, log(|L|+|H|+2)).

Any supplied predicate on these k bits can now be checked at every
time by evaluating it only on masks with E[M]>0. Add E[M] over the bad
masks to obtain the exact violation count. The predicate's evaluation
cost must be included. Resource caps return inconclusive rather than
partially checked acceptance.

For a failed mask, inclusion-exclusion using the already computed
intersections counts its occurrences in any subinterval. Binary search
locates a genuine bad time in O(log(H-L)) such queries. The final modular
bits are checked directly. There is no probabilistic error.

## 2. This checks the flow obstruction without constructing its flow word

For a=2^r, b=a+1, and T=ab, use the two pulses A=[t=a-1 mod a] and
B=[t=b-1 mod b]. Their four exact pattern counts on [0,T) are

| A | B | Count |
| ---: | ---: | ---: |
| 0 | 0 | a(a-1) |
| 1 | 0 | a |
| 0 | 1 | a-1 |
| 1 | 1 | 1 |

All coordinate, pre-gate, output, and flow expressions in the obstruction
are functions of these two bits. Checking four cases verifies the
pointwise sweep formula over the complete exponentially long word.
The same engine rejects the false claim that the pulses never coincide,
locating their sole coincidence at T-1. The flow word still requires at
least 2^r concatenation nodes; this arithmetic check never produces it.

Temporal consistency is a separate obligation. Add the two shifted
pulses A(t+1), B(t+1), whose residues are a-2 and b-2. The four-pulse
check correctly rejects the constructed rows as successive sweeps.
This demonstrates an escape for a checker that rejects before flow
materialization, not a canonical counting result.

The implementation is [modular_pulse_filters.py](modular_pulse_filters.py).
The [shared audit](flow_grammar_audit.py) covers parameters through r=128,
including exact intersection counts, defect witnesses, and all-time
arithmetic sweep checks. It records all CRT, Möbius, predicate, and witness
work. Four tests compare arbitrary noncoprime and duplicate pulse systems
with literal enumeration, check negative interval endpoints and empty
intervals, and test huge periods and budget handling.

## 3. A sufficient condition for deterministic subexponential counting

The complete certificate interface is now implemented in
[modular_lap_certificates.py](modular_lap_certificates.py).
Supply a candidate T<=C_n,
coordinate functions x_i(t), and pre-gate functions u_i(t), each described
by a finite decision DAG. Leaves are integers in [0,n]. Tests are either
single-residue modular pulses or interval comparisons t<c, with all
integers explicitly encoded. Let g include the total encoded size.
The checker verifies supplied complete canonical certificates. It does
not discover their duration or decision programs from n.

For 0<=t<T-1, enforce the following local conditions. Apply the actual
gate to (u_i(t),x_(i+1)(t)), obtaining (v_i(t),w_i(t)). Check

```
u_0(t) = x_0(t),
v_i(t) = x_i(t+1)                    (0<=i<n-1),
w_i(t) = u_(i+1)(t)                 (0<=i<n-2),
w_(n-2)(t) = x_(n-1)(t+1).
```

These are equalities of at most three supplied functions at a time,
followed by the fixed gate rule. Shifted pulse tests replace r by r-1;
shifted interval comparisons replace c by c-1. The final-to-first sweep
at t=T-1 is checked by direct evaluations with x(0). At n=1 use the
single unchanged coordinate instead.

Split time at all interval-comparison cut points relevant to each
obligation. On each resulting interval, simplify those comparisons and
collect the modular pulses in its remaining decision DAGs. Let k be the
maximum number of distinct pulses in any one such local check, including
the range and counting checks below. There are only polynomially many
checks and intervals in g and n. Their truth counts and all local
equalities therefore cost 2^k poly(g,n) bit operations.

Also check x(0)=R_n. Count occurrences of the head value n and require
exactly one; this is a predicate on the head program alone. Count terminal
ones similarly. Range checks x_0>=1 and x_(n-1)<=1 use the same mechanism.
If all conditions hold, induction gives the actual closed root trajectory,
and the unique head-n occurrence forces T=p_n. Terminal parity supplies
the complete physical pulse count, with the usual n=1 exception.

Thus a constructor producing these programs with g=exp(o(n)) and
k=o(n), in exp(o(n)) total work, would yield a **deterministic**
subexponential counter. The parameter is the modular dependency of
each local obligation, not the union of all pulses in the certificate.
Enumerating every global truth mask would unnecessarily lose this bound.

The later [mass theorem](sparse-pulse-mass-obstruction.md) proves that
the same small-description, sublinear-dependency regime already forces
p_n=exp(o(n)), even when the moduli are unbounded. Thus an existence
theorem for such descriptions would suffice for subexponential literal
counting; finding them efficiently would no longer be required. No such
canonical existence theorem has been established.

Neither this representation theorem for true canonical histories nor
the required constructor is known. General modular interval tests such
as t mod m < r are not covered by the simple CRT intersection engine;
they must not silently be substituted for single-residue pulses.
Large decision programs or large local pulse sets still cause the
construction or verification cost to exceed the target.

## 4. Complete implementation and validation

`verify_modular_lap` checks DAG structure and bounded leaves, the initial
root, all local equations, the final-to-first sweep including its supplied
pre-gate occupancies, the unique root visit, and the terminal count.
Accepted counts are exact. A failed modular mask can produce a concrete
time and local operand values. Budget outcomes never include a period.

The [small-clock bound](interval-clock-obstruction.md) supplies an additional
polynomial-time filter: on every interval with fixed comparison outcomes,
the coordinate programs share a clock period L_j. An interval longer than
L_j repeats a full state and cannot be part of a primitive lap. The checker
reports the two repeated times without enumerating global truth patterns.
This check can be explicitly disabled for diagnostic comparisons with the
full gate verifier.

The [audit](modular_lap_audit.py) and its
[saved results](results/modular-lap-certificates.json) verify fourteen
known canonical laps, at widths 1--12,16,20, against independent midpoint
counts. The interval-based reference builder pays for every source sweep
and annotation. Its head needs p_n-1 distinct cut points, so it is not a
fast construction. Selected allocated program sizes are:

| Width | Period | Interval-program nodes |
| ---: | ---: | ---: |
| 4 | 6 | 28 |
| 8 | 30 | 233 |
| 12 | 34 | 323 |
| 16 | 466 | 6,302 |
| 20 | 470 | 7,489 |

Pulse-only descriptions at widths two, three, and four also pass, testing
residue shifts and the wraparound step. A test certificate with more than
thirty distinct modular predicates uses at most three in any local
obligation after interval restriction; it passes with an eight-pattern
budget. The implementation does not combine all certificate predicates
into a single global truth table.

The false root-prefix/three-cycle family is checked at widths 4,16,32,64.
At width 64, 906 program nodes describe
368479169875816659479009042713546948 candidate frames. The early clock
filter proves that times 64 and 67 have the same state. With that filter
disabled, the full checker independently finds the wrong sweep at time 63,
using at most two modular pulses per checked obligation. The constructor
uses only the known root-expansion prefix and a three-cycle, not a full
canonical lap.

Work reports distinguish CRT time enumeration (zero) from the number of
intervals checked, including singleton intervals. The reference constructor
has many singleton intervals and still pays orbit-scale work. Seven new
tests cover every supplied coordinate/pre-gate word, interval and residue
shifts, cyclic closure, repeated laps, malformed DAGs, the clock bound, and
budget controls. The related suite has 70 passing tests.

The [clock obstruction](interval-clock-obstruction.md) initially excluded
small common periods. The [mass-sensitive extension](sparse-pulse-mass-obstruction.md)
now closes the large-clock escape for sublinear single-residue dependency:
log p_n <= log(q+1)+O(log n+sqrt(n k log(2+n/k))). Consequently small
sparse-pulse descriptions cannot change the subexponential classification
of literal simulation. Proving they exist would instead establish the
needed period upper bound directly. Dense residue predicates, larger
pulse sets with a different verification algorithm, weighted return maps,
and direct scalar methods remain outside this conclusion.
