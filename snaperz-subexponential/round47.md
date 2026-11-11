# Round 47: a concrete next target — test a reduction to ARRIVAL

Date: 2026-09-14.

**7 November 2026 budget update:** the newer
[cube-root ARRIVAL algorithm](arrival-budget-update.md) makes quadratic
switch count sufficient for the desired subexponential transfer. The
square-root budget below is historical. The threshold-counting lemma
still applies; its implementation now cleans up unused sinkless vertices
to satisfy the new solver's promise. No faithful Snaperz encoding is known.

**Outcome of the authorized component test:** [Round 48](round48.md)
constructs the logarithmic-size fixed-mass gate, but proves a linear size
lower bound for a reusable gadget supporting all masses up to n. The
private variable-mass component route is closed at the proposed size.
Shared or globally scheduled encodings remain open; the counting
reduction below is unchanged.

**Recommendation:** spend one bounded research round on whether the
scheduled Snaperz computation admits a small, faithful ARRIVAL switch
network. This is an applicability test, not an established reduction or
an endorsement of general abelianization. The counting part of the proposed
transfer is proved below; the Snaperz encoding remains completely open.

## 1. Why this target has an algorithmic payoff

ARRIVAL follows one token through a directed graph of alternating binary
switches. Gärtner, Haslebacher and Hoang give a decision algorithm with
runtime 2^O(sqrt(N) log N), where N is the number of switches. It determines
the reached destination without traversing the potentially exponential
walk. Their algorithm can produce a switching flow that is not the actual
run profile; the discussion after Lemma 11 explicitly distinguishes these.

Primary source: [A Subexponential Algorithm for ARRIVAL, ICALP 2021](https://drops.dagstuhl.de/entities/document/10.4230/LIPIcs.ICALP.2021.69),
especially Lemma 11 and the main runtime theorem.

Thus a graph encoding with N=O(n log n), constructed without knowing the
Snaperz orbit or answer, would give a concrete asymptotic opportunity:

    2^O(sqrt(N) log N) = 2^O(sqrt(n) (log n)^(3/2))
                      = exp(o(n)).

A merely polynomial graph-size bound is insufficient. The actual budget
is sqrt(N(n)) log N(n)=o(n); a quadratic-size graph would not establish
the desired conclusion using this algorithm.

This target differs from asking for an unspecified fast bridge evaluator:
the target model already has the required type of solver. The unresolved
question is whether Snaperz fits it at an acceptable size.

## 2. Exact edge counts reduce to destination decisions

The distinction between a feasible switching flow and the actual run
profile must not be ignored. The following separate reduction avoids
reading a pulse count from an arbitrary feasible flow.

**Threshold lemma.** Let G be a terminating N-switch instance, and mark one
of the two outgoing ports of a vertex. Let c be its actual number of uses.
For each integer K>=1, one can construct a destination-decision instance
G_K with

    N + ceil(log2 K)

switches that reaches its alarm sink exactly when c>=K. For K=1 the
additional switch count is zero.

**Construction.** Merge the original terminal destinations into a normal
sink. On the marked port, insert a private ripple counter with
k=ceil(log2 K) bits and initial value 2^k-K. A visit to counter bit i
toggles that bit. If its old value is zero, return to the original port's
destination. If its old value is one, carry into bit i+1; a carry beyond
the last bit reaches the alarm sink. All zero-bit exits have the same
original continuation. Initial one-bits are implemented by exchanging
that switch's initial even and odd successors.

Each marked-port traversal therefore increments the counter once.
The first K-1 traversals resume the original run with its original switch
configuration unchanged by the detour. Traversal K overflows to the alarm.
If the original run halts earlier, the modified run reaches the normal
sink. For K=1 redirect the marked port straight to the alarm. This proves
the equivalence. No other original port is modified.

A terminating run has at most N*2^N switch visits: there are only that
many configurations consisting of the token location and switch bits,
and repeating one would imply nontermination. Binary search with the
threshold lemma hence recovers c using O(N+log N) decision queries, each
on O(N) switches. Repeating for all 2N ports recovers the whole exact run
profile in a polynomial number of such queries. Any supplied binary
edge weights can then be summed with the actual counts.

**Corollary.** The ICALP decision algorithm, applied to these modified
graphs, gives exact run-profile counting in 2^O(sqrt(N) log N) time up to
polynomial factors. This is our reduction argument, not a claim that the
paper's returned switching flow is minimal. It does not require extracting
a minimal profile from one supplied flow, so it does not contradict the
paper's caveat.

`arrival_threshold.py` implements the threshold construction and binary
search against a supplied decision oracle. Its reference simulator is
used only to check small cases; no subexponential ARRIVAL solver is
implemented here. The two ports remain distinguished even when their
destinations coincide.

## 3. The precise Snaperz encoding question

The proposed encoding specification is:

* O(log n) memory bits per cell, with a stated decoding into its occupancy;
  binary or complementary representations are allowed.
* One control token enforcing the prescribed left-to-right gate order.
* Explicit transaction boundaries, auxiliary-state invariants and a
  uniform graph constructor from n. No gate or truth table may store the
  full Catalan state or the canonical phase.
* Correct guarded updates on all states admitted by the transaction
  invariant, including the absorbing reset (1,b)->(b+1,0).
* Correct initialization and termination for the canonical physical
  computation. Marked ports must count genuine physical pulses with an
  explicit decoding. If the construction instead counts canonical sweeps,
  the midpoint bit must also be recovered; p_n alone is insufficient.

The specification is **not yet a gadget construction**. In particular,
ordinary digital bit operations cannot simply be assumed implementable
with alternating switches. A read, write, comparison or reset must be
realized by the switch network itself, with its effects on auxiliary
memory accounted for. Requiring all scratch memory to reset after a call
is an additional constraint, not something to assume without proof.

The starting experiment should attempt one reusable scheduled pair-gate
transaction, with a symbolic memory invariant. It should test composition
of successive transactions, rather than just a truth table obtained with
freshly initialized scratch memory. The reset and changing pair mass are
the first obstacles to address.

The full graph-size budget counts shared control, variable-modulus
handling, all auxiliary memory, stopping logic, and pulse markers.
O(log n) storage for an integer does not imply O(log n) switches suffice
to operate on it. The desired bound must be proved from an actual graph.

## 4. Why this is not a rerun of Round 41

Round 41 rules out several explicit encodings, not every possible switch
network. The proposed specification deliberately changes their hypotheses:

| Previous obstruction | Requirement on a new candidate |
| --- | --- |
| Unary inputs and nonnegative sink counts make the gate monotone | Store values in internal bit states or complementary encodings; prove the decoder and updates |
| Independently available guarded events lose their guards | Enforce the actual schedule with one control token |
| Fixed event multiplicities force raw gates to commute | Permit state-dependent internal paths and counts; require only the prescribed compositions |
| One processor can hide the entire Catalan state space | Count every explicit switch and every auxiliary state bit |
| A feasible flow need not encode the actual trajectory counts | Use the proved threshold-decision reduction |

Falling outside a no-go theorem does not establish feasibility. The new
verified ingredient is exact counting via small threshold gadgets and a
known subexponential target solver. The missing ingredient is still the
occupancy-and-control encoding. Until that exists, this is a bounded
feasibility investigation, not a revived claim that raw Snaperz dynamics
is abelian.

This is also why a generic reversible-program compiler should not be
assumed. Broad reversible iteration problems can be computationally hard;
reversibility alone supplies no efficient iteration theorem. See
[Eppstein, The Complexity of Iterated Reversible Computation](https://theoretics.episciences.org/12313).
That result is not a lower bound for Snaperz's length-only canonical task.

## 5. First deliverable and stop conditions

The deliverable should be one of:

1. A concrete pair-gate/control gadget family, a compositional invariant,
   and an explicit size bound compatible with the subexponential budget;
   then test whether it extends to the whole scheduled computation.
2. A counterexample or no-go theorem for the stated encoding and gadget
   interface. A failed bounded gadget search rules out only its searched
   size and topology, and must not be called a general impossibility proof.

Stop this candidate if it requires a graph sized by the orbit, hard-codes
the pulse count, loses scheduling or guard information, fails to account
for exact counts, or exceeds the required size bound without another
proved algorithmic advantage. Do not build or tune a full solver first.

Other approaches checked during selection: ordinary canonical one-hole
tree grammars are already measured as orbit-sized in the newer ledger,
despite the older simulator notes calling that census unmeasured. Generic
weighted return maps and the reflection bridge retain the original period
problem. Those are not alternative leads to restart without new structure.

The persistent-cap question remains a concrete mathematical target, but
there is no demonstrated implication from its solution to fast canonical
pulse counting. It is a separate choice if the objective changes to
structural theorems rather than the current algorithmic goal.

## 6. Validation

The 17 new tests check the threshold construction on every terminating
switch graph with one or two vertices and every start vertex, randomized
five-vertex cases, exact overflow timing around powers of two, and the
binary-search reduction with simulation as its deliberately slow oracle.

```sh
.venv/bin/python -m pytest -q test_arrival_threshold.py -W error
```

No Snaperz-to-ARRIVAL reduction has been implemented, and these tests
provide no evidence that the proposed occupancy gadgets exist.
