# Candidate next area: abelian networks and accumulated event counts

Status: the bounded applicability audit is complete; see [Round 41](round41.md).
The direct carry and drain processors violate both abelian axioms. The
proposed balanced-return criterion admits legal first-root-return words
with n uses per gate for every n>=3, although the canonical period is
greater than n. A unary nonnegative chip compiler and fixed-multiplicity
gate expansions also face proved obstructions. No compact faithful
reformulation or subexponential algorithm was obtained. These results
reject the specified constructions, not every possible abelian encoding.

## Why consider this after Round 40?

Round 40 rules out the proposed natural interval coordinates. Another
ordering without a construction is not yet a new lead. Instead, ask whether
one can compute total local activity over the canonical return without
representing its time-ordered states.

Abelian networks provide an existing mathematical mechanism for this kind
of reasoning: local commutativity supports order-independent aggregate
behavior. Chan and Levine develop intrinsic minimal-period notions for
nonhalting abelian networks. Pham gives orbit-size formulas for recurrent
rotor-router dynamics on strongly connected digraphs. These results apply
to their specified models; none establishes an algorithm for Snaperz.

Primary sources:

* Chan–Levine, *Abelian networks IV. Dynamics of nonhalting networks*,
  https://arxiv.org/abs/1804.03322.
* Pham, *Orbits of rotor-router operation and stationary distribution of
  random walks on directed graphs*, https://arxiv.org/abs/1403.5875.
* Friedrich–Levine, *Fast simulation of large-scale growth models*,
  https://hpi.de/friedrich/docs/publications/2013/RSA.pdf.
  This supplies a related least-action/odometer characterization, not a
  general subexponential runtime guarantee.

## Concrete starting equations

At edge i, a forward event (a>=2) moves one unit right. A reset event
(a=1,b) moves b units left. Let F_i count forward events, R_(i,b) count
resets with right occupancy b, and Z_i count events with left occupancy
zero. During a p-sweep return to the same state,

    F_i = sum_b b R_(i,b),
    p = Z_i + F_i + sum_b R_(i,b).

The first equation follows by tracking mass on the prefix ending at i;
only gate i changes it. The second counts its one invocation per sweep.
There are O(n^2) such event types, and counts over a primitive cycle have
O(n)-bit encodings because p<=C_n.

These are necessary balance equations only. They neither enforce a legal
execution from R nor select its least positive return. A small list of
variables is not evidence of an efficient solver, and an integer-program
formulation alone would not meet the objective.

## The actual first research question

Can these local events be realized by a compact network of communicating
processors satisfying the abelian conditions, with the canonical Snaperz
return corresponding to a precisely identified recurrent execution?

The raw gates already fail commutativity: from (1,1,1), applying gate 1
then gate 2 gives (2,0,1), while gate 2 then gate 1 gives (3,0,0). Thus
simply permitting arbitrary gate schedules is false. A faithful lift in
which commuting lifted gates project individually to these raw gates is
also impossible. Any viable reformulation would have to change the local
event decomposition and legal scheduling, and prove its correspondence.
Adding a clock or auxiliary state without proving the network axioms does
not repair this obstruction.

First derive explicit local processors, their messages, legal executions,
and return correspondence, or falsify a specified proposed construction
using two legal processing orders. Do not start with a generic solver or
an unbounded search through decorated state spaces. A counterexample to
one lift rejects that lift, not all possible abelian representations.

If a compact construction survives, the next obligations are to identify
the primitive canonical return (rather than any balanced circulation or a
multiple), apply an actual algorithm with exp(o(n)) total construction and
solution cost, and recover the midpoint observable needed for epsilon.
Knowing period alone does not finish the pulse-counting problem.

## Novelty and risk assessment

The closest ledger entries are the endpoint rotor in section 6, the failed
simple odometer hierarchy in 49.2, and the failed lcm/SNF numerology in
49.3. The proposed new ingredient is a proved abelian-network realization
and legal-execution/least-action theory. A fitted period formula, another
recursive counter, or an invariant that only checks supplied data would
repeat earlier failures.

No such realization is documented in the consolidated notes or rounds
35–40. That is a repository novelty check, not proof of external novelty.
The current evidence is sufficient to justify a bounded applicability
audit, not to call this a likely breakthrough. If no explicit candidate
passes the local axioms, report that outcome and do not silently fall back
to count fitting or larger simulations.
