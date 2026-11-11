# Erodible cap-four cycles have a sharp width bound of twenty

**Computer-assisted theorem.** If a nonempty Catalan state is erodible
and every occupancy on its entire ordinary sweep cycle is at most four,
then its width is at most twenty. The bound is attained by the 43-cycle
through

    (1,1,2,0,2,0,3,2,0,0,2,0,0,3,0,0,1,1,1,1).

This is an all-width statement. The finite certificate is a sequence of
prefix graphs, ending with an empty graph of surviving prefixes at width
twenty-five. Exact terminal checks exclude widths twenty-one through
twenty-four. No bound on the unknown temporal period is assumed.

The distinction from the [cap-four waves](bounded-four-waves.md) matters:
those have arbitrarily large widths and periods, but are not erodible.
This theorem does not classify every cap-four cycle. It also gives no
canonical counting speedup: R_n already has occupancy n. The original
subexponential counting objective remains open.

## 1. Every cut must make contact

Write H_j(x)=sum(x[:j])-j. The existing
[contact theorem](periodic-contact-transfer.md#1-the-erasure-core-is-visible-in-the-orbits-minimum-prefix-surpluses)
states that x is erodible precisely when min_t H_j(A^t x)=0 at every
cut j. The times of these contacts need not be equal.

Let K_0 contain just the empty word. Given a finite set K_(j-1), form
V_j from all extensions u||a, where u is in K_(j-1), 0<=a<=4, and
sum(u)+a>=j. Each word has nonnegative prefix surpluses.

For x in V_j and every possible next occupancy b in {0,...,4}, sweep
x||b, including its last gate, and keep the first j outputs. If that
output y is in V_j, include x->y. This retains exactly every local
transition possible with the specified unknown next occupancy; future
updates farther right cannot change the prefix already swept.

Decompose this graph into strongly connected components. Retain a
component only if it contains a cycle and, for each i=1,...,j, at least
one of its vertices has H_i=0. Let K_j be the union of retained vertices.

**Inductive necessity.** Every length-j prefix of an erodible cap-four
cycle of width at least j belongs to K_j. The case j=0 is immediate.
For the induction step, all projected states are vertices of V_j and
their projected transitions form a closed walk. That walk lies inside
one cyclic component. Erodibility supplies every required contact on
the walk, so its component is retained. This argument requires neither
that the component be a simple cycle nor that every allowed local path
have a physical completion.

When j equals the physical width, use b=0. A Catalan sweep has final
occupancy at most one, so its extra gate against zero is idle. Thus the
same graph includes the actual terminal dynamics too.

In particular K_j empty proves that no erodible cap-four cycle of any
width at least j exists. This is a finite induction certificate, not an
extrapolation from full-state enumeration at a few widths.

## 2. Close the actual right boundary

At every smaller width j, consider all x in K_j with sum(x)=j and apply
the ordinary j-cell sweep. Keep its complete cycles and require every
cut to attain zero on the actual cycle. These are exactly the erodible
cap-four cycles at width j: necessity follows above, while sufficiency
follows from closure, the occupancy cap and the contact theorem.

In particular, an SCC merely containing each contact somewhere is not
by itself accepted as a physical cycle. Boundary closure and contacts
are checked again on the actual deterministic cycle.

The experiment initially found no such cycles at width fourteen. That
absence alone does not propagate to larger widths: the displayed
width-twenty cycle is a counterexample. The prefix certificate is needed
to exclude *all* larger widths. Likewise, staying capped along a finite
erasure computation is a weaker promise than staying capped around the
entire ordinary orbit.

## 3. Certificate construction

[capped_erodible.py](capped_erodible.py) constructs complete prefix graphs
with an explicit vertex budget and obtains their SCCs. A budget exit is
an inconclusive exception, never an empty-prefix certificate. Its terminal
enumerator records all literal sweep costs. This is a finite certificate
construction, not a polynomial-size bound for arbitrary occupancy caps.

The independent verifier and complete cycle catalogue are being added
before treating the computed bound as a verified research result.
