# Erodible cap-four cycles have a sharp width bound of twenty

**Computer-assisted theorem.** If a nonempty Catalan state is erodible
and every occupancy on its entire ordinary sweep cycle is at most four,
then its width is at most twenty. The bound is attained by the 43-cycle
through

    (1,1,2,0,2,0,3,2,0,0,2,0,0,3,0,0,1,1,1,1).

There are exactly **28 nonempty cycles and 715 states** in this class,
and the largest primitive period is **53**. The displayed width-twenty
cycle has twelve terminal-one visits. All three statements are certified
below; the maxima are not extrapolations from a small-width census.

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

## 3. Complete classification and exact long-time queries

The following table lists primitive periods, with repetitions recording
distinct cycles. Every other positive width has no cycles in the class.

| Width | Primitive periods |
| ---: | --- |
| 1 | 1 |
| 2 | 2 |
| 3 | 5 |
| 4 | 5, 6 |
| 5 | 5, 11 |
| 6 | 16, 16 |
| 7 | 16, 49 |
| 8 | 16, 43 |
| 9 | 16, 21 |
| 10 | 16, 16, 21, 50 |
| 11 | 16, 42, 53 |
| 12 | 42, 50, 53 |
| 13 | 42, 43 |
| 20 | 43 |

The [catalogue](capped_erodible_catalogue.py) gives a representative and
terminal-visit count for every cycle. It is compared exactly with the
complete graph construction, rather than supplied as an assumed list.

`advance_capped_erodible(x,T)` validates the Catalan input and returns
None outside the class. The empty word is handled separately. For an
accepted state, it returns its exact endpoint, elapsed time, primitive
period, terminal-one count, and visit parity. A fixed 715-sweep catalogue
initialization builds the index once. Subsequent queries use no source
sweeps: reduce T modulo the known period, count whole laps and inspect
at most 52 remaining observations. Input validation is linear coordinate
work; integer arithmetic depends on the bit length of T.

This is an exact powering algorithm for a completely classified finite
domain. It is not a large-width canonical reduction. A capped interval
of a larger erodible orbit need not remain capped, and the theorem gives
no uniform bound on the duration of such an interval. The prefix sets
K_j are necessary for a *whole capped erodible cycle*, not filters that
may reject arbitrary transient capped phases of canonical orbits.

## 4. Independently checked finite certificate

[capped_erodible.py](capped_erodible.py) constructs complete prefix graphs
with an explicit vertex budget and obtains their SCCs. A budget exit is
an inconclusive exception, never an empty-prefix certificate. Its terminal
enumerator records all literal sweep costs. This is a finite certificate
construction, not a polynomial-size bound for arbitrary occupancy caps.

The [independent verifier](capped_erodible_audit.py) reconstructs every
edge using a separate internal-sweep/final-gate calculation. It checks
the proposed component partition by forward and reverse reachability,
then verifies that the quotient is acyclic. Thus it does not trust the
constructor's SCC routine. It recomputes every contact test and checks
the retained set exactly before extending it to the next width.

Across the 25 levels there are 865,010 candidate vertices and 1,097,544
edges. The last graph has 173,978 vertices. Its only cyclic component
has 57,898 vertices, and none touches surplus zero at either cut 24 or
cut 25. It is therefore discarded, giving K_25 empty. The complete
retained-prefix counts, graph hashes, component contact failures and
closed-cycle catalogue are in the
[saved certificate audit](results/capped-erodible-four.json).

Construction evaluates 4,325,050 extended-prefix sweeps and 89,625,905
gates. Independent edge verification uses 17,060,171 internal gates and
4,325,050 boundary trials; SCC and contact work is recorded separately.
Closing all smaller right boundaries takes 6,909 ordinary sweeps. These
are explicit finite proof costs, not a claimed canonical speedup.

Additional independent checks:

* At cap three the same construction becomes empty at depth six and
  reproduces exactly the five known nonempty erodible tail cycles.
* A full enumeration of all 290,511 Catalan states through width twelve
  agrees with the new catalogue. This check uses independent scalar
  sweeps and actual terminal erasure to test erodibility, rather than
  the graph's contact masks.
* Every catalogue representative is replayed independently and erased
  to the empty state. Long-time queries at all 715 phases agree with
  independent cycles, including exact terminal counts.
* Six tests include incomplete-budget rejection, deliberately corrupted
  graph certificates, long-power composition, nonerodible silent waves,
  and a capped erasure path whose ordinary orbit escapes the cap.

Reproduce with:

```sh
python -m unittest test_capped_erodible -v
python capped_erodible_audit.py
```

The saved audit includes source hashes. Initial exploratory catalogues
and prefix probes are disclosed separately from its fresh work counters.
This closes the cap-four **erodible** classification detour. The complete
cap-four domain and the original canonical counting problem remain open.
