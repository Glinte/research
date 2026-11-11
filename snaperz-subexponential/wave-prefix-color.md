# One singleton cannot connect a traveling wave to the canonical cycle

Let W_n(t) be any phase of the explicit cap-four wave, n>=5. Then

    eta(1 || W_n(t)) = 1.                               (1)

The four-coordinate invariant eta is zero on the canonical root and is
preserved by every ordinary sweep. Consequently no ordinary iterate of
any state in (1) is canonical. This includes every unsupported singleton
arrival in the [wave absorption rule](wave-arrival-absorption.md), not
just the phases which remain in the silent wave family.

This closes one specific attempt to turn the solved wave into a canonical
return problem. It does not exclude longer incoming prefixes; those can
occur in the known canonical wave intervals. It also does not assert
that the states in (1) are nonerodible.

## Proof from the wave's head

Write the first three wave occupancies as (a,b,c). The
[explicit wave formula](bounded-four-waves.md#1-the-initial-state-and-exact-endpoint-formula)
gives, at every phase,

    a>0,       b in {0,2,3},       b=0 implies c>0.       (2)

During outbound motion the first phases have head pairs (3,2), (2,2)
and (1,2). After the front passes the head, its first three cells agree
with one of the three background phases (2,2,0), (1,2,2), (3,0,1).
The width-four background replaces (1,2,2) by (1,2,1), which still
satisfies (2). During reflection and return, adding a unit at position
at least two cannot spoil (2). The two phases with the packet at
position one have background phase zero or one, so they change b from
two to three. At position zero they change only a. These exhaust the
displayed wave formula, including n=5.

For the prepended state (1,a,b,c,...), the proved four-cell formula is

    eta=0 iff (b=1 and a>0) or (c=0 and (a=0 or b=0)).

Each alternative is excluded by (2), proving (1). No period discovery,
erasure classification or extrapolation in n is used.

The dedicated test checks all phases through width 100, including both
accepted and rejected arrival phases, and checks eta again after a sweep.
The general statement follows from the head analysis above.
