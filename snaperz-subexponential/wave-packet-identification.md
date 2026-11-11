# Identify the height-wave cycle with the existing packet family

The height-four cycle is not a new family of Snaperz periods. It is a
different phase of the two-packet cycle already proved in
[packet-return-counter.md](packet-return-counter.md) and used in the
[universal-clock construction](universal-odometer.md). The initial report
overstated novelty by not checking that identification.

The independent local certificate and phase-query implementation remain
valid. The [first height-three escape](height-three-delayed-exit.md)
and its finite-horizon obstruction also remain valid. The correction is
to the claimed new cycle and new closure mechanism, not to those proofs.

## 1. An exact one-sweep bridge

Let b=3k with k>=2. The height word H_k=(322)^(k-1)32110 corresponds
to the occupancy word

    Z_k = (4,0,1) || (2,0,1)^(k-2) || (2,0,0,1,0).

Let B_b be the established primitive silent three-cycle background and
Q_b=PacketState(b,1,(1,0)). Direct gates give

    A Z_k = Q_b = (B_b+e_0)||(1,0).                     (1)

At the head, (4,0,1) becomes (3,2,0). The remaining disjoint (2,0,1)
triples become (1,2,0); the ending (2,0,0,1,0) becomes (1,1,0,1,0).
These are exactly B_(3k,0) with its head increased by one and tail
(1,0). The gates between the triples have zero left input, so their
calculation is independent of the number of copies.

The old packet theorem has exactly two section states for this cycle:

    (h,z)=(1,(1,0)) -> (2,(0,0)) -> (1,(1,0)).

Their first-return clocks are 3b-5 and 3b-4, giving primitive period
6b-9=18k-9. This is precisely the period found in height coordinates.
No additional period family follows from the eight-stage description.

If `query(k,t)` uses inverse time from Z_k, then

    A^s Q_(3k) = query(k,-s-1).                           (2)

`height_four_wave.packet_query` implements this direction and phase
adapter without constructing either orbit. It supports background
widths divisible by three; it does not claim the other two residues.
In particular it covers all the large powers-of-three packet clocks
used by `modulus_witness` in `universal_clock.py`.

## 2. The variable-height extension is already covered too

A natural continuation adds r units to the head of Z_k and appends
r zeros, with r>=0. This raises its initial height and still balances
mass and width N=3k+r+2. Write the result Z_(k,r). The same gates give

    A Z_(k,r) = PacketState(3k, r+1, (1,0^(r+1))).       (3)

The larger head changes only the first emitted value; the new final
zeros remain idle. Therefore the variable-height experiment did not
leave the existing packet model.

When r<=3k-4 the old closed-family promise holds: background width
3k is at least suffix width r+2 plus two. Its existing exact counter
costs 16^(r+2) poly(r+2,log(k+1)), including smaller power construction.
Equation (3) transfers its period and full-cycle terminal count to
Z_(k,r). This is an application of the old algorithm, not a new
subexponential theorem. Outside that inequality, (3) remains an exact
one-step identity but the old closed-family complexity guarantee does
not follow.

All these sources begin (r+4,0,1), so chi=1. Increasing the amplitude
does not bring them onto any canonical root orbit. The unsuccessful
canonical application is thus ruled out for this entire extension,
not merely absent in a finite scan.

## 3. Retained contribution and research decision

The height-coordinate implementation supplies explicit arbitrary-phase
coordinate queries and a small independent local proof of the known
cycle. The new delayed-escape consequence is that a one-height change
to a persistent height-three wave can stay within that bound for
2N-6 sweeps and first exceed it at 2N-5, for arbitrarily large N.
Consequently the exact finite-depth language stabilization successful
at height two cannot occur at height three.

Retain those results with accurate attribution to the earlier packet
counter. Do not extend amplitudes or residues as if doing so were an
unexplored canonical route. A useful next interaction identity must
address an actual canonical return or a cost-bearing auxiliary query
outside this already solved packet family.
