# Exponentially many foreign states with the even sector and a long root prefix

Let b be any k-bit string. For each even n with

    n >= max(28+8k, 22+16k)

the [constructor](orbit_lift_endpoints.py) gives three words X(b,e)
with e in {empty,0,1}. All 3*2^k words are distinct. They satisfy
the following promises simultaneously.

* They are Catalan, erodible, and in the staggered even sector.
* They have both root colors zero and start with a root of
  width H>=18, a head H followed by H-1 zeros. In particular
  they belong to the [sixteen-cell section](section-prefix-recognizer.md)
  itself. H is at least half the entire width.
* **At most one of the entire family is canonical.** If the physical
  midpoint bit is supplied, at least 2^k individually certified foreign
  examples can be generated with that bit alone. For epsilon=0 take
  e=0. For epsilon=1 take e empty or e=1.

Consequently even the joint erodible, sector, color and section promise
contains 2^(n/16-O(1)) **foreign** states. This resolves the unrestricted
promise-size question in the [sector-filter note](joint-sector-filter-obstruction.md).
It does not guarantee survival of an additional supplied automaton.
No orbit-growth assumption is needed, and the number of foreign states
is proved without computing epsilon. The individual choice with a
guarantee uses that bit. The result gives no time lower bound on
canonical counting.

## 1. Local reflection in alternating layers

At width r=2m write rho for the [rank retiming](facilitated-sweep.md)
to B=VU, with U using the odd one-based gate indices first. Let
D be [particle reflection](crossing-duality.md) and K=A^(1-r) D.
The offsets a_i for one-based ranks, keeping a harmless delay on
the immobile first particle, are

    a_(2j+1) = m-j,       a_(2j+2) = m-1-j,        0<=j<m.

Then rho K = V rho. Indeed the site of rank i in rho K w equals
its site in A^(r-i-a_i) w by the [reflection formula](reflection-bridge.md).
For even i the exponent is a_i and V leaves the site alone.
For odd i it is a_i-1 and V rho = U rho I leaves that site alone
in U. Here I=A^(-1).

Take a V-fixed gap state Z and define

    w = rho^(-1) Z,       z = A^m w.                       (1)

Then K w=w, hence D w=A^(r-1) w and A D z=z. To compute z directly
take rank i from B^(m-a_i) Z. This takes O(r^2) small-integer work.
Crucially, a zero-depth contact of rank i at round s in B^s Z
occurs in A^(s+a_i-m) z. Thus a uniform local contact bound in
the alternating coordinates suffices even though the ordinary
contacts have different time offsets.

## 2. A binary family of V-fixed states

Use [paired layers](paired-layers.md). Mark j sits at 3j-d_j,
with j beginning at zero. Form the list d by taking the block

    (0,2,0,2)

once, then k blocks selected by b in order, and optionally the
one-entry tail e. The choices in each block are

    0 -> (0,2,0,2),    1 -> (1,0,2,4).

Thus m=4+4k+length(e). We have d_0=0 and 0<=d_(j+1)<=d_j+2,
so these are strictly ordered 2-Dyck marks. Lift at bond phase 1
to obtain Z. It is injective by the paired decoding. The ordinary
state w in (1) has good pairs starting at parity 1-m modulo two.
Consequently z is staggered, with positive even head and terminal zero.
For clarity, the equal-time pair sampling with offsets m-1-j on
both particles of a pair is V rho. V preserves each lifted phase
image, since it is the paired swap at the opposite phase on that
image. Hence the phase test is the same for rho.

Two finite local properties hold on every length.

1. V fixes Z.
2. Every one of the 2m ranks has zero depth in at least one of
   Z,B Z,...,B^8 Z.

Here is the complete size justification for the certificate. In
zero-based depth coordinates the initial pair at mark j is

    d_j, d_j+1-[C_j>0][3j-d_j even],
    C_j=2+d_j-d_(j+1),       d_m=0.

Each disjoint rank layer has radius one in these depths. For any
target rank, sixteen layers therefore need at most 33 consecutive
initial ranks, meeting at most 17 consecutive pairs. Including one
further d for the initial pair formula uses at most 18 marks.
Their interval meets at most six four-mark blocks and possibly the
tail. Retain all intersected blocks and the tail if reached, keeping
either true endpoint when reached. If trimming on the left, put
the fixed initial block before the retained blocks. The origin of
each retained block changes by a multiple of four marks, preserving
both parity tests. If the true right endpoint is not reached, any
new boundary lies outside the needed dependencies. If the tail alone
is reached retain the mandatory starting block as well. This gives
a test on at most eight blocks including the mandatory first one.
The same bound covers the single V test.

The routine `certificate()` checks all

    3 (1+2+...+2^7) = 765

such words using actual gap toggles, not a bulk approximation.
Every V is idle and the largest first contact time is eight rounds.
The proofs lift the finite check to all k.

## 3. Isolation, erodibility and the canonical exception

Let H=n-r. Use

    X = R_H || z.

The width bound ensures H>=18 and H>=r+2, and H is even. The
staggered sectors concatenate because the pair at the join consists
of zero and an even integer. The pile width is recoverable from the
head, and the remaining map in (1) is injective. This proves all
distinctness claims, including between different tails.

For 0<=t<=H-2 the two factors evolve independently under A^t and
under I^t. In the forward root ramp the last cell stays zero
through those sweeps. In the [inverse ramp](canonical-loop-markers.md)
the last cell before each inverse sweep is likewise zero, so its
inverse boundary gate is idle. Thus every suffix rank attains zero
depth in the full orbit by its certified time in [-m,8]. Every
prefix rank attains zero depth after H-1 sweeps. At this last
sweep the new terminal singleton of the root block can pull from
the suffix, keeping its own site H-1. Equivalently, every proper
prefix cut attains zero surplus somewhere. The
[contact criterion](periodic-contact-transfer.md) proves erodibility.

By the [isolated-head reflection theorem](depth-surgery.md), a
canonical X=A^t R_n with 0<=t<p_n would have to satisfy

    2t = p_n+r.                                             (2)

Indeed the suffix mass is r, its initial zero gap is H-1>=r, and
A D z=z. At most one nonroot word with these properties occurs
over the entire canonical lap. For different r<r' the two times
would be separated by (r'-r)/2 steps while the head would have
to lose r'-r units. Equal r forces identical phase. This proves
the advertised numerical foreign-state bound.

By (2) the midpoint would be I^m X, ending in I^m z=w. The final
particle has offset zero in rho, so its terminal bit is read from
the last gap of Z. With empty tail the last d is 2 or 4 and this
gap exceeds one. Tail 0 gives the last index j even and d_j=0,
hence gap 1. Tail 1 gives gap 3. Thus exactly the tail-0 family
requires epsilon=1. This gives the individual construction from
one supplied bit. Also, by the alternating sectors, (2) requires
p_n/2 and m to have the same parity.

Run `python -m unittest test_orbit_lift_endpoints` for the local
certificate, all-width ingredients on finite controls, ordinary
sweep contacts, independent reflection and retiming checks, and
the canonical exception test on complete even laps through n=42.
