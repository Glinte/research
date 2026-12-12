# Enumerating positive rise packets by two forward searches

The [backwards packet projection](rank-release-order.md) has a direct
enumerator on the packed lap. Each distinct image value uses one
ascending traversal of contacts and one descending traversal of rises.
Both run forwards on genuine packed phases. The algorithm also obtains
the packet key, its entire duration and the parity of terminal visits
inside it.

    from rank_release_dual import Dual
    table = Dual(4)
    print(table.packed(69))
    print(len(table.cache), sum(map(len, table.cache.values())))

The answer at width 69 is 1124943 pulses, period 1125011 and nine
packets. This small packet count still entails substantial work
in the recursive searches.

## Next packet

Use the full band of cuts 1 through n-1 at n >= 2. Write F for the
strict descending rise operator and H for its backwards counterpart.
The [adjunction](rank-release-order.md) gives

\[
     H(s+1)=\min\{t:F(t)>s\}.
\]

Begin with the known image \(s=F(0)=n-1\), the all-one phase.
At each image s put \(t=H(s+1)\). Then \(F(t-1)=s\) and
\(s'=F(t)\) is the very next distinct image. The packet at t
has weight \(s'-s\). The first reappearance of the all-one row
at an image is exactly at \(s=p+n-1=F(p)\), since no earlier
positive displacement can return to it. This enumerates the
positive packets without knowing p. In particular all their
keys t are in 1 through p.

## Turning the first search around

At any packed phase t the [particle reflection](peak-gap-reflect.md)
\(C_i\) reads particle j after \(i-j\) signed sweeps. It sends
\(x_t\) to \(x_{n-i-t}\). For cut i it samples particle i at t
and particle i+1 at t-1. Thus the rank gate gives

\[
       g_i(t)\le1 \quad\Longleftrightarrow\quad
       g_i(n-i-t)\le1.
\]

Indeed the reflected gap compares the old site of the upper particle
to the new lower site. An input gap zero or one in this comparison
produces an output gap zero or one, and larger gaps are unchanged.

Write \(t_1=s\), since s is a rise at cut 1. In computing H the
next \(t_i\) is the latest rise at cut i strictly before
\(t_{i-1}\). It is also the latest **contact** there. On a rise
of particle i it started separated from i+1. So the gap at cut i
at phase \(t_{i-1}-1\) is positive. If already one this proves
the claim. Otherwise it is free and the preceding contact must
be a rise, since a gap zero cannot be followed by a free gap.

Consequently \(\sigma_i=n-i-t_i\) is the **first** contact at cut i
at or after \(\sigma_{i-1}\). A strict backwards inequality becomes
a weak forwards one. Start from \(C_1 x_s\). In increasing order from
cut 2 through n-1, do nothing when the cut is already in contact.
Otherwise advance to its first contact. On finishing, apply
\(C_{n-1}\) to obtain the desired row \(x_t\).

Suppose the ascending search took d sweeps and the subsequent
descending search from t took e. Since \(\sigma_1=n-1-s\) and
\(\sigma_{n-1}=1-t\), the key and weight are

\[
    t=s-(d+n-2),\qquad s'-s=e-d-(n-2).
\]

For terminal counts let a visit at phase u mean that the last
particle is at site n-1 there. Particle n has the same site at
u and -u by reflection. The visits to remove from the descending
interval are those on \([t,s)\), equally counted on \([1-s,1-t)\).
The ascending search gives exactly the latter interval except
its first n-2 ticks. Read these by n-2 inverse sweeps from its
starting row. Subtraction is XOR for the parity bit. Over all
packets the successive intervals \([s,s')\) partition one lap.

## Cost of overlap

Each strictly later contact query uses one trial sweep and, if
necessary, a [recursive split](rank-cover.md) on that cut with
horizon \(4^n\). A root tick contacts all cuts, so no search can
skip a whole lap. Use the descending rise rule for child requests.
The n-1 possible cuts at the outermost level need not obey the
children's margin b. This costs at most one extra recursive level
and polynomial work per packet.

The [repeated-image bound](rank-release-images.md) still applies
with N(b,r) for descending rises. For the number of outer packets,
run a conceptual sequence of complete descending rise covers with
margin b from the root, clipping the last at return. When the band
is nonempty all but at most 2r+1 of these covers are witnessed by
distinct full-width origins counted by both M_b and N(b,r). They
are disjoint and can use r complete neighboring covers on either
side. Each is a concatenation of at most 2n legal free jumps on
the full band. Thus the [image comparison](rank-release-order.md)
bounds the packet count by

\[
     2n^2 (2r+1+\min(M_b,N(b,r))).
\]

For an empty band the small-width term in the recursive bound
already pays for the entire state space.

To bound the cost inside the searches, consider the descending
traversals \([t,F(t))\) for the packet keys. At any fixed phase
at most n-1 are active. Two active traversals with the same current
rank in the strict rise rule would have identical futures and hence
equal finish times, whereas the images are distinct. Waiting for
the last rise via the contact shortcut is equivalent for this
argument. The weak ascending traversals satisfy the same overlap
bound by the next cut they are waiting for, since the times
\(1-t\) are distinct. Give each family at most n labels so that
intervals with the same label are disjoint, reusing a free label
at each start in chronological order.

The ascending intervals lie in \([-p,0]\) and can be shifted to
the first lap. The descending intervals may extend past p but
there are no outer splits on the initial ramp of the next lap.
Inside either family and one label, the outer splits are therefore
disjoint intervals of the packed lap. Add this label and the
family to the recursive proof's accounting code. They cost only
a polynomial factor and restore the disjointness needed to count
distinct earlier cache entries. Thus the enumerator costs

\[
 \operatorname{poly}(n)\exp(O((n/b)\log((b+1)(r+1))))
 \left(1+\binom{n+2b}{2b}+\min(M_b,N(b,r))\right).
\]

These are cold runs of the [implementation](rank_release_dual.py)
with b=4. Power entries include the base covers. The local sweeps
are trial sweeps and split joins, including speculative ones.
Reflections, parity correction, and the final joined countdown
at cut 1 cost an additional \(O(n)\) whole-row sweeps per packet.

| n | Period | Packets | Cache rows | Power entries | Local sweeps |
|---:|---:|---:|---:|---:|---:|
| 28 | 7520 | 20 | 144 | 788 | 2834 |
| 31 | 115318 | 129 | 6304 | 37426 | 98951 |
| 34 | 8920 | 8 | 203 | 2212 | 4312 |
| 35 | 201661 | 111 | 9674 | 62916 | 190575 |
| 40 | 21606 | 30 | 742 | 6524 | 32645 |
| 50 | 439822 | 55 | 7703 | 68353 | 533515 |
| 69 | 1125011 | 9 | 13148 | 164640 | 1153729 |

Run `python -m unittest test_rank_release_dual` to check the reflection
identity at every packed phase through width 19 and every packet,
origin, endpoint and parity through width 28 at three margins. The
small outer image counts do not supply a subexponential work bound.
