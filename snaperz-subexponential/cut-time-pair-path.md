# Two involutions for a half lap at any even mass cut

Let n=m+k with m,k positive and even. Use the alternating even
sectors and pair consecutive J steps at rank m from the start of
each run, as in the [block rule](cut-time-native-blocks.md).
This refines the [release section](cut-time-releases.md) by
retaining **every** J pair, including pairs that leave particles
joined. The packed period and terminal count are computable along
one path between fixed points. One involution merely swaps two
integers and applies independent reflections on the two sides.
The other needs at most one smaller primitive excursion and one
parallel suffix power. At k=2 the section has exactly one ordinary
native width-m state for each of its entries, with a unique lift.

The [implementation](cut_time_pair_path.py) shares the lower and
upper tables of the release algorithm. This bounds construction
in terms of the number of visited entries. A uniform subexponential
bound on this path and those tables remains open.

## Physical boundaries

Use the triple (y,e,z) of the [first return](cut-time-releases.md).
Here y is the width-m projection, r is its last occupied site,
e is the number of additional particles at r and z the suffix
strictly after r. A positive e is added to the last pile of y
when recovering the row. The two sets of boundaries have the
following exact coordinates.

| Boundary | Native y | e | Aligned parked z of mass k-e |
|---|---|---|---|
| Before a pair | next isolated step D | even and >=2 | arbitrary |
| After a pair | previous isolated step U | even and >=0 | positive head |

In the second line the test on y means that the last pile has size
at least two. The last site r in either lower state finishes a
good pair or is the unpaired head. The positive pile at r ends an
even cumulative mass, so the two coordinate domains assemble with
no other constraint. A proposed lower D with e>=2 is suppressed.
On the next step parity forbids movement, giving the second J.
Conversely a first J has the allowed movement parity and therefore
an even excess, necessarily positive. After a pair, the last two
lower particles are joined and the two injections give z a positive
head. Conversely these facts rule out a previous D by the join
and a previous U because a fall would have cleared site r+1. The
even excess fixes the parity for the second J. This proves both
tests.

Use the [shared-particle reflection](peak-gap-reflect.md)

    C = D_n A_n^(m-1),        K_j = D_j A_j^(j-1),

where D on a word denotes particle retiming. It reverses the sweep
and preserves the site r. The left projection transforms by K_m
and the auxiliary right word (1+e)||z by D. At rank m it reverses
the whole motion word, so C exchanges the two boundaries.

Here is a sector check for this use of C. Rank j in the image is
sampled at original time m-j. At each even j this offset is even.
The gap from the preceding odd particle in the image is the old
even particle's gap after the odd particle has moved. Thus it is
one precisely at a U and zero otherwise. The split crosses a good
pair by the movement parity. The even motion reverses and still has
that parity. These conditions suffice for the sector by the
[native pair test](native-arch.md#1-one-walk-for-each-pair-of-particles).
Indeed they keep each pair of particles in the same pair of sites,
and an even rank cannot finish a positive left pile since its forced
J requires another particle there. The same proof for K_j at even
width j shows that it preserves each sector.

## Two involutions

From an after-pair boundary x run forward to the next before-pair
boundary w, allowing zero steps. Let I x=C w. In this interval
there is no J. If e>0, follow U steps until a D is proposed. If
e=0, use the [advance and deposition rules](cut-time-releases.md#the-first-return-procedure)
and then take the same U steps. These instructions also compute
the duration and every pre-sweep terminal visit. Reversing the
interval gives the corresponding interval from C w to C x, proving
I^2=1.

The second involution J sends x to A^2 C x, the result of taking
the pair at C x. Thus J I is exactly the return from one after-pair
boundary to the next. The letter J in a motion word always denotes
one suppressed step.

To see the product form of the second involution, remove two
particles from the last pile of y to obtain the width-(m-2)
projection u. This is native or empty, and y is encoded exactly
by u and r. For m>2 the allowed r range from the last site of u
to m-2 in strides of two, since the double pile can be added at
any such site with the correct parity. For m=2 use r=0.

On the right use the [drain code](frontier-retention.md) with
triangle B and its inverse V defined by

    B(b||w) = b || A^(-1) B(w),     B(())=(),
    (a,c) = V D z,                  rho = V A D B.

Then J is exactly

    (u,r, e,a-2, c)   ->   (K_(m-2) u, r, a-2,e, rho c).            (1)

The left claim follows from A^2 C=D_n A_n^(m-3) at shared rank
m-2 and from the two J steps keeping the last pair joined at r.
For m=2 the left part is constant.

For the right claim put L(v)=A(v+e_0), and write D z=(a,v),
so c=V A v. The number a is the initial positive run length of z,
hence even and at least two. By [creation](family-reversal.md),

    D((1+e)||z) = L^(1+e)(0 || D z)
                = (1+a) || L^e(0 || A v).

The two J steps change the excess from a to a-2 and give the right
suffix L^(e+2)(0 || A v). Since D L adds one to the head after
applying D, the new drain code is

    (e+2) || V A D A v = (e+2) || V D v = (e+2) || rho c.

This proves (1). In particular a fixed crossing requires exactly
K_(m-2) u=u, a=e+2 and rho c=c.

The right coordinates in (1) have a simple domain. Both scalars
are nonnegative even and c is any parked word with even entries,
width n-r-2 and mass k-e-a. To check this, D sends an aligned
parked word to a staggered one. On each Catalan factor this is
the sector check above followed by an odd power, with the
[additional preceding mass shift](reflection-fixed-points.md)
even. Applying V reads an even head and then sweeps the aligned
tail to a staggered one. Conversely B on even entries builds a
staggered word by the inverse rule. All these operations preserve
the suffix bounds. The head a>0 guarantees a positive initial
factor and the scalar mass bound is precisely the remaining
parked condition.

## Counting on the packed path

For a motion edge from x to I x charge the actual forward interval
x to C I x. For a crossing from x to J x charge C x to J x.
Durations agree in either orientation, but raw terminal counts
can differ. Let f test the final cell and set

    b(x) = sum_(j=1..k-1) f(A^(-j) x).

The reflection samples the final particle k ticks earlier, so
b(C x)=b(x). If the edge goes from x to y and has forward visit
count v, the opposite orientation has count

    v + b(x) - b(y).                                          (2)

Indeed the reflected interval samples the original observations
from time 1-k through time H-k for duration H, versus 0 through
H-1 originally. The two boundary sums give (2) also for H<k.

Start at packed phase t=2 ceil(k/4). Use the vertex

    x=(R_m, k-t, 1^t || 0^(n-1-t)).

For k=2 mod 4 the crossing is fixed there. For k=0 mod 4 the
zero-duration motion is fixed there. This follows from the
root expansion and the reflection of phase t to k-t. The initial
correction b(x) is zero by the root ramps.

Charge this first fixed edge once, alternate the two involutions
and stop at the next fixed edge, also charging it once. Charge
each nonfixed edge twice. Indeed in a finite graph of two
involutions a component with a fixed edge is a path, possibly
one vertex. The alternating traversal reverses at the far fixed
edge, crosses every interior edge back and reaches the initial
fixed edge. Consecutive motion and crossing steps join in physical
time, and the composed return visits each vertex once before
repeating. Thus the sum of charged durations is p_n. For visits
use the same multiplicities and **subtract b of the far vertex**
by telescoping (2). In particular only the far fixed edge and
this correction are needed for parity.

## Contraction by two particles

For k=2 every after-pair boundary has e=0 and z=11 padded by
zeros. The projection is bijective onto the native post-U rows
of width m. These have cardinality binom(3m/2,m/2)/(m+1), since
there are as many U steps as D steps on each native lap and no
other letters at the last rank. This is a further contraction
after [deleting one peak](even-peak-contraction.md) using the
smaller section.

The free part is exactly the [ordinary matching](peak-gap-match.md)
on width m. In its notation I=K_m tau mu sigma. Follow the initial
D run, one primitive excursion of length 2h, then the U run up
to the next D. The two J steps apply the stopped sweep twice
on the lower row. Visits on the free part are precisely h when
the excursion is based at m-1 and zero otherwise.

The number of fixed motion edges is

    sum_(K_m w=w) (max_t p_m(A^t w) - p_m(w)),                    (3)

over native lower rows. Indeed the fixed match after advancing
by sigma is an excursion symmetric under K_m. Its unique midpoint
is a fixed row. Conversely for each fixed w and each level above
its current last position up to the orbit maximum, the nearest
visits to that level in both time directions enclose a unique
symmetric primitive excursion. Applying inverse sigma to the
target of the opening U recovers the after-pair vertex. Formula
(3) still requires the maxima on the lower cycles.

Run `python -m unittest test_cut_time_pair_path`. The tests check
both involutions and the visit correction on all native loops
through width ten, the two-particle contraction through width twelve
and the packed count at all even cuts through width 24.
