# Appending a particle by rotating level crossings

Use the [position sweep](../../../fuss-sweep.md) F with positive integer gap
thresholds k_1,...,k_(m-1) allowed to vary. Set B=sum k_i and let
p(x) be the last position. Append one more particle with threshold
ell>=1 and take the section where the final two particles coincide.

The first-return permutation on the parent states x is

    R_ell = F D F^(ell-1) psi,
    psi(x)= F^(-a) F_a x,       a=p(x),                        (1)

where F_a means the [right wall](../../../wall-returns.md) at a. For
h=1,...,B let Q_h induce F on p>=h by first positive return,
fixing the complement. Then

    D = Q_B ... Q_1.

All the factors inside D preserve each F-cycle. Despite their
possible long individual clocks, **a single linear pass over the
level list of a cycle constructs all its D edges and clocks**.
The parent changes cycles only through psi.

For fixed parent thresholds the packed period as a function of ell
is affine on residue classes modulo the order of F. The number of
terminal visits is periodic in ell. One need only use the lcm of
the lengths of the parent cycles encountered on a particular
section lap to certify the law throughout that residue class.

The [implementation](../../../pulse_lift_extension.py) includes the regular
and paired Snaperz counts. It can handle e.g. a threshold of
10^100+7 using the preceding particle cycles. No bound making
those cycles subexponential in a growing physical width is known.

## 1. The input and the wall

A parent state is a weakly increasing list of m positions, starting
at 0 and satisfying x_j<=k_1+...+k_j. A wall b optionally restricts
all positions to at most b. Put x_m=b as the last right neighbor,
using b=B if unrestricted. Set y_0=0 and use increasing j with
g=x_j-x_(j-1).

    y_j = x_j            if g>k_j,
          y_(j-1)        if g=k_j or (g<k_j and x_(j+1)=x_j),
          x_j+1          otherwise.

The copy test exactly identifies the output ties. For a strict
input gap the preceding output is at most x_j by the unit advance
bound. At equal input positions the earlier particle cannot advance
into that tie. A strict output rise follows in each noncopy case.
These observations also give the bounds on the output positions.

For successive starts a<c of constant output runs, the input
positions strictly between them are

    x_j = min(x_a + k_(a+1)+...+k_j, x_c).

Indeed a copy permits gap k_j, and a first shorter gap forces
equality with the following input until c. For c<m a noncopy
cannot have gap k_c. A gap above k_c requires x_c above
x_a+k_(a+1)+...+k_c. A gap below k_c makes y_c=x_c+1 at most
that bound. Thus x_c is y_c minus the bit that y_c is at most
that bound. At c=m simply use x_c=b. Starting at x_0=0 this
recovers every input, proving bijectivity.

An immediate consequence is

    p(F^(-1) F_a x) >= a,       a=p(x).                        (2)

Changing the inverse wall from a to B leaves all recovered run
starts unchanged and can only increase the final run's positions.

## 2. A single level query

For a parent input z define

    d = min {j>=0 : p(F^j z)<=j},
    u = min {j>=d : p(F^j z)=d}.                               (3)

Here d<=B. If the level at d is below d, the preceding level was
at least d, and cyclicity and the unit upward speed guarantee a
return to exactly d. Thus the wait u-d is less than the cycle length.

To check the product defining D, consider levels h increasing from
one. Until h=d-1, Q_h goes one ordinary step because the input
and the following level are both at least h. At h=d>0, the input
is at least d and Q_d lands at the first return to level d, precisely
at u. Higher factors fix this point. At d=0 all factors fix the
input. Consequently

    D z = F^u z,             p(D z)=d.

Given a cyclic list p_j of length N, **all** pairs (d,u) can
be constructed together. For each j take

    p_j <= d <= p_(j-1),        i = j-d   modulo N.

For input phase i the first crossing is exactly d. At j-1 the
level was at least d, which by the unit advance bound rules out
every earlier crossing if d>0. The intervals of i are consecutive
in an integer lift and have total length N. Empty intervals occur
on unit rises. If next[d] is the earliest index >=j of level d,

    u = d + next[d]-j.

Walk j backwards maintaining next by overwriting next[p_j]=j.
Initialize it with the first positions in the following copy of
the period. This costs O(N) integer operations with dictionary
lookup, also for traces with minimum level much greater than N.
It works on any nonnegative cyclic trace with upward steps at most
one. No wall or parent trajectory outside the given cycle is needed.

## 3. Section dynamics

Start from (x,a), a=p(x). The next state is (F_a x,a+1).
The advanced final particle is now strictly above the parent.
As long as the final two particles are separate the parent
continues by F, since its last particle is free on the right.
The final particle climbs at unit speed until its gap reaches or
exceeds ell, then waits for gap ell and copies the parent output.

Set

    z = F^(ell-1-a) F_a x = F^(ell-1) psi(x).

During the initial climb at tick t>=1 the parent is F^j z with
j=a+t-ell and the final position is ell+j. The first j>=0 when
the gap is at least ell is d from (3). No earlier negative j could
work. If j at tick one is already positive, (2) gives a level at
least a at the preceding index j-1. Since j<=a, all indices before
j fail the crossing test. Thus d applies in every case.

At the first crossing the position is ell+d. The last particle
then remains there until the step following u, which creates the
first tie. The endpoint, duration and terminal visits in (start,end]
are therefore

    y = F D z,
    clock = 1+ell-a+u,
    visits to B+ell = [d=B] (1+u-d).                           (4)

No tie can be terminal. The section includes the packed root.
Every cycle avoiding it has constant last particle r with
r>ell+max p on its parent cycle, since a non-tie tick never
decreases the final position and equality would cause a tie.
Conversely all such extensions avoid the section.

Equation (4) proves (1). At ell=1 it recovers the [wall
first-return formula](../../../wall-returns.md). In fact D psi is the
disjoint product of positive F_a returns to p=a. The same calculation
expresses each wall query by a level crossing on the full F cycle
through F_a x.

**Clock accounting.** On each section cycle the slope in ell is
the number of ties. The intercept is nonnegative since after
telescoping the last positions it is the sum of

    (u-d) + (1+d-p(y)).

These two terms count stationary non-tie steps and the shortfall
from advancing on the final copy. On the root cycle the intercept
is at least B+1 since F^(-1) of the root is the maximal ramp and
hence the edge ending at the root has d=B.

As a check, on an entire parent cycle of length N and maximum M
the sum of u is NM. Each nonempty level set in the product D
contributes one traversal of the cycle, with intermediate
permutations preserving the set of inputs. Also sum d equals sum p.
When M=B the sum of (1+u-d)[d=B] is N by the positive returns for
Q_B. These identities account for the full child domain after
removing the B-M stationary extensions of each parent state.

## 4. Computing an extension profile

In (4) the input x and the parent state F_a x do not depend on ell.
Changing ell by a multiple of the length of this parent cycle fixes
z, hence fixes d,u,y and the visits, and alters only the explicit
ell in the duration. Along a packed section lap take the lcm L
of the parent lengths used. For every positive ell' in that same
class modulo L the entire section lap agrees, including its
primitivity. The period is the same affine expression evaluated at
ell'. A sufficient common modulus over all classes is ord(F).

For example parent thresholds (1,2,3,1) and ell=10^100+7 certify

    ell = 10007 modulo 13260,
    period = 55 ell + 179,       terminal visits = 79

on this whole residue class. The modulus can depend on the class.
For the same parent at ell=4 the certificate is

    ell = 4 modulo 65,
    period = 18 ell + 59,        terminal visits = 47.

The Section class enumerates each encountered parent cycle once
and indexes its phases. Powers are modular additions. The code
charges every parent step and includes all level arrays. With
N parent states in all, the number of section visits is at most
N, the total number of parent sweeps at most N in addition to
one wall sweep per visit, and the total level work O(N).
Each sweep uses O(m) integer operations, and space is O(mN)
integers. These are arithmetic counts with hashed dictionaries.
The lcm may itself require up to O(N log(N+1)) bits. Even charging
ordinary integer bit costs, the construction is polynomial in
m, N, log(B+2) and log(ell+1). The literal low-storage variant
uses no catalogue and can cost many more sweeps.

For uniform threshold one use m=n-1 parent particles and ell=1.
For even n use m=n/2-1 with threshold two and ell=2, doubling the
resulting period and retaining the parity of terminal visits.
Width-one and singleton paired cases are immediate. The change of
coordinates and parity are proved in [the position rule](../../../fuss-sweep.md).
The full parent sets are still exponential for both choices.
