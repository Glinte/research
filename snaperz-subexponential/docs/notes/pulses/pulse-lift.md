# One corner equation for the ordinary, pulse and paired clocks

Take m positions w, weakly increasing with 0<=w_j<=kj, indexing
from zero. There is a family G(k,s) of permutations on these words
for 1<=s<=k+1, specified by a single delayed corner test. It gives

* G(1,1) equal to the ordinary sweep A on particle positions.
* G(k,k) conjugate by a site diagonal to the [position sweep](../../../fuss-sweep.md)
  F_k for every k. This preserves the packed root.
* G(k,2) equal to the inverse of the [pulse step](../../../pulse-extension.md)
  B_k after adding j to each position. This also covers k=1.
* G(2l,l+1) conjugate to two layers of the [paired binary rule](../../../paired-layers.md)
  with the OR control extended to the preceding 2l bits.

In general G(k,s) is conjugate to the **inverse** of G(k,k+2-s)
by an explicit time reflection fixing the packed root and preserving
terminal counts. The paired case k=2, s=2 is at once the central
reflection, the position sweep on a site diagonal and the inverse
pulse step. Different offsets need not have the same period. For
example m=4, k=4 gives packed periods 89, 36, 12, 36, 89 in order
of increasing s.

This is a spacetime identity. The [constructor](../../../pulse_lift.py)
evaluates every requested intermediate tick, so there is no
subexponential canonical count from it alone.

## 1. Corner bits and the guard

Write M(i,j,t)=[w_j(t)<=i]. Use the fixed boundary M=1 at j<0,
M=0 at j>=m. For 0<=j<m let M=0 at i<0 and M=1 at i>=b=k(m-1).
Use the following flip condition at all other sites. The bit
M(i,j,t+1) is M(i,j,t) XOR the conjunction of

    M(i-1,j,t+1) = 0        M(i,j-1,t+1) = 1
    M(i+1,j,t)   = 1        M(i,j+1,t)   = 0
    M(i-k,j-1,t+s) = 0.                                        (1)

The first four entries are the usual free-corner tests on a
monotone path. The last entry is the guard. All equations have
a unique solution for t>=0 given row zero. To compute a bit with
output time T=t+1, increase T+i+j, breaking ties by increasing T.
The last test has strictly smaller sum even when s=k+1. Both
remaining ties use the previous row.

Every row preserves the monotone path. Along i a one after the
update requires that its right neighbor was one before the update,
and then the latter cannot fall. Along j a one retained or gained
by rank j+1 requires rank j to be one after the update. More
explicitly, an old one at rank j+1 forbids rank j from falling
and a new one requires rank j to be one. Also the bits i>=kj
stay one by induction in the same evaluation order, since their
guard bits are one. This proves that the maps preserve the domain.

The previous row can be recovered in decreasing i and decreasing j.
All the guard tests are at times already known or computed forwards
from the current row. Thus the finite map is injective, hence a
permutation. Histories extend to all integer times. For an interval
of length r containing zero, filling complete cones uses
O((r+b+m)bm) Boolean operations for b>0. Width m=1 is immediate.

An equivalent cumulative recurrence is useful. Put Y_i(t)=# {j :
w_j(t)<=i}, taking 0 for negative i and m for i>=b. For 0<=i<b set

    u = Y_(i-1)(t+1)                 C = Y_(i-k)(t+s)
    a = max(u-1,C)                   r = Y_i(t)-a.

Then

    Y_i(t+1) = Y_i(t)       if r=0,
               Y_(i+1)(t)  if r=1,
               Y_i(t)-1     if r>=2.                             (2)

Indeed u<=Y_i(t) by the right-neighbor test. Also C<=Y_i(t+1)
by propagating the right-neighbor test backwards s-1<=k times
and then moving right if needed. If C>Y_i(t), the bit at rank
Y_i(t) would have to rise despite a blocking guard. Thus a<=Y_i(t).
For fixed i, processing the corner tests by increasing j moves the
column count down by one when its last one has rank >a. Otherwise
it either cannot move (count a), or fills up to Y_(i+1)(t)
(count a+1). This proves (2). The offset s=k+1 may require the
bit-level order in (1). For k=s=1, C=u, giving exactly the
ordinary adjacent-pair gate with incoming occupancy Y_i(t)-u.

## 2. A reflection through the sum of rank and site

Define the partner history by

    N(i,j,t) = M(i,j,m-1-t-i-j).

The right-neighbor test in (1) shows N is nondecreasing in i.
The test at the preceding rank shows N is nonincreasing in j.
The fixed path boundaries are unchanged. Substitution in (1)
uses the same four neighbors, switches the two times of the
toggled bit, and changes the guard offset to k+2-s. Applying the
formula twice recovers the original history. Thus at time zero
this is a bijection reversing the two permutations.

Starting at the packed root, Y_0 can decrease by at most one per
step by (2). Hence M(0,j,m-1-j)=1 for each j. This makes N at
time zero the packed root too. The terminal test w_(m-1)=b is
the complement of M(b-1,m-1,t), so the change of coordinates
also reverses its temporal trace up to a constant shift.

## 3. Recovering the position and pulse sweeps

At s=k take U(i,j,t)=M(i,j,t-i). It is again a monotone path,
by the same right-neighbor test. Its update uses

    U(i-1,j,t)   = 0        U(i,j-1,t+1) = 1
    U(i+1,j,t+1) = 1        U(i,j+1,t)   = 0
    U(i-k,j-1,t) = 0.                                          (3)

Process j in increasing order and i in decreasing order. Denote
the input and output positions by x_j and y_j. Rank zero stays
at zero. For rank j>0 the old boundary bit at i=x_j can fall
if and only if

    x_j - x_(j-1) < k,        x_(j+1) > x_j,

taking x_m=km. The remaining requirement y_(j-1)<=x_j holds
because an earlier particle advances by at most one and cannot
advance out of a tie to its right. A fall at i=x_j gives y_j=x_j+1.
At the fixed boundary x_j=b the first inequality cannot hold.
If the fall fails and x_j-x_(j-1)>k, the guard blocks the rise at
i=x_j-1 as well, so y_j=x_j. In all remaining cases the rise
propagates down to y_(j-1), producing y_j=y_(j-1). This is F_k.

The path change is injective since an entire future under F_k
recovers M by sampling U(i,j,t+i). By finite cardinality it is
bijective. Given x at time zero under F_k, the corresponding
G(k,k) position of rank j is the first r>=0 with

    (F_k^r x)_j <= r.

This follows from the one-step advance bound. In particular
the packed root is unchanged, and the terminal test has just
a constant time shift.

Reflecting this history as in section 2 gives the G(k,2) path

    N(i,j,t) = U(i,j,m-1-t-j).

At time t the corresponding strict positions are therefore exactly
the [pulse coordinates](../../../fuss-sweep.md#4-changing-the-times-sampled)
of the F_k row at m-1-t. The pulse direction is reversed. This
proves the identification with B_k inverse for all k.

## 4. Even k and a control of length k

At k=2l, s=l+1 sample

    P(i,j,r) = M(i,j,floor((r-i-j)/2)).

This gives monotone paths for the same reasons. In the step from
r-1 to r only the corners i+j=r modulo two are updated. At each
such corner all five tests in (1) are exactly on row r-1 of P.
In particular the guard has this time because 2s=k+2.

Represent the path by a binary word of length (k+1)m with ones
at the strict positions j+w_j. Changing a free corner exchanges
a particle and a zero at sites i+j and i+j+1. Indeed a flippable
corner puts particle j at one of these two sites, with the
neighboring particles outside the pair. Conversely a pair 10
or 01 there gives these conditions, taking j to be the particle
rank counted from zero. The guard says the preceding particle
is strictly after i+j-k-1. Equivalently, one of the preceding
k bits is one. When j=0 the guard forbids the swap. Pairs beyond
the last allowable site cannot move an extremal particle farther
right, since then its predecessor is at least k+1 sites behind.

Thus the step is a parallel layer of controlled swaps. It is an
involution because the preceding k sites consist of complete
pairs of that layer, with external zeros, and each pair preserves
its OR. Sampling at r=m is injective since the layers determine
all P and hence all M. The binary paths are equinumerous with the
original domain and two layers give one tick. At the packed root
the time samples at i=0 lie between zero and m-1-j, so the sampled
row too is packed. The next layer starts bonds of parity m-1.

Run `python -m unittest pulse_lift_tests`. The checks use independent
position, pulse and ordinary sweeps, both offset directions,
inverse reconstruction, and the OR-controlled pair action.
