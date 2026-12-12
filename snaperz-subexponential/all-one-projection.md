# The first loss of a mass projection from all ones is uniformly bounded

Let n=m+k, with m>=2 and k>=1, and let pi_m keep the first m
particles in width m. Start at O_n, the all-one state. Put

    L(m,k) = min { t>=1 : pi_m A_n^t O_n != A_m^t O_m }.

**Theorem.** L(m,k)<=919 at all widths. Equality holds exactly at m=17
and k in {2,4,6,10,14}. In fact

    L(m,k) = L(rep(m),min(k,16)),
    rep(m) = m for m<=17, otherwise 32 + (m mod 32).

For m>=18 the sharp upper bound is 506. At m=1 the projection is
constant and there is no disagreement.

This also gives a complete test for the canonical cycle projecting
ordinarily after its initial k forced stalls, up to and including the
next full root. Exactly **nineteen** pairs pass. The table gives all k
at each successful m and the resulting ordinary periods in that order.

| m | k | p_(m+k) |
| --- | --- | --- |
| 2 | 1, 2 | 5, 6 |
| 3 | 1 | 6 |
| 4 | 1, 2 | 13, 14 |
| 5 | 1, 2 | 14, 28 |
| 8 | 1, 2, 4 | 31, 32, 34 |
| 9 | 1, 2, 3 | 32, 64, 34 |
| 16 | 1, 2, 4 | 467, 468, 470 |
| 17 | 1, 2, 3 | 468, 936, 470 |

This extends the [one-particle criterion](canonical-root-extension.md)
to many simultaneous additions. For example width 12 projects this
way to 8 and 9 although neither 10 nor 11 works. The restriction
to a specific starting state is important. Other phases on the
canonical orbit admit [far longer intervals](native-projection.md).

## Detecting the first disagreement and the root

Use [the two-cut product](two-cut.md), starting at (O_m,O_(k+1)).
During agreement the first loss of both cuts occurs at some step g,
with upper input y and j=y_0-1>0. The lower orbit starts falling from
position m-1. Let r be the site at the bottom of this descent. It
falls m-1-r times and then rises. Hence

    L = g + m-1-r.                                         (1)

The first failed rise is stopped by the j extra particles. Throughout
the descent the suffix beyond site m-1 evolves independently with mass
k-j. Consequently the full state just before disagreement is R_n if
and only if r=0 and j=k. An earlier root during agreement is impossible,
since the step out of a full root always stalls the m-th particle.

For the root-started orbit, the first k sweeps leave its projection
fixed at R_m. The next m-1 sweeps are the entire lower expansion from
R_m to O_m. Thus r=0 and j=k are exactly the claimed extension test.
When they hold,

    p_n = n-1 + L-1 = n+L-2.

All terminal visits occur from time zero at O_n through time g-1,
and are the terminal bits of y. There are none later in the descent
or before the next all-one state in the expansion. Their parity gives
epsilon, so the [implementation](all_one_projection.py) also computes
the physical count on every successful case.

## Reducing the retained width to a finite certificate

The certificate checks g, j and the offset m-r together. First assume
1<=k<=16. Write W=A_16^435 O_16. Directly sweeping sixteen cells
verifies the following facts.

    W = (2,0,4,0,0,1,1,0, 2,0,2,0,2,1,1,0).
    A_16^t O_16 ends in zero for 1<=t<=435.
    Its head is two at t=1,5,15,435.

Therefore throughout those 435 ticks a leading block of sixteen
initial ones has no effect on the remaining cells. This is the same
isolation used for [unimodal kernels](unimodal-return-kernels.md).

For m=16h+d with 2<=d<=15, the computation on m=d already finishes
by tick 55 for all sixteen k. The isolated final d cells contain the
last particle throughout. Prepending 16h ones preserves g, j and m-r.

For d=0,1 and h>=2 the exact state at time 435 is W^h concatenated
with d ones. To handle arbitrary h>=7, write

    W^h || 1^d = P || B^q || S,
    P=W^6, B=W^2, S=W^a || 1^d,    a in {1,2}, q>=0.

Stream the gates through P starting with carry zero and discard the
first emitted zero. This gives the next P and a carry c. Stream one
copy of B starting with c. The certificate checks that the outgoing
carry equals c at **each of the next 71 ticks**, updating B with its
emitted block each time. This proves by induction that every copy
processes identically, for every q. The suffix gets exactly the same
incoming carry as for q=0 and retains the final carry at its end.
P loses one cell and S gains one at each tick. The last occupied
position starts in S and cannot leave it, since it moves left by at
most one per tick.

Thus through tick 506 the terminal bits and distances of the last
particle from the end agree with h=6+a. Direct checks for h=2 through
8 verify the claimed reduction and L<=506, always with r>0. The two
remaining small widths 16 and 17 are included separately. For instance
m=17 and k=2 first lose both contacts at 903 and turn at site zero,
giving L=919. At m=33 and k=14 the loss is at 498 and the turn is at
24, giving L=506.

## Reducing arbitrarily large added mass

Let e be the largest even integer at most m. From O_e the first
positive terminal return is at some D in {2,6,16,436} by the
[all-width return calculation](unimodal-return-kernels.md#an-all-width-canonical-first-return-formula).
For k>=16 the first sixteen coordinates of each of O_k and O_(k+1)
evolve in isolation through tick D-1. Their heads are both two then.

* If m=e, the lower bit stays zero at times 1 through D-1. Then
  y=(1)||A_k^(D-1) O_k. At D it sweeps in full, giving head three.
  Every even canonical terminal visit is isolated by sector parity.
  Thus g=D+1 and j=2.
* If m=e+1, the final singleton of O_m stays in place through time
  D-1 and is pulled at D. The upper block has swept D-1 times from
  O_(k+1), giving head two. Thus g=D and j=1.

These are precisely the values for k=16. After g only the lower
descent is needed. This proves the claimed truncation, including the
test j=k, which always fails there.

## Verification and cost

Run `python -m unittest test_all_one_projection test_two_cut`. The
finite carry and representative checks are in `certificate()`. A
separate test sweeps both actual widths, comparing retained particles
at every tick until disagreement, on the representatives and additional
large cases. The tests also compare every successful count, including
the midpoint bit, with the direct canonical counter.

Both the certificate and the representative calculation have absolute
constant size independent of m,k. With binary arguments the variable
cost is O(log(n+1)) bit work to reduce the indices and translate r.
A bounded first mismatch does not say how to jump from it to the next
useful decomposition. The failure of this direct extension above width
20 leaves multi-interval and other counting algorithms open.
