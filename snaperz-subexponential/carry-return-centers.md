# One possible midpoint per deletion gap

The [moving-rank exclusion](carry-return-layers.md) can be decided on
whole intervals from terminal endpoints alone. There is at most one
possible return in an interval of 2L-1 offsets associated to a gap
of length L. It has an explicit clock, a second test on a disjoint
suffix and a short midpoint readout.

The [counter](carry_return_centers.py) uses first terminal queries,
capped backward terminal queries and ordinary powers, all strictly
smaller than the input width. At n=69 it uses 69 successive gaps and
five suffix tests. The reference implementations charge literal work.
Neither the number of gaps nor the cost of the general smaller-width
queries has a subexponential bound here.

## 1. The two terminal endpoints

Use the [particle reflection](family-reversal.md) D and the
[contact reflection](reflection-bridge.md) K_m = D A^(m-1) at width m.
K preserves the terminal bit. Let x=u||v concatenate two nonempty
Catalan words, m=|u|, k=|v|. Suppose L is the first **positive**
terminal time of u, and let s be its first **nonnegative** terminal
time backwards. Write

    P = I^s u,        Q = A^L u.

At offsets m+d with 0<=d<=2L-2 the complete test is

    D A^(m+d) x = x
      iff   s < L,  K_m Q = P,  d = L-1-s,  D A^d v = v.        (1)

In particular there is no need to find s beyond L-1. The backward
query can equally be made by going forward from K_m u and comparing
its first nonnegative terminal endpoint directly with Q.

To prove the split, write d=2j+c, c in {0,1}. Both j and j+c
are at most L-1. Through these times the prefix boundary is inactive,
so both parts evolve independently. By reversal the test is

    A^j x = D A^m (A^(j+c) x).

At a balanced cut the [shared-rank reflection](peak-gap-reflect.md)
D A^m acts by D A^m on the left and D on the right. Reversing the
short powers on both sides gives the two independent conditions

    K_m A^(d+1) u = u,          D A^d v = v.                     (2)

The first condition reflects the ordinary trajectory from u about
time (d+1)/2. It sends L to d+1-L, a time no later than L-1.
This must be the preceding terminal time -s. Indeed it is terminal,
hence nonpositive, and any terminal phase between it and zero,
including zero, would reflect to a terminal time strictly between
zero and L. So d=L-1-s. Conversely K_m Q=P with this d gives the
first condition of (2) immediately.

## 2. A complete partition of candidate times

Take x=A^r O_n=u||v on the packed trajectory. A positive h solves
D A^h O_n=O_n exactly when A^h O_n is the packed root. The first
such h equals p_n-n+1 for n>=2. At phase r the same equation is

    D A^(h-2r) x = x.

Apply (1) on h=2r+m through 2r+m+2L-2. After an unsuccessful stage
the [erasure rule](prefix-completion-jumps.md) gives

    r' = r+L,      u' = Q[:-1],       v' = A(1 || A^(L-1) v).

Now 2r'+|u'| is just one greater than the last tested h. Thus all
offsets are covered, even when L=1. The proper prefix is erodible
because it is balanced on the packed orbit. Each stage drops one
particle, so at most n-1 stages occur before the marker empties.

Initially and at each empty marker the untested range begins at 2r.
Use any proper balanced cut of the current row. When there is none,
advance a=head(x)-1 sweeps to obtain a leading singleton and choose
a proper cut there. Take a=0 if a cut already exists. With new cut
width m, test the bridge range 2r through 2r+2a+m-1 directly by
comparing successive ordinary images of x with D x. This costs
O(n²) coordinate work, closes the gap to the new marker, and can
include zero initially since D O_n differs from O_n at n>=2.
The one-particle case is immediate. The implementation uses the
largest proper cut available.

## 3. Midpoint, clocks and work

For the suffix test use d=2j+c from section 1. Compute y=A^j v
and test A^c y = D y. On failure reuse y to finish the suffix
power of exponent L-1. On success

    h=2r+m+d,        p_n=h+n-1.

For even period the desired terminal observation from x is at offset

    e = p_n/2 - (n-1) - r = (d-k+1)/2.

When e<0 rewind x directly. Otherwise e<=j<L, so read the terminal
bit after rewinding y by j-e ticks. Either rewind is at most n
ticks. For a bridge hit h=2r+d use e=(d-n+1)/2 and move x directly.
Odd periods use zero. Return (1+epsilon)p_n-n+1 for the physical count.

Each marker costs polynomial local work and at most one forward
terminal query, one backward terminal query and two power queries
**per smaller width**. At a stage with k>n-b, the suffix powers
have exponent below 4^b since m<b and L<=4^m. A long first-terminal
query near full width remains possible.

The final forward query cannot overshoot h. In fact s<=r since,
until a backward terminal is reached on u, the inverse boundary is
idle and preserves the split. At time zero the original row O_n
has a terminal singleton at every cut. At a stage hit this gives

    h = 2r+m+L-1-s >= r+L.

Hence the sum of all forward query durations is at most h. Backward
durations and unreduced suffix exponents each have the same upper
bound. The literal forward total can still be large, and powers
need not be cheap even when few tests survive.

## 4. Which offsets survive an all-one eroder?

There is a second description of the prefix candidates. Let
w_t=G^t O_b, H_b the total erasure time, and g(t)=t-w(w_t)
where w is the [reverse erasure cost](reverse-erasure.md).
An offset surviving (2) on the prefix at time t with width m
and parity c satisfies

    h = 2t+m+c = H_b + g(t).                                   (3)

Indeed D A^m A^c w_t = w_t. Reverse erasure duality gives
w(w_t)=H(A^c w_t)-m=H_b-t-c-m because c=1 only inside a quiet
step. This proves (3). The term g(t) is exactly the origin of the
remaining full cut in [prefix ages](prefix-ages.md). No hypothesis
that these offsets succeed on the suffix is needed.

## Reproduction

    from carry_return_centers import Queries
    queries = Queries()
    print(queries.packed(69))
    print(queries.work)

| n | Period | Markers | Gaps | Prefix candidates | Forward sweeps | Backward sweeps | Power sweeps |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 31 | 115318 | 76 | 1500 | 228 | 57014 | 3194 | 29649 |
| 35 | 201661 | 126 | 2367 | 375 | 99309 | 6797 | 53644 |
| 50 | 439822 | 315 | 5471 | 942 | 215165 | 2403 | 137706 |
| 69 | 1125011 | 2 | 69 | 5 | 689518 | 4631 | 8025 |

These are cold counts inside the three queries. The work record
also charges reflections, arrivals and short sweeps. Ordinary
powers skip cycles only after a return to the supplied source.
Run `python3 -m unittest carry_return_centers_test` to check the
prefix candidates on all words through width eight, the two-part
test on smaller products, large power exponents and the packed
answers through width 30.
