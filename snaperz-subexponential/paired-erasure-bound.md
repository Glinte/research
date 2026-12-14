# Every proper clamped return is a smaller erasure clock

On the [paired tape](paired-clamp.md) with m packed marks,
let \(T_B\) be the earliest positive even return of the first m
sites to full occupancy, using a constant supply of ones at site B.
Let \(H(R_n)\) be the time to erase the packed n-cell row, sweeping
and deleting a final singleton whenever present.

**Theorem.** For \(1\le s\le 2m\), set \(k=\lceil s/2\rceil\).
Then
\[
  T_{m+s}=2(m-k)+H(R_{2k})=2m-1+H(O_{2k-1}).
\]
Here \(O_j\) is the all-one row. The second equality is the
[initial ramp](paired-erasure-clocks.md). In particular consecutive
odd and even extensions give exactly the same bound. The endpoints
are \(T_m=2,\ T_{3m}=H(R_{2m}),\ T_{3m+1}=p_{2m}\).

The [implementation](paired_clamp.py) computes any proper bound
by erasure at the smaller width using `erasure_bound(m, B)`.
At a fixed number of extra sites, only the final addition needs
the size of m. The theorem leaves the last extension open. For
example at m equal to 25 it changes 2,372 to 439,822. Improving
the proper bounds by moving the cut alone can never exceed the
ordinary packed erasure time.

## Sample a diagonal

Start an infinite paired tape at \(1^m0^s1^\infty\), with site
and mark indices starting at zero. In step r to \(r+1\) bond
starts have parity \(m-1+r\). At every row the first \(m+s\)
bits follow the clamped dynamics. Indeed a vacancy crossing out
of the retained part moves right every subsequent step. Exits
are at least two rows apart, so the bit to the right of each such
vacancy is one and its preceding bond is occupied. These facts
hold inductively, starting with the mark that moved in on exit.
Thus the supplied bit is one whenever it can enter.

Write \(u_j(r)\) for the site of mark j minus j, the number of
vacancies before it. It is at most \(\min(s,2j)\) by the
[paired position bounds](paired-layers.md), which apply by
taking arbitrarily many trailing marks. Write
\(P(i,j,r)=[u_j(r)\le i]\). Define a new row of positions x by
\[
       [x_j(t)\le i]=P(i,j,m-1+j-i+2t).
\]
Use constant zero below \(i=0\) and constant one at or above
the upper bound. All remaining row samples have nonnegative
indices. At fixed j the thresholds are monotone by unit speed.
When testing i and \(i-1\) one may use the row for i in both
tests, since the bond for \(i-1+j\) is then inactive.

This is the [position sweep diagonal](docs/notes/pulses/pulse-lift.md#3-recovering-the-position-and-pulse-sweeps)
at threshold two. Explicitly, \(x_0'=0\) and for \(j>0\) put
\(a=x_j-x_{j-1}\). Then
\[
 x'_j=
 \begin{cases}
 x_j & a>2,\\
 x'_{j-1} & a=2\ \text{or}\ (a<2,\ x_j=x_{j+1}),\\
 x_j+1 &\text{otherwise}.
 \end{cases}                                                     \tag{1}
\]
For the phase check, at the row sampled for i,j the bond starting
at \(i+j\) is about to update. The five tests for a swap read
thresholds at
\((i-1,j),(i,j-1),(i+1,j),(i,j+1),(i-2,j-1)\).
In diagonal time take the second and third at \(t+1\) and the
others at t. All five samples are then one row later than the
center, which keeps these five bits unchanged during the center
swap. These are exactly the corner tests for (1). Constant
boundary bits are valid also on the infinite tail since there
are only s vacancies.

## Initial data

Put \(c=\max(1,s-1)\). The position row at diagonal time zero is
\[
 x_j(0)=
 \begin{cases}
 \min(j,c)& j<m,\\
 c & j\ge m,\ s\le m,\\
 s & j\ge m,\ s>m .
 \end{cases}                                                     \tag{2}
\]
Here are details of the initial wave. For \(0\le r\le m-1\)
the first m marks have
\[
          u_j(r)=\min(c,\max(0,j+r-m+1)).
\]
For \(s\ge2,\ j\ge m\) the value is
\(s-[r\ge s-1+j-m]\). For \(s=1\) these later values stay one.
To check the formulas, the growing part moves right using
alternate occupied sites. Each step adds the last mark of
the still packed part, whose control has a mark to its left.
The first tail mark can move left only when the leading mark
of the wave reaches site \(m+s-3\), at row \(s-2\). The
next step swaps it left while the wave advances to \(m+s-2\).
They meet in consecutive occupied sites. Thereafter the
vacancy moves out to the right, and the growing packed block
stops every arriving mark at displacement \(s-1\). With a
single vacancy it moves left one step each row instead.

Thus at row \(m-1\), marks with \(j<m,\ j\le c\) already
give the required diagonal values. If \(s>m\) the final
vacancy remains at \(m+s-1\) through that row. For \(j\ge m\)
it is at most \(j+s-1\) at row \(m-1+j-s\) by unit speed,
so the sample gives s. If this row index is negative it is
\(-1\), and the test for \(s-1\) at row zero gives the same
conclusion.

If \(s\le m\), at row \(m-1\) the c-th vacancy in one-based
order is at \(2c-1\). At row \(m-1+j-c\) for \(j\ge c\)
it is therefore at most \(j+c-1\). Any remaining vacancy
is already outside the retained part at row \(m-1\) and moves
right at unit speed, staying beyond \(j+c\) at the sampled
row. This gives exactly c vacancies before mark j and proves
(2).

## Coalescence after k steps

Compare (1) with the same sweep on
\[
                 (0,1,\ldots,k-1,2k,2k,\ldots).
\]
Identical final entries stay tied by (1). This is precisely
the clamped threshold-two sweep on \(Z=(0,1,\ldots,k-1,2k)\).

Suppose first \(k\ge2\). For \(0\le t\le k-1\) the two
calculations agree below rank k. In (2)'s evolution the
remaining explicit part is
\[
 \begin{split}
 x_j(t)&=\min(j+t,s-1) && (t\le j<m),\\
 x_j(t)&=s-[m+t\ge s] && (j\ge m).
 \end{split}
\]
Indeed for \(t+1\le j<m\) a growing entry sees a gap of one
and room to advance. The capped entries copy a predecessor
already reaching the cap. The tail first joins when its
old gap becomes two, then stays tied. Below k the cap does
not interfere with these advances since \(2k-2\le s-1\).
Smaller indices \(j\le t\) update identically since their
right neighbors agree. This proves the formulas and comparison
by induction.

At \(t=k-1\) rank \(k-1\) has value \(2k-2\) in both rows.
The gap to its predecessor is at least two by that predecessor's
position bound. Its next update is independent of the right
neighbor. Every later entry now copies this new value, since
rank k has gap at most two and is followed by a constant tail.
The rows agree forever after. At \(k=1\) both become zero
after one step directly.

For \(m>1\) the first m sites cannot be full at a positive
time before \(2m-2\). The first vacancy moves from m to 1
in \(m-1\) steps and must travel at least as far back. At
even row \(2m-2+2t\) the return test is exactly \(x_{m-1}(t)=0\).
For \(k\ge2\) this rank stays positive until at least t equal
to k. From then on its value is the last position in the
clamped sweep of Z. The same holds for \(k=1,\ m>1\) with
first zero at one. If the clamped hitting time is h, the
[paired erasure formula](docs/notes/pulses/pulse-lift-clock.md#4-folding-the-even-sectors)
gives \(H(R_{2k})=2k-2+2h\), proving the claim. At \(m=1\)
all bounds are two directly.

Run `python3 -m unittest test_paired_erasure_bound test_paired_clamp`.
The [tests](test_paired_erasure_bound.py) compare every proper
positive extension through m equal to 20 with direct erasure by
physical sweeps. They check the diagonal samples and coalescence
through m equal to eleven.
