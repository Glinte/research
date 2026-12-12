# Which prefixes admit a clock by clipping their heights?

Use the [height ceiling](depth-layers.md) k>=1 on prefix
surpluses, with exterior heights zero. There are n-1 interior
heights at width n. Start the first m of them at zero, with
1<=m<n, and allow **any legal suffix**. Evolve in inverse time.

Consider this construction. Sweep the prefix independently
with a fixed right neighbour k. To reconstruct the actual
prefix at any time, clip it to the largest heights consistent
with the actual next height. Each tick of the suffix has a floor
given by one output of the prefix clock. Section 1 gives the rule.

**Classification.** At k=1 it works at every m with clock
the least power of two greater than m. At k>=2 the table gives
**all** the working pairs. Each entry m(p) means the first
return to a zero prefix has constant time p. In particular
the capped period from all zeros is a multiple of p for every
n>=m+1. At n=m+1 it equals p.

| Ceiling k | Prefix lengths m and clocks p |
|---:|:---|
| 2 | 2(5), 3(5), 4(10), 7(40), 11(160), 12(160), 15(160), 16(160), 19(320), 23(640) |
| 3 | 3(6), 4(12), 8(24) |
| 4 | 4(13), 8(52) |
| 5 | 8(28) |
| 6 | 8(29), 24(580) |
| 7 | 8(30), 16(60), 24(120), 32(240), 40(960) |
| 8 | 8(31) |
| 9 | 16(256) |
| 11 | 16(460) |
| 13 | 16(464) |
| 14 | 16(465) |
| 15 | 16(466) |
| 16 | 16(467) |

In fact every unsuccessful pair fails even at width m+1,
where the next height is fixed at zero. It fails no later
than tick m+k+50357. The constant 50357 is sharp at k=8, m=40.

For k>m the rule already fails at tick m+1. For 17<=k<=m
it fails by m+k+s, with this much smaller s.

| m modulo 16 | s |
|:---|---:|
| 1, 5, 9, 13 | 2 |
| 2, 3, 6, 7, 10, 11, 14, 15 | 4 |
| 4, 12 | 10 |
| 8 | 24 |
| 0 | 444 |

Thus this precise way of dividing the ordinary sweep (k=n-1)
does not extend to large widths. Neither the classification nor
the time bound excludes other kinds of prefix clocks.

## 1. The local rule and its exact obstruction

For a triple of old heights (a,b,c) the new central height is

    f(a,b,c) = b      if a=b+1,
               a      else if b=k or b=c+1,
               b+1    otherwise.

Legal heights are in [0,k] with each drop at most one. For the
independent prefix u use u_0=0 and u_(m+1)=k. Call its update F.
Write r for the first actual suffix height, or zero when there
is no suffix. With d_i=m+1-i the claimed prefix is

    x_i = min(u_i,r+d_i),                i=1,...,m.          (1)

If there is a suffix, update it as usual except at r. Use the
floor h=u_m. Freeze r if r<h. Otherwise cycle r upwards on
[h,min(k,c+1)], with c its right neighbour. Indeed the left
neighbour of r in (1) is min(h,r+1). The suffix rule is a
permutation, since it is the ordinary right-to-left sequence
of coordinate cycles with only the final cycle changed. When
r=c+1 with h<=r the cycle wraps immediately, as prescribed.
The next height on its right equals r-1 precisely when its old
value was r-1, by the frozen case of f.

The updated prefix fails (1) **if and only if** some i satisfies

    u_(i-1) < r+d_i <= u_i,        F(u)_i > u_i.            (2)

To prove this, if r>=u_m there is no clipping. The right
comparison at m agrees with that for F and the new r is still
at least u_m. The updated last prefix height is at most u_m+1,
so the entire updated prefix fits. For an empty suffix with
u_m=0 this same argument holds using r=0 throughout.

If r<u_m, it stays fixed. The indices with u_i>=r+d_i form
a nonempty final segment. Let j be its first index. Strictly
before j the old prefix is unchanged, and the one comparison
against the new value at j cannot see a drop by one. Hence
these sites update by F and cannot exceed their bounds. Strictly
after j every clipped site is frozen, and F there also stays
at or above the bound since its old left neighbour exceeded
that bound. At j the actual output is u_(j-1), because the
site drops by one to its right. This is at most r+d_j.
Only if the inequality is strict and F increments the site
can there be a discrepancy, exactly (2).

Consequently a step works for every r precisely when

    u_i >= d_i and F(u)_i > u_i   imply   u_(i-1) >= u_i.    (3)

If this fails choose r=u_i-d_i. To check a working clock it
suffices to run the independent prefix from zero to its first
return and check (3) at every step. Since all bounds in (1)
are positive the true prefix is zero exactly at the same times.
At a failed step with r=0 the width m+1 trajectory must already
have disagreed or disagree then. This latter test can certify
failure at any time, without knowing the independent period.

At k=1 no increment in (3) is possible at a positive height.
The update is 1 XOR a XOR b. On prepending a permanent one to
the complemented heights this is the binary linear operation
1+S, with S a zero-filled right shift. The initial word is
a single one followed by m zeros. Raising to any power of two
just adds the corresponding shift, giving the stated period.

The [algorithm](height_clip.py) takes one lap of the suffix
under the p-letter floor word. This counts the capped period
and terminal-one visits. The latter test is last height zero,
which at n=m+1 means u_m=0. Only the working prefixes are
eliminated, and the suffix iteration count can still be large.

## 2. Reducing the failures to finite windows

For 0<=t<=k the independent row at time t is uniform t.
If m<k the first possible failure at r=0 is at i=1 on the
step from m to m+1, and it does occur. Now let k<=m.
Define

    U_0 = empty,         U_(j+1) = F(U_j) || 0,

where F uses the current width. At time k+j, 0<=j<=m,
the independent row is U_j followed by m-j copies of k.
Indeed U_j ends in zero when nonempty. The first k after
it resets to zero, and every later k copies k. No failure
has occurred through tick k+m since U_j lies at or below
j-i at site i and k cannot increment.

Crucially the last R entries of U_(j+1) depend just on the
last R of U_j once j>=R. Apply F to those R entries, drop
the first output, append zero. Equality of windows thus proves
all future repetitions exactly. At width m>=R, start with that
window of U_m, put a temporary zero on its left and take s
steps of F. A witness (2) with r=0 and distance d on step s
is valid in the full row whenever

    s+d <= R.

It uses the site's left neighbour and the new site value.
After s-1 steps the first s-1 window positions can depend on
the artificial boundary, leaving everything needed for this
test determined. This proves the claimed finite reduction.

## 3. Complete certificate

Run the following standalone calculation.

    g++ -O3 -std=c++17 height_clip_check.cpp -o /tmp/snaperz-clip
    /tmp/snaperz-clip
    python -m unittest test_height_clip

The [checker](height_clip_check.cpp) uses R=7020 at k=5,
R=2048 at k=6,7, and R=512 elsewhere. It builds successive
U_m windows up to the first repeat. For m<R it looks for (2)
with r=0 in at most 51000 steps after k+m. If none is found
it requires a full clock with (3), starting from zero and
returning in at most 1000 steps. For m>=R it requires a
witness with s+d<=R. Any unresolved case stops the proof.

These are the first repeated window's original index, the
repeat distance, and the largest s used among the failures.

| k | Start | Distance | Max s |
|---:|---:|---:|---:|
| 2 | 606 | 32 | 724 |
| 3 | 656 | 32 | 1173 |
| 4 | 619 | 32 | 1947 |
| 5 | 7066 | 32 | 6955 |
| 6 | 2130 | 32 | 1675 |
| 7 | 2180 | 32 | 3132 |
| 8 | 607 | 16 | 50357 |
| 9 | 590 | 32 | 240 |
| 10 | 605 | 32 | 155 |
| 11 | 533 | 32 | 442 |
| 12 | 546 | 32 | 282 |
| 13 | 556 | 32 | 444 |
| 14 | 533 | 32 | 444 |
| 15 | 550 | 32 | 444 |
| 16 | 559 | 32 | 444 |
| 17 and above | 532 | 32 | 444 |

Ceiling 17 is checked directly. For ceiling 18 the checker
also requires that **no input height at a needed position
reaches 18** in building U_m and in every witness calculation
from U_m. In a truncated window it checks indices s through
R on step s. Thus these positions give identical results
for all k>=18 by induction. The fixed right sentinel k can
never trigger b=c+1. The calculation starts after the initial
k+m steps, whose formula holds independently of k. Both final
cases also check the 16 residue classes above, and their repeat
distances preserve the residues.

The tests compare every single-step clipping test through
ceiling four and length five with the independent capped rule.
They run every positive clock against complete suffix dynamics
and compare the C++ certificate with the Python table. At
m=40,k=8 they separately check (3) through the first 50404
ticks and the obstruction at the next tick.
