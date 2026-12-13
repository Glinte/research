# Aligning two candidate suffix repetitions

Use the ordinary packed lap of width n and period p. Number sites
from zero and let d_i be the primitive period of site i. The
[divisibility theorem](site-periods.md) says that d_i is also the
period of the entire suffix from i.

**Theorem.** Suppose 1 <= i < n, n >= 3i and d_i < p. Then for
some integers k,r with k+r=i,

    k >= 16,      4i <= r²+r+2,      n <= 3k+1+C_k−C_(k−1),       (1)

where C_j is the j-th Catalan number. In particular every site
through

    log_4 n + 2 sqrt(log_4 n) + (3/2) log_4 log_4 n − O(1)

sees the entire packed period. Indeed C_k=O(4^k/k^(3/2)), so the
last inequality gives k >= log_4 n+(3/2) log_4 log_4 n−O(1).
The middle one gives r >= 2 sqrt(k). A sharper
[first-hit bound](giant-activation.md) for the same silent
interval improves the coefficient 2 to sqrt(24/5).

**Finite refinement.** For all widths the full period is forced
at the first 29 sites (i<=28). It is also forced at every site
when n<=52.

The proof uses an interval during which two erasing prefixes have
equal length under reflection. On either side only a short list
of arrivals into a growing suffix is possible. It does not bound
the number of distinct histories on that interval.

## 1. Two starts

Let x_j=A^j R_n where R_n is the packed root. Write D for
[particle reflection](family-reversal.md). Then D x_j=x_(n−1−j).
Suppose a shift e, not a multiple of p, preserves the suffix
from i. Set

    a=n−i,      T=n+i−1,      N=n+2i−1,
    X=x_(−i+e)=u || R_a,       Y=x_(−i−e)=v || R_a.

By the [inverse ramp](canonical-loop-markers.md), both suffixes
start packed. The length-i prefixes u,v are balanced and erodible.
On both trajectories site i is positive at time zero and empty
at times 1 through 2i−1. At time T the suffix consists of a ones.
Moreover Y=D A^N X.

Both erasure times H(u),H(v) exceed n by the
[two-observation test](site-periods.md#5-which-sites-must-see-the-whole-packed-period).
To recall the argument, each deletion moves the growing suffix head
one site left and increases its mass by one. Other steps decrease
the mass by at most one. At completion time H the head therefore
has at least n+i−H particles. If H<=n then T−H>=i−1 successive
pushes reach time T with at least the first i cells positive.
Together with the observed suffix this gives the all-one state,
contradicting the shift.

## 2. A common width

For now assume only n>=2i−3. Write k_s for the residual length
of the erasure G^s u, and l_t for that of G^t v, using zero after
extinction. There are s,t between 0 and T with

    k_s=l_t=k,       s+t+k=N.

Indeed increase s from 0 to T and take t=N−s−k_s. This t starts
at T and decreases by zero or one at each tick. The difference
l_t−k_s increases by zero or one, starts nonpositive and ends
nonnegative since at the end t=i−k_s. Both erasures drop on their
first tick by the observed empty site, so k<i.

Put r=i−k. Let S_x=r+c_x and S_y=r+c_y be the arrival times at
width k, so c_x,c_y count the steps without deletion through
these arrivals. In the ordinary trajectories the attached
[growing suffixes](completion-from-deletion-code.md) start at
R_a and grow to width b=a+r=n−k. Call their states at arrival
Z_x,Z_y. Each ordinary step without deletion sweeps the suffix.
A deletion sends z to A(1 || z), increasing the head by one and
leaving the next site empty.

By the [reflection at a balanced cut](peak-gap-reflect.md),
A^t Y=D A^k (A^s X) acts on the suffix by D. The two suffixes
evolve independently of the prefix between their arrivals and
s,t respectively. Consequently

    D A^d Z_x = Z_y,       d=n+k−1−c_x−c_y.                       (2)

Here d=(s−S_x)+(t−S_y). The full interval of equal widths runs
from S_x through S_x+d in the X trajectory, and from S_y through
S_y+d in the Y trajectory. To see the endpoint on the X side,
hold the Y prefix at width k while decreasing t to S_y, increasing
s in tandem. Reflection gives a balanced k-prefix in X at each
step. On the Y side every input to one of these reverse steps
ends its prefix in zero, by the absence of a deletion on the
corresponding forward tick. Since the terminal bit of D A^k z
is the terminal bit of A z, the corresponding forward X step
has no deletion. Interchange X,Y for the other endpoint.

Each Z has head at least two and its second entry zero, so D Z
has head one by the [positive-run formula](mass-shell-reflections.md).
Thus d>=1. In particular k>0, since otherwise
N=H(u)+H(v)+d>=2n+3 whereas N<=2n+2.
On the packed lap, an active pull through site 16
begins sixteen consecutive pulls to the head by the
[sixteen-cell kernel](peak-gap-prefix.md). Since the marked pile
has already fallen r times and now waits, k>=16 for i>=16.
For i<16 the full period already follows from the
[short prefix bound](site-periods.md).

## 3. The clock on either side

The head of Z_x is at least b−c_x. Since A^d Z_x=D Z_y has
head one, d>=b−c_x−1. Equation (2) gives c_y<=2k, and likewise
c_x<=2k. On the other hand

    min(a,2k) <= c_x,c_y <= 2k.                              (3)

Indeed if c_x<a then Z_x has head at least r+1. The next r
steps lie in the waiting interval since d>=b−c_x−1>=r. They
are consecutive pushes, so by time S_x+r=2r+c_x site i must
be positive. Its observed zero interval forces c_x>=2k.

If n>3k and every idle step through both arrivals pushes from the
marked pile, then c_x=c_y=2k even when a<2k. To see this, write
h_x=b−c_x,h_y=b−c_y for the two heads. Sweeping Z_x for h_x−1 steps
first brings its head to one. Going backwards from D Z_y for
h_y−1 steps increases its head by one at each step, since it
starts with h_y positive cells. In one inverse sweep a positive
prefix of length j>=2 retains at least j−1 positive entries and
the head increases by one. Thus d=h_x−1 or d>h_x+h_y−2. But

    h_x+h_y−2−d >= n−3k−1 >= 0.

So d=h_x−1=h_y−1, which gives the claim by (2).

## 4. Counting the first idle steps

For n>=3i we only need (3). Here a>=2i, so c_x=2k, and every
idle step before the r-th deletion pushes from the marked pile.
After j deletions this pile sits at site i−j. At most j−1
consecutive pushes are possible before the next deletion, since
j pushes would make site i positive. All times through the r-th
deletion are at most r+2k=i+k<2i. The first step was a deletion.
Therefore

    2k <= sum_(1<=j<r) (j−1) = (r−1)(r−2)/2.

This gives the middle inequality in (1). The erasing prefix at
width k waits d=n−3k−1 ticks, all with terminal zero after
sweeping. Its ordinary states at those times are distinct since
the prefix is erodible. There are C_k−C_(k−1) such terminal-zero
states, proving the last inequality.

The [implementation](carry_return_alignment.py) includes the
sufficient test `full_period(n, i)`. One can use the largest k
allowed by the middle inequality, since C_k−C_(k−1) increases
with k. For large k the test first rejects the bound by
C_k−C_(k−1)>=2^(k−2), so it needs only polynomial work in the
bit length of n. The alignment routine itself uses literal sweeps.

Run `python3 -m unittest carry_return_alignment_test` to check the
common intervals, reflected suffixes and head restrictions over
small reflected pairs. The tests allow arbitrary suffixes at the
two initial balanced cuts and offsets from i to 3n−1.

## 5. The first 29 sites

Take i=28 and n>=53. The alignment applies since n>=2i−3.
We have a>=25, k>=16 and r<=12. After j drops, keep the j
cells w immediately to the right of the marked pile, through the
original site i. That site is empty through time S_x since
S_x<=i+k<2i. So are all later sites. As long as the marked
pile pushes on each idle step there are just two rules

    next drop     w -> 0 || A(w)
    idle push     w -> A(w+e_0).

Keep only outputs with last entry zero. The first step is a
drop from the empty word. No sequence can stay forever at fixed
j, as j pushes fill at least the first j entries. Enumerate
recursively through j=10, recording the maximum total idle
count U_j, and the maximum V_j allowing one further drop with
site i still empty. The function `idle_limits(10)` gives

    j      1  2  3  4  5  6   7   8   9  10
    U_j    0  1  3  5  8  12  16  21  26  32
    V_j    0  1  2  4  7  11  15  20  25  31.

The first possible failure to push at any j<r would require
an earlier idle count of a+j−1. But U_j<25+j−1 through j=10.
For j=11 necessarily k=16, hence c_x<=32<25+11−1. Thus
both sides use actual pushes throughout.

* For r<=9 we have c_x<=20, including zero when r=1.
  This contradicts (3).
* For r=10 we have c_x<=25, so (3) requires n=53 and c_x=25.
  As k=18, c_y<=25 also, and d>=20. There must be a push
  right after S_x=35, since the head at arrival is at least ten.
  No schedule with ten drops, 25 idles and one subsequent push
  keeps site i empty.
* For r=11 we have k=17 and n>3k. Section 3 gives c_x=34,
  contradicting V_10=31.
* For r=12 we have k=16 and n>3k. Now c_x=c_y=32, S_x=44,
  d=n−49>=4. At least the next four ticks push while site i
  stays empty, leaving 53 possible schedules through S_x.
  None can come from the erasing prefix on a packed lap, as
  shown next.

Just after the twelfth drop, the remaining 16-cell prefix
must be A^t O_16 for some 0<=t<=435. Indeed its eventual
next drop starts sixteen consecutive drops by the kernel, so
just before that drop it is the unique prefix erasing in
sixteen steps. This prefix equals A^435 O_16 by the
[kernel calculation](peak-gap-prefix.md). There cannot be
more than 435 idle steps before reaching it, as that would
require an idle step ending at O_16.

From each of these possible residual prefixes undo the 44
steps of the schedule. Undo a drop by appending one then
applying the inverse sweep. Undo an idle by applying the
inverse sweep only if the input ends in zero. Every schedule
is rejected. It suffices to check 0<=t<=44. At t>=44, all
44 backwards operations keep the first 16 cells isolated,
since A^j O_16 ends in zero for 1<=j<=435. In particular
the terminal-zero tests through these operations all give
the same results as at t=44.

The function `extension()` returns (0,53,0), the two schedule
counts after the extra pushes and the final number of valid
extensions. It uses the two rules for w and prunes a branch
if the remaining idle count exceeds the sum of j−1 over
remaining stages. Thus site 28 has the full period.
Divisibility gives the earlier sites too.

For 3<=n<=52 the [literal verifier](carry_return_alignment.cpp)
counts consecutive pairs of a maximal zero run followed by a
maximal one run in the cyclic terminal word. Clip both lengths
at 128 and count each pair of clipped lengths separately. The
gcd of p and all the counts is one at each width. Indeed run

    g++ -O3 -std=c++17 carry_return_alignment.cpp -o /tmp/align
    /tmp/align

The columns give width, ordinary period and gcd. The largest
period scanned is 94695837 at width 49. The program fails if
any scan exceeds 100000000 steps. The initial counter for the
zero run is n−2 since the last positive terminal phase is at
−(n−1) by the inverse ramp. Each repetition of a shorter
primitive word would repeat every cyclic run pair, so the gcd
certificate forces the full terminal period. Width one is
constant and width two alternates.
