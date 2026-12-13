# Detecting a missing colex correction from terminal bits

Start at the all-one state O_n. In the [colex decomposition](colex-sweep.md)
omit exactly one correction N_m with 3 <= m < n. Keep the others
in order and put d=n-m.

**Theorem.** If the infinite terminal-bit trace still agrees with
the ordinary sweep, all the following must hold.

    m = 0 mod 32,
    D = p_m - (2m-2) > 0,
    D <= d <= 2m-1-H_D,
    4D <= 3m-487310,
    4p_m <= 11m-487318.

Here H_D is the all-one erasure time at width D. In particular
all m < 114,358,880 are excluded, as are all record widths
and all m with H_m >= 2m. These are restrictions on trace
agreement, with no assumption that the modified system is conjugate.

This forbids an O_n-fixing conjugacy preserving the terminal
observable in these cases. There are genuine coincidences if only
the two requested counts are considered. At n=7,11,19 deleting
N_(n-1) preserves p_n and the parity of the visit count. Respectively
the numbers of visits change from 8,20,364 to 14,32,468. The
[all-state witness](colex-seams.md) alone gives no terminal test.

## The backward scan with one periodic gate

For even m >= 4 use the [split formula](colex-split.md#2-a-single-missing-rank-between-arbitrary-left-and-ordinary-right).
The left width-m period is P=p_m and its portal is absent by the
alternating sectors. On the right there are d+1 particles, starting
at O_(d+1). Its terminal bit is the global terminal bit. In reverse
time q=1,2,... the right word executes rank gates H_d down to H_2
each tick, then H_1 exactly when q=1 modulo P. Indeed the ordinary
right scan occurs just on forward entrances to O_m on the left,
with the other right ticks omitting H_1. This description also
works at d=1.

Here is an exact first terminal hit test for **any** integer P>=1
in this right scan, through time 2d+e for any 0 <= e <= P.
Write I for ordinary inverse, B=A H_1 (right-to-left composition)
and W(u) for the [prime wrapper](prime-slices.md). Set

    a = (-d) mod P,     0 <= a < P.

* If a=0, the first hit is exactly 2d.
* If a>0, no hit occurs through 2d+e unless max(a,d) <= e.
* In the remaining case take x=A^a O_d. Unless x begins with
  one there is no hit. Otherwise write x=(1)||u, and find the
  first 1 <= j <= e-a+1 with A^j W(u) terminal. The hit is at
  2d+a+j-1, or absent if no such j exists.

The [algorithm](carry_return_trace.py) requires O(log(d+P+1))
bit work in the immediate cases using elementary arithmetic apart
from one integer remainder, and O(d(e+1)) coordinate operations
otherwise. The latter case has d <= e. This charges all right
operations, with P supplied.

### Proof

The first d reverse ticks agree with ordinary inverse. At q=1
all gates act. Up to q=d the result is

    W(I^(q-1) O_d) = (q+1, 1^(d-q), 0^q).

At q>=2 the last inverse gate H_1 would leave this result fixed
because the first three particles coincide. Thus the local root
is reached at time d. No positive terminal has been seen.

Let p_i(t) be the position of particle i at time d+t. At t=0 all
positions are zero, ignoring the virtual guard. During the first
i-2 ticks, particle i moves right at each tick for i>=2. At tick r
all particles of ranks at least r+2 have old position r-1 along
with their old left neighbour, and the descending gate order
supplies a new right guard at least r. Induction proves the claim,
independent of H_1. In particular no terminal is possible through
q=2d-1.

Retime these trajectories by recording

    z_i(s) = p_i(i-1+s),     s >= -1.

Particle one is fixed. At s=-1 the row is W(O_d). To update
particle i from s-1 to s its left neighbour still has its old
position at time i-2+s, and its right neighbour already has its
new position at time i-1+s. In the retimed row these are precisely
the updated left and old right positions. Hence s=0,1,... gives
forward rank order with H_1 present exactly when d+1+s is 1
modulo P. The last particle in row s gives the requested bit at
q=2d+s.

The first opportunity for H_1 is s=a. Until then B acts, giving
W(x) just before this gate by the [first-prime identity](sortable-sweep.md#2-two-decompositions-at-the-maximum).
Such words always end in zero. The gate can act precisely at
x=(1)||u, converting W(x) to (1)||W(u). On these words B acts
as the ordinary sweep to the right of that leading one. At a=0,
W(u)=I O_d, including the singleton case, so the first hit is
immediate. Otherwise no second opportunity occurs through s=e,
proving the final rule above.

To prove the early exclusion d>e, let g count initial positive
entries. We have g(A^a O_d) <= a for a>=1. A leading one resets
that length to one and any other head increases it by at most
one. The [last-prime drain clock](slice-clock.md#1-two-clocks)
shows that a first hit from W(u) needs at least d-g(u) ticks
for u nonempty. Indeed the clock of the right word drops by one
on each nondescending tick and a descent can only raise it.
Thus j >= d+1-g(x), also true at d=1 since j>=1. Consequently
a+j-1 >= d, as required.

## Consequences for one omitted rank

By [particle reflection](crossing-duality.md) the first positive
ordinary inverse terminal time from O_n is 2n-2. The previous n-1
ticks run back to R_n and the same distance farther gives the
reflected terminal hit. Agreement in forward time would imply
agreement in reverse time since both systems are permutations
of finite sets.

Use e=2m-2 <= p_m in the scan above. The first hit must be at
2d+e. Thus a cannot vanish and d <= e. Also P <= a+d <= e+d.
This gives P <= 4m-4. For m=4,6,...,30, compute P
directly and use the exact test at every d <= e when P <= 2e.
No case agrees.

For an odd missing m, the very first colex increment produces
(2,0) followed by singletons. The corrections make disjoint
adjacent pairs from the left on this singleton tail. At m a pair
is missed. Pairing resumes one position later, reversing the
terminal bit at every d>=1.

For every even m>=32, P>856. This needs just the elementary
bound P>=2m-2 for m>=430 and a direct check through 856 ticks
at the smaller even m. On ticks 1 through 856 the modified
terminal bits are those of A^t O_d. Indeed the right word starts
with (1)||O_d and only B acts during these ticks.

On that same horizon the ordinary terminal records of widths
w and w+32 agree whenever w>=32. To certify this it suffices to
erase O_32 and O_64 and compare their deletion bits at every tick,
by the [moving insertion proof](wall-window.md#moving-the-insertion-through-time).
So compare the record of width d to that of width
32+((m+d) mod 32) at d=1,...,63 and m=2,4,...,30 modulo 32.
Every pair differs. The latest first difference is tick 856,
attained for instance at d=56 with m=16 modulo 32. This proves
the residue condition.

## The cost of building the required positive run

The [moving-rank certificates](carry-return-layers.md) give
P-m >= 2322, 877222, 200006156 at m >= 32, 64, 224 respectively.
Together with P <= 4m-4 these leave only m >= 66,668,720.
The [growing erasure delay](clock-lift-growth.md) and
[canonical bound](erasure-front-counterexample.md) then give

    D = P-(2m-2) >= H_m-m+1 >= 244979.

Thus d <= e < P and in the scan a=P-d. Since a<=e, d>=D.
The required first hit has j=e-a+1=d+1-D. With g the initial
positive run of A^a O_d, the drain bound j>=d+1-g gives g>=D.

This state begins with one. The last reset leading to it gave
a peak of head g at time a-g+1. Indeed a reset gives positive
run one and every tick with head above one increases the run
by exactly one and decrements the head. There was a reset at
the first tick, so this peak is inside the scan.

Such a peak cannot occur before H_g. Otherwise the surviving
eroding prefix from O_g is nonempty, balanced and of width at
most g. A head of g forces the entire prefix to be R_g. Its
width never dropped, so the isolated width-g ordinary trajectory
has reached its packed root before H_g, contrary to the canonical
bound at g>=5. By monotonicity of H this proves

    H_D <= H_g <= a-g+1 <= P-d-D+1 = 2m-1-d.

Since d>=D and H_D>=D+244978, we get D<=m-122490 and hence
P<=3m-122492. Comparing with P>=m+200006156 forces
m>=100064324. Finally H_m>=2m gives P>=3m-1, which is already
impossible. In particular every remaining
[record width](clock-lift-records.md) is excluded.

## Comparing the two head histories

The [last idle bound](carry-return-streak.md) now implies

    h := H_m = P-m+1 = m+D-1.

Indeed the period here is below 3m, so the eroder must finish on
the packed return. For \(w\ge1\) write \(Y_w(t)=A^t O_w\).
The heads of \(Y_d\) and \(Y_m\) agree up to, but excluding,
\(H_{\min(d,m)}\) by the common eroding prefix. Recall that
\(Y_d(a)\) has head one and positive run length \(g\ge D\).
Its preceding peak of head g is at time

    t = a-g+1 <= 2m-d-1.

If \(d\ge m\), then \(a=P-d\le h-1\). The width-m trajectory
also has this peak and counts down to one at a, so its initial
positive run at a has length g. By the
[head exchange](reflection-fixed-points.md) and reversal,
\(Y_m(h-a)\) has head g. Thus

    H_D <= H_g <= h-a = d-m+1.

Adding the previous bound \(H_D\le 2m-d-1\) gives \(2H_D\le m\),
so already \(2D\le m-489956\).

Now let \(d<m\). If \(t<H_d\), the common head g at t would
force both heads to be one at a. Yet the width-m head is d+1
at a, exactly \(m-1-d\) ticks after packing. Consequently

    H_d <= t <= 2m-d-1.

If \(H_d=h\), then \(D\le m-d\), giving \(2D\le m\).
Otherwise let k be the first strict rise beyond d. The
[two-clock inequality](clock-lift-density.md) gives

    H_m + H_d >= H_k + H_(k-1) >= 4(k-1) + 2R,

where R sums the reset heads of the last singleton queue through
\(H_{k-1}\), excluding the initial head after tick one. In the
[64-cell window](clock-lift-growth.md) this surviving queue
has head 16 at tick 246317 and has received 1339 arrivals.
Its head is one initially, rises by one on each arrival and
otherwise decreases by one plus the correction on a reset.
Therefore \(R\ge16-1-2(1339)+246317=243654\).
Using both bounds on the erasure times gives

    4d + 487308 <= 3m + D - d - 2,
    4D <= 3m-487310.

The last line uses \(d\ge D\). The other cases imply it as well,
since \(m>100064323\). Substituting \(P=2m-2+D\) and using
\(P\ge m+200006156\) gives \(7m\ge800511942\). Rounding up to
a multiple of 32 proves the stated threshold.

There is a further restriction when \(3d>2m-243641\) and \(d<m\).
In that case \(t=H_d\) exactly. If \(t>H_d\), the live suffix of
width d at time \(t-1\) is the entire word and has head one just
before the peak. From the 64-cell window to this phase, every
remaining arrival raises the head by one and every idle lowers it
by at most one. Since the window leaves a nonempty prefix and
has at most 1339 arrivals, we get \(t\ge2d+243640\), contrary
to \(t\le2m-d-1\).

Finally the last idle bound now gives

    r >= 3m + 243701 - P >= m/4 + 365531

after rounding up, since m is a multiple of 32. The next strict
erasure rise beyond m is at a width at most \(H_m+1\), using
\(H_i\ge i\). Thus the [deletion run transfer](peak-gap-runs.md)
forces an internal gap at least \(m/4+365532\) at **every** width
at least \(7m/4\), since \(H_m+2\le7m/4\). In particular a
sublinear internal gap bound would rule out all but finitely many
trace-preserving omissions.

Run `python3 -m unittest carry_return_trace_test`. Tests exercise
the two finite certificates, direct reverse colex scans, scheduled
gate scans for all d through 42 and P through 58, and the count
coincidences above.
