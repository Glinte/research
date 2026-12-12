# Exact period changes at a depth ceiling

Let q(n,k) be the primitive period from all ones under the
[depth-limited sweep](depth-layers.md) with bound k on all prefix
surpluses. In addition to q(n,n-2)=p_n-1, there are two exact rules.

| Width | Depth bound k | q(n,k) |
| --- | --- | --- |
| n>=4 | n-3 | p_n-2-e |
| even n>=8 | n-5 | p_n-4-2e |

Here e is a zero-or-one event count **on the capped trajectory**,
different for the two rows. In the first row e=0 whenever p_n is
even, in particular whenever n is even. The exceptions really occur.
For example q(5,2)=10, q(14,9)=192, q(16,11)=460 and q(20,15)=466.

More generally, remove s in {2,4,8,16} depth levels with n>=2s.
A local replacement of some transitions in the resulting capped
dynamics recovers the full count, including the midpoint bit. Only
the first s+1 cells are needed to recognize the replacements.
The extra suffix powers cannot in general be discarded. At width
eight, taking s=3 without corrections would give period 52 instead
of the original 30.

These are trajectory identities. They give a [counter](depth_surgery.py)
but its number of ordinary capped iterations is still unbounded by
any known subexponential estimate.

## 1. Reflection of an isolated head

Take X=(H,0^g,z) of width n with r=n-H>0 and g>=r. The suffix has
mass r. Let D be [particle retiming](crossing-duality.md) and write
I for the inverse ordinary sweep. Then

    A^(1-H) D X = (H,0^g,A D z).                         (1)

Here D on the suffix uses its actual mass, allowing any number of
leading zeros. Indeed particle i on the left of (1), numbered from
one, is sampled at time H-i of the ordinary trajectory from X.
For i<=H there are still at least i units at the head at that time.
For i=H+j the sampling time is -j. The head group cannot reach the
suffix in j<=r inverse sweeps. Thus the sample is exactly particle j
of I^j z, with its position offset by g+1. This gives (1).

Suppose now that X=A^t R_n, 0<=t<p_n, and A D z=z. The reflection
in (1) takes R_n to A^r R_n since D R_n=A^(n-1) R_n. It reverses
the cycle, so 2t=r modulo p_n. Since r<n<=p_n, either 2t=r or

    2t = p_n + r.                                         (2)

The former is impossible since the head at time r/2 is greater
than H. In particular p_n and r have the same parity.

**At most one nonroot X of this kind can occur over the entire
canonical lap**, even allowing different r. Otherwise for r<r'
the two visits are separated by (r'-r)/2 forward steps, whereas
the head would have to decrease by r'-r. It decreases by at most
one per sweep. Equal r forces identical phase. If p_n is even,
the midpoint can be read by taking r/2 inverse steps from X.

This result does not require the sixteen-cell certificate. It also
gives the partner under reflection for every isolated head that
fails the symmetry test. In particular A D acts identically on
all words of mass one or two. For two particles, they are either
stationary or move between a double pile and two adjacent singletons.
In the latter case both D and A exchange those two states.

## 2. Bypassing a high interval

Fix s in {2,4,8,16}, n>=2s and k=n-1-s. Use the inverse direction.
For 1<=d<=s put r=s-d and H=n-r=k+1+d. Take a source

    P_d(v) = (k+1, 1^d, 0^(s-d), v),    |v|=k, mass(v)=r.

The first s+1 occupancies recognize this pattern. In prefix
surpluses this is a run of d+1 copies of k followed by s-d unit
decreases. Let U_0 be empty and U_(j+1)=I(U_j||1). Then

    I^d P_d(v)    = (H,0^s,I^d v) = X,
    I^(2d) P_d(v) = (U_d,k+1,0^(s-d),I^(2d) v).             (3)

The first identity is the usual head expansion read backwards.
For the second, each inverse step moves the pile one place right,
giving up one unit to the prefix. This is the ordinary inverse ramp.
No interaction crosses the suffix boundary. All 2d-1 interior
states have height greater than k. Both endpoints obey the cap,
since the small prefix has width at most s, and every cut past
s cells has surplus at most n-s-1.

In contrast, let J be the capped inverse. Its exact intermediate
states for 0<=j<=d are

    J^j P_d(v) = (U_j,k+1,1^(d-j),0^(s-d),I^j v).          (4)

Use the [simultaneous height rule](depth-layers.md#4-a-hard-wall-on-prefix-surpluses).
The run of height k shrinks on the left by one at each tick. The
first k resets to the height immediately before it, passing a
singleton to the inverse evolution of the prefix. The remaining
copies of k stay put. Prefix heights are below the cap before
the last tick since j<d<=s<=k+1. The zero gap or the end of the
singleton run leaves the suffix independent. This proves (4)
by induction. Thus (3) and (4) have the same final prefix but
d extra inverse suffix steps are needed for (3).

Every terminal reading in (3) and (4) comes from that suffix.
When counting the source through the tick before the endpoint,
the full count uses the last coordinate of I^j v for 0<=j<2d,
versus 0<=j<d at the cap.

## 3. Why these are all excursions on the root cycle

Use the [unimodal kernel](unimodal-return-kernels.md) for prefix s.
The existing certificate at each stated s has a first autonomous
contact, followed by s-1 strict falls to an isolated head
X=(H,0^s,z), H>=s+1. Until contact the balanced s-cell prefix has
surpluses at most s-1<=k. During contact and the subsequent falls
we are at I^j X for s-1>=j>=0. The first s cuts have maximum
at most max(s-1,H-1-j), since the small prefix is U_j followed
by the remaining pile. On the forward expansion A^j X,
0<=j<s, those cuts have maximum H-1-j. From j=s until returning
to the all-one prefix, the first s cells have the form (a,1^(s-1))
with a<=H-s and hence surplus at most k. Cuts after the first s
cells can never exceed k by total mass.

Consequently precisely the intervals with H>k+1 cross the wall,
each with radius d=H-1-k as in (3). Conversely every P_d(v)
really does cross, by the explicit trajectory. This uses the
kernel certificate separately for each s, without extrapolating
a power-of-two law to s=32.

An exact evaluator therefore uses J whenever the row is not a
P_d(v), and (3) otherwise. Count the duration and terminal visits
in (3) directly and stop at the return to all ones. The omitted
interiors cannot contain all ones. This proves `wall_count`.
All d are bounded by sixteen and each replacement costs O(n)
small-integer work, even including the explicit suffix powers.

## 4. When the capped orbit itself suffices

For s=2 the only possible r are 0 and 1. For s=4 at even width,
the [alternating sectors](defect-front.md) force H even since X
has a zero second cell. Thus r is 0 or 2. In both cases the nonroot
option is r=d=s/2. For r=0 the suffix is empty of particles, and
in the nonroot case I^d fixes every suffix of mass r. Thus (4)
really rejoins (3) in all cases. All internal states of (4)
have a cell k+1>=2, so the resulting closed capped walk visits
all ones only at its endpoints. This proves primitivity.

There is one root interval, saving s steps, and at most one
additional interval by (1) and (2). Count occurrences of
P_(s/2)(v) on the capped lap to obtain e. No spurious occurrence
can arise inside (4) since the internal head is at most d-1<k+1.
This proves the formulas in the table.

Finally the omitted terminal visits in the root interval vanish.
At the optional event add the last coordinates of I^j v for
0<=j<s/2 to the capped visit count. This equals the omitted sum
since I^(s/2) v=v. Take parity for epsilon and apply the physical
pulse formula. This proves `uncorrected_wall`, where the name refers
to the state dynamics. The clock correction is still needed.

Run `python -m unittest test_depth_surgery`. The tests cover (1)
on every eligible state through width ten, all entry endpoints and
interior heights through width ten, the four kernel certificates,
the uniqueness test on complete canonical laps through width 30,
and all applicable counters through width 32.
