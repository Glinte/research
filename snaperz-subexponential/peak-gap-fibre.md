# Shortest packed-fibre paths and the cost of prescribing the stopped path

Fix a nonempty Catalan row x of width m. A completion with k extra
particles is a Catalan row y of width m+k whose [mass projection](mass-prefix-obstruction.md)
to m is x. Write A for ordinary sweeps, P for stopped sweeps and
K for the [contact reflection](reflection-bridge.md). Let T(x) be
the first time P reaches the packed root R_m, infinity if it never
does.

**Theorem.** The shortest possible time from projection x to
projection R_m on *one fixed ordinary trajectory*, allowing any
number of extra particles, is T(x). In the other direction it is
T(K x). Both answers remain unchanged if a fresh arbitrary
completion may be chosen at each step. Thus the
[stopped basin](peak-gap-stopped.md) is exactly the set of rows
observable from the packed fibre with unrestricted width.

There is also a sharp count for prescribing the entire stopped path.
For a path of length t take

    q = #{0<=s<t : A(P^s x) differs from P^(s+1) x},
    d = m+q-b(x),

where b is the zero-based last site. The number of completions y
satisfying

    project(A^s y,m) = P^s x          for all 0<=s<=t

is zero for k<q and otherwise equals

    [z^(k-q)] C(z)^(d+1)
      = (d+1) binom(2(k-q)+d+1,k-q) / (2(k-q)+d+1),           (1)

with C=1+z C². The minimum k is exactly q and the narrowest
completion is unique. The same count holds for the reflected
reversed list of projections K(P^(t-s) x).

## 1. Optimality by an ordered marker

Consider any trajectory x_s starting at x under A or P, and
r_s=b(P^s x). One always has

    x_s[:r_s] = (P^s x)[:r_s],      b(x_s)>=r_s.             (2)

The proof of the [descending marker](peak-gap-stopped.md) applies
to either step. In detail the effective occupancy at r_s-1 is
the same. An effective one lowers r_s by one and leaves agreement
up to that new cut. Otherwise the output at r_s-1 does not depend
on the omitted entries. In either case the agreeing prefix has
mass strictly below m, proving the last-site inequality. At zero
both claims are immediate. Thus no such trajectory can reach R_m
earlier than T(x). Fixed ordinary completions are included by the
two-choice projection rule.

## 2. Counting all completions

Classify a stopped step by what the corresponding **isolated A**
would do to the last site.

* F is a stay. The last pile has size one and the incoming effective
  occupancy just before it is zero.
* U is a fall to the preceding site, absorbing the whole last pile
  into an effective singleton.
* D is a rise by one, suppressed by P.

The width-one fixed row has only F. At larger widths a last site
at zero has D. The stopped last pile never loses mass. After either
U or D it has at least two units, so all F steps form an initial
run. Write h for its length, allowing h=t. Then

    q = t-h-b(x)+b(P^t x).

During the first h steps the hidden suffix starting at r=b(x)
evolves autonomously under A. Its head stays positive and supplies
the projected singleton. There is no restriction from this interval
on the possible suffix at time h. The suffix has fixed mass,
has positive head and has every suffix mass bounded by its width.
This last property is preserved by both ordinary directions.
For a forward push one extra unit can enter a suffix only if the
previous site had at least two, leaving room by the bound one
site farther left. For an inverse gate the only possible increase
is from (a,0) to (1,a-1), again covered by that bound.

At time h count by e the extra particles sharing the last site of
the projection. Every U preserves e, including at e=0. Indeed it
pulls the whole pile and leaves zero at the old site. At a D the
prescribed stopped successor is realized exactly when e>0, and
then e decreases by one. This is the joined part of the
[release rule](peak-gap-release.md). Since there are no further F
steps, the necessary and sufficient condition is e>=q at time h.

Let a=x[r]. If h>0 then a=1. The suffix at h must therefore have
head at least a+q. Remove these a+q units, leaving k-q units on
m+k-r sites. Precisely the weak suffix capacity bounds remain,
since they hold automatically for the whole suffix upon replacing
those units. Conversely any such word gives the required row at h,
and the h inverse suffix sweeps supply a unique initial completion.
Splitting the remaining word at successive strict prefix deficits
gives d+1 Catalan factors separated by d zeros. The Catalan power
coefficient gives (1).

At k=q simply place the a+q units at the suffix head and apply h
inverse suffix sweeps. This realizes the stopped path even when
the unforced sweeps on that path have very long stretches of
constant last position. Applying this construction at t=T(x)
proves attainability of the minimum from (2) whenever finite.

## 3. Reversal and scope

For N=m+k the [shared-particle reflection](peak-gap-reflect.md)
C_m=A_N^(N-m) K_N reverses A_N and satisfies

    project(C_m y,m)=K_m project(y,m).

Thus y maps bijectively to C_m A_N^t y on the reversed problem.
This proves the reflected count and the outward distance, since
K_m fixes R_m. Reversing any one-step completion proves the same
reversal for the memoryless graph.

Two qualifications matter. First, the packed **fibre** merely
requires head at least m. Its initial hidden particles are free.
Second, the sharp width in (1) is for the prescribed path. Other
paths reaching the packed fibre at the same optimal time can cost
less width. For example x=(2,0,1,2,0) has T=7 and q=4. Yet the
completion (2,0,1,3,0,1,0) reaches (5,0,0,1,0,1,0) after seven
sweeps with only two extra particles.

The overhead for the prescribed path can retain a full erasure
clock. For an erodible row u of width r take x=u||R_c with c>=2.
The [stopped root-tail identity](stopped-root-basin.md) gives
T(x)=H(u), its erasure time, and there are no initial F steps.
Thus exactly H(u)-r extra particles are needed to follow P through
its first root visit. For u=O_64 this means 439709 extra particles
by the [all-one clock](coupled-checkpoints.md).

[peak_gap_fibre.py](peak_gap_fibre.py) implements the count and
the two shortest witnesses. It discovers T by literal stopped
sweeps, so no fast time bound on that discovery follows. Run
`python -m unittest peak_gap_fibre_test` for both directed graph
distances through m=8, all fixed completions with N<=8 at horizons
0 through 8, and the two minimal path witnesses at horizon 12
through m=7.
