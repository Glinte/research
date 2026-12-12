# Detecting a missing colex correction from terminal bits

Start at the all-one state O_n. In the [colex decomposition](colex-sweep.md)
omit exactly one correction N_m with 3 <= m < n. Keep the others
in order and put d=n-m.

**Theorem.** If the infinite terminal-bit trace still agrees with
the ordinary sweep, all the following must hold.

    m = 0 mod 32,
    d <= 2m-2,
    p_m <= 2m-2+d <= 4m-4.

For instance all m <= 33,334,390 are excluded. This follows for
32 <= m < 64 and 64 <= m < 224 from the respective erasure bounds
p_m >= m-1+2323 and p_m >= m-1+439773. Above that range use the
[certified bound](clock-lift.md#5-two-larger-windows)
p_m >= m+100003171 for m >= 224.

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
This proves the two inequalities. For m=4,6,...,30, compute P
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

Run `python3 -m unittest carry_return_trace_test`. Tests exercise
the two finite certificates, direct reverse colex scans, scheduled
gate scans for all d through 42 and P through 58, and the count
coincidences above.
