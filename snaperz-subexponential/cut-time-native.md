# Exact terminal gap spectra and smaller-width transfers

There are two clocks in this note. A sweep is A, and I is its inverse.

* In the ordinary Catalan domain measure time in A ticks. The possible
  positive gaps between successive terminal ones, over **all** widths,
  are exactly all positive integers except 3, 5 and 7.
* In the [aligned even sector](paired-layers.md) measure time in A²
  ticks. The possible gaps are exactly all positive integers except
  2 and 4.

Every allowed gap has an erodible witness. The three ordinary
exclusions were already found by the
[finite light cone](terminal-window-counts.md). Here they also
follow from an obstruction at a smaller gap. The incidence formulas
below concern all endpoints with a specified trailing run. They
include the new native transfers **h to 2h, h to 2h+3**, and a
family of transfers through silent suffixes at arbitrary phases.

Throughout, X to Y with gap h means X and Y are terminal, advancing
h ticks takes X to Y, and the intervening rows are all nonterminal.
X and Y can be equal. Use F for [contact reflection](reflection-bridge.md).
It exchanges the two directions of time, preserves terminal status
and [preserves both native sectors](cut-time-transmission.md#4-native-extensions-of-widths-six-and-twelve).

## 1. A window of gaps decided by a quadratic test

Let p be 1 in the ordinary problem or 2 in the native problem. Write
B=A^p. In the native case each terminal ends with 11, removing this
pair leaves the aligned sector, and all intervening staggered states
end in zero. Use O_i for i ones.

Take a terminal y with **exactly** pL trailing ones, and let g be
its incoming gap in B ticks. For p=L=1 the answer is always one,
by the inverse boundary gate. Otherwise write

    y = v || O_(pL),    v nonterminal or empty.

Apply the [greedy peak test](cut-time-peaks.md#6-direct-tests-for-terminal-gaps),
starting with grow(y[:-2],00), and write its result as

    z, q=alpha || 0^(pL),       |alpha|=pa,   sum(alpha)=pJ.

For p=2, all positive waits in q occur at odd zero-based indices
and are even. Indeed, while the remaining prefix is aligned, its
first terminal wait is even and finding a terminal exposes two final
ones. Removing the first, the new slack still allows the zero wait
removing the other. For p=1 no grouping is needed. The last letter
of a nonempty alpha is positive by maximality of L. The peak bound is

    g >= g0 = 2L - 2/p + 2a + J,                            (1)

with equality precisely when q*=rho(q) is valid over z*=F I^(t-1) z,
where t=p(L+a-J)-1. In that case the reflected source is U(z*,q*).
If a=0, equality always holds.

A failed test satisfies the stronger bound

    g >= 3L + 2a + 1 - 2/p.                                (2)

To see this, J>=L is already sufficient by strictness of (1). When
J<L, the prefix of q of length p(a+J)-1 is parked. It ends with
pJ-1 zeros, and its total mass is pJ. The remaining p(L-J)+1 zeros
are therefore preserved through rho by the parking identities.
At the first failed hold of q*, let S be the sum of waits from that
letter onward, let b be the number of letters strictly after it, and
let d>=1 count the sweeps into the failed hold. The remaining part
inside the parked prefix, including the failed letter, has length at
least S. Hence b>=S+p(L-J). In ordinary time the failed descent
creates a fresh marker in a prime of width b+1. It costs at least b
more sweeps to reach a terminal, with only S-d allowed in the time
predicted by (1). The excess is at least p(L-J)+d. Rounding up to
whole B ticks proves (2).

In the native case, when a failed sweep lands in the aligned sector
and J<L, one can increase (2) by one. The failed word ends in 11,
leaving an aligned word followed by 1 as the new left prefix.
Its next sweep ends in 1. This causes an immediate second descent,
taking one step and resetting to a marker in width b+2, for a
further cost of two ordinary sweeps in the bound just proved.

Consequently any gap below 3L+3-2/p is decided by the peak test,
including its exact reflected source. At excess d above 2L-2/p
in this window, one can also list the possible schedules in
exp(O(d)) time apart from padding. Indeed 2a+J=d, with J units
distributed among a positions. The prefix z still has to satisfy
its quiet tests and the two extension tests. In particular this
enumeration alone does not count how many z pass.

## 2. One positive hold and the first lifts

If v has no inverse terminal at times 1 through L-2/p, then a=0,
so g=2L-2/p. Otherwise let j be the first such time. Write

    B^(-j) v = z || O_(pa),       z nonterminal or empty,   a>=1,
    h = a+L-j+p-1.

In this section a counts the first run exposed. If z is nonterminal
at B times 0,-1,...,2-h, the complete peak data are

    q  = 0^(pa-1) || pj || 0^(pL),
    z* = F B^(2-h) z,
    g0 = 2(a+L)+j-2/p.                                     (3)

The notation pj denotes one letter. If z fails that quiet condition,
growth continues and adds at least three ticks to this g0, by at
least one new unit in each of a and J in (1). Both statements follow
from the updated slack t=p(a+L-j)-1. One or more extra trailing
ones on the exposed row would be removed with wait zero, explaining
why the full maximal run appears.

For j=1, and also for p=j=2 with a=1 modulo 3, q*=q. In fact rho
acts on the packed packet of width pj at phase 2pa-1 by the
[separator identity](cut-time-peaks.md#6-direct-tests-for-terminal-gaps).
It fixes a singleton at any phase and 20 at odd phases. For p=j=2,
the images of 4000 at a=1,2,0 modulo 3 are respectively

    4000, 2020, 2200.

The period of 4000 under A is six, so these checks suffice at all a.
The last two schedules always fail. After a successful hold 2 at
the end of an aligned pair, appending one more singleton and sweeping
leaves it terminal. This excludes 2200. For 2020 the first hold ends
in 1300, which forces the second to fail as shown next.

Put C=20 for p=1 and C=1300 for p=2. At any allowed prefix z,

    B(z || u) = Bz || B u                       if Bz is nonterminal,
                (Bz)[:-p] || B(O_p || u)       otherwise.     (4)

Empty prefixes use the first case. For p=1 this is the boundary
gate. For p=2 the first sweep factors since Az ends in zero,
and B(11 || u)=1 || A(1 || A u). Also

    B(O_(pr)) = C^floor(r/2) || O_(p (r mod 2)).

This follows by sweeping all ones, and in the native case sweeping
the resulting copies of 20. Thus the first tested tick of (3) ends
in zero exactly when [Bz terminal] = a mod 2. In the native case
the next tick also ends in zero since the first output ends in C
and B(C)=3100, B(11 || C)=150000. Applying (4) after appending 11
to a word ending in C therefore gives a terminal, proving the
remaining rejection of 2020.

In all the cases with q*=q considered here, the full equality
criterion in (3) is consequently as follows.

* At odd a, Y=Bz is terminal with incoming gap **exactly h**, from
  X=B^(1-h) z. The interior rows are the quiet tests and B z*=F X.
* At even a, the h+1 rows Bz,z,...,B^(1-h) z are all nonterminal.
  An empty prefix passes every test.

For a concrete lift take any lower interval X to Y of length h>=3.
Choose 1<=r<=floor((h-1)/2). Use j=1 or, when p=2 and r=1 modulo
3, also j=2. Then a=2r-1 is odd. Set

    L=h+j-2r+2-p,
    M(Y)=B^(j-1)(Y[:-p] || C^r) || O_(pL).

The preceding calculation proves a new exact interval

    F M(F X)  -->  M(Y),       gap 2h+3(j-1)+2-p.             (5)

The width increases by p(h+j-p+1). Indeed L-j>=2/p, and (4)
gives the prefix in (3). The recovered a is maximal since
z=B^(-1)Y is nonterminal. These are injective extensions on the
given lower intervals, by the invertibility of B and the fixed
suffixes. They preserve erodibility in both directions. Reversing
the construction removes pL ones, undoes j ticks and removes pa
ones, leaving B^(-1)Y. Each is an allowed reverse-erasure step or
an ordinary sweep.

## 3. Spectra

For ordinary sweeps, a nonzero alpha requires L>=3 and yields
g>=2L+1>=7. At 7 equality would require L=3, a=J=1. The odd
case in (3) then demands a lower gap of three, already excluded.
An all-one word of width m>=2 gives every even gap 2m-2. At every
m>=5 take 20 followed by m-2 ones. Its schedule is 01 followed
by zeros and is admissible and self-reflected, giving 2m-1.
Width one provides gap one.

For native ticks the baseline 2L-1 gives all positive odd values by
taking all ones. Any nonzero alpha requires L>=2 and g>=2L+2,
excluding 2 and 4. Gap six is (5) at h=3, r=j=1 with Y=1111.
For every L>=2 take 1300 followed by 2L ones. This is the even
case a=2, j=1, z empty, giving g=2L+4. All displayed witnesses
erase by popping ones and undoing the indicated holds.

## 4. A whole lower interval inside the native gap

Keep p=2 for the rest of the note. For L>=2 and 1<=j<L define

    w_(L,j) = 11 || B^(-j) O_(2L)
            = 11 || (2j+1) || O_(2L-2j-1) || 0^(2j).

These words are **silent**. The first three entries give native
colors chi=0, eta=1 and the first balanced cut at or after three
is the full width. Apply the
[permanent height floor](color-floor-profiles.md). Moreover

    F w_(L,j) = B^(1-L) w_(L,L-j).                          (6)

Indeed applying A^(2L-1) to the left side gives
20 || B^j R_(2L) by the reflected split, since D O_(2L)=R_(2L)
is the packed root. The same result comes from A w_(L,L-j) by
the ordinary root ramp.

Given X to Y of native gap h, put z=B^(-1)Y. Require B^i(z || 11)
nonterminal for i=1,...,j. This is automatic for j<=2 by (4).
Set

    y = B^j(z || 11) || O_(2L),       H=h+L+j.

Then the incoming native gap g of y satisfies

    g >= H,
    F B^(-H) y = (F X)[:-2] || B(11 || B^h w_(L,L-j)).       (7)

This applies to **every** first exposure with a=1 in section 2,
even if the peak grows further. Indeed Y=Bz is forced terminal
by (4). The width difference is 2(L+1), independent of h.

The first j inverse ticks factor through the trailing ones and
reach z || w_(L,j), with no terminal along those ticks. A step
forward factors as I Y || A w_(L,j), since A z ends in zero.
Use the [transmission identity](cut-time-transmission.md#1-suffix-readout-until-the-reflected-cut-reappears)
on that word with lower ordinary gap 2h and suffix width 2(L+1).
The suffix is silent. The final reflected step is (3) of that note,
with suffix A B^(h+L-1) F w_(L,j). Use (6) and
1 || A(1 || A u)=B(11 || u) to get (7). The elapsed number of
ordinary steps from y is 2(j-1)+2h+2(L+1)=2H.

There are two useful phase rules. Put P equal to the B-period of
w_(L,L-j). If B^h w_(L,L-j) = w_(L,i) and the i hold tests pass
over B^(-1) F X, the exact gap is

    g = h+L+j+i-1.                                          (8)

Indeed the reflected row in (7) is the first step of that extension,
and its next i-1 steps reach the terminal at the end of that extension.
No earlier terminal is possible by the same factorization of the
trailing ones. In particular,

* h=0 modulo P always gives i=L-j.
* For j<=2, h=L+2-j modulo P always gives i=j.

For the second assertion, take q=0 || 2j || 0^(2L) in the peak
identities. Then V(q)=w_(L,j), rho(q)=q, and
D V(q)=Gamma(q) by D Gamma(q)=A^t Gamma(rho(q)) and reversal.
Here t=2(L+1-j)-1. Applying A^t gives V(q) again, which together
with (6) is B^(L+2-j) w_(L,L-j)=w_(L,j). This proves the claimed
residue. The special case L=2,j=1 has P=3 and can be iterated
at any gap divisible by three.

The evaluation of (7) still requires a silent power. The code
charges explicit discovery through one period or the requested
horizon. In particular (7) supplies no cheap general value of P.

## 5. Census through the first eight native offsets

Count terminal words y of width n ending in exactly 2L ones by their
incoming paired gap g. For aligned words of width m let

* Q_m(k) count k successive nonterminal rows, including the first
  row, with the empty word always nonterminal.
* G_m(k) count terminal destinations with incoming gap k.
* T_m(k) count the same gaps X to Y with both Y and F X satisfying
  the following guard. The next two B ticks must not both be terminal.

Absent widths give zero. Put m=n-2L. At L=1 all words counted have
gap one and their number is Q_m(1). For L>=2 the exact counts are

| g | Number |
| --- | --- |
| below 2L-1 | 0 |
| 2L-1 | Q_m(L) |
| 2L and 2L+1 | 0 |
| 2L+2 | G_(m-2)(L+1) |
| 2L+3 | [L>=3] G_(m-2)(L) |
| 2L+4 | Q_(m-4)(L+3) + [L>=4] T_(m-2)(L-1) |
| 2L+5 | [L=2] G_(m-2)(6) |
| 2L+6 | G_(m-6)(L+3) + 2 [L=3] G_(m-2)(7) |

Here the indicators multiply the corresponding terms. These are
reductions to smaller-width counts. The table avoids any enumeration
of the larger endpoints given the smaller counts.

### Successful schedules

In (1) only 2a+J<=7 need be considered. If a=0 use the quiet case.
The contributions with J=1 are a=1,2,3 in section 2. For a=1,
J=2 that section gives (5) at j=2. For a=1,J=3 use

    rho_3(600000) = 400020.

With Y=Bz terminal, write Y=v || 11. The first three steps on
z || 11 start with v || C. At step two the suffix is either 3100
or 150000, according as Bv is nonterminal or terminal. The third
step is terminal exactly when Bv and B²v are both nonterminal, by
(4). Specifically, B(3100)=1111, B(11 || 3100)=130200, and
both B(150000) and B(11 || 150000) end in zero. This condition
is precisely the failure of the guard on Y by (4). On the other
side, after the hold of four over z* || 11, append four ones and
test one B tick. By (4) it passes exactly when the third unextended
step passes. Thus Y and F X both have to satisfy the guard, with
lower gap h=L-1. This proves the T term.

For a=1 and J>=4 the reflected packet starts 4000202. To verify
this, use rho_3(R_i)=K^(-1) A³ O_i for i=2J. It suffices to check
i=8,10,12,14,16. The seventh output of K^(-1) uses at most the
first thirteen input entries by its tail recurrence, and three
sweeps use at most three more. After the second successful hold
the output ends in C, so the final 2 shown cannot pass.

For a=2, J=2 or 3 the possible alpha are

    0004, 0202, 0006, 0204, 0402.

The first is excluded in section 2. The second and fourth already
fail the original second hold by the C test. For 0006 and 0402
the reflected schedules start 0002022 and 0222 respectively by
direct triangle evaluation, again impossible. This exhausts
all the successful schedules.

### Failed schedules

By (2) one needs L+2a<=6. At a=2 this forces L=2. A strict
failure leaves room for J<=2, hence only 0002 or 0202. The latter
is invalid and the former has the extra tick in (2), a contradiction.
At a=1, L=4 the possibilities are j=1,2,3. Their reflected tests
all fail in an aligned row if they fail at all, by the displayed
packets. The extra tick again excludes them.

The remaining cases a=1 and L=2,3 admit (7). The smaller h is
at least three since z is nonterminal and two is excluded. It is
at most L+6-j by (7), with four excluded. Here is the full finite
check of incoming upper gaps through 2L+6, including successes
already counted above. A dash means the gap exceeds that bound.

| L | j | Tested h | g in the same order |
| ---: | ---: | --- | --- |
| 2 | 1 | 3,5,6,7 | 6, –, 9, – |
| 3 | 1 | 3,5,6,7,8 | –, –, –, 12, – |
| 3 | 2 | 3,5,6,7 | 9, –, –, 12 |

For verification start the suffix at B(11 || B^h w_(L,L-j)).
If nonterminal, branch to B(u) and B(11 || u) for each current
suffix u until the first terminal or 2L+6-H further ticks.
Equation (4) includes all possibilities, even if some of the
branches are unreachable. This needs at most five further ticks,
and all branches give the displayed result. In these cases the
initial j holds always pass, giving both necessity and sufficiency
with one upper endpoint per lower endpoint for each indicated j.
The two occurrences of 12 are distinct since j is recovered from
the upper endpoint. This proves the table.

The [implementation](cut_time_native.py) gives the peak certificate,
witnesses, lifts, silent crossing and the census reduction. Run
`python -m unittest test_cut_time_native` for direct verification of
the finite tables and the census on all native endpoints through
width eighteen. These formulas leave the prevalence of the tested
intervals on the canonical orbit open.
