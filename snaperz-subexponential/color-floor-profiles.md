# Joint native colors give permanent height floors and exact power factors

The two known invariant bits can be used to construct endpoints, not
only filter states. In the even sectors they imply the all-time bound

    H_3 >= kappa = 2 chi + eta.

Every first descending crossing of kappa-1,...,0 to the right of cut
three is therefore permanent and has a zero coordinate. Completing the
leading overfull prefix with zeros and removing the intervening separator
zeros gives independent ordinary Catalan factors. Their widths sum to
the original width, and all nontrivial decompositions use smaller powers.

The bound also proves that every native state with either color nonzero
has a directly certified silent prefix. Thus every erodible state in
the even sectors has both colors zero. The converse is false.

The resulting counter reduces selected work on the three saved hard
codes by 10.9% relative to the original profile engine, versus 9.5% for
the preceding surplus-one transformation. All completed counts match
independent references. Both width-69 attempts remain capped; no
subexponential bound or uniform speedup is established.

## 1. Derive the sharp height floor

Use one-based coordinates and H_k=sum_(i=1..k)(x_i-1). Write the first
four coordinates as (a,b,c,d). The established invariant formulas are

    chi = [b>=2 and c>0]     if a=1,
          [a>=3 and c>0]     if b=0,
          [b>=2]            otherwise;

    eta = 0 if (c=1 and b>0) or (d=0 and (b=0 or c=0)),
          1 otherwise.

Their all-width invariance is proved in [Round 38](round38.md) and the
[four-cell certificate](cubic-boolean-invariants.md). A good pair is
(0,even) or (odd,odd). Sector S_0 has aligned good pairs, while S_1
has positive even head, terminal zero, and staggered good pairs. A
exchanges these sectors.

**Theorem.** Every even-sector Catalan state satisfies

    a+b+c-3 >= 2 chi + eta.                              (1)

Here is a direct case proof. In S_0, a,b are positive odd, and either
c is positive odd or c=0 with d even.

* If c=1, eta=0 and chi=[b>=3]. Then a+b+c-3>=2 chi.
* If c>=3, eta=1 and chi=[b>=3]. The height is at least 2+2 chi.
* If c=0, chi=1 exactly when a,b>=3. Prefix validity forces
  a+b>=4 even when chi=0. Thus the height is at least 1 for chi=0
  and at least 3 for chi=1, which suffices for either eta.

In S_1, a is positive even and (b,c) is good.

* If b=0, c is even and a+c>=4. Color one requires a>=4,c>=2,
  so the height is at least 3 then, and at least 1 otherwise.
* If b,c are positive odd, chi=[b>=3] and eta=[c>=3]. The height
  is at least 1+2 chi+2 eta, which implies (1).

Because both colors are conserved and sector membership alternates,
(1) holds throughout the entire trajectory, without knowing its period.

The bound is sharp for each color pair. The following S_0 states attain
H_3=kappa at their displayed phases:

| (chi,eta) | State | H_3 |
|---|---|---:|
| (0,0) | (1,1,1,1) | 0 |
| (0,1) | (1,3,0,2,0,0) | 1 |
| (1,0) | (1,3,1,1,0,0) | 2 |
| (1,1) | (3,3,0,2,0,0,0,0) | 3 |

A stronger uniform H_3 bound needs information beyond those two bits.
This does not exclude bounds at other cuts or using a richer invariant.

The audit additionally checks all 197 admissible native prefix categories
using values 0,1,2,3,4,5. Values at least four reduce to four when even
and five when odd; this preserves all relevant zero/one tests, parity,
and prefix inequalities through four, while only decreasing H_3. This
is an independent finite check of the bound, not the basis for an
extrapolation to untested widths.

## 2. Permanent crossings of each lower height

Suppose kappa>0. For h=kappa-1,...,0 let m_h be the first cut k>=3
with H_k=h. Every such cut exists because H_3>=kappa, H_n=0, and a
coordinate decreases the height by at most one. They are ordered

    m_(kappa-1) < ... < m_1 < m_0.

The height-locality argument from the
[surplus-one theorem](surplus-profiles.md) applies at every level h.
Before a gate, let v be its old right height and u its updated left
height. Its effective left occupancy is v-u+1. If u,v>h the new right
height remains greater than h; if u>h and v=h, nonnegativity forces
u=h+1 and occupancy zero, preserving v=h.

Start from the invariant lower bound at cut three and induct to the
right. Every height before m_h stays above h, and H_(m_h)=h stays
fixed. Consequently every m_h is invariant and

    x_(m_h)=0,    H_(m_h-1)=h+1                           (2)

at every time. These gates are permanently inactive, including when
the prefix has positive surplus. The cut m_0 bounds a silent balanced
prefix. It need not be the largest silent prefix or the full erasure core.

The native pairing rules also give m_h congruent to h modulo two.
In S_0 even cuts have even height; at an odd first crossing, (2) forces
the height to be odd. In S_1 odd cuts have odd height, and the same
one-step descent argument handles even cuts.

## 3. The factorization and its observations

Put h=kappa-1 and define

    q = x[:m_h],               u = q || 0^h,
    y_j = x[m_j:m_(j-1)-1],    j=h,...,1,
    z = x[m_0:].

Thus the original word is

    x = q || y_h || 0 || ... || y_1 || 0 || z.             (3)

Every displayed y_j and z is Catalan or empty. Between first crossings
of levels j and j-1, each proper relative height is nonnegative; the
last zero consumes exactly one unit of surplus. Removing that zero
therefore leaves a balanced Catalan word. The word u is Catalan because
q has surplus h and its h appended zeros consume that surplus. All
nonempty factors lie in even sectors, and

    |u| + sum_j |y_j| + |z| = n.                          (4)

The q boundary is inactive by (2). Every y_j has no incoming flux, and
its swept terminal value is at most one, so its gate against the next
separator zero is inactive too. The same reasoning applies to the
zeros completing u. Therefore, at every supplied time t,

    A^t(x) = A^t(u) with its last h zeros removed
             || A^t(y_h) || 0 || ... || A^t(y_1) || 0
             || A^t(z).                                  (5)

For h=0, remove no zeros and there are no y factors. Nonempty factors
evolve independently. Their primitive periods combine by lcm, but
neither those periods nor their powered endpoints are supplied for free.
When every factor other than u is empty, (5) has no smaller power query
and the implementation falls back to the ordinary engine.

The whole balanced prefix ending at m_0 is silent. Therefore the full
terminal-visit count comes only from z, or is zero if z is empty. Since
H_3>0 and every height before m_0 after cut three is positive, the only
initial balanced prefixes before that shield have lengths one or two.
Their deletion codes are explicit:

    C(1)=(1),       C(2,0)=(1,2),       C(1,1)=(2,3).

Truncate these codes at t. For an initial marker of length k>=m_0,
use the z profile's marker of length k-m_0; its event times do not change.
This supplies every marker event required by the mutual code/power
recursion, not just the endpoint.

## 4. A necessary condition for native erodibility

Every native state with kappa>0 has the silent prefix ending at m_0,
so it cannot erase completely. Hence

    native erodible => chi=eta=0.                        (6)

The native promise matters: (1,1,2,0) has eta=1 and is erodible outside
the even sectors. Nor does the converse of (6) hold. The native state
(1,1,1,3,1,1,0,0) has both colors zero and the following silent eight-cycle:

    11131100 -> 20402000 -> 15001100 -> 60002000
             -> 51001100 -> 41102000 -> 31130000 -> 21131000
             -> 11131100.

Each digit is one occupancy. Direct independent scalar evaluation checks
the eight transitions. Thus the new shield test remains a sufficient
certificate on nonzero colors, not a complete membership or erodibility
test on the zero fiber.

## 5. Implementation and validation

`ColorFloorEngine` replaces eligible power queries by (5), and answers
native nonzero-color code queries with the certified shield m_0. It
charges recognition misses, factor construction, all smaller queries,
endpoint assembly, observations and storage. The unchanged engine
handles other requests, including irreducible leading factors.

The transition audit examines all 23713 Catalan inputs through width ten.
There are 204,142,38 recognized inputs at levels kappa=1,2,3, respectively;
50,64,12 have a nontrivial split. It checks every factor's domain, the
joined successor, permanent cuts and the silent leading factor. The
197-category floor check is separate. Four new tests and 16 with related
suites pass, including all small profiles under both cut policies and
both cache settings, tiny marker events, honest caps and cold counters.

The matched audit reuses the baseline's 2055 small states through width
eight under both cut policies, horizons 0,1,7,31, 35 cold canonical
attempts, three hard codes, and three huge-power controls. All 33
completed canonical counts and all three hard codes agree with references.

| Complete counter | Original selected ops | Surplus-one ops | Joint-floor ops |
|---|---:|---:|---:|
| n=35, largest cut | 15533493 | 15856193 | 15987652 |
| n=50, largest cut | 55468332 | 49874404 | 49069893 |
| n=50, balanced cut | 52564732 | 46925010 | 45794933 |

| Hard code width | Original selected ops | Surplus-one ops | Joint-floor ops | Joint-floor gates |
|---:|---:|---:|---:|---:|
| 50 | 46282657 | 40641363 | 39844586 | 9040802 |
| 42 | 6377937 | 6406586 | 6389224 | 1421758 |
| 48 | 6246240 | 6278999 | 6257933 | 1395936 |

Across the hard codes, selected work is 52491743 versus the original
58906834, and gate work is 11858496 versus 13957944. Relative to the
preceding surplus-only counter, the additional savings are 1.6% in
selected work and 3.3% in gates. The latter two jobs still use slightly
more selected work than the original because recognition costs matter.

The hard jobs use respectively 1929,155,156 level-three power splits,
so the stronger height floor has actual coverage. They also use
115,13,14 level-one splits, and 1715,188,185 level-two splits. There
are no new shield-code certificates in these three jobs: their saving
comes from power decomposition, not faster rejection of code requests.

At n=69 the largest-cut run reaches the 200000-record cap at outer
clock 68, after 1854722 literal sweeps and 225493272 selected operations.
The balanced run reaches the two-million-sweep cap at outer clock
439841, after 293873597 selected operations. Neither returns a period.
This restores the balanced run's baseline outer checkpoint compared
with the previous variant's earlier operation cap, but it does not
complete that computation or establish a uniform improvement.

Fresh matched references cost 1689559 sweeps and 55860809 gates; the
separate factor-transition checks cost 898 sweeps and 6470 gates. The
eight-step converse counterexample is an additional tiny scalar check.
The audit stores source and fixture hashes. Its ledgers are selected
operations and retained references, not full bit or memory bounds.

## 6. What the construction still needs

This adds an all-width exact transformation, with paid construction and
observations, to the actual recursive counter. It does not bound the
largest remaining factor away from n. The bound at H_3 is sharp for
the known bits, and the previously proved
[constant-overhead core embedding](surplus-profiles.md#5-the-remaining-no-split-class-still-contains-general-native-dynamics)
also cautions against treating the residual dynamics as automatically easy.
That embedding concerns absence of the earlier surplus-one split; it
is not asserted to avoid every new joint-floor split.

The next useful test is a charged, exact prefix-reachability calculation
on the remaining costly cores, looking for a stronger height floor than
the two colors supply. Its purpose would be to construct an additional
independent factor, not merely refine a membership filter. Require a
proved persistent floor and a valid endpoint join before integrating
anything into the counter. If the local overapproximation loses that
information, do not keep enlarging it without another structural idea.
The subexponential counting objective remains open.

Implementation: [color_floor_profiles.py](color_floor_profiles.py).
Reproduction: `python color_floor_audit.py`.
Evidence: [results/color-floor-profiles.json](results/color-floor-profiles.json).
