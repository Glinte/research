# A permanent surplus-one cut gives an exact power factorization

The previous [color-one barrier theorem](query-costs-and-barriers.md)
left a whole silent block with no useful proper balanced prefix. The
even-sector constraint supplies a different cut: its prefix has one
extra unit of mass. Appending one zero makes that prefix an ordinary
Catalan state again. This produces two independent, smaller ordinary
power problems, with an exact endpoint and trivial outer observations.

Unlike the earlier balanced-prefix analytic kernels, this transformation
has substantial coverage in the saved hard computations. On the three
hard erasure jobs it reduces local gates by 12.2% and selected operations
by 9.5%. The two complete width-50 counter policies use about 10% fewer
selected operations. Both width-69 attempts remain capped, and one
reaches an earlier outer checkpoint than the baseline. There is no
uniform improvement or subexponential complexity theorem.

## 1. The invariant cut

Use one-based indices and prefix heights

    H_k(x) = sum_(i=1..k) x_i - k.

Let x have even width n, lie in the alternating sector S_0 union S_1,
and have chi(x)=1. Assume it is a whole color-one block: its only
possible proper balanced prefix has length one. By the previous theorem
this property persists, and x_n=0 forever.

A good pair is (0,even) or (odd,odd). S_0 has aligned good pairs;
S_1 has positive even head, terminal zero, and staggered good pairs.
These sectors alternate under A.

**Lemma.** On this domain H_2>=2 at every time.

In S_0, the first two coordinates are positive odd. Color one forces
the second to be at least three, so their sum is at least four. In
S_1, if the second coordinate is zero, color one forces the even head
to be at least four. Otherwise color one forces the second coordinate
to be at least three. The bound follows in both sectors.

Define

    m(x) = min { k>=2 : H_k(x)=1 }.

It exists because H_(n-1)=1. All intervening heights H_2,...,H_(m-1)
exceed one: they start at H_2>=2, can fall by at most one per cell,
and cannot reach zero on a whole block.

**Theorem.** The value m is invariant under A, and coordinate x_m is
zero at every time. Moreover m is odd and 5<=m<=n-1.

Here is the needed height form of contact locality. Immediately before
gate k, the height at k is its old value v, and the height to its left
is the already updated value u. The gate's effective left occupancy is
v-u+1. For any integer h:

* if u>h and v>h, the updated height at k is still greater than h;
* if u>h and v=h, nonnegativity forces u=h+1 and occupancy zero, so
  the updated height remains h.

For the first assertion, an occupancy-zero gate keeps v; an occupancy-one
gate increases it; a push decreases it by one, but then v>=u+1>=h+2.
This proves both assertions directly from the original gate.

Apply the rule with h=1, starting from the all-time bound H_2>=2.
Induction across the sweep preserves every strict height before m and
the equality H_m=1. Iterating proves that m is permanent. Since
H_(m-1)>=2, the identity x_m=1+H_m-H_(m-1), together with x_m>=0,
forces x_m=0 and H_(m-1)=2.

In S_0 every even-indexed height is even, so the first height one is
at an odd index. In S_1 every odd-indexed height is odd. If the first
height one occurred at even k, its preceding odd height would be at
least three, and could not fall to one in a single coordinate. Thus
m is odd in either phase. Color one gives H_3>=2; the parity argument
then excludes m=4, proving m>=5.

## 2. Two smaller ordinary powers

Write

    x = q || y || 0,       |q|=m,
    u = q || 0.

Then u and y are Catalan. The prefix q has mass m+1. Every proper
height after its cut and before the final zero is at least one, so
subtracting H_m=1 leaves nonnegative heights for y. Its mass equals
its width because x_n=0. The sector pair rules give

    u in the same sector as x,
    y in the opposite sector when nonempty.

For example, in S_0 the boundary good pair is (q_m,y_1)=(0,even),
and the remaining pairs of y are staggered; its last coordinate is
zero. In S_1 its pairs are aligned. The zero appended to q completes
its own required sector boundary in both cases.

The permanent zero q_m makes its outgoing gate inactive. Therefore
q evolves independently. Appending its zero does not change that
dynamics, and A^t(u) always ends in zero. The ordinary Catalan suffix
y evolves independently too: its swept terminal coordinate is at most
one, so its gate against the final zero is inactive. Consequently

    A_n^t(x) = A_(m+1)^t(u)[:-1] || A_(n-m-1)^t(y) || 0.   (1)

This holds for every t>=0, with the empty word allowed. If m<n-1,
both factors are nonempty, have smaller even width, and their widths
sum to n. The source's full terminal count is zero. Its only possible
proper marker is the singleton head, which deletes at time one.
Thus (1) supplies the entire profile required by the recursive engine.

The primitive period is also exactly lcm(p(u),p(y)), taking the empty
factor to have period one. The join is injective on the pair of factor
states. This identity does not make either unknown factor period free.

Recognition and assembly cost O(n) coordinate work plus clock arithmetic.
The two required powers have the **same** horizon as the original.
There is no guaranteed fractional reduction of the larger width, and
the case m=n-1 gives no reduction at all. Equation (1) alone therefore
does not give a subexponential recurrence.

## 3. The implementation changes actual recursive construction

`SurplusProfileEngine` subclasses the baseline engine and applies (1)
to eligible uncached positive-horizon powers. It charges failed and
successful recognition, copied coordinates, both recursive subqueries,
profile construction, and cache storage. Other code and power requests
use the baseline rules. No decomposition, clock, period, or reference
endpoint is supplied to the counter.

The earlier analytic kernels required a balanced silent prefix with a
known waveform. Here the cut is unbalanced and neither factor needs a
known period or waveform. That is the new ingredient; merely caching
additional known balanced-prefix profiles could not make this split.

The three representative powers saved by the previous profiler give:

| Source width | Horizon | Factor widths | Old gates | New gates | Old selected ops | New selected ops |
|---:|---:|---|---:|---:|---:|---:|
| 34 | 435 | 24 + 10 | 14355 | 10179 | 63378 | 47636 |
| 26 | 435 | no proper split | 10875 | 10875 | 49383 | 49466 |
| 26 | 435 | 24 + 2 | 10875 | 10008 | 49453 | 46353 |

These are cold engine totals, including auxiliary code construction.
Literal sweep counts need not fall: the first row uses 471 versus 436
sweeps, but on smaller inputs. Gate and selected-operation accounting
therefore matter alongside sweep counts.

## 4. Matched complete-counter and hard-code audit

The audit reuses exactly the baseline domains, cut policies, caps and
independent references. All 2055 Catalan states through width eight are
checked under both cut policies, with horizons 0,1,7,31. All 33 completed
canonical controls agree on period, terminal visits, parity and pulse
count. Both width-69 attempts remain incomplete and return no period.

| Complete counter | Old selected ops | New selected ops | Old gates | New gates |
|---|---:|---:|---:|---:|
| n=35, largest cut | 15533493 | 15856193 | 3343540 | 3343392 |
| n=50, largest cut | 55468332 | 49874404 | 13380873 | 11716808 |
| n=50, balanced cut | 52564732 | 46925010 | 12728953 | 11065158 |

All three complete hard deletion codes also match independent replay:

| Width / erasure clock | Old gates | New gates | Old selected ops | New selected ops | Splits |
|---|---:|---:|---:|---:|---:|
| 50 / 366482 | 11008201 | 9394360 | 46282657 | 40641363 | 2343 |
| 42 / 73100 | 1488026 | 1445542 | 6377937 | 6406586 | 265 |
| 48 / 70968 | 1461717 | 1419697 | 6246240 | 6278999 | 265 |

Their total is 12259599 gates versus 13957944, and 53326948 selected
operations versus 58906834. Recognition costs slightly outweigh savings
on the latter two jobs. This is measured coverage, not a uniform speedup.

At n=69 the largest-cut run reaches the 200000-record cap after
1922119 literal sweeps, at outer clock 68. The balanced run reaches
the 300-million-operation cap after 1919813 literal sweeps, at outer
clock 73359. Its baseline had reached outer clock 439841 before its
record cap. Partial runs are not comparable as completed counts; the
new transformation can increase recursive construction enough to hurt.

Four new tests and 21 with related suites pass. The all-state transition
test through width ten checks factor domains, sector phases, invariance
of the cut, and the exact joined successor. Further tests check complete
profiles, both cache modes, cap cleanup, actual hard queries, and cold
canonical controls. The matched audit pays 1689559 independent reference
sweeps and 55860809 gates. Additional power and embedding checks pay
39188 sweeps and 994814 gates. Source and fixture hashes are recorded.

## 5. The remaining no-split class still contains general native dynamics

The factorization does not certify that a block with m=n-1 is simple.
There is a constant-overhead embedding of every even-sector ordinary
trajectory into exactly that remaining class.

Two explicit eight-cell buffers are

    Q_16=(5,5,0,0,0,0,0,0),
    Q_18=(3,3,3,1,0,0,0,0).

They have mass ten and primitive periods sixteen and eighteen. Complete
finite certificates verify that their terminal coordinate is always
zero, their heights from cut two onward are always at least two, and
Q_h(t)||00 lies in sector t mod 2. These statements cost 34 fixed
sweeps to verify and do not depend on the embedded width.

For x in sector s, put

    E_h(x) = Q_h(s) || x || 00.

Its width is n+10. It is a whole color-one block in the same sector
as x. All heights from cut two through the embedded x are at least
two, so its first height-one cut is the penultimate cut: it has no
proper split of type (1). Nevertheless inert boundary gates give

    A^t E_h(x) = Q_h(s+t) || A^t x || 00.                (2)

Thus endpoint powering on the remaining class includes arbitrary
native endpoint powering with constant overhead. For an inner primitive
period p, the two outer periods are L_16=lcm(16,p) and L_18=lcm(18,p).
Every native period is even, and gcd(16,18)=2, so

    p = gcd(L_16,L_18).

The multiplier L_18/p=18/gcd(18,p) is odd. The parity of visits to the
**inner** terminal coordinate over that outer lap therefore equals the
inner terminal-visit parity. For canonical inner roots at even n, two
period queries and this marked parity recover the exact pulse count.
The outer terminal bit is constantly zero and cannot replace that mark.

This sharpens the earlier [stopped embedding](stopped-sweep-embedding.md)
to the native, whole-barrier, surplus-indecomposable class. It is a
reduction, not an algorithmic lower bound, and fast endpoint powering
alone is not claimed to solve period finding. A separate audit checks
all 1376 embedded native transitions through inner width ten and both
primitive outer laps for canonical even widths 2--24, paying 49882
sweeps and 1383610 gates.

## 6. Next construction target

Retain (1) as a verified transformation with real hard-query coverage.
The next mathematical question is whether other invariant height floors
certify inactive cuts with larger surplus, or whether the remaining
cores admit a different return transformation. Any extension must
identify its new input promise, reconstruct exact endpoints, and be
tested against the remaining costly cores. The constant-buffer reduction
above prevents treating the whole no-split class as an automatically
easy base case. The original subexponential counting objective remains
open.

Implementation: [surplus_profiles.py](surplus_profiles.py).
Reproduction: `python surplus_profile_audit.py` and
`python surplus_core_embedding.py`.
Evidence: [surplus-profiles.json](results/surplus-profiles.json) and
[surplus-core-embedding.json](results/surplus-core-embedding.json).
