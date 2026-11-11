# Cap-four dynamics in the even sectors has period dividing twelve

The period-three packet background cannot occur at even canonical
widths except in a few immediately disrupted small phases. Searching
inside the actual even sectors gives a different all-width result.

**Theorem.** Let x be a nonempty Catalan state in S_0 union S_1. If
every occupancy on its ordinary orbit stays at most four, then

    A^12 x = x.

Its primitive period is therefore in {2,4,6,12}, and all four values
occur. There is an O(n)-coordinate recognizer for this entire class,
and exact arbitrary-time endpoints and terminal counts can be computed
with at most twelve construction sweeps, followed by integer arithmetic.

The proof below is **computer-assisted**: an exhaustive finite local
certificate is closed under propagation to arbitrarily many coordinates.
It does not extrapolate a finite-width census or assume the unknown
orbit has period twelve. The certificate generator and a separate
finite verifier make each enumeration explicit.

This is a structural detour, not a canonical counter. At even n>4,
every canonical orbit contains R_n with occupancy n, so none is in
this persistent cap-four class. The theorem also shows that a new
native family with growing primitive periods must allow occupancy at
least five. It places no period bound on that larger class.

## 1. Why the sector promise changes the cap-four question

A good pair is (0,even) or (odd,odd). In S_0 the aligned pairs are good.
In S_1 the head is positive even, the terminal cell is zero, and the
staggered pairs are good. A exchanges the sectors. Choose time zero
in S_0; the phase of the pairing is then t modulo two.

In the unrestricted Catalan domain, cap-four waves have primitive
period 3n-8 at every width n>=5, so no uniform period bound exists.
Their failure of the sector constraints is essential. There are native
period-four silent backgrounds, including (1,3,1,1,0,0), but their
existence alone does not establish the theorem for arbitrary inputs.

The complete finite-width scan through width 22 suggested the bound.
The argument in the next sections proves it independently of that scan.

## 2. Local graphs with the unknown neighbour retained

Every local pre-sweep coordinate has a value in {0,1,2,3,4}. For a
column with incoming flux f and old value a, put c=a+f. If b is its
right neighbour before the sweep, the outgoing flux g and new value
are exactly

| Effective value c | Outgoing g | New value |
| --- | --- | --- |
| 0 | 0 | 0 |
| 1 | -b | 1+b |
| >=2 | 1 | c-1 |

Negative c is impossible. Intermediate gate inputs may exceed four;
only the complete sweep's coordinate values are capped. A zero-flux
reset in the middle row still demands b=0.

A boundary profile consists of:

* a twelve-periodic incoming flux word f;
* a twelve-periodic mask M of allowable first-cell values;
* the parity of that cell's spatial index.

The mask remembers both payload demands from leftward pulls and the
good-pair condition across the left boundary. It does not discard the
order of those constraints.

Given a profile and a window of three cells, form all vertices
(t mod 12, a,b,c) compatible with the masks and internal sector pairs.
Try every right neighbour in {0,...,4}, also imposing its good-pair
constraint when applicable. Sweep the window, including its outgoing
gate, and keep precisely those transitions whose resulting window is
another vertex. This is a finite overapproximation: every physical
capped trajectory belongs to it, while some allowed local paths may
have no globally consistent right continuation. Overapproximation is
safe for the universal forcing tests used here.

An analogous four-cell graph at the left head has phase t mod 2,
zero incoming flux, the head's alternating parity, and the Catalan
prefix inequalities on those four cells. It has 90 vertices. Width
two is treated separately; its two states form the familiar two-cycle.

## 3. What the finite certificate checks

Every projected physical cycle is a closed walk in its local graph,
and hence lies in a cyclic strongly connected component. For every
vertex in every such component, the certificate examines **all paths**
of each length 1 through 12 staying in that component. It checks that
their projected output label is unique at each offset and that the
label at offset 12 equals the starting label.

For the head graph the label is the first three coordinates. For each
three-cell continuation graph it is just the first coordinate. Thus
the tests prove twelve-periodicity of the exported coordinates on
every recurrent path. They do not require the whole graph component
to be a simple cycle or the physical orbit to have a known period.

The head graph exports ten possible traces starting at phase zero.
They are the phase-compatible rotations of these four three-cell words:

    111,202,130,400,310,211;        period six
    113,202,130,400,310,213;        period six
    131,402,330,231;               period four
    133,402,330,233;               period four.

Each trace determines an outgoing profile. Given the known incoming
flux and consecutive coordinate values, conservation determines its
outgoing flux. At an effective value one, the next-cell mask is the
singleton demanded by the reset. The mask also imposes the pre-sweep
sector pairing when this cell is the first member of a pair.

Start from the ten head profiles. For every resulting profile, build
the three-cell graph, check all recurrent path labels, and export every
possible first-coordinate trace at phase zero. Repeat on every new
outgoing profile. The exhaustive construction terminates with:

    112 boundary profiles;
    31,248 continuation-graph vertices in total;
    254 cyclic components;
    146 exported continuation traces.

Every exported profile is in that same set of 112. Empty recurrent
graphs are allowed: those profiles cannot occur on an infinite capped
physical cycle. There is no unverified continuation class outside the
closure. The construction is [sector_four_certificate.py](sector_four_certificate.py).

## 4. From the finite certificate to every spatial width

Take a capped sector cycle of any even width n>=4. Its head projection
is a closed walk in the head graph, so its first three coordinates
have one of the certified twelve-periodic traces. The corresponding
boundary profile is therefore one of the initial ten.

Inductively suppose coordinates through j-1 have been forced and the
boundary at j has a profile in the closed set. The actual next three
cells follow the corresponding local graph. Adding the clock modulo
twelve gives a closed walk over lcm(p,12) sweeps, where p is the
still-unknown full period. This
does not assume that p divides twelve. The recurrent-path test forces
coordinate j to repeat after twelve steps and gives a certified profile
at j+1. Closure supplies the next induction step.

Near the physical end, append an infinite string of zeros for this
argument. Such padding does not alter the finite Catalan sweep: after
its internal gates the terminal coordinate is at most one, so a gate
against the appended zero is idle. The pairing constraints also extend
by zeros. Thus every required three-cell window exists, including the
last two physical coordinates.

All n coordinates are now twelve-periodic, proving A^12 x=x. Sector
alternation excludes odd periods. The four possibilities are realized by

    11;             period two
    131100;         period four
    4000;           period six
    11310200;       period twelve.

This proof uses finiteness and invertibility of the ordinary Catalan
dynamics to know that the input trajectory is cyclic. It uses no bound
on its period beyond that finiteness.

## 5. A recognizer and counter without an orbit catalogue

Validate the Catalan and sector conditions, then run at most twelve
sweeps. Reject if any occupancy exceeds four. If the root returns,
retain its primitive cycle. If it has not returned by step twelve,
reject: the theorem says its orbit cannot remain capped forever, even
if the first twelve steps happened to stay below five.

For an accepted cycle x_0,...,x_(p-1), divide a requested duration T
as T=qp+r. Its endpoint is x_r and its terminal count is

    q * sum_(i=0..p-1) (x_i)_last
      + sum_(i=0..r-1) (x_i)_last.

The construction takes at most 12(n-1) gates, O(n) coordinate scans and
O(n) stored coordinates, since p<=12. The remaining arithmetic has bit
length O(log(T+1)). No complete state-space or native-period catalogue
is constructed by [sector_bounded_four.py](sector_bounded_four.py).

## 6. A Catalan family of native four-cycles

The bounded period does not mean bounded spatial complexity. Use the
known surplus-one period-four buffer q=(1,3,1,1,0), whose next phase is
Aq=(4,0,2,0,0). Both end in zero throughout their cycles. Define blocks

    U = q || Aq,       width ten, mass twelve;
    D = (0,0),         width two, mass zero.

Replace the up and down steps of a nonempty Dyck path of size m by U
and D. Prefix surplus changes by +2 and -2 at block boundaries, and
the internal inequalities hold too. The resulting state is Catalan,
has width 12m, and lies in S_0. Every boundary remains inert; each U
has period four and each D is fixed, so the whole state has primitive
period four and zero terminal count.

The encoding is injective: the next block starts with one for U and
zero for D. All encoded states have head one, which occurs at exactly
one phase of their four-cycle. Different Dyck paths therefore give
different cycles, not merely different states on one cycle. There are
at least C_m native primitive four-cycles at width 12m. The path with
all up steps first reaches prefix surplus 2m, proving that this class
has no uniform height bound.

This uses the earlier buffer identity; the new conclusion here is its
sector-compatible Dyck-path family. It is not a new construction of
the underlying four-cycle buffer.

## 7. Verification, scope and next question

The [independent verifier](sector_bounded_four_audit.py) checks the
[saved certificate](results/sector-four-certificate.json) using
flux-balance transition equations and bitset transitive closure. It
does not call the generator's gate-update, component or profile-export
routines. All 112 profiles pass, including every allowed successor
trace and the reachability of every declared profile from a head trace.
Across head and continuation graphs it checks 31,338 vertices, 19,171
edges and 63,384 path-label conditions.

The [fresh audit](results/sector-bounded-four.json) independently builds
the partial A^2 graph on every capped S_0 state through width eighteen.
Its complete cycles are precisely the permanently capped states. All
97,359 inputs agree with the twelve-sweep recognizer; 3,977 are accepted.
At width eighteen there are 236 primitive four-cycles, nine six-cycles
and 359 twelve-cycles. This census supports the implementation; the
local certificate and spatial induction prove the all-width statement.

Additional controls check the 625 Dyck paths of sizes one through seven
and a 12,000-cell background at duration 10^100+7. The latter constructs
its primitive cycle in four sweeps, or 47,996 gates, and returns zero
terminal visits. Six focused tests pass. To reproduce the saved audit
and the tests, run from this directory:

```sh
python sector_bounded_four_audit.py
python -m unittest test_sector_bounded_four
```

The audit records source hashes and charges certificate verification,
census construction, recognizer work and literal controls separately.
Exploratory scans through width twenty-two preceded these fresh totals
and are explicitly excluded from them.

Both promises are necessary. Outside the sectors, cap-four waves have
unbounded periods. Raising the cap to five already permits the native
period-thirty cycle through (1,1,3,1,0,2,0,2,0,0), and a native
period-sixty cycle at width twelve. Both first reach occupancy five at
time eighteen, yet the recognizer correctly rejects them at time twelve
because they have not returned. These examples disprove this same
period-twelve bound at cap five; they do not prove that cap-five periods
are unbounded.

The [cap-five follow-up](sector-cap-five-witnesses.md) subsequently adds
a native eighteen-cycle and an independent silent product of period
180. Thus even a period-sixty upper bound would be false. Its shared
six-periodic head isolates a concrete forced-suffix return problem.

The native cap-four detour is complete, with the finite certificate and
its independent audit checked. It supplies a uniform recognizer,
exact powers, and a precise restriction on the next background search.
The original subexponential canonical counting objective remains open.
