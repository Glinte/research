# Which ordinary cycles extend without a changed arrow?

The physical/ordinary sweep factorization gives a complete classification
of ordinary cycles on which deleting the last unit commutes with each
sweep. The criterion is an even-run condition on the rightmost-position
history. Its iteration reduces to an explicit operation on cyclic binary
words: the only indefinitely repeatable active extension has maximum
indicator 110110..., and every compatible extension chain increases its
primitive period by at most a factor of two.

This is a structural result about projection-compatible cycles. It does
not evaluate the changed-arrow return map or the canonical period. The
canonical cycle at width N>=3 contains a changed arrow at its root.

The subsequent [terminal-three theorem](terminal-three-barrier.md) proves
that every erodible seed has at most two successive compatible extensions,
and every infinite compatible chain is silent. In particular, the formal
persistent case d=0 cannot be realized by an entire ordinary cycle: its
terminal word would have primitive period three. Conditional finite
transitions in `PersistentExtension` at d=0 remain valid; their assumed
terminal pattern must break within width+2 observations.

The [canonical follow-up](canonical-root-extension.md) handles cycles
with exactly that one exceptional source. Its terminal-word rule is
binary integration, with an exact guard and a bounded iteration depth.

## 1. A fall cannot be followed by a stay

Let r(x) be the rightmost occupied index of a blockless Catalan state.
The [payload theorem](payload-record-maxima.md) gives
r(Ax)-r(x) in {-1,0,1}. There is an additional universal constraint:

    r(Ax)=r(x)-1  implies  r(A^2 x) != r(Ax).              (1)

A fall occurs only when the preceding singleton pulls the last occupied
segment. The resulting last occupancy is at least two. On the next
sweep it either gets pulled left again or pushes a new singleton right;
it cannot stay at the same last position. Thus a descending run has no
stationary steps before its first subsequent rise.

## 2. The complete one-width extension rule

Take a primitive A_n cycle C of period p. Let m=max_(x in C) r(x), and
write its cyclic maximum indicator as

    b_t = [r(A_n^t x)=m],          0<=t<p.

An ordinary cycle at width n+1 is called compatible over C if its
payload deletion follows A_n at every step and covers C. Equivalently
it avoids all changed arrows in the
[sweep-surgery factorization](payload-sweep-surgery.md).

There are always n-m-1 isolated compatible cycles of period p: put the
payload at any fixed j in {m+2,...,n}. The remaining recurrent payload
positions form the active part above C.

If r is constant on C, every step swaps active positions m,m+1. There
are two active p-cycles when p is even, and one active 2p-cycle when p
is odd. All are ordinary cycles too, since no piston rise can trigger
a changed arrow.

If r varies on C, there is exactly one active compatible cycle if
every cyclic run of ones in b has even length, and none otherwise.
When it exists, its primitive period is p. At a phase below m its
payload is at m+1. During each maximum run, its successive positions are

    m, m+1, m, m+1, ... .                                 (2)

**Necessity and uniqueness.** At a departure from m, a payload joined
at m follows the falling last piston. By (1), it remains joined through
the entire descending run and meets a changed arrow at the first rise.
Consequently any compatible recurrent lift must have its payload at
m+1 at every such departure. It stays there throughout the intervening
excursion below m. At the returning rise to m it is pulled to m. Stays
at m then swap the two active positions. Reaching the next departure
at m+1 is possible exactly when that maximum run has even length.
These requirements determine every active payload position uniquely.

**Sufficiency.** Formula (2), with position m+1 below the maximum,
follows every physical payload update and never presents a joined
payload to a rising piston. Hence every step agrees with the ordinary
sweep. Projection to the primitive base cycle forces period p.

The physical fibre classification exhausts all possible recurrent lifts,
so there are no additional compatible cycles. This supplies the full
list, including the constant-height and isolated cases.

## 3. Iterating the active extension is a binary-word operation

Assume b is nonconstant and all its one-runs have even length. The
new maximum piston position is m+1. By (2), its indicator F(b) equals
one outside the old maximum runs and alternates 0,1 inside them:

    1^(2k) -> (01)^k,       each old zero -> 1.            (3)

The phase is determined cyclically: the first one after a zero becomes
zero. This is an exact temporal symbolic rule, not a fitted substitution.

Let the cyclic one-run lengths be 2k_i and their following zero-run
lengths be g_i>=1. The new word has a one-run of length one between
successive zeros within an old run whenever k_i>=2. Between old runs,
its new one-run length is g_i+1. It follows that a second active lift
exists precisely when

    every k_i=1 and every g_i is odd.                     (4)

A third active lift additionally requires every g_i=1. In that case
b is a cyclic rotation of (110)^q, and F merely rotates its missing
phase:

    110 -> 011 -> 101 -> 110.                             (5)

Therefore a nonconstant base cycle has:

- no active extension if it has an odd maximum run;
- exactly one successive active extension if it passes the even-run
  test but fails (4);
- exactly two if it passes (4) and some g_i>1;
- a unique infinite active chain exactly when b is (110)^q up to phase.

A constant-height active extension has alternating maximum indicator
01, whether its period was preserved or doubled, so it has no further
active extension. The three cases familiar from bounded-three cycles
now have a general explanation: the period-five tail extends twice
(widths three, four and five), the singleton extends once to the
two-cycle, and the silent three-cycle blocks extend indefinitely. Those
examples were known; the necessity statement here has no occupancy cap.

## 4. Periods and all compatible extension chains

An isolated extension preserves period. A variable-height active
extension also preserves it. The only doubling occurs at an odd-period
constant-height cycle; after that the period is even, so no later
constant-height extension can double it again. Hence every compatible
extension chain starting from a period-p cycle has periods in

    {p,2p},                                              (6)

at every width, no matter how its extension choices are made.

Let d=n-1-m be the distance of the maximal occupied position from the
terminal coordinate. An active extension preserves d. An isolated
extension at j>=m+2 changes it to n-j<=d-1 and has constant height.
Starting from a cycle whose maximum word is not (110)^q, at most two
active extensions are possible before the first isolated extension,
and at most one after each isolated extension. There are at most d
isolated extensions. More precisely, a varying-height seed with a
successive active extensions has maximum chain length 2d+a; a constant
seed has maximum length 2d+1. Both are attained: take the available
active steps first, then repeatedly choose the nearest isolated payload
and its active extension. The upper bound 2d+2 is therefore uniform over
nonpersistent seeds. These finite bounds do not apply to persistent seeds.

No nonpersistent word can become persistent: (3) could have all one-runs
of length two and zero-runs of length one only if the original word
already did. Constant and isolated cases cannot enter this class either.
Thus an infinite compatible chain exists exactly for a seed with maximum
word (110)^q, and it must always choose its unique active extension.
An isolated choice leaves that infinite branch permanently. A persistent
seed with d>0 can postpone such a choice arbitrarily long, so there is
no uniform bound on the lengths of its finite terminating branches.

Formula (6) excludes compatible payload extension as an iterated period
amplifier. It does not constrain cycles that cross changed arrows, or
algorithms that process those arrows. In particular it is not a lower
bound on the complexity of computing p_n.

## 5. A closed coordinate formula for the infinite chain

For the persistent case label temporal phases s=0,1,2 so that the
maximum word is 1,1,0. In fact the rightmost positions are
m,m,m-1: entering and leaving a maximum changes position by one.
After k active extensions, the added unit at extension h lies at

    m+h-1  if h == s+1 (mod 3),
    m+h    otherwise,             1<=h<=k.                (7)

Thus the original state changes only at coordinate m and farther right.
At an interior new coordinate m+i, 1<=i<k, the added occupancy is

    1 - [i == s+1 (mod 3)] + [i == s (mod 3)].             (8)

This is a rotating 0,1,2 tail. Coordinate m gets one extra unit exactly
when s=0 and k>0. Coordinate m+k gets a unit unless k==s+1 modulo three.
The rightmost position is

    m+k-[k == s+1 (mod 3)].                               (9)

These formulas include k=0 through the original state's phase. They
give constant arithmetic work per coordinate for a symbolic extension
count, and O(n+k) coordinate work for an explicit state. They contain no
orbit search. Actual base evolution remains a separate input.

The formula also intertwines one ordinary step whenever the base step
has the indicated pair of rightmost positions: extension at phase s
followed by the sweep equals extension of the base successor at phase
s+1 modulo three. This follows by applying the one-lift table repeatedly;
no future trajectory needs to be assumed for that one-step identity.

If d>0, every extension remains terminal-zero. If d=0, its terminal
indicator is one except at phase k-1 modulo three. Exact counts over
a supplied duration are therefore obtained by counting one residue
class modulo three. A full persistent cycle has period divisible by
three and retains its original primitive period under all these lifts.

## 6. Rational counting formulas for every compatible extension family

Every compatible cycle has a unique parent cycle under payload deletion.
Hence different extension branches never reconverge. Descendant counts
can be computed from the seed's maximum-word type, gap d and period
parity, without constructing any of its descendants.

Let z count added width and put

    Q=1+z+2z^2,          R=1+z,
    S_a=1+z+...+z^a,     a in {0,1,2}.

Write V_a for a nonpersistent varying-height seed with exactly a possible
successive active extensions, C for a constant-height seed, and I for a
persistent seed. The generating functions for the number of descendant
states, divided by the seed period p, are

| Seed type | Descendant states / p |
| --- | --- |
| V_a | S_a Q^d |
| C | (1+2z) Q^d |
| I | Q^d/(1-z) |

These include the seed at z^0. If p is even, every descendant cycle has
period p, so the same expressions also count descendant cycles.

For odd p, keep the two possible primitive periods separate:

| Seed type | Period-p descendant cycles | Period-2p descendant cycles |
| --- | --- | --- |
| V_a | S_a R^d | S_a (Q^d-R^d)/2 |
| C | R^d | ((1+2z)Q^d-R^d)/2 |
| I | R^d/(1-z) | (Q^d-R^d)/(2(1-z)) |

All coefficients are integers: Q and R agree coefficientwise modulo two.

**Derivation.** An isolated child has constant height, unchanged period,
and each possible gap h=0,...,d-1 occurs exactly once. An active child
of V_a has type V_(a-1); I has one active I child; a constant even-period
seed has two V_0 children. Counting states in units of p, a constant
odd-period seed has the same weight two for its one doubled-period child.
If V_d denotes the state series for type V_0, these facts give

    V_d=1+z sum_(h<d) C_h,       C_d=(1+2z)V_d.

Subtract consecutive d values to obtain V_d=Q V_(d-1), with V_0=1.
The active-chain factors S_a and 1/(1-z) follow immediately. For odd
period-p descendants a constant active step is forbidden, so their
corresponding recurrence uses R instead of Q. Subtracting these counts
from the state-weighted total and dividing by two yields the doubled
period column.

For a persistent seed the coefficients stabilize once the added width
is at least 2d. There are then exactly p*4^d descendant states at each
width. If p is even they form 4^d cycles. If p is odd there are 2^d
cycles of period p and (4^d-2^d)/2 cycles of period 2p. This is compatible
with a unique infinite branch: each level can also contain finite
branches that left it recently.

The formulas permit coefficient extraction in polynomial arithmetic
work in d, even when the requested added width is supplied as an enormous
integer. The implementation retains both period classes. Supplying the
seed period and word type is still a real premise, so these expressions
do not compute unknown canonical periods from width alone.

## 7. Implementation and independent checks

`ordinary_payload_extensions.py` validates a supplied primitive cycle
and constructs precisely its compatible lifts. Its binary-word analysis
and descendant coefficient evaluator can also be used on separately
supplied parameters. `PersistentExtension` stores a potentially enormous
extension symbolically, with coordinate queries and a bounded explicit
materializer. It verifies the input's instantaneous height phase; it
does not certify an unspecified future history. Its long terminal count
therefore states that continuing-height-pattern premise explicitly.

Seven tests pass. They exhaust 16,369 nonzero cyclic binary words of
length at most thirteen, comparing the predicted chain classification
with repeated word transformations. Independent complete ordinary
graphs cover 23,713 base states and 82,498 larger states through width
eleven. Direct deletion along the larger cycles identifies exactly
1,039 compatible cycles containing 25,950 states, all supplied by the
extension classification. The fall constraint is checked at every base
state. Graph construction uses 203,526 base gates and 791,386 larger
gates; supplied-cycle validation is separately charged.

Explicit descendant trees from all 134 seed cycles through width eight
give 958 generation checks, involving 912 descendant cycles. The period
classes, exact finite depths and generating-function coefficients all
agree. A separate coefficient query at gap 100 and added width 10^100
uses only polynomial coefficient arithmetic. That query supplies a seed
type and period; it makes no claim that those particular parameters
come from a constructed cycle.

A genuine period-39 seed, combining a silent wave and a three-phase
shield, is extended by up to 10,004 coordinates. Direct ordinary sweeps
verify its entire resulting 39-cycle at seven extension lengths, using
393,939 larger gates. A supplied wave product with a 316-bit period,
followed by the shield, also supports 10^100+7 symbolic extensions and
an endpoint query at time 10^120+11 without cycle discovery. The base
endpoints use the previously proved wave formulas; their 10,908 output
coordinates are counted separately. This checks the explicit family,
not an unknown canonical computation. Detailed counts and eight source
hashes are saved in `results/ordinary-payload-extensions.json`.
