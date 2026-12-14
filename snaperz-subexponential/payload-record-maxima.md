# Payload histories collapse at record piston positions

The existing terminal-one parity argument extends to the whole physical
fibre, including transient states and blockless cycles that never reach
the terminal-one section. Every finite payload map has a constant-size
normal form. These maps compose in constant arithmetic work, so a
supplied compressed history can be processed without replaying its steps.

The history itself is still an input. This does not construct the
canonical period or a compressed canonical piston trajectory.

## 1. Physical fibres and the moving boundary

Write P_n for the physical sweep on C_(n+1), with its special terminal
push: the rightmost occupied segment sends min(2,a-1) units when its
occupancy a is at least two, and a lone terminal payload stays fixed.
Nonterminal occupied segments use the ordinary piston rule. All gates
are processed from left to right. A_n denotes the blockless sweep.

The [direct recount](payload_record_audit.cpp) implements this
physical rule from the all-one configuration. It reports the first
retraction or the row at a supplied pulse limit, with an optional
intermediate sample. See the [width 94 comparison](data/README.md#length-94-recount)
and the [checkpoint](data/recount-94.json) at the supplied pulse count.

Delete the rightmost unit and the resulting final zero to define pi.
For x in C_n let r(x) be the index of its rightmost occupied cell. The
physical states above x are exactly

    lift(x,j) = (x,0)+e_j,        r(x)<=j<=n.               (1)

Deleting the rightmost unit preserves the required prefix inequalities:
a prefix containing it contains every remaining unit. Conversely every
state in (1) is Catalan. This gives the complete fibre, not just a pair
of selected physical states.

On this domain pi P_n=A_n pi. At the payload segment, k ordinary pistons
and one payload have occupancy k+1. If k=0 the payload stays fixed; if
k=1 the payload alone advances; if k>=2 one piston and the payload
advance. Deleting the payload gives exactly the corresponding ordinary
gate. Earlier pulls also agree after deletion. A later gate involving a
new terminal singleton piston changes only the payload position. The
physical gates preserve Catalan inequalities: a two-unit push starts
with occupancy at least three and hence at least two units of prefix
slack; all other cases are the ordinary preserved inequalities or pulls.

For r=r(x) and s=r(A_n x), one has s-r in {-1,0,1}. A last piston can
be pulled left only by the immediately preceding gate; a newly created
rightmost singleton cannot push again into empty space. The payload map is

| Motion | Payload update |
| --- | --- |
| s=r-1 | j=r goes to r-1; all j>r stay fixed. |
| s=r | Exchange r and r+1; larger j stay fixed. |
| s=r+1 | Both r and r+1 go to r+2; r+2 goes to r+1; larger j stay fixed. |

The last row includes the pull by the newly arriving singleton piston.
This is the same local table used in the terminal-section swap proof.

## 2. The exact finite-history normal form

Consider any finite path of rightmost positions

    r_0,r_1,...,r_t,        |r_(s+1)-r_s|<=1,
    M=max(r_0,...,r_t).

It may be an actual blockless path, or an abstract walk to which the
displayed payload table is applied. There exist distinct a,b with

    {a,b}={h,M+1},       r_t<=h<=M,

such that the entire payload map is

    j in [r_0,M] -> a,
    j=M+1        -> b,
    j>=M+2       -> j.                                     (2)

Its image has exactly n-M+1 elements. Its only nonsingleton kernel class
is [r_0,M]; when M=r_0 that class is also a singleton. In addition,

    a=M+1 iff #{s:1<=s<=t, r_s=M} is odd.                  (3)

Thus it is the parity of visits to the final record maximum, excluding
the starting time, that selects which image receives the merged class.

**Proof.** Initially M=r_0, a=r_0 and b=r_0+1. Suppose (2) holds. On a
step that does not raise M, the two active images cannot merge. If the
step stays below M, the upper image M+1 is fixed and the lower one
changes by the local table. A stay at M swaps the two images. A rise
from M-1 to M also swaps their roles: the lower image, necessarily M-1
or M, goes to M+1, while M+1 goes to M. These are precisely the steps
ending at M, proving the parity update in (3).

On a new record rise from M to M+1, the two old active images M,M+1
merge at M+2. Their initial preimages together are [r_0,M+1]. The old
singleton at M+2 moves to M+1. Everything higher is fixed. This gives
(2) for the new maximum and resets its visit parity to one. Induction
proves all the assertions.

## 3. Constant-size composition

A summary stores its start and end levels, M, a, b, and elapsed length.
For consecutive maps F and G, let M be the larger of their maxima. The
composite's two images are simply

    a_composite = G(F(r_start)),
    b_composite = G(F(M+1)).                                (4)

Each evaluation uses the three branches of (2). Endpoint levels and
lengths also compose directly. Relative-level summaries additionally
store the minimum level; the second map is translated by the first
map's net displacement before (4) is applied.

An acyclic concatenation program therefore costs O(g) summary operations
for g supplied nodes. A repeated subprogram can use binary powering in
O(log q) operations for q repetitions. Each operation uses a constant
number of integer additions, comparisons and table evaluations. The
integers retain the actual coordinate and clock bit lengths; this is
constant arithmetic work, not constant bit work for unbounded clocks.

The minimum and maximum verify that a supplied relative walk stays
within physical levels 0,...,n-1 after translation. They do not certify
that it is generated by an unspecified Catalan state. That is a separate
premise or verification task.

## 4. Every physical cycle and its transient basin above one base cycle

Let a blockless cycle C have primitive period p, maximum rightmost
position m, and q visits to that maximum per lap. At a phase r=m, the
fibre consists of m,m+1,...,n. Its positive return maps the first two
positions by a transposition on each positive first return to r=m.
This also follows from (2)--(3), or from the original section-swap proof
with m in place of n-1. Positions m+2,...,n are permanently fixed.

Consequently the physical cycles above C are exactly

- n-m-1 cycles of period p, with permanently isolated payload positions;
- two additional p-cycles if q is even, or one additional 2p-cycle if
  q is odd.

No earlier physical period is possible because its projection would
return the primitive base cycle earlier. Every lift at a maximal phase
is recurrent, and every other lift reaches such a phase. This exhausts
all recurrent physical states above C. Their total number is

    p(n-m+1).                                             (5)

At every base phase x there are exactly n-m+1 recurrent lifts. The total
number of transient states above the cycle is therefore

    sum_(x in C) (m-r(x)).                                 (6)

For a specified starting base state x, the exact uniform settling time
of its whole fibre is the first t>=0 with r(A^t x)=m. Before this time,
(2) gives an image larger than the destination's recurrent fibre. At
this time the image size equals that recurrent fibre's size and contains
it, because recurrent states already map bijectively onto it. Thus all
lifts have settled exactly then. If the longest cyclic gap between
visits to m is G, the greatest transient depth above C is G-1.

For the canonical cycle, m=n-1 and q=v_n. This recovers the known
payload period multiplier 1+(v_n mod 2). The additional results are the
complete transient classification and the finite-history map, not a new
way to find p_n or v_n from n.

## 5. Global image ranks and a Catalan count of branch points

Since A_n is a permutation, different starting fibres have disjoint
destination fibres. Thus the exact image size of the t-th physical power is

    |image(P_n^t)|
      = sum_(x in C_n) [n+1-max_(0<=s<=t) r(A_n^s x)].      (7)

This is also the rank of its functional transition matrix over any field.
Evaluating the right side for an uncomputed long history remains a real
counting problem.

For one step the answer simplifies. At every rise r->r+1, precisely one
physical output has two preimages. A fall has precisely one missing
output, and a stay is bijective on its fibre. The total number of rises
in the permutation A_n is

    C_(n-1),                    n>=2.                     (8)

Here is a bijection proving (8). Fix r<=n-2. Apply just the ordinary
gates up to r-1 to a state supported through r. This partial sweep is
a permutation of that Catalan domain. Its output y yields a rise on
the next gate exactly when y_r>=2. An input supported strictly before
r could create only a singleton at r, so every such y comes from a
state whose rightmost position was r. Subtract one from y_r and delete
the final trailing zero. This is a bijection to C_(n-1) states whose
rightmost position is r. Sum over r. The number of falls equals the
number of rises, since the sum of r(Ax)-r(x) over a permutation is zero.

Therefore, for n>=2, the physical map on C_(n+1) has

    indegree zero:  C_(n-1),
    indegree two:   C_(n-1),
    indegree one:   C_(n+1)-2 C_(n-1),
    one-step rank:  C_(n+1)-C_(n-1).                       (9)

No other indegrees occur. At n=1 the physical map exchanges its two
states, so both have indegree one. The Catalan number in (8)--(9) also
counts the terminal-one section and appears in the
[global sweep-sign theorem](gate-contraction-sign.md). These equal
aggregate counts do not identify individual cycles or their clocks.

## 6. Implementation and independent checks

`payload_records.py` implements the normal form, concatenation and binary
powering. It also retains the pre-step height sum, positive-time visits
to each extreme, and first/last visits and largest gap at the maximum.
For relative histories F,G the height sum obeys

    area(FG)=area(F)+area(G)+length(G)*drift(F).

Thus (6) is `p*maximum-area` in relative coordinates. The cyclic maximum
gap is the larger of the internal maximum gap and
`p-last_maximum+first_maximum`. If the translated maximum is n-1, the
pre-step terminal-one count is the positive-time maximum count plus
the starting-terminal indicator minus the ending-terminal indicator;
otherwise it is zero. These fields also compose in constant arithmetic
work. `describe_cycle` requires a supplied actual primitive base cycle:
checking a closed height word does not establish this premise.

Five unit tests exhaust all 9,841 relative walks of length at most eight,
checking endpoints, rank, composition and summary metadata. The separate
occupancy-rule audit checks all 6,917 base states through width nine and
all 23,712 corresponding physical states. Functional-graph peeling finds
physical cycles and transient depths independently of the payload
formula. All cycle profiles, indegrees, selected power ranks and 189,501
full-history payload queries agree. The physical oracle uses 203,526
gate slots, with 656,913 coordinates budgeted for terminal scans; the
summary construction consumes 560,225 explicit increments. This finite
audit verifies the implementation; the preceding proofs apply at every
width.

An actual width-two base cycle repeated 10^100+1 times is evaluated in
439 summary compositions, with the correct payload map and terminal
count and no long replay. This tests supplied-history compression,
not discovery of an unknown orbit. Source hashes and detailed work
counts are in `results/payload-record-maxima.json`.

## 7. Counting the physical lift's terminal visits

The summary also retains the exact terminal count of every lift, not
only that of the base. Let K=M+1 for a history starting at r_0, and let
c be the number of pre-step times its payload from initial position
r_0 occupies K. Then every initial position j in [r_0,M] has the same
count c at K, while initial position M+1 has count t-c.

Before the first visit of the piston to M, no payload starting at or
below M can reach M+1, and the payload initially at M+1 stays there.
At that visit the lower inputs have merged. Subsequently the two active
images always contain exactly one copy of M+1. This proves the count
formula, including histories that start at their maximum.

For any ceiling K'>M+1, only the payload initially at K' visits K'; it
stays there throughout. All other initial positions have count zero.
Consequently the physical terminal count at coordinate n is evaluated
from (M,c,t) and the initial payload position in constant arithmetic
work. This count uses pre-step times, as required for concatenation.

For consecutive histories F,G, take K one above their combined maximum.
The new c is the sum of F's count at K from the original lower input
and G's count at K from its image under F. The two cases just proved
evaluate both terms, translating the second history's coordinates.
Thus one additional integer closes the terminal-count cocycle under
concatenation and powering. Primitive one-step summaries all have c=0.

`physical_terminal_visits` implements this formula. The exhaustive
relative-walk test checks it at both an active and an isolated ceiling.
The independent physical-table audit now propagates counts as well as
states and verifies all 189,501 full-history queries against this
observable too. No new orbit construction is hidden in the extra field.
