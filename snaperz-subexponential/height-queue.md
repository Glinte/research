# A triangular local map for insertion of a singleton

Fix t>=1. Let P send t bits through the [singleton queue](queue-cycles.md).
There is a second description on Catalan words of width m=t+1. Write
the prefix heights in reverse order, **including** the final zero but
omitting the initial zero. Thus w_0=0 and 0<=w_i<=w_(i-1)+1.
Define T by keeping the zero and updating every other letter at once.
At i put a=w_i, b=w_(i-1). The new value is

    min(a,b)        if i>=2 and b=w_(i-2)+1,
    b+1-[a=b+1]     otherwise.                                  (1)

**Theorem.** Two explicit maps R from m cells to t bits and L in
the opposite direction satisfy

    R T = P R,               T L = L P,
    L R = T^(t-1),           R L = P^(t-1).                      (2)

The two dynamics have the same cycles with the same periods, and
the times to enter a cycle from corresponding states differ by at
most t-1. All four maps take polynomial time, including on arbitrary
input bits. R need not cover every bit string. The synchronization
delay t-1 in L R is the least possible for this R.

In particular, let U_n=I^n R_n be the [inverse ramp](canonical-ramp-simplex.md)
from the packed root R_n. The final t+1 heights of U_n for n>=t+1
follow T as n increases. Their least eventual period is exactly the
[bulk period](erasure-bulk.md) at horizon t. Thus every such period
can also be read from a one-sided local update with just two preceding
letters, including all of the alternative branches of P by (2).

The [algorithm](height_queue.py) includes arbitrary-time P powers
via T. It can still visit a full cycle and its transient. No
subexponential bound on these sizes is assumed or proved.

## 1. Two maps to shorter observations

Write B(x)=I(x||1), using I for the ordinary inverse. To keep the
last m prefix heights of a longer Catalan word and make them the
heights of a width-m word, keep the last m-1 occupancies and set
the first to give total mass m. Call this projection C_m. In
particular, shortening by one replaces the first two cells a,b
by a+b-1. Then

    T x = C_m B(x).

Indeed apply the [simultaneous height rule](depth-layers.md)
without a ceiling to x||1. In the reversed heights the old left
neighbour, central value and right neighbour are a,b,w_(i-2),
respectively. This gives (1), including the exterior case i=1.
Consequently C_m B=T C_m at every width at least m.

For R, run [reverse erasure](reverse-erasure.md) M for t steps.
At a terminal one, emit 1 and drop that cell. Otherwise emit 0
and take I. Only the last t+1 heights are needed for these t bits.
Indeed at a drop discard the final height, and at I the radius-one
update loses at most one known height on the left. Equivalently
the last t occupancies suffice. This also applies to a starting
word of width t, using its initial zero height. Use R_s when taking
s bits instead.

Write E_j=D_j A_j^j=I_j^j D_j for the erasure involution, with D
the particle reflection. Then R_s(x) is the s-bit ordinary deletion
record of E x. Also E(x||1)=B(E x), by M E=E G applied to
B(x), whose forward sweep ends in a one, and involutivity.
Inserting a singleton on the right feeds the old deletion record
through P, so

    R_t B = P R_t.

This proves R T=P R and the assertion about the U_n, since E U_n=O_n.
The cycle assertion follows on using both powers in (2). For example
R is injective on the union of cycles by L R, and it covers every
cyclic bit word by R L.

## 2. Storing both sides of a queue

For a bit string b construct Z(b) from empty in reading order.
On 0 apply B, and on 1 prepend a singleton. This gives a Catalan
word of width |b|. Two useful identities hold.

* If the reverse erasure bits of x begin with b, then

      B^(number of zeros in b) x = M^|b| x || Z(b).              (3)

  A pop just moves a singleton across the cut. For a zero the
  left factor ends in zero, so applying B acts there by I and
  on the right by B independently.

* Start the driven erasure queue at O_N, including N=0. Feed
  **arbitrary** b, obtaining output c=P^N b and final queue q.
  Then

      B^|q| Z(b) = E(q) || Z(c).                               (4)

Here is a proof of (4). First note the following insertion rule at
a balanced cut, with |q|=l.

    B^l z = E(q) || w     implies
    B^l (1||z) = E(1||q) || w.                                (5)

To see this, on any word v of width at least j put

    H_j(v) = I^j (1 || A^j v).

Only the first j entries of v participate, and the output is their
width-(j+1) result followed by the unchanged suffix. This holds for
j=0. In H_(j+1)(v)=I H_j(A v), split A after the first j gates.
The first j outputs are known from j+1 entries of v. The inverse
on the remaining suffix first undoes the rest of A, then finishes
on the enlarged prefix. This proves the claim inductively. Since
H_j therefore respects an append, the same recursion gives

    B^j (1||z) = H_j(B^j z).

Finally H_l(E q)=I^l(1||D q)=E(1||q) by
D(1||q)=A(1||D q), a consequence of [creation and leading
zeros](family-reversal.md). This proves (5).

For (4) start with B^N(empty)=E(O_N). Suppose the next input bit
is a and set u=1^a||q. By (5) if a=1, or by just applying the
definition if a=0, we have

    B^|q| (1^a || Z(b)) = E(u) || Z(c).

If the output bit is one, E(u) ends in one. Move it to the right,
giving E(G u) || Z(c||1). Otherwise apply one more B, giving
E(G u) || Z(c||0) by the zero separator. Here G is ordinary
forward erasure. The new exponent on Z(b||a) is |q|+a minus
the output bit, exactly the new queue length. This proves (4).

## 3. The delayed inverse

Write p for the number of ones of b, and U_0 for empty. If p>0
take the last t occupancies of

    y = B^(p-1) Z(b)

and supply a first cell to give total width and mass t+1. When
p=1 this just prepends a one. This defines L(b). At p=0 instead set

    L(b) = (2,0) || U_(t-1).                                 (6)

When b=R(x), (3) shows L(b)=T^(t-1) x. Indeed at p>0 after
t-p applications of B the last t occupancies are Z(b). Each B
thereafter appends one and sees at most one extra cell to the
left for its outputs. Thus those t occupancies determine the
last t at every later time. At p=0 the first t-1 applications
give M^(t-1)x || U_(t-1), with a zero at the end of the left
factor by the final observation. This proves L R.

The same locality shows that T L(b) always has the last t
occupancies of B^p Z(b), using B((2,0)||v)=(1,1)||B(v)
at p=0. Apply (4) for N=1 and write p' for the ones of c=P b.
The final queue has length p+1-p'. If p'>0, (4) and another
p'-1 applications of B give exactly the last t occupancies
defining L(c). If p'=0, the queue ends in zero because its last
output was zero. In (4) apply A and drop the final one to undo
one B. Since A E(q) ends in the same bit as q, its last gate
against U_t does nothing. What remains ends in 0 || U_(t-1)
as required. This proves T L=L P.

To prove R L=P^(t-1) on **every** bit string, first observe
that projecting L(b) one width down gives T L(b without its
last bit), for t>=2. For a last zero this is immediate from B,
including (6). For a last one use the fact that prepending one
before applying any number of B's leaves the last t-1 outputs
unchanged when the original width was t-1. Again this covers
a prefix of all zeros. Thus by induction the first t-1 bits
agree, with t=1 immediate from the definition.

If p=0, the word (6) has the same t bits as U_(t-1), padding after
extinction by zeros. Indeed up to the first zero bit, pops preserve
the extra (2,0) on the left. When the first hold occurs it acts
independently there because of the separating zero. The remaining
bits are within the known right suffix by locality. If all t-1
cells were popped the extra final bit is zero. This proves the
claim since E U_(t-1)=O_(t-1).

For p>0 apply (4) with N=t-1, so c=P^(t-1)b and

    B^(t-p') y = E(q) || Z(c).

Use (3) with the already proved t-1 bits of y. If c ends in one
the B exponent is exactly t-p', so the next bit must be one by
the extra singleton in Z(c). Otherwise undo one B on the last
display. As above, A E(q) ends in zero and the remaining right
word is Z(c without its final bit). The next bit must be zero.
This completes (2).

## 4. Sharpness

At m>=3 compare the packed root and

    (m-1) || 0^(m-3) || (1,0).

Both R records are all zero. In the inverse ramp to time m-3
the moving pile cannot reach the penultimate singleton. The last
three cells at that time are (3,0,0) and (2,1,0), respectively.
One more inverse sweep still ends in zero in both cases. By (3)
the two T states at time m-3 consist of precisely those triples
followed by U_(m-3). They differ, proving sharpness.

Run `python -m unittest test_height_queue`. Tests include the
two delayed inverses through width nine and through ten input bits,
(4) on all six-bit drives at eight initial widths, and the sharp
pair through width 38.

## 5. Queue boundaries as paths of zeros

The [height columns](height-rows.md) give the entire queue at any
level, including its position on the cycle. This also applies to a
pair of adjacent columns without assuming a finite period.

Write b_s for a column and a_s for its lift one level higher, where
s is the phase. At each zero s of b set

    p(s) = s+a_s,             d(s) = 1−a_s.                     (7)

Then a_s is a bit and p(s) is a zero of a. The map p preserves
weak order. Given zeros l≤r of b, define a queue q by

    C(q) = (1+b_(j+1)−b_j : l≤j<r),                            (8)

where C is the [contact conjugator](reflection-bridge.md), extended
to the empty word. This defines q uniquely since the right side is
Catalan and C is bijective. Feeding d(l) into q produces d(r)
and the queue given by (8) on a between p(l) and p(r).

**Proof.** By the column rule, a_s≤b_s+1, and if a_s=b_s+1 then
a_(s+1)=b_s. This proves the zero claim. Put

    x_j=1+a_(j+1)−a_j,    y_j=1+b_(j+1)−b_j,    u_j=1+b_j−a_j.

The ordinary two-cell forward gate sends

    (x_j,u_(j+1))  to  (u_j,y_j).

Indeed x_j=0 forces u_j=0, x_j=1 forces b to drop and hence
y_j=0, and x_j>1 gives a_(j+1)=b_j+1 so u_j=x_j−1.
Mass conservation supplies the remaining output.

Let q' be the claimed new queue. Scan from right to left starting
with u_r=d(r), finishing with u_l=d(l). If d(l)=0, the first
cell x_l=0 can be omitted from both the input and the output of
this scan since the zero gate is inert. If d(r)=0, the last
cell of C(q') is precisely x_r=0, the starting carry. Thus with
D the forward gates in decreasing order, for l<r we get

    D(C(q') || 1^d(r)) = 1^d(l) || C(q).

Now C intertwines the ordinary inverse I with D and commutes with
concatenation at balanced cuts. Applying its inverse gives

    A(1^d(l) || q) = q' || 1^d(r).

For d(r)=0 the new queue is either empty or ends in zero since C
preserves the final prime width. This is exactly the queue update.
The l=r case just copies the drive through the empty queue.

### Following the original labels

On a finite singleton branch start with p_0(s)=s at the all-zero
height column. Apply (7) successively, writing p_i(s) for the phase
at level i and d_i(s) for the drive there. The interval initially
between s and s+1 contains a singleton. At depth i the queue at
that label has length

    p_i(s+1)−p_i(s),     p_i(s) = s+i−sum_(j=1)^i d_j(s).

These are also the bits read by R. At a cut already brought to the
right boundary, the next reversed height v is zero or one and the
terminal bit is 1−v. Popping a singleton moves one level inward.
For v=1 the word ends in zero, so applying B gives I of the word
followed by a singleton, by the inert boundary gate. Passing to
that I word therefore moves one level inward and one phase forward.
This proves the claim by induction using the local update of
Section 1.

Distinct surviving labels correspond to distinct cuts. Once two
cuts agree they agree at every later level. In particular any
cluster of coincident cuts at depth i contains at most i+1 original
labels since 0≤p_i(s)−s≤i. At a doubling the new drive on a fixed
original label is fair over each earlier phase. Indeed adding the
lower period translates the incoming cut by that same period and
complements the new column. The same proof allows starting at any
lower zero chosen from the earlier trajectories.

The [implementation](height_rows.py) transports unreduced integer
cuts and gives (8). Run `python3 -m unittest test_height_rows`.
The [tests](test_height_rows.py) compare queue words through width
eight and follow all labels on two branches through level 650.

## 6. Surviving eight ticks in both copies

At a positive doubling, let d be the old cycle length. Call a queue
label live if its queue is nonempty. The two copies use opposite
first bits at each old cut. Suppose the following eight ticks,
counting the doubling tick, fit before the next doubling.

**Theorem.** At most floor(d/6) old labels are still live in
**both** copies after those ticks. If L is the number of live
labels before the doubling and L' the number afterwards in the
two copies combined, then

    L' ≤ L + floor(d/6).

Indeed empty labels stay empty. Thus the live fraction contracts
towards 1/6 from above by at least a factor two at every such
doubling. By the [gap theorem](clock-lift-doublings.md) only the
first few levels can be exceptional. No claim that the live
fraction tends to zero follows.

### Two forced idle pairs

Immediately before the doubling the column is saturated. A run
from one zero to the next has even length 2m. Its occupancy in
(8) is the packed word of width 2m. Its queue is the shallow prime

    P_m = (2) || 1^(2m−2) || (0)

by the [contact formula](cyclic-fuss.md#4-the-binary-box-calculation).
Thus all intervals between zeros are concatenations of these primes.
The [paired drive rule](clock-lift-doublings.md) applies, also to
interior cuts between primes. Indeed from a zero at an odd level
the first move is zero or one and the phase is initially even.
The second move must be equal to the first since after two moves
the phase is again even.

At any such cut a first idle pair 00 forces another idle pair 00.
Here is a local height proof. Write B for the binary column just
after the doubling. The next column C takes value 2B at even
phases and one at odd phases. This follows directly by substituting
in the [lift rule](height-rows.md#2-forward-lifting). At a lower
zero s with first input zero we have B_s=1 and B_(s+1)=B_(s+2)=0.
The cut moves to s+2 in the first two ticks. The heights of C from
s−1 to s+2 are 1,2,1,0. Hence in the column following C the entry
at s is positive, stays positive at s+1, and is one at s+2. This
gives the next idle input by (7).

### A potential for two drives

Use one digit per pair. At a cut order the two four-digit drives
(a,b) so a starts 00 and b starts 1. Put

    V(a,b) = [a≠0000 and b≠1000] + [(a,b)=(0001,1001)].

Follow both drives through an interval of width 2m. Assume the
interval remains nonempty on both sides, and order the two output
drives at the other cut in the same way. The increase in V satisfies

    ΔV ≤ m−3−[m≥4].                                          (9)

For m≥6 this follows from 0≤V≤2. For the other cases try the
2^(m−1) compositions of m into prime indices and the 32 possible
drive pairs. Discard deaths and outputs violating the two idle
pairs. The [calculation](carry_return_survival.py) gives

| m | Cases retained | Maximum ΔV |
|---:|---:|---:|
| 1 | 0 | |
| 2 | 21 | −1 |
| 3 | 116 | 0 |
| 4 | 248 | 0 |
| 5 | 512 | 1 |

Use as cuts the beginnings of the labels which survive on both
sides. An interval from one to the next still contains the
surviving first label after eight ticks by queue composition.
One lap of the old cycle interchanges the copies, restoring the
ordered pair. Thus (9) telescopes, giving total width at least
six per selected label. This proves the theorem.

For an open string of k such intervals the same calculation gives
total width at least 6k−4, plus two for each interval initially
of width at least eight. The [tests](carry_return_survival_test.py)
check the table and both copies of actual doublings on two branches.

## 7. A backward restriction and the full 34 ticks

Suppose the saturated column S immediately before the doubling
is at level at least ten, and use **34 ticks** beginning with the
doubling tick. The gap theorem ensures they fit. In this case at
most floor(9d/56) old labels survive on both sides. Consequently
the limsup of the live fraction along doublings is at most 9/56.

Here is a local form of the bound. Select any cuts at S with
ancestors ten levels earlier. Suppose that in each of two
continuations with opposite first bits these cuts are still
distinct after the 34 ticks. Then consecutive selected cuts are
at least six apart. Among any nine consecutive intervals at least
one has width at least eight.

### Looking down two levels

Every selected cut s follows a prime of width at least four.
Indeed write H for the [column predecessor](height-rows.md).
The two steps from H²S to S either stay at s or start at s−2
and move twice. Staying requires HS(s)=0, thus S(s+1)=1.
But S(s+2)=0 by saturation, so HS(s+1)=0 as well and the flat
step gives H²S(s)>0. Moving twice requires HS(s−2)=1, and
S(s−1)=1 then forces S(s−2)=2. This proves the claim.

Thus the smallest candidate interval is P_2. On the side
starting with an idle pair there are two idle pairs by Section 6.
These send P_2 first to P_1 and then to empty. So every interval
has width at least six. There are just two choices of width six,

    A = P_3,          B = P_1 || P_2.

### Looking down ten levels

The order AB is impossible. At its middle cut the 17 entries
of S from ten phases before through six after are

    c321 054321 010321 0,          c=0 or 4.

Only the initial digit depends on the prime preceding the first
selected cut. Number these sites from zero. The possible ancestors
of the middle cut, starting at index 10 and descending one level at
a time, are the same in both cases.

    10 → {9,10} → 8 → 7 → 6 → {5,6} → {4,6}
       → {3,4,5} → 2 → 1 → ∅.

For each current site i include i−1 if the current height there
is one, and i if the preceding column has a zero there. This is
exactly (7) in reverse. The [check](carry_return_survival.py)
uses H on the available window, dropping unfinished flat runs
at the right. Every entry needed is reached.

### Looking up 34 levels

Three more patterns are impossible. Force just the given first
digit in the paired drive on the left, and try both digits at
each later step. Pass the digit through the listed queues in
order, retaining a prefix only while all queues are nonempty.

| Pattern | First digit | First depth with no prefix | Total prefixes retained including empty |
|---|---:|---:|---:|
| AAAAA | 0 | 14 | 265 |
| BBBBBBBB | 1 | 17 | 1355 |
| BAA | 1 | 5 | 15 |

Both starting digits occur by hypothesis. This gives the three
exclusions by finite recursion, also in the [check](carry_return_survival.py).
Without AB a run must have all its B intervals before all its
A intervals. There are at most four A intervals if no B occurs.
Otherwise there are at most seven B intervals followed by at most
one A interval. Hence nine successive intervals have total width
at least 56.

For a finite branch choose the left endpoints of the surviving
labels as in Section 6. Counting all cyclic groups of nine proves
the bound even for a shorter cycle by repetition. The updated
live fraction is at most half the old one plus half of 9/56,
and it cannot increase before the next doubling.

Run `python3 -m unittest carry_return_survival_test` for both
finite tests and checks against the transported cuts.

## 8. Two possibilities for a stationary array

Use the [stationary law forced by rapid growth](height-rows.md#5-a-stationary-law-forced-by-exponential-growth).
Write S_j for the saturated column just before marker M_j, and
Z_j for its zero phases. Let p_j send Z_j to Z_(j+1) by following
(7) through all D_j=M_(j+1)−M_j steps. Write

    E_j(k) = p_(j−1) ... p_(j−k)(Z_(j−k)),
    E_j = intersection over k≥1 of E_j(k),      ρ = Pr(0 in E_0).

Thus E_j consists of the cuts reached from arbitrarily early
markers. Here is a dichotomy, allowing mixtures of the two cases.

* Where E_0 is empty, every pair of zero paths started at one
  such column eventually merges. Any finite interval between
  zeros is recovered from the input and output drives up to that
  merger.
* Where E_0 is nonempty it is unbounded on both sides, and each
  p_j maps E_j **bijectively** to E_(j+1), in order. The spacing
  between cuts satisfies the local restrictions of Section 7.
  In particular ρ≤9/56.

The density here is measured on the phase line of the height
columns. It concerns all possible old zero cuts. One need not
keep the distinguished singleton labels in taking the limit.

### Proof

The sets E_j(k) decrease in k. Each point has finitely many
possible antecedents in one marker interval since the displacement
lies in [0,D_j]. Thus p_j(E_j)=E_(j+1). The event that E_j is
empty is independent of j and invariant under phase translation.
On the other event there is almost surely no first or last cut,
since a distinguished finite position would have the same
probability at every integer.

Use the following counting identity. If selected integers send
one unit each to integer destinations by a translation-covariant
rule, the expected mass sent from zero equals the expected mass
received at zero. Sum over the possible displacements and use
translation invariance in each term.

Apply this to p_j on E_j. By stationarity under marker shifts,
both E_j and its image have intensity ρ. Hence every destination
in E_(j+1) has just one antecedent in E_j almost surely.
Membership in E_j depends only on the gaps and trajectories
strictly below M_j. The first drive at a selected cut is therefore
still fair conditional on all that information. For any specified
finite collection of selected cuts there exist two continuations
with opposite first bits and with no mergers. Indeed the first
bits at other cuts follow from the first one by the flip rule of
the binary column. The local bound in Section 7 therefore applies.
Counting in a long interval and taking expectations gives ρ≤9/56.

For the other case condition on emptiness, if it has positive
probability. Send a unit from the last member of each fiber of
p_(k−1) ... p_0 on Z_0 to its image. The intensity of these
representatives is Pr(0 in E_k(k)), which equals Pr(0 in E_0(k))
and tends to zero under this conditioning. If two given starting
cuts have distinct images there must be a representative between
them, including the first cut. The union bound proves eventual
merger almost surely. Take the countable intersection over cuts
and starting markers. At merger the interval queue is empty.
Knowing each input a and output b one recovers the preceding q
from q' by applying I to q' || 1^b and removing the first a
cells. Thus (8) recovers the starting interval.

### A stationary queue with a fair first pair

For ρ>0 condition on 0 in E_0. Under this law one may move to
the next cut of E_0, or move to the next marker and to the
transported cut, recentering at the new origin in either case.
Both preserve the law by the same counting identity with the
transported mass weighted by any bounded observation at the
destination. The next-cut distance W has finite mean at most
1/ρ, since each phase with cuts belongs to exactly one interval.
The gap D_0 also retains finite mean.

Let Q be the queue between the first two cuts and let U_j,V_j
be the paired input and output words of its descendant in the
j-th marker interval. The sequences U and V have the same law
jointly with D. At each marker the first digit of U_j is fair
over D and the whole lower history. In particular with base-two
entropy, for finite strings of n intervals,

    H(U_[0,n) | D) ≥ n,
    H(U_[0,n) | V_[0,n), D) = H(V_[0,n) | U_[0,n), D) ≤ H(Q).

The last bound holds since Q and U determine V by the queue
update. It is finite since W has finite mean and there are at
most 4^W queues of width W. Thus neighboring input streams can
differ at arbitrarily many markers while each contains at most
a bounded amount of information missing from the other.

These conditions give two distinct targets for a zero entropy
proof. In the merger case small live fractions alone do not
control the entropy of a height column. Its phases have been
retimed by (7). In the second case the constraints on stationary
nonempty queues have not been shown inconsistent.
