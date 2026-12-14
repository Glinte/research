# Counting on the episodes visible from the next site

At even widths we can check a whole occupied run by comparing
its length with the length of its reflection. This removes
the need to mark the first left collision **inside** a run of
right collisions. The remaining checks are on the list of
runs that affect the site to the right.

## The bound

Use the inverse packed lap, including the root and omitting
its return. Let \(S_i=[x_i>0]\), \(M_i=S_{i-1}S_i\), with
exterior zeros. At a receiving site \(1\le j<n\) write
\[
        S=S_j,\quad U=S_{j+1},\quad A=M_j,\quad C=M_{j+1}.
\]
An episode is a positive run of S. Use the
[even-width rules](rank-single-even.md#what-c-alone-gives).

* The episode starts with pile h. Its initial a ticks have
  A zero, the final b ticks A one. Write \(m=a+b\).
  Selection means \(a>0\), equivalently b even. Other
  episodes are ordinary. Every episode length is odd,
  so \(m>1\) exactly when \(b>1\).
* A discharge is a tick with U absent during the episode.
  The last discharge is the drop. Write I for the bit
  indicating two or more discharges.
* Call an episode **visible** if \(b>1\) or \(h>1\).
  The remaining episodes are silent singletons. Reflection
  reverses the episode list, preserves a and I, and swaps b
  and h. Thus visibility is preserved. The reflected length
  is \(m^*=a+h\).

At the first A hit of a selected episode mark A if the
preceding episode was **ordinary** and U was positive at
the selected birth. Use cyclic adjacency. This mark uses
the complementary adjacency case to the
[positive counter](rank-positive.md), and we need no other
mark. Write \(E_v\) for the largest factor ratio of these
individual marked masks. A factor ratio is the maximum of
one and the number of different k-words divided by k over
all positive lengths k, without wrapping.

On the list of visible episodes at each site use two tests.

1. For the gap **after** each visible episode let H indicate
   any silent singleton before the next visible episode.
   End the final gap at the lap boundary. Let T indicate a
   positive transfer on the visible drop. Require \(HT=0\).
2. Let g be the length of the C run immediately before the
   drop, possibly zero. Let q be the amount sent at the drop,
   the pile minus one. For \(I=0\) replace both g and q by
   \(-1\). On the triple \((b,g,q)\) require
   \[
                   g=q=-1\quad\text{or}\quad g=q+b-1,\ q\ge0.
   \]

Use the [binary scanner](rank-disjoint.md#a-check-on-one-interval)
for the first test, and the [finite alphabet scanner](rank-disjoint.md#arbitrary-local-constraints-on-a-fixed-number-of-words)
for the second. For each test take the least integer scale
at which at most \(Lk\) different joint k-words are difficult
at scale L for every dyadic k. The triple test can instead
use the ceiling of the full factor ratio of either
\((a,I)\) or \((b,I)\) on the visible list. Take the cheapest
of the three options at each site, then the maximum L over
both tests and all sites.

**Theorem.** From n alone the [counter](rank_visible.py)
computes the first packed return, midpoint bit and physical
pulse count in deterministic \(\operatorname{poly}(n,E_v,L)\)
bit work. In particular it suffices to bound \(E_v\) and
the two joint ratios \(g(H,T)\) and \(g(a,I)\), where the
notation g applied to a word denotes its factor ratio. The
growth of these parameters on packed laps is open. Large
joint ratios require many [legal exchanges](rank-visible-splice.md)
if the marked masks are small. A large marked ratio with
small plain masks requires [five pairwise shifts](rank-visible-align.md).

There are now two further options for the triple test.
At each site one can take the least scale of the
[product test](rank-product-sum.md#application-to-visible-episodes)
on either \((a,I)\) or \((b,I)\), or the scale for the
[reflected pair](rank-visible-amount.md) with \(O(n)\)-sized
alphabets. Each charges only difficult factors, with its
own arithmetic test. A different [multiple-discharge
marking](rank-multiple.md) suffices for both the predictions
and this triple test, leaving only the gap test.

The [sole-discharge examples](rank-sole-strip.md#the-visible-episode-tests-stay-small)
have bounded \(E_v\) and bounded scanner scales on eleven
open sites, although the previous marked C criterion and
even the full triple ratio can grow exponentially. The
distinction is local. These examples cannot continue through
the packed boundaries.

## Why the mark gives the birth information

A supplies the ordered runs of lengths b. A selected run has
even h by reflection, so \(h>1\). On an ordinary run the pile
stays h through the drop. Thus \(h>1\) precisely when U is
present at the **next** episode's birth. U stays fixed across
the empty ticks of S. If the next episode is ordinary, that
bit says its length exceeds one. If it is selected, the
bit is the new A mark. Conversely a mark can be recovered
from the preceding ordinary run's bit. With one cyclic
initialization these are finite scans. We can therefore
use A with \([h>1]\) on each run instead.

The [singleton grammar bound](rank-singletons.md#three-predictions-without-the-incoming-marks)
also gives the new marks, since that X tape supplies the
ordinary transfers. Thus \(E_v\) is polynomial in n and
the sole-discharge marked ratio \(E_s\).

### Deleting marks using only A

Let \(R_i\) be the number of zeros just before the i-th
A run. At an eligible mark let i denote the **preceding
ordinary** episode. The mark on the next run equals
\([h_i>1]\). The following two rules allow us to delete
the mark whenever either rule applies.

1. If \(R_i=1\), use \([b_{i-1}>1]\). The birth of i
   comes from a nonfinal discharge at the site on the left,
   since that sender is still present at the birth. Its
   preceding collision length is \(b_{i-1}\), all gains
   since a left hit would have persisted and ended the
   sender's episode. Hence two or more hits force a positive
   amount above one. A sole hit cannot be the whole prefix
   of this sender's episode before its first discharge.
   The sender starts and discharges on right ticks, so that
   length would be even. Thus the sole hit follows a reset
   to one and gives amount one. A head sender has no
   eligible marks since all episodes at site one are
   ordinary.
2. Follow the consecutive selected episodes after i up to
   the next ordinary one. If every selected run k in this
   block satisfies
   \[
                   R_k\le 2+2[b_{k-1}=1],
   \]
   use the test that the next ordinary b exceeds one.
   Indeed \(R_k=z_k+a_k\) where \(z_k\) is the preceding
   empty length. Both terms are positive odd integers. If
   \(b_{k-1}=1\), then \(z_k\ge3\). On that singleton the
   left neighbor has pile one immediately after sending
   into it. By the following tick it has at most two and
   could not supply a selected birth through a unit gap.
   Hence the stated inequality always forces \(a_k=1\).
   Across such an episode U immediately after the drop
   equals U at birth. A first gain ensures a positive
   transfer at the drop, while a first discharge resets
   the pile to one. The final A hits preserve that pile
   until the drop. The bit thus travels unchanged across
   the block.

Testing these rules and restoring the marks uses finite
scans of A in both directions. The missing bits can be
restored together, since neither rule uses another mark.
Thus the reduced and original marked ratios bound each
other polynomially in n. In particular every remaining
mark concerns an ordinary birth preceded by at least three
empty ticks and a subsequent selected block with at least
one longer zero run than the second rule permits.

## Recovering the history of the site

Call a grammar small if its size is polynomial in n and
\(E_v\). By the [phrase bound](local-history.md#4-bounding-the-number-of-phrases)
all individual marked A words have small grammars. This
includes the plain C at every site. Counting complete runs,
summing their lengths or naming whole lists between two
delimiters costs polynomial work on grammars. At a join at
most one list straddling the join becomes complete. Retain
the two partial end lists for the next join and handle the
cyclic seam once. Distinct names and lengths cost polynomially
many bits since \(\log p=O(n)\) for period p.

**Claim.** The joint tick word of S, A and the bit
\([h>1]\) on each birth step has a small grammar. No
factor ratio of the two neighboring masks together is
assumed.

Index only episodes with **\(b>1\)** for this proof.
These are exactly the nonsingletons. They are located by
plain C, using its left-tick subsequence and extending
each run one tick on both sides. They are also identifiable
on the reversed list from A because the mark gives
\([h>1]\) there. This last fact is what permits the
choice of delimiters. If all episodes are singletons then
\(S=A\) and the claim is immediate.

In the cyclic gap before indexed episode i let w be the
number of intermediate singletons and let
\(z_1,\ldots,z_{w+1}\) be the successive empty lengths
preceding these singletons and the indexed episode. Set
\[
       Z_i=w+\sum z_t,\qquad
       G_i=Z_i+a_i,\qquad J_i=Z_i+a_{i-1}.
\]
Use three separately small readings.

* A in order gives \(G_i\) by summing the intervening zero
  lengths up to the i-th indexed A run and adding w. It
  knows \(z_1,\ldots,z_w\), w, \(b_i\) and the birth bits
  of the inner episodes and the indexed one.
* In reflected episode order the a values are preserved,
  the empty lengths reverse, and the inner episodes still
  have \(a=0\). Their reflected lengths h may exceed one.
  Exclude those lengths, adding w instead. This gives
  \(J_i\) and \(z_2,\ldots,z_{w+1}\) after reordering.
  It also gives w and all the same birth bits, by testing
  the lengths of its A runs.
* C gives \(Z_i\) and \(m_i\). It sees both nonsingleton
  intervals and the full elapsed time between them.

The [addition theorem](additive-history.md) applied to
\[
                  G_i-J_{i+1}=Z_i-Z_{i+1}
\]
gives the joint letters. In such an addition we can retain
any shared field by using canceling high digits on the two
readings knowing it. Keep w, the names of the interior
\(z_2,\ldots,z_w\) and the birth bit list on the first two
readings. A neighboring record gives the needed alignment
on the second. Also retain \(G_i+b_i=Z_i+m_i\) on the first
and third readings. Recover Z by accumulating its differences
from one true value, using only the distinct Z symbols from
the third grammar as states. This gives \(a_i,b_i\).

To attach the first and last empty lengths apply addition
again to
\[
       z_1[w>0]+\sum_{t=2}^{w+1} z_t=(Z_i-w)[w>0].
\]
The three inputs are the forward and reflected readings and
the previous result. Keep the shared fields as before and
retain \(G_i,J_{i+1}\) on their respective sides and the
previous result. Thus the Z scan can be repeated. When
\(w>0\) the known interior sum gives \(z_{w+1}\) by
subtraction. For \(w=0\) the only length equals Z.

The recovered data specify the full list of inner empty
lengths paired with birth bits. Expand by reusing the
**original forward grammar** for each named list, avoiding
any arbitrary combination of two compressed lists. Insert
the final gap and the \(a_i,b_i\) parts of the indexed
episode by binary doubling. A rotation to the root and
one step of context complete the claim.

The incoming complexity can also be expressed using three
separate episode words. Let R be the zero length preceding
an A run, cyclically. Use
\[
                (R,b),\quad (R,[h>1]),\quad (b,[h>1]).
\]
Their joint grammar is small by the
[three-pair consequence of addition](rank-gap-odd.md#synchronizing-the-lengths).
Expansion then gives the marked A word. The converse follows
by cutting the marked A word into runs. Thus the two criteria
are equivalent up to polynomials in n and the respective ratios.

## Four predictions

The counter makes the following separate predictions at
each receiving site. A prime means the next tick.
Here V denotes membership in a visible episode and
\(T=(1-U)U'\) on an arbitrary tick.

| Tape | Clock | Letter |
|---|---|---|
| X | Tick | \(S,S',A,[S=0,\ x'_j>1]\) |
| Births | \(S=0,\ S'=1\) | h |
| Transfers | Visible discharges | Amount sent, first discharge bit, drop bit |
| Ends | All drops | \(a,h,V\) |

All clocks are known online. At a first positive tick a unit
pile which immediately disappears is silent. Every other
positive tick is visible. At the head the only tape is a
constant X tick word.

All these predictions are small individually.

* X is the claim above. Births are the reversed A run
  lengths. Ends are the reflected X episode summaries
  \((a,b,V)\) in reverse order.
* On the next X tape we have U, \(U'\) and C. Thus we know
  T and
  \[
                 V(t)=C(t)\lor T(t)\lor C(t-1),
                                                        \tag{1}
  \]
  with zero preceding C at the root. Indeed outgoing flux
  is nonzero at C and T. Within a visible episode these
  positions start at birth and continue up to the drop or
  the tick before it, by the [flux description](rank-column-flux.md#the-outgoing-reading).
  The drop is the only possible omitted tick, and a C hit
  always has a positive S on the next tick.
* On the visible intervals the same tape gives the lengths
  of the C runs just before the discharges, including zero,
  and the first and last flags. Reverse the list and swap
  the flags. This gives Transfers by [discharge reflection](idle-history.md#reflection-supplies-the-transfer-amounts).
  Omitting silent episodes on both sides is valid precisely
  because visibility is invariant. The exterior gives zeros
  at the last site.

## Checking the proposals

Check prefixes from the initial root. Count the needed
letters of the three shorter tapes by finite scans of the
proposed tick words. Reject insufficient offers. The checks
below operate on separate grammars.

### Supports

Check continuity and initial supports on X. A is zero
on empty ticks, persists once present in an episode and
is required on its final tick. Compare the large-birth
bits with the incoming amounts. Check first and last
flags and positivity of each visible transfer against the
next X reading. The amounts range from zero to \(n-1\).
Filter to positive amounts and compare with the next
site's Births in order. Take the exterior birth list empty.

Identify V and visible drops using X on the left. On the
right reading use (1) and require the same two tick words.
A C hit requires U and keeps V active for the next tick.
A discharge in V requires U absent. If the episode
continues, the discharge transfers positively and the
next tick has C one. Otherwise C is zero on the next
tick. When this next tick is beyond the horizon use
continuation of S from X to decide the flag. Thus no
lookahead into an unverified extension is needed.

This gives \(C=SU\) on visible episodes. Off V, C and T
are zero. A right pile can only drop with C one by the
right site's incoming check. Hence U stays constant
through each gap between visible episodes. It is zero in
the leading gap and otherwise equals the previous visible
drop's T. The gap test rules out U positive at a silent
singleton. On that tick \(h=b=1\) and A is one. The
singleton therefore discharges nothing and disappears.
This proves \(C=SU\) everywhere, including at a terminal
site.

### Amounts

Compare a on Ends with the number of positive ticks before
the first A hit, V with visibility at drops, and h with
Births, omitting an unfinished episode's last h. Write
\(\gamma_i\) for the number of consecutive C hits preceding
discharge i within the current episode and \(q_i\) for the
amount sent. The right reading gives all \(\gamma_i\) and
the Transfers tape gives all \(q_i\).

For a completed visible episode with s discharges check

\[
 \sum_{i=1}^{s}(1+q_i)=a+h,\qquad
 q_i=\gamma_i\quad (1<i<s).                              \tag{2}
\]

The first comparison is just equality of two words, since
a and h are already together on Ends. For \(s>1\) use the
triple test
\[
                        \gamma_s=q_s+b-1.                 \tag{3}
\]
For \(s=1\) the sentinels impose no extra constraint.

These equations verify every amount. With one discharge
the initial a ticks are gains and (2) forces \(q_1=h+a-1\).
For multiple discharges (3) places the last \(b-1\) C hits
after the penultimate discharge. The whole b-tick A run
therefore lies strictly after that discharge. The pile
resets to one at each nonfinal discharge. Prior to the
final string of A hits every C hit adds one. Hence (3)
gives the correct final amount, and the interior equalities
give all other amounts except the first. Since
\[
               a=\sum_{i<s}(1+\gamma_i)+q_s ,
\]
the total in (2) forces \(q_1=h-1+\gamma_1\) as required.
Conversely the update \(x'_j=1-A+x_jU\) at positive S
gives every stated equality.

At an unfinished endpoint let b now count A hits so far
and let g count trailing C hits. Require \(b\le g\). Thus
any discharges have all preceded the A hits. If there was
a discharge, compare its first amount directly with
\(h-1+\gamma_1\) and require \(q_i=\gamma_i\) at every
subsequent discharge already seen. The final pile is
\(1+g-b\). With no discharge the pile is \(h+g-b\).
A new arrival at the horizon has \(b=g=0\). Save the
age, initial absence, birth amount and whether a discharge
has occurred for continuing literal steps.

At the head check \(C=U\) and iterate \(x'_0=1+x_0 U\)
from n, comparing \(x_0-1\) at discharges with the next
births whenever positive. Forbid n on any input tick
after the root. With the supports and amounts checked,
induction gives the actual inverse updates and endpoint.
The head rule therefore prevents skipping a return. The
last site's support parity gives the [physical count](counting-results.md).

### Two fallbacks for the last discharge

If the triple scanner exhausts its budget, read I from
the common first and last flags. Try constructing the
joint grammar \((b,I)\) on visible episodes. Use the
[online predictor](local-history.md#3-finding-the-sources-without-the-words-in-advance)
on pairs, comparing a proposed copy separately in both
known grammars. Stop after the current budget of rounds.
On success compare (3) by the [compressed addition test](additive-history.md)
on the three words \((b-1)I,\ q_s I,\ \gamma_s I\).
The latter two just replace the sentinels by zero.

If the pair construction runs out of budget, try \((a,I)\)
instead, taking a on the visible Ends. With
\(d=\sum_{i<s}(1+\gamma_i)\) from the right reading the
test is now \(d+q_s I=aI\). It is vacuous for a sole
discharge. Otherwise it is equivalent to (3) since
\(a+b=d+1+\gamma_s\). In particular even large joint
triple ratios need not force a large verification cost.

If both constructions exhaust their budgets, the verifier
uses the [reflected pair](rank-visible-amount.md) and then
tries [two product equations](rank-product-sum.md) directly.
The product check can reuse an earlier factor even when
the individual transfer amounts have changed. It compares
the two **sums** of the proposed terms on those stretches.
These checks use the same true prefix and the same
endpoint conventions as the full pair fallbacks.

## Cost and checks

All ordinary scans use polynomially many states. Counts of
a or d and sums in (2) may be large. For these a rule keeps
the first incomplete sum, the complete interior sums and
the trailing weight. Each join produces at most one new
interior sum. All lengths and sums need only polynomially
many bits.

For a true prefix the gap list starts with one fixed zero
transfer and its final gap may be shortened. This adds at
most two exceptional factors per length. The triple list
and either fallback pair are prefixes of their true lists.
Increasing the scale to \(L+2\) suffices for the direct
scanners when that option gives the bound. Otherwise the
[phrase count and median argument](local-history.md#4-bounding-the-number-of-phrases)
bound the number of prediction rounds for the cheaper pair
by a polynomial in n and L.

The [discovery loop](idle-history.md#discovery) uses the
minimum tick offer and verifies prefixes, checking short
extensions of at most n ticks literally. The tick words
force the three other tape counts. After conservative
rejection, if n literal updates reveal no missing or wrong
prediction, double the scale. This stops by a polynomial
scale since then every true prefix passes. Each long probe
uses polynomial bit work even for false offers. The same
phrase bound applied to the four true tapes bounds the
remaining rounds, proving the theorem.

The [independent decoder](rank-visible-check.py) checks the
gap readings, both deletion rules, the reconstructed tick
words and the reflected amounts on all even widths through
36. At width 36 there are 159,952 episodes and 221,882
visible discharges. Just 659 of the original 2,309 marks
survive the two deletion rules. The executable measurement
below uses the original marks.

The [tests](test_rank_visible.py) check every prefix through
width 14, corruptions at width eight, both fallbacks and
a compressed prefix spanning nearly \(2^{35}\) laps. At
width 26 discovery computed 1,709 ticks literally and copied
2,983, recovering period 4,692 and 4,667 pulses. The
largest trial scale was two. This does not measure L.

The [literal measurement](local-history-measure.md#visible-episodes)
gives maxima over all sites and lengths. G and D here count
**all** factors of the gap pair and last triple, respectively.
They upper bound the required scales after rounding up and
taking at least one.

| Width | \(E_v\) | G | D |
|---:|---:|---:|---:|
| 22 | 318/16 | 40/5 | 61/4 |
| 26 | 390/19 | 250/28 | 65/4 |
| 28 | 921/25 | 121/14 | 124/4 |
| 36 | 3702/26 | 827/16 | 466/5 |
| 42 | 68829/35 | 9703/16 | 8943/7 |
| 50 | 136939/40 | 17949/17 | 15998/7 |

    python3 rank-visible-check.py
    python3 -m unittest test_rank_visible
    python3 -c 'from rank_visible import Visible; c = Visible(); print(c.packed(22), c.work)'
    g++ -O3 -std=c++17 local_history_measure.cpp -o /tmp/local-history
    /tmp/local-history --visible 50
