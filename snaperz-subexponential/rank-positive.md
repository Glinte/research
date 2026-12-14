# Counting with marks only on collisions at even width

For even n use the inverse packed lap, including its initial
root and omitting the return. Let \(S_i=[x_i>0]\) and
\(M_i=S_{i-1}S_i\), with exterior zeros. At a receiving
site \(1\le j<n\) abbreviate
\[
  S=S_j,\quad U=S_{j+1},\quad A=M_j,\quad C=M_{j+1}.
\]
An episode is a positive run of S. Write g for its first
tick, s for its first A hit, a for \(s-g\), b for the
remaining length from s through its last tick, h for the
birth pile and u for \(U(g)\). Call the episode **selected**
when \(a>0\). Use P for its indicator throughout the episode,
taking zero on empty ticks and one throughout at the head.

Make two marks at a receiving site, each on one of its
incident masks.

* On C mark s of every selected episode.
* On A mark s of a selected episode if \(u=1\) and the
  previous episode was also selected. Use cyclic adjacency.

Both are **on ones**. The first mark can be read on a
positive left member of site j, the second on that same
member from the other edge. More explicitly the marks on
an edge \(M_j\) coming from its left endpoint occur at
\(j+t\) even and those from its right endpoint at \(j+t\)
odd. They can share one bit on the edge. The theorem even
allows measuring the two markings on **separate copies**
of each edge.

Let \(D_+\) be the largest factor ratio of any of these
individually marked masks, taking the number of different
k-letter substrings divided by k over all positive k,
without wrapping, with minimum one. A mask with no marks
at an endpoint is the plain mask.

**Theorem.** From n alone the [counter](rank_positive.py)
computes the first packed return time, midpoint bit and
physical pulse count in deterministic
\(\operatorname{poly}(n,D_+)\) bit work. No separate bound
on discharges, singleton locations, timing offsets or
verification difficulty is required. The growth of \(D_+\)
on packed laps is open.

**Stronger version.** On C keep the mark only when the
episode discharges **exactly once**. On A keep the same
adjacency rule. The same polynomial bound holds with
\(D_+\) measured after these deletions.

The [singleton counter](rank-singletons.md) can omit the
A marks entirely if a binary disjointness test on the
list of selected drops is cheap. An [eleven-site example](rank-positive-strip.md)
separates the marked bound from the two-mask bound under
local constraints.

At a site we can instead use the A mark whenever \(u=1\)
on a selected episode. The sparse version is a projection
by a finite scan of that version, using the previous run's
parity and one cyclic initialization bit. The two versions
have polynomially related bounds by the reconstruction below.
The [two incident masks](rank-local-pairs.md) also give both
marks with small grammars by the even-width support rule and
a scan of the episodes. The new condition concerns each of
the marked edges separately.

## Three predictions

The [even-width rules](rank-single-even.md#what-c-alone-gives)
give the following facts.

* A is one precisely on the final b ticks of an episode,
  \(b\ge1\). Selection is equivalent to b even. Indeed the
  episode length is odd and a is zero or odd. Thus \(b\ge2\)
  when selected, and s is a left tick of j with C one.
* C on the left ticks of j detects every nonsingleton
  episode. Add the tick before and after each run of those
  left ticks. The resulting intervals are disjoint. The
  unobserved episodes have \(a=0,b=1\).
* On an unselected episode the pile stays h up to its
  sole discharge, the final tick, and \(u=[b>1]\). The
  outgoing amount there is \(h-1\). U is constant across
  an empty stretch of S up to the following birth.
* [Packed reflection](rank-single-even.md#the-reflected-gains)
  reverses the episode order, preserves a and swaps b with h.
  In particular \(h\) is even exactly on selected episodes.
  The empty lengths between episodes are reversed with their
  order. This also follows from the
  [reflected endpoints](rank-clock-opposite.md#a-tick-inside-the-reflected-run).

Use primes for the next tick. At every site predict two
separate tick records and one shorter list.

| Name | When | Letter |
|---|---|---|
| X | Every tick | \(S,S',A,P,(1-P)U,(1-P)U'\) |
| Y | Every tick | \(P,PA,PU,PU'\) |
| H | On \(S=0,S'=1\) | Birth amount, sender selected, first discharge of a selected sender episode |

For H take the last flag zero at the head sender, which is
always selected. The head itself has no incoming list.

Call a grammar small if its size is polynomial in n and
\(D_+\). Individual marked masks have small grammars by
the [factor bound](local-history.md#4-bounding-the-number-of-phrases),
since \(\log p=O(n)\) for lap length p.

**Y is small.** On C its marks pick out the selected
nonsingleton intervals and the exact start of their A hits.
The right bit is C on the whole interval. The right bit
just after it is \(C(s-1)\). Indeed the last tick before s
is positive with left absent. If the right neighbor there is
absent the pile resets to one. Otherwise it grows to at least
two. Neither size changes during the \(b-1\) subsequent
right hits before the drop. The drop therefore sends a
positive amount exactly in the second case. These operations
need only scans in both directions and one tick of context.
At the head use \(U=M_1\) directly.

**H is small.** In the sender's C list the lengths of its
positive runs of ones. Tag each by membership in a selected
episode and by whether its terminating discharge ends that
selected episode. The marked C supplies both flags, including
the selected tag on runs preceding the mark. Reverse the
list. By [discharge reflection](idle-history.md#reflection-supplies-the-transfer-amounts)
this is H, since the transfer and preceding collision length
swap, as do the first and last discharge flags. At the head
the first amount is \(n-1\), followed by lengths of completed
runs before subsequent positive discharges, with constant
flags. Ignore the final unfinished run there.

## Recovering X without locating singletons in C

The problem is to put the initial a ticks back in front of
each A run. C sees a on selected episodes but may miss
arbitrarily many unselected episodes between them. The
following argument also works to recover \((S,A,P)\) without
any marks on A.

Read consecutive selected episodes cyclically, using index
i for the gap **ending** at the i-th selected episode.
Within this gap let w count the intervening unselected
episodes. Write \(z_1,\ldots,z_{w+1}\) for the empty lengths
preceding them and the final selected episode, and
\(\beta_1,\ldots,\beta_w\) for the unselected lengths.
Use \(\eta_t\) for the corresponding birth piles. Define
\[
  Z_i=w+\sum_{t=1}^{w+1}z_t,\qquad
  G_i=Z_i+a_i,\qquad J_i=Z_i+a_{i-1}.
\]
If there are no selected episodes then \(S=A\) and every
birth has \(u=[b>1]\), so X follows directly.

The three readings below use only the individual grammars.
We can give a whole interior list one symbol even when it
is very long. Split each rule at designated delimiters,
keeping partial first and last lists with their compressed
expansions. A join completes at most one crossing list,
with at most one extra cyclic list. Thus only polynomially
many different names are needed. When comparing names from
different sources use the same name for equal expansions.
This is a size proof and does not require the counter to
know these lists.

1. **A in order** gives G by summing the zero gaps preceding
   the w inner hits and the selected hit, then adding w.
   It gives w, all the inner lengths, \(z_1,\ldots,z_w\)
   and the final \(b_i\) and A mark.
2. **A in reverse episode order** gives J by the same rule,
   since the inner \(\beta_t\) change to \(\eta_t\) but their
   lengths are excluded. It gives w, all the \(\eta_t\)
   and \(z_2,\ldots,z_{w+1}\). In particular it knows every
   inner indicator \([\beta_t>1]\) for \(t\ge2\). This is
   \([\eta_{t-1}>1]\), since the preceding unselected
   discharge sets U at the next birth.
3. **Marked C** gives Z by subtracting
   \(\sum_t(\beta_t-1)\) from the elapsed time between the
   selected intervals. It sees every nonunit \(\beta_t\)
   in order, and a missed singleton costs exactly one tick.
   It also gives \(a_i,b_i,u_i\).

Let \(r_i=u_i[w=0]\), the A mark of the final selected
episode. C also gives \(r_i\). Take the bit just after
the previous selected episode, known as above, and require
no intervening visible interval. If the bit is one and
there were an intervening episode, the first would have
\(u=1\) and would be visible. Conversely if w is zero that
bit is \(u_i\). Thus \(u_i-r_i\) is available on C and
also on the reverse reading, being zero for \(w=0\) and
\([\eta_w>1]\) otherwise.

### Two additions

Use the [three-word addition theorem](additive-history.md).
In an identity between three separately compressed inputs,
any field already known to two of the readings can be kept
in the resulting joint grammar. Give its symbol a separate
high digit on the two readings with signs canceling in the
equation. Choose bases larger than the ranges of all lower
digits. All integers and names used here have polynomial
bit lengths. A one-letter shift or adjoining a neighbor
costs polynomially many rules.

First use
\[
                 G_i-J_{i+1}= Z_i-Z_{i+1}.
\]
Keep w, the interior \(z_2,\ldots,z_w\) and the indicators
for \(2\le t\le w\) on the first two readings, using the
adjacent reverse record at i. Keep the list of nonunit
\(\beta_t\), \(b_i,r_i\) on the first and third readings,
and \(u_i-r_i\) on the second and third. The number of
nonunit lengths and the known indicators determine the
missing first indicator when \(w>0\). Thus the name of the
**whole** inner length list is fixed. Recover Z from its
differences by a scan from one true starting value, using
only the distinct Z symbols of the C reading as states.
This gives \(a_i=G_i-Z_i\) and all the data above jointly.

To recover the end gaps use a second addition
\[
         z_1[w>0]+\sum_{t=2}^{w+1} z_t=(Z_i-w)[w>0].
\]
The three inputs are the forward and reverse readings and
the first calculation. Keep \(G_i,J_{i+1}\) by tagging
them respectively on the first and second readings and on
the third. Keep all other shared fields used above. Thus
Z is still available by the same difference scan. When
\(w>0\) subtract the known interior sum from the second
summand to recover \(z_{w+1}\). When w is zero the only
gap equals Z.

This gives all empty lengths and all episode lengths and
birth bits u together. To expand the potentially long inner
lists use their **original forward grammar** for the paired
\((z_t,\beta_t)\) for \(1\le t\le w\). The data just recovered
uniquely specify its list name. No arbitrary zip of two
compressed lists is needed. Expand the selected episode by
its a and b. Empty ticks carry the following u. Within
an unselected episode U is one except on the final tick,
and \(U'\) there is the following u. These scans, binary
repetitions and a rotation to the root produce X.

Conversely X supplies the fuller A marks by reading u
from the preceding empty tick and carrying it up to s.
The proof of smallness is complete.

## Removing every C mark on an episode with multiple discharges

We first need a variant of the two additions. Suppose C
identifies which of its visible episodes are selected but
does not locate s inside them. This is possible under the
stronger version. A discharge is a tick with S one and U
zero, hence a C zero within the episode. Every episode
with more than one discharge is selected. Among the rest
selection is indicated by the retained mark.

**Claim.** With this selection information alone on C
and no marks on A, the word \((S,A,P)\) has a small grammar.

In the X proof omit all birth bits u and their shared
digits. The only other use of s on C in the two additions
was to keep \(b_i\) jointly. Instead keep
\[
                  G_i+b_i=Z_i+m_i,\qquad m_i=a_i+b_i.
\]
The left side is known from A. The right side needs only
the selected interval length on C. Retain the same digit
on the second addition using the forward reading and the
first result. Subtract \(G_i\) afterwards. The whole
reconstruction of \((S,A,P)\) now goes through.

### Synchronizing the gains on selected episodes

All the following words use **only selected episodes**
in their original order. Let I indicate multiple discharges.
At each discharge count the gains since the preceding
discharge or birth. For \(I=1\) write f for the first
count, c for the last, and W for the list of strictly
interior counts, possibly empty. Write d for the number
of ticks through the penultimate discharge, starting at
the birth, so
\[
       d=(1+f)+\sum_{y\in W}(1+y),\qquad a=d+c .
\]
All ticks before that final string of right hits are
before the first A hit. In the final string just the
last \(b-1\) hits are idle. If \(I=0\), use instead
\(d=a,\ f=c=0,\ W=()\). This convention uses the sole
remaining mark in that episode.

The reduced C word gives \((I,d,W)\). For \(I=1\) the
counts other than the final one are just lengths of
consecutive C hits preceding each corresponding discharge.
By [reflection](rank-single-even.md#the-reflected-gains)
the selected list is reversed, the interior counts are
reversed and the first and last gains interchange. Thus
\((I,c,W)\) is also small. Since a is small by the claim,
apply addition to \(d+c=a\), keeping \((I,W)\) on the
two summands with canceling signs. This gives
\((I,d,W,c)\) jointly.

We must still put these data back at the correct times.
For each selected episode use the two keys

* B consisting of \(m_i\) and a name for the entire C
  substring between the previous selected episode and
  this one, excluding the two endpoints' episodes,
* \(K=(I,d,W)\).

The reduced C grammar gives \((B,K)\). The claim gives
\((B,a)\) because outside selected episodes C is exactly
\(S S'\), including empty ticks. We just obtained
\((K,c)\). Apply the [three-reading lemma](rank-local-pairs.md#a-lemma-on-three-compressed-readings)
with desired extra word c. Given both keys, the first
auxiliary reading gives \(c=a-d\), and the other gives
c directly. Hence \((B,K,c)\) has a small grammar.

This determines the fully marked C history. For \(I=1\)
recover f by subtraction, hence the C bits through the
penultimate discharge. The remaining ticks are hits
followed by one zero. For \(I=0\) the whole episode is
hits followed by one zero. In either case place the mark
at offset \(d+c\). Expand the named gaps and rotate to
the root. We can reuse names of the original C intervals
and their compressed expansions, since their contents and
mark are now specified. The preceding theorem thus applies
with the sparse A marks unchanged.

## Verifying proposals

Check prefixes from the root with a common tick horizon.
Use the proposed X births to consume just that many H
entries at each site. A missing entry rejects the proposal.
The [implementation](rank_positive.py) performs the following
checks on concatenation grammars.

* Within X check continuity of S, initial supports, no A
  on empty ticks and persistence of A until the episode
  ends. Require P to start on positive ticks with A absent
  at birth and to remain constant in the episode. Require
  \(U'=U\) when empty and \(S'=U\) on unselected positive
  ticks. Check the head has \(S=S'=P=1,A=0\).
* Between X and Y compare P and PA. Compare the selected
  drops \(P(1-S')=PA(1-U)\). All unused slots must be zero.
  At each edge add the outside and inside records of U
  and of \(U'\) to get the next site's S and \(S'\).
  Similarly add their two contributions to SU and compare
  to the next site's A. Use exterior zero words.
* On each of X and Y mark the positions with \(U=0,U'=1\)
  in that part. Add the two indicators to obtain the right
  site's birth indicator. On the [resulting triples](additive_history.py)
  filter to births to check the sender flags in its H.
  Among the selected births compare the first-discharge
  flags with those read on Y at positive transfers. On
  the receiver side compare the parity of H amounts
  with P at episode starts. Omit an arrival on the last
  step from this last check alone if its episode has not
  started yet.

It remains to verify the amounts. On any occupied site,
a tick with U positive adds \(1-A\) to its pile. A discharge
has U zero. It sends the pile minus one to the right, and
leaves \(1-A\) at the site. On unselected runs the outgoing
amount at the drop must therefore equal \(h-1\). Compare
the positivity on X with \([h>1]\) on the unselected
births, and compare the nonzero amounts with H at the
right neighbor filtered by unselected sender.

On selected runs count the gains on Y since birth or
the most recent discharge. The first discharge with c gains
must send \(h-1+c>0\). Check this by adding the incoming
base and the gain count on two separate lists and comparing
with the first-discharge amounts in the next H. At each
later discharge the amount is exactly the gain count.
Check positivity against \(U'\) and positive amounts against
the remaining selected entries in that same H. The head
starts after a virtual discharge with \(n-1\) gains, hence
all its discharges use this latter rule. At the last site
require all outgoing quantities zero.

If the endpoint is positive and has yet to discharge,
set aside its last incoming amount from the completed
comparisons. It is the base pile. After a discharge use
base one. Add any current gains to reconstruct the pile,
using just the birth amount for a new arrival. The endpoint
also stores whether a selected episode continues and has
already discharged. Empty endpoints require no stored data.
These rules include the case of an unfinished unselected
episode, which has no gains.

Induct from the root. All supports and both collision
bits are correct at the current tick. The forced discharge
amounts and the birth checks therefore give exactly the new
piles. At a positive site the drop check gives the new
support. At an empty site a birth is equivalent to a
positive incoming transfer, and the sender checks enforce
this even at the last update of the proposal. This proves
correctness of every consumed entry and of the endpoint.
Conversely all true prefixes pass. On the head tape iterate
\(x'_0=1+x_0 U\), excluding value n on input ticks other
than the first. Thus a copied interval cannot skip a return.
The terminal support parity gives the [physical count](counting-results.md).

## Discovery and checks

Use the [online discovery loop](idle-history.md#discovery)
with the two tick tapes bounding the offered horizon. Each
literal step can generate all three types of records.
Selection is known at birth and the first-discharge flag
uses one bit of memory. Because X forces the exact H dates,
if a proposed extension is rejected at the next tick then
a missing or incorrect letter is exposed immediately.
The head is checked separately for the return. Standard
binary search therefore finds the longest valid extension.

Finite scans, including those for gains and the head, have
polynomially many states. The [addition test](additive-history.md)
and all comparisons run in polynomial bit work even for
false offers. The phrase bound applies separately to the
three types of true words, giving the stated complexity
including discovery.

The [independent decoder](rank-positive-check.py) checks the
marking and reconstruction at all even widths through 36.
At width 36 it covers 159,952 episodes, of which 52,571 are
selected. The A marks fall from 12,778 to 10,469 under the
adjacency restriction. Just 7,108 of the 52,571 C marks
suffice to restore every selected hit by the gain formula.
The [solver tests](test_rank_positive.py)
check all prefixes through width 12, single-field corruption
and rearrangements at width eight, a prefix spanning nearly
\(2^{35}\) laps and discovery against direct sweeps.
At width 22 discovery copies 397 of 940 ticks, up to 24
at once. It returns 919 pulses. The scalar reference is
faster at these widths.

    python3 rank-positive-check.py
    python3 -m unittest test_rank_positive
    python3 -c 'from rank_positive import Positive; c = Positive(); print(c.packed(22), c.work)'
