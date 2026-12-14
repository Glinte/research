# Five tapes with independent time and mass groups at even width

The [seven-tape even verifier](rank-single-reflect-even.md)
predicts a length a and a discharge flag I together on every
occupied run. The two can drift out of step in a
[local strip](rank-column-left.md). We can leave I off the
length tapes entirely. All but one of the arithmetic checks
then reduce to equalities between separate lists. The remaining
check can use either of two shorter lists or a calculation with
arithmetic progressions.

## Result

Read the inverse packed lap of **even** width n from the root.
Use D for the largest factor ratio of these individual words,
maximizing the number of distinct length-k factors divided by
k over positive k without wrapping, with a minimum of one.

* Each edge collision bit at all times.
* At each receiving site, \((z,e,u)\) on occupied runs. Here
  z is the preceding empty length, cyclic at the seam, e the
  number of discharges before the last and u the right support
  on the first occupied tick.

**Theorem.** From n alone the [counter](rank-product-even.py)
computes the packed period, midpoint indicator and pulse
count in deterministic \(\operatorname{poly}(n,D,L)\) bit
work. The extra parameter L below need only control intervals
of multi-discharge runs. The counter discovers its own scale.
A general subexponential growth bound is open.

### Measuring L

At a receiving site j call an occupied run an episode. Let
a be the initial duration with an empty left neighbor, b
the remaining duration, h the initial pile and \(I=[e>0]\).
During the episode write \(\gamma_i\) for the right collision
length just before discharge i and \(q_i\) for the amount
sent then. Use \(i=1,\ldots,r=e+1\). These are two readings
of the same episodes.

| Reading | Active when | A | U | V |
|---|---|---|---|---|
| Time | \(a+b>1\) | \(b-1\) | \(\gamma_r\) | \(\gamma_1\) |
| Mass | \(a+h>1\) | \(h-1\) | \(q_1\) | \(q_r\) |

Keep only active episodes in each reading. All episodes
with \(I=1\) are active on both. Use their **common rank**
to pair the two lists. A nonempty interval of these ranks
cuts out a sublist on each reading, from its first selected
episode to its last inclusive. Keep intervening active
episodes with \(I=0\). The two sublists can have different
lengths.

L is the least positive integer for which at each site one
can partition the common ranks into at most L consecutive
intervals obeying the following rule. For each interval
choose either reading and call the other one the opposite
reading. At least one of these conditions must hold.

1. The factor ratio of \((A,I)\) on the chosen sublist is
   at most L.
2. The two I words agree on these sublists. Each of the four
   separate scalar words \(A,I,-IU,I V_{\rm opposite}\)
   has [progression bound L](rank-product-progressions.md#what-to-bound).
   That is, choose a modulus at most L and one default value
   per residue. In each residue and for each other value the
   gaps between its occurrences have at most L constant runs.

Each condition passes to subintervals. The second permits
long coprime periods even when both joint factor ratios in
the first are large. The first permits different spacings
between successive selected episodes.

The earlier bound using \((a,I)\) is preserved up to
polynomials. Indeed with that additional word the
[episode construction](rank-single-even.md#putting-a-and-b-together)
gives a small grammar for \((a,b,I)\). Filtering it by
\(a+b>1\) gives the first condition on the whole time list.
This statement compares sufficient bounds. A separation on
packed laps is unknown.

## Why the tape bounds need only D

Use the [event and collision labels](rank-single-reflect-even.md#charges-at-a-discharge).
Write S and R for support at j and to its right, and C for
their collision bit. A discharge has \(S=1,R=0\), with bits
l and f for last and first discharge of the episode respectively.
The verifier uses the following tapes in numerical order.

| Number | At | Record |
|---|---|---|
| 0 | C zero | S, next S, R, \([\gamma>0]\), \([q>0]\) |
| 1 | Episode end | \((a,b)\) |
| 2 | \(\gamma>0\) | \((l,\gamma,f)\) |
| 3 | Episode end | \((a,h)\) |
| 4 | \(q>0\) | \((l,q,f)\) |

Use zero amount bits on other events. The head has no
episodes and uses both discharge flags zero.

Call a grammar small if its size is polynomial in n and D.
The [seven-tape construction](rank-single-even.md#seven-tapes-for-a-split-verifier)
already gives small grammars for 0, 2 and 4 from just the
two words in D. To recover tape 1, use the incoming collision
mask. Let \(R_i\) count the preceding zeros of its i-th run
of ones, with a cyclic first count. The positive lengths of
these runs are the b values. With a bar reversing the full
episode list, the [gap identity](rank-gap-odd.md#an-erased-clock)
gives
\[
               R_{\bar i}-R_i=z_{i+1}-z_i,\qquad
               a_i=R_i-z_i .
\]
The two R words and the z difference have small grammars.
The [addition theorem](additive-history.md) gives a joint
grammar. Accumulate z from its differences starting with the
first z. Only the distinct values of its small grammar are
needed as states. Thus a alone is small.

Use [the same two additions and singleton insertion](rank-single-even.md#putting-a-and-b-together)
with I omitted everywhere. In detail the first addition
\(R=z+a\) keeps \(Q=[b>1]=[e>0\text{ or }u=1]\) on R and
z as a shared high digit, so \((a,Q)\) is small. On \(Q=1\)
the right collision mask gives the duration \(a+b\). Another
addition gives \((a,b)\) on that list. With w the number of
preceding singletons, \((a,Q)\) and \((b,Q)\) supply
\((a,w)\) and \((b,w)\) there. The three pair projections give
a small triple grammar, so insert w copies of the fixed
\((0,1)\) and handle the final tail separately. This proves
the claim for tape 1. Reflection gives \(a_i=a_{\bar i}\)
and \(h_i=b_{\bar i}\), so tape 3 is its reversal.

## Verifying the amounts

Use the [edge checks](idle-history.md#checking-the-lists)
for the event bits, endpoint constraints and incoming lists.
In particular l and f are determined by the event tape.
Check the flags on tapes 2 and 4 against the selected event
subsequences. At a receiving site require positive q off the
last discharge and positive \(\gamma\) off the first.
These follow from [even-width parity](rank-single-even.md#what-c-alone-gives).
Check equality of the two interior lists
\(\gamma_i=q_i,\ 1<i<r\). Require a to agree between the two
episode tapes.

In time order every active episode contributes one nonempty
group to tape 2 ending with \(l=1\). A zero amount can be
omitted only at the first discharge. Compare the bit for
activity on tape 1 to the \(\gamma\) bit on final discharges.
Sum one plus each recorded amount in the group. Add one
when the first record has \(f=0\), accounting for the missing
initial discharge. Check the resulting list against the
active durations \(a+b\) on tape 1. Apply the same scan in
reverse on tape 4 with l and f exchanged, comparing to tape 3.
This checks on **every** completed episode
\[
                \sum_i \gamma_i+r=a+b,\qquad
                \sum_i q_i+r=a+h.                         \tag{1}
\]
Indeed an inactive group has just one discharge with zero
amount. Both group scans also give \((I,U,V)\) on active
groups, using zero for an omitted initial value in the scan.
At each grammar join only one pair of partial group sums can
merge. The initial value carried by a scan has at most
\(n+1\) possibilities including absence.

For \(r=1\), (1) gives the two required amounts directly.
For \(r>1\) the only additional condition needed is **either**
\[
                b-1+q_r=\gamma_r,\qquad
                h-1+\gamma_1=q_1.                         \tag{2}
\]
They are equivalent by subtracting (1) and using the interior
equalities. To see sufficiency, take gains \(\gamma_i\) on
nonfinal discharges and gain \(q_r\) on the last one. Then
\[
                 \sum_{i<r}(1+\gamma_i)+q_r=a .
\]
The final collision length has precisely \(b-1\) idle ticks
after the gains, and the first transfer includes the initial
pile excess \(h-1\). These are all the local amount and
[high-bit checks](rank-single-reflect-even.md#matching-whole-episodes)
of the split verifier. In particular no hidden discharge can
fall after left activation.

### Prefixes and endpoints

Match a to the lengths between high separators on the incoming
edge, with the usual missing last separator when an episode
ends on the final tick of the prefix. Match b to the incoming
positive durations, omitting that final b in the same case.
Match h to incoming positive transfers. If the endpoint is
occupied, reserve the last of those transfers as the arrival
in the unfinished episode.

When this episode already has a discharge, remove the last
mass group (starting with its fresh record) before the reverse
scan. Require its first amount to equal the reserved h minus
one plus the first time amount, zero if that record is absent.
The time scan has an unclosed group whose weight, including
the missing initial discharge when applicable, is the paid
length on nonfinal discharges. If no positive amount occurred
the paid length is one. Interior equality has already checked
the later discharges. Without a discharge yet use paid length
zero and the reserved h as current base pile. Otherwise use
base one. The excess of trailing high ones over the paid
length must lie between zero and the trailing collision
length. It is the pending gain count. Retain the reserved h
after a first discharge for use on tape 3 at the eventual
episode end. Until then the pile minus the current gains
supplies h. The head uses the [ordinary initial transfer,
return and parity checks](rank-single-reflect-even.md#matching-the-amounts).

## Checking (2) without a supplied partition

Bisect on the common rank of episodes with \(I=1\). Count
these bits per rule and use rank selection in each list to
locate the two sublists. For each trial interval try both
orientations. When the I words agree, use the
[progression check](rank-product-progressions.md#exact-arithmetic-for-an-interval)
on \(AI+I V_{\rm opposite}-IU\). Also try to construct the
joint word \((A,I)\) of the chosen sublist. Use the
[online predictor](local-history.md) on that output, verifying
each proposed copy separately on the two known input grammars.
If it finishes, filter A on I and compare its sum with
the opposite V to the chosen U on their respective selected
ranks by the [three-word test](additive-history.md). At most
64 selected ranks can also be checked directly.

At trial scale M use progression bound M and allow M predictor
rounds in each attempt. If neither orientation succeeds, split.
Allow \(M(1+\lceil\log_2(1+N)\rceil)\) splits with N selected
ranks. Reject conservatively after that. All probes cost
polynomial work, including on incorrect predictions. For
genuine histories a scale polynomial in n and L suffices.
Indeed every interval within a piece of the partition succeeds
by the progression bound or the predictor's polynomial work
bound in the factor ratio and log length. Only intervals
crossing a partition boundary then split, at most L per level.
The same applies on every genuine prefix.

Run the [ordinary discovery loop](idle-history.md#discovery)
starting with M one. After a rejected extension with no tape
exhausted, allow n literal ticks as usual. A spurious proposed
event in an actual wait must disagree with a real output
within that horizon, since at most \(n-1\) consecutive
collisions can be hidden. If all predictions matched, and
there was no return, the next length rejected in the binary
search had a correct continuation. Double M in this case.
At the polynomial threshold genuine continuations are always
accepted. This bounds the number of extra rounds and proves
the theorem.

## Checks

The [tests](rank-product-even-check.py) verify all prefixes
through at least a lap and 100 ticks at each even width
through 14. They perturb every field on the width-eight lap,
test a compressed prefix over \(2^{30}\) laps and compare
discovered counts with direct sweeps. Separate tests exercise
refinement, unequal active lists and the [eleven-column
example](rank-column-left.md). At its center every episode
is active on both readings. All \(4(2^{64}+1)(2^{64}+3)\)
episodes pass in one progression check at scale four despite
the large joint ratios on the two lists.

    python3 rank-product-even-check.py
    python3 -c "from runpy import run_path; print(run_path('rank-product-even.py')['Five']().packed(14))"
