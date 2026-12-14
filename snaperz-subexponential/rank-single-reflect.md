# Checking only positive gains against single collision masks

The [edge counter](idle-history.md#hiding-every-11-pair) keeps a
gain count at every discharge. We can erase **all zero counts**
from that list, keep a few flags and charge each positive episode
for its total gains. This removes the need to place individual
gain lengths among episodes with no gains. The price is a bit on
some edge events and a list of totals.

The [counter](rank-single-reflect.py) computes the packed period,
midpoint indicator and pulse count from n alone in deterministic
\(\operatorname{poly}(n,D)\) bit work. Here D is the largest of
one and the number of different length-k factors divided by k over
the **separate** words below and positive k, with no wrap. This is
a sufficient condition. Bounding D subexponentially or controlling
all the auxiliary words by single masks alone remains open.

## Clocks and records

Read the inverse packed trajectory from the root through the tick
before the first return. Write L,S,U for the supports immediately
left of, at and right of a site, using exterior zeros. Put
\(B=LS,\ C=SU\). A discharge is a tick with \(S=1,U=0\).
The preceding C ones consist of c gains 011 followed by \(d-1\)
idle ticks 111. Indeed L persists while S stays positive. The gap
length is \(\gamma=c+d-1\). Use only observed ticks, in particular
\(c=\gamma=0\) at the initial head discharge.

A receiving site means any site other than the head. Its positive
episodes are maximal runs of S ones. Each has a first discharge
called fresh and a last discharge with \(L=1\) called a drop. They
may coincide. At the head there are no fresh discharges or drops.
Let q be the pile size minus one at a discharge, the amount sent
to the right. Then
\[
  \gamma=c\ \text{off drops},\qquad
  q=c\ \text{off fresh discharges except at the initial head}.
\]
There \(q=n-1\). In general \(\gamma,q\ge c\).

Use the following words separately at each site.

| Word | When | Letter |
| --- | --- | --- |
| C | Every tick | The single collision bit C |
| E | Every C zero | S, U, the bit \([q>0]\) at discharges, and \([c>0]\) at fresh drops |
| P | Discharges with \(c>0\) | c and three bits for drop, fresh, first positive c of the episode |
| W | Drops | Total of c over all discharges in this episode |
| A | Drops | c, including zeros |
| H | Drops | \(\gamma\), including zeros |

Unset inapplicable bits to zero, including the first-positive bit
at the head. W, A and H are three separate scalar words, each
with one letter per episode. No pair of adjacent collision masks
is required. The bit marking \(c>0\) is available everywhere on E
with one-letter context. The next S equals the next E letter's S
because hidden ticks have S positive and end just before a
discharge. Thus drops and fresh discharges are recognizable.
The previous E letter's U or transfer bit gives the current U or
\([\gamma>0]\), initially zero. Use \(\gamma=c\) off drops and
\(q=c\) off fresh discharges, with the head exception. These
scans recover all event fields stored by the verifier.

On the [clock retaining only B zeros](rank-gap-signal.md#two-marks-on-a-palindrome)
let G be C on the retained ticks. At receiving sites the positive
run lengths of G are exactly the c entries of P. A block of 011
ticks either ends at a retained discharge or is followed by a
B run ending in a drop. The next retained tick in that case is
empty, separating the gains. The root is empty too. Thus P can
be viewed as the list of run lengths of this palindrome, with
three additional flags. At the head omit a terminal run of gains
since the last discharge it would accompany is outside the lap.

## Which discharges can a single mask see?

At a receiving site C alone supplies the list
\(K=(L,\gamma)\) on positive \(\gamma\). Each C run ends
immediately before a discharge. At that discharge L is one
exactly when the following C gap has length at least two,
using cyclic gaps. Indeed a drop leaves S empty on the next
tick. Conversely, after a positive C run with L absent at the
discharge, the previous tick was a gain, so the discharge sends
a positive amount. S stays positive and U becomes positive.
This also gives the test at a seam. At the head use constant
\(L=0\), ignoring the unfinished terminal C run.

In particular, writing F for the set of these drops visible in C
and T for the ends of B runs, we have
\[
         \{t\in T:\text{the B run has length}>1\}
              \subseteq F\subseteq T .
\]
There is a further restriction. If a length-one B run ends in F,
its preceding tick was a gain. The drop therefore leaves U positive.
U persists until S becomes positive again, so the next S episode
starts with C positive. Once C is positive in an episode it cannot
have consecutive zeros before the episode ends, by the same
non-drop test. Thus the next B run also ends in F. On each stretch
of singleton runs, membership in F forms a suffix.

At a drop, d equals the length of the B run. B is itself a
single collision mask on the preceding edge. Thus
\[
                         A+d=H+1
\]
on the episode clock. The [addition theorem](additive-history.md)
yields a small joint grammar for \(M=(c,\gamma)\) on drops.
Here and below small means polynomial size in n and D, using the
[factor bound](local-history.md#4-bounding-the-number-of-phrases).
To extract lengths from a binary grammar keep each rule's
unfinished boundary fragments and the word of internal lengths.
Joining two rules completes at most one new run crossing the join,
and any exposed boundary runs can also be emitted there.

Predict two further lists, using the following convention in
each row. K records (flag,amount) at positive amounts. M records
(c,amount) at set flags.

| Direction | Flag | Amount | Positivity on E | Incoming amount at set flag |
| --- | --- | --- | --- | --- |
| Time | Drop | \(\gamma\) | Gap | \(d=\gamma+1-c\) |
| Mass | Fresh | q | Transfer | \(q+1-c\) |

By [packed reflection](idle-history.md#reflection-supplies-the-transfer-amounts)
the mass lists are reversals of the time lists. For \(n>1\) at
the head prepend \((0,n-1)\) to the mass K. This proves small
grammars of all seven predicted words E, P, W and the two pairs
of lists. These are size arguments on true histories. The
verifier checks each proposed prefix independently.

## Verifying the seven words

Use the [edge verifier](idle_edges.py) with the following changes.
Choose the longest E prefix with all required letters available
and with E length plus the sum of time K amounts at most the
requested horizon. Counts of all other tapes are scans of E.
Remaining ticks are a trailing unfinished C run.

**Local gains.** Conceptually assign c zero to each unmarked
discharge and the next P amount to each positive marker on E.
Do not form that interleaving. Compare the three flags on P with
the filtered E flags. From E one bit of memory detects the first
positive marker in an episode. Check P amounts are in \([1,n-1]\).
For each direction apply these projection checks.

1. On positive events compare E flags with K flags. On set flags
   compare E positivity with positivity of the M amounts.
2. On set flags compare E gain markers with positivity of the
   M gains, and the positive M gains with the flagged P amounts.
   Require \(0\le c\le\text{amount}<n\) on M.
3. On unset flags compare E positivity with the gain marker and
   the corresponding positive K amounts with the unflagged P
   amounts. In the mass direction the initial head has positivity
   \([n>1]\) and inserts \(n-1\) at the front when positive.
4. Compare the positive flagged K amounts with the positive
   M amounts. Check all K amounts are in \([1,n-1]\).

These are exactly the original local consistency checks with
the conceptual c list. Counts and order agree on each filtered
sublist, including the zero entries specified by their bits.

**Totals and timing.** Off the head, compare W positivity with
the E bit saying an episode had any positive c. Sum P amounts in
groups split at the first-positive flags and compare with W
filtered to positive entries. Exclude a final open group if E
has a positive c since the last drop. Its sum is the amount
already counted in this unfinished episode. These group sums
use the same grammar join construction as run lengths, with
weighted boundary fragments.

In the [edge alignment test](idle-history.md#aligning-the-missing-gains)
the left site emits a high word with a one for each 01 event
and a zero for each discharge with gap bit set. The center must
match it by spelling \(1^c\) followed by \(1-L\) at each
discharge, with adjustments at the horizon. Each complete
episode contributes one separator and, preceding it,
\[
           \#\text{non-drop discharges}+W_i
\]
ones. Count the non-drops between drops on E, keeping zero
counts, and likewise count the ones between separators on the
high word. Verify this three-word equality using the
[addition test](additive_history.py). If the last tick is a
drop the corresponding separator is absent, so close the final
high fragment as an entire group. Any residual high ones must
equal the non-drops in the open episode plus the P sum already
counted there plus the gains of the trailing C run. This fixes
the last quantity, which must be between zero and the trailing
length. At the head all trailing ticks are gains.

Thus the old high comparison holds exactly. All low comparisons,
timing and mass transfers, initial and boundary checks, and
first-return detection are unchanged. The old proof yields the
physical prefix, its terminal parity and the state for a literal
step. Keep additionally the counted P sum for the open episode
so the next drop can emit W. All integer sums have polynomial
bit lengths since the period is below \(4^n\).
The [discovery argument](idle-history.md#discovery) applies
unchanged. Every new record is emitted with an E event, and each
head event including its hidden run takes at most n ticks.

## Checks

The [tests](rank-single-reflect-check.py) check every prefix
through time 100 at widths 1 through 12, corrupt individual fields
on a complete width-nine lap and compare discovery with direct
counting through width 14. They also check the K flags and G
run lengths through width 21 and test an input with more than
\(2^{60}\) laps compressed by doubling, including a corrupted
last W entry.

    python3 rank-single-reflect-check.py
    python3 -c "from runpy import run_path; print(run_path('rank-single-reflect.py')['PositiveEdges']().packed(14))"
