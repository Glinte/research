# Two exact tests for exchanging parts of a packed lap

At even widths the [visible episode counter](rank-visible.md)
has a physical interpretation. On a common schedule of visible
episodes, the two halves of the row can be exchanged **exactly**
when the following conditions hold.

* No silent singleton on the left faces an occupied neighbor
  on the right.
* On every visible episode with multiple discharges on the
  right, the left and right sources agree on how long the
  left neighbor stays empty at the start.

We can bound counting time by how many delays pass **both**
conditions on one stretch. The sole extra input to the
bound is \(E_v\), the individual incoming collision ratio
with one birth bit from the [visible theorem](rank-visible.md#the-bound).
No separate assumption on any mass history is needed.

## Common lengths

Use the inverse packed orbit at a receiving site j.
Take the [visible episodes](rank-visible.md#the-bound),
those whose length or birth mass exceeds one. A record
starts at the first empty tick t after one visible drop
and ends at the first empty tick v after the next visible
drop. The tick string is half-open \([t,v)\), with the
endpoint row at v included when checking the motion.
Omit the initial and final incomplete records.

Let z count all ticks before the visible birth in the record,
including any silent singletons. Write p for the mass strictly
before j at t. On the record's visible episode use a for the
initial left absence, b for the length of the final collision
run and h for the birth pile. Use the common key
\[
             K=(p,z,m,m^*),\qquad m=a+b,\quad m^*=a+h.
\]
The end mass strictly before j is \(p+m-m^*\), since silent
singletons have zero net effect. The four additional fields are

| Field | Observation |
|---|---|
| H | There is at least one silent singleton in the z ticks |
| T | The preceding visible drop sends a positive amount |
| a | Initial left absence on the visible episode |
| I | The visible episode has more than one discharge |

The gap bits use the preceding drop, shifting the list in
the counting theorem by one relative to the episode fields.

## The exact exchange

Use intervals of equal K words from two sources L and R
at the same site. Keep the strict prefix from L and the
strict suffix from R, filling the central pile to keep
total mass n. Require legal Catalan rows, the original
central support from L and the inverse updates. These
conditions hold if and only if at every record
\[
             H_L T_R=0,\qquad
             I_R=1\ \Longrightarrow\ a_L=a_R.               \tag{1}
\]

In the gap, the mass through j remains p, even during
a silent singleton. At the empty tick before birth and
at the record endpoints the center is empty. The gap
therefore uses exactly L's central pile. The right
neighbor stays at support \(T_R\) up to and including
the visible birth. The outgoing flux in a gap is zero,
which fails exactly at a silent singleton facing an
occupied neighbor. This proves the first test.

On the visible episode both boundary masses and the
length agree. Apply the [positive run exchange](rank-prefix-splice.md#what-makes-a-delay-legal).
For a sole discharge the pile reaches \(a_L+h_L=m^*\)
at the drop, giving the required outgoing amount
independently of a. With multiple discharges the first
amount forces \(h_L=h_R\) and thus \(a_L=a_R\). Conversely
that equality makes the birth pile and all left hits
agree, giving every required transfer. The prefix
inequalities before j come from L and those through
j and beyond from the suffix sums of R. This proves (1).

### Reflection

The record runs backwards between the corresponding
empty endpoints, with the reflected visible episode
first and the gap following it. Its length is \(z+m^*\).
The endpoint at t maps to the empty tick
\(p-n-t\) modulo the period. For the other endpoint
use v and the end mass. This follows from the
[reflected endpoints](rank-clock-opposite.md#a-tick-inside-the-reflected-run).
The reflected record in increasing inverse time starts
immediately before the reflected visible birth and ends
immediately before the next reflected visible birth.

Reflection preserves a, I and the number of silent
singletons in the gap, and swaps b with h. It also
preserves T. If any silent singleton occurs, T is zero
on both sides. Otherwise at each empty tick the right
support is preserved by the [edge emission rule](support-mirror.md#what-one-edge-sees).
Thus (1) is the same in reflected coordinates. The
argument for [reflection of the filled rows](rank-silent-splice.md#the-reflected-exchange)
uses only matching boundary masses at empty endpoints.
It applies here as well. In particular a legal exchange
reflects to the corresponding legal exchange, even when
the new row has no prescribed occurrence on the packed lap.

## Which physical delays matter

For each of the two projections \((H,T)\) and \((a,I)\)
use a stretch of \(2k\) records with k dyadic, \(k\ge32\).
Put
\[
                  J=[k/4,7k/4),\qquad J'=[3k/8,13k/8).
\]
Require each coordinate separately to have least period
greater than \(k/8\) on \(J'\). Count integer shifts
\(0\le s\le k/16\) such that throughout J
\[
       K_i=K_{i+s},\qquad H_i T_{i+s}=0,\qquad
       I_{i+s}=1\ \Longrightarrow\ a_i=a_{i+s}.              \tag{2}
\]
Take the maximum D across both projections, sites, lengths
and stretches, with minimum one. Write \(D_*\) for the
same maximum with an extra requirement. For each shift
the joint reading
\[
              (K_i,H_i,a_i,T_{i+s},I_{i+s})_{i\in J}
\]
must occur on the actual packed lap. This does not require
the spliced full rows themselves to be packed phases.

These are constant **tick** delays. The lengths \(z+m\)
agree for every matched record. The reflected lengths
\(z+m^*\) agree as well. The common starting masses show
that the reflected delay has the opposite sign and the
same magnitude as the original delay.

**Theorem.** For \(F=\max_j\max(g(H,T),g(a,I))\) on
the complete records,
\[
                 D_*=O(F),\qquad
                 F\le \operatorname{poly}(n,E_v)D_* .
\]
Thus deterministic \(\operatorname{poly}(n,E_v,D_*)\)
bit work suffices to count the period and pulses from
n alone. One can substitute D for \(D_*\). The scanner
can also handle some large joint ratios by arithmetic.
These bounds give no lower bound for its running time.

## Proof of the delay bound

Adding the two incomplete ends back to either projection
costs at most two new words of any length. For \(D_*=O(F)\)
use the [witness argument](rank-silent-splice.md#a-physical-delay-criterion)
on the chosen pair. For each retained s and every offset
from zero through \(k/32\) at the left of J, take the
length-\(11k/8\) pair word. Equality forces equal offsets
by the first coordinate's period exclusion on \(J'\).
With equal offsets the second coordinate forces equal
shifts by the same reasoning. All the words occur on
the packed lap.

For the converse use four **separate** readings of the
record list. On the left take the predicted X tape at j,
and on the right the X tape at \(j+1\), using exterior
zeros. For each take also the same tape in the matching
reflected records in reverse order. Each reading has a
grammar polynomial in \(n,E_v\), counting entire record
substrings by names. Indeed the [tape proof](rank-visible.md#four-predictions)
locates the visible intervals on either tape by finite
scans. Take the cuts just after visible drops on the
original and just before visible births on the reflection.
Reverse the latter list. A grammar join completes at
most one new whole record. Use one tick of context when
needed at a boundary.

* Both left readings separately give H and a.
* Both right readings separately give T and I.
* The two left readings together give \(z,m,m^*\).
  The two right readings together give the same three
  lengths. On either side a single initial mass gives the
  whole K word by the end mass identity.
* On the right, **whenever \(I=1\)** the two readings also
  recover a. The forward collision string gives the last
  preceding C length g. The reflected string gives the
  amount q of that drop from the reflected first discharge.
  Consequently \(a=m-1-g+q\) by the
  [last discharge equation](rank-visible.md#amounts).
  The unknown a on sole discharges is irrelevant in (2).

Now fix the projected pair giving F. Its two individual
ratios are polynomially bounded. By the
[offset theorem with margins](rank-offsets.md#requiring-agreement-around-the-patterns)
we need only bound the number of distinct offsets
\(d=y-x,\ |d|\le k/32\) between two fixed length-\(2k\)
words on the separate projections whose middle k-words
have least periods above \(k/8\).

Keep one occurrence per offset. For each of the four
readings there are only polynomially many length-\(2k\)
annotations over the corresponding fixed word. Indeed
descend to the lowest grammar rule containing the window.
All starts within one such rule straddle its seam. Two
of them at distance at most \(k/8\) would give a forbidden
period on the projected middle word. This leaves at most
17 choices per rule. Group by the four annotations and
the two initial masses.

Within a group take the x window at the largest offset
\(d_0\) as the stretch. For each d let \(s=d_0-d\).
On J the i-th left record in the d witness meets the
right record at \(i-d\) relative to y. In the chosen
stretch that right record is at \(i+s\). The listed
readings therefore force the same K, the same gap
test and the same conditional a test as in the actual
witness. This is precisely where recovering a **only**
on multiple discharges matters. Both middle words fit
in \(J'\), so every such shift qualifies for \(D_*\).
There are polynomially many groups. This proves the
theorem.

## Checks

The [checker](rank-visible-splice.py) tests both parts of
(1) separately, in both directions of time. It checks the
endpoint reflections of the filled rows too. Through width
38 it visits 274,583 records and tests 23,480 ordered pairs.
It takes every equal-key pair through 18, then one example
per ordered pair of field tuples at each key. Three fail
only the gap condition and 189 fail only the episode
condition.

At width 36 and site 23 take the key
\((p,z,m,m^*)=(28,7,3,3)\).

| Inverse start | H | T | a | I |
|---:|---:|---:|---:|---:|
| 3510 | 1 | 0 | 1 | 1 |
| 4794 | 0 | 1 | 0 | 0 |

Taking the first left side and second right side fails
only the gap test. Taking the opposite order fails only
the multiple-discharge test. Width 42, site 29 has all
four outcomes, including six representative pairs failing
both conditions.

    python3 rank-visible-splice.py
    python3 rank-visible-splice.py 42 --site 29
