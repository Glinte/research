# Column restrictions near a prefix contact at even width

The [one-column separation](rank-single-reflect-obstruction.md)
cannot occur on an even packed lap. In fact **its incoming
profile cannot have even one left neighbor in the alternating
sectors** with nonnegative prefix heights. This rules out the
specified height-eight example irrespective of the entire word
chosen on its right.

Raising the empty-tick height from eight to nine avoids this
particular contradiction. There is a second obstruction. An
ordinary block with \(h=b=8,\ a=5\) at height nine, followed
by one empty tick, fails within four sites to the left. Both
results apply locally, even inside a longer history with
different blocks elsewhere.

## Notation and results

Use inverse time on an even packed lap, or on any Catalan
trajectory in the same [alternating sectors](support-alphabet.md#two-ticks-at-even-width).
Let \(D_j=\sum_{i<j}x_i-j\) be the prefix height. All heights
are nonnegative. At a receiving site j take an [episode](rank-single-even.md#what-c-alone-gives)
of positive support S. Use L for its left support, h for the
pile at birth, a for the number of initial ticks with L absent
and b for the remaining length. Let \(z,z'\) be the preceding
and following empty lengths. Call the height at birth \(\delta\).
In the [increment notation](gap-transfer.md#a-single-cyclic-word-per-cut)
the incoming increments are
\[
           (-h)\ 0^a\ 1^b\ 0^{z'-1}.
\]
Thus the preceding empty tick has height \(\delta+h\), and the
first \(LS=1\) tick still has height \(\delta\).

**Restrictions.** Suppose \(a>0\). Then \(j+\delta\) is even.

* If \(\delta=0\) then both \(z,z'>1\), and a cannot be 3 or 7.
* If \(\delta=1\) and either \(z=1\) or \(z'=1\), then a cannot
  be 1, 5 or 9.
* For consecutive such episodes of height one with a single
  intervening empty tick, the first b cannot be 4 or 8.

The gap restriction at height zero is elementary. The short
forbidden lengths use the [finite check](rank-column-even.py)
below. At height eight in the one-column construction every
ordinary block has \(\delta=0\) and \(z'=1\). At height nine
it has \(\delta=1\) and \(a=5\). No estimate for the growth of
general collision histories follows yet.

## Why height zero forbids a single empty tick

The left pile at the preceding empty tick is \(h+1\). It drops
then since L is absent at birth. At birth and up to the first
collision the height \(D_j\) is \(\delta\). At birth the site
is a right member with its left member empty, so the mass in
the first j sites is even. This proves the parity assertion.
If \(a=0\) instead, the left member is positive at birth and
\(j+\delta\) is odd.

Let y be the left pile at the **first** collision. We have
\(1\le y\le\delta+1\) by nonnegativity of \(D_{j-1}\).
Since a is positive this collision is on a left tick of j and
the pile y is a right member. If \(y=1\), its own left neighbor
is positive. It stays so while y is positive, and y stays one
as long as S is present, including the update on the drop.
The first empty tick cannot produce a birth, giving \(z'>1\).
Conversely \(y\ge2\) cannot decrease through these b ticks and
forces \(z'=1\).

Also \(D_{j-1}=\delta\) on the last empty tick before birth,
by subtracting h from the height there. If \(z=1\), the left
pile was positive on the previous drop and was a left member
there, hence odd. Its next value \(h+1\) is odd too since the
birth has even h. This requires its own left neighbor to have
been positive on the drop. Thus \(D_{j-1}\) just increased by
one, requiring \(\delta\ge1\). This proves both gap restrictions
at height zero.

## A finite test retaining all possible left columns

At a cut i take heights d on \(T+1\) ticks and support s at site
i on the first T ticks. Also keep the parity of i and of the
starting time. Enumerate the possible preceding piles
\(y_t=x_{i-1}(t)\), including the last one. Impose
\[
  0\le y_t\le d_t+1,\qquad
  d_{t+1}-d_t=[y_t>0]-y_t(1-s_t).
\]
Use the second test only for \(t<T\). On those ticks, a right
member at \(i-1\) requires \(d_t+i\) even. At a left member
\(d_t+i\) has parity \([y_t>0]\). This counts the completed
pairs in the prefix, including the unpaired even head if present.

For the next y use the following necessary conditions.

| Member at \(i-1\) | Current y | Next y |
| --- | --- | --- |
| Right | zero | zero |
| Right | positive | \(y s_t+[y\text{ even}]\) |
| Left | zero | any value in bounds |
| Left | positive | require odd y and \(s_t=1\), then y or \(y+1\) |

Indeed at a positive right member the preceding neighbor is
present exactly for odd y, and the update is \(1-L+y s_t\).
The unpaired head satisfies the same conditions. The new cut
has heights \(d_t+1-y_t\) and supports \([y_t>0]\). Merge equal
cuts. A path reaching identically zero heights could have hit
the head, so the check never rejects such a path. Emptying
the whole set proves impossibility at every width. There is
no condition on earlier or later ticks, no periodic boundary
and no requirement to realize any candidate that survives.

### Starting cuts

Start at \(i=j-1\) on the empty tick just before birth, when
i is a right member. Throughout the initial a ticks L is absent,
so the height at i is \(\delta+1\). On the first collision it is
\(\delta+1-y\). This gives the following inputs. In the last
row prepend the previous drop, starting on a left tick of i.

| Case | Index parity i | Heights | Supports |
| --- | --- | --- | --- |
| \(\delta=0\) | odd | \(0\,1^a\,0\) | \(1\,0^a\) |
| \(\delta=1,\ z'=1\) | even | \(1\,2^a\,0\) | \(1\,0^a\) |
| \(\delta=1,\ z=1,\ z'>1\) | even | \(0\,1\,2^a\,1\) | \(1\,1\,0^a\) |

Here the first two rows use \(y=\delta+1\), the last \(y=1\).
The numbers of distinct surviving cuts after each step are

| Case | a | Counts |
| --- | ---: | --- |
| Height zero | 3 | 1, 0 |
| | 7 | 4, 6, 2, 0 |
| Height one, following gap one | 1 | 0 |
| | 5 | 2, 2, 0 |
| | 9 | 8, 16, 6, 5, 0 |
| Height one, preceding gap one only | 1 | 1, 0 |
| | 5 | 2, 3, 2, 0 |
| | 9 | 8, 24, 10, 7, 6, 0 |

## Consecutive height-one episodes

Suppose \(a,a'>0\), both heights are one and the gap is one.
The incoming amount of the second episode is b by the height
increments. The left site is born with pile two at the first
collision of the first episode. It stays positive for b ticks
and the following empty tick, ending with pile \(b+1\) there.
That site has just one discharge in these \(b+1\) ticks. It
gains one on precisely its initial \(b-1\) ticks and starts
at height zero. Applying the first restriction one site over
rules out \(b-1=3,7\).

Now take any stretch of height-one episodes of length **13**
each followed by one empty tick. At even j they all have
\(a=0\) by parity. At odd j, \(a>0\) is odd and the short tests
leave only \(a=3,7,11\). In fact **only 3 and 7 can occur before
the last two episodes**.

To check this, for each episode except the last concatenate
the following strings, with \(b=13-a\).
\[
      \text{heights } 1\,2^a\,0^b,\qquad
      \text{supports } 1\,0^a\,1^b .
\]
This is the same cut \(j-1\). The left pile starts at two and
gains for the first \(b-1\) ticks, leaving that height at zero
through all b collisions. Append the second starting-cut row
above for the last episode. The same test gives

| Consecutive values of a | Counts |
| --- | --- |
| 3, 11 | 16, 336, 144, 200, 4, 12, 0 |
| 11, 7 | 64, 126, 18, 25, 0 |
| 11, 11 | 256, 882, 162, 125, 0 |
| 11, 3, 3 | 16, 336, 144, 1280, 54, 36, 0 |
| 11, 3, 7 | 64, 1008, 144, 400, 12, 160, 0 |

This leaves no two successors of 11. In particular a double
discharge with equal gain counts at both discharges, as in the
one-column construction, cannot occur before the last two
episodes there. Its first discharge would have offset
\((a-1)/2\), which is odd at both 3 and 7. A discharge must
be on a right tick, at even offset from birth.

## Checks and boundaries of the restrictions

The [checker](rank-column-even.py) reproduces the empty-set
certificates and reads examples from actual packed trajectories.
The positive examples test the individual episode observations.
They do not require a whole stretch with the same observations.

| Width | Site | Inverse birth tick | \(\delta\) | a | b | z | \(z'\) |
| ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| 16 | 13 | 97 | 1 | 5 | 2 | 7 | 11 |
| 26 | 23 | 519 | 1 | 11 | 2 | 1 | 1 |
| 36 | 21 | 15155 | 1 | 7 | 6 | 1 | 1 |
| 36 | 23 | 5187 | 1 | 9 | 4 | 3 | 3 |
| 36 | 26 | 10160 | 0 | 11 | 2 | 7 | 7 |
| 40 | 29 | 15611 | 1 | 13 | 4 | 7 | 1 |
| 42 | 23 | 13885 | 1 | 3 | 10 | 1 | 1 |

Thus the gap hypothesis matters for 5 and 9 at height one.
The example with \(a=13\) shows that the forbidden list
\(1,5,9\) cannot simply continue by adding four.

    python3 rank-column-even.py

## Forced singleton hits in an eleven-tick gap

One can keep the first preceding support as a label on each cut
during the same search. Suppose an odd-index site is born with
height zero and pile three after exactly eleven empty ticks.
Start at the preceding drop. Its cut has heights
\(2\,3^{11}\,0\) and supports \(1\,0^{11}\). The initial tick is
a right tick, and the final height decrease is the incoming
amount three. The first six steps give

| Step | Distinct labelled cuts | Distinct first supports |
| ---: | ---: | ---: |
| 1 | 16 | 16 |
| 2 | 42 | 8 |
| 3 | 26 | 4 |
| 4 | 20 | 2 |
| 5 | 13 | 2 |
| 6 | 18 | 1 |

Thus the preceding site's support must be `110001010001`.
In particular there are two singleton hits in the middle.
The check does not assert that every surviving cut extends.

This applies to the [94-tick strips](rank-column-left-check.py)
at relative site −1, with the preceding drop on tick 46 or 66.
For any full extension keeping the prescribed support and
heights there, site −2 must therefore be positive on ticks
51, 53, 71 and 73. The specific sparse choice in those strips
leaves it empty there. Changing only sites farther left cannot
repair that choice.
