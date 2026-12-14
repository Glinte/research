# Predicting a hidden excursion from either end of a peak

At either parity of n, the path of the last particle determines
the path of the previous particle except inside certain constant
intervals. Each ambiguity is between doing nothing to a baseline
path and inserting a single excursion. Repeat one rank at a time.
For a counting bound it suffices to control how these insertions
begin and end, plus their internal substring counts. A long
excursion can occur many times without contributing even one
exception.

The [census and decoder](rank_fringes.py) use literal paths.
The **counting theorem** below uses the [rank history
counter](rank-history.md), starting from n alone. It includes
discovery. There is no proof yet of the required growth bounds.

## What one rank can hide

Let \(P_i(t)\) be the zero-based site of particle i at forward
times \(0,\ldots,p\) including both packed endpoints. For
\(1\le i<n\) put \(X=P_i,\ Y=P_{i+1},\ Z=P_{\min(i+2,n)}\).
Call \([s,e)\) a peak of Y when Y is constant there at \(h+1\)
and \(Y(s-1)=Y(e)=h\). Its interior consists of \(s<t<e\).
Use \(d=e-s\).

Begin with \(X(0)=0\) and \(X(t)=\min(Y(t-1),Y(t))\) for
\(t>0\). The only corrections are at peak interiors. For a
corrected peak, X goes from h at s strictly below h throughout
the interior and returns to h at e. Record the d steps by U
for left, D for right and S for a stay. This is a primitive
excursion, with stays possible at odd widths. The top word
of moves of \(P_n\) and the ordered peak choices with their
excursions therefore decode the entire lap.

Indeed the [rank gate](rank-history.md) leaves gap zero after
a U or a blocked stay J of Y, gap one after D, and gap at
least two after a free stay F. Only F needs a correction. A
sequence of stays cannot switch between J and F by unit speed
of X. A nonempty run of F must start just after D and finish
just before U, since the initial and final gaps are zero. This
proves the description, including the claim that F or J is
constant within a peak's stays.

### The pull forest at either parity

For \(n>1\), cut each edge to a reduced child in the
[physical forest](wall-schedule.md). To read a remaining
tree, put U and D around the words of its surviving children
and insert \(g_j\) copies of S after every surviving child j
except the last. Here g is the idle length, zero unless that
child itself had a reduced child. At the top concatenate all
root words, adding \(g_j\) stays after **each** root j.
The result is the motion of the last particle starting at
phase \(1-n\). The other component words are exactly the
inserted excursions, including their starting rank and site.

Indeed a pull at h with through mass M moves particle M left
from h. Until h is filled again, that particle is the rightmost
one below h. The filling step returns it to h. The
[child timing rule](wall-interior.md#indexing-the-physical-head-pulls)
places the first full child immediately after the opening move
if there is one. Between full children the lower site holds a
singleton for each idle tick. After the last child's return
the next tick fills h. This proves the tree recursion, including
the two-tick case with no full children. At the terminal site
every reentry is a singleton with no room for another spill,
and the particle stays there throughout the idle ticks.

A reduced child at h begins with site \(h+1\) occupied. This
is exactly a U of X at gap one to Y, with \(i=M<n\).
In the reverse direction such a U empties h by a pull with
site \(h+1\) occupied and so begins a reduced child. The rank
gate holds Y fixed until X returns to h. This identifies the
component with the correction. In particular at odd widths
the number of top nodes alone omits the stays.

## The parameters

Choose any integer \(R\ge1\). Take **all** maximal constant
intervals \([s,e)\) of Y, called plateaus, including ones at
the edges of the lap. The last can have \(e=p+1\). A window
seeing just the rise into a plateau cannot necessarily tell
whether it will end with a fall, so include nonpeaks too.
For each interior \(s<t<e\), predict \(X(t)\) in two ways.
Use two functions per rank. Each is given just the indicated
word of pairs \((Y,Z)\), with padding outside the lap.

* From the start, read the interval \([s-R,t+R]\).
* From the end, read the interval \([t-R,e+R]\).

The distance to the chosen end is implicit in the length. The
functions have no time index and need not agree on an exceptional
plateau. Let E be the minimum total number of plateaus to exempt so
that both predictions are correct everywhere else. In particular
a plateau is charged only once even if both predictions fail on many
ticks. No dictionary of functions has to be constructed to count.

Collect the top motion word and all inserted excursion words of
length **greater than R**. Pool their distinct ordinary factors
of each length k, without joining the words. Let D be at least
one and bound each pooled count divided by k. For example a
single binary concatenation grammar of size G covering these
strings gives \(D=O(1+G)\). Each factor of length at least two
crosses some rule seam, so the rule and crossing position
suffice. It even suffices for the strings to occur as substrings
of grammar outputs.

**Theorem.** The packed period, midpoint bit and pulse count are
computable in deterministic \(\operatorname{poly}(n,R,E,D)\)
bit work from n alone. Thus subexponential bounds on these three
parameters at some choice of R would suffice. Neither R nor the
exception locations nor any excursion is input to the counter.

### Bound position factors first

Write \(d_{X,Y}(k)\) for the number of different length-k
factors of the pair. With \(E_i\) exceptions at this rank,
\[
 d_{X,Y}(k)\ \le\ d_{Y,Z}(k+4R)+
   O\big(R+(R+k)E_i+n^2Dk\big).
\]

* If the window lies wholly inside a plateau of duration greater
  than R, Y is constant. Either X is constant too, or the initial
  positions and a length-\((k-1)\) factor of the excursion suffice.
  This costs \(O(n^2Dk)\), including \(k=1\).
* Of the remaining windows, at most \(2k\) per exceptional plateau
  meet its interior and an endpoint. Windows wholly inside a
  short exceptional plateau cost at most R per occurrence.
* For every other window read \((Y,Z)\) with padding of \(2R\)
  on both sides. A plateau meeting the window in its interior
  either has an endpoint in the window or is short enough that
  both endpoints are within R. To recover an interior value,
  find the start if visible within the window and its first R
  positions of padding on either side, otherwise find the end.
  This scan uses one more position to recognize a start. The
  remaining padding provides the corresponding prediction
  word. Outside interiors use the minimum rule directly.

Thus each extended word gives at most one pair factor in the
last case, even if it also appears at some exceptional windows.
At most \(4R\) windows require padding outside the lap.
This proves the inequality.

Iterate from the top, where \(d_{P_n}(k)=O(nDk)\) by the
starting position and the top moves. Crucially the coefficient
on \(d_{Y,Z}\) is one and k increases by at most \(4R\) per
rank. Thus every position pair has polynomial factor ratio.

### Distinguish the two kinds of stays

Two positions alone do not generally distinguish J and F.
For a pair \(X,Y\), Y's kind follows from the output gap to X.
To tag X use the predictions at the **next lower rank**, whose
input pair is \(X,Y\). On any window of k output positions
wholly in the interior of a constant interval of X, a single
bit tags all its stays. Otherwise every such interior met
has an endpoint in the window. Outside at most \(2k\) windows
per lower exception, the extended pair gives the lower particle's
position on those stays and hence the tag by the gap rule.
Include the preceding position to identify moves. The first
particle is always F. This extra factor bound is applied once
after bounding all position pairs. There is no repeated factor
of two.

It follows that each adjacent four-letter motion pair has
polynomial factor ratio. The [factor to grammar
bound](local-history.md) and [rank history
theorem](rank-history.md#compressed-evaluation-and-discovery)
give the stated cost including discovery.

### Relation to even widths

In the [even construction](pruned-forest.md) let the short
limit be L and the radius be r. Choose \(R=L+r+2\) here.
On a short peak both prediction windows see the whole classification
context. A long peak defaults to the baseline unless explicitly
exempted. Even particles never have an F, so the intervening
ranks need no exceptions. The top word differs by a cyclic shift
and the long words used here form a subset of the previous
collection. Thus this result includes that counting bound.

## Measuring conflicts

On each rank make a graph on plateaus. Join two if they need
different outputs for one identical prediction input. Removing
a vertex cover is necessary and sufficient for consistent
predictions. The [program](rank_fringes.py) greedily takes
both ends of a maximal matching, giving a count C with
\(E\le C\le2E\). A trie extends each endpoint context by
one letter per interior tick. Each context keeps a stack of
previous uses by unmatched plateaus. Ignore deleted entries
when they reach the top. All surviving uses agree, so a
conflict can be found from the top alone. The direction and
length distinguish different uses within the same plateau.

At width 15 the need to keep nonpeaks shows up even at radius
one. The end contexts at times 77 and 88 on ranks 13 and 14
are the same two strings, respectively 11,11,10,11 and
11,12,12,11. Rank 12 has positions 11 and 9. The first
plateau was entered from 12 and the second from 10.

Here R equals n. Long counts inserted excursions with duration
greater than R. For a grammar bound, intern all ordered trees
on the rotated top word and the distinct long words, with S a
special letter. Types counts the resulting subtree rules.
Runs counts maximal equal-letter runs across their child lists
and the top list. Binary doubling and a cut to undo the rotation
give \(D=O(1+\text{types}+n\,\text{runs})\).

| n | Period | Insertions | Long | Distinct long | C | Top types | Types | Runs |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 466 | 279 | 5 | 1 | 0 | 29 | 29 | 96 |
| 21 | 1,874 | 1,871 | 7 | 3 | 0 | 20 | 34 | 607 |
| 26 | 4,692 | 4,630 | 25 | 5 | 4 | 31 | 46 | 575 |
| 27 | 5,634 | 6,927 | 37 | 8 | 4 | 45 | 85 | 884 |
| 31 | 115,318 | 181,632 | 964 | 249 | 240 | 454 | 1,124 | 32,143 |
| 34 | 8,920 | 11,007 | 27 | 6 | 12 | 38 | 71 | 978 |
| 35 | 201,661 | 355,256 | 1,211 | 459 | 96 | 384 | 1,871 | 58,557 |
| 36 | 37,586 | 52,571 | 203 | 36 | 0 | 138 | 274 | 2,568 |
| 42 | 185,444 | 302,280 | 1,250 | 536 | 528 | 861 | 2,695 | 25,235 |
| 50 | 439,822 | 833,612 | 2,610 | 896 | 1,436 | 216 | 4,868 | 126,031 |

With \(R=4n\) the counts C at widths 31, 35, 42 and 50
are 108, 16, 258 and 514. These are finite observations.
The [tests](test_rank_fringes.py) compare positions through
width 29 and the detached components against physical pulls
through width 25. They also check trie keys against literal
windows and the position-factor implication on small laps.

    python3 -m unittest test_rank_fringes test_pruned_forest
    python3 rank_fringes.py 16 21 26 27 31 34 35 36 42 50
    python3 rank_fringes.py --radius 140 35
