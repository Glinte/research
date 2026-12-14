# Counting even laps from the last particle and exceptional excursions

At even width n, cut every edge that lowers the mass in the
[pull forest](wall-schedule.md). Keep the component of each root,
discarding the rest. The parentheses of this pruned forest give
exactly the last particle's motion. Its number of nodes is half the
period and its number of roots is the terminal visit count.

A counting bound from n alone uses the pruned forest, the long
discarded components and the frequency of ambiguous short choices.
It allows many discarded components to be ignored entirely. There
are genuine ambiguities even on packed laps. Whether the grammar
of the pruned forest alone suffices remains open.

[Encoder and decoder](pruned_forest.py) · [Tests](test_pruned_forest.py)

## Reading the deleted edges

Use forward sweeps, with integer times 0 through p from the packed
root to its return. Write \(P_i(t)\) for the zero-based site of
particle i, with one-based ranks. Use U for moving one site left,
D for moving one right. The [even sector rules](native-arch.md)
give two properties for each even i.

* The only possible stay is J, tied to the next particle at the
  same site. Thus \(P_n\) moves every tick.
* The position of its odd partner is
  \(P_{i-1}(t)=\min(P_i(t-1),P_i(t))\). Use zero at time zero.

For even \(2\le m<n\) put \(X=P_m, Y=P_{m+1}, Z=P_{m+2}\).
Given Z, first compute Y by the second property. To compute X
start with the same minimum rule applied to Y. Corrections can
occur only at **peaks** of Y, maximal constant intervals
\([s,e)\) at site \(h+1\) entered by D and left by U. Thus
\(Y(s-1)=Y(e)=h\). At each peak there are two possibilities.

1. Keep the minimum rule. The interior sites of X at times
   \(s<t<e\) are all \(h+1\).
2. Insert a primitive excursion of X below h, with endpoints
   \(X(s)=X(e)=h\). Its U,D word has length \(e-s\) and is
   one whole tree with U opening and D closing.

In particular no dates are needed if the choices and excursions
are supplied in order at the successive peaks for each m.

To prove this, use the [rank gate](rank-history.md). Immediately
after a move of Y its gap to X is one for D and zero for U.
Each stay of Y is either J, ending with gap zero, or F, ending
with gap at least two. X has unit speed, so a stretch of stays
cannot switch between these two cases. A run of F stays must
follow D and end just before U. The initial gap is zero, and at the final
packed row the gap is zero again. Hence only a peak can have
F stays. Their first tick moves X from h to \(h-1\), and the
closing U of Y brings X back to h. In between, X cannot stay
since it has no tie on the right. All other times satisfy the
minimum rule directly.

### Agreement with the pull forest

At a pull on cut h the last particle through h moves from h to
\(h-1\). Its rank M is even. Otherwise its even partner M+1
would be at or beyond \(h+1\). After M moves, this forces an
F stay of M+1, forbidden by the [pair rule](native-arch.md).
A pull below the root level is a reduced child exactly when
site \(h+1\) is occupied, by the
[physical child rule](wall-interior.md). For \(M<n\) this is
exactly a U of X at gap one to Y, opening the second case above.
Conversely such a U empties site h, so is that reduced pull.

During the resulting excursion, Y remains at \(h+1\) until
the final step. Every left step of X from a site j in the
interior empties j by a pull with through mass M. Until X
returns to j, site j stays empty. At that return it is positive
again. Consequently the immediately nested excursions are exactly
the full-mass children, and recursively the whole U,D word is
the component left after cutting all reduced edges. The same
argument works for a root with X the last particle and no Y.
For the top list begin at phase \(1-n\), when the last particle
is at \(n-1\) on its way to the packed row. Every terminal visit
starts such a tree, proving both count identities.

## A sufficient bound from n alone

Choose integers \(L,R\ge0\). For a peak of duration \(d=e-s\)
at most L, classify it by m, h, d and the position word of Z
from \(s-R\) through \(e+R\), with padding outside the lap.
Choose a most frequent outcome in this class, including the
empty outcome for no insertion. Define

* E as the total number of short peaks disagreeing with their
  class choice, plus the total number of inserted excursions of
  duration greater than L.
* G as the size of one binary concatenation grammar generating
  the pruned forest and every distinct inserted word of duration
  greater than L, including their output handles.

**Theorem.** From n alone the period, epsilon and pulse count
are computable in deterministic \(\operatorname{poly}(n,L,R,E,G)\)
bit work. The counter needs neither the choice table nor the
grammar nor the values of these parameters. Subexponential
bounds on all four parameters would therefore suffice. No
such bounds have been proved.

For a word W let \(d_W(k)\) count ordinary length-k factors,
zero for k longer than W. Set \(B=L+R+3\). Outside the interiors
of the exceptional peaks, the pair \((X(t),Y(t))\) is a function
of the window of Z of radius B around t. Indeed Y and the
uncorrected X use only two steps of lookback. The window detects
any short peak containing t, sees its class and determines the
chosen correction at that offset. Use the uncorrected rule
elsewhere. This argument uses a single function for the whole
rank, regardless of the size of its table.

Write \(E_m\) for the exceptions at m. Then
\[
 d_{(X,Y)}(k)\le d_Z(k+2B)+2B
       +O\big((L+2k)E_m+n^2Gk\big).
\]
Indeed at most \(2B\) starting positions need padding. A factor
crossing an endpoint of an exceptional interior costs at most
\(2k\) choices per exception. Factors wholly inside a short
exception cost at most L per occurrence. Inside a long one Y
is constant, and a factor is determined by h, the first X
position and a length-\(k-1\) factor of the excursion. There
are at most \(n^2\) choices for h and the first X position.
Each motion factor of length at least two crosses a grammar
seam, giving \(O(Gk)\) motion factors over all
outputs together. The same argument and one cyclic shift give
\(d_{P_n}(k)=O(n(G+1)k)\).

Projecting the pair gives the same upper bound for X. Iterate
the inequality, increasing k by only \(2B\) per rank pair.
This bounds every adjacent position word's
factor ratio by a polynomial in the stated parameters. The odd
rank and its even partner use only one tick of lookback.

To tag motions, even ranks have only J stays. For Y in the
pair X,Y use its output gap to X to tell F from J. For Y in
the pair Y,Z tag a whole peak's stays F for an insertion, J
otherwise. On windows wholly inside one plateau this costs one
bit. On the other windows the short decision is visible within
the same margin B and long peaks default to J. Charge at most
\(2k\) windows meeting a boundary per exceptional peak. A
nonpeak defaults to J and the first particle always stays F.
Thus each adjacent motion pair also has polynomial factor ratio.
The [two-ended argument](rank-fringes.md) extends this step
and the counting bound to odd widths. The
[rank history counter](rank-history.md#compressed-evaluation-and-discovery)
therefore applies, using the
[factor ratio to grammar bound](local-history.md).
This proves discovery as well as counting. The literal encoder
in this directory is only for measurement and verification.

## Two ambiguities and finite measurements

At width 16, rank 13 has peaks with \(h=9,d=2\) where the
three positions of rank 14 are \(10,10,9\). Eight peaks need
the inserted word UD and eight need no insertion. At width 34
even the nonempty word can vary. For \(m=28,h=24,d=16\) the
same rank-30 word \((26,25)^8,24\) occurs with all three
outcomes below.

| Start s | Excursion of rank 28 |
|---:|:---|
| 1904 | UUUUUUUUDDDDDDDD |
| 4268 | UUUDDUDUUUUDDDDD |
| 4294 | UUUUUDDDDUDUUDDD |

These examples obstruct deciding an insertion solely from
the higher pair over that peak. They leave open decisions
using more context or additional relations on the packed lap.

Here \(L=R=n\). Long and misses add to E. Types count distinct
ordered trees over the pruned forest and the long insertions,
ignoring depth, with the top column restricted to the pruned
forest. Runs count maximal identical-symbol runs in one child
list per type and the top root list. Binary doubling gives
\(G=O(\text{types}+n\,\text{runs})\).

| n | Period | Insertions | Long | Misses | Top types | Types | Runs |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 16 | 466 | 279 | 5 | 0 | 29 | 29 | 96 |
| 26 | 4,692 | 4,630 | 25 | 0 | 31 | 46 | 575 |
| 28 | 7,520 | 8,354 | 31 | 12 | 74 | 86 | 457 |
| 34 | 8,920 | 11,007 | 27 | 6 | 38 | 71 | 978 |
| 36 | 37,586 | 52,571 | 203 | 0 | 138 | 274 | 2,568 |
| 42 | 185,444 | 302,280 | 1,250 | 203 | 861 | 2,695 | 25,235 |
| 44 | 38,556 | 58,715 | 274 | 21 | 54 | 618 | 4,830 |
| 48 | 115,198 | 215,435 | 734 | 32 | 129 | 1,193 | 18,988 |
| 50 | 439,822 | 833,612 | 2,610 | 621 | 216 | 4,868 | 126,031 |

Run the tests and measurements from this directory.

    python3 -m unittest test_pruned_forest
    for n in 16 26 28 34 36 42 44 48 50
    do
        python3 pruned_forest.py --radius "$n" "$n"
    done

Through width 34 the tests compare all reconstructed positions
with direct sweeps and the top forest and multiset of detached
trees with a separate physical pull construction.
