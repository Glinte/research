# Short and long cyclic charge scores

Use the simultaneous [charges](rank-clock-charges.md) at w
consecutive receiving sites starting at i on the inverse packed
lap. Write \(N(k)\) for their number of distinct cyclic k-words.
Set \(K=2n\). Compare the peaks of \(N(k)/k\) over
\(1\le k\le K\) and over \(k\ge K\), including equality
on both sides.

**The short peak can miss the full score on packed laps.** At
width 43, the first seven sites attain a short peak of 167, but
their full peak is \(1806792/2783>649\). The long peak already
exceeds the short peak on the first seven sites at width 52 as
well. In contrast, the seven sites starting at 11 have their
full peak below the cutoff in both examples. This rules out a
uniform cutoff at twice the width applied separately to each
seven-site word. It gives no asymptotic separation.

## Packed measurements

Here w is seven. The last two columns give count / length at
the **earliest** maximizer in each range. The four locations
are the first group, the group ending at sixteen, the first
group reaching seventeen and the last group.

| n | Period | i | \(N(2n)\) | Short peak | Long peak |
|---:|---:|---:|---:|---:|---:|
| 31 | 115318 | 1 | 1076 | 127/1 | 91412/1844 |
| 31 | | 10 | 3565 | 107/1 | 91295/1403 |
| 31 | | 11 | 104264 | 66529/15 | 104264/62 |
| 31 | | 24 | 42546 | 17281/14 | 42546/62 |
| 36 | 37586 | 1 | 790 | 87/1 | 21220/1853 |
| 36 | | 10 | 1512 | 65/1 | 1512/72 |
| 36 | | 11 | 23406 | 14890/20 | 23406/72 |
| 36 | | 29 | 4711 | 2108/22 | 4711/72 |
| 43 | 2232314 | 1 | 1858 | 167/1 | 1806792/2783 |
| 43 | | 10 | 9697 | 153/1 | 1805400/2342 |
| 43 | | 11 | 1971807 | 1377228/24 | 1971807/86 |
| 43 | | 36 | 277583 | 125316/30 | 277583/86 |
| 48 | 115198 | 1 | 1239 | 107/1 | 88176/2779 |
| 48 | | 10 | 3143 | 87/1 | 73444/1880 |
| 48 | | 11 | 79557 | 46184/25 | 79557/96 |
| 48 | | 41 | 6055 | 1797/18 | 6055/96 |
| 52 | 1527300 | 1 | 1756 | 137/1 | 1170954/3725 |
| 52 | | 10 | 5981 | 120/1 | 1170954/3286 |
| 52 | | 11 | 1207606 | 792423/38 | 1207606/104 |
| 52 | | 45 | 23904 | 17671/76 | 23904/104 |

The [section countdown identity](rank-charge-head.md) explains
the large changes between i=1 and i=10. At width 52 both
displayed long peaks count exactly the same classes of starts
after a phase shift. The effective countdown lengths are
\(3725-(445-6)+1=3287\) and \(3286+1=3287\). The example
at width 43 also shows why the maximizing lengths need not
correspond under that shift. The counts agree at translated
lengths but the denominators change.

At 43, moving from i=10 to i=11 multiplies the number of short
words by more than 200. Thus the low short complexity of the
fixed head alone does not give a comparable estimate immediately
past the section boundary. Understanding the charges at and
beyond site seventeen is a separate problem.

## A sparse calculation for all lengths

The [program](rank-charge-spectrum.cpp) generates the entire
lap to obtain the lists of nonzero charges. At each birth it
saves the tick and minus the pile, increments on collisions
and records the result at the saved tick when the episode
ends. All receiving sites are empty at the root. Merge up to
eight lists, assigning a distinct symbol to each simultaneous
nonzero vector. The postprocessing below uses \(O(m\log(2+m))\)
time and \(O(m+1)\) space for m nonzero ticks, independent
of the span between them. The lap pass itself costs \(O(np)\)
for period p. This is a measurement tool.

Assume \(m>0\), as the zero word is immediate. At each event
record its **preceding gap**, the distance to the previous
event cyclically. Let G be the maximum of these gaps.
Sort the p-tick readings beginning at events lexicographically,
with zero least. Make a tree by merging readings in descending
order of common prefix lengths between neighbors. Ties may be
broken arbitrarily. Start a leaf with its preceding gap.
When merging two groups at common length d, give the parent
the larger gap and emit \((d,h)\) with h the smaller gap.
Then for \(1\le k\le p\),
\[
 N(k)=1+\min(k,G-1)+
            \sum_{(d,h)}\min\big((k-d)_+,h\big).              \tag{1}
\]

Indeed a nonzero factor has a unique first event. For each
positive length a of the part beginning there, equal readings
through a ticks form a group. Within the group there is one
factor for \(k-a\) leading zeros exactly when
\(0\le k-a<g\), with g its maximum preceding gap. Starting at
the root, each split contributes a new group of gap h for
\(a>d\), leaving the old maximum intact. Counting the allowed
a gives the sum in (1). The root contributes \(\min(k,G)\).
Adding the all-zero factor when \(k<G\) gives the initial
terms. The count is constant past p. Between slope changes
the ratio is monotone, so checking the changes plus 1, K and
p suffices. No iteration over p is needed in this step.

To sort the event readings, tokenize by event symbol and
**following** gap. Order tokens first by symbol and then by
decreasing gap. The longer gap has zero where the shorter
already shows an event. Use the existing
[suffix array](local_history_measure.h) on two token laps and
a sentinel. Retain starts on the first lap. The minimum token
prefix match between consecutive retained starts gives their
common full tokens, capped at m. Convert to ticks by subtracting
timestamps and, if the next symbols agree but the gaps differ,
adding the smaller gap. The stack in the program performs the
tree merges directly in this order.

## Reproduction

The output columns are n, p, i, m, \(N(K)\), short numerator,
short length, long numerator and long length. Omit the final
argument to compute every possible i. The implementation uses
32-bit suffix indices with a period limit of one billion
and can run out of memory earlier.

    g++ -O3 -std=c++17 rank-charge-spectrum.cpp -o /tmp/charge-spectrum
    for n in 31 36 43 48 52; do
        for i in 1 10 11 $((n-7)); do
            /tmp/charge-spectrum "$n" 7 "$i"
        done
    done
    python3 -m unittest test_rank_charge_spectrum test_rank_charge_head

The [spectrum test](test_rank_charge_spectrum.py) enumerates
exact cyclic factor classes independently for widths 2 through
18 and all legal starts of groups of one, seven and eight sites.

## Comparing positive birth differences

Use the [distant pair test](rank-birth-differences.md) with
\(i=1\). The three readings below are \(u_i-u_j\),
\(B_i-B_j\), and \(B_i-\bar B_j\) with reflection about the
transition from tick \(-1\) to zero. All scores here are cyclic.

| n | j | Reading | \(N(2n)\) | Short peak | Long peak |
|---:|---:|---|---:|---:|---:|
| 43 | 16 | Signed | 8443 | 8443/86 | 1805400/2342 |
| 43 | 16 | Positive | 4281 | 4281/86 | 1959657/2776 |
| 43 | 16 | Reflected | 5509 | 1295/20 | 1979183/2777 |
| 43 | 17 | Signed | 1955912 | 1255346/27 | 1955912/86 |
| 43 | 17 | Positive | 1942978 | 1385624/37 | 1942978/86 |
| 43 | 17 | Reflected | 1947628 | 1395594/36 | 1947628/86 |
| 52 | 16 | Signed | 5454 | 4518/86 | 1170954/3286 |
| 52 | 16 | Positive | 3191 | 3191/104 | 1133613/3319 |
| 52 | 16 | Reflected | 3646 | 511/14 | 1126646/3254 |
| 52 | 17 | Signed | 1191155 | 861867/54 | 1191155/104 |
| 52 | 17 | Positive | 1174025 | 915015/66 | 1174025/104 |
| 52 | 17 | Reflected | 1177319 | 922821/64 | 1177319/104 |

For both widths the positive comparisons at j equal to 16
have their highest scores at lengths above 2,700. Moving to
17 puts all four peaks within 66 ticks. At width 43 each
positive comparison involving site 17 already distinguishes
over 87 percent of all starts by length 86. Thus the change
at the [sixteen-zero section](rank-section-capacity.md)
persists after removing all negative births. These selected
pairs say little about the average over the full width.

The pair mode reads both event lists in increasing observation
time, reversing the second list and replacing t by \(p-1-t\)
for the reflected comparison. It skips zero differences.
The columns before the event count are now n, p, i, j and the
reading name. The remaining columns have the same meaning as
above. The [literal checks](test_rank_charge_spectrum.py)
also test all three modes on one pair per width from 3 to 18.

    for n in 43 52; do
        for j in 16 17; do
            /tmp/charge-spectrum --birth-pair "$n" 1 "$j"
        done
    done
