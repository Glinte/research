# A mask disagreement confined to two edges for linear time

The [branch argument](rank-mask-branching.md) forces a second
disagreement near a first one. A third distinct edge need never
disagree within a sublinear delay on general paired rows, even
with the supports at the start of the scan fixed.

In detail, for even K at least 12 take width \(n=3K+26\) and
\(l=K+4\). At inverse time zero start two trajectories at
\[
  (K+2,1^K,b,c,1,1,0,2,1^{K+12},0^{K+7})
  \qquad (b,c)=(3,5)\text{ or }(5,3).
\]
Both are Catalan rows of mass n. The head covers the one interior
zero and all final zeros are after the full mass. The head is even,
the pairs starting at odd sites are odd-odd or zero-even, and the
last site is zero, as required in the even packed sector.

Throughout \(-K\le t\le K+9\), all differences of the ordinary
masks \(M_i=S_{i-1}S_i\) are exactly

* \(M_{l+2}\) at ticks 5 through 8,
* \(M_{l+1}\) at tick 8.

Thus in the reverse scan starting at \(K+8\) the two samples have
identical supports at the start and at the following inverse tick.
All masks have a common prefix of length K. The first discrepancy
is at **both** adjacent edges and there is no other differing edge
for the remaining \(K+8\) steps. Even supplying every exterior mask
on this whole interval fails to resolve the two missing masks.

## Verification

Toward negative t, each ordinary sweep sends a unit from the head
through all sites 1 through l, as each of those sites starts
positive. They retain their piles. The remaining suffix sees
identical input. The head has enough mass for K sweeps.

Toward positive t use the [inverse rule](support-history.md)
\[
  x_i' = \begin{cases}
     (x_{i-1}-1)_+ & x_i=0,\\
     1-S_{i-1}+x_i S_{i+1} & x_i>0 .
  \end{cases}
\]
Here are sites \(l-3\) through \(l+2\) in the two rows.

```
t       first            second
0    3 5 1 1 0 2       5 3 1 1 0 2
1    3 5 1 0 0 3       5 3 1 0 0 3
2    3 5 0 0 0 4       5 3 0 0 0 4
3    3 0 4 0 0 5       5 0 2 0 0 5
4    0 2 1 3 0 6       0 4 1 1 0 6
5    0 3 1 0 2 7       0 5 1 0 0 7
6    0 4 0 0 3 7       0 6 0 0 0 8
7    0 1 3 0 4 7       0 1 5 0 0 9
8    0 2 0 2 5 7       0 2 0 4 0 10
9    0 1 1 3 5 7       0 1 1 1 3 11
```

The left neighbor stays one until tick 4 and then zero through
tick 9 as the vacancy travels left through ones. On the right
the positive interval from \(l+2\) through \(l+K+14\) retains
at least its initial length minus t sites at its left end,
since a positive site with positive right neighbor stays positive.
In particular \(l+3\) stays occupied throughout. The exterior
sites therefore stay equal in the two copies through tick 9.
From tick 9 onward the differences are confined to the three
positive sites \(l,l+1,l+2\). All three stay occupied by the
same rule. The right neighbor is occupied so it depends only
on the support of the last differing pile, and the left neighbor
also sees only a support. This proves the claim by induction.

The [tests](test_rank_mask_localized.py) check both time directions.
This example uses arbitrary initial rows in the sector. It leaves
open stronger spreading rules specific to the packed lap and
bounds on the number of possible histories with the same exterior.
