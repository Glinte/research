# One boundary check for any stretch of two- and three-tick runs

The [adjacent-support counter](support-product.md) can ignore all
components whose positive length is below four, by adding one test
at the records that remain. For example, the
[width-39 obstruction](support-product-census.md#packed-measurements)
inside 23 identical records imposes no scale requirement here.
Across the 51 measured widths, a modulus of two and comparison scale
two suffice on every site.

    from support_boundary import Boundary
    print(Boundary().packed(15))

Use the same factor ratio D as in the product counter. This
[version](support_boundary.py) predicts just the adjacent supports
in the two time directions. Its cost from n alone is polynomial in
n, D and the new scale below. No asymptotic bound on these last two
quantities is known.

## Two pairs of marks

For a site other than the head, use the inverse packed lap including
the root as its first tick. Keep every maximal positive run of this
site, in order. The key \(C=(z,m)\) gives the length z of the zero
stretch immediately before the run and its positive length m. Write
b for the number of positive ticks of the run with positive left
neighbor and \(a=m-b\). Write \(\chi\) for the bit indicating at
least two discharges, with a discharge on each tick with an empty
right neighbor.

Call a record short when \(m\in\{2,3\}\). At a record of any other
length, take the maximal stretch of short records immediately
preceding it. Use the empty stretch if necessary. Let

* \(\ell\) be the length of its longest suffix with \(a=1\)
  throughout,
* d be the length of its longest suffix with \(\chi=1\)
  throughout.

The left pair can read \(\ell\) and the right pair can read d.
Write both as zero at short records. Form two pairs of marks per
record.

| Length | First pair | Second pair |
|---|---|---|
| 1 | \(0,0\) | \(\ell,1\) |
| 2 or 3 | \(0,0\) | \(0,0\) |
| At least 4 | \(b-1,\chi\) | \(\ell,[d>0]\) |

**Condition.** At each site and separately for each pair of marks
choose \(1\le q\le L\). Augment the key by the record index
modulo q. Join distinct indices j and k if their neighborhoods of
radius \(L|j-k|\) in these keys are present and identical, including
the endpoints. In every connected component with \(m\ge4\), require
at least one of the two marks constant. Different components may use
different marks. No other components need checking, by the table
and the fact that m is common to every vertex in one component.

**Result.** With this condition the period, midpoint bit and pulse
count cost deterministic \(\operatorname{poly}(n,D,L)\) bit work.
At \(m\ge4\) this condition adds the second pair to the earlier
one. One can try both criteria at a site and accept either proof of
the original transfer equation. There is no assumption that the
second pair is cheap in general.

## Only the right end matters

A positive run has \(b\ge1\). Since positive a is a full zero
stretch to the left, [a cannot be two](gap-transfer.md#restrictions-from-the-preceding-cell).
Thus on every short record, \(a\in\{0,1\}\). Write u and w for
the right support at the first positive tick and just after the
last positive tick, respectively. The
[backwards formula](support-repeat.md#a-backwards-rule-independent-of-the-period)
gives
\[
                  \chi=a(1-w),\qquad 1-u=\chi .
\]
The right support persists while the center is empty, so w of one
record equals u of the next. Read a stretch from right to left.
If the incoming w is one all marks are zero. Otherwise the ones
are exactly the final \(\ell\) records. At a following singleton
the incoming bit is zero since that singleton discharges. Hence

1. Each short stretch has \(\chi\) of the form \(0^*1^*\).
2. At its following record, the product of the second pair equals d.
3. At a truncated right end it is sufficient to check that the
   final d is zero or equals the final \(\ell\). At the end of the
   complete lap the two lengths are equal by the empty right
   neighbor at the returning root.

These three checks, together with the range checks on a, force
every short record with \(\chi=1\) to have \(a=1\), even in a
proposal that has not been verified. This implication suffices for
the next step. It is important to check the order of the zeros and
ones. A test just on the final lengths could miss a stray one.

## Verification and discovery

Use the [product identity](support-product.md#turning-the-discharge-check-into-a-product)
for a completed run with r discharges. It requires
\[
              (b-1)\chi + [r>1]q_r - [r>1]\gamma_r=0,
\]
where \(q_r\) is the amount sent at the final discharge from
the reflected pair, and \(\gamma_r\) counts the consecutive
11s immediately before that discharge in the ordinary pair.
After the preceding checks the first term equals the product
of the first pair from the table plus the **single right operand**
\([m=3]\chi\). Indeed at m one the mark vanishes. At m two or
three a marked record has \(b=m-1\). The identity at all lengths
therefore uses one product plus three separate summands. The
second test uses the product of the second pair minus d.

Apply the [compressed product procedure](support-product.md#checking-a-product-on-separate-grammars)
to both equations. A certificate of both forces the original
equation, so soundness follows from the same
[pair verification](support-mirror.md#matching-a-proposed-packed-prefix),
including the check on an unfinished positive run. The two
equations and every preliminary check hold on genuine prefixes.
Taking a prefix does not change marks at records retained in the
table, since both lengths look only backwards. The final loose
stretch is checked separately. Consequently [scale doubling](support-product.md#discovering-the-scale-and-the-lap)
works unchanged. A failure at too small a scale loses at most one
extra literal step before doubling, and either product may use
any phase up to the trial scale.

To obtain the new grammars, scan one record list at a time.
On the left a passing letter is short with \(a=1\). On the right
it is short with \(\chi=1\). Passing letters output zero and add
one to the trailing count. A nonpassing letter emits that count
if it is not short, otherwise zero, and resets. On the right
reject a nonpassing short letter if the count is positive.
Every output also keeps its own key C.

Each rule stores the initial passing stretch, the first reset if
present, the output grammar after that reset, and the final count
after a reset. Only the first reset can depend on the input count.
At a grammar join, combine initial stretches if the left child has
no reset. Otherwise feed the left final count to the first reset
of the right child by adding its initial stretch length, skipping
the reset step if the right child has none. This needs a bounded
number of grammar operations per rule, with counts of \(O(n)\)
bits. No table indexed by the value of \(\ell\) or d is needed.
The [tests](test_support_boundary.py) include a switch within
\(2^{36}+1\) identical keys and an incompatible switch displaced
by one record.

The same argument permits any fixed set of key letters with
\(m>1\) and \(a\le1\) throughout in place of lengths two and
three. The left scan must check this last restriction. Use
\((m-2)\chi\) for the right summand on the selected set.
The implementation takes the two lengths which guarantee
the restriction without any extra hypothesis.

## Literal measurements

Use [the scanner](support_product_census.cpp) with the boundary
option. At a given modulus q the reported scale is the maximum
over both pairs, using the same q everywhere. A witness is
for whichever pair attained this maximum. The graph algorithm is
[unchanged](support-product-census.md#computing-the-least-scale).
The [independent tests](test_support_boundary_census.py) also
replay the first remaining unphased failure. At width 35, site
23, one-based records 27163 through 27166 all have key \((1,4)\),
with b values \(1,3,1,1\) and discharge bits \(0,0,1,1\).
The central edge fails at scale one.

On widths 1 through 46, 48, 50, 52, 56 and 69, there are 1,305
receiving sites. Each table entry counts sites by their minimum
scale with q fixed.

| q | Scale 1 | Scale 2 | Scale 3 | Scale 4 |
|---:|---:|---:|---:|---:|
| 1 | 1206 | 88 | 10 | 1 |
| 2 | 1291 | 14 | 0 | 0 |
| 5 | 1305 | 0 | 0 | 0 |

Thus the joint budget L for scale and phase modulus is one at
1,206 sites and two at 99. Without the boundary reduction the
[previous census](support-product-census.md#packed-measurements)
needed budget three at 16 sites. These measurements used the
entire laps. The counter needs none of their values.

    g++ -O3 -std=c++17 support_product_census.cpp -o /tmp/support-census
    for q in 1 2 5; do
        /tmp/support-census --phase "$q" --boundary --sites $(seq 1 46) 48 50 52 56 69 |
            awk '{s[$4]++} END {for (i=1;i<=4;i++) print i,s[i]+0}'
    done
    python3 -m unittest test_support_boundary test_support_boundary_census
