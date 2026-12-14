# Repeated subsequences in the visible counter

An occupied episode is a run of nonzero piles. The
[window counter](rank-product-windows.md) predicts the
histories needed to describe visible episodes separately.
It must check two product equations on these lists. Here
is a way to handle long intervals even when two operands
repeat on different periods. **The two summands can have
arbitrary patterns** within their existing grammars.

The [new counter](rank_power_windows.py) has the same cost
bound as the window counter for fixed repetition depth,
with a weaker requirement on difficult intervals. We can
also let the depth grow with n. The [open strip example](#an-exponential-change-on-the-open-strip)
shows an exponential change in the sufficient parameter
at one site. Growth estimates for the packed lap remain open.

## A sufficient bound

Use the [two visible checks](rank-product-windows.md#two-equations-and-two-schedules)
\(XY=D+C\), on the inverse packed lap including the root and
excluding the return. In one check X and Y are a hidden
episode bit and the starting right support. In the other
they are the initial wait and the adjusted discharge flag.
The schedules share the key
\[
                        K=(z,[m>1],[m^*>1])
\]
in the same chronological order. Here z is the preceding
gap and the two m values are durations in the two readings.

Take scale b, depth d and width W. An interval is easy if
any of the following holds for the equation under study.

1. It passes any [old test](rank-product-windows.md#the-bound)
   at scale b.
2. X and Y are each substrings of depth-d, width-W
   [nested repetitions](rank-power-words.md#the-promise-used-for-the-bound).
3. Choose a radius from 0 to b and an index modulus from
   1 to b. Group the entries by the K neighborhood of that
   radius and the index residue. Truncate the neighborhoods
   at the ends of the interval, retaining the lengths on
   each side. In each group separately, in list order,
   require either the [arithmetic test](rank-product-sum.md#the-bound)
   at b, including short lengths, or test 2. Different
   groups can pass different tests.

The choices in test 3 are common to one interval. No
modulus, radius, parse or repetition length is supplied.
Tests pass to subintervals. For test 3 the indices rotate
uniformly and each neighborhood newly cut short occurs
just once by the length on its truncated side. The other
positions of each group form a contiguous sublist of the
old group, since the affected positions form end margins.

For each site, check and dyadic k take the number of
distinct k-words of \((X,Y)\) having a difficult occurrence,
divided by k. Let R be the maximum of one and all these
ratios. As before, only the operands enter the words.
Take F to be the [prediction score](rank-flux-erasure.md),
equivalently up to polynomials the separate
[hit counts and support](rank-hit-counts.md).

**Theorem.** From n alone there is an exact deterministic
algorithm for the period, midpoint bit and physical pulse
count in bit work
\[
         \operatorname{poly}(n,F,b,R)\,
         2^{O((d+1)^2)}(nW)^{O(d+1)} .
\]
The exponents in the first factor are independent of d.
For example it suffices to prove
\[
         \log(FbR)=o(n),\qquad d=o(\sqrt n),\qquad
                   (1+d)\log W=o(n).
\]
With d fixed one can double the width along with the other
budgets. The Python entry point defaults to depth two.

    from rank_power_windows import PowerWindowVisible
    print(PowerWindowVisible().packed(19))
    # {'period': 936, 'epsilon': 0, 'pulses': 918}

## How to verify a filtered product

Run the [original scan](rank-product-windows.md#a-search-that-needs-no-certificates-on-subintervals)
unchanged up to the point where it would charge and split
a full block. First try the [power sum check](rank-power-sum.md)
on the two operands against the two independent summands.
If inconclusive, obtain the following four grammars by
projection from the existing schedule views.
\[
                        (K,X),\ (K,Y),\ (K,D),\ (K,C).
\]
The first three use the forward view. The last uses the
other view, exchanging the order of the two flags. Compare
the two projected K words exactly, skipping this test if
they differ. The original scan has already verified the
schedules within each view and all projections of numerical
values. These checks also suffice on incorrect proposals.

For each radius attach left and right contexts in the
individual grammars, retaining only K from surrounding
letters. This has polynomial cost even if applied to raw
annotated words before projecting. For radius r the number
of possible length-r contexts in a grammar with g rules is
at most \(gr+1\) by the seam bound. At most r shorter
prefixes and suffixes are needed. Cache a rule with its
two surrounding contexts. At a join use the children's
first and last r letters to update the contexts.
The number of possible labels is polynomial as well.

For one modulus cache a grammar rule with its incoming
residue. Its result is a dictionary from labels to filtered
words. Concatenate matching entries in order at a join,
shifting the phase for the second child. All four outputs
for a given label have exactly the same original indices.
Apply the arithmetic or power sum checker on those four
words. Any definite failure proves a false equation. Only
certify a partition when all groups pass. These operations
need polynomial work in the input grammars and scale times
the stated repetition cost, also when a trial fails.

Every easy block on a true prefix is thus handled at a
sufficient budget. By heredity the original charge proof
applies verbatim. Each charge except possibly the first
at length k accounts for k distinct difficult length-2k
extensions, disjoint from the other charges there. Earlier
copies need only the raw operands and a linear comparison
of the sums. Their schedules and partitions may differ.

The [visible prediction and refinement](rank-visible.md#cost-and-checks)
therefore require a scale polynomial in \(n,F,b,R\) for
fixed parse parameters d and W. The larger temporary
grammar tables do not enlarge the predicted words. Only
rules reachable from the supplied inputs need processing.
For uniformity interleave the runs for all depths through
\(2n+1\) and dyadic widths up to \(4^n\), with one scalar
run as in the [collision counter](rank-power-clock.md#uniformity).
The next larger dyadic width suffices. Widths above the
range are unnecessary since even literal true lists have
length at most \(4^n\). Greater depths already allow scalar
work in the displayed bound. The polynomial number of
interleaved runs accounts for parameter discovery.

## An exponential change on the open strip

Take the [rectangular pulse construction](rank-power-strip.md)
on eleven open columns, writing U and V for its two control
bits to avoid confusion with operands. Put \(m_0=2^v\).
In a list of \(N=4m_0^2(m_0+1)\) pieces take
\[
 U_i=[i\bmod 4m_0^2<m_0],\qquad
 V_i=[2m_0\le i\bmod 4m_0(m_0+1)<3m_0].
\]
The two bits are disjoint. Append the reversal as there.
All four [central episodes](rank-column-left.md#the-four-pieces)
in each piece are visible. In the amount check the first
entry has
\[
                         X=9-4U_i,\qquad Y=V_i.
\]
Indeed both right support bits around this episode are one,
so the flag is precisely the multiple-discharge bit.
The remaining three entries have fixed X and Y. Read the
strip cyclically or discard the first piece to remove any
end convention. Both operand lists have constant-width
depth-two expressions. Repeat a fixed four-letter word
over each run of a control, then repeat a period of runs.
The gap check has constant X. Thus the new difficult
charge at this site is one.

Consider the first dyadic \(k\ge m_0^{5/2}\) in **episodes**
and factors in the first half starting at piece boundaries,
omitting the initial piece. The control periods are primitive,
and each factor reads at least one full period of both.
Their least common multiple is N, so there are \(\Omega(N)\)
distinct pairs. All these intervals fail every old test for
\(b\le m_0^{1/8}\) at large v.

* At a modulus \(f\le b\), keep the residue of the first
  variable episode. Restrict further to variable episodes.
  These sample each control every \(f/\gcd(f,4)\) pieces.
  The [progression lower bound](rank-power-strip.md#what-the-older-arithmetic-test-sees)
  applies directly. Each bit value in either sample needs
  \(\Omega(\sqrt{m_0})\) progressions. Intersecting with
  the sampling grid preserves progressions. Neither operand
  can be arithmetic in this residue or constant up to b
  exceptions. This rules out both arithmetic tests.
* Both schedules have period four here. All gaps are 13
  and all durations are long, with both variable durations
  equal to 13. After appending the index modulo f, positions
  one \(h=\operatorname{lcm}(4,f)\) apart have identical
  neighborhoods of radius bh wherever these fit. In the
  interval with bh entries trimmed from both ends, all
  variable episodes in the chosen residue are joined in
  one component by steps of h. The trimming removes only
  \(O(b^2)\) entries. Both sampled controls still vary on
  this component. Neither schedule passes.

Thus the old difficult-factor ratio is
\(\Omega(N/k)=\Omega(2^{v/2})\) at this site. This is a
separation of sufficient parameters on the open strip.
It gives no lower bound for packed laps or for the actual
work of the earlier counter.

## Checks

The [tests](test_rank_power_windows.py) include a block
of \(2^{32}\) products checked without a split, a partition
requiring neighboring gap lengths, a partition requiring a residue,
disagreement of the projected keys, and an interior error
in the second summand. They compare packed counts through
width 12 and force both schedule views at width 15.

    uv run --frozen pytest -q test_rank_power_sum.py test_rank_power_windows.py
