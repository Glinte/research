# Colex carries by the larger of two values

The [sortable permutation](sortable-sweep.md) gives another ordering
of the Catalan states. Its digits are the sites of the openings
matched to successive closings in the Dyck word. The full scan has
the desired period and terminal count. Stopping after a carry and
correcting only through width m gives a modified permutation.

Write n=m+d, p_j for ordinary packed periods, and let

    L(m,r) = sum lcm(p_(a_1),...,p_(a_r))

over all ordered compositions of m into r positive parts. Then the
modified period and terminal visits from the all-one state are

    P(m,d) = sum_(1<=r<=min(m,d+1)) r/(d+1) binom(2d+2,d+1−r) L(m,r),
    V(m,d) = P(m,d−1)                 for d>0.                  (1)

In particular deleting just the last correction gives

    P(m,1) = 2 p_m + sum_(j=1..m−1) lcm(p_j,p_(m−j)),
    V(m,1) = p_m.

For d>0 the [counter](carry_return_values.py) costs
poly(n) exp(O(sqrt(m))) bit operations from supplied periods through
m. Including literal discovery gives poly(n) (4^m+exp(O(sqrt(m)))),
subexponential if m=o(n). At d=0 the formula contains p_n itself,
leaving the ordinary counting problem open. The omitted corrections
are indexed by values of a permutation. The earlier
[carry counter](colex-carries.md) omits corrections at positions.

## 1. Gates indexed by pairs of values

Use one-based sites, values and digits in the proof. In a Dyck word
formed from runs of x_j openings followed by one closing at each
site j, label each opening by the closing b it matches. Write l_b
for the site of that opening. The order of labels on openings is
the 231-avoiding permutation. In particular l_b is the smallest
value following b in that permutation if any smaller value follows,
and b otherwise. Precisely l_b,...,b−1 among smaller values follow b.

The possible digits satisfy

    1 <= l_b <= b,       l_b <= a < b implies l_a >= l_b.        (2)

Indeed the enclosed openings use no earlier sites. Conversely take
x_j to be the multiplicity of j in the digits. Prefixes have
sufficient openings since l_b<=b. The stack pops the specified
opening at each step. After the first b−1 pops the opening matched
to b is above every later-closing opening already on the stack by
(2), ordering labels within one site from largest to smallest.
The terminal bit is [l_n=n].

For a<b let G_(a,b) swap values a,b if they occupy adjacent positions
and swapping preserves avoidance. It toggles l_b between a and a+1
when both choices satisfy (2). In one direction the only inversion
changed is that of a,b. In the other direction the inversion sets
at the two choices differ by one pair, so that pair must be adjacent
and exchange places. Gates on disjoint pairs of values commute.
Indeed the swap test for an adjacent pair depends on the sets of
values before and after the pair, unchanged by a disjoint swap.

At fixed a apply these gates in **increasing b**. They give exactly
the inverse physical gate on sites a,a+1. If x_a=0 then l_a<a and
every toggle is forbidden. Otherwise l_a=a. All labels above a
having digit a+1 are smaller than every label above a having digit
a, by (2). When x_(a+1)>0 only the largest label having digit a+1
can first move to a. It then prevents any later change. If
x_(a+1)=0 every label above a having digit a moves to a+1 in
turn. These are precisely

    (u,v) -> (u+1,v−1)       for u,v>0,
    (u,0) -> (1,u−1)         for u>0.

Run these scans at a=1,...,n−1. By disjoint commutations this
is also **increasing b**, within each b increasing a. Indeed the
two orders reverse only pairs (a,b),(c,d) with a<c<d<b. Call
the whole operation B, and the block at b the digit gate R_b.

## 2. Why B gives the desired counts

The inverse of B applies the ordinary physical gates from right to
left. Reversing the usual order preserves the primitive period and
terminal count at the packed root. To see it, start from the usual
order. Move the final block n−1,...,j to the front, then commute it
past the initial gates 1,...,j−2. This gives the next final block
n−1,...,j−1. Repeat from j=n−1 down to 2. Each block fixes the
packed root. If the current sweep is V U, with V this final block,
the new sweep is U V, conjugate by V. In the new coordinates the
terminal trace is shifted by one tick, since U does not touch the
terminal site. Inversion preserves both counts. Finally B takes the
packed root directly to the all-one state by the inverse gate rule.

## 3. Carry and correction

List digits from n down to 1, each in decreasing order. Given the
higher digits, at b the allowed interval for the next choice is

    max({1} union {l_c : c>b and l_c<=b}) through b.

Every choice extends to a valid word by taking the lower digits
equal to their indices. Thus, whenever these lower digits have
reset, the successive adjacent toggles in R_b decrement the digit
cyclically in precisely this interval. At its minimum it increases
all the way to b. In particular a forced digit propagates a carry.

Apply R_2 through R_n in order, stopping just after the first
nonreset output. If none occurs, finish the scan. This increments
the list index cyclically, starting at all ones. To recover B, for
each b in increasing order apply R_b only if some earlier digit is
nonreset. Each conditional operation is a permutation since R_b
changes only l_b. The modified scan defining (1) keeps these
corrections only at b<=m.

## 4. An independent product below the higher digits

Start with all digits through m reset. Hold the larger labels fixed
until the next carry through m. Put a boundary just before every
distinct site s in 2,...,m that occurs as a digit of a larger
label. This cuts the m lower labels into consecutive components.
Inside each component the allowable digits are exactly (2) in
translated coordinates. Indeed a boundary at s forces l_j>=s at
every s<=j<=m, and there are no other restrictions from the higher
digits. Thus R_2,...,R_m give independent copies of B on these
components, starting at their all-one states.

The simultaneous first return to reset takes the lcm of their
ordinary periods. On this final tick the carry increments the
higher list and leaves the lower digits reset. There is no earlier
carry through m, since the nonreset digit stopping a carry would
itself remain unchanged. Consequently the higher list runs exactly
once around its colex order, contributing one such duration per
entry. At d>0 a terminal visit means the highest digit n is n.
Deleting that digit leaves exactly the higher list with d−1 digits
and no change in any component. This proves the visit formula.

## 5. Multiplicity of the components

Fix a composition with r components. Suppose h of the higher
digits are at most m. These h digits are weakly decreasing by
(2). Their distinct values greater than one must be the r−1
specified boundaries. Allowing extra ones and repetitions gives
binom(h,r−1) choices. The remaining higher labels form h+1 gaps
of independently chosen Catalan words. A label in a gap cannot
reach back across a preceding small digit by (2). Conversely
the gap words impose no further restrictions on the small digits.

Let C(z)=1+z C(z)^2 be the Catalan series. Summing over h gives
the multiplicity at extra width d as the coefficient of z^d in

    sum_(h>=r−1) binom(h,r−1) z^h C(z)^(h+1)
        = z^(r−1) C(z)^(2r).

The Catalan convolution yields the coefficient in (1). When
computing the L sums, instead of visiting all compositions, take
one representative of each integer partition with multiplicities
t_j and use the factor r!/product(t_j!). The lcm is bounded by the
product of the component periods, at most 4^m. The number of
partitions is exp(O(sqrt(m))). For example at z=exp(−1/sqrt(m)),
the log of the partition series is

    sum_(k>=1) 1/(k (exp(k/sqrt(m))−1)) <= sqrt(m) sum_(k>=1) 1/k².

Bounding the coefficient introduces another factor exp(sqrt(m)).
The recursion adds an entire multiplicity at once, so its depth
is at most sqrt(2m) and all partial partitions together still
cost only a polynomial factor more.

## Reproduction

    from carry_return_values import count
    print([count(16, m) for m in (1, 7, 14, 15, 16)])

The pairs are (35357670,9694845), (9529298,2530739),
(28500,2808), (4626,225) and (466,2). Only the last is the
ordinary packed count. Run `python3 -m unittest carry_return_values_test`
for the gate orders and colex successor through width nine, all
modified counts through width eleven and direct composition checks.
