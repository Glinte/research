# One pair for the last discharge

The [visible counter](rank-visible.md) can charge the last
discharge test to **difficult factors of a single pair**.
One letter of this pair comes from the visible episode ends,
the other from the collisions at the next site. Both alphabets
have size \(O(n)\), even for arbitrarily long episodes.
The [implementation](rank_visible.py) keeps the previous
options and tries this one if they exhaust their budgets.

## Two readings

Use the [amount checks](rank-visible.md#amounts) at a
nonhead site of even width n. On each completed visible
episode write a for the number of initial ticks without a
left hit, b for the remaining ticks, and s for the number
of discharges. At discharge i let \(\gamma_i\) count the
right collisions since the preceding discharge or birth.
Let \(q_i\) be the proposed amount sent.

For \(s>1\) set

\[
  D=1+\sum_{1<i<s}(1+\gamma_i)
   =1+\sum_{1<i<s}(1+q_i),\qquad
  W=D+2\gamma_1,\qquad W^*=D+2q_s .
\]

The two formulas for D agree by the interior checks. The
episode length gives \(a+b=D+\gamma_1+1+\gamma_s\).
Consequently

\[
             W+W^*-2a=2(q_s+b-1-\gamma_s).
\]

The right side vanishes precisely when the last discharge
test passes. With \(p=2n+1\), reduce \(a,W,W^*\) modulo p,
writing the residues as \(z,u,v\). It suffices to check
\(u+v=2z\bmod p\). Indeed the incoming, outgoing and transfer
checks ensure \(1\le b<n\) and \(0\le\gamma_s,q_s<n\).
The expression in parentheses has magnitude below p and p
is odd. This argument applies to false proposals too.
For \(s=1\) set \(u=v=-1\) and allow any z. Reject a lone
sentinel in either reading.

These are three separate grammar operations. Reduce a on
the visible Ends. For u scan the right discharge weights
\(1+\gamma_i\), treating the last weight as zero. Start
with \(1+2\gamma_1\) at a nonfinal first discharge, add
interior weights and emit the residue at the drop. For v
scan the transfer weights \(1+q_i\), starting with one,
adding interior weights and adding \(2q_s\) at the drop.
Both scans emit the sentinel on a sole discharge and emit
nothing for an unfinished episode. Only the residues and
a fresh state are needed. The existing exact tests for a
and the reflected length remain in force.

## Cost on the packed lap

Use the [finite alphabet scanner](rank-disjoint.md#arbitrary-local-constraints-on-a-fixed-number-of-words)
and its definition of easy. Suppose that at every dyadic k
the full visible list at this site has at most \(Lk\)
different **difficult** length-k factors of \((z,u)\) at
scale L. The last discharge check on every true prefix then
succeeds at any scale at least \(\max(2L+1,L^2)\).
Thus the [visible theorem](rank-visible.md#the-bound) can
include this L among the options for that check at each
site. Growth of the new parameter on packed laps is open.

First, on genuine completed episodes either pair
\((z,u)\) or \((z,v)\) determines the whole triple.
The sentinels occur together, and otherwise the missing
letter is given by the congruence. On a true packed lap
[reflection](idle-history.md#reflection-supplies-the-transfer-amounts)
reverses the discharge list, exchanging \(\gamma_i\) and
the reflected transfer amount. It preserves a, visibility,
the number of discharges and D. Hence \((z,v)\) is
the exact reversal of \((z,u)\). Reversal preserves
arithmetic eligibility, so the two pairs have equal
difficult factor counts. No reversal of a prefix or
of a proposed word is assumed by the algorithm.

Next consider a triple factor whose two pair projections
are easy at L. Lengths through 64 are immediate. Otherwise
take the least common multiple of the two witnessing
moduli, at most \(L^2\). In each refined residue keep
the default letter of the corresponding old residue for
each input. Every other occurrence list was a singleton
followed by at most L finite progressions in increasing
order. Restriction to one refined residue cuts each
progression to another progression or the empty set.
There are at most L internal constant gap runs and at
most L connecting gaps. Thus the triple is easy at the
stated scale.

Every difficult triple therefore projects to at least
one difficult pair, and each such pair has at most one
lift on genuine words. This bounds the number of difficult
triples by \(2Lk\). The bound passes to prefixes, which
use only complete episodes. The [scanner proof](rank-disjoint.md#a-bound-for-the-whole-word)
now applies, with polynomial bit cost also on incorrect
proposals. The verifier checks the actual three readings
on all proposals.

The [tests](test_rank_visible.py) force this fallback at
width 14, check both reversals and exercise a single
episode with \(2^{40}\) interior discharges. They reject
a transfer change preserving both the total and the
interior amounts.

    python3 -m unittest test_rank_visible
