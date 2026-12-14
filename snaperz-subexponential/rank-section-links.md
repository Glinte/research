# A second gap state across opposite doubles

Use the [opposite double discharges](rank-section-double.md)
at a site j in the alternating sectors, with three initial
ticks without a left neighbor and isolated vacancies. Write
P for a double changing gap state two to one and Q for one
to two. Write S for a sole discharge. Use h and b for the
entering pile and number of final left collisions.

On a cyclic list containing a double, the
[gap-state rule](rank-gap-return.md#a-transition-determined-by-the-common-key)
gives pairs PQ separated by strings of S of arbitrary
nonnegative length. Analyze a segment
\[
                    P\,Q\, S^{L-1}\,P'\,Q'.
\]
Call the portion from Q to \(P'\) a link of length L.
Let \(H=h_Q\) and \(B=b_{P'}\). By the
[spacing theorem](rank-section-double.md), either both are
two (low) or both exceed two (high).

## The comparison

Each PQ pair produces an episode at \(j+2\) beginning on
the drop tick of P and ending **two ticks before** the drop
of Q. It has three initial ticks without a left neighbor,
entering pile \(h_P\) and \(b_Q\) left collisions. Indeed
the second discharge of P sends zero and its first sends
\(h_P+1\) to \(j+1\). That pile collides immediately and
drops just before P, sending \(h_P\) to \(j+2\). The first
discharge of Q starts the next run of \(j+1\), of length
\(b_Q+1\).

Read the gap state of \(j+2\) **just after** this episode
and **just before** the episode from \(P'Q'\). Thus the
state is two when \(j+3\) is occupied, otherwise it is
the support of \(j+4\). There may be intervening episodes.
Nevertheless the two readings agree. The table gives
necessary restrictions on the common state.

| Link | Common state | Extra condition for a state below two |
|---|---|---|
| Low, \(L=1\) | 0 or 1 | |
| Low, \(L=2\) | 2 | |
| High, \(L=1\) | 0 or 2 | \([H>4]=[B>4]\) |
| High, \(L=2\) | 1 or 2 | \(H=B=4\) |
| High, \(L=3\) | 1 or 2 | \(H,B>4\) |
| High, \(L\ge4\) | 2 | |

Consequently on a cyclic list either

1. every link has length one and at **every** episode t
   \[
                        [h_t>2]=[b_{t+1}>2],                  \tag{1}
   \]
   or
2. no two consecutive low links of length one occur.

Indeed between the equal readings at a link, and the next
such pair, the single PQ episode at \(j+2\) preserves the
class zero or positive. If zero occurs then all links have
length one by the table. The Q to \(P'\) comparison in
(1) follows from the spacing theorem, and the P to Q
comparison from the state-zero rule at \(j+2\). Otherwise
a low link of length one has state one, so the next PQ
episode must change it to two. The argument works on finite
chains as well, wherever the indicated links and episodes
are complete.

## Deriving the table

Between the two ordinary runs at \(j+1\) are the L selected
runs of the [spacing proof](rank-section-double.md#the-selected-runs-just-to-the-right).
Their entering piles and collision counts are the two lists
\[
   (2,h_1+2,\ldots,h_{L-1}+2),\qquad
   (b_1+2,\ldots,b_{L-1}+2,2)
\]
where \(1,\ldots,L-1\) index the soles. Each run has one
initial tick without a left neighbor.

**Low.** Each selected run starts with empty right neighbor.
At \(j+2\) subtract one from each entry in both lists to
obtain ordinary runs. For \(L=1\) this gives a singleton
which needs \(j+3\) empty and leaves it empty. The support
at \(j+4\) persists. For \(L=2\) the first ordinary run
lasts longer than one tick and the last enters with more
than one, forcing \(j+3\) present at both readings. Larger
L is excluded by the spacing theorem.

**High.** Each selected run starts with positive right
neighbor and has a sole discharge. This gives \(L+1\)
selected runs at \(j+2\) with entering and collision lists
\[
   (H-2,2,h_1+2,\ldots,h_{L-1}+2),\qquad
   (b_1+2,\ldots,b_{L-1}+2,2,B-2).
\]
The two outside entries come from the ordinary runs at
\(j+1\). Each wait is one, so the starting support of
\(j+3\) is constant across this list, including its two
outer gaps. If positive, both readings are two.

Otherwise use the [absent-start test](rank-column-delay.md#two-possibilities-on-the-right).
For entries \(u_r,v_r\) of the entering and collision
lists, \([u_r>2]=[v_{r+1}>2]\) on each adjacent pair.
At the two ends the supports of \(j+4\) are
\([v_1>2]\) and \([u_{L+1}>2]\), both equal to
\([L>1]\). For \(L\le3\) direct substitution gives the
last column of the table. For \(L\ge4\) the second
entering count is two but the third collision count is
larger, which is impossible.

## Applications

* In the [second stop obstruction](rank-section-second-stop.md)
  let r be the absent-start site with delay \(\delta\).
  At \(j=r+2\) the two counts are \(M_{i-\delta-1}-3\)
  and \(m_i-3\). Thus (1) would require
  \(U_i=V_{i-\delta-2}\), again excluded by the forbidden
  marker pattern on a periodic list containing the branching
  block. In particular any cyclic resolution by doubles
  there must obey the second alternative.
* In the delay-thirteen all-six schedule at 30 the large
  entering count occurs at 12 and the large collision count
  at zero modulo 73. Thus (1) fails. Suppose a section has
  P at zero and Q at 12. Between those two Q positions
  (one and 12), the link steps have sizes \(L+1=2,3\),
  since all those links start low. They sum to eleven and
  two steps of size two cannot touch. Hence exactly one
  step has size two and three have size three.

The [check](rank_section_links.py) verifies the readings
on packed laps through even width 38, including both
low possibilities and high links of lengths one and two.
The table gives necessary conditions. It leaves periodic
closure with isolated short links open.
