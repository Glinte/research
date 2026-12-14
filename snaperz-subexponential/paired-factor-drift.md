# Verifying one-sided predictions by bounded drift

Consider the [rounded gaps](paired-gap.md) on the first phased
packed lap of width \(n=2m\), starting with the packed root.
Write \(g_i=(H_i-H_{i-1})/2\) for \(1\le i<m\). At each tick
the individual gap record gives its preceding, current and next
values and the free acceleration \(a_i\) of mark i. A zero gap
is a contact. The following bits describe the contact on the
right of an interior mark \(1\le i<m-1\).
\[
      B_{i+1}=[g_{i+1}=0],\qquad G_i=[g_i\ge2]B_{i+1}.
\]
The event \(G_i=1\) means the contact was **nonblocking**. Even
without that contact mark i would reverse.

## A weaker condition on contexts

Partition the lap into at most K intervals for each interior
mark, with different cuts allowed. Use radius-L contexts of
single records. Add one optional coordinate to each side, the
number of earlier zeros of that gap modulo Q, for a power of
two Q. Use \(Q=1\) to omit this coordinate. Within one interval
keep times for which the whole context lies there. At each such
time join the context of gap i on the left to the context of gap \(i+1\) on the right,
marking the edge when \(G_i=1\).

**Test.** Can we select some vertices so each marked edge has
exactly one selected end and every unmarked edge has none?
Selection gives two bits \(d_i\) and \(e_{i+1}\) on the left and
right contexts respectively, with
\[
                        G_i=d_i+e_{i+1}.
\]
A selected left vertex necessarily has \(a_i=-1\), and a selected
right vertex has \(B_{i+1}=1\), since a nonblocking contact
reverses an incoming upward step. Isolated vertices can always be
omitted.

The earlier [component test](paired-verify-colors.md) suffices.
If the right contact bit is constant on a component, select just
the left ends of its marked edges. Otherwise the bit \([g_i=1]\)
is constant there, and one can select just the right ends. A
radius-L record context already reveals the corresponding
radius-L gap context. The new test can also handle components
varying on both sides. For instance a component with no marked
edges needs no selections at all.

**Theorem.** Let D bound one and the individual factor ratios of
the gap words, using distinct length-k substrings divided by k
without wrapping. If the test holds, the
[counter](paired-factor-drift.py) finds the period, midpoint bit
and physical pulse count in deterministic
\(\operatorname{poly}(n,D,K,Q,1+L)\) bit work from n alone.
Subexponential bounds on D, K, Q and L remain open.

## Why a wrong selection can pass locally

Apply the support restrictions on selected vertices to any
candidate block, including proposals containing errors. Define
\[
     r_i=a_i+d_i,\qquad q_i=B_i-e_i,\qquad
     \alpha_i=r_i-q_{i+1},\qquad
     X_i=g_i(t+1)-2g_i(t)+g_i(t-1).
\]
Set \(q_1=q_m=0,\ d_{m-1}=0\), and \(r_0=\alpha_0=a_0\)
using the alternating phase. The case \(m=1\) needs only phase.
Check the equations
\[
                    r_{i-1}+(X_i-r_i-q_i)+q_{i+1}=0
                    \qquad(1\le i<m).                         \tag{1}
\]
They hold on a true block with the desired selections, since
\(\alpha_i=a_i-B_{i+1}+G_i\) at interior marks and
\(X_i=\alpha_i-\alpha_{i-1}\). Each parenthesis uses just one
gap. The [sum verifier](carry-return-linear.md) therefore needs
only three separate grammars at a time.

Require the first frame of the block to be true. Check overlaps
of consecutive records and the free acceleration update exactly
as for the [gap counter](paired-gap.md#finding-the-free-acceleration-from-one-gap).
All proposed letters are copied from true histories. In particular
a zero gap has neighbors one on the time axis. For gaps at least
two the free acceleration alternates, starting at minus one on
entry from gap one.

At every contact \(B_i=1\), equation (1) gives
\(\alpha_i-\alpha_{i-1}=2\). Since \(\alpha_i\le1\) and
\(\alpha_{i-1}\ge-2\), the preceding acceleration is negative.
Two adjacent zero gaps are impossible. Indeed at a zero gap the
acceleration is \(1-q_{i+1}\ge0\), contradicting negativity if the
next gap is also zero. Thus at a contact \(\alpha_i=1\) and
\(\alpha_{i-1}=-1\), as required. This also handles the exterior
marks. The only possible deviation from the prescribed acceleration
given the proposed gaps and free signs is
\[
                  a_j=-1,\qquad d_j=1,\qquad B_{j+1}=0.        \tag{2}
\]
This **extra mark** gives \(\alpha_j=0\) instead of \(-1\).
At width ten the checker exhibits a two-frame proposal with an
extra mark on its last tick. The first frame at time seven is
correct, (1) passes and the last two gap outputs are wrong.

## A quadratic bound on how long an extra mark can survive

Reconstruct positions by setting \(H_0\) to the phase and summing
twice the proposed gaps, including the preceding and final outputs.
Write \(v_i(t)=H_i(t)-H_i(t-1)\). Equation (1) implies
\[
             v_i(t+1)=v_i(t)+2\alpha_i(t),\qquad
             v_i(t)-v_{i-1}(t)=2(g_i(t)-g_i(t-1)).
\]
The first velocities are true. Later ones need not be unit steps.

**Lower bound.** Every velocity stays at least \(-1\). Whenever
\(g_i\ge2\) and \(a_i=-1\), the incoming velocity is at least one.
Prove both by induction on time. For the latter assertion the first
frame is true. On entry from gap one use the gap increase and the
lower bound on the preceding velocity. Otherwise the preceding
free sign was \(+1\) while the gap was at least two. The actual
proposed acceleration then had to be \(+1\), since a contact to the
right would require acceleration \(-1\). This proves the second
assertion. To propagate the lower bound one needs only inspect
negative accelerations. They are all \(-1\). At a contact on
the right \(g_{i+1}\) just fell by one, so \(v_i=v_{i+1}+2\ge1\).
Else use the second assertion. The phase walk is immediate.

**Before any extra mark through rank j**, all walks up through j
still have unit steps. This follows by time induction. At a zero
gap the incoming velocity is \(-1\) by the gap decrease and the
upper bound on the preceding walk. At a gap of one a contact to
the right forces an incoming \(+1\) by the lower bound just proved.
At a gap at least two the sign matches the free rule on entry
and alternates thereafter. This argument allows arbitrary later
ranks to have extra marks.

After the first extra mark, follow at each tick the **least**
rank j with an extra mark so far, including this tick. While this
rank stays fixed, its outgoing velocity is at least one and
its gap stays at least two. Indeed at the first extra mark there
the incoming velocity is at least one and the acceleration zero.
The preceding rank still has unit steps, so the gap cannot shrink.
The next free sign is \(+1\), giving acceleration \(+1\), followed
by a sign \(-1\) giving acceleration at least \(-1\). Repeating
these pairs proves the assertion. When a smaller rank takes over,
the same proof starts afresh.

A single copied gap has \(0\le 2g_i\le3m\) by the legal tape
position bound. Consequently
\[
                  -3m(m-1)\le H_j-3mj\le1.
\]
At the tracked rank this quantity increases by at least one
per tick and weakly increases when changing to a smaller rank.
Thus the first extra mark can occur only in the final
\(3m(m-1)+1\) ticks. Before it the frame evolution is exact by
induction from the known initial state. The implementation uses
a slightly larger suffix of \((3m+3)m\) ticks, recovering its
initial state by access to the preceding verified records, and
replays it literally. This yields the exact first error.

## How to fit the selections

Build the context grammars on each offer by the
[seam construction](paired-verify-colors.md#learning-the-components-on-a-proposed-block)
using records in place of gaps. Padding gives every boundary
center an isolated edge. Larger contexts preserve a successful
test by projecting down to smaller ones. As before the preceding
and next gap and finite-state free sign preserve the polynomial
grammar bound.

For a doubling budget M take radius \(M-1\) and modulus M.
Attach the residue to each context by making up to M copies of
each context grammar rule, indexed by its incoming residue. Once
\(M\ge Q\), reduction modulo Q recovers the coarser counter,
up to the unknown initial residue. Starting from zero at a
block boundary is harmless. It just permutes the labels at the
kept centers inside any one true interval, separately on each side.

Start with separate unknowns for the left bits d and the
**complements** of the right bits e, using constants for
unsupported selections. Assign each unforced equivalence class
zero. Try (1) on the full proposed block. If an equation fails
at a frame, read every record there. Starting at the phase,
accumulate the \(X_i\) to find the required accelerations.
These uniquely determine the needed sums
\(d_i+e_{i+1}=\alpha_i-a_i+B_{i+1}\) at interior marks.
Reject as inconclusive if the terminal acceleration is wrong
or any sum is outside zero and one. For sum one, identify the two
unknowns. For sum zero, force the left unknown to zero and the
right unknown to one. Conflicting constants are inconclusive.

A failed trial enforces at least one new identification unless
it is inconclusive. The number of trials is thus polynomial in
the context grammar sizes. This procedure never needs to
enumerate simultaneous pairs of contexts. For any true block
obeying the test it finds a solution.

On inconclusive blocks, including failures of the record overlap
checks, use the same [adaptive bisection and doubling
budget](paired-verify-colors.md#bisection-and-the-radius-budget).
For \(M\ge\max(Q,L+1)\), a true inconclusive block contains a
partition cut or a lap seam. At each depth at most one visited
false block contains the first error. This gives the claimed cost
by the previous proof. A successful fit always gives the correct
prefix length after the literal suffix check, regardless of the
contexts used or the candidate length.

## Checks and measurements

    python3 paired-factor-drift.py
    python3 paired-factor-census.py 16 26 28 34 36 38 40 42
    python3 paired-factor-census.py --modulus 4 $(seq 6 2 48)
    python3 paired-factor-census.py --cap 500000 --mark 14 --modulus 512 50

The counter agrees with scalar counts through width 18, tests
independent changes to the gap source offsets, and detects the
extra-mark example even at the last of 134,217,737 compressed
frames. The [scanner](paired-factor-census.py) measures the
smallest radius for a single interval, and the number of intervals
at radius n. It reuses the [earlier gap scan](paired-verify-census.py).
For any mark a valid interval stays valid under restriction, so a
greedy longest-first partition minimizes the interval count.

The two radius columns use one interval. The middle column for
piece counts sets \(Q=1\) and radius n.

| n | Period | Radius at Q = 1 | Pieces at n | Radius at Q = 4 |
|---:|---:|---:|---:|---:|
| 16 | 466 | 5 | 1 | 5 |
| 26 | 4692 | 5 | 1 | 5 |
| 28 | 7520 | 9 | 1 | 9 |
| 34 | 8920 | 7 | 1 | 6 |
| 36 | 37586 | 214 | 3 | 19 |
| 38 | 15964 | 11 | 1 | 11 |
| 40 | 21606 | 16 | 1 | 16 |
| 42 | 185444 | 216 | 7 | 38 |

At width 34 the earlier condition requires radius 14 on raw gaps.
The new test needs seven records with \(Q=1\). These records
include the next and preceding gaps and the free sign.
For widths 36 and 42 two bits of zero-count residue remove
the need for the long windows at mark 9.

With Q equal to four, radius n works in a single piece for every
even width tested from six through 48. Width 50 is an exception.
At mark 14 on that lap of 439822 frames, radius 50 needs three
pieces for every power of two Q from one through 256. At 512 the
same mark needs just one. This is a measurement of one mark.
It leaves open the best simultaneous choice of radius, modulus
and piece counts at larger widths.
