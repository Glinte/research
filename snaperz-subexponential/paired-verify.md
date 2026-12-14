# A limit on linear checks of the individual gaps

Use the [rounded gap records](paired-gap.md) at even width
\(2m\). Each record gives the previous, current and next gap and
the free acceleration. Record zero gives the phase. Put the last
gap alone on the right, and all other gaps and the phase on the
left. A window ends at the update being tested.

**Packed example.** At width 16 one can copy seven consecutive
records of each gap from strictly earlier on the packed lap,
match the first six frames and all inputs to the last update, and
give an incorrect last update that passes **every** equation
\[
                 f(\text{left})+g(\text{right})=c
\]
valid on all earlier windows. The maps can use their whole side of
the seven frames and take values in any abelian group. This covers
any number of integer or modular linear checks with arbitrary maps
on single gap histories.

**General tapes.** For every \(L\ge2\) there is the same obstruction
with \(L+1\) frames at width \(2(L+5)\) if the equations are required
to hold on all legal paired tapes. The two sides of the incorrect
proposal are then taken from two other legal trajectories.

These statements concern checking the first error by equations
on the displayed histories. They leave open longer memories on
packed laps, tests using the source offsets or a clock beyond the
phase, and methods other than sums. The [gap counter](paired-gap.md)
uses an extra observation across this cut.

## Three correct windows

Write \((A,B)\) for a pair of whole sides. If the windows
\((A,D),(C,B),(C,D)\) are correct, adding the first two equations
and subtracting the third proves the equation for \((A,B)\).
Thus it suffices to realize those three windows and a fourth
whose inputs match \((A,B)\) but whose update differs.

Count from zero at the phased packed root and take frames
\(t-6,\ldots,t\). The last two gaps in the final frame are as follows.

| t | Window | Current | Next |
|---:|:---|:---|:---|
| 394 | target | 1, 1 | 2, 0 |
| 296 | \((A,D)\) | 1, 0 | 1, 1 |
| 90 | \((C,B)\) | 2, 1 | 1, 1 |
| 292 | \((C,D)\) | 2, 0 | 1, 1 |

The [checker](paired-verify-check.py) uses literal controlled
swaps to verify the whole-side equalities, including the free
accelerations, and that only the two indicated outputs differ
between target and proposal. All three source windows end before
the target window starts. At the final frame mark 6 should go
straight. All three source frames turn it. In particular its
blocking bit is one at 296 and zero at 90 and 292, while the
target needs zero. This also shows why the blocking bit itself
cannot be written as a sum of maps on these two sides.

## Construction for any length on legal tapes

Use the [walk rule](paired-history.md#the-binary-walks). Set
\(i=L+3\), \(m=i+2\), \(H=3i-2\). Start at time \(-L-1\)
with phase zero and marks at
\[
           0,1,x,6,8,\ldots,6+2L,y,
   \qquad x\in\{4,2\},\qquad y\in\{H+2,H+1\}.
\]
Each site is at most three times its zero-based rank. Take
frames \(-L\) through zero. The choice \((4,H+2)\) is the
target. The remaining choices \((4,H+1),(2,H+2),(2,H+1)\)
give the three correct windows in order.

At \(-L\), round the initial sites up to odd positions. The
even sites have incoming velocity \(+1\). For \(x=4\) mark
2 has gap two, and for \(x=2\) mark 3 has gap two. Denote
that mark by j. All gaps from \(j+1\) through i are one, and
\(H_i(-L)=H-L\).

Until time zero the last mark remains separate. Indeed mark i
can rise by at most one per tick. The last mark alternates
between y and \(y+1\) through time \(-1\), since it stays at
least four above mark i through \(-2\) and so reverses.
At \(-1\) it is at \(H+1\) for the smaller y and \(H+3\) for
the larger y, by parity.

The gap of two now propagates one mark to the right per tick.
The mark at this gap turns down and every later mark through i
continues up while its gap is one and it has no contact to
its right. Thus the next mark acquires gap two, with the
remaining gaps through i still one. This induction gives
\(H_i(t)=H+t\) through time zero in both cases. The gap of
two reaches mark \(i-1\) at zero for \(x=4\) and mark i at
zero for \(x=2\).

For \(y=H+1\) the last mark arrives at time \(-1\) moving down
with gap one and continues down to H. For \(y=H+2\) it turns
down to \(H+2\). Consequently the inputs at time zero have
\(g_i=1\) or 2 according to x and \(g_{i+1}=1\) or 0
according to y. Mark i turns down in exactly the three
source cases. Its path through zero is common to all four.
The left histories up to the update depend only on x and
the right histories only on y. With the same final turn
these dependences persist for the outputs too, giving the
three whole-side equalities needed for the argument.

In the target, mark \(i-1\) turns down, i continues up and
the last mark continues down. Switching just the middle step
changes the two next gaps from \((2,0)\) to \((1,1)\), as in
the packed example.

    python3 paired-verify-check.py
