# How many markings can one chain of pulls carry?

Take one [wall return](wall-cut.md), with arbitrary legal wall
address. Suppose its [pull tree](wall-schedule.md) is a chain
from cut \(d+1\) down to cut one. Record a 1 where the only
child has smaller through mass and a 0 where the mass stays
the same. Read from cut two **upwards**, omitting cut one.

**Exactly the words starting in 1 and avoiding 00 occur.**
For \(d\ge1\) there are \(F_{d+1}\) such words, with
\(F_1=F_2=1\). All occur at the same mass \(3d+2\), or at
any larger mass. Even with the additional boundary data below,
a single bare tree can have exponentially many marked versions.

This rules out a local argument bounding the number of marked
versions of a bare tree by a polynomial in the width across
all wall inputs. The examples are legal individual returns.
Membership on the orbit of the packed root is a further
condition. In particular there is no contradiction with
[recovering the marks by reflecting a whole packed lap](empty-forest.md).

## The constraint on adjacent marks

Use the [stack notation](wall-stacks.md). At mass M the
outgoing address is \(Q W_M i\). The mark on i is one
exactly when \(g(W_M i)>0\), by the idle part of the cut
rule and invariance of g under Q.

In fact at **any** nonleaf with mark zero the last child
has mark one. By the [child rule](wall-interior.md#indexing-the-physical-head-pulls),
all children then have mass M and the last child's outside
edge ends at an old address y. If \(g(y)=0\), the rule
would append a reduced child. Thus \(g(y)>0\). A leaf has
mark zero. On a chain the first recorded mark must therefore
be one and no two consecutive marks are zero. The count now
follows by the Fibonacci recurrence.

## Realizing every word

For a permitted word \(w_1\ldots w_d\), use the address
\(x_d=(2w_1,\ldots,2w_d)\). Let \(x_i\) be its prefix of
length i, \(M_0\ge d+2\) and
\[
             M_i=M_0+2\sum_{j=1}^i w_j .
\]
Each prefix is available at \(M_i\), since the first mass is
at most the length of its [code](peak-gap-code.md) plus one,
namely \(i+2+2\sum_{j\le i}w_j\). With \(M_d\) prescribed
one may take any \(M_d\ge d+2+2\sum w_j\).

* At digit 2 the positive-digit rule gives just the child
  \(x_{i-1}\) at \(M_i-2\). The outside duration D is two.
* At digit 0 the preceding digit is 2. Write \(x_{i-1}=(v,2)\)
  and \(M=M_i=M_{i-1}\). The first child is \(x_{i-1}\) at M.
  Its outside edge reaches
  \(y=(Qv,T_M(v)-2)\) in two ticks. Since \(M-2\ge B_v\),
  the final digit of y is at least \(g_v=g_{Qv}\). The high
  digit rule gives
  \[
               B_y=M-1,\qquad g_y=D_{M-2}(v)-1>0 .
  \]
  The child is therefore the last full child and there is no
  reduced child. The parent's D is four.

This realizes the entire chain. Its head countdown is \(M_0\).
The construction uses only digits 0 and 2, and all through
masses are even if the top mass is even.

## Even the two ends and the clock can agree

Start with the \(F_d\) permitted words of length d ending in
1. If \(g(x_d)>0\) append a zero digit. Otherwise append
digits 2 and 0. In the latter case the 2 is high and gives
a positive g. In either case the final zero is low, so the
resulting address i has \(g_i=0\). The extended mark words
still satisfy the chain condition. Take the common mass
\(M=3d+8\), sufficient even for the longer extension.

The last digit is 0 preceded by 2. The outside endpoint is
\((y,0)\) with y as above. Its last digit is low, so the
endpoint has birth M and g zero. Thus every top return has
\(D=4\), one spill, no idle ticks and elapsed time four.
The suffix action is identical for a fixed incoming pile
and tail by the cut rule.

Group by the final address length, digit sum and first mass
\(B_i\). There are \(O(d^2)\) groups. Within each, the cut,
bare tree, code length, incoming pile \(M-B_i+1\), outgoing
pile in the isolated wall, head countdown and the clocks above
all agree. Some group contains \(\Omega(F_d/d^2)\) distinct
marked trees. For example d equal to ten gives twelve at mass
38 with cut 12, digit sum 16 and first mass 24.

Run `python3 -m unittest test_wall_unary`. The
[tests](test_wall_unary.py) decode the addresses and recover
the children by physical sweeps, including all permitted words
through length eleven at the common mass and the smaller
word-dependent mass above.
