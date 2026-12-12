# Which scanner codes can occur on erodible cycles?

A [ternary scanner](frontier-counter.md) realizes a long
period on a silent Catalan cycle. Here are constraints on
two possible ways to use such a device on erodible cycles.
The second concerns a separate implementation by
[compatible lifts](two-cut.md).

## Forced surplus before the first zero

Use the [head-one code](frontier-rotation.md)
\(w=(w_0,\ldots,w_{n-2})\) at width and mass \(n\ge3\).
Thus the physical word at this phase is
\[
 x=(1,w_0+1,I K(w[1:])).
\]
The triangle is \(K(a,v)=(a,I K(v))\), with \(I=A^{-1}\).
The code has length \(n-1\) and mass \(n-2\), so a zero
is present.

**Proposition.** If the first zero has index \(j\ge2\),
then every physical phase has strictly positive surplus
at every cut \(2,\ldots,j+1\). Its [erasure core](eroding-prefix-invariant.md)
therefore has width at least \(j+2\), a sharp bound.
Otherwise the first zero alternates between slots zero
and one. This latter case is necessary and sufficient for
cut two to make contact. In particular every erodible
cycle must be in the latter case.

The code update preserves the first zero at \(j\ge2\) by
the rotation theorem. For any list starting with \(l\)
positive entries, its first \(i\) entries have sum at
least \(i\) for \(i\le l\). This prefix property persists
through \(K\) and \(I K\). Indeed \(I\) preserves the
whole set of words with these prefix lower bounds,
since the forward sweep preserves them and the fixed-mass
set is finite. For \(K\) induct on the remaining positive
prefix and use the same property of \(I\) on the suffix.

At a head-one phase the displayed formula now gives
surplus at least \(w_0\ge1\) on all indicated cuts. The
next physical word is
\[
 (w_0+2,0,K(w[1:])).
\]
It too has surplus at least \(w_0\) on these cuts.
At most one unit can leave any prefix per sweep. There
are just \(w_0\) further sweeps before the last step back
to head one. This covers the full cycle. The
[contact criterion](periodic-contact-transfer.md) gives
the core bound. It is attained at every \(j\ge2\) by
\(w=(1^j,0)\), a fixed code by the terminal-zero rule.
The decoded word satisfies the prefix bounds above and
has the correct total. Its period is three.

If the first zero has index zero or one, the other of
these two entries is positive. Two initial zeros would
decode to the forbidden physical prefix \((1,1,0)\).
The rotation theorem gives the alternation. At \(w_0=0\)
the first two physical cells are both one, proving contact.
This proves the proposition.

Thus changing only a long scanner's controller or the
tail *after* a fixed internal zero cannot yield an erodible
cycle as long as it keeps even two positive leading
letters in the code at one head-one phase. This applies
even if a more elaborate tail can make the terminal
cell positive. At the allowed front zero the two-step
map on \((0,a,b)\) is exactly
\[
 (0,R(a,G_2 b)),\qquad \text{clock }a+4
\]
using the notation of the rotation theorem.

## Propagation through a compatible block

For \(k\) added particles take the active state
\(y_t\in\mathcal C_{k+1}\) and input \(b_t\) the new lower
terminal bit at step \(t\). Recall the partial permutations
\[
 y_t=T_{b_t} y_{t-1},\qquad T_1=A,\qquad
 T_0(1,z)=(1,A z).
\]
The observed upper terminal bit is \(e_t=(y_t)_{k}\).

**Reversal.** \(J=D A\) conjugates each \(T_i\) to its
partial inverse. This holds for \(T_1\) by ordinary
reversal. The [shared-particle reflection](peak-gap-reflect.md)
at rank two fixes the domain with head one and gives
\(J(1,z)=(1,D z)\). This proves the \(T_0\) identity.

**Endpoint observation.** Every endpoint \(y_t\) determines
\[
 e_{t-i}=(I^i y_t)_{k},\qquad 0\le i<k,
\]
independently of the past inputs. To see this, \(T_0^{-1}\)
and \(T_1^{-1}\) from the same head-one row differ only
in whether the last inverse gate is performed. That gate
moves only the second particle. The inverse particle rule
then propagates a difference affecting ranks up through
\(h\) to ranks at most \(h+1\). After \(i\) inverse steps,
differences from ordinary inverse motion affect at most
the first \(i+1\) particles, leaving rank \(k+1\) unchanged
for \(i<k\). The formula also holds for a finite trajectory
at all available indices.

Consequently the reversed trajectory \(y'_t=J y_{-t}\)
has input \(b'_{t}=b_{1-t}\) and output
\(e'_t=e_{1-k-t}\). The relative delay of \(k\) follows
from the terminal-particle formula for \(D A\).

## A restriction on copying the trit rule

Suppose each letter \(c\) of an alphabet has a distinct
binary input word \(W_c\) of common length \(l\). At the
start of each block the active state is \(s_x\) for a
stored letter \(x\). Assume every control block \(W_c\)
takes \(s_x\) to \(s_{f_c(x)}\) and emits \(W_x\), with
one fixed timing offset \(h\) on the output. Thus output
time \(t+h\) carries the letter bit for input time \(t\)
within the block. The claim is required for arbitrary
streams of control letters. Assume the \(f_c\) are
permutations, so arbitrary active states may also be
preceded by enough blocks.

**Theorem.** For any \(h\ge1-k\), the map \(c\mapsto f_c(c)\)
must be injective. In particular the ternary rule
\(f_0(x)=x+1\bmod3,\ f_1(x)=f_2(x)=2-x\) cannot be
implemented in this way, since \(f_0(0)=f_1(1)=1\).
With output \(W_{f_c(x)}\) in place of \(W_x\), the
same obstruction applies when \(h-l\ge1-k\), including
zero offset whenever \(l<k\).

Indeed if two diagonal choices \((c,c),(d,d)\) have
the same final state, continue both by identical controls.
The entire future active trajectories coincide. Work
backwards through the given block. At its final tick
\(t\), input \(b_t=e_{t+h}\) since the emitted letter
equals the input. This right side agrees in the two
histories. For \(h\ge0\) it is a common current or future
output, and for \(h<0\) it is a common endpoint observation.
With equal input bits invert the same partial permutation
to obtain equal preceding states. Continuing recovers the
whole word identically, forcing \(c=d\). Emitting the
new letter at offset \(h\) is emitting the following
block's old letter at offset \(h-l\), proving the last
claim.

The [tests](peak_gap_scanner_test.py) check the surplus
intervals on every Catalan cycle through width nine and
both active-state identities over all allowed transitions
through active width eight.
