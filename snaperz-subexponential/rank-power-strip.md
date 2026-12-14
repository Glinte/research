# A separation on eleven open columns

For the [collision clock bound](rank-power-clock.md) the new
test on repetitions can remove an exponential charge to
difficult joint factors. This holds even after imposing the
local strip equations, the alternating sectors, discharge
reflection and normalized contacts on eleven columns.
The example is an **open strip**. Its extension fails farther
left, so it proves no separation on packed laps.

## Rectangular pulses

Set \(m=2^v\), \(p=4m^2\), \(q=4m(m+1)\) and
\(N=4m^2(m+1)=\operatorname{lcm}(p,q)\).
On the N indices from zero put
\[
             X_i=[i\bmod p<m],\qquad
             Y_i=[2m\le i\bmod q<3m].
\]
The two bits cannot both be one by reduction modulo \(4m\).
Append the reversal of this list to itself. For each pair
use the [94-tick piece](rank-column-left.md#the-four-pieces)
with \(A=9-4X_i,\ I=Y_i\). All joins satisfy the equations
and the palindrome gives the discharge reflection by the
[finite check](rank-column-left-check.py). The scalar
[comparison test](test_rank_power_words.py) uses the same
two controls before appending the reversal.

Take all internal collision masks together with their cyclic
reflections. Each mask on the left depends piece by piece
only on X. Each on the right depends only on Y. Indeed off
a Y pulse the right data are independent of A, and on a
pulse A is nine. The central support is fixed. Each word
therefore has a depth-two description of constant width.
One level repeats constant pieces over a run, the next
repeats the period of at most three runs. Append the second
half in the same way. Reversal and rotation preserve a
constant bound by splitting once at the cut. In particular
the individual factor ratios are \(O(v)\) by binary doubling
and the grammar seam bound. Every interval passes the new
test at a constant width, with zero edits.

## What the older arithmetic test sees

At the center use the incoming collision bit B and outgoing
bit C. In each piece B at tick 18 reads X, since left hits
start at \(13+A\). At tick 17, C reads \(1-Y\) since
the early discharge on a Y pulse is at \(13+4\).

Take the first dyadic \(k\ge m^{5/2}\) in ticks. Consider
all length-k factors contained in the first half that start
on a piece boundary. For large v each recovers at least
q consecutive pairs of control bits. These determine both
starting phases, since one proper nonempty run of ones
per cyclic period yields a primitive word. Thus
\(\Omega(N)\) different factors occur and their ratio to
k is \(\Omega(\sqrt m)\).

Every such factor fails the
[arithmetic test](rank-mask-clock.md#which-alignments-cost-work)
at every budget \(b\le m^{1/8}\), even allowing annotations
with \(\operatorname{poly}(v)\) letters on the B reading.
The annotation need only retain B. To prove this, fix any
modulus \(f\le b\). Take the residue of the first observed
tick 18. Retain only the tick-18 observations in this
residue. The sample reads X every \(d=f/\gcd(f,94)\)
pieces. It spans \(T=\Theta(\sqrt m)\) complete p-periods,
possibly with trimmed ends. Intersecting one arithmetic
progression with this grid and renumbering always gives
one progression or the empty set.

For either bit value the sample positions with that value
require \(\Omega(\min(T,m/d))\) progressions to cover
without including the other bit. Indeed put \(s=m/d\).
There are \(\Omega(Ts)\) ones in runs of length \(O(s)\)
separated by gaps of length \(\Omega(ms)\). A progression
meeting two runs has step \(\Omega(ms)\), hence at most
\(O(T)\) positions. For zeros interchange the lengths.
There are \(\Omega(Tms)\) zeros, each run has length
\(O(ms)\), and a progression meeting two runs has at most
\(O(Tm)\) positions. Rounding the sample counts has no
effect on these bounds since \(d\le m^{1/8}\).

Whichever default annotated letter is chosen in the
residue, all positions of the opposite B bit would be
covered by \(O((b+1)\operatorname{poly}(v))\) progressions.
Each nondefault letter contributes at most \(b+1\) by the
gap-run requirement. This contradicts the preceding lower
bound for large v. In particular the old difficult-factor
charge stays exponential in v even using only the two
central masks. Extra readings preserve both the lower
bound and the failure of the arithmetic test.

This compares sufficient cost parameters. It does not give
a lower bound on the running time of every checker on
these inputs. In particular a separate argument that knew
the construction could use its large common residue
modulus directly.
