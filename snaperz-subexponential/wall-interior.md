# Jump over a wall interval using just the suffix

The [wall recurrence](wall-stacks.md) has an interior version.
A sufficiently long inactive interval between two addresses lets the
entire right address to follow its own smaller wall problem.
The [program](wall_interior.py) uses at most one smaller lap,
even when the interval contains many copies of it. For positive
digits on the right, one division and one rotation suffice.

At fixed initial address x, all k-digit **positive** extensions
of surplus at most d split into
\(\exp(O((d+1)\log(2+k/(d+1))))\) pieces, even when individual
digits are exponentially large. On any one lap they need at most
\(d+2\) jumps per piece. This is subexponential in k for
\(d=o(k)\). The number of initial addresses reached, including
those before the last zero, is still unbounded by this argument.

## Separate a pair of addresses

Use the [marker code](peak-gap-code.md) \(C_x\) with one more
one than digits, and write \(m(x)=|C_x|=1+|x|+\sum x_i\).
At mass M write \(e_x\) for the last positive phase at the
wall and \(y_x\) for its entry. Use birth \(B_x\), initial
duration \(g_x\), duration \(T_M(x)=M-B_x+g_x\), and the
outside clock \(D_M(x)\). Write
\[
 s(w)=m(w)+m(Qw)+g_w+1-B_w
\]
for the [scattering clock](orbit-method-wall.md#1-identify-the-positive-matching).
It is at least \(m(w)+g_w\), since \(B_{Qw}\le m(Qw)+1\).

For any two addresses x,w and digit \(v\ge0\), put
\(z=(x,v,w)\), \(\tau=v+m(w)\). Let \(L_x\) decode \(C_x\).
If \(\tau\le g_x\) then
\[
 B_z=B_x+B_w-1,\qquad
 e_z=I^\tau L_x\ \Vert\ e_w,\qquad R=M-B_x+1,             \tag{1}
\]
where \(e_w\) uses mass R. If also \(v+s(w)\le g_x\), then
\[
 g_z=g_w,\qquad Qz=(Qx,g_x-v-s(w),Qw).                    \tag{2}
\]

Indeed \(C_z=C_x0^v C_w\). For \(0\le t<g_x\), \(I^t L_x\)
ends in zero by the free-digit rule. Its next inverse gate
into the appended part does nothing. This gives (1) by decoding
the bits, the right side starting from empty. Under the stronger
hypothesis the same argument applies through the next \(g_w\)
free zeros, after which the right prefix ends positive. This
proves the duration assertion.

To prove (2) use the [shared particle](peak-gap-reflect.md#two-words-sharing-one-particle)
of rank \(B_x\) at mass \(M=B_z\), so \(R=B_w\).
The forward sweep from (1) evolves the two sides independently
for \(\tau\) ticks, since the *swept* left side ends in zero
each time. The shared rank is the first particle of the right
side. At time \(R-1\le\tau\), the first \(B_x\) particles form
\[
       I^\lambda L_x\Vert1=I^\lambda e_x,\qquad
       \lambda=\tau-R+1 .
\]
The contact reflection K samples rank j after \(M-j\) ticks.
For \(j\le B_x\) this is \(B_x-j\) ticks after the displayed
state. By particle causality one can omit all later ranks.
Hence this part of \(K e_z\) is
\(A^\lambda y_{Qx}=I^{g_x-\lambda}e_{Qx}\). For \(j\ge B_x\)
the sample takes place during the independent evolution, so
the right part is \(K e_w=y_{Qw}\). Count the shared particle
only once. Now advance \(g_w\) ticks to reach \(e_{Qz}\).
The remaining left exponent is
\[
       g_x-\lambda-g_w=m(Qw)+g_x-v-s(w).
\]
It is nonnegative, so the two sides have evolved independently
through this last step as well. Applying (1) gives (2).

## Independent laps

Under (1), take any run end \(e_{w'}\) reached in t ticks from
\(e_w\) at mass R. Whenever \(t+m(w')\le\tau\), the full state
at t is exactly the run end
\[
                 e_{(x,\,\tau-t-m(w'),\,w')}.
\]
This follows by (1) again. The terminal history over this
interval is precisely the smaller one. The procedure `jump` finds
the latest end satisfying this test. For each end at offset t
in the first lap of period p, add
\(\lfloor(\tau-t-m(w'))/p\rfloor\) full laps when nonnegative.
Stop even earlier if the time budget runs out. The count from
one right end w through the next \(w'=QW_R w\) is
\[
 \text{sweeps}=D_R(w)+T_R(w'),\quad
 \text{positive phases}=1+T_R(w'),\quad \text{runs}=1 .
\]
For example \(x=0^{15},v=317,w=(1,0,0),M=24\) gives 306
sweeps, 162 positive phases and 18 runs, returning w at digit 11.
Costs for the smaller wall tables are additional.

## Positive digits give a rotation

Suppose \(w=(u_1,\ldots,u_j)\) has positive digits. For
\(j>0\), the stack rules give
\[
 B_w=3+\sum u_i,\quad g_w=1,\quad Qw=\operatorname{rev}(w),
 \qquad s(w)=1+\sum (u_i+2).
\]
For the first digit use the empty address of birth 2 and
duration zero. Subsequent digits are high, and the previous
Q mate has positive ending, so \(D=2\). For the reversal,
induct on j. In the high-child rule apply the short W to
the reversed previous word at mass \(B_w-1\). This removes
\(u_1\) from its end, reverses the remaining prefix and appends
\(u_j\). The duration there is \(u_1\), so applying Q by
induction and appending \(u_1\) finishes the reversal.
For empty w the scattering formula still holds.

Under (2) put \(a=M-B_x-1-\sum u_i\), positive for nonempty
w and nonnegative otherwise. The right-hand successor rotates
the list \((a,u_1,\ldots,u_j)\) one place to the right by
the short W formula and reversal. Write \(a'\) for the new
first term. The physical clock increases by \(a'+2\),
the digit v decreases by \(a+2\), and the next step stays
inside (2) whenever the new digit is nonnegative. The empty
case is the [one-digit rule](wall-ports.md), with \(a'=a\).
One rotation through all places costs
\(M-B_x+2j+1\) in both clocks. Thus `positive_jump` divides
v by this quantity and rotates through the remainder.
The physical elapsed time is the decrease in v plus the
change in a. Subtract the run count to get positive phases.

## How many positive extensions need separate work?

Fix x, k and \(M=B_x+k+d\). For an extension of k positive
digits record its k costs \(c_i\), each the birth increase
minus one. Their sum is at most d. Call a digit low if it
is smaller than its parent's g. A low digit gives \(g'=0\),
so the next digit must cost at least one. Thus there are
at most \(d+1\) low digits. At all other places the digit
is uniquely \(g+c_i\).

At a low digit v let \(r=g-1-v\), and let l count subsequent
digits up to but excluding the next low one, or to the end.
Let C sum the costs of these l digits. When \(l>0\) the first
cost is positive. Form w from these costs, adding one to each
except the first. If \(r\ge 3l+C\), every prefix of this w
satisfies (2), since \(s(w)-1=3l+C-1\) for nonempty w.
Consequently this is exactly the sequence generated there,
ending at \(g'=1\) for \(l>0\), or zero for \(l=0\).
There can be no next low digit.

Record r at each low place, except that at the last one
reserve a single flag for \(r\ge3l+C\). In this case allow
all such v in one interval. The recorded r values have sum
at most \(3k+d\). Taking the costs, low positions, r values
and flag gives at most
\[
 2\binom{k+d}{d}
 \sum_{j=0}^{\min(k,d+1)}
       \binom{k}{j}\binom{3k+d+j}{j}
\]
pieces by stars and bars. This gives the bound at the start.

Each singleton needs one step. At a flagged piece use the
rotation jump until the next decrement would leave v
nonpositive. The final positive digit v is then in
\([1,a+2]\subseteq[1,d+2]\). Indeed if p is the prefix through
the digit just before v, then \(B_p\ge B_x+k-j-1\), hence
\(a=M-B_p-1-\sum u_i\le d\) by \(\sum u_i\ge j\).
The intervening states have the same fixed x and k and
positive extensions. Charge each traversal to its final state,
which belongs either to a singleton or to the indicated
bounded part of an interval, possibly after rotating w.
Distinct disjoint traversals on one lap have distinct final
states. This proves the claimed jump bound.

Run `python3 -m unittest test_wall_interior` for comparisons
with the stack recurrence and with ordinary sweeps.
