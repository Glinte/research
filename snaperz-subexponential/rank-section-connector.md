# How many section bits are forced by the packed opening?

Use the [open prefix](rank-section-root.md) with q complete
piles, starting from the packed root of mass n in inverse time.
Write \(P_i(t)\) for the mass before site i and require
\(i\le P_i\le n\) at all retained cuts. At even n call the
prefix native if the alternating pair rules hold, including a
positive exterior bit whenever \(q+t\) is even and the last
pile is positive. Write \(M_{17}=[x_{16}>0][x_{17}>0]\).

**Exact first possible disagreement.** At even \(n\ge2^{20}\),
compare a native open lap against the actual packed lap of the
same width. The earliest possible difference in \(M_{17}\) is

| Retained piles q | First possible tick | Section start | Offset in B |
|---:|---:|---:|---:|
| 63 | 1904 | 1872 | 16 |
| 64 through 125 | 439354 | 439322 | 16 |

These bounds are attained even requiring first return through
all ones and all retained rank reflections. In the second row
the first **935 complete section masks** are forced. Those
935 masks are compulsory even without parity.

**The original program fails immediately past its boundary.**
In the [63-site program](rank-section-root.md#a-program-from-the-root-to-a-periodic-continuation),
at tick 63 the last pile is one and the first omitted pile
would have to be \(n-63\). Those 64 piles already use the full
mass. Even in a 64-pile open extension the next exterior bit
must be zero, since a collision would increase \(P_{64}\).
Thus site 63 empties at tick 64. The program requires it
occupied, and site 62 then has pile one, making the error
visible in the retained row at tick 65. Through row 64 the
actual packed opening does realize the first 63 piles.

The second row of the table uses a replacement program. It
extends the [exponential factor examples](rank-section-root.md#what-survives-the-return-test)
to 125 retained piles with the same lower rates. These are
still open examples. They leave the right suffix unresolved.

## A bound for every retained cut

Let \(d_i\) be the step when the
[all-ones eroder](eroding-prefix-invariant.md) started at
\(1^q\) deletes site \(i-1\). These times are finite by
erodibility. Set \(e_q=0\) and compute downwards
\[
 e_i=\max(1,e_{i+1}+2-d_i+d_{i+1}),\qquad H_i=d_i+i+e_i .
\]
Use the same H formula at q. In the native version take
\(e_q=q\bmod 2\) and replace the 1 in the maximum by
\(2-(i\bmod 2)\).

**Theorem.** For any infinite open path subject to the given
bounds, \(P_i(t)\) is forced for \(0\le t<H_i\).
Only the initial values at \(t<i\) depend on n. Also
\[
      P_i(d_i+i-1+s)=i+s \quad (0\le s\le e_i).                \tag{1}
\]
The bound at q itself needs the stipulated bit rule when using
the native formula.

Use the [crossing clocks](crossing-duality.md) on cuts,
\[
 Q_i(t)=t-P_i(t),\qquad T_i(k)=\min\{t\ge0:Q_i(t)\ge k\},
                           \qquad k\ge0 .
\]
The initial advancing pile at t has mass \(n-t\) up to
\(t=q-1\). At the final step of this ramp the exterior
bit is forced zero by the mass bound. Thus \(T_i(0)=i\).
The differences \(Y_j(k)=T_{j+1}(k)-T_j(k)\) form a row
of q ones at zero and evolve by an ordinary sweep with a free
last gate, by the [open crossing rule](rank-section-root.md#completing-an-open-path-by-reflection).

The usual [prefix coupling](eroding-prefix-invariant.md#2-prefix-coupling)
therefore applies. Through \(k=d_i-1\), the eroded row still
includes the first i piles. Thus \(T_i(k)\) is fixed, and
\(T_i(d_i-1)=d_i-1+i\) since the remaining row has width i.
At \(d_i\) the marker's last singleton takes in an amount
\(b_i\ge0\), so
\[
                       T_i(d_i)=d_i+i+b_i.
\]
At \(d_{i+1}\) the first pile outside the shortened marker
has value \(1+b_{i+1}\). Until the next deletion the last
marker pile sweeps to zero and the outside pile is the head
of a suffix. It stays positive and decreases by at most
one per step. There are \(d_i-d_{i+1}-1\) such steps before
this pile is taken in as \(b_i\). Hence
\[
                     b_i\ge\max(1,b_{i+1}+2-d_i+d_{i+1}).
\]

For the native improvement \(i+d_i\) is even. To see this,
embed \(1^q\) in a longer even all-one row. On the ordinary
deletion sweep the pair across cut i becomes positive then
zero, which requires \(i+d_i\) even since the initial phase
is odd. Further, \(T_i(k)\equiv k\bmod 2\) for \(i+k\)
even, by the [crossing parity argument](rank-section-root.md#completing-an-open-path-by-reflection).
Thus \(b_i\equiv i\bmod 2\). This gives both versions of
\(b_i\ge e_i\). Inverting the nondecreasing clocks proves
the theorem, since \(Q_i\) holds the level \(d_i-1\) from
\(T_i(d_i-1)\) until just before \(T_i(d_i)\).

### How much slack can the bound have?

Without a return or parity requirement and for
\(n\ge d_1+2q\), there are two open paths differing by tick
\(d_i+q\) at **every** cut i. Thus the uncertainty in the
first possible difference is at most \(q-i-e_i\) ticks.

One path keeps the exterior bit zero. From tick q its retained
mass stays q, giving \(T_i(d_i)\le d_i+q\). In the other path
turn the bit on from \(t_0=d_q+q-1\) through \(d_1+q-1\)
inclusive and keep it zero elsewhere. Its mass obeys the
bound since at most \(d_1+1\) increases are possible after
tick q. At \(t_0=T_q(d_q-1)\) the last site is occupied.
Indeed the provisional ordinary singleton at deletion q means
\(T_q(d_q-1)=T_{q-1}(d_q)\) by the crossing recurrence.
Thus \(Q_{q-1}(t_0)>Q_q(t_0)\). The positive exterior keeps
that pile occupied and the q-clock fixed through tick \(d_1+q\).
Consequently \(b_q>d_1-d_q\). The lower recurrence gives
\(b_i>q-i\) at every cut, proving the comparison.

## The finite checks

The [certificate](rank_section_connector.cpp) computes the
erasure and forced times. For q equal to 63 the native
\(H_{18},H_{17},H_{16}\) are 1904, 1905 and 2326.
In fact the original program first differs in \(P_i\) at
exactly \(H_i\) at **every** retained cut i, as checked
against the width-64 opening from tick i onward. This
comparison covers all larger true widths since each of the
64-site general bounds exceeds the respective 63-site native
bound. The first four positive section times are the same,
then the program visits at 2340 and the true lap at 2342.

At q equal to 64, \(H_{18}=439353\) generally and 439354
natively, with \(H_{16},H_{17}\) both greater. The three
masses give \(M_{17}\), ignoring the harmless change in
initial moving pile size for larger n. The 935th B starts
at offset 16 from tick 438854. The next section starts at
439322. For comparing through tick 439354 itself with
arbitrarily large true widths, the certificate uses the
width-224 opening. Its eroder has yet to delete site 17
by step 439355.

### A second program

At \(n\ge2^{20}\) use 128 piles and the bit rule of the
[original connector](rank-section-root.md#a-program-from-the-root-to-a-periodic-continuation)
with seed 1496798784 and threshold 92. Use all bit updates
through time 618712. The mass after the initial exit is 128
and subsequently increases by at most one per tick. The check
certifies the native pairs, the first mask difference from
the width-224 opening at 439354 and the following final row.

* The head is 30 followed by sixteen zeros.
* Sites 17 through 124 have piles from 3 to 137.
* Site 125 is positive.

Keep just the first 125 piles. Use one all-one B with next
excess two, then any list of the regular loops with excesses
at most 256, then constant sections forever. As in the original
construction, choose the exterior bit at t by looking for a
mark at \(t+125-17\). The first mark is 452 ticks after the
join. The dense labels and the arriving holes meet the same
boundary checks. All retained piles stay below 800 from this
join onward.

After 125 constant sections the 468-tick tail repeats from
\((18,0^{16},451,467^{107})\). The certificate verifies its
period and crossing reflection at all cuts. The [same fold](rank-section-root.md#completing-an-open-path-by-reflection)
therefore gives a first return through all ones with all rank
identities. Projection to any q from 64 through 125 keeps
these properties and the discrepancy. In native projections,
an occupied unpaired last site on a left tick must see a
positive exterior. For the full 125-site fold this also
follows from the interior pair rules. If the exterior were
empty, the last site would become zero with a positive left
neighbor or become one with an empty left neighbor. Both
violate the next pair rule.

Only the fixed initial and final durations have changed, so
the exponential factor conclusions follow by the same loop
concatenation.

    g++ -std=c++17 -O3 rank_section_connector.cpp -o /tmp/connector
    /tmp/connector
