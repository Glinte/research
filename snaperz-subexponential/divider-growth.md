# A four-digit period lift on one parity of time

Consider the [base-four divider](frontier-divider.md) in ordinary
forward time. Suppose the last rank emits \(m\) pulses in a state
lap of \(p\) slots, with \(m\) odd and \(16\mid p\). Also suppose
all these pulses fall on the same parity of time. Their gaps are
one modulo three by the divider rule, hence have the form
\[
                 4+6x_i,\qquad x_i\ge0,\quad 0\le i<m.
\]
Take any starting pulse and list its following gap first. Use
cyclic subscripts on \(x\).

**Lift.** Compute eight parity bits using one scan,
\[
  C_i=2i+3\sum_{j=0}^i x_{4j},\qquad
  v_s=\sum_{0\le i<m,\ C_i=s\bmod 8}
          (x_{4i+1}+x_{4i+2}+x_{4i+3})\pmod2 .
\]
For each unequal adjacent pair in \(v\), including the wrap,
one can append four digits and obtain a state period of
**\(8p\)**. The final pulses again lie on the same parity of
time, with odd count. Different choices are allowed to produce
equivalent output words.

This is a finite test for the particular growth mechanism below.
The [computation](divider_growth.py) finds all its choices and
constructs the new gap lists. Repeating a successful choice forever
would prove an exponential lower bound for erodible periods. Existence
of such a path remains open.

## A pair of digits

Each digit emits if its initial value minus the number of earlier
input pulses is three modulo four. Thus the first appended digit
emits throughout every fourth gap, beginning one tick after the
input pulse starting that gap. For a selected gap and three successors
with entries \((a,b,c,d)\), this produces \(4+6a\) active ticks and
\(12+6(b+c+d)\) inactive ones.

In the active run let the second digit emit first at zero-based offset
\(3-2\chi\) for a bit \(\chi\), then every four ticks. This keeps the
original parity of the input pulses. Since the run has even length,
the second digit is not emitting at the start of the inactive run.
It emits nothing throughout that interval. At the next run the offset
is reduced by \(4+6a\) modulo four. The output gap list and carry
update for one group are therefore
\[
  (a,b,c,d)\longmapsto 0^{\lfloor(3a+\chi)/2\rfloor}
                          \ (2+b+c+d),\qquad
  \chi\longmapsto\chi+a\pmod2 .
\]
Indeed the final gap across the inactive interval is four plus
its length. The notation \(0^k\) means \(k\) entries equal to
zero. Given any chosen starting input pulse, the first digit
can be set to zero there and the second to \(2-2\chi\).
Changing the phase of a lower state to put that pulse at time
zero just reindexes the same orbit.

## Two pairs

The first added digit needs four input laps since \(m\) is odd.
Choose gap zero first. The selected indices are \(4i\) for
\(0\le i<m\). These visit every residue modulo \(m\) exactly
once. The total active count is \(p\), so the second digit
returns at \(4p\). Its output count is \(M=p/4\) since it emits
once per four active ticks and stays silent otherwise. Denote the
resulting gap list by \(y\), starting at the first output pulse
in the first run.

Its positive entries are \(2+x_{4i+1}+x_{4i+2}+x_{4i+3}\)
at indices \(\lfloor(C_i+\chi)/2\rfloor\), with \(\chi\) the
**initial** carry. This follows by summing the zero counts in
the transfer rule, carrying the odd remainders between groups.

For the next pair select gaps starting at index \(r\in\{0,1,2,3\}\).
As \(M\) is divisible by four, its first digit returns after
one lap of \(y\), having emitted
\[
 M+6 S_r,\qquad S_r=\sum_{i\equiv r\bmod4}y_i .
\]
The final digit needs two such laps exactly when \(S_r\) is odd.
In that case the carry toggles after one, allowing initial carry
zero, and the final pulse count over the two is
\(M/2+3S_r\), again odd. Thus the successive state-period
multipliers are \(4,1,1,2\), and the list can be lifted again.
The positive entry positions give
\[
           S_r\bmod2=v_{2r-\chi}+v_{2r+1-\chi}\pmod2 .
\]
These are the eight adjacent comparisons of the test.

The number of odd entries in the final list is always two
modulo four. Indeed each positive value from one pass occurs
twice. The parity of the count of odd values in one pass is
\(\sum_i y_i-S_r\), which is odd since
\(4M+6\sum_i y_i=4p\) gives \(\sum_i y_i=p/2\).

## Changes of phase

Let \(N\) count the odd entries of \(x\). This is exactly the
number of changes between the two pulse phases modulo four,
including the last gap back to the first pulse. If a lift
succeeds, its new count satisfies
\[
                2\le N'\le 6N-2 .
\]
Indeed each odd input entry occurs in exactly three of the
sums for positive entries of \(y\). Thus at most \(3N\) entries
of \(y\) are odd. At least one of these belongs to the selected
phase since \(S_r\) is odd. Over each pass of the second pair,
all other entries contribute to at most one sum, so there are
at most \(3N-1\) odd outputs per pass. The lower bound follows
from the congruence modulo four above. The upper bound is sharp
even on actual divider words. From the seed below, two choices
of \((0,0)\) give successive counts \(2,2,10\).

After \(k\) successful lifts there are at most
\(6^k(N-2/5)+2/5\) changes in \(8^k p\) ticks. In any infinite
growth path the density of changes per tick would therefore
vanish exponentially. Counting changes alone does not determine
the next profile, which uses the sizes of even gaps as well.

## Two constraints on the profile

One always has
\[
               \sum_{s\text{ even}}v_s=
               \sum_{s\text{ odd}}v_s=0\pmod2 .
\]
The total sum vanishes since \(\sum_i x_i\) is even. For the
odd sum let \(q_i=x_{4i}\bmod2\),
\(u_i=\sum_{j=0}^i q_j\bmod2\), extended cyclically, and take
\(e\) with \(4e\equiv1\pmod m\). The odd sum becomes
\[
 \sum_{a=1}^3\sum_i u_i q_{i+ae}
    =\sum_{a=1}^3 \big(R(ae)+R(ae-1)\big),\qquad
 R(k)=\sum_i u_i u_{i+k}.
\]
This vanishes by \(R(k)=R(-k)\) and \(ae-1\equiv-(4-a)e\).
For either fixed carry the number of successful phases is even.
In particular a nonconstant profile gives at least two choices.

## A first obstruction

The eight digits `00300020` give \(p=128\) with gap entries
\(0^5\,7\,0^4\,7\) up to cyclic shift. Taking that start, the
number of growing choice sequences of lengths zero through four
is \(1,4,16,56,220\). There is no blocked sequence before depth
four, then eight of the 220 have a constant profile. For example
the choices \((\chi,r)\) equal to
\((0,0),(0,0),(1,0),(1,2)\) give 30593 pulses and no further
successful choice of this form. This rules out simply iterating
arbitrary locally successful choices. It does not show that growth
of the state period stops there.

Run `python3 -m unittest test_divider_growth` to compare with the
ordinary digit rule, verify the profile over a family of short
gap lists and check the blocked branch. Use
`populations(SEED_GAPS, 4)` for the whole finite tree.
