# A verifier with separate first and last discharges at even width

For even n the [single-mask criterion](rank-single-even.md)
gives an exact counting algorithm. From n alone the
[implementation](rank-single-reflect-even.py) computes the packed
period, midpoint indicator and pulse count in deterministic
\(\operatorname{poly}(n,D)\) bit work. D is the maximum of one
and the number of distinct length-k factors divided by k over
positive k and these **separate** inverse-lap words at each site.

* The collision bit C with the site to the right, at every tick.
* The triple \((z,e,u)\) at each positive episode of a receiving
  site. Here z is the preceding empty length, cyclic at the seam,
  e counts discharges before the last and u is right support at
  the first tick of the episode.
* The pair \((a,[e>0])\) at each such episode. Here a counts its
  initial ticks with the left neighbor empty.

A subexponential growth bound for D is open. The
[seven-tape construction](rank-single-even.md#seven-tapes-for-a-split-verifier)
bounds the grammars of the actual predictions. This note proves
that they can be checked and discovered without any of the three
input words.

## Charges at a discharge

Use S for site support, U for right support and L for left
support. A discharge has \(S=1,U=0\). Its two labels are the
drop bit \(l=L\) and the fresh bit f, indicating respectively
the last and first discharge in a positive episode. At the head
use both zero. Write c for the number of gains 011 in the C run
just before a discharge, \(\gamma\) for its full length and q
for the amount discharged to the right. All three are in
\([0,n-1]\).

We use the following tapes, with the numbers in the code.

| Number | Tape | When | Letter |
| --- | --- | --- | --- |
| 0 | E | C zero | S, next S, U, gap bit \([\gamma>0]\), transfer bit \([q>0]\) |
| 1 | X | \(l=0\) | \((f,c)\) |
| 2 | Time K | \(\gamma>0\) | \((l,\gamma,f)\) |
| 3 | D | \(l=1\) | \((a,b,I)\) |
| 4 | Mass K | \(q>0\) | \((l,q,f)\) |
| 5 | H | \(f=1\) | \((a(1-I),h,I)\) |
| 6 | Y | \(l=1,f=0\) | c |

Use zero discharge bits on other E letters. D denotes a tape
here. At receiving sites \(I=[e>0]\), b is the final left
collision length of the episode, and h is the positive amount
received at birth. In particular b is the incoming duration at
a drop and h the incoming mass at a fresh discharge. Both exceed
one when \(I=1\), by the [even-width rules and reflection](rank-single-even.md#the-reflected-gains).
H omits a when \(I=1\) because that length may still be unknown
at the first discharge.

## Matching the amounts

Choose a candidate prefix as in the
[edge verifier](idle-history.md#checking-the-lists). All tape
counts follow from E. On discharges l is one minus next S and
f says that the previous E letter had S zero. At each site the
elapsed time is E length plus the sum of time K amounts and the
length of an unfinished C run.

Compare both K label lists with E restricted to positive gap and
transfer bits respectively. Compare X fresh flags with f on
non-drops. I on D must equal \(1-f\) at drops and I on H must
equal \(1-l\) at fresh discharges. Y has one entry for each drop
with f zero. Check all stated bounds, require H's omitted a
to be zero and compare the two a lists on \(I=0\).

These checks assign a c to every discharge, with no need for a
grammar of the merged list. The local equations are

| \((l,f)\) | c source | \(\gamma\) | q |
| --- | --- | --- | --- |
| 00 | X | c | c |
| 01 | X | c | \(c+h-1\) |
| 10 | Y | \(c+b-1\) | c |
| 11 | D and H | \(a+b-1\) | \(a+h-1\) |

Initially at the head replace q by \(n-1\), using \(c=\gamma=0\).
The equations follow from the inverse update at a positive pile
\(x'=1-L+xU\). Nonfinal discharges reset the pile to one, and
the final b ticks contain \(b-1\) idle ticks before the drop.
When there is only one discharge every initial tick is a gain.

For each column check the implied positivity against E, then
the positive values against K grouped by the two flags. A row
with amount c needs just filtering. On row 11 both quantities
in each sum come from one tape. On row 01 the mass is always
positive as \(h>1\), so use the
[three-word addition test](additive-history.md) on X at first
discharges, H at \(I=1\), and mass K on row 01. On row 10 use
the same test on Y, D at \(I=1\), and time K on row 10. This
works at a cut inside an episode since each comparison uses
letters emitted on the same discharge.

## Matching whole episodes

Weight each X letter by \(1+c\). Off the head, split X before
each fresh letter and sum within groups. For each completed
episode with \(I=1\) check by three-word addition that
\[
                        \sum_X (1+c)+Y=a
\]
using D restricted to these episodes. A group left open at the
cut has no Y yet. Store its sum as the paid count. This happens
exactly when the endpoint site is positive and has already had
a discharge in its current episode. Otherwise use zero.

The [edge alignment test](idle-history.md#aligning-the-missing-gains)
at the preceding site emits one high bit 1 for each 01 event
and 0 for each discharge with gap bit set. At the present site a
closed episode must match a ones and one zero. This follows
from the equation just checked when \(I=1\), and from \(c=a\)
in row 11. Compare lengths between high separators with a on D.
A final drop on the last tick has no separator yet, so use the
last group of ones as complete in that case. The number of
remaining high ones minus the paid count is the number of
gains in the trailing C run. Require it to be between zero and
that run's length. At the head use all trailing ticks as gains.

Group sums and lengths are grammar operations. Store the two
unfinished boundary fragments as integer sums, keeping only
one if no separator occurs. A join produces at most one new
interior sum. All lengths have polynomial bit sizes since
the packed period is below \(4^n\).

All other checks of the [edge counter](idle_edges.py) are
unchanged. In particular compare incoming b and h with outgoing
positive lengths and masses from the preceding site, with the
usual final-drop and pending-birth adjustments. The argument
above recovers every check of that verifier on the conceptual
merged list. The paid count is exactly the quantity needed to
emit D on a later drop. Hence the same endpoint, parity,
first-return and [discovery proof](idle-history.md#discovery)
apply, with polynomial work in n and the individual factor ratios.

## Checks

The [tests](rank-single-reflect-even-check.py) verify all prefixes
through at least one full lap and at least 100 ticks at each even
width through 14. They also corrupt every individual field on a
width-eight lap, check an input with over \(2^{30}\) laps and
compare discovered counts with direct sweeps through width 14.

    python3 rank-single-reflect-even-check.py
    python3 -c "from runpy import run_path; print(run_path('rank-single-reflect-even.py')['SplitEdges']().packed(14))"
