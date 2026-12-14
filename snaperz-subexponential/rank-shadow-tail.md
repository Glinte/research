# Six extra particles can follow at most two shorter laps

Take the exceptional [prefix comparison](rank-shadow.md) with
\(m=146+32j,\ j\ge0,\ n=m+6\), including the solved case 242.
Write \(P=p_m\) for the shorter packed period and \(L=L(m,6)\)
for the first disagreement on the first \(m-1\) particles
from the all-one phase.

**Theorem, computer assisted.** The possibilities for L are

| Comparison | Restriction |
|:---|:---|
| \(L\le P-2m+3\) | Any residue |
| \(L=P-m+3\) | Any residue |
| \(L=P+456\) | \(m\equiv18,82\pmod{96}\) |
| \(L=2P-m+3\) | \(m\equiv50\pmod{96}\) |

In the last case \(p_n=2P+6\) and \(\epsilon_n=0\). In the
third case \(p_n\ge2(P+m+457)\). In particular the
[early return](rank-shadow.md#a-gap-in-the-possible-return-times)
\(p_n=n-3+L\) can only be \(P+6\) or \(2P+6\).
The second requires the residue 50. For example, at \(m=146\)
a comparison still holding after \(P-143\) steps would
already determine the larger period and pulse count.

The proof needs only the rightmost mark of the smaller system
and a machine holding the three extra marks. It uses no estimate
of the number of repeated substrings of the smaller orbit. How to
generate that input at subexponential cost remains open.

## A machine driven by one position

Use the [paired tapes](paired-layers.md) with \(a=m/2\) and
\(a+3\) marks. At shorter row u read larger row \(q=3+u\).
Both have active left endpoints of parity \(a+u\).
After row \(t=m-2\) the last shorter mark reaches its maximum
\(X=3a-3\). This corresponds to the all-one comparison at time
zero. By the [paired comparison](rank-shadow.md#a-gap-in-the-possible-return-times)
the first row losing agreement of the first a marks is
\[
                        u_* = t+L.
\]
Let x and y be the positions of the last shorter mark just before
and just after a row, respectively. If the first extra mark is at
\(x+1\) and \(y=x+1\), stop with a disagreement. This is the only
possible failure. Otherwise update the three marks as follows.

* An extra mark in the bond containing x stays where it is.
* In each bond starting at \(c>x\) swap the two bits if
  \(c-x\in\{1,2\}\) or the preceding bond contains an extra mark.

Indeed these are the only ways a bond to the right can have a
control. All tests read the old sites. The same machine runs
backwards by interchanging x and y, since the layers are
involutions. More precisely, agreement across an already accepted
row allows the backward step. A disagreement on a backward test
would contradict that agreement.

The machine also works with any number d of extra marks.
A prescribed word of moves of x, given as a concatenation grammar
of size g, can be processed in
\[
          \operatorname{poly}(n)\, g\,\binom{3n/2}{d}
\]
bit work when \(n=m+2d\) and the word lasts at most \(4^n\)
steps. Store replies by rule, phase, x and the d positions,
composing the two child replies up to the first failure.
Only actual inputs need to be evaluated. One can also record
the last mark at a desired date by splitting a rule there.
The state factor is subexponential for \(d=o(n)\).

## Five tails survive

At each copy of shorter row t the first extra mark is in
\(X+1,\ldots,X+3\), the next at most \(X+6\) and the last
at most \(X+9\), by the paired position bounds. Write the three
increasing offsets from X as a triple. There are 55 choices.
Exactly these five survive the next \(H=5116\) rows.
\[
       (1,2,7),\quad (1,5,6),\quad (2,4,5),\quad
       (2,4,6),\quad (2,6,7).
\]
Two other triples used below, \((1,4,7)\) and \((1,3,7)\),
first fail on the 456th row.

The [checker](rank-shadow-tail.py) compares the machine to direct
larger-tape updates at 146, 178 and 210. Already the first width
suffices for the H-row tests. Indeed the shorter mark's offset
from X at row \(t+s\) is the position of particle \(m-1\)
at step s from the all-one state, minus \(m-2\). The
[equal deletion records](rank-shadow.md#why-the-finite-comparison-suffices)
at 128 and 160 show that increasing m by 32 leaves this offset
unchanged through H. This particle belongs to the suffix after
the eroding prefix even at \(s=0\). Bond phases relative to X
are unchanged too.

## Approaching the next packed state

Put \(b=P-1-t\). If \(u_*\le b\) we get the first line of the
theorem. Otherwise, at row b the smaller tape agrees with its
row t by reflection. Its previous H rows retrace the H tested
above in reverse order. These all lie in the matched interval,
since \(P>2t+H+1\) by the
[period bound](carry-return-layers.md) through width 5376
and the [erasure delay](clock-lift-growth.md) above it.
Hence the three marks at b have one of the five listed triples.

From b the shorter tape retreats for t rows, has its packed
idle row at P, then advances for t rows back to X. The last
shorter mark travels one site every row on both ramps.
For a triple other than \((1,5,6)\) the first extra mark is
at distance two from that mark after the first retreat.
Indeed an offset two retreats by one and the only offset one
in these four triples is blocked by its neighbor at two.
Thereafter the first extra mark follows every retreat. Its
bond has a vacant left site and the preceding bond contains
the last shorter mark. At P it moves left once more while the
prefix stays put. The first advance at \(P+1\) is therefore
blocked. This gives \(L=P+1-t=P-m+3\).

Of these four triples, exactly \((2,4,6)\) gives an early return.
This is the actual initial triple at t, since larger mark
\(a+i\) samples ordinary time \(n-2-i\) on the initial ramp,
giving site \(X+2+2i\). Thus in this case the larger tape just
after row \(3+b\) repeats its row \(3+t\) with reversed phase.
Undo the earlier trajectory to packed and apply the packed
idle row. This gives a return by \(P+6\), which is also the
lower bound \(n-3+L\). Conversely reflection at a return
\(P+6\) forces precisely this triple at b.

## The remaining triple

Starting from \((1,5,6)\), the first retreat sends the tail
to \((2,5,6)\) relative to X. Until the last advance of the
opposite ramp the tail then runs independently for \(2t-1\)
rows. At the second retreat the first mark at \(X+2\) is a
left endpoint with no control. On later rows before the final
advance, the shorter mark is at most \(X-2\), too far away to
control even the bond starting at \(X+1\). With the first
autonomous bond starts even relative to X, the resulting cycle
starting at index zero is
\[
 (2,5,6),\ (2,4,7),\ (2,3,7),\
 (2,3,7),\ (2,4,7),\ (2,5,6).
\]
In particular the first extra mark stays at \(X+2\).
Use index \(2t-1\bmod6\) just before the last advance. That
advance moves the first extra mark left, with the other bonds
still using the old sites.

| \(m\bmod96\) | Cycle index | Tail at \(P+t\) |
|---:|---:|:---|
| 18 | 1 | (1,3,7) |
| 50 | 5 | (1,5,6) |
| 82 | 3 | (1,4,7) |

In the first and third rows of this table the test at 456
gives \(L=P+456\). An early return would require
\(P\mid P+m+453\), impossible since \(P>m+453\).
The later bound is \(p_n\ge2(3+t+L)\).

In the middle row t is divisible by six. The idle prefix
row P has the tail moving from index \(t-1\) to t, also
idle. The larger tape thus has an idle row at \(3+P\), giving
\(p_n\mid2(P+3)\) by reflection. Since agreement has lasted
through \(P+t\), the bound \(p_n\ge n-3+L\) exceeds \(P+3\).
Hence \(p_n=2P+6\). The later bound would exceed this period,
so the early formula holds. At the midpoint the last mark is
at \(X+6\), short of \(X+9\), giving \(\epsilon_n=0\).

Run the finite checks with

    python3 rank-shadow-tail.py
    g++ -O3 -std=c++17 rank_shadow.cpp -o /tmp/snaperz-shadow
    /tmp/snaperz-shadow
