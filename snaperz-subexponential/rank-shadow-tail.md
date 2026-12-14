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

## Uniform comparison with the shorter period

For **all** \(m\ge3,\ k\ge1\) write
\(R=(L+m-3)/p_m\). Then \(R\le10\), with equality only at
\((m,k)=(18,24),(18,37)\). More precisely,

* for \(m\ge19\) one has \(R<1\) outside the six-particle family
  above and \(R\le2\) inside it,
* for \(m<19\) one has \(R\le2\) except at \(m=10,18\),
  where the upper bounds are 4 and 10 respectively.

For \(m\ge64\) outside the family use
\(p_m\ge m+877222\) and \(L\le366883\).
At \(m=50\) use \(p_m=439822\) and \(L\le366649\).
For the remaining smaller widths the [checker](rank-shadow-tail.py)
compares all \(1\le k\le38\) literally, using the shorter period
capped at 2048 as a lower bound. In all cases L is at most 5116,
so the [short comparison formula](rank-shadow.md#classification-from-the-all-one-phase)
covers every larger k. Inside the family the theorem gives
\(R\le2\) since \(p_m>m+453\).

In the early case R is a positive integer equal to
\((p_n-k)/p_m\). Even at 10 and 18 this is at most two,
by the [finite early cases](rank-shadow.md#finishing-the-classification).
Thus at **every** early return
\[
                        p_n=p_m+k\quad\text{or}\quad p_n=2p_m+k.
\]
Above \(m=18\) such an extension cannot itself be extended
early. Its new width is 24 modulo 32, whereas all remaining
possible bases are 18 modulo 32.

## Testing an early return from half the shorter terminal walk

Take even \(m\ge4\), even \(k=2d>0\), \(n=m+k\).
The [function early](rank-shadow-tail.py) accepts just these
widths and a concatenation grammar of the \(M=p_m/2\) signed
increments of the shorter **last ordinary particle** from
packed through the midpoint. It returns the exact larger
period, midpoint bit and physical pulse count in the early
case. Otherwise it returns no result, certifying that the
comparison cannot supply an early return. A numerical equality
between periods alone would not ensure agreement of the prefix.

Use larger row \(q=d+u\) at shorter row u. Sweep the
first \(d-1\) larger rows from packed. This leaves the shorter
prefix packed, ready for its idle row zero. There cannot yet
have been a larger idle row since \(p_n/2\ge n-1>d\).
With \(Y_u\) the shorter terminal position and
\(\delta_u=Y_u-Y_{u-1}\), take \(Y_0=0,\ \delta_0=-1\).
The last shorter mark before and after row u has positions
\[
        a-1+Y_u-[\delta_u=1],\qquad
        a-1+Y_u-[\delta_{u+1}=-1].
\]
This follows from the [paired retiming](paired-history.md#the-binary-walks)
and the last rank gate, which places the penultimate particle
at the smaller of the old and new terminal sites. The active
left endpoints have parity \(a+Y_u\). Thus each input letter
\(\delta_{u+1}\) suffices for one larger row with state
\(Y_u,\delta_u\) and the extra marks.

1. Process the given half-word to handle rows \(u=0,\ldots,M-1\).
   Test the idle prefix row M. If the tail is also idle, the full
   period is \(2(d+M)=k+p_m\).
2. Otherwise process the same half-word in reverse with signs
   flipped, beginning at the state **before** row M. These are
   the next M increments by terminal reflection. They cover
   rows \(M,\ldots,2M-1\). Test the idle prefix row \(2M\).
   If the tail is idle, the full period is \(2(d+2M)=k+2p_m\).
3. Stop without a result on any prefix disagreement or if the
   second idle test fails.

No other shorter row in these ranges is idle, by the
[paired stopping rule](paired-layers.md) and reflection.
A shorter idle row cannot itself cause a disagreement since
the last shorter mark stays put. Thus a successful test gives
the **first** larger idle row. The same stopping rule supplies
the midpoint bit from the last mark and row parity.

For correctness in both directions, a successful test at q
implies matching through q. The later-return inequality would
require \(p_n\ge2q_*>2q\), where \(q_*\) is the first marked
row after \(d-1\). Thus the return is early. Conversely an
early return has its first disagreement at
\(q_*=p_n-(d-1)>p_n/2\) and its midpoint at one of the
two tested rows by the uniform ratio bound. Hence the test
must reach and detect that midpoint.

The implementation caches both directions by grammar rule
and entering state. For a grammar of size g its cost is
\(\operatorname{poly}(n)\,g\,\binom{3n/2}{d}\) bit work.
The script checks every even pair through \(n=32\) against
literal periods and prefix comparisons. Neither the shorter
period nor its grammar is free when counting from n alone.
