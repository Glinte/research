# Returning an open prefix through all ones

Here is a limit on using the packed return to constrain the
[section masks](rank-section-capacity.md). We keep 63 full piles
including the first 46 sites from 17 onward. A single projected
lap can still contain exponentially many different masks, even
with the simultaneous return to all ones and **all** the packed
rank reflections on these piles. There is one free input, the
support just beyond the prefix. Closing that boundary by a real
suffix remains essential.

## A packed restriction

First the return does exclude a whole section. Recall the gaps
between successive entries of
\[
                -c,\ z_1,\ldots,z_s,\ 434+b
\]
where \(z_i\) are the zeros of B and c,b are the current and
next excess. **At width \(n>18\) the gaps cannot all be two.**

Indeed in that case either \(c=b=2\) and the holes are the even
offsets, or \(c=b=1\) and the holes are the odd ones. At the
first hole, 17 receives a singleton that drops after one tick,
so 18 is empty at that drop. All subsequent births inside B
are singletons dropping immediately. With 18 empty and 17 at
most one, nothing can reach 18. At the final drop
\(A=450+b\) of site 16 the pile there is one for \(b=2\)
and two for \(b=1\). This leaves 17 empty or a singleton,
respectively. It stays so throughout the 31 ticks with 16
absent because 18 is empty. The next offset 16 thus starts
with \((x_{16},x_{17},x_{18})=(2,0,0)\) or \((1,1,0)\).
The same section repeats on these sites, independently of
the right suffix. This would keep 18 empty forever, impossible
on a lap through all ones.

## What survives the return test

Use inverse time, width parameter \(n\ge65536\), and \(q=63\).
An open prefix keeps \(x_0,\ldots,x_{q-1}\), using the
[ordinary inverse rule](local-history.md#1-enough-local-information)
at each site with an arbitrary bit in place of \([x_q>0]\).
Write \(P_i=\sum_{j<i} x_j\), \(0\le i\le q\).

**Theorem.** Choose any finite list of regular section loops from the
[capacity construction](rank-section-capacity.md#realizing-every-regular-path),
beginning and ending at excess two with endpoint bit one. Require
all excesses at most 256. At even n use its native grid, with all
excesses and all hole offsets even. There is a cyclic open prefix
of period p with the following properties.

* It starts at \((n,0,\ldots,0)\), with no earlier positive return.
  It passes through \(1^q\) at \(p-n+1\).
* \(i\le P_i\le n\) throughout. At even n the alternating
  [pair rules](support-alphabet.md#two-ticks-at-even-width)
  hold on the prefix and p is even.
* For every retained cut i, rank \(1\le h\le n\) and tick t,
  \[
                 [P_i(t)\ge h]=[P_i(h-n-t)\ge h]               \tag{1}
  \]
  with times taken modulo p.
* The chosen loops appear in order, consecutively, beginning
  at tick \(60362+468\). For their total duration k the period
  satisfies \(p=2k+n+O(1)\).

In particular for **single open laps**, taking the supremum
over these constructions for each n, the limsup of the n-th
root of either factor ratio \(g(M_{17}),g(u_{17})\) is at least
**1.25240900607** through even n and **1.42968412400** through
odd n. The laps witnessing this can have \(p<2^n\).
There is no lower bound here for the true packed lap, whose
right input is determined.

Indeed the [certificate](rank_section_root.py) verifies the
same lower matrix inequalities after truncating the excesses
at 256. Thus the number of loops of duration d has limsup
d-th root at least the indicated base a. Take up to
\(\lfloor a^d\rfloor\) distinct such loops and concatenate
them, using \(n=d\) in the even case and d rounded up to
an odd number in the other case. Along a subsequence this
gives \(a^{n-o(n)}\) distinct loops in one lap. As in the
[mask and charge readout](rank-section-capacity.md#motion-of-the-holes),
the d ticks of mask starting at each loop's offset 16 distinguish
all the loops. The d ticks of charges starting at offset zero
lose at most \(n+1\) choices for the initial collision count.
The readout is internal to the retained region and uses only
the prefix mass bound. Dividing by d costs another polynomial
factor. The stated period bound follows since \(a<2\).

## A program from the root to a periodic continuation

The [program](rank_section_root.py) and
[tests](rank_section_root_tests.py) certify the following
short initial path. Start with exterior bit zero. When the
last retained pile is zero, keep the bit. When the last pile
is positive and the bit is zero, replace the bit by the
indicator that this pile exceeds one. When both are positive
keep the bit one except at even \(t+q\) with \(t+1<60362\).
On those transitions use successive values of
\[
      s_0=3728480095,\quad
      s_{j+1}=(1664525s_j+1013904223)\bmod 2^{32}.
\]
Use one exactly when \(\lfloor s_{j+1}/256\rfloor\bmod100<89\).
At tick 60362 the prefix starts with 20 followed by sixteen
zeros, then 46 piles between 3 and 105. The exterior bit is one.

This finite check at \(n=65536\) suffices for every n under
consideration. Up to tick \(q-1\) only the advancing pile \(n-t\)
depends on n. It exits on the next step, leaving mass q.
Subsequently \(P_q\) increases by at most one per tick.
The initial path obeys the alternating sectors for even n.
On every inverse step each \(P_i\) stays fixed, increases by
one or becomes \(P_{i-1}+1\), preserving its lower bound.

From this section take one all-one B with next excess two,
the desired loops, then all-one B with excess two forever.
Use offsets from the first of these sections. Mark every
nonzero hole offset plus 16, and the final drop \(450+b\),
relative to each section. Set the exterior bit at t to zero
precisely when \(t+q-17\) is marked. The first mark is 452,
so this agrees with the bit at the join.

The [moving holes proof](rank-section-capacity.md#motion-of-the-holes)
applies directly. From site 18 on, a hole translates one
site left per tick. The positive adjusted labels
\(x_i+[x_{i-1}=0]\) are at least two. The markers arriving
at site 17 therefore give exactly the prescribed sections.
At the open edge a single zero bit launches the hole when
the last pile has a positive left neighbor. At even n the
zero bits have \(t+q\) odd. Whenever \(t+q\) is even the
bit is one, so the pair rules propagate at this edge too.
Equivalently one may realize this phase for any finite time
by extending to the right with the spaced zeros and labels
three of the moving holes proof.

There is ample room in the upper mass bound. Site 16 never
exceeds \(256+435\). A pile born at 17 gains at most 31
extra units before collisions resume. The initial pile there
is at most 105. Labels arriving at 18 can gain at most another
32 units from the additional absence of 17 at a join. Indeed
18 is empty one tick before each section's final drop, so at
most one prolonged absence contributes to each such label.
Farther right the labels simply propagate. Thus every
retained pile is below 800, giving \(P_q<n\).

After the programmed loops each constant section has duration
468 with just one moving hole. At its final drop 16 sends
436 units to 17. By the next section start 17 holds 451,
and by offset 16 it holds 467. On each further section the
hole moves the label 467 from 17 to 18 and shifts the other
labels one place right. Consequently after q constant sections
the prefix repeats from
\[
                       (18,0^{16},451,467^{q-18}).
\]
Here exponents on entries denote repetition. Let L be the time
of this start, so \(L=60362+468+k+468q\).

The resulting periodic tail has its own reflection. In local
time relative to L, its masses H obey
\[
         [H_i(t)\ge h]=[H_i(451+h-1-t)\ge h] .                \tag{2}
\]
To verify all h it suffices to check at each i,t, with
\(v=451-t+H_i(t)\), that
\[
                      H_i(v-1)\ge H_i(t)\ge H_i(v).
\]
These two inequalities say that \(u-H_i(u)\) first reaches
or exceeds \(451-t\) at \(u=v\). The clock is nondecreasing,
so the threshold formula in the next section proves (2).
The tests check these inequalities on all 468 phases.

## Completing an open path by reflection

This step works for arbitrary prefix lengths with the stated
clock and parity conditions. On the infinite forward path
just built put
\[
 Q_i(t)=t-P_i(t),\qquad T_i(k)=\min\{t\ge0:Q_i(t)\ge k\},
                   \qquad T_0(k)=k .
\]
For \(i>0\) use \(k\ge1-n\), so the crossing takes place
strictly after time zero. We have \(k+i\le T_i(k)\le k+n\).
In particular \(T_i(k)-k\) is an admissible prefix mass.

Put \(C=2L+451\). Define the reflected path by
\[
             \widehat P_i(t)= T_i(C-t)-(C-t),\qquad
             t\le p=C+n-1 .
\]
For \(0\le s,\ 1\le h\le n\), we have
\[
   P_i(s)\ge h
       \iff T_i(s-h+1)>s
       \iff \widehat P_i(C+h-1-s)\ge h .                      \tag{3}
\]
The same argument on a bi-infinite periodic path verifies
the test for (2).

**The reflected path obeys the open dynamics.** Use the
[crossing recurrence](crossing-duality.md#exact-crossing-recurrence)
with indices shifted to cuts. As k increases, the differences
\(T_{i+1}(k)-T_i(k)\) advance by one ordinary sweep on the
interior gates. This proof includes nonpositive k since the
initial clocks at positive cuts are \(-n<k\), and the left
clock is the identity. At the last gate let \(a=T_q(k)\),
\(b=T_{q-1}(k+1)\). The provisional last pile is \(a-b+1\).
If \(a<b\), then \(a=b-1\) and the q-clock advances from k
to \(k+1\) immediately, leaving that pile zero. If \(a>b\),
the clock crossed both levels at a and the positive pile
decreases by one. If \(a=b\), the q-clock reached exactly k
at a, so the provisional singleton becomes some positive
pile. Any such output is legal by choosing the exterior
ordinary input. Reversing this step requires only one
exterior support bit. This proves legality in inverse time.

For even n we check the alternating pairs on the reflected
side explicitly. In the direct path \(P_i(t)\) is even when
\(i+t\) is odd, by summing complete pairs and the possible
unpaired even head. For \(i+t\) even a crossing at cut i
during the tick is possible only by a unit increment with
\(x_{i-1}=0\), since a positive left member has a positive
right neighbor. This holds also at the open boundary by
the bit program.

It follows that \(T_i(k)\equiv k\bmod 2\) if \(i+k\) is even.
Indeed a first crossing at u with \(i+u\) odd would have
arrived by a unit increment and would satisfy
\(k=Q_i(u)\equiv u\bmod 2\), a contradiction. Now at a
reflected pair centered on cut j we have \(j+t\) even, hence
\(j+k\) odd for \(k=C-t\). The times \(T_{j-1},T_{j+1}\)
both have parity k. If \(T_j\) has opposite parity the two
piles are odd. Otherwise its crossing came by a unit increment
from equality with the preceding clock, forcing
\(T_j=T_{j-1}\). The pair is then zero and even. The same
parity test gives an even head on the required ticks.

**The join and the root.** Keep the direct path through
\(t=\lfloor C/2\rfloor\) and the reflected path afterward.
They agree near the join by (2), since both time arguments
in (3) then lie in the periodic tail. More precisely they
agree on \([L,C-L]\) by (2) and (3). For any threshold
comparison within \([0,p]\) the two times s and \(C+h-1-s\)
cannot both be in the first half. If both are in the second
half they need not lie in that short overlap. In this case
both are at least L, and applying (3) twice with (2) gives
the same threshold bit on both reflected rows. This proves
(1) throughout.

At k zero the first crossings are \(T_i(0)=i\), since the
advancing initial pile has left exactly i units behind by
tick i. Thus the reflected row at C is \(1^q\).
At \(k=1-n\) all positive cuts first cross at tick one,
giving the packed root at p. The direct head is strictly
below n after tick zero. By (3) at \(h=n\), the reflected
head is also strictly below n before p. Finally at even n,
C is odd and p is even. This completes the construction.

Run the certificate with

    uv run --frozen pytest -q rank_section_root_tests.py
