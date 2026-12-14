# Physical branching at delay thirteen for gaps of four and six

The [extra support argument for gaps of three and four](rank-section-endpoints-physical.md)
does not extend directly to four and six. At the next layer
with three initial ticks of left absence, the right neighbor
can stay present across every gap. This happens on physical
Catalan trajectories with a fixed stopping site and arbitrary
concatenations of the two [delay-thirteen loops](rank-section-endpoints.md#genuine-branching-in-the-words).

**Theorem, with a finite certificate.** Choose any q bits.
There is a native alternating Catalan start of even width
\[
                          n=1214+4508q
\]
with a leading section of 468 ticks followed by q blocks of
four sections each, lasting \(1872q\) further ticks. Every
section begins with 18 followed by sixteen zeros and has gaps
of four and six. At site 17 all discharges on the programmed
runs are sole. The first ten moves of the
[threshold test](rank-schedule-period.md#following-a-threshold-to-the-right)
from site 18 succeed. It stops at site 28, giving delay
\(s=10+3=13\).

The bits are readable from the site-17 mask. At offset 18
of each block the mask is zero precisely for bit one. Thus
there are \(2^q\) different words at common width, **pooling
initial rows**. The width grows linearly with the programmed
duration. This leaves open longer stretches at fixed width
and the behavior on the packed lap.

## What the next layer sees

Write \(x_k\) for the gap sizes. With F and L indicating
first and last gaps in a section, let
\[
             B_k=x_k-4+30F_k,\qquad
             H_k=x_{k-13}-4+30L_{k-13}.
\]
Use indices with the indicated predecessors available.
The [forced markers](rank-section-binary.md#two-marker-words)
satisfy \(Z_k=[B_k>0]=[H_k>0]=Y_{k-13}\).

At the stopping site the run length is \(B_k+3\), and its
entering pile is \(H_{k+1}+2\). The first occupied tick
faces an empty right neighbor with left neighbor absent.
It sends \(H_{k+1}+1\) to site 29 and keeps one until it
drops. Site 29 collides immediately for \(B_k+1\) ticks,
then sends \(H_{k+1}\) to site 30. Three vacant rows of
site 29 separate these ordinary runs.

Hence each Z mark k gives an episode of site 30 with
entering pile \(H_k\), three initial ticks before collisions,
then \(B_k\) collisions. The two counts can each be 2, 30
or 32. In the [gap states](rank-gap-return.md) state zero
would force \([H_k=2]=[B_k=2]\) on these episodes. In our
construction every gap instead has state two. Site 31
is present before each episode, stays present until the
drop tick and receives \(H_k+2\) at that drop. For example
the first gap of an all-six block has \(H_k=2,B_k=32\).
The delayed last marker need not precede a first marker
in Z order either. At index 12 within such a block the
delayed gap is last, while the next marker at index 13
is interior.

## A certificate on 31 piles

Use the [queue](rank-section-endpoints.md#testing-a-queue)
of thirteen ones with short-first flags 0000 for bit zero,
1000 for bit one and 0 for the leading section. Each returns
the queue. Number the vacancies of 17 starting with
\[
                 t_0=-16,\qquad
                 t_{k+1}=t_k+x_k+30F_k .
\]
For the [program](rank_section_carry.py) on a block of
duration T, take the right support at site 31 to be positive
except at the times
\[
                J=\{t_{k+1}-14:Z_k=1\}.
\]
These are precisely the drops of 30. Every member is even,
the separation is at least six and \(J\subset[4,T-30]\).
The numbers of marks are 292, 277 and 73 for the two blocks
and leading section respectively.

At entry, for preceding last gap \(l\in\{4,6\}\), take
the 31 piles
\[
             (18,0^{16},13+l,5^{10},1,3,5).
\]
The finite function **check_block** checks both incoming
values for all three programs by the inverse rule. The
ending prefix has the same form with l replaced by the
last gap of the program. It checks all section starts and
the vacancies at sites \(17\le i\le28\), which occur exactly
at \(t_k-(i-17)\) within the block. The shift of these
vacancies gives sole discharges through site 27. It also
checks the empty right neighbor at the start of each run
of 28 and the full history of 30. For each marked k the
episode on 30 begins at \(t_k-12\) and ends at \(t_{k+1}-14\),
with pile \(H_k+\min(3,u)\) at age u. The first and last
portions match at joins since the thirteen final gaps of
each program are twelve sixes and the final l. Together
these checks give arbitrary concatenations. The leading
section supplies the preceding physical rows needed for
the first programmed block.

## Closing the support by an actual suffix

Start with \(l=6\). Take the union of the translated sets J
for the chosen programs, calling it J again. Put
\(T=468+1872q\). On sites \(31+t\), \(0\le t<T+2\), place
\[
            0\quad(t\in J),\qquad 3-[t-1\in J]\quad(t\notin J).
\]
These are the [moving zeros](rank-section-capacity.md#motion-of-the-holes)
with adjusted labels three. The mass so far is
\(96+3(T+2)-4|J|\). With z blocks of bit zero,
\(|J|=73+277q+15z\). Append the pair \((0,60z)\)
and pad with zeros to width n. Every suffix pair is
\((3,3)\) or \((0,2)\) until the added pair. The initial
prefix has ample surplus for these zeros. The row thus
satisfies the Catalan inequalities and the alternating
pair rules, with mass n exactly.

In the required cone a hole moves one site left per
tick. In the interior this follows from
\((a,0,b)\mapsto(0,a-1,b+1)\), preserving adjusted labels
at least two. At site 31 the initial pile is three and
every refill is at least four. A positive pile there
cannot decrease until the next hole reaches site 32.
On the tick before each member of J, site 30 is present,
so 31 then drops, supplying a positive pile to 32. At
the member itself, 30 drops from at least five and refills
31. This proves the prescribed boundary and the certified
prefix together by induction. The padding lies outside
the dependency cone. The program also checks the physical
updates for both single blocks and both orders.

    python3 rank_section_carry.py
