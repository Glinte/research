# Widest letters on the reduced kernel permutation

The [marked alphabet](rank-gap-word.md) of a packed lap can be
bounded using only reduced permutations and their single-step
peak heights. The two alphabet sizes are equivalent up to a
linear factor. There is also an intrinsic necessary test for
every proper letter using only the permutation of its own size.

The test admits **exponentially many different proper prefixes**
even in the native even sectors. They occur across different
cycles of the same kernel section. Which of them can occur on
the packed cycle remains open.

## One mask per return

Use the [pre-close section](rank-prefix-kernel.md) at a kernel
\(r=2,4,8,16\), with free time \(q=1,5,15,435\) respectively.
Write \(d=2r-1,\ n=r+w,\ w\ge1\). Each step from v gives
\[
        T_w v=A^q E P^d v,\qquad L(v)=d+q+v_0.
\]
Here v is a Catalan row of width w in occupancies. In the actual
lap this block takes \(Q_q\Vert v\) to \(Q_q\Vert T_w v\)
where \(Q_q=A_r^q 1^r\). Count the outputs of the block, so
the input is excluded. The packed cycle uses the T-cycle of
\(R_w\). For any smaller width i let \(h_i\) be the maximum
height of its block **minus r**, computable by the same reduced
[formula](rank_prefix_kernel.py).

Write \(x_1,\ldots,x_w\) for the particle positions of v.
Let \(v^{(i)}\) be the occupancy row of the first i positions,
padded to width i. The mask on the step out of v is
\[
        M_i(v)=[h_i(v^{(i)})\ge x_{i+1}-1],\quad 1\le i<w .
\]
It records exactly which physical cuts \(r+i\) have a contact
in the block. The cuts through r always have a contact.

Indeed until the first contact the right particle is fixed at
\(r+x_{i+1}\) and the prefix evolves in isolation. Its first
output reaching the threshold is a contact, even if an isolated
advance would be blocked there. For \(x_{i+1}>0\) the prefix has
the same reduced head and hence the same block length. Otherwise
the two neighboring particles are pulled into a common pile at
the first tick, and the threshold test also succeeds. Thus the
mask at width w consists of the mask at width \(w-1\) on the
truncation, followed by one peak comparison. No original lap is
needed for this computation.

## Comparing alphabets

Use the [widest-letter rule](rank-gap-word.md#which-row-to-write)
on one T-cycle, replacing ticks by blocks and contacts by the
masks. At each block end record the qualifying prefix of the
**output** T-row in particle coordinates. Use the singleton
\((0)\) if none qualifies. Denote the number of different
letters by S. Let \(\sigma\) be the physical alphabet of that
same section cycle, and \(L=d+q+w\). Then
\[
          S\le w\sigma,\qquad
          \sigma\le \big(2(n-1)+L\big) S .                  \tag{1}
\]
Both words use their own cyclic pasts. In particular S suffices
in place of the root alphabet in [gap descent](rank-gap-descent.md).
The other, finite gaps still require their own estimates.

A reduced prefix witnessing a block mark of size i corresponds
to the first \(r+i\) physical particles. The exterior cut stays
free for all witnessing blocks. Truncating to these particles at
either endpoint gives the same block evolution, also backwards
since T is a permutation. The first particle beyond r is always
included, and its pile size at a block start is known exactly
since the exterior stays free. Thus block lengths agree too.

For the first inequality, at the first physical coverage of
these \(r+i\) particles within the witness, the physical letter
includes all of them. Coverage occurs in the last witnessing
block. Truncate this letter to \(r+i\) and advance to the next
pre-close state, including the current output if already there.
It is identifiable as \(Q_q\) followed by a positive pile at
site r. Indeed cut r is free at this state, so it can occur only
in the q free outputs of a block, where \(Q_1,\ldots,Q_q\)
are distinct by first return to a positive terminal. This
recovers the reduced letter given i. The same argument for a
singleton uses the first coverage within one block, since a
singleton means that cut \(r+1\), if present, was free there.

For the second inequality take a physical letter ending at t.
Choose a cut a realizing it and take its longest witness, starting
just after the previous contact at a. Call I and J the first
and last blocks touched by this witness. Over the **complete**
blocks I through J let W be the width of the physical first
component. It contains the desired letter. At the first block H
by which this component is connected, the reduced letter has
width at least \(W-r\). Use that letter as the code. For
\(W=r+1\) take \(H=I\).

Lift the code to a pre-close row by prepending \(Q_q\).
Its orbit agrees with the actual one through particle W from
the start of H to the end of J. If it contains particle \(W+1\),
that particle also agrees and stays stationary. To see this,
backwards from the end of H use the inverse at the free output
of cut W. Forwards use the isolated evolution below the fixed
threshold. If the code ends at W, simply use isolation. These
arguments also apply on the whole block H, since the block
length is known from the recovered starting row.

* When \(I=J\), give the offset of t in its block. Compute the
  clipped widest letter there using only this block so far.
  The original witness is available and cut W stays free.
* When \(I<J\), give a and a bit for \(H=J\). In that case
  take the first a-contact in H. Otherwise take the first
  a-contact strictly after H. This is t in either case since
  there are no earlier a-contacts in the witness. At t use the
  candidate of this specific cut a on the lifted orbit.

For the last instruction the current row through \(W+1\)
determines the previous contact at a and the most recent contacts
at all cuts through W needed for the candidate. At a itself,
undo the current contact if needed as follows. There is **no**
need to invert a possibly different right neighbor at t. In
the cross-block case there is a known contact-free preceding
tick in the witness, and the reconstruction includes that tick
if it is in H or later. If t is the first tick of H, use the
recovered input to H. From this preceding row, the
[backward threshold test](rank-gap-word.md#the-earlier-contact-times-agree-as-well)
gives the previous contact at a. The same test on the current
row gives the other required ages. If the code ends at W,
the candidate is capped there, which is valid because the
original witness could not cross W. This proves (1).

## Filtering proper letters on smaller cycles

For each T-cycle of width i mark its peak blocks, those on
which \(h_i\) attains its maximum over the cycle. Keep the
full-width endpoints whose witness lies entirely in one run
of **nonpeak** blocks. Call the union of retained rows at
this width \(U_i\).

Every nonsingleton proper reduced letter on the packed lap
belongs to \(U_i\) at its own width i. Indeed the witness
evolves on \(T_i\) below the threshold set by the stationary
right particle. At the eventual closing tick the isolated
prefix reaches this threshold, by the
[sub-peak argument](rank-prefix-kernel.md#a-bound-independent-of-the-enclosing-width).
Packed return guarantees a closing tick, even when the smaller
cycle never reaches its own terminal. Hence the witness misses
every peak block.

Conversely every retained witness lifts to a prefix witness
on the section with one more particle. At the start of the
nonpeak run append a particle one above the physical cycle
maximum. This is a valid Catalan position, and the particle
stays free on every output of the run and meets the prefix in
the next peak block. The lifted widest letter may be longer
than the indicated prefix.

The [census](rank_gap_kernel.py) computes these sets without
the original lap. It tabulates Catalan rows of successive
widths, so this is still exponential work. For a full-width
letter the shortest witness length is the age of the oldest
last contact plus one. Comparing this to the number of
consecutive nonpeak blocks implements the test.

| i | Catalan rows | Packed T period | S | Full packed letters | \(\lvert U_i\rvert\) |
|---:|---:|---:|---:|---:|---:|
| 4 | 14 | 1 | 1 | 1 | 1 |
| 5 | 42 | 4 | 4 | 4 | 5 |
| 6 | 132 | 2 | 2 | 2 | 19 |
| 7 | 429 | 4 | 4 | 4 | 103 |
| 8 | 1430 | 2 | 2 | 2 | 335 |
| 9 | 4862 | 8 | 8 | 7 | 1357 |
| 10 | 16796 | 10 | 10 | 10 | 4664 |
| 11 | 58786 | 12 | 12 | 10 | 16975 |
| 12 | 208012 | 16 | 16 | 16 | 61079 |

## An exponential obstruction in the native sectors

Take \(r=16,\ q=435\). For s bits take the reduced input v
with positive entries
\[
                 2,\ 3^{470},\ B_1,\ldots,B_s,
\]
where \(B_j\) is either \((1,3)\) or \((3,1)\). Pad with
zeros to its mass \(i=1412+4s\). The complete pre-close
row \(Q_q\Vert v\) has width \(m=16+i\). It is Catalan,
and lies in the [native even sectors](defect-front.md).
Indeed \(Q_q=(2,0,4,0,0,1,1,0,2,0,2,0,2,1,1,0)\), so the
last zero pairs with the two, and all later positive pairs
are odd.

This block has length 468. Every reduced cut meets in it.
On the first output the two leading particles are pulled
together and the remaining positive sites stay contiguous on
the first tail sweep. This leaves only the boundary between
the second and third particles. The first injection at tick
32 pulls the leading tail pile into the newly released unit,
joining this boundary too.

The rightmost site advances by one on each of the first **469**
ticks. Indeed a consecutive positive interval extending to the
right edge with first pile at least two passes a unit all the
way to the next zero. Allow the gate before this interval to
pull that first pile instead. Start the argument one site
later, using the next three, which retains at least two even
without incoming flow. More explicitly, on each tick discard
one leading site of the string of threes. The next site begins
with three and receives zero or one, sends one, and ends with
at least two. Every later positive site receives and sends
one, so the remaining threes are preserved. The 470 initial
threes permit all 469 steps, with ample trailing room.

Thus this first block is strictly below a later peak. Its
full-width output qualifies for \(U_i\), and the \(2^s\)
outputs are distinct by invertibility. Moreover one can
preserve the native parity in the lift. Write b for the
initial rightmost position. Append **two** particles at
\(b+470\) in the initial row, extending the width by two.
This even site pairs with a preceding zero and lies at most
at m. The two particles stay fixed and free of the original
prefix throughout the first block, meeting it at the next
tick. Consequently the same exponentially many distinct
prefixes occur across actual larger even section cycles.

This rules out a bound based only on native parity, the
kernel-section test and exclusion of peak blocks. It does
not give exponentially many letters on a single packed lap.

For any of the four kernels put \(l=d+q+2\). The identical
construction takes \(l+2\) threes, giving reduced width
\(3l+8+4s\). The block has length l and the first injection
is at tick \(d+1\). Each q is odd, so \(Q_q\) is staggered
with a trailing zero, and l is even as required for the
appended pair. For example at kernel two the larger native
section cycles have width only \(30+4s\).

The [tests](rank_gap_kernel_tests.py) compare reduced masks and
both alphabet inequalities on all section cycles through reduced
width five for the four kernels. They check the packed filter
through width nine and replay the four two-bit examples at
every kernel.

    python3 rank_gap_kernel.py 12
    python3 -m unittest rank_gap_kernel_tests
