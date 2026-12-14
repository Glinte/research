# Three simultaneous repetitions are necessary for a large prediction cost

The [block code](rank-wait-context.md) has one uncertain
position per block. We show that exponential loss in
prediction relative to the separate masks requires **many
different placements of these positions in both directions
of time, on the very same stretch**. It also requires many
compatible shifts of two other periodic words there.

The parameter below counts the largest family of shifts
on any one stretch. The test only reads the individual
marked masks. It can allow locally consistent combinations
that occur nowhere on the packed lap.

## The four readings

Use the reduced episode list and blocks of the
[local test](rank-wait-context.md#two-lists-seen-from-different-edges)
at a nonhead site. Keep chronological order in all four
readings. An ordinary episode has zero initial wait.
Each block contains a nonempty run of ordinary episodes
followed by a nonempty run of positive waits. Use the
common block letter H from that test.

* X gives \((R,b,P,Q)\) on the episodes of each block.
  Here b is the hit count and \(R=e+a\) is the gap of
  mask zeros, with e the preceding empty length and a
  the wait. The P bit indicates a positive wait.
* Y gives \((R',h,P,W)\) where \(R'=e+a_{\rm prev}\)
  and h is the initial pile. This comes from reflection.
* C gives \((Z,m)\) on Q episodes, with m the duration
  and Z the ticks strictly between the previous Q end
  and this Q birth.
* \(C^*\) gives \((Z^*,m^*)\) on W episodes, by reversing
  the C reading. In chronological order \(m^*=a+h\).
  The gap \(Z^*\) is taken **toward the next W**, counting
  empty stretches and one tick per intervening non-W.

On positive waits \(Q=W=1\). On consecutive ordinary
episodes \(W_i=Q_{i+1}\). Thus H fixes all Q and W
except the bits
\[
            s=Q_{\rm first\ ordinary},\qquad
            t=W_{\rm last\ ordinary}.
\]
Write c for the number of guaranteed Q positions in a
block. This is also the number of guaranteed W positions.
Hence X specifies that the block contributes \(c+s\)
letters to C, and Y specifies \(c+t\) letters to \(C^*\).
In particular \(c\ge1\).

Write \(D=Z+m\) and \(D^*=Z^*+m^*\).
X knows the whole D list with its division into blocks.
At each Q sum \(R+b\) since the previous Q, excluding
that Q and including the present one. Similarly Y knows
the divided \(D^*\) list by summing \(R'+h\) from this
W through the episode just before the next W, with
**the gaps shifted**. More precisely at W position j
with next W at l the formula is
\[
             D^*_j=\sum_{i=j}^{l-1}(h_i+R'_{i+1}).
\]
Each of the four readings has a grammar small in n and
the single-mask score M, using the
[scans on records](rank-multiple.md#three-readings).
We can use cyclic gaps throughout while taking factors
inside one fixed lap.

## One test on one stretch

Take a dyadic k and an integer \(L\ge1\). At a block
numbered zero use relative block indices j. Let \(q(j)\)
and \(r(j)\) denote the starting positions of its C and
\(C^*\) contributions, respectively, measured from the
corresponding starts of block zero. Put
\(S=\sum_{0\le j<k} c_j\).

Take triples of integer shifts \((z,d,f)\), with
\[
            |z|<k,\qquad |d|,|f|<S.
\]
At each block j in \([-10Lk,10Lk]\), put together

| Reading | Place to read |
|---|---|
| X | Block j |
| Y | Block \(j+z\) |
| C | \(c_j+s_j\) letters starting at \(q(j)+d\) |
| \(C^*\) | \(c_{j+z}+t_{j+z}\) letters starting at \(r(j+z)+f\) |

All required windows must fit without wrapping. Require
the two H letters to agree. Check that the combined
episode data reproduce both listed strings, as follows.

Start a at zero in the first ordinary episode. Continue
by \(a_i=a_{i-1}+R_i-R'_i\) on episodes. Check that the
waits have the indicated P bits, that \(e_i=R_i-a_i>0\),
and that the same gap relation holds through all internal
block boundaries. Require \(m=a+b\) and \(m^*=a+h\).
Take Z by summing the empty lengths up to each Q after
the previous Q, adding one per intervening episode.
Use the reverse rule for \(Z^*\). Skip any gap that
requires an episode outside the tested stretch.
These are necessary checks on any true occurrence.
In particular throughout the interior the shifts
preserve D by d and \(D^*\) by f.

Take a family including \((0,0,0)\), with each of the
three coordinates separately pairwise distinct. Also
require the following two lists to be pairwise distinct
**each on its own** across the family.
\[
           (s_{j-z})_{-k\le j<k},\qquad
           (t_{j+z})_{-k\le j<k}.                         \tag{1}
\]
Let \(N_L\) maximize the family size over stretches,
sites and dyadic k, with minimum one.

**Theorem.** The prediction score satisfies
\[
                         F\le\operatorname{poly}(n,M,L,N_L).
\]
In particular the [window counter](rank-product-windows.md)
can use this bound together with its separate verification
parameter. Neither \(N_L\) nor the masks need to be supplied
to the counter. This does not yet bound their growth.

A family of size \(a\ge2\) forces H to have period
at most \(2k/(a-1)\) on \([-8Lk,8Lk]\). Use the two
closest z values and the fact that each preserves H
throughout the larger interval. Likewise D and \(D^*\)
have periods at most \(2S/(a-1)\) on intervals of
length at least \(LS\) at the same place. Indeed any
nonzero z gives a period below k, so every k consecutive
blocks in the core have total c at least \(S/2\).
They contain at least the floor of \(k/|z|\) full
periods while S uses at most the ceiling. Thus the
interior checks cover \([-3LS,3LS]\) in both letter
coordinates after allowing the change of block center
for \(C^*\). Compare the closest d's or f's there.
Consequently if M stays subexponential and F is
exponential on a subsequence, some stretches must
have exponentially many repeats of **all three**
patterns as well as exponentially many different words
in each list (1).

## What we have to count

Between each pair of consecutive positive waits take
the sum E of the intervening empty lengths, including
the empty length immediately before the later wait.
Assign E to this later wait. The target letter of a block
is H and the **ordered list** of its E values.

The target is determined by X and Y via integration.
It also follows from H and either divided C reading
with one neighboring block. In the forward reading
all entries except the first are the individual Z's
of successive positive waits. The first is obtained
by summing \(Z+1\) from the start of the block through
the first positive and subtracting one plus the number
of ordinary episodes. Reversing this calculation uses
\(Z^*\) on the preceding positive and any intermediate
W's. All these determinations hold also in the interior
of a passing combination.

A small grammar for the target gives one for the bare
E list. For each target name use the first entry and
a slice of the Z grammar from one occurrence for the
remaining entries. The [record sums](rank-wait-context.md#from-block-names-to-the-positive-waits)
then give a small grammar for all positive retained waits.
With only one type of episode use the direct cases there.
It suffices by the [positive wait theorem](rank-wait-positive.md)
to bound the target's factor ratio. We count dyadic
lengths, extending shorter factors to the next dyadic
length and charging the remaining suffix directly.

## Four templates

Let \(g\ge2\) of size polynomial in \(n,M\) bound the
grammar sizes for the four readings. Enlarge g also to
bound the grammar sizes for the separate words
\[
           (D,b_{\rm previous\ Q}),\quad (D,m,m_{\rm previous\ Q})
\]
on the Q list and their reversed versions on W.
Take \(h=1000g\) and a power of two \(a_0\) between
\(10^4h\) and \(2\cdot10^4h\).

At target length u, set \(k=a_0u\). Set aside starts
lacking \(100Lk\) blocks on either side, at a cost of
\(O(Lk)\) words. For X and Y descend in each grammar to
the lowest rule containing this interval centered on
the target start. Group by rule and bin of u consecutive
offsets of the start in that rule. These give only
\(\operatorname{poly}(g,L)\) groups because the marked
interval crosses the rule's join. If the relative offset
of Y to X is fixed in a group, one X offset specifies
both readings, for at most u target words.

Otherwise H repeats with some period \(p\le 2u\)
on the central \(80Lk\) blocks on each side in all
members. Compare any two different relative offsets
as in the [prefix code proof](rank-prefix-code.md#fixing-the-shared-period).
In X coordinates the H letters of the rule equal those
of the Y rule shifted by either offset, hence have
the difference of offsets as a period.

Let B be the sum of c over a period, and put
\[
                  T=(\lceil u/p\rceil+2)B .
\]
In each of the Q and W lists any u consecutive blocks
here emit at most \(2T\) letters. Also any k consecutive
blocks have total c at least \(a_0T/8\), since they
contain \(\lfloor a_0u/p\rfloor\) full periods and
\(u/p\ge1/2\).

Now refine by rules of C and \(C^*\) containing the
complete contributions from \(50Lk\) blocks on each
side, again descending to the lowest such rule.
For each reading record the bin of T consecutive offsets
containing the start of the target block's contribution.
These refinements still cost only
\(\operatorname{poly}(g,L)\) since the marked intervals
have length \(O(La_0T)\).

Fix one final group, and take one member as reference.
For another member let \(x,y,c',c''\) be the changes in
its four offsets from the reference in X, Y, C and
\(C^*\) respectively. Use as shifts
\[
            z=y-x,\qquad d=c'-q(x),\qquad f=c''-r(y).
\]
Thus \(|z|<2u\) and \(|d|,|f|<3T\). The checks of
the test hold for these shifts on the reference.
Indeed they read exactly the true data of this other
member. At reference block j the X offset corresponds
to block \(j-x\) relative to the other start. The
Y offset of block \(j+z\) gives the same block.
The required C length up to it from the other start
is \(q(j)-q(x)\), since X fixes every cut. This gives
the stated d. Likewise Y fixes every cut of \(C^*\),
giving f. All readings fit by the margins. These
identities hold even on \([-20Lk,20Lk]\).

## Choose distinct target words in two coordinates

For every member read its target letters on blocks
\([-3u,3u]\) in X coordinates and separately in Y
coordinates, both measured from the reference.
Its original length-u factor occurs in both words
at the corresponding x and y. Choose an inclusion-maximal
subfamily containing the reference in which each of
the two words is pairwise distinct. Each chosen member
accounts for \(O(u)\) original target factors. Indeed
any omitted member shares at least one of the two
words with a chosen one. This is the
[two-direction charge](rank-wait-sender.md#counting-shifts-on-one-stretch).

Among the chosen members z cannot repeat, since
it fixes the two inputs in X coordinates. Neither
can d, since it fixes C divided by X in those same
coordinates, hence the target there. Likewise f fixes
the target in Y coordinates. Thus the chosen family
already passes everything except (1).

## Why a fixed optional pattern costs only a polynomial

Take any part of the chosen family with the **same**
first word of (1). We prove its size is polynomial in g.
The proof does not assume a small grammar for the joint
word of the optional bits and the reflected gaps.

Choose one member o in this part and put
\(\eta_i=z_i-z_o\). On the central \(k/2\) blocks
on either side, H and s are preserved by every
\(\eta_i\). For s use equality of (1) at \(j+z_i\).
For H use the two matching shifts. Thus the Q cut
pattern in the episodes is preserved, and the block
shift \(\eta_i\) corresponds throughout this core to
a constant shift \(e_i=q(\eta_i)\) of Q slots.
In particular \(|e_i|\le8T\).

For Q slot l let G and \(G'\) be the sums of R and
\(R'\) from just after the previous Q through this Q,
in each case **adding one for every intervening
non-Q episode**.
The R sums are read on X. Write \(G'_i\) for the other
sums in member i, also in X coordinates. Since the Q
cuts are preserved,
\[
                     G'_i(l)=G'_o(l+e_i).
\]
Indeed shifting the X blocks by \(\eta_i\) carries the
Y reading of o to the Y reading of i at the same
episode offsets. With \(\Delta m(l)=m(l)-m(l-1)\)
we also have
\[
        G'_i(l)=D(l)-b(l-1)-\Delta m(l+d_i).               \tag{2}
\]
To see this telescope \(G-G'_i=a_l-a_{l-1}\) on the
Q slots, use \(a_l=m(l+d_i)-b(l)\), and note that
\(G(l)=D(l)-b(l)\). Here b refers only to the Q hits.

Use the [phase lemma with an arbitrary sum](rank-window-correction.md#a-phase-lemma-with-an-arbitrary-sum).
Take as operands
\[
 \begin{split}
       A(l)&=(D(l)-b(l-1),D(l)),\\
       B(l)&=(-\Delta m(l+d_o),-D(l+d_o)).
 \end{split}
\]
Encode the coordinates by separated integer digits
large enough for the equalities of sums. Each operand
has at most \(gj\) distinct factors of length j. From
(2) and preservation of D we have exactly
\[
             A(l)+B(l+d_i-d_o)=(A+B)(l+e_i).
\]
There is no need to bound the sum. The lemma applies
with its scale equal to \(16T\) and margin multiplier
h. The shifts are bounded by \(8T\). The radius
\(32hT\) in Q slots fits with room to spare inside
the common core of blocks by the lower bound on
the weight of k blocks, or the same estimate with
\(a_0/2\) in place of \(a_0\).

The lemma partitions this part into polynomially
many classes. Throughout one such class use either
\(w_i=0\) for all members or \(w_i=e_i\) for all.
For every two members i and j, on a core of radius
\(8hT\),
\[
 \begin{split}
    D(l+w_i-w_j)&=D(l),\\
    \Delta m(l+w_i-w_j+d_j)&=\Delta m(l+d_i).
 \end{split}
\]
Refine by the value \(m(d_i-w_i)\), with at most g
choices. Integration from \(l=-w_i\) gives equality
of m in the second line in place of its differences.
This also gives equality of Z there, since each
shift \(d_j\) or \(d_i\) preserves the corresponding D.

With the zero choice, the divided C readings therefore
agree in X coordinates throughout the target window
and the neighboring blocks needed to recover E.
With the other choice, displacement \(e_i-e_j\)
is exactly the Q displacement for the block shift
\(z_i-z_j\), preserving the Q pattern. The divided C
readings now agree in Y coordinates throughout the
corresponding window. In either case H agrees there
as well. The windows fit since each u blocks cost at
most \(2T\) letters. Thus the respective target words
agree, and at most one chosen member remains in the
refined class. This proves the claimed polynomial bound.

For a fixed second word in (1), exchange X and Y,
read the W list backwards, and use \(D^*,m^*,h_i\)
in place of \(D,m,b_i\), with h now denoting the
episode's initial pile. The block shift becomes
\(-z_i\) in chronological coordinates and the C shift
is replaced by f. The known W positions and the t
bits give exactly the same cut preservation.
In detail, if episode j has W and l is the next such
episode in chronological order, then
\[
        (l-j-1)+\sum_{v=j}^{l-1}R_{v+1}
         =D^*_j-h_l-(m^*_j-m^*_l).
\]
This follows by subtracting
\(\sum_{v=j}^{l-1}(R'_{v+1}-R_{v+1})=a_j-a_l\)
from \(D^*_j-h_j\). It is the reverse form of (2).
The argument only uses the cut pattern within the
blocks, so reversing the order of the episodes
requires no new block boundaries.
The same proof therefore bounds the size of each
second-word class.

Keep one member per first-word class and then one
per second-word class, always keeping the reference.
This loses at most a polynomial factor in g. What
remains is a family counted by \(N_L\). The charge
per member, the template count and the boundary cost
prove the theorem.

## A test using only one marked mask

For a fixed site, dyadic \(k\ge2\) and integer \(r\ge1\),
group the block centers by the H word on \([-rk,rk)\).
Count distinct s words on \([-k,k)\) in each group and
separately count distinct t words there. Take the
**smaller** of these counts. One may ignore a group
when every block in its central \([-k,k)\) has common
gap sum exactly \(2l+1\) for l positive episodes.
Let \(B_r\) maximize the count over groups, k and sites,
with minimum one. This uses only the individual site's
M reading and its reversal.

**Corollary.** \(F\le\operatorname{poly}(n,M,r,B_r)\).

Take \(L=r\) in the theorem. For every family used in
the proof the centers at both shifts \(-z\) and \(+z\)
have the very same H word on \([-rk,rk)\), with enough
margin for either sign. Thus (1) costs at most \(B_r\)
unless the group was ignored.

For the exception, the common sum in a block is the
sum of all \(e+a\) on the l positive episodes plus
the empty gap before the next ordinary episode.
Each positive episode uses at least two in this sum,
and the last gap at least one. Equality forces all
these e and a values to be one. If every block in
the central interval attains equality, H alone now
fixes the target on the central \([-3u,3u]\) blocks
used for selection. Indeed the only other gaps in E
are the internal ordinary gaps given by H and the
first ordinary gap supplied by the preceding equality.
The selection therefore costs at most one member
in that case. This proves the corollary.

The same argument permits \(r\le 9L\) in the comparison.
In particular the column at nine also suffices for
the proof with \(L=1\).

## Checks

The [literal checker](rank-wait-phases.py) reconstructs
both gap lists from one marked mask and the two outgoing
readings separately from the next mask. It checks (2)
and its reverse on the full Q and W lists including
intervening episodes. On sites with both kinds it also
checks H, the integrated waits against true pile intervals,
and both computations of every E. It measures \(B_r\)
with exact factor names formed by doubling. Here are all
widths with \(B_1>1\) among widths 2 through 40 and 42,
covering 528,532 blocks in total across those runs.

| Width | Blocks | \(B_1\) | \(B_2\) | \(B_4\) | \(B_9\) |
|---:|---:|---:|---:|---:|---:|
| 28 | 1,341 | 3 | 3 | 1 | 1 |
| 29 | 2,889 | 2 | 1 | 1 | 1 |
| 31 | 28,403 | 8 | 2 | 1 | 1 |
| 33 | 11,219 | 6 | 2 | 1 | 1 |
| 35 | 54,345 | 12 | 3 | 1 | 1 |
| 36 | 11,522 | 2 | 2 | 1 | 1 |
| 37 | 111,949 | 15 | 7 | 2 | 1 |
| 39 | 217,253 | 22 | 9 | 2 | 1 |
| 42 | 66,688 | 28 | 12 | 5 | 3 |

The counts can include windows whose shifts fail the
other checks of the theorem.

    python3 rank-wait-phases.py
    python3 rank-wait-phases.py 37 38 39 40 42
