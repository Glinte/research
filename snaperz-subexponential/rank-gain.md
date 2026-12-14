# Reading a site's missing support from collisions on its left

Use the inverse packed trajectory at times 0 through \(p-1\),
cyclically. Write \(S_j=[x_j>0]\), with exterior zeros, and put
\(M_j=S_{j-1}S_j\). The [two collision masks](rank-gap-odd.md)
at a site are consecutive M's.

**Theorem.** For every width it suffices to bound the factor
ratio of the following words, one per receiving site \(j>0\).
At each tick read
\[
       (B,C,F),\qquad A=M_{j-2},\quad B=M_{j-1},\quad C=M_j .
\]
Here F is zero except at starts h of C runs with at least
**seven preceding C zeros and six preceding B zeros**.
On such starts take \(F(h)=A(h-2)\).

In particular three consecutive collision masks suffice, even
at odd widths. The extra observation beyond the usual two masks
is one bit at the indicated starts only. It can equivalently be
the parity of one empty stretch on the preceding site, as
specified below. The new record uses a joint word with those
bits attached. The [two-mask theorem](rank-local-pairs.md)
uses this decoder to obtain a bound for unmarked pairs alone
at odd widths as well.

Let D maximize one and the number of different length-k factors
divided by k over these words and positive k, without wrapping.
Then the exact packed period, midpoint indicator and pulse count
take \(\operatorname{poly}(n,D)\) bit work from n alone. This
uses the existing [support counter](support-mirror.md) and its
[separate support and collision criterion](rank-gap-odd.md#when-the-support-word-is-already-available).
No list of starts, lengths or bits is needed in advance.

## Which part of the gap is occupied?

Fix a receiving site j. Call the supports on sites
\(j-3,j-2,j-1,j\) respectively \(V,U,L,S\).
Each S run ends with a nonempty C run. Indeed a positive pile
changes to \(1-L+xS_{j+1}\), so it empties only on C. Once
the left neighbor is present it persists as long as S is
positive, including the first subsequent empty tick. Every
receiving site is empty at the root and positive at the all-one
row.

For a C start h let R count the preceding C zeros. Their S
word is \(0^z1^a\), where z is the preceding empty length and
a the initial part of this S run with L zero. Thus \(z\ge1\)
and \(R=z+a\). Let d be the distance in ticks strictly between
the last B hit **in that gap** and h. Set d to zero if there
was no hit.

* If \(a>0\), the tick just before the S birth sends a positive
  amount from its left. The left pile disappears on that tick
  because L is zero at the birth. Consequently this is a B
  hit. It is the last one because L stays zero until h.
  Thus \(d=a\). The d ticks form a whole empty stretch at the
  left site.
* If \(R=1\) then \(a=0\) and the only tick in the gap cannot
  have B positive. Otherwise the left pile would disappear just
  before h.
* Suppose \(a=0,\ R>1\). Then \(z=R\). The first empty tick
  has left pile one because it stays empty a second tick.
  The preceding tick had both L and S positive, so producing
  that one requires U positive then. U persists to the first
  empty tick, giving B there. Also the left pile at \(h-1\)
  exceeds one to create S at h. It must itself have been born
  on the preceding update since \(S(h-2)=0\) would reset a
  positive left pile to at most one. Hence there is a last B
  hit before \(h-1\). It drops L, which then stays empty up
  to and including \(h-2\). Otherwise it would have to vanish
  again at a later B hit. Thus \(d-1\) is the whole empty
  stretch at the left site and is positive.

In the last case the birth of L needs \(U(h-2)=1\), and
\(U(h-1)=0\) since otherwise L would vanish just before h.
Therefore \(A(h-2)=1\). In contrast, if \(a=d\ge2\) then
\(L(h-2)=L(h-1)=0\) and the U pile at \(h-1\) must exceed
one to create L at h. Thus \(U(h-2)=0\) and \(A(h-2)=0\).

The [forbidden empty lengths](gap-transfer.md#restrictions-from-the-preceding-cell)
2 and 4 now give the complete decoder.

| d | a |
|---|---|
| 0, 2, 4 | 0 |
| 1, 3, 5 | d |
| at least 6 | \(d(1-A(h-2))\) |

For d at least 6 the empty length on the left after the last
B hit is \(d-F(h)\), so its parity together with the known
parity of d determines F. This also shows that eligibility can
be checked on B and C alone by the two short lookbacks in the
theorem. Indeed a gap with R greater than one always has a B hit.

## Factor bound

Scan backwards. C implies S. At each start h decide whether
to fill the preceding B zeros with S ones, stopping at the first
B hit. This decision needs the preceding six ticks only.
If the previous gap has just one tick, detect it by \(C(h-2)\).
In every longer gap the last B is either visible in those six
ticks, giving d exactly, or the long case applies. Once a B
hit is reached, the remaining C zeros have S zero. When the
decision is to leave the gap empty no filling is needed.

Hence a factor of length k of S is determined by the corresponding
factor of the marked word with six preceding ticks and a single
bit for a fill started beyond the right end. This gives at most
\(2D(k+6)+6\) factors including the initial exceptions.
Three consecutive M histories taken **jointly** also supply
the marked factors with a constant extension. All adjacent pairs
are available among the marked words, including the final pair
by appending an exterior zero. The head has constant support.
The all-width criterion quoted above finishes the proof.

## Threshold and checks

The boundary at six is attained on one packed lap. At width
29, site 24, take \(h=1839,2761\) respectively. Both gaps
have \(R=7,d=6\). From \(h-8\) through h the masks are

    B       110000001
    C       100000001
    M_25    000000000

The two values of a are 6 and 0, with \(A(h-2)=0,1\).
Thus even adding the immediate right collision history on that
window does not distinguish the cases. This local example
leaves open a decoder using longer contexts.

The [check](rank-gain-check.py) compares decoded supports with
literal trajectories on all Catalan cycles through width nine
and packed laps through width 29. For a general cycle lacking
any C hit the checker supplies the initial S bit, which is then
constant. The following counts sum over all receiving sites.

| Width | C starts | Eligible | F ones |
|---:|---:|---:|---:|
| 21 | 5122 | 378 | 199 |
| 25 | 11987 | 1071 | 500 |
| 29 | 38050 | 3431 | 1532 |

    python3 rank-gain-check.py

## Resolving marks with transfers in the preceding column

The two masks themselves often suffice to decide the extra bit.
On the width-29 lap only **53 corrections** are needed by the rule
below. Write \(D_0\) for the factor ratio of the original unmarked
pairs and N for the largest number of corrections on any one
pair of masks. Then the counting cost is
\(\operatorname{poly}(n,D_0+N)\). Alternatively use the factor
ratio of the pair with the corrections attached, which can still
be small with many corrections.

### A clock of B runs

Take \(j\ge2\), since site one already has \(S=C\).
Study site \(j-1\), so its left and right collision masks are B
and C. Each B run is the final part of a positive run of L.
List them in order from the packed root. Write

* \(t_i\) for the final tick of the i-th B run, \(b_i\) for
  its length, and \(R_i\) for its preceding gap of B zeros,
* \(w_i\) for the C bits in this preceding gap,
* \(\eta_i\) for the bit saying that the pile at \(j-1\)
  at \(t_i\) exceeds one, sending a positive amount to site j.

The gap in the first item is measured in ticks. Read cyclically
when looking at neighboring runs. On each interval after \(t_i\)
through the start of the next B run, the C bits are
\[
                     q=w_{i+1}\Vert[b_{i+1}>1].
\]
Indeed when B is one, C is one up to but excluding the last tick
of the B run. If q lacks a one, then \(\eta_i=0\). A positive
transfer would leave S occupied until at least the first tick of
the next B run.

Otherwise let d be the number of zeros before the first one in q,
and let k count the remaining bits after it. The first one is
a C start at \(h=t_i+d+1\). This is exactly the d of the first
decoder, since \(B(t_i)=1\), \(C(t_i)=0\), and B then stays zero
through \(h-1\). Thus
\[
          \eta_i=[a=d],\qquad F(h)=1-\eta_i\quad(d\ge6),
\]
where the second formula applies only for the indicated d.
Here \(d\ge1\) since L is empty just after \(t_i\). If the transfer
succeeds L first reappears at h. Otherwise it comes one tick
earlier. Consequently the initial L-positive length with U
absent in the next run of L is exactly \(k+1-\eta_i\).
Every F decision needed by the earlier decoder occurs this way.

### Decisions available from B and C

Apply the following rules whenever applicable.

1. With no one in q set \(\eta_i=0\). With a one and
   \(d<6\), take \(\eta_i=d\bmod2\) by the earlier table.
2. With a one and \(1\le k\le4\), take \(\eta_i=k\bmod2\),
   since \(k+1-\eta_i\) cannot equal 2 or 4.
3. If \(w_i\) contains a one, take its last bit as \(\eta_i\).
   A one means a gain before the B run. On the final tick
   before B a gain gives a pile of at least two, and a zero
   resets it to one. The pile stays constant through all
   subsequent triple-positive ticks up to the discharge.
4. If \(w_i\) has only zeros and \(R_i\) is 2 or 4 then
   \(\eta_i=0\). The preceding empty interval of L cannot have
   length \(R_i\), so at least one initial L tick with U absent
   occurred. Without gains the pile then resets to one.
5. For \(R_i=1\) and \(d\ge6\) take \(\eta_i=[b_{i-1}>1]\).
   The only gap tick must have L empty, so this run of L
   starts with its B run, with no gains.

For the last rule the next empty length of L is at least five
by the d formula. Use the
[neighbor restrictions](gap-transfer.md#restrictions-from-the-preceding-cell)
on the current and preceding L runs. The current arrival amount
H is at least \(b_{i-1}\), with equality if the previous L run
also started with B. In the remaining case the length of the
current U-positive stretch through the birth tick, capped at five,
is \(\min(5,b_{i-1}+1)\). Since the next L gap exceeds one this
cannot be two. Thus \(b_{i-1}=1\) forces \(H=1\), and larger
values force \(H>1\). The final pile equals H.

### One possible drop per block

Start a new block at index zero and at every index i with
\(b_i=1\) or a one in \(w_i\). Within each block the bits
\(\eta_i\) are nonincreasing. Indeed for any noninitial index
we have no gains and C positive at the start of the B run.
If \(\eta_{i-1}=0\), the preceding q has its first one at that
start, so \(k=0\) and the initial L-positive part has length
one. It resets the pile to one and gives \(\eta_i=0\).

In each block mark all bits through the last known one as ones,
and all bits from the first known zero as zeros. The unresolved
bits form one interval, possibly empty. A **correction** is the
first zero in that interval, if one exists. Place its bit at the
corresponding \(t_i\) in the pair word. This suffices to recover
the entire interval. Equivalently mark only a failed transfer at
that position. Its corresponding C start is an eligible F query,
since every other case has already been resolved.

These steps take a fixed number of finite-state scans in either
direction. For instance one can locate the last and first
known bits in each block by a backwards and forwards scan.
All tests on gap lengths and positions need only capped counters.
A cyclic scan may use its state at the seam. Attach decisions
at the corresponding B ends and propagate them to the first
C one through the next B start. Thus the original marked factor
bound applies with polynomial loss by running each grammar
rule from each possible state. Adding N marks to a pair word
introduces at most Nk new length-k factors. This proves the
stated cost bound. The corrections are used to bound the actual
words, without being supplied to the counter.

### A difference from two readings of the same word

There is a second formula for the transfer bits. Use all r
runs of B, with \(\bar i=r-1-i\). On this clock form
\[
 T_i=\begin{cases}
     \text{last bit of }w_i&\text{if }w_i\text{ contains a one},\\
     [b_i=1]&\text{otherwise}.
 \end{cases}
\]
Then
\[
                       \eta_i-\eta_{i-1}=T_i-T_{\bar i}.
\]
In particular the unmarked pair of masks determines all these
differences by reversal, even where the local rules leave choices.

To see this, write \(w_i=0^{z_i}v_i\) with \(z_i\) the preceding
empty length of L. The
[reflection on units](rank-gap-odd.md#an-erased-clock) gives
\(v_{\bar i}=\operatorname{rev}(v_i)\), and the
[reflected arrivals](support-constant.md#a-decoder-for-14-using-the-reflected-left-pair)
give arrival amount \(b_{\bar i}\). When v contains a one,
its final bit is \(\eta_i\) by rule 3 and its initial bit is
\(\eta_{i-1}\) by persistence of S during L zeros. If v is empty
then \(\eta_{i-1}=[b_i>1]\) and \(\eta_i=[b_{\bar i}>1]\).
For nonempty all-zero v both transfers are zero. Here
\(b_i>1\) is equivalent to \(b_{\bar i}>1\). A unit incoming
pile leaves S empty throughout, and a larger one sends a
positive transfer on the first v tick, forcing that tick to
be the last of v and C to be positive on B entry.

Equivalently define \(e_i\) to count ticks from the first C one
in \(w_i\) through the first B tick inclusive, using \([b_i>1]\)
when there is no such one. Then
\[
 e_i-e_{\bar i}=\eta_{i-1}-\eta_i .
\]
Indeed \(e_i+T_i\) is one in the absence of gains. With gains
it is two plus the length from the first gain through the last,
inclusive. This uses that v cannot end with two zeros if a
gain occurred, by the [gain contraction](rank-gap-odd.md#contracting-the-gains).

The two readings may each be inexpensive without a bound on
their joint alignment. This identity alone does not provide
a fast construction of the marked words.

### Checks of the transfer rule

The same [checker](rank-gain-check.py) verifies both difference
identities, every decided transfer, and reconstruction of all
F marks using only the indicated corrections on packed laps
through 29. The counts below sum over sites.

| Width | Unresolved bits after propagation | Blocks with unresolved bits | Corrections |
|---:|---:|---:|---:|
| 21 | 64 | 64 | 4 |
| 25 | 169 | 169 | 17 |
| 29 | 590 | 575 | 53 |

## A separate transfer list controls the next site's activation bits

Assume small binary concatenation grammars for the pairs of
collision masks and, separately, for the word of \(\eta_i\)
on each B-run clock. No placement of those bits on physical ticks
is assumed. Then **one bit per C run saying whether its a is
positive** also has a small grammar. All costs in this implication
are polynomial in n and the source sizes. At site one the bits
are constant. The following argument applies for \(j\ge2\).

Let \(N_i\) count C runs inside the i-th positive run of L.
Let \(G_i\) count runs of ones in \(v_i\), equivalently in
\(w_i\). Then
\[
                N_i+T_i=1+G_i,\qquad
                N_i-N_{\bar i}=\eta_{i-1}-\eta_i .
\]
Indeed if there are no gains then \(N_i=[b_i>1]\).
When v ends in a one the final B stretch adds no new C run.
When v has a gain but ends in a zero, its last zero follows
a one and sends a positive amount to the right, so the first
B tick starts one further C run. This proves the first equality.
The second follows from \(G_i=G_{\bar i}\) and the transfer
difference formula.

Both N and its reversal have small grammars. The list N counts
the runs of ones in each gap word \(w_i\) extended by the single
bit \([b_i>1]\). A grammar rule can store its unfinished fragments'
first and last bits, counts and lengths. Joining two rules
completes at most one new gap, with the cyclic seam handled
separately. Equivalently give each distinct gap word its own
name, as in the [contraction argument](rank-gap-odd.md#contracting-the-gains).
This also gives \((N_i,e_i,T_i)\) jointly.

The [addition theorem](additive-history.md) now gives a joint
grammar of N, its reversal and the transfer differences.
Integrate with the initial bit by a two-state scan to recover
\((N_i,\eta_{i-1})\) jointly. For \(N_i>0\) output
\[
                       \eta_{i-1}\,0^{N_i-1}.
\]
For \(N_i=0\) output nothing. An incoming transfer to S on
the previous L discharge keeps S positive through the following
L zeros. This yields exactly one C start with a positive a,
the first start of that L run. Without the transfer S is empty
through those L zeros. All later C starts in that run have
a zero since L stays positive. The root is empty at both sites,
so the resulting list has the right origin. Use binary doubling
for long strings of zeros since \(N_i\le p<4^n\).
The [checker](rank-gain-check.py) compares both identities
and the emitted list to the true runs through width 29.

One can retain \((N_i,e_i,T_i)\) jointly with the bits in
this proof. Encode \((N_i,e_i,1-T_i)\) as three digits in
base \(4^n+2\). Subtraction of the mirrored letter is the
same three-place sum of \(\eta_{i-1}-\eta_i\) at every index.
Apply addition to the resulting scalar words. This also allows
the core of \(v_i\), from first through last one, as a further
digit using the reversed core on the mirror side. The two
names there agree by reflection. The transfer list thus
controls the shape of the gain intervals. The length of a
completely isolated initial stretch need not be visible in
those intervals.
