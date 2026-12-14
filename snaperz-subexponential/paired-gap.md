# Counting even laps from rounded gaps

Take the [paired walks](paired-history.md#the-binary-walks) at
width \(n=2m\). Number marks from zero. Keep a separate word
for each rounded gap
\[
              g_i=(H_i-H_{i-1})/2,\qquad 1\le i<m.
\]
Each word runs over the p times starting at the phased packed
root. Set \(A_i=[g_i=1]\), \(B_i=[g_i=0]\), with \(A_0=B_m=0\).
Choose one of two families of additional **binary** words.

* Record \(R_i=A_i\mathbin{\mathrm{XOR}}B_{i+1}\) at each
  interior mark \(1\le i<m-1\) except \(1,3,7\).
* At a contact between marks i and \(i+1\), call the left
  mark blocked if it would otherwise have gone straight.
  For each \(1\le i<m\) record two separate bits. Bit
  \(U_i\) says that **either** mark \(i-1\) or i is blocked.
  Bit \(V_i\) says that either of these two marks has a
  contact with its right neighbor but is unblocked.
  These words omit the side of the event. In particular
  \(U_i=V_i=0\) unless \(B_i+B_{i+1}=1\).

Let Z be the largest number of distinct length-k substrings
divided by k among the individual gap and selected binary
words for any positive k, with a lower bound of one. Use
ordinary substrings without wrapping.

**Theorem.** From n alone the [counter](paired_gap.py) gives
the packed period, midpoint bit and physical pulse count in
deterministic \(\operatorname{poly}(n,Z)\) bit work. The
growth of Z and the sufficiency of the gap histories alone
are open.

    from paired_gap import Gaps
    print(Gaps().packed(14))
    print(Gaps().packed(14, contacts=True))

## Finding the free acceleration from one gap

Write \(v_i(t)=H_i(t)-H_i(t-1)\) and
\(\alpha_i=(v_i(t+1)-v_i(t))/2\). Let \(a_i\) be the
acceleration with the following mark removed. At mark zero
the first site stays occupied and \(H_0\) is the alternating
phase bit. Thus \(a_0=1-2H_0\). For \(i>0\),

* At \(g_i=0\), two marks have rounded to one site. Their
  original sites are distinct, so the two marks arrived
  with velocities \(+1,-1\) and leave with \(-1,+1\).
  Thus \(a_i=1\) and both adjacent times have gap one.
  There cannot be two consecutive zero gaps in space.
* At \(g_i=1\), the mark would go straight, so \(a_i=0\).
* On reaching \(g_i\ge2\) from one, mark i arrived with
  velocity \(+1\), so \(a_i=-1\). While the gap remains at
  least two this acceleration alternates, even at a contact
  on the right, since the mark would already reverse.

Consequently \(a_i\) comes from a finite scan of just \(g_i\).
The first packed gaps are all zero or one. At a contact on
the right, mark i must depart to the left. The correction is
\[
     F_i=A_i B_{i+1},\qquad \alpha_i=a_i-F_i.
\]
Here \(F_0=F_{m-1}=0\). With
\(X_i=g_i(t+1)-2g_i(t)+g_i(t-1)\), it follows that
\[
          Y_i=X_i-a_i+a_{i-1}=F_{i-1}-F_i.             \tag{1}
\]
Each Y in this identity is a sum of two letter maps on
individual gap histories. Storing Y as a single word could
couple their clocks. The counter keeps the two terms separate.

## A verifier for either choice

At a literal update keep the gap record
\((g_i(t-1),g_i(t),g_i(t+1),a_i(t))\) and one separate phase
record. At time zero use the preceding packed row with opposite
phase, which fixes the packed tape. Take a proposed block of
copies from the correct past, with independently chosen offsets.
Check its first frame against the actual update. Compare
consecutive records of each gap for overlap and the free
acceleration rule. Compare consecutive phase bits for alternation.
This forces the current and previous gaps and the free
accelerations at the next frame, assuming correctness up to it.

With the first family use \(R_0=B_1\), \(R_{m-1}=A_{m-1}\)
for \(m>1\). At the three omitted interior marks every
contact blocks by the [classification below](#the-cuts-where-every-contact-blocks).
Use \(R_i=A_i-B_{i+1}\) with the two operands separate. Check
\[
 2Y_i=(A_{i-1}+B_i-R_{i-1})-(A_i+B_{i+1}-R_i).
\]
Reduction modulo two and induction from \(R_0\) force the correct
binary R at every mark. Then \(A_i+B_{i+1}-R_i=2F_i\) forces
the true \(X_i\) and hence the next gaps by (1).

For the second family the correct pulses satisfy
\[
      U_i=F_{i-1}+F_i,\qquad U_i+V_i=B_i+B_{i+1}.
\]
Check the second equality and
\[
 U_1+Y_1=0,\qquad U_i-Y_i=U_{i+1}+Y_{i+1},\qquad
 U_{m-1}-Y_{m-1}=0.
\]
These checks define integers \(f_0=0,\ f_i=f_{i-1}-Y_i\)
and guarantee \(U_i=f_{i-1}+f_i\) with \(f_{m-1}=0\).
The verifier never explicitly forms the long sum defining f.

To prove uniqueness, first look at any i with \(B_i=1\).
The next gap must be one since this **single** gap record
came from a true earlier copy. Therefore \(X_i=2\) and \(Y_i\)
is correct. The differences \(f_{i-1}-F_{i-1}\) and
\(f_i-F_i\) are equal. Their sum is the error in the proposed
binary \(U_i\), an even number of magnitude at most one.
Both differences must vanish. This determines all f on
contacts and immediately after them.

Now go from left to right with \(f_{i-1}=F_{i-1}\).
If either \(B_i\) or \(B_{i+1}\) is set, \(f_i\) has already
been fixed. Otherwise both pulses at i are zero by their
checked sum, so \(f_i=-f_{i-1}=0=F_i\).
This proves all the pulses and all the next gaps correct.
At \(m=1\) both families are empty and only phase is needed.

## Construction and checks

Use the [separate sum verifier](carry-return-linear.md) for all
these equations, with at most six terms per equation, checking
overlaps with a one-letter delay. The first failed test marks
exactly the first wrong frame by the induction above. The
[online discovery algorithm](carry-return-patterns.md#discovery-and-termination)
then works without initial grammars. The free accelerations
cost only a constant number of starting states per rule.
Keeping the previous and following gap adds two positions to
the window and the phase bit has period two. Thus the usual
grammar and round bounds are polynomial in \(n,Z\).

For the return test intersect prefix matches of just the gap
records and phase. The phase and successive gaps reconstruct
all H at two successive times by summing gaps from \(H_0\).
Their minima give the occupied sites of the tape. Therefore
a match forces the phased return, and every full lap matches.
The ordinary last particle at the midpoint is at
\(H_{m-1}-(m-1)\) by the paired retiming. Test
\(H_{m-1}=3m-2\) at that time and apply the
[pulse formula](counting-results.md).

The [tests](test_paired_gap.py) compare the gap update with
literal controlled swaps on every packed lap through width
26, compare both counters with the scalar reference through
width 14, perturb independent source offsets, and test a
single final error after over 500 million frames on a
repeated grammar. Both counters also gave period 468 and
451 physical pulses at width 18.

    python3 -m unittest test_paired_gap

## The cuts where every contact blocks

Write \(G_i=B_{i+1}-F_i\). At \(G_i=1\) the two marks
touch, yet deleting the right mark would make no difference
to the left mark's turn. The three even
[unimodal return kernels](unimodal-return-kernels.md) of size
at least four explain all cuts at which this event is uniformly
absent.

**Theorem, computer assisted.** Fix \(i\ge1\) and
\(r=2i+2\). The following are equivalent.

1. \(G_i\) vanishes on the packed lap at every even width
   \(n\ge r+2\).
2. It vanishes on the packed lap at width \(r+2\).
3. \(r\in\{4,8,16\}\).

Thus at these three cuts \(F_i=B_{i+1}\) is already a
single-gap observation. For every other r, at width \(r+2\)
the first occurrence is given by the following table.
Time t here counts ordinary sweeps from the all-one phase.
The corresponding paired time counting from packed is \(t+r\).

| Cut r, excluding 4, 8, 16 | t |
|:---|---:|
| 2 modulo 4 | 4 |
| 12 modulo 16 | 18 |
| 4 modulo 16 | 438 |
| 24 | 472 |
| 32 | 1909 |
| 64 | 367181 |
| 8 modulo 32, at least 40 | 457 |
| 16 modulo 32, at least 48 | 455 |
| 24 modulo 32, at least 56 | 1381 |
| 0 modulo 32, at least 96 | 4867 |

**Particle test.** Put \(s=n-1+t\) and let P denote ordinary
one-based ranks from packed. At paired time
\(q=s-(m-1-i)\) let \(z=P_r(s)\). Then
\[
 G_i(q)=1\quad\Longleftrightarrow\quad
 z=P_{r+1}(s),\quad z\equiv t\pmod2,\quad z-P_{r-2}(s+1)\ge2.
\]
Indeed \(z=H_i(q)-i-B_{i+1}(q)\) by the
[paired retiming](paired-history.md#the-binary-walks).
Since \(H_i(q)\) has parity \(s+i\), the displayed parity is
equivalent to \(B_{i+1}=1\). At this contact the right mark
has site \(H_i(q)\), giving the tie to particle \(r+1\).
Also \(B_i=0\), so \(P_{r-2}(s+1)=H_{i-1}(q)-i+1\).
The difference in the test is therefore \(2g_i-2\).
At a contact we always have \(z\le r-2\), since mark i
has site at most \(3i\) and \(H_i\le3i+1\).

**Kernel cuts.** For \(r=4,8,16\) use the
[section at the head](unimodal-return-kernels.md#3-a-canonical-first-return-with-the-full-endpoint-and-clock).
Each excursion begins with at least \(r+1\) particles
at zero and r zeros following the head. During the initial
pipeline and injections, each occupied site from 1 through
\(r-1\) is a singleton. A tie of ranks r and \(r+1\) among
the first r sites is possible only at zero. During independent prefix
motion the two ranks are separated. On collapse they travel
in the same descending pile starting at \(r-1\). The first
pile site is too high for a contact by the preceding bound.

At each further positive site \(z\le r-2\), exactly z
particles precede the pile. This holds initially at \(r-1\)
and each descent adds one singleton to the pile. Thus at
the next tick exactly \(z-1\le r-3\) particles precede it.
In particular \(P_{r-2}(s+1)\ge z-1\), excluding the final
inequality of the test. The packed root belongs to this
section, proving the claim on the whole lap.

**All other cuts.** The [checker](paired-gap-check.py)
tests the table for every even r through 162. At width
\(r+2\) the two marks in the test are the last two marks.
A nonblocking contact says the last occupied site has the
rounding parity and the last four sites through it read
0011. The checker verifies this directly on the paired
tape. It separately compares the particle test to the
rounded walks on all packed laps of even width through 26.

Use the [eroder certificate](rank-shadow.md#why-the-finite-comparison-suffices)
for widths 128 and 160 through 4868 steps. For \(r\ge132\),
ranks \(r-2,r,r+1\) lie wholly after the common eroding
prefix of initial length 128. Increasing both the cut and
the width by 32 therefore translates all three positions
by 32 on this horizon. The particle test is unchanged for
every \(0\le t\le4867\), including its lookahead. Reduce
r to the interval from 132 through 162. Its listed time
is at most 4867 and depends only on the residue modulo 32,
which completes the classification.

    python3 paired-gap-check.py
