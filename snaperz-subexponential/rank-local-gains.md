# Resolving transfer ambiguities except at the first gain in a block

Use the [two-mask ambiguity test](rank-ambiguity.md) on inverse
packed laps. It can ignore **every** run with no gain and even
every run preceded by a run with a gain. This is possible even
if transfer choices on runs without gains vary a great deal.
The other collision pair one site to the left supplies a
separate reading. One addition synchronizes the relevant part
of that reading with the original pair.

## Test

For each site j from 1 to n−2 take the masks
\[
 A=M_{j-1},\quad B=M_j,\quad C=M_{j+1},\qquad
 M_i=[x_{i-1}>0][x_i>0]
\]
with exterior zeros. Use the same records as before on the
clock of the runs of B ones. Number these from zero in time order.
All subscripts in identities are cyclic modulo the number r of
runs. Use \(\bar i=r-1-i\).

* Record \(P_i=(w_i,b_i)\), with b the length of the run and
  w the C word in the preceding gap of B zeros. Include any
  trailing gap in the first record. Put \(R_i=|w_i|\).
* Put \(g_i=[w_i\text{ contains a one}]\). A one is a gain at
  the center site. Let \(K_i\) be the slice of w from first
  through last one, empty if none.
* For \(g_i=1\) put \(T_i\) equal to the last bit of w.
  Otherwise put \(T_i=[b_i=1]\). Write \(V_i=T_{\bar i}\).

In the original ambiguity test, **replace V by**
\[
                   Z_i=(1-g_{i-1})g_i V_i .
\]
Thus a mark requires another equal P window with opposite Z
at its center. As before one can exclude either projection's
period-two windows, now using P and Z. Take k over powers of
two, use windows \([i-k,i+k)\) with no wrapping and count
marks in k consecutive positions. Write H for the largest
count and D for the largest factor ratio of any two adjacent
collision masks, with a minimum of one.

**Theorem.** From n alone the existing counter takes
\(\operatorname{poly}(n,D,1+H)\) bit work to compute the
packed period, midpoint bit and pulse count. No three masks
taken jointly enter the growth hypothesis. Neither growth
bound has been proved subexponential.

## Which transfers can the preceding column see?

Let \(u_i\) indicate a positive transfer from j to its right on
the **last tick of the preceding B run**. Thus \(u_i=\eta_{i-1}\)
in the [transfer difference](rank-gain.md#a-difference-from-two-readings-of-the-same-word).
Write \(a_i\) for the initial duration of the current positive
run of site j before B becomes one. Write
\[
                  J_i=[a_i=1],\qquad Q_i=[b_i>1](1-J_i).
\]
The pair (A,B) by itself supplies the joint word of \((R,b,Q)\).
Indeed in the preceding B gap count the ticks strictly after
the last A hit, taking zero for a gap with no hit. By the
[gap decoder](rank-gain.md#which-part-of-the-gap-is-occupied)
this number equals one exactly for \(J_i=1\). Only a short
lookback is needed for J. At j equal to one, A and J both vanish.

There are two cases.

* **No gain.** Then \(u_i=Q_i\). If \(a_i=0\), right support
  persists across the empty gap and the first B tick has
  \(C=[b_i>1]\). If \(a_i>0\), right support is absent on
  the first active tick, so \(u_i=0\). If additionally
  \(b_i>1\), right support appears at B entry. This forces
  \(a_i=1\), since two initial ticks with right support absent
  would leave an isolated singleton until B entry.
* **At least one gain.** Then \(u_i=V_i\) by the reflected
  initial and final bits of the gain word. Also J can be
  read from P alone here. Count from the first gain through
  the first B tick inclusive, calling this number e. Then
  \(e_i=a_i+u_i\) by the
  [isolated wait formula](rank-isolated.md#two-reflection-axes).
  Since \(a_i\) is positive and cannot be two, \(J_i=[e_i=2]\).

In particular \(D_i=g_iQ_i\) is available from P alone on
**all** records, using zero off the gains. The gain core
\(K_i\) equals the reversal of \(K_{\bar i}\) by the
[reflection on units](rank-gap-odd.md#an-erased-clock).
Thus g and K are also available on the reversed P word.

## The synchronization

Call a word small if it admits a binary concatenation grammar
of size polynomial in n and D. The two separate pairs of
collision masks give small grammars for P and for \((R,b,Q)\)
by [splitting at run boundaries](rank-ambiguity.md#from-the-joint-record-to-the-period).
The finite list of distinct gain cores can use common names
on P and the reversed reading, reversing the strings as needed.
Only polynomially many names occur since each is a projection
of a P letter. These are size arguments on the true lap.

Set
\[
       X_i=(1-g_i)u_i=Q_i-D_i,\qquad Y_i=g_i u_i=g_i V_i .
\]
The identity \(u_{i+1}-u_i=T_i-V_i\) becomes
\[
   \underbrace{V_i-Y_i+Y_{i+1}}_{L_i}
       =\underbrace{T_i-D_i+D_{i+1}}_{F_i}
        +\underbrace{Q_i-Q_{i+1}}_{N_i}.                 \tag{1}
\]
Read L on reversed P, F on P and N on (A,B). All three
words are small separately. Moreover one can append the B
lengths and the gain core as separate coordinates to (1).
In full the three letters satisfy
\[
    (L_i,0,0,K_i)=(F_i,R_i,b_i,K_i)+(N_i,-R_i,-b_i,0).
\]
Encode the coordinates in a base exceeding twice the largest
absolute field, using integer core names. All fields take
\(O(n)\) bits since the packed lap is shorter than \(4^n\).
The [addition theorem](additive-history.md) gives a small
joint grammar. Integrate N from the true initial bit of Q
by a two-state scan. Now \(X_i=Q_i(1-g_i)\) is available jointly,
since K detects g. Thus
\[
                          T_i=L_i-X_i+X_{i+1}.
\]
This recovers P in the joint grammar. Indeed for nonempty K,
w ends with K followed by \(1-T_i\) zeros. Two trailing zeros
are impossible since the first tick after a gain has pile
at least two and sends a positive amount if the right is empty.
Pad on the left to length R. For empty K take all zeros.

This proves that **P, Q and L jointly are small without any
ambiguity assumption**. In particular P can also be enriched by
Q and L when testing for equal forward windows.

## Finishing the count

Z is small on the reversed reading since g is palindromic.
With H as in the test the [shift argument](rank-ambiguity.md#a-counting-lemma-for-two-words)
gives a joint grammar of P and Z of size polynomial in
\(n,D,1+H\). Repeat (1) with
one more coordinate, Z on both L and F and zero on N.
This is permitted because Z is available with the reversed P
on the left and now also with P on the right. It yields the
same joint grammar as before with Z attached.

Whenever \(g_{i-1}=1\), the final gain-word bit gives
\(u_i=T_{i-1}\). Consequently
\[
                  u_i=X_i+Z_i+g_{i-1}g_iT_{i-1}.
\]
This gives all transfer marks jointly with P. Expanding P back
onto the tick clock gives the
[marked mask decoder](rank-gain.md#resolving-marks-with-transfers-in-the-preceding-column).
Site one has support equal to its left mask. This proves the
counting theorem, including discovery of the histories.

## Where a remaining ambiguity must occur

Consider two equal P windows with k at least two and different
Z bits at their centers. Both must have a gain at i after a
gain-free run. Let d be the number of zeros in w before the
first gain. The [short-gap decisions](rank-gain.md#decisions-available-from-b-and-c)
force \(d\ge6\) and \(e_i\ge6\). In particular
\(|K_i|\ge4\), and the previous R is neither one, two nor
four. At the two occurrences one has \(a_i=e_i\) and the
other \(a_i=e_i-1\). Each is a positive a, so the distance
to the last A hit within the preceding B gap equals this a.
The two histories on the previous column must therefore
differ by one tick in **where that last hit occurs**. Aligning
that distance at the remaining gain starts without extra
information is open.

## Checks

The [checker](rank-local-gains.cpp) uses the [original
scanner](rank-ambiguity.cpp) on P and Z. It checks both readings
of J on gains, the transfer formula without gains, (1), recovery
of T, and finally every recovered transfer against the literal
trajectory. The optional direct window comparison tests the
ambiguity marks.

    g++ -std=c++17 -Wall -Wextra -pedantic -O3 rank-local-gains.cpp -o /tmp/gains
    /tmp/gains --all --check $(seq 2 29)
    /tmp/gains --all $(seq 30 48) 50 51

Even **without** the period-two filter, only three checked
widths have any ambiguity. Each has peak one, at k equal to
one only. Here are the first witnesses, with zero-based sites
and centers.

| Width | Period | Site | Center |
|---:|---:|---:|---:|
| 43 | 2232314 | 25 | 87371 |
| 47 | 21589350 | 25 | 16135 |
| 51 | 22472283 | 22 | 789749 |

Thus H with the filter is zero at every checked width. A window
of length two always has period two. This finite check leaves
the general growth of H open.
