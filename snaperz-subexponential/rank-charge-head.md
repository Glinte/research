# Exact charge counts at the first sixteen sites

Use inverse time on the packed lap with \(n\ge17\) and the
[signed charges](rank-clock-charges.md) at the receiving sites
\(1,\ldots,16\). Let \(N(W,k)\) count distinct cyclic k-words.
For a nonempty selection A of sites write \(u_A\) for their
simultaneous charge word.

At each visit to the [sixteen-zero section](section-prefix-recognizer.md)
the row begins with \((16+c_j,0^{16})\). Number the visit times
\(S_j\) in increasing inverse time, extended periodically in both
directions. The section calculation gives
\[
 S_j-S_{j-1}=466+c_j,\qquad 1\le c_j\le n-16.
\]
Write C for the cyclic word of the \(c_j\) in section time.
Define the ordinary tick word
\[
            Y(t)=(c_j,S_j-t)\quad(S_{j-1}<t\le S_j).
\]

**Theorem.** For \(A\subseteq\{1,\ldots,15\}\), take
\[
 R=\max_{i\in A}(i-1),\qquad E=\min_{i\in A} e_i,
 \qquad D=E-R
\]
using the table below. Then

* For \(1\le L\le D\), the **set** of L-words of \(u_A\)
  depends only on the set of letters in C. In particular
  \(N(u_A,L)\le\sum_{c\in C_{\rm distinct}}(466+c)\).
* For \(L\ge\max(D,n+450-D)\),
  \[
                     N(u_A,L)=N(Y,L-D+1).                    \tag{1}
  \]
* Adding site sixteen gives, for \(L\ge\max(451,n+450-D)\),
  \[
                 N(u_{A\cup\{16\}},L)=N(Y,L+1).             \tag{2}
  \]

These are identities of factor partitions after shifting start
times. In particular all seven-site windows fully within sites
1 through 15 have the **same long factor counts after translation
of the length**. For \(n\le210\) their \(2n\)-words see only
the set of section letters, since \(D\ge421\). This finite range
does not extend the short-count conclusion to growing n.

## Two marked charges per visit

For \(1\le i\le15\) put \(q_i=i-1\). Between \(S_j\) and
\(S_{j+1}\), excluding the latter, the charge word at i is
zero except for the following pattern.

* At offset \(q_i\) it has \(-(c_j+\lambda_i)\).
* Strictly between offsets \(q_i\) and \(e_i\) it has a fixed
  word with maximum absolute value \(M_i\).
* At offset \(e_i\) it has \(c_{j+1}+\lambda_i\).

At site sixteen it is zero except for
\[
                   u_{16}(S_j+15)=c_{j+1}-c_j.              \tag{3}
\]

| i | \(e_i\) | \(\lambda_i\) | \(M_i\) |
|---:|---:|---:|---:|
| 1 | 450 | 14 | 12 |
| 2 | 449 | 12 | 10 |
| 3 | 450 | 12 | 10 |
| 4 | 445 | 10 | 8 |
| 5 | 450 | 10 | 8 |
| 6 | 449 | 8 | 6 |
| 7 | 450 | 8 | 6 |
| 8 | 435 | 6 | 2 |
| 9 | 450 | 6 | 4 |
| 10 | 449 | 4 | 4 |
| 11 | 450 | 4 | 2 |
| 12 | 445 | 2 | 2 |
| 13 | 450 | 2 | 2 |
| 14 | 449 | 0 | 0 |
| 15 | 450 | 0 | 0 |

For a finite proof, take the
[section decomposition](section-prefix-recognizer.md#1-a-disjoint-prefix-description)
in reverse. On the first sixteen sites the segment from one
section visit to the next has the prefix rows of the width-17
lap with two changes.

1. On the initial inverse ramp through offset 15, the moving
   pile at offset v is \(16+c_j-v\). Its support is unchanged.
2. At offset 451 the first sixteen sites are all ones. The
   drain read backwards has rows \((a,1^{15})\) for
   \(a=2,\ldots,1+c_{j+1}\), inserting \(c_{j+1}-1\) extra
   ticks with all sixteen occupied. The final ramp has the
   same supports as at width 17 and a changed head.

Indeed the intervening 436 rows are the fixed autonomous
prefixes and the final ramp is the usual expansion in reverse.
Site sixteen itself is born at offset 16 with pile \(c_j\),
is occupied throughout the autonomous part by the Catalan
bound, and empties on the last reverse drain step. Its left
neighbor is positive at offset 451 and for the subsequent
drain rows before the drop, giving \(c_{j+1}\) collisions.
This proves (3).

The [template check](test_rank_charge_head.py) takes the
467 rows of width 17. On every site from 1 through 15 the first
and last births are distinct, on transitions \(q_i,e_i\).
The last run includes offset 451. The table follows by counting
collisions and subtracting the birth piles at this one width.
The initial pile change subtracts \(c_j-1\) from the first charge.
The extra ticks add \(c_{j+1}-1\) to the last. All other charges
are unchanged. The strict inequality \(M_i<1+\lambda_i\)
makes both marks recognizable from individual letters.

## Reading the time left

For the first claim take starts \(S_{j-1}+R<t\le S_j+R\).
When \(L\le D\), the window ends strictly before \(S_j+E\).
All of its charges are determined by \(c_j\) and the offset
of t from \(S_{j-1}\). Each such c supplies all \(466+c\)
starts, giving the assertion.

For (1) use the length-L window starting at t. Record the
labels \((c_j,S_j-t)\) satisfying
\[
                 S_j\ge t-R,\qquad S_{j-1}< t+L-E.           \tag{4}
\]
These are exactly the labels of the blocks met by Y on
\([t-R,t+L-E]\), inclusive. Each such block contains at least
one tick, so that word and the list determine each other.

Every negative or positive mark inside the window supplies one
label in (4). A positive mark gives \(S_{j-1}-t\), hence also
\(S_j-t\) by its value. Conversely the two possible mark times
\(S_{j-1}+E\) and \(S_j+R\) for a label in (4) are at distance
\(466+c_j-D\le n+450-D\le L\). The earlier is before the
exclusive end and the later is at least t. They cannot both
miss the window. Thus the labels are recoverable.

The labels locate all marks. They also locate all intersecting
fixed words. Indeed if the fixed word following \(S_j+q_i\)
meets the window and \(S_j\ge t-R\), the label at j satisfies
(4) since \(S_j<t+L\) and successive starts are at least
467 apart. If \(S_j<t-R\), the label at \(j+1\) satisfies (4)
since \(S_j>t-450\) and \(L\ge D\). That label also locates
\(S_j\). This proves the claimed partition identity.

For (2) replace (4) by
\[
                S_j\ge t-15,\qquad S_{j-1}<t+L-15.           \tag{5}
\]
This is the list for Y on \([t-15,t+L-15]\). It contains (4)
and determines (3) throughout the window. Conversely start with
(4). The first block in (4) contains \(t-R\). At most one
earlier block is needed to include \(t-15\), and its end time
is known. If needed, read (3) there with the 15-tick shift to
get its label. Going forward from the first block in (4),
every next label needed by (5) follows from (3) at the known
end time plus 15. A zero charge just copies the excess.
This proves (2).

## All lengths and the section clock

Let \(g(W)=\max_{k\ge1} N(W,k)/k\). Then \(g(C)\) and
\(g(u_A)\) for **every** nonempty subset of the first sixteen
receiving sites bound one another up to polynomial factors
in n, uniformly in the subset. In particular the first seven
joint histories and the lone site-sixteen difference have
equivalent subexponential tests at all lengths.

Indeed \(g(Y)\) and \(g(C)\) are within a factor \(n+450\):
k section letters and one offset determine k ticks, while
\((n+450)k\) ticks begun at a block start give k section letters.
An initial Y letter and (3) give all successive Y letters, even
through zero differences. Conversely two successive Y letters
give the shifted charge. This proves the comparison for site
sixteen alone. For the other cases use (1) and (2) above their
cutoffs, and monotonicity of the factor count at shorter lengths.
The cutoffs and shifts cost only polynomial factors.

These identities reduce the head question to a word on the
induced return orbit. Bounding the complexity of that word and
controlling the remaining sites are open. See the
[spectrum measurements](rank-charge-spectrum.md) for the change
at the first seven-site window reaching site seventeen.

Run the certificate and independent factor-partition checks with

    python3 -m unittest test_rank_charge_head
