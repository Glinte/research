# Searching for short clocks

For \(C=4^s,\ s\ge1\), let \(A\) and \(B\) be the actions
of \(C\) consecutive ones and zeros, respectively, on a
nonempty string of divider digits. Consider a cycle of \(A\)
of length \(R\) on which \(B\) fixes every state. At each state
record the last pulse count over the two drives. Require the sums
of the idle and active counts over the cycle to have opposite
parity. This is the condition that preserves an odd count in
the [period lift](divider-growth-clock.md) from a nonempty
odd-pulse source.

The [search](divider_growth_search.py) gives the following
**exact maxima over every string length**.

| \(C\) | Maximum \(R\) | Maximum \(R\) with equal idle counts at all states |
|---:|---:|---:|
| 4 | 1 | 1 |
| 16 | 1 | 1 |
| 64 | 32 | 8 |

Thus the 64-tick lift and its [random-access
variant](divider-growth-access.md) attain both bounds. At
\(C=256\) a search restricted to twenty digits and one first
trigger position recovers \(R=1024\). Optimality there is open.
These are bounds for one particular method of lifting cycles.

## Replacing the dormant prefix

For any nontrivial cycle as above there is another with the
same length, table sums and multiset of idle counts that starts
with a string of 2s and then a 3, at rank \(j\le\sqrt C\).
Only one prefix per \(j\) is therefore needed.

To see this, first observe that any prefix of digits different
from three has the [mask dynamics](divider-masks.md). More
explicitly, set \(d_i=2-z_i\), and
\[
   S_r=\sum_{i=1}^r d_i4^{v_2(i)},\qquad
   T_r=\sum_{\text{set bits } b\text{ of }r}3\cdot4^b.
\]
The mask \(F_r\) requires a three in the base-four time digits
at the set bits of \(r\). Its first hit is at \(T_r\).
For \(i=h+2^a\) with \(a=v_2(i)\), the bound
\[
   S_{i-1}\le T_h+4^a-i\le T_{i-1}
\]
follows by setting all labels to two. Indeed the full sum
\(2\sum_{\ell=1}^{2^b}4^{v_2(\ell)}=3\cdot4^b-2^b\).
Partition the first \(h\) indices into blocks according to its
set bits in descending order. Each block gives the full sum
at its own size, by alignment. The last \(2^a-1\) indices
give \(4^a-2^a\).

When \(F_h(S_{i-1})=1\), it follows that \(S_{i-1}\) lies
between \(T_h\) and \(T_h+4^a-1\). Its base-four digit at
position \(a\) is zero. Consequently the function \(L_i\)
in the mask construction vanishes at \(S_{i-1}\) in either
case, and \(3-z_i=1+d_i\) is the correct initial coordinate.
Thus the trigger of rank \(r\) is \(F_r(t+S_r)\).

If the whole string is shorter than \(\sqrt C\) and has no
three, it returns under \(A\). If at least \(\sqrt C\)
positions are present but the first \(\sqrt C-1\) have no
three, those digits return under \(A\), emitting a single pulse
in the block. The next digit therefore takes the value three
within four sampled states. We may choose a starting state with
first three at some \(j\le\sqrt C\).

Write \(S=S_{j-1}\). The original trigger at rank \(j-1\)
is a shift by \(S\) of the one with all preceding digits
equal to two. In the latter trajectory no hit occurs in
\([0,S)\), since \(S\le T_{j-1}\). The same holds in
\([iC,iC+S)\) for every \(i\), since the period divides \(C\).
The case \(j=1\) has \(S=0\).

Replace the first \(j-1\) digits by twos, retain the three and
rewind the suffix after \(j\) by \(S\) ordinary slots under
constant input one. After \(S\) active ticks the new trajectory
has the original state from rank \(j\) onward and receives the
same inputs there for all future times. At each sampled state
the two suffixes are related by \(S\) ticks under a constant
input, the trigger at rank \(j\), since it cannot change in
those \(S\) slots. An idle block uses exactly this same constant
input on the suffix because the earlier digits stay frozen.
The \(S\)-tick permutation commutes with the idle block and
rotates the sampled idle pulse word. This preserves idle
returns and counts. The active cycle length is unchanged by
the time shift, since both prefixes through \(j-1\) return at
every sample. The total active count is unchanged as well.

## Bounding the length

At the chosen sample the trigger at \(j\) drives the suffix
under constant ones during the idle block. That suffix must
therefore have ordinary period dividing \(C\). The [minimum
period table](cut-time-divider-loop.md) bounds its length by
1, 3 or 8 at \(C=4,16,64\), respectively. Adding the maximum
first trigger position gives length limits 3, 7 and 16.
For general \(C\) a weaker finite bound comes from causality.
At rank \(C\) or later, the first \(C\) outputs do not depend
on the input, so the two totals would agree.

## Extending one digit at a time

Keep the two \(C\)-tick pulse words from each state in active
cyclic order. A further digit can return on every idle block
exactly when each idle word has weight divisible by four.
Let \(b\) be the total active count. The new digit therefore
extends the cycle by the factor \(4/g\), where \(g=\gcd(4,b)\).
Try initial digits \(0,\ldots,g-1\), since whole active cycles
shift the digit by \(-b\) and exhaust each class. To compute
the two new words at one state, use that digit minus the
number of earlier pulses from the respective word, modulo
four. Carry the ending digit from the active block into the
next state. Repeat through all \(4/g\) copies.

The optional minimum-length filter uses the fact that a
quadrupling is followed by a stationary step, as the next
digit visits every phase above each old time. Thus \(d\)
remaining digits can multiply \(R\) by at most \(2^{d+1}\).

Run `python3 divider_growth_search.py` to reproduce the maxima
and the 256-tick witness. The [tests](test_divider_growth_search.py)
also compare phase reduction with direct pulse traces.
