# A constant support record requiring a cut every three records

The four [repetition decoders](support-repeat.md) can require
linearly many pieces even for a single repeated letter. Use the
same definitions on the first inverse lap from a Catalan input.
At site 12, counting from zero, the following aligned native word
has letter \((z,m)=(1,5)\) throughout. Append sixteen zeros.

    1 3 0 0 3 5 0 2 0 6 1 3 0 0 3 3 1 1 0 4

Append any Catalan suffix of primitive period q. The new lap has
period \(p=\operatorname{lcm}(36,q)\). On this one site the exact
minimum number of pieces after the prescribed trim is **p/18**.

## Certificate

The [finite check](support_constant_tests.py) verifies the initial
Catalan inequalities, native sector membership, primitive period 36,
maximum occupancy ten and a permanently empty last cell of the
36-site word. At the join, the ordinary sweep therefore sees
a zero on the left after sweeping the prefix. This gives independent
evolution and proves the period formula in both time directions.

The inverse lap starts at a zero of site 12. Its records, including
the one ending on the return to the initial row, read
\((A B C A D C)^{p/36}\), with the following marks.

| Record | \(b\) | \(\chi\) | \(u\) | \(w\) | U at the five positive ticks |
|---|---:|---:|---:|---:|---|
| A | 2 | 1 | 0 | 1 | 01110 |
| B | 4 | 0 | 1 | 1 | 11110 |
| C | 2 | 1 | 1 | 0 | 11010 |
| D | 2 | 0 | 1 | 1 | 11110 |

A consecutive piece is valid exactly when it omits B or omits D.
Without B, b is constant. Without D, b determines \(\chi\).
A piece containing both B and D includes A and C between two
successive occurrences of B and D in one order or the other.
A and D contradict the first and third decoder rows, B and D
the second, C and D the fourth.

Thus at most one position marked B or D can lie in each piece.
The trim deletes the first A and last C, leaving p/18 such positions.
Cutting immediately before every one except the first attains the
bound.

## Scope

* With [silent products](local-history-products.md) of width
  \(n-36\) as suffixes, the piece count is \(2^{\Theta(n)}\)
  at every sufficiently large width. Each separate adjacent support
  pair has period \(O(n\log^2 n)\), since it lies in a single
  block or crosses a permanently empty end cell. The same upper
  bound holds for the pair factor ratio.
* With [aligned dividers and padding](rank-alignment-orbits.md#choosing-the-suffix)
  the piece count is \(\Omega(n^{23/5})\) at every sufficiently
  large even width, within the native sectors.

The silent join excludes erodibility and hence the packed orbit.
Moreover, the extension allowing two phases per letter works here
with a single piece. B and D have opposite record parities, so
\((\chi,u,w)\) determines b given parity. The example leaves open
both the packed bound and the use of a bounded phase multiplier.

    python3 -m unittest support_constant_tests

## A decoder for (1,4) using the reflected left pair

There is a direct factor bound for the shorter letter \((1,4)\)
on a packed lap, with no piece count hypothesis. For a fixed site,
the number of distinct length-k factors of \((b,\chi)\) wholly
inside such stretches is at most **5gk**, where g is the size
of a binary grammar for the following single record word.

For each positive run of S write \((a,h)\), where \(a=m-b\) is the
initial number of ticks with L zero and h is the positive amount
received at birth. This word is available from the left pair alone
on a packed lap. In fact it is the reversal of the list of
\((a,b)\) from the same pair. By the
[reflection rule](support-mirror.md#a-record-available-at-the-end-of-a-run),
the incoming transfer and the following a copies of 01 give a
reflected positive run with h copies of 11 followed by a copies of
01. Reading the reflected lap backwards gives the claimed swap.
The two ramps identify that reversed lap with the original packed
one. Thus \(g=\operatorname{poly}(n,D)\) for D the separate support
pair factor ratio, by the [run grammar](support-repeat.md#proof).

### Five states

The local calculation applies to arbitrary trajectories, including
mixed lengths m. Require one zero immediately before each run,
and either \(a\le1\) or \((a,b)=(3,1)\). This covers all unit-gap
stretches with \(m\le4\), since a cannot be two. With one of five
entrance states, the [decoder](support_constant.py) recovers the
whole \(\chi\) word from \((a,h)\).

On the empty tick write \(d=x_{i+1}\) and \(v=s_{i+2}\), with
zero exterior. Retain the three bits
\[
             Q(d,v)=([d>0],v,[d=1\text{ and }v=0]).
\]
The first bit is u since right support persists on an empty tick.
Only five states are possible. The table gives the next state at
the empty tick immediately after the run. Write \(Q=Q(d,v)\).

| Condition | \(\chi\) | Next state |
|---|---:|---|
| \(a=0\) | 0 | \(Q(h-1,v)\) |
| \(a>0, u=0, h=1\) | 1 | Q |
| \(a=1, u=0, h>1\) | 1 | \(Q(0,[h>2])\) |
| \(a=1, u=1\) | 0 | \(Q(h,v)\) |
| \(a=3, u=0, h>1\) | 1 | \(Q(2,[h>2])\) |
| \(a=3, u=1, d=1, v=0\) | 1 | \(Q(1,[h>1])\) |
| Other \(a=3, u=1\) | 0 | \(Q(2,v)\) |

For the proof use the [local rule](local-history.md#1-enough-local-information)
and [discharge choices](gap-transfer.md#all-choices-on-one-block).
Let U and V be the supports at the two right sites on the run.
For \(a=0\) or \(1\), u fixes all of U, since the last b bits are
\(1^{b-1}0\). For \(a=3\) with \(u=0\) the choices are 0000 at
\(h=1\) and 0110 otherwise. For \(a=3\) with \(u=1\) they are
1010 and 1110. In 1010 the pile at \(i+1\) on tick one must be
one. Otherwise it sends a positive amount to \(i+2\) on tick one,
which persists through tick two and prevents the drop on tick three.
The tick-one pile is \(1+dv\), so \(v=0\). Also V must vanish on
tick one, forcing \(d=1\). Conversely \(d=1,v=0\) forces that
drop on tick one and thus 1010.

For the next state, the pile sent by the final discharge is the
last pile at i minus one. If U is always zero then V persists.
Otherwise the last positive stretch of U ends just before the
final discharge of i. Throughout this stretch its pile stays
fixed until the drop, so the next v says whether that pile exceeds
one. If U starts positive and never drops early, the pile is
\(1+dv\), giving the original v back. After a drop at the first
tick of i the new pile is \(h-1\). After the drop into tick two
of 1010, i sends h on tick two. These cases give the table.

### Charging the factors

Each \((a,h)\) factor has at most five resulting discharge words,
regardless of the starting state. On a \((1,4)\) stretch, \(b=4-a\)
is known as well. A size-g grammar supplies at most gk factors of
length k. This bound applies across all such stretches together.
One can therefore omit these repetitions from the K hypothesis of
the [sufficient condition](support-repeat.md#a-sufficient-condition-for-counting).
Factors meeting the margins are still charged as there.

More generally, on any one repeated template of unit gaps with
\(m\le4\) and period d, the same argument gives at most \(5dgk\)
factors, by choosing the starting phase for m. The d factor
prevents an immediate uniform bound for long templates.

## Longer gaps and changes of the discharge bit

On any stretch with m equal to three or four, allowing the two
lengths to alternate and **arbitrary zero gaps**, split at changes
of \(\chi\). At most \(2+2R\) pieces suffice. Here R counts
records before the last on which
\[
                           b-h\ge m-2.
\]
The left side is the change in total mass strictly before i from
the beginning of this record to the beginning of the next, by the
[prefix increments](gap-transfer.md#a-single-cyclic-word-per-cut).
In particular for constant m four a rise of at least two is
necessary at each change from zero to one. If every record has
\(h\ge b-1\), two pieces suffice. If \(h\le b\) throughout,
at most \(n+2\) suffice because the mass can rise by at most n
in total.

To prove this, consider a record with \(\chi=0\), even allowing
arbitrary m on this record. The right support is \(1^{m-1}0\),
so the pile sent by the final discharge is
\[
                        d=h+a-1=m-1-(b-h).
\]
If \(d\ge2\), the right neighbor starts the zero gap positive
and the third bit of Q is false. Both facts persist throughout
the gap. Indeed a positive right pile of size y with next support
one becomes \(y+1\). With next support zero it becomes one, and
its neighbor receives \(y-1\), positive unless the third bit
was already true. Thus at the final empty tick we still have
\(u=1\) and the third bit false. The five-state table forces
\(\chi=0\) on any next run of length at most four. The table
uses only the last empty tick for that one run.

Every change from zero to one therefore has \(d\le1\). There
are at most R such changes and at most one more change in the
opposite direction. Each resulting piece satisfies the first
decoder row even without phase information. This bounds the
effect of a monotone prefix mass on longer-gap repetitions,
leaving the number of large rises in general open.
