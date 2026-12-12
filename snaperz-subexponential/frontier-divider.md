# A triangular base-four permutation on erodible states

For \(r\ge0\), start with arbitrary digits \(z_1,\ldots,z_r\)
modulo four. Make a left-to-right pass with input one. Each digit
adds its input modulo four, then sends one if the **new** digit
is three and zero otherwise. Call the resulting permutation
\(U_r\). In symbols,
\[
 b_1=1,\qquad z'_j=z_j+b_j\pmod4,\qquad b_{j+1}=[z'_j=3].
\]
Its inverse subtracts the bits determined by the digits before
the inverse pass. Write \(p\) for the primitive period of the given
digit state and \(M\) for the sum of the final bits \(b_{r+1}\)
over the lap.

**Theorem.** A Catalan word \(X(z)\) of width \(12(r+1)\) realizes
one pass by 56 inverse ordinary sweeps. It is erodible, in the
alternating even sectors, with occupancies at most six and all
prefix surpluses at most five throughout its orbit. Its primitive
ordinary period is **\(56p\)** and it makes exactly \(6M\)
terminal-one visits. The constructor uses \(O((r+1)^2)\) small
integer operations.

Thus the whole permutation, including arbitrary initial digits,
can be studied outside the Catalan dynamics. This concerns
general erodible inputs. The packed root has larger maximum
occupancy at every width here.

## A local rule for replacing the last two sites

Work in inverse time. Put
\[
 f(a,b)=a[b=0]-[a>0].
\]
With virtual zero sites outside a Catalan row, its inverse sweep
updates a site by adding the incoming flux from its left edge and
subtracting the outgoing one to its right. This follows by the
[inverse flux rule](ring-parking.md), or by inspecting the inverse
gates from right to left. At the final site the virtual right
flux vanishes since its occupancy is zero or one.

Retain a prefix of a known trajectory, omitting its last two
sites. Record the following signal at the cut. For occupancies
\(a,b\) on either side take

| Symbol | Condition | Flux | Required first site of a replacement |
|---|---|---|---|
| `.` | \(a=0\) | 0 | any |
| `-` | \(a,b>0\) | \(-1\) | positive |
| digit \(d\) | \(a>0,b=0\) | \(d=a-1\) | zero |

In particular a digit zero imposes a condition even though the
flux vanishes. A replacement meeting those requirements preserves
the entire prefix trajectory. Its own update is the isolated
inverse sweep followed by adding the specified incoming flux to
the new first site. Indeed isolating it only removes this flux.
The final site of a replacement must again stay at most one.

## The finite blocks

A slot consists of 56 inverse sweeps. Input one means the following
word. Input zero means 56 dots.
```text
2.....--0.2.....--0.....................................
```
Only the first 19 positions can be nontrivial. Thus delaying a
word by 34 ticks within its slot loses no symbols.

Start with a seed and use the following 14-site replacements, each
adding 12 sites. Occupancies are written without separators.

| Name | Word |
|---|---|
| Seed | `150000111300` |
| 0 | `04020002310000` |
| 1 | `02020013310000` |
| 1a | `02110013310000` |
| 1b | `04000013310000` |
| 2 | `02310002310000` |
| 3 | `00111151020000` |

The seed takes no incoming flux. It returns after one slot and
emits word one at its last two-site cut. Its first ten occupancies
distinguish all 56 phases. The replacements act as follows. In
each column the bit after a comma denotes the emitted word,
delayed by 34 inside the slot.

| Start | Input zero | Input one |
|---|---|---|
| 0 | 0, 0 | 1, 0 |
| 1 | 1a, 0 | 2, 0 |
| 1a | 1b, 0 | unused |
| 1b | 1, 0 | unused |
| 2 | 2, 0 | 3, 1 |
| 3 | 3, 1 | 0, 0 |

All eleven blocks, counting the seed, are checked by
[`certificate()`](frontier_divider.py) with their literal
56 updates. It also checks the following facts.

* At all phases the occupancy bounds hold. For a block of current
  occupancies \(y\), use incoming height \(|y|-\sum y\), which
  is between zero and two. Every subsequent height obtained by
  adding the successive occupancies minus one is in \([0,5]\).
* The seed, and the block 2 with input one, each reach height
  zero at every cut at some phase inside the block.
* At every even local time all pairs are good, meaning
  \((0,\text{even})\) or two odd entries.
* Terminal ones in the seed occur at times 2, 4, 6, 12, 14, 16,
  counting the initial state as time zero. In a replacement these
  same times shifted by 34 are exactly the terminal ones when
  emitting one. There are none when emitting zero.

## Synchronization

The block for digit \(j\) starts slot \(t\) at physical inverse
time \(56t+34(j-1)\). Use the digit state \(U_r^t z\), including
at negative slots. To choose between 1, 1a and 1b maintain a
phase \(a_j\) modulo three. It is determined by the current
digits alone,
\[
 a_1=0,\qquad
 a_{j+1}=\begin{cases}
 0&z_j=3,\\
 a_j+z_j+1\pmod3&z_j\ne3.
 \end{cases}
\]
Use 1, 1a and 1b at phases 0, 1 and 2, respectively.

When \(b_j=1\) the phase \(a_j\) is zero, and the new phase is
zero too. When \(b_j=0\) the phase increases by one. For the
induction, if the digit emits one it either stayed at three or
advanced from two with old phase zero. Both give
\(a_{j+1}=a'_{j+1}=0\). If it emits zero, an unchanged digit
passes the phase increment along. An advancing digit had phase
zero and still has phase zero, so the increment follows from
adding one to the digit, including the wrap from three to zero.
The base case is the first digit. Thus both unused transitions
are excluded and every slot follows the table.

Take the first ten sites of the seed, the first twelve sites of
each digit block and the last two sites of the final block
(the seed if \(r=0\)). Each required incoming signal is present
at the specified times by the delay identity. The two-site
replacement rule proves the update on this entire configuration.
Heights also agree at each join. They are two at a replacement
start, just before the symbol `2` or at the same phase of an idle
slot. For the seed this follows from the initial height at cut
ten. For an emitting digit block it follows from the required
occupancy three at its cut and the remaining two sites being
zero, as checked by the finite table. For an idle emission, the
cut has height two throughout since the last two sites start
empty and the flux vanishes. Equivalently, for a digit block
the height at its last two-site cut starts at two and stays so
for the initial 34 dots. At subsequent ticks both sides of any
join change their heights by minus the same flux. This proves
mass balance and the Catalan inequalities at all phases.

All phase offsets are even, so the even-time pairs are good
and [sector alternation](defect-front.md) applies. Each digit
receives infinitely many ones and therefore advances from
two at some slot. Induct from the constant first input, since
every fourth advance emits one. Thus every cut makes contact
and the [contact criterion](periodic-contact-transfer.md) gives
erodibility.

## Primitive period and evaluation

Define \(X(z)\) using this construction at physical time zero.
The time-56 word is \(X(U_r z)\). After \(56p\) sweeps all
slots repeat, including the phases modulo three. Conversely,
the ten-site seed prefix forces any period to be \(56q\).
Observe digit \(j\) at physical time \(34(j-1)\) and again
\(56q\) ticks later. The first twelve entries of its block
distinguish the four digits even with the two extra phases.
Hence \(U_r^q z=z\), proving primitivity. Over a full lap
each emission from the last block contributes six visits, as
claimed.

For construction at any phase \(0\le u<56\), digit \(j\) uses
slot \(\lfloor (u-34(j-1))/56\rfloor\) and the corresponding
remainder in its 56-tick table. Read left to right, applying one
inverse digit pass whenever the slot decreases. This proves the
stated quadratic cost. The [tests](test_frontier_divider.py)
also compare whole constructed states to direct sweeps and
check several full laps.

## A second description by run lengths

Suppose the input to a digit is periodic over a known lower
state period \(p\) in slots and has \(m\) ones there. The digit
returns after \(q=4/\gcd(4,m)\) repetitions, since the total
increment is \(m\). The outgoing gaps between successive ones
are all one modulo three. Indeed this holds initially, and an
output run of zeros spans exactly three input gaps. Encode a
cyclic list of input gaps as \(1+3x_i\). Repeat the list \(q\)
times and start at any input one that advances the digit to
three. Partition into fours. The output list of \(x\)'s is
obtained by
\[
                 (a,b,c,d)\longmapsto 0^{3a}\,(1+b+c+d).
\]
The selected input one begins an output run of \(1+3a\) ones.
Its final one is separated from the following run by a gap of
\(1+(1+3b)+(1+3c)+(1+3d)\). This proves the rule. The four
possible initial digit values permit all four starting residues
modulo four. The new weight \(\sum_i(1+3x_i)\) is \(qp\).

Starting at the one-entry list \((0)\) therefore gives an exact
reduction to a scalar divisibility question. Any family of
choices giving \(4\nmid m\) at a positive fraction of the
levels has exponential ordinary periods in this erodible class.
The reduction itself leaves this growth question open.
