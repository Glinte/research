# A superquadratic lower bound for erodible divider periods

Let \(P(n)\) be the largest slot period of the [base-four
divider](divider-order.md) on \(n\) digits. For every \(n\ge1\),
\[
  P(n)\ \ge\ \max\left\{
    \left(\frac{7n+12}{96}\right)^{11/3},
    \ 4\left(\frac{3n+4}{112}\right)^{9/2},
    \ 4\left(\frac{31n+26}{1824}\right)^{23/5}\right\}.
\]
Thus **\(P(n)=\Omega(n^{23/5})\)**. All three constructions count
their own pulses in polynomial time in the bit length of the divider
width. The [last one](#an-alternating-clock) uses an idle block
that moves some states. Its proof works for arbitrary block pairs
having a common invariant set on which their product is a single
cycle.

The [physical realization](frontier-divider.md) gives erodible
native states at widths \(12(n+1)\), with occupancy at most six
and prefix height at most five. Their ordinary periods are 56
times the slot periods. This lower bound concerns the maximum
over divider states. It leaves open exponential growth there and
the counting problem from the canonical packed start.

## A 64-tick lift

Take any \(n\)-digit state with primitive slot period \(p\) and
an odd last-rank pulse count \(m\). The empty state is allowed,
with \(p=m=1\). Replace each digit \(x\) by seven copies of 2
followed by \(x\). Then append the twelve digits

    000030302001

The new parameters are exactly
\[
             n'=8n+12,\qquad
             p'=2048p,\qquad
             m'=596p+3m.
\]
In particular \(m'\) is again odd, so the lift can be repeated.

The digit rule decrements modulo four on an incoming one and
emits a one when the old digit is three. The first digit sees
constant ones. In the [paired encoding](divider-pairs.md) with
phase and labels zero, replacing each \(x\) by \(2,x\) makes
one old tick last four new ticks. Indeed the 2 sees constant
input and emits its value just at the last tick of the four.
All the 2s return. Applying this replacement three times gives
our seven inserted 2s, so the output of the expanded prefix
is constant throughout each block of 64 ticks. For a nonempty
prefix its primitive period is \(64p\) by the same pairing
three times. Equivalently, the first seven inserted digits
emit one pulse at the end of each block, forcing the phase
at a return, and reading the data digits then recovers the
old state.

## Finite tail calculation

Write \(s_0\) for the twelve displayed digits. Define \(s_{j+1}\)
by driving \(s_j\) with ones for 64 ticks. The 32 states
\(s_0,\ldots,s_{31}\) are distinct and \(s_{32}=s_0\).
**Every one of these states returns under 64 zeros.** The
counts under zeros and ones, respectively, in cyclic order are

    1 1 1 19 1 1 1 19 13 13 25 19 61 61 61 19
    61 61 61 13 25 13 13 4 1 1 1 19 1 1 1 4

    1 0 20 1 1 0 15 15 13 16 22 56 61 64 21 59
    61 64 22 24 13 16 5 1 1 0 20 1 1 0 4 1

They sum to 596 and 599. The complete finite check uses
4,096 ticks on twelve digits. For each of the 32 states and
both inputs \(v\), initialize \(z=s_j\) and the count to zero,
then repeat the following 64 times.

    h = (v, [z_1=3], ..., [z_12=3])
    count += h_12
    z_i = (z_i - h_(i-1)) mod 4     for i=1,...,12

Compare the zero result with \(s_j\) and use the one result
as \(s_{j+1}\). See [certificate](divider_growth_clock.py)
for this calculation and [the tests](test_divider_growth_clock.py)
for an independent check with packed pulse words.

The tail therefore advances its index once per old pulse.
One expanded prefix lap advances the index by \(m\) modulo 32.
As \(m\) is odd, exactly 32 such laps are necessary and sufficient
to restore it. At each fixed old time the 32 visits exhaust all
indices. Summing the two table totals gives
\[
                 596(p-m)+599m=596p+3m .
\]
For the empty input the same argument gives the return after
2048 slots. To check its minimality, the tail alone is driven by
ones with period a power of two, since each rank multiplies the
previous period by a divisor of four. Its 64-step action has
period 32, so its slot period must be \(64\cdot32\).

## All lengths for the first lift

Starting empty, after \(k\) lifts the parameters are
\[
  n_k=12\frac{8^k-1}{7},\qquad p_k=2048^k,\qquad
  m_k=3^k+596\frac{2048^k-3^k}{2045}.
\]
These formulas follow by summing the three recurrences.
The [counter](divider_growth_clock.py) also supports any given
odd-pulse initial parameters. All arithmetic has \(O(k+1)\)
bits for a fixed seed. The physical terminal count is \(6m_k\).

Given arbitrary \(n\), choose \(n_k\le n<n_{k+1}\) and append
any \(n-n_k\) digits. Projection onto the old prefix forces
the resulting period to be a multiple of \(p_k\). Since
\(7n+12<12\cdot8^{k+1}\), this proves the first bound.
The closed pulse formula applies to the explicitly constructed
states before these arbitrary extensions.

## A 256-tick lift

The same proof works with any active cycle of power-of-two
length whose states each return under idle drive.
To get the second bound, use a **nonempty** odd-pulse seed.
Expand each digit with fifteen preceding copies of 2. This
applies the pairing four times. Then append

    22223011001010200001

The finite calculation now gives

| Ticks per block | Active cycle length | Total on zeros | Total on ones |
|---:|---:|---:|---:|
| 256 | 1,024 | 61,525 | 61,486 |

Use the same loop above with twenty digits and 256 ticks,
stopping at the first return to the displayed state. All 1,024
zero returns are exact. The two independent verifiers use
literal simultaneous updates and packed pulse words.

Since the odd count \(m\) generates the cyclic group of order
1,024, the lift has
\[
        n'=16n+20,\qquad
        p'=2^{18}p,\qquad
        m'=61525p-39m.
\]
Here \(p\) must be even to keep \(m'\) odd, which holds for
every nonempty prefix. After \(k\) lifts from a single digit,
\[
        n_k=\frac{7\cdot16^k-4}{3},\qquad
        p_k=4\cdot2^{18k},\qquad
        m_k=(-39)^k+246100\frac{2^{18k}-(-39)^k}{262183}.
\]
Use \(n_k\le n<n_{k+1}\) and \(3n+4<7\cdot16^{k+1}\) to
obtain the second bound by projection as before.

One can improve its constant by taking the first 31 digits of
the [32-digit witness](divider-order.md) as seed. They have
period \(2^{30}\) and odd count, by the final quadrupling.
The same calculation gives, for \(n\ge31\),
\[
     P(n)\ge 2^{30}\left(\frac{3n+4}{16\cdot97}\right)^{9/2}.
\]

Run `python3 -m unittest test_divider_growth_clock` to check the
tables, the short-input lifts and the two-lift state of length
108, period 4,194,304 and pulse count 1,222,405. The first
256-tick lift from a single digit also agrees with the direct
divider at length 36, period 1,048,576 and pulse count 246,061.

## An alternating clock

Write \(A\) and \(B\) for driving a tail with 1,024 ones and
1,024 zeros respectively. Use this 26-digit state

    30310022200002000001000000

and iterate \(D=B\circ A\) from it. The finite certificate consists
of the following facts.

* The first return takes 8,192 iterations. Write \(X\) for the set
  of states before the return.
* The intermediate states \(A(x)\) for \(x\in X\) also form \(X\).
  In particular both \(A\) and \(B\) permute \(X\).
* Over this orbit the ones blocks emit 2,094,701 pulses and the
  zeros blocks emit 2,094,980. There are 178 intermediate states
  moved by the zeros block.

To check the certificate, repeat the literal simultaneous rule above
on each of the two blocks. Compare the sets of starting and
intermediate states. The function
`alternating_certificate` in [the counter](divider_growth_clock.py)
does this by prefix sums within a block. An [independent test](test_divider_growth_clock.py)
updates the two bits of each digit tick by tick for all 8,192
states at once. The test also computes the full divider period and
pulse count of the first lift from one digit, obtaining 33,554,432
and 8,379,641 at length 58.

### Why alternating blocks suffice

**Lemma.** Let two block actions \(A,B\) on a base-four divider
preserve a common finite set \(X\). If \(B\circ A\) is a single
cycle on \(X\), so is every word with an odd number of each letter.

Order the digits from left to right and within each digit put the
low bit first. For either block, each bit is toggled by a function
of the earlier bits only. Indeed the total decrement of a digit
depends on the preceding digits, and the borrow into its high bit
can additionally use its own low bit. Hence the actions induce
permutations at each prefix of this bit order.

Project \(X\) onto the first \(j\) bits. The projection of
\(B\circ A\) is a single cycle, so its prefixes have equally many
lifts to \(j+1\) bits, either one or two. Induct on \(j\) that
the word in the lemma is transitive, starting with the empty
prefix. One lift is immediate. With two lifts, apply the word once
per projected state. At each fixed letter position the inputs run
once through every projected state. Thus the parity of the toggles
of the next bit equals the sum of the two single-letter toggle
sums, since both letters occur oddly often. This is the parity for
the same number of iterations of \(B\circ A\), which is one since
it joins both lifts. The word also joins both lifts, proving the
induction. In particular \(|X|\) is a power of two.

### Iteration

Given a nonempty prefix with even period \(p\) and odd count \(m\),
replace each digit by 31 copies of 2 followed by that digit, then
append the displayed tail. Five [pairings](divider-pairs.md) give
a prefix of primitive period \(1024p\) and a drive of \(m\) active
and \(p-m\) idle blocks. Both numbers are odd. By the lemma, the
tail needs exactly 8,192 prefix laps. At each old tick the starting
states of the block run through \(X\) once. Summing its counts gives
\[
  n'=32n+26,\qquad
  p'=2^{23}p,\qquad
  m'=2094980(p-m)+2094701m=2094980p-279m .
\]
This preserves the required parities. From a single digit the
parameters after \(k\) lifts are
\[
 n_k=(57\cdot32^k-26)/31,\qquad p_k=4\cdot 2^{23k},\qquad
 m_k=(-279)^k+8379920\frac{2^{23k}-(-279)^k}{2^{23}+279}.
\]
Choose \(n_k\le n<n_{k+1}\) and extend arbitrarily. Projection
forces the period to be a multiple of \(p_k\) and
\(31n+26 < 57\cdot32^{k+1}\), proving the last lower bound.

### Finding a tail

The search can keep one table in alternating order per prefix.
At state \(x_j\), write \(A(x_j)=x_{p(j)}\). Store the two output
words and their weights \(u_j,v_j\), starting *both* at \(x_j\).
On appending a digit its decrement in the alternating step is
\(u_j+v_{p(j)}\). Let \(g=\gcd(4,\sum_j(u_j+v_j))\). Repeat the
table \(4/g\) times, carrying this digit through those decrements.
These are exactly the new alternating states. Check for each of
them that the result under the active block, which subtracts \(u_j\)
and moves the prefix to \(x_{p(j)}\), belongs to the new table.
This is the entire closure test since the alternating step is
already a permutation there. If closure fails, every longer tail
with that prefix fails by projection. Initial digits \(0,\ldots,g-1\)
represent all the distinct lifts of this alternating orbit.

The output words of the next digit follow by the [packed pulse
calculation](divider-order.md#2-a-packed-pulse-computation).
One successful search started at the prefix 3031002 and allowed
27 digits. The finite certificate above suffices independently of
the search. No maximality of the example is claimed.
