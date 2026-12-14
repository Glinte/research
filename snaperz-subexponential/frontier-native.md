# Exponential head complexity inside the two even sectors

**Theorem.** For every \(r\ge3\) there is a Catalan input of even
width \(N=O(r)\) in the same [alternating sectors](defect-front.md)
as the packed root, with the following properties. Its terminal
site is always zero and all occupancies are at most 20. For a clock
\(B=\Theta(r)\) its primitive period is
\[
                        B(2^r-1).
\]
Its **head-singleton bit** has at least \(2^{r-2}\) distinct
length-B factors in one lap. Thus both the period and the factor
ratio of the head grow exponentially in N, even with the native
sector restriction.

This obstructs a bound on the [pooled head parameter](rank-transfer-descent.md)
that uses just the parity, balance and occupancy cap of isolated
cycles. The examples are silent. They cannot be the initial packed
cycle, and occurrence as isolated cycles **inside** a packed lap
is open. The last section realizes their factors during finite
isolation in the larger native domain.

The main construction implements an arbitrary binary companion
matrix. The [earlier counter](frontier-counter.md) has three-tick
head blocks between active letters, which fail the parity test.
Here every tape letter and every block duration is even.

## A finite two-bit register

Take the ordinary sweep A, its inverse I, and \(J(y)=A(y+e_0)\).
Use the [queue scanner](frontier-unary.md#2-a-finite-ordinary-implementation)
with **zero spacing**. Its tape letters are 0, 2 and 4. Each scan
reads the front letter x, appends the output e and changes the
controller Z as follows.
\[
    y=A^3J^x(0\Vert Z),\qquad e=y_0,\qquad Z'=A(y[1:]).
\]
This takes \(4+x\) ordinary sweeps. On x zero, e is zero and
\(Z'=A^4 Z\).

Use these controller shapes for a register of bits a and b,
suppressing trailing zeros.

| a | b | Z |
|---|---|---|
| 0 | 0 | 20213020202 |
| 0 | 1 | 20211111131 |
| 1 | 0 | 20204003111 |
| 1 | 1 | 202040204 |

The [finite data and checker](frontier_native.py) give three
instruction words. A tuple of delays specifies the zero runs
before, between and after its positive letters. For SWAP and XOR
there are three positive letters, all twos. For EXCHANGE with
bit t the positive letters are
\[
                 2+2t,\quad 2^{11},\quad 4-2t
\]
where the middle denotes eleven copies of two. The identities
on complete instructions are

| Input | Output | New register |
|---|---|---|
| SWAP | SWAP | b, a |
| XOR | XOR | \(a\oplus b,b\) |
| EXCHANGE(t) | EXCHANGE(a) | t, b |

For reproduction, check four initial registers on each of the
four possible inputs. Before each zero run pad Z to its own
mass and verify the Catalan inequalities and mass from 12 to 16.
Iterate A to the first return, checking it occurs within 1000
steps, then reduce four times the run length modulo this period.
For a positive letter x, start with a zero, this padded Z and
\(x-1\) further zeros. Execute x injections, three sweeps,
read the first site, then sweep the remaining sites once. Trim
trailing zeros and continue. Compare every positive output and
the final register to the table. These are bounded calculations
on at most 20 sites. The first injection sweeps a Catalan word,
and each subsequent one can add a trailing zero as it adds a
unit to the head. Extra zeros on the right are inert since the
final occupancy of a Catalan row is at most one. This justifies
the padding used in the checker.

The numbers in the delay tuples can be large. They were found
by using the orbits of \(A^4\) on the controller shapes. For
example the four initial orbits have lengths 109, 61, 53 and
43. A zero run can choose their four phases independently.
Between the two mutable letters, route each branch by repeatedly
emitting a two on input two, interleaved with zero runs. Each
branch specifies a congruence for each delay. Intersect these
one branch at a time, keeping a route through the finite graph
of controller phases that respects the accumulated congruences.
Only the resulting delay table is needed for verification.

## The tape and its clock

Let \(m=r-2\). Use one EXCHANGE per data bit \(t_1,\ldots,t_m\).
For an arbitrary list of feedback coefficients \(c_0,\ldots,c_m\)
start with SWAP. For each j from zero to m append XOR if \(c_j=1\),
then append EXCHANGE on \(t_{j+1}\) if \(j<m\). A full pass
returns this same program with the updated bits.

Order the whole state as \((b,t_1,\ldots,t_m,a)\).
SWAP loads a into the second register bit. It remains there
throughout this pass. The first register bit takes successively
b and the inputs \(t_j\), with its optional XOR just before each
output. The new state is
\[
    (a,\ b+c_0a,\ t_1+c_1a,\ \ldots,\ t_m+c_ma)
\]
over the binary field. This is multiplication by X modulo
\[
             X^r+1+\sum_{j=0}^m c_j X^{j+1},
\]
using coefficients in increasing order.

Choose the polynomial primitive. For completeness the roots
of \(X^{2^r}-X\) in a splitting field are distinct and closed
under the field operations, giving a field of \(2^r\) elements.
The exponent of its multiplicative group is attained by an
element, by multiplying elements of maximal order at each
prime power after removing their other parts. The polynomial
root bound applied to that exponent gives order \(2^r-1\).
Such an element lies in no field of smaller degree over the
binary field, so its minimal polynomial has degree r and
constant term one. Exhaustive search is enough for the
existence result. No fast primitive-polynomial search is
needed. From any nonzero state the passes now visit every
nonzero binary state exactly once.

Let L count all tape letters and C their mass. Both depend only
on the program, since each EXCHANGE has the same length and
mass 28 for either bit. Both are \(\Theta(r)\). Each pass costs
\(B=4L+C\) sweeps.

## Physical input, parity and silence

Let \(x_0,\ldots,x_{L-1}\) be the current tape and pad Z to
length \(d=L+C+12\). Use the [triangle code](frontier-rotation.md)
\(K(u,v)=(u,I K(v))\) with empty base. Form
\[
 \begin{split}
 w&=(2+x_0,\ldots,2+x_{L-2},0,x_{L-1},K^{-1}Z),\\
 X&=(1,w_0+1,I K(w[1:])).
 \end{split}
\]
The word X has width and mass \(N=2L+C+14\). The initial
positive entries of w give surplus at least \(L-1\). The zero
and last tape letter consume at most two of this surplus.
The controller is Catalan on 14 sites followed by zeros,
also after applying \(K^{-1}\), since this map uses only sweeps
on suffixes. Thus every prefix of w has deficit at most one,
the deficit of the entire code. The physical decoding starts
by adding a singleton and one extra unit to the first code
entry. It then uses inverse gates on suffixes. These preserve
the Catalan lower bounds, since each forward gate preserves
them and permutes a finite mass shell. Hence X is Catalan.

For parity call a pair good if it is (0, even) or (odd, odd).
A word with good pairs from zero is aligned. A word with even
first site, allowing zero, and good pairs from one is staggered.
Use right zero padding. I sends staggered to aligned even on
these intermediate words. Indeed on a good pair with incoming
even carry at the right, undo the right gate and then the left
gate. If the pair starts at zero, its even partner and the
carry produce a good pair and the outgoing carry is zero.
If both are odd, the right gate leaves a positive middle site
and the left gate makes the outgoing carry even. The output
pair is (0, even) for zero incoming carry and (odd, odd)
otherwise. The last gate against the even head gives a good
pair too. This argument takes place away from the right
boundary since the large padding leaves room even after all
the inverse sweeps in the triangle.

Each Z is staggered by direct inspection. The recursion of K
prepends even letters to aligned words, giving staggered words
until the final I. The initial pair of X is odd, odd. Thus X
is aligned. More explicitly, on the controller and last tape
letter the support fits in 17 sites, since one inverse sweep
can extend support by at most one. Prepending the fixed zero
and each of the remaining entries in K costs at most two
further sites. The padding exceeds this requirement throughout
by the tape mass margin. The [sector invariance](defect-front.md)
now holds on the entire lap.

The scan formula applies at each section. For the cap and
silence use the [site retiming](frontier-balanced.md#3-silence-and-a-uniform-occupancy-bound)
at the fixed zero of index \(L-1\). Before that zero the
observations are bounded by \(2+\max_j w_j\) on the positive
prefix, hence by eight. From the zero onward put \(e=x_{L-1}\).
The tests use \(K(e,K^{-1}Z)=(e,I Z)\), its inverse sweep,
and the words
\[
   (1,e+1,J^u(0\Vert Z)),\quad 0\le u\le x_0,\qquad
   (e+2,0,A J^{x_0}(0\Vert Z)).
\]
The initial triangle and its inverse fit in 18 sites with mass
at most 20. All the displayed inner suffixes have mass at most
20 on at most 20 sites by the injection check. The retimed
words therefore end in zero and have cap 20. This applies at
every letter, including within a zero run.

## Least return and observation length

At a scan boundary the head is one. It then takes the values
\(4+x,3+x,\ldots,2,1\) through the next boundary. Thus any
return to X occurs at a scan boundary and equality of states
recovers the code and the tape. Its zero pattern rotates by one
letter per scan. Each lap through the tape has exactly one
zero run of length 643833 in SWAP. No other internal run has
that length and each join is longer by the finite check.
So any return requires a whole number of passes. The least
period is exactly \(B(2^r-1)\).

In B sweeps beginning at a pass boundary, head-singleton visits
occur at the successive partial sums of the durations \(4+x\),
including zero and omitting B. Adding the known endpoint B
recovers every tape letter by differencing. All \(2^m\) tape
assignments occur even after excluding the zero state. This
proves the asserted count of ordinary nonwrapping factors.
For cyclic inverse factors use reversal. The bit
\([x_1=0]\) at the head is also a time shift of the singleton
test by the inverse rule \(x_0'=1+x_0[x_1>0]\).

The exponential bounds apply at **every sufficiently large even
width**. Take r proportional to the desired width, small enough
that N is at most half of it. Fill the difference with copies of
the aligned Catalan words
\[
                (1,3,0,2,0,0),\qquad (1,3,0,2,0,2,0,0).
\]
Their periods are 6 and 14 and their terminal sites remain
empty, by the literal tests. All even differences at least 12
are sums of sixes and eights. Each join sees a zero on the
left throughout the ordinary evolution. The new period is the
least common multiple, with no change to the head observations
or the cap.

## Finite isolation

For each of those pass starts X take a larger input
\(R_h\Vert A X\), where h is even and \(h\ge B+2\). This
row is native and has a long initial gap after its head.
Indeed \(R_h\) and \(A X\) are staggered and the joining
pair consists of zero and an even pile. For ordinary times
\(-(h-2),\ldots,h-2\) the first h sites end in zero and the
suffix evolves independently. In forward time this follows
from the packed ramp, and in inverse time from
\(I^jR_h=U_j\Vert R_{h-j}\) for \(0\le j<h\). At the next
step on each side the last site of the prefix becomes positive.
On the forward side it pulls a positive suffix head. This
gives a finite maximal 01 interval at site h of length \(2h-3\).
Its profiles, pooled over these inputs, contain the reversed
length-B observations up to the one-tick shift above.

Thus taking \(h=B+2\) already puts exponentially many distinct
factors into a family of finite sources of linear duration.
This pooling uses distinct inputs. No claim is made about
erodibility of those inputs, their occurrence on packed laps
or sources longer than the radius used for recursive descent.

Run `python3 -m unittest test_frontier_native` for the register
certificate, literal small tapes, all companion maps at degree
four and complete sample register cycles through degree seven.
