# Finite scattering and a stopped-time involution on compositions

Take any positive composition q with first part one. Run the
[stopped marker](peak-gap-code.md) on q. Record a bit for each sweep,
one when the width drops, and stop at empty. Write this bit word as
$0^{u(q)} w(q)$, where w begins and ends with one. Thus u counts
the sweeps before the first drop and $s(q)=u(q)+|w(q)|$ is the
total clock. Write $m(q)$ for the sum of the parts.

Read w **backwards**, making each one the end of a new positive
part. For example, 100001111 gives 111100001 and hence (1,1,1,1,5).
Call this map J. The number of parts stays the same.

**Theorem.** On positive compositions starting with one,

    J J q = q
    s(J q) = s(q)
    u(J q) = s(q) - m(q).

In particular, given one count $s(q)$, its dual first wait follows
without finding the dual. For $q=1^n$ the word is the ordinary
[erasure code](deletion-code-counting.md), so the total clock is
$H(O_n)$. The positive compositions with n parts and **minimum** mass
are paired with those with n parts and a single consecutive run of
drops, subject to the same first-part convention. In each width there
is exactly one such latter composition. These coincide precisely at
the [six kernel widths](unimodal-return-kernels.md). The general
involution concerns an open marker, not a closed canonical lap.

Here is a proof using a finite interaction of two binary streams. It
also gives the exact threshold for erasure as an output test on two
unary streams. The sparse algorithm is polynomial in the number of
pulses and their bit lengths. A unary stream of exponential length
can itself have exponentially many pulses.

## 1. Two streams and their free outputs

Use the [rank gate](facilitated-sweep.md) on a grid with rows i and
columns j starting at zero. At each vertex the inputs from the left
and top are a,b. The outputs to the bottom and right are c,d given by

    (c,d) = (1,b-1)   if a=0, b>0,
            (0,b+1)   if a=1,
            (a,b)     otherwise.

The local transformation is an involution and conserves mass.
Supply binary streams X from the left and Y from the top, both with
finite support. Missing inputs are zero. Denote the two final output
streams on the right and bottom by C,D, respectively.

For each row, after the last nonzero column, a horizontal value of at
least two is stored in the next column, leaving zero. A zero or one
passes through unchanged. Thus every right output is a bit. In a row
with no left input the initial string of binary column values remains
unchanged. The first column above one changes to one. Hence at most
$N=\#X+\#Y$ consecutive zero rows are ever needed to reach a binary
vector and then no more changes occur until a left input. Here # is
the number of pulses. All outputs have finite support and

    #C + #D = #X + #Y.

When the incoming horizontal stream is nonempty, every column has a
nonempty horizontal output. Let r be the last occupied input row of
this column. If the value at r is one, its output to the right is
positive, and all later outputs are zero. If the value is at least two,
the last occupied output row is r+1. The bottom bit is respectively
zero or one. Also the first occupied vertical column of a row stays
put for zero left input and advances one for unit left input. Indeed
in the latter case the first nonzero column outputs zero downwards
and sends at least two to the next gate. Thus for nonempty inputs

    last(C)  = last(X)  + #D
    first(D) = first(Y) + #X.

If X is empty then C is empty, and likewise for Y,D. In particular
the rectangle ending at the last right and bottom pulses includes all
the inputs. For the column extent, a last nonzero column cannot vanish
without being replaced in the next column, by the same gate table.
In the empty cases the nonempty stream simply passes unchanged.

Reversing the grid across its opposite diagonal, reversing both stream
orders and swapping their roles gives the exact inverse

    scatter(reverse D, reverse C) = (reverse Y, reverse X).      (1)

Here both reversals in each coordinate use the same rectangle size
including any zero padding. The outputs reached at the reversed edges
are binary, so extending the reversed rectangle by zeros cannot change
them. The same calculation with insufficient leading space can reject
an arbitrary pair as having no preimage on nonnegative addresses.

### A one-sided extension rule

Appending bits to Y can only **append** pulses to D. Work from the first
modified column. In the shorter run, all remaining top inputs are zero.
If its incoming horizontal stream is binary, no more bottom pulses occur.
Otherwise let r be the *first* horizontal value above one. Suppose that
the two incoming streams agree from r on, as initially they must. The
new top bit is immaterial to the bottom output, by the last-row test
above. The two vertical carriers immediately after r agree exactly.
The shorter run has binary horizontal outputs through r inclusive
since its initial vertical carrier is zero and all earlier horizontal
inputs are bits. The horizontal outputs strictly after r agree. This
restores the hypothesis at the next column, proving the rule until
the shorter run becomes binary.

## 2. A finite marker and its gaps

For any positive composition q, the marker step sweeps it by A. If the
last result is one, delete it. If it is larger, subtract one. Leave a
zero intact. This is the ordinary eroder on Catalan words. A positive
composition always terminates. One can append a marker pile of one
and pad by zeros to the total mass. Every site before the pile is
occupied at time zero, so the [stopped basin
criterion](peak-gap-stopped.md) applies.

During the process write v for the surviving prefix. Encode it by
g(v), where entry j (numbered from one) counts the cells at which
the cumulative mass is j. Up to the length given by the total mass,
these are the numbers of zeros after each one in the binary word
$W(v)=1^{v_1}0\cdots1^{v_k}0$. The initial composition gives a binary
g(q), with ones exactly at the positive partial sums. The empty
prefix gives no gaps.

Taking the first entry as horizontal input and the rest of the gaps
as column inputs, padded by zeros, produces g of the next surviving
prefix and a right bit equal to the drop bit. Indeed add P trailing
ones to W(v), with P positive. In the ordinary Fredkin sweep the last
effective pile faces these P ones. If the pile is zero, the tail remains
$1^P$. If larger than one, it pushes a unit onto that tail. At a
singleton it pulls all P units and the new tail is $1^{P+1}0$.
In all three cases the preceding output is precisely the word for the
new prefix. Ordering the controls by particle rank gives the displayed
gate on gaps, and only the drop leaves a gap travelling arbitrarily far
to the right as P grows.

## 3. Testing the exact threshold

Take any positive composition q, and write $v_t$ for its marker state
after t sweeps, with empty fixed. Supply

    X = 1^m,    Y = 1 || g(q),    m >= 1.

After t rows, for $0\le t\le m$, the vertical column values are

    0^t || (t+1) || g(v_t).

The next left one passes through the zeros, sends the leading pile
increased by one to the next column, and leaves its old location zero.
The increased pile is at least two, so the next gate stores it and
starts exactly the gap scan of Section 2. For the first m-1 quiet
rows the same argument gives the values after m+j rows

    0^m || 1^j || (m+1-j) || g(v_(m+j)),    0 <= j <= m-1.

Indeed a quiet row passes the initial bits unchanged and peels one
unit off the pile. The remaining pile is still at least two. Every
right exit in the first $2m-1$ rows equals its marker bit.

There is now a pile of two. The next quiet row stores its first unit
and passes its second unit right. If no gaps remain, that unit exits.
If gaps remain, the first nonzero gap receives the unit, and at least
two are stored one column farther right. The first positive column
after the fixed prefix can no longer be lost on the subsequent quiet
rows. Thus

    D = 0^m 1^m    iff    s(q) <= 2m-1.                        (2)

On success C is the marker record padded on the right to $2m-1$ bits,
followed by a final one. For $q=1^n$, both inputs are unary and (2)
tests $H(O_n)$ against an odd threshold.

## 4. Proof of the involution

Choose m so large that $L=2m-1\ge s(q)$. The marker uses at least one
sweep per unit of mass since it discards at most one unit per step.
Both outputs and inputs therefore fit in a square of side $2m$.
By (1), the reversed problem again has X equal to $1^m$ and the
same bottom output. Its top input is

    1 || 0^(L-s(q)) || reverse w(q) || 0^u(q).

The trailing zeros are inert. This is the input of (2) for Jq with
$L-s(q)$ added to its first part. Adding h units to the first part of
a positive composition simply adds h initial zero bits to its marker
record. Each of these sweeps transports one unit through the positive
tail into the marker, leaving all other parts unchanged.

The reversed right output is $0^{L-m(q)}$ followed by reversed g(q)
and the final one. Since q starts with one, both ends of g(q) are one.
Comparing the two descriptions gives

    (L-s(q)) + u(Jq) = L-m(q)
    w(Jq) = reverse g(q)
    (L-s(q)) + s(Jq) = L.

This proves all three assertions at the start. In particular, if Jq is
known along with $s(q)$, every drop time follows by partial sums.

## 5. Implementation and limits

[The sparse evaluator](orbit_method_scattering.py) uses sorted pulses
with binary addresses, skipping every quiet stretch after stabilization.
At most $\#X(N+1)$ rows are evaluated. There are at most N nonzero
columns in each row. Between them only the first unoccupied site can
store a horizontal mass above one. Consequently a row costs O(N)
arithmetic operations and the whole calculation O($N^3$), using O(N)
stored integers. The bit lengths are bounded by the largest input bit
length plus $O(\log(N+2))$, since no new column lies more than one
slot past the previous support. This includes all preprocessing.

The marker and dual routines use a direct gap scan, one per sweep.
The total clock can be large in the number of parts. In particular
the sparse theorem alone cannot evaluate (2) in time polynomial in
the bit length of m. Neither a subexponential construction of the
dual nor a rule to recover every closed canonical period is established.

Run `python3 -m unittest test_orbit_method_scattering`. The tests use
an independent dense rectangular grid for all pairs of five-slot
streams, check inverse and extension identities and include 501-digit
addresses. Direct occupancy sweeps verify marker thresholds and right
outputs for all positive compositions of mass nine, and the duality
checks cover first-part-one compositions through mass eleven.
