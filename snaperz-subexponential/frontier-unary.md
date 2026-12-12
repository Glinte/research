# An unrestricted carrier inside the balanced shell

**Theorem.** A cyclic [capacity-one carrier](frontier-carrier.md)
with q>=3 arbitrary nonnegative boxes of total C, starting empty,
has a simulation on the ordinary sweep with width and mass both

    n = 40 L + C - 33,              L = q-1+C.

All occupancies stay at most seven and the last occupancy stays zero
throughout the ordinary cycle. The full ordinary period and the
state and head-one count at any binary sweep time can be computed
in polynomial bit cost in q+C and the time length.

Two fixed words and a variable delay extend the construction. They
allow three independently adjustable parameters at linear cost in
width. This is used in the [large-period construction](frontier-large.md).
Both constructions produce silent cycles away from the packed root.

## 1. Scan a unary queue

At a carrier tick boundary let c be the bit and v the ordered
boxes. Write the following L bits on a queue.

    1^(v_0) 0 1^(v_1) 0 ... 0 1^(v_(q-1)) 0^c

Use states E, A, B and start in E for c=0, B for c=1. In one scan
remove the first bit and append an output bit. The entries in this
table are (output, new state).

| State | Read 0 | Read 1 |
| --- | --- | --- |
| E | 0,E | 0,A |
| A | 0,B | 1,A |
| B | 1,E | 1,B |

Read through the first separator, costing 1+v_0 scans. From E an
empty first box appends one zero. For v_0 positive the outputs are
0, then v_0-1 ones, then 0, and the final state is B. From B all
outputs are ones and the final state is E. Thus these scans perform
exactly one carrier tick, including the final bit convention.

The tick boundaries are recognizable. Intermediate scans from E have
state A. Intermediate scans from B have state B and end in a one,
whereas tick boundaries with state B end in a zero. The carrier
encoding is injective. For a primitive carrier lap of P ticks, U
pickups and N=P-2U idles, put

    H = (P C - U)/q,              M = P + H.

Then M is the primitive scan period and H is the number of input
ones over it. Indeed H is the sum of popped v_0 by the
[box moment](frontier-spaced.md), and precisely v_0 input ones occur
in each tick. The proof includes the empty tape of balls C=0, whose
bit queue consists of L zeros.

## 2. A finite ordinary implementation

Use the [triangular coordinates](frontier-rotation.md) of the
section with first occupancy one. Write K for the triangle,
A_s for the ordinary sweep and J(y)=A_s(y+e_0). Denote the
three physical controller shapes by

    Z_E = (2,1,1),     Z_A = (2,1,1,1),     Z_B = (3,1,1).

Pad these by zeros on the right to length d. Convert bits to
letters x=1+bit. We will also use a letter x=0 in Section 4.
For a queue of length l with m=l-1, a controller Z and a cyclic
list of m spacings k_j, use the code

    w = (2+x_0,1^(k_0), ..., 2+x_(m-1),1^(k_(m-1)),
         0, x_m, K^(-1) Z).

The physical word is (1,) followed by the decoded tail. Put
h=2+3k_0. One scan is the first section step and then the
k_0 section steps with code head one. The label queue and the
spacing list both rotate one position, replacing the popped
label x by the following output b, with new controller Z'.

    y = A_s^(h+1) J^x (0 || Z),          b=y_0,    Z'=A_s(y[1:]).

Indeed the active step appends 2+x_m to the positive prefix with
the old spacing k_0 after it once the inactive steps have finished.
The residual triangle is acted on by two extra sweeps in that step,
then by three per inactive step. This is the same positive-passage
and collision calculation as in the
[bounded-box construction](frontier-balanced.md#2-a-finite-local-identity).
For x=0 the formula reduces to b=0 and Z'=A_s^(h+2) Z. The cost
is 4+3k_0+x ordinary sweeps. No intermediate section boundary has
the starting code head, since it is one instead of at least two.

For k_0=37 the exponent h+1 is 114. Direct substitution of the
three shapes and the two payload letters gives exactly the table
of Section 1 with b=1+output bit. The six sweep periods of the
local input J^x(0 || Z), in row order, are

    7, 4, 15, 13, 4, 13.

These finite identities are checked from ordinary sweeps by
[verify](frontier_unary.py). A letter from any row can have
its spacing enlarged by 5460 j/3, for any nonnegative integer j,
without changing that row or its output. Its price increases by
5460 j. All local calculations are exact at finite padding since
Z is Catalan on its mass and, for x positive, J^x(0 || Z) is
Catalan on its mass. Appending zeros to a balanced Catalan
block commutes with the sweep and its inverse. Each gate preserves
the prefix lower bounds and the last occupancy in such a block
is at most one.

## 3. Balance, cap and period

First take l=L, d=2L+C+2, and all spacings 37 except for the first,
which may carry the delay j. The physical width is 40L+C-33+5460 j/3.
It equals the mass, since the total of queue letters plus controller
mass is L+C+4. The code prefixes up to and including x_m have at
least their length in mass. The remaining tail has all its mass
in a Catalan prefix and then zeros, so every prefix of the code
has deficit at most one, the deficit of the whole code. As in
[the balanced-shell check](frontier-balanced.md#1-encoding-a-carrier-in-the-balanced-shell),
decoding and adding the section head give a Catalan word.

Here are details of the cap and silence that also apply to the
extension below. Put i=sum_j(1+k_j), the index of the fixed
zero. At every active boundary Z is Catalan on its mass t in
{4,5}. The residual triangle is (e,I Z) with e=x_m<=2 and I
the inverse sweep. For e positive it is Catalan on e+t<=7
sites. For e zero it consists of a leading zero and a Catalan
block on t sites. The active transition produces a residual
triangle on an ordinary orbit of J^x(0 || Z). For x>=1 this
word is Catalan on x+t<=7 sites. For x=0 its leading zero
stays fixed. This proves that throughout the inactive steps the
residual triangle and all of its ordinary shifts are supported
in the first seven sites. They end in zero since d>=7. In the
only smaller case q=3,C=0 we have d=6 and the residual mass
is always five, with e=1 at every active boundary.

Apply the [coordinate retiming argument](frontier-balanced.md#3-silence-and-a-uniform-occupancy-bound)
at each site. The first two sites have maxima at most six.
Between the second site and the fixed zero, only zero, w_j and
w_j+1 are tested, bounded by five. At and after the zero, apart
from the residual shifts above, the words to test at active steps
have the forms

    (1,e+1,J^u(0 || Z)),    0<=u<=x,
    (e+2,0,A_s J^x(0 || Z)).

All entries are at most seven by the same Catalan support bounds,
and their last entries vanish. This proves both claims at every
ordinary sweep phase.

Without a delay the primitive period and number of head-one
returns are 116 M+H and 38 M. With j>0 the spacing list has
period m. Thus for g=gcd(m,M) they are

    E = (m(116 M+H) + 5460 j M)/g,
    R = (38m+5460 j/3) M/g.

These are primitive by the two rotation requirements, the
recognizability in Section 1 and the code head test in Section 2.

## 4. Two neutral words

The [finite certificate](frontier_neutral.py) uses the following
queue letters, read directly as x and with the same base spacing.

    LIGHT = 0010000000000000000100100000010010000100100000010010000000000000000100
    HEAVY = 0010000000000000000000000002200010000100000000000000000000000022000100

Each has length 70, starts and ends in zero, and has no run of
three positive entries. Their respective sums are 10 and 12.
Starting with each Z_E,Z_A,Z_B, scanning either complete word
outputs the input letters unchanged, individually, and restores
the controller. At each intermediate boundary Z is still Catalan
on its mass four or five. Moreover all local sweep periods,
including those for the payload, divide D=240240.

These bounded checks can be reproduced as follows. Iterate the
formula in Section 2 with exponent 114 on each of the six paths.
For x=0 iterate the tail Z with exponent 115. For each local
input first find its period by iterating at most 64 sweeps,
check divisibility into D and then use the exponent modulo this
period. At each site check the shape constraint on the next
input and equality of the output letter, and at the end check
equality of shapes. The certificate uses only tuples of length
at most seven. A single delayed spacing enlarged by D j/3
preserves the computation by divisibility.

Assume L>=3. After the L payload letters append z>=1 neutral
words, of which b are heavy. Take the first spacing delayed
by j>=1. Now

    l = L+70z,             m = l-1,
    d = 2L+C+80z+2b+2,
    n = 40L+C+2740z+2b-33+D j/3.

Here n is again both width and mass by summing the letters,
and d>=7. The same prefix check applies even though e initially
vanishes, since m>=2 supplies the necessary surplus. Section 3
proves the cap and silence.

The zero pattern of the queue rotates exactly, and the payload
forms its unique longest run of positive letters. A full return
therefore requires a whole number r of queue revolutions. The
spacing mask returns precisely for m dividing r since l=m+1.
At such a boundary the controller and payload return precisely
for M dividing Lr, by neutrality and Section 1. Thus the least
r is m M/g, where g=gcd(M,Lm). The neutral price per revolution
is 8060z+2b, and a delayed spacing is seen once in m scans.
The exact primitive ordinary clock is

    B = m(116 L+8060z+2b) + D j (m+1),
    E = (m L H + B M)/g,                     g=gcd(M,Lm).      (1)

The head-one return count is (38m+D j/3)(m+1) M/g.

## 5. Binary access

In both versions use the [carrier selector](frontier-box-jump.md)
to find the longest affordable prefix of whole carrier ticks.
For t ticks with u popped units put S=t+u. In Section 3 the
price is

    116 S + u + 5460 j ceil(S/m).

In Section 4 include any neutral pass immediately following
the last scan of a full payload turn. Put a=S+70z floor(S/L).
The prefix price becomes

    116 S + u + (8060z+2b) floor(S/L) + D j ceil(a/m).

These prices increase strictly along the trajectory. Rebuild
the payload by Section 1, inserting the neutral words after
L-(S mod L) letters when present. Rotate the spacing list by
the elapsed number of scans. The remaining time fits in a
single carrier tick including at most one neutral pass. Indeed
the first separator occurs within the L payload letters.
Process this last part by direct scans, then use the section
formula for a final partial scan. The overall bit cost is
polynomial in the physical width and the binary time length.

For a reproducible check run
`python -m unittest test_frontier_unary test_frontier_neutral`.
The [payload tests](test_frontier_unary.py) include complete
ordinary cycles and the [neutral tests](test_frontier_neutral.py)
compare the compressed binary selector against the scan-by-scan
circuit through primitive closure, including a shift by 10^80
ordinary periods.
