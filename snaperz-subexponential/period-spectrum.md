# Exponentially many distinct periods at the same width

**Theorem.** For b>=2 put

    N = 995344813118 b - 418899251208,
    L = 4956 b - 2106,
    D = 1833047280 b - 771453392,
    C = 140078 b - 58817,
    K = L (1627 D + C).

At width N, and at **every width n>=N+4**, the ordinary sweep has
all of the following primitive periods.

    K, 2K, 3K, ..., 2^b K.

They occur on Catalan words with maximum occupancy at most six and
terminal occupancy zero at every step. For each requested multiplier,
one [fixed program per b](period_spectrum.py) takes the multiplier as
data. Its circuit, compressed input and clock are constructible in
polynomial bit work in b and log n. The constants above price the
[cap-six simulation](frontier-six.md) with its full instruction sizes.

Consequently, even on this invariant silent domain at width n, the
number of distinct primitive periods is exp(Theta(n)). The **order
of the permutation** on the domain is doubly exponential. This is a
statement about the least common multiple of many periods. Each
individual period is smaller than 4^n. The construction gives no lower
bound on the period of the specified packed state.

## 1. A local circuit implementing all the multipliers

Use 3b wires in b groups (x_i,y_i,a_i), low bits first. The first
two tracks store x and y. Track a is initially and finally zero.
Add one to x modulo 2^b and then exchange values 0 and y, doing
nothing for y=0. For y>0 the orbit of x=0 runs through 0,...,y-1
in order. For y=0 it runs over all b-bit values. Thus starting
at zero and recording the low b bits of the desired multiplier on
y gives exactly the desired primitive period.

The following description uses gates in execution order. Each gate
toggles its final bit if all its other bits are one, with no controls
needed for a NOT. Write

    C_0 = (x_0, a_0),       C_i = (a_(i-1), x_i, a_i)  for i>0.

For addition apply C_0 through C_(b-2). Then for i=b-1 down to one,
toggle x_i on a_(i-1) and apply C_(i-1). End with NOT on x_0.
Indeed a_(i-1) is the carry into x_i and is uncomputed before any
of its dependencies change.

For the exchange, first toggle a_(b-1) by [x=0] XOR [x=y].
For each test in turn, temporarily set x_i to the corresponding
match bit by negating x_i, with a preceding XOR of y_i for the
second test. Apply C_i as each match bit is prepared. Undo all
these gates in reverse order except the last C_(b-1). This
restores the input and leaves the desired toggle on the last a.
All other workspace is clean.

Copy the flag down to each preceding a using neighboring XORs.
Apply (a_i,y_i,x_i) at every i. Undo the copies, then the tests.
This clears the flag since the marked set is invariant under the
exchange. There are 3b-2 gates for addition, 4b-1 and 6b-1 for
the two tests, the same costs for undoing them, and 3b-2 for
the controlled XOR including flag distribution. The total is
26b-8. Gates have bounded span and occur in a fixed number of
passes along the line. In particular distributing the flag uses
linear total address motion.

## 2. Pricing the program

Apply the [cap-six compiler](frontier_six.py) with this common
gate list. The total downward motion of the B address v in its
list of nonlinear sites is 2868b-1490. Here are details allowing
a short verification of that arithmetic.

For gate (controls...,t), set k=20t. Set i and j to 20 times
the first and second control addresses, respectively, substituting
k+10 for either absent control. Write

    W = (i+1, i+5, j+1, j+5, i+1, i+5).

The gate gives the thirteen addresses W, k, W. Sum max(0,u-v)
over adjacent addresses including the joins of these lists.
The sums for b=2,...,8 are

    4246, 7114, 9982, 12850, 15718, 18586, 21454.

These finite checks suffice. To see the affine dependence for
b>=7, separate the exceptional C_0 and the terms using it from
each loop in Section 1. Each remaining loop repeats a fixed gate
list translated by three wires at each step, possibly in reverse.
The cost within the list and at two consecutive copies is constant,
and the copy count is affine. At the finitely many joins between
loops every wire lies in one of the first three or last three groups.
Address differences within the same end are constant. Between ends
the sign is fixed for b>=7, so the positive part is affine there too.

Each of the 13(26b-8) sites adds six plus the downward motion to
the compiler time. Adding 20 times the wire count plus eight gives L.
There are 12(26b-8) starred A and 26b-8 starred B instructions.
Each lane uses L-1 total instructions, including its nonstarred
ones. Multiplying their counts by the four lengths and masses from
the [instruction table](frontier-six.md#1-a-smaller-register) and
including the marker gives D and C above. The ordinary width is
543(D-1)+C+8. The simulation theorem gives K sweeps per circuit
application and preserves primitivity with that multiplier.

The following four short words all have period three, terminal
zero throughout and maximum occupancy at most six, by three sweeps.

    1210,   12200,   122010,   1220110.

To add 4q+r cells, q>=1 and 0<=r<4, append q-1 copies of the
first, then the word of size 4+r. The silent left factor sweeps
independently of the suffix at every join. The period is unchanged
since 3 divides L. One may also append a singleton after the
silent padding to get the same periods with a terminal one at
every step. These examples retain a permanently silent prefix.

## 3. Order and linear representations

Take the largest b with N+4<=n. Thus b=Theta(n). The order is
divisible by K lcm(1,...,m) with m=2^b. For an elementary lower
bound, expand the polynomial in the integral

    integral_0^1 x^j (1-x)^(m-1-j) dx = 1 / (m binom(m-1,j)).

The equality follows by integration by parts. Expansion shows that
the denominator divides lcm(1,...,m). Taking the largest coefficient
gives lcm(1,...,m)>=2^(m-1). In the other direction the order divides
Catalan(n)!, giving log log order = Theta(n).

For example any one rational linear update decoding the current
state by rational functions on all these cycles needs exponential
dimension. Indeed for each cycle a polynomial in the decoded
coordinates tests equality with its initial state, by interpolation
on the finite coordinate alphabet. The
[rational readout bound](rational-readout-obstruction.md) forces
every period to divide a common integer at most 2^(6d+4) in
dimension d, so 6d+4>=m-1. The conclusion even allows different
initial latent vectors and different rational decoders per cycle
provided the rational update is shared.

Run `python3 -m unittest test_period_spectrum test_frontier_six`.
The [tests](test_period_spectrum.py) check every clean pair x,y
through six bits, the finite price table and larger widths, and the
padding orbits. The physical calculation uses the local simulation
certificate, avoiding the expansion of a trillion sites.
