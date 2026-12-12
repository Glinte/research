# A one-register column rule for even widths

Take n=2m. Start with m consecutive symbols 2 on sites 0,...,m-1,
and zeros elsewhere. In one update scan the input **from right to
left** with one bit h initially zero.

    For s from the rightmost nonzero site down through 0
        a = [input[s] = 2]
        if s = 0 or input[s-1] = 0
            exchange a and h
        output[s+1] = 2 if a = 1, otherwise h
    output[0] = 2

Omitted sites are zero. The first return of m consecutive 2s at the
start, ignoring the rest, takes exactly q=p_n/2 updates. Count the
initial column and exclude the final one. The parity of the number
of 2s read at site 3m-3 over those q columns is epsilon_n.

The sites marked 2 are a 2-Dyck word. The symbols 1 are auxiliary
information, uniquely determined by that binary word after a transient.
This is a lossy extension with an exact time bound on loss of the
extra data, unlike the reversible evolution of the 2-Dyck word itself.
The [counter](tilted_columns.py) costs O(m q) bit operations. The
first-return clock still has no known subexponential bound.

## 1. Sampling a diagonal

Use the [paired layers](paired-layers.md) on sites s>=0. Let x_s(t)
denote the site at time t. In the step to t+1 the bonds start at
positions congruent to t mod 2. At the left boundary all negative
sites are zero. Run this reversible rule in both directions.

For integer k the column at k has bits

    c_s = x_s(2k-s),       v_s = x_(s-1)(2k-s),
    N_s = c_s OR v_s,      y_s = 2 if c_s else v_s.

At this slant the count of c on [0,s] equals the count of x on [0,s]
at time 2k-s. Indeed the step at that time pairs s with s+1, so its
prefix strictly before s is separately conserved. Induct on s. In
particular c has m ones, and their positions r_0<...<r_(m-1) obey
r_i<=3i as in a horizontal row. Also, if y_s=1 and j+1 marks occur
through s, then s<=3j+1 by the same count in the horizontal row.

Put h_s=x_(s+1)(2k-s) and let primes mean the next column. At site
s and time 2k-s the swap is controlled by N_(s-1). The preceding
bond's OR is unchanged by that time step and is sampled in the
column just after the step. The outputs at s and s+1 are respectively
h_(s-1)=v'_(s+1) and c'_(s+1). Hence

    (c'_(s+1), h_(s-1)) = (c_s, h_s)   if N_(s-1)=1,
                           (h_s, c_s)   otherwise.                  (1)

Here N_(-1)=0, h_(-1)=1 and c'_0=1. Equation (1) is the stated
rule. Beyond the finite occupied range the register is zero.

In the coordinate s before shifting the outputs up by one, (1) permutes
marks just at the positions following a zero, with the origin included.
On an actual column, each nonempty positive run starts with a 2.
Indeed if N_(s-1)=0 the entire preceding bond is vacant before as
well as after the swap, so v_s=0. Group runs separated by single zeros,
breaking at gaps of at least two zeros. Within each group, all its
run starts are marked and the register shifts these marks one place
along the selected positions toward smaller s. This removes the
**last** run's starting mark and adds one just before the group,
leaving intervening mark sites unchanged. The insertion for the
first group uses the fixed left endpoint.

## 2. Recovering a horizontal row from just the 2s

Given c' alone, initialize v'_0=0 and v'_1=1. Equation (1) inverts
in increasing order of s via

    (c_s, v'_(s+2)) = (c'_(s+1), v'_(s+1))    if N_(s-1)=1,
                       (v'_(s+1), c'_(s+1))    otherwise.             (2)

The control is in the previous column and calls for the same
reconstruction there, on a shorter prefix. More precisely, recovering
v' through index b uses the current c' through b-1 and asks for controls
only through b-3 in the preceding column. All needed preceding c bits
are already available when used, since their indices are smaller than
s. Fill the triangle by increasing sum of the bit index and the number
of columns into the past, current column first on ties. The base values
are c_0=1, v_0=0, v_1=1 on actual columns. The cost for width b is
O(b^2) bit operations and space with sequential access along diagonals.

Thus the 2s give y. Apply (1) forward, keeping its register outputs.
In column k>=1 the bits c_(2k) and v_(2k) are precisely
x_(2k)(0) and x_(2k-1)(0). This reconstructs the original row in
O(m^2) work. Sampling from horizontal rows to the 2s is injective.
Both sets are the same finite 2-Dyck domain, so sampling is a
bijection. In particular every pulse word has exactly one genuine
marking and column evolution is conjugate to two paired layers.

## 3. Starting and stopping

The condition that c starts with m ones is equivalent by prefix
counts to the paired row at time 2k-m+1 being the packed root.
This is exactly the required starting bond parity m-1. Thus the
primitive return time of the columns is p_n/2 by the paired-layer
conjugacy, since the bond parity alternates at every paired step.
Any symbols beyond a packed prefix are 0s or 1s, which leave h=0
as the descending scan reaches the prefix. They have no effect on
the first output, justifying the initialization with no 1s.

In the paired representation an ordinary terminal one means that
site s=3m-3 is occupied and is a right endpoint of a bond. This
uses the final decoded gap in [paired layers](paired-layers.md).
Column k reads c_s when that site is a left endpoint. Its value
cannot change in this step since all sites farther right are empty
and an occupied s would have its preceding particle at most s-3.
For m=1 the preceding sites are both outside. Hence the column gives
the required right-endpoint reading one step later. These q readings
include each eligible time modulo p_n once. Terminal parity gives
the midpoint bit.

## 4. A bound for arbitrary auxiliary marks

Consider any finite ternary word starting with 2. Give it slack D>=0
when, writing C_s for its number of 2s through s,

    y_s=2 implies s   <=3(C_s-1)+D,
    y_s=1 implies s-1 <=3(C_s-1)+D.

The update preserves the number m of 2s and never needs larger D.
Indeed conservation at each register exchange in (1) gives

    C'_(s+1)=C_s+h_s.

If h_s=1 then s+1<=3C_s+D. For N_s=1 this follows directly from
the bound at s. For N_s=0 the preceding scan at s+1 must have placed
a mark in the register, so c_(s+1)=1 and the bound there suffices.
This settles both possible output symbols for h_s=1.
When h_s=0 a nonzero output requires c_s=1. An output 1 uses just
the input bound at s. An output 2 needs N_(s-1)=1, and
s-1<=3(C_s-2)+1+D then gives the required bound at s+1.

Every column thus fits in 3m+D sites, including any transient.
Inversion (2) applies to each pair of successive outputs with v'
given by the emitted register bits, even when the starting v was
arbitrary wherever masked. Each previous column needed to recover
v' reduces the last required index by at least three. At the first
step v'_0=0 and v'_1=1 already hold. Consequently after at most
ceil((3m+D)/3) updates all auxiliary marks are determined by the
current pulse bits. For D=0 the result belongs to the genuine
2-Dyck image. This is a bound on the time to enter that image,
not the time to return within it.

Run `python -m unittest test_tilted_columns`. This checks the
bijection and dynamics through m=7, the horizontal inverse through
m=6, the slack and recovery statements on all ternary words of
length at most nine starting with 2, and both counts through n=44.
