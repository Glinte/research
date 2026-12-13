# One binary current determines the whole subcritical ring

There is a binary ring update Q and a binary observation at a **single
fixed bond** with the following properties.

* With more zeros than ones, Q evolves each Catalan component by I
  (the ordinary inverse sweep) and translates the components left by
  one site. Every initial ring of N bits is recovered in O(N²)
  coordinate work from 2N-1 observations. No separator positions,
  densities or periods are needed.
* If the ring starts with the aligned packet W(x)0 of width n>=2,
  exactly 2n-3 consecutive observations from time zero suffice. The
  possible observations are just partial Dyck paths. The completed
  path encodes a specific conjugate of x.
* On the orbit of the packed root the observation has primitive period
  lcm(2n+1,p_n). Even a grammar for one complete period of those
  individual bits needs at least this length divided by O(n)
  concatenations, up to an additive constant.

The last result limits literal trace compression. It leaves the
scalar counting problem open.

## 1. Currents on the binary tape

Let W(x) concatenate blocks 1^a 0 for each entry a of a Catalan
occupancy word x. Define a packet P(x)=W(x)0 including the extra
zero. Allow P(empty)=0. Use zero-based indices for bits and call
the bond after bit i bond i. On a cyclic word w containing both
letters, split at every 01 into maximal blocks

    1^r 0^e,     r,e >= 1.

When e>=2 exchange the first and last bits of this block. Do this
simultaneously for all such blocks to obtain Qw. Set c_i=1 on every
**internal** bond of each exchanged block and zero elsewhere.
For the all-zero ring take Qw=w and c identically one. These choices
give the conservation law and a right-to-left computation

    (Qw)_i = w_i + c_(i-1) - c_i,
    c_i = z_(i+1)     if z_i=1,          z_i=1-w_i,
          c_(i+1)     otherwise.                              (1)

One starts at a vacancy and proceeds to the left. Equivalently a
step takes inputs z_i,c_i and emits c_(i-1),z'_i in that order if
z_(i-1)=1, and in the opposite order otherwise. This is the shifted
version of the reverse [Fredkin sweep](facilitated-sweep.md).
The observation is u_i(t)=1-c_i(Q^t w).

Let S denote the cyclic left shift. For concatenated packets,

    Q(P(x) P(y) ...) = S(P(Ix) P(Iy) ...).                     (2)

To verify this directly, append a zero cell to each x and use the
[ring flux](ring-predecessors.md) f_i=x_i [x_(i+1)=0]-[x_i>0].
The flux at every extra cell vanishes, as does the flux at the
preceding Catalan endpoint. The zero following x_i ones, initially
at binary position b_i, is at b_i-1-f_i after the right side of
(2), by summing the fluxes up to i. On a block 1^r 0 with next bit
one the zero stays in place. On 1^r 0^e with e>=2 the first zero
goes to the first one and every other zero moves one place left.
This is exactly the block exchange. Extra empty packets contribute
to these runs of zeros.

If w has d>0 more zeros than ones, integrate increments 2w_i-1 on
its doubly infinite periodic lift. The strict descending records
are intrinsic, d per circuit, since the total increment is -d and
downward jumps have size one. Cutting after each record gives the
unique split into packets. Thus Q is a permutation on these words.
For one packet of length N, the unique separating zero returns to
its site exactly at multiples of N, so the Q-period is the least
common multiple of N and the I-period.

## 2. Read packets in time

Use S_j(x) for mass in the first j cells. Take the positive
[profile](cut-time.md) J from the offsets 0,1,...,n-2, so that

    S_j(Jx) = S_j(A^(j-1)x)         for 1<=j<n.

Let D be the [crossing involution](crossing-duality.md) and put
K=J D, with K(empty)=empty. Both K and its inverse take O(n²)
coordinate work. If the first bit of P(x) is at site zero at time
zero, then with N=2n+1

    (u_0(-1), u_0(0), ..., u_0(N-2)) = P(Kx).                 (3)

More generally this holds at every packet start at the bond site,
using x at that time. In particular a spatial separator at site r
at time zero yields a temporal separator at time r-1 modulo the
ring length. The shift in (3) matters when decoding.

For the proof, a nonempty packet starts with one, so one tick
earlier the current across the preceding extra zero at bond zero
was zero. An empty packet instead starts with zero and has preceding
current one, proving its case immediately. For n>=1 use the packet
in its own coordinates at time t and let B(t) count zeros through
bit t inclusive in P(I^t x). We have B(0)=0. For 0<=t<=N-2,

    B(t+1) = B(t)+c_0(Q^t w).

Indeed the incoming current at the left of the packet vanishes.
The outgoing current through bit t in packet coordinates is c_0,
and passing from Q to the unshifted next packet adds its initial
one, which does not affect the zero count. The i-th ordinary zero,
numbering from i=0, first enters this count at the smallest t>=0
with

    i + S_(i+1)(I^t x) <= t.

This is the first crossing of level i+1 by the clock
t+1-S_(i+1)(I^t x). By the first-passage identity in the linked
crossing proof its time is

    i + S_(i+1)(A^i D x) = i + S_(i+1)(Kx).

The final extra zero enters at t=N-1. Thus the positions of the
zeros in (3) are precisely those in P(Kx), proving the claim.
For a spatial separator initially at site r, the next packet
starts at the bond site at time r+1. Its temporal start is r,
so the preceding temporal separator is at r-1 modulo the length.

The next bond to the left sees the same packet one tick later,
with encoded state

    K I K^(-1) = J A J^(-1) = G(1,2).                          (4)

The first equality uses D I=A D. For the second let
Z_i(t)=S_(i+1)(A^(t+i) y), with the usual constant boundary
values. In the [sweep formula](cut-time.md) use the option of the
updated right neighbor. The next value of Z_i is Z_i, Z_(i+1),
or Z_i-1 according as r=Z_i(t)-Z_(i-1)(t+2) is zero, one,
or at least two. Every ordinary prefix mass falls by at most one
per tick, so Z_(i-1)(t+2)>=Z_(i-1)(t+1)-1. This is exactly the
[cumulative equation for G(1,2)](docs/notes/pulses/pulse-lift.md), acting on the
associated particle positions. Successive encodings at the same
bond one ring circuit apart consequently differ by G(1,2) raised
to the ring length.

## 3. Recover the initial state

Assume a valid observed history at bond zero from time zero. By
(3), temporal packet lengths repeat around the circuit. Even if
the initial bit starts inside a packet, the first true separator
is a strict drop below every preceding observed prefix. All further
strict drops are true separators. Hence the last strict drop in
the first N observations is a true separator. If it is at r set
b=(r+1) mod N. Observations b through b+N-1 inclusive form a full
circuit of complete packets. They are available with 2N-1 bits.
Split at strict drops. For a temporal packet P(y) beginning at time
t the spatial packet at time zero is

    P(A^(t+1) K^(-1)y),    beginning at site t+1 modulo N.     (5)

This follows from (2) and (3). All powers in this reconstruction
have exponent at most 2N. Summing over the disjoint packets gives
O(N²) work. Powers on the empty word act trivially.

For a **single unmarked packet** with N=2n+1 and n>=1 a sufficient
horizon is h=max(N-1,2N-6). In the first N-1 observations take b
one after the last strict drop or zero if none. The latter case
means the separator is at index N-1. There is a packet beginning
at b. If b>=N-2, use the preceding packet, starting at time -1
or -2. Its missing first bit is one and its possible missing
second bit is determined by the total n ones. Otherwise at least
N-3 bits of the packet beginning at b are available. The final
two zeros and the total weight determine the rest. Apply (5).
For n=5 and n=6, respectively, the following pairs agree for
h-1 observations and disagree on the next.

    11001010010    00110100011
    1111000010010  0011110000011

For an **aligned packet** starting at site zero, its temporal first
bit at time -1 is already known. Observations at times 0 through
N-5 therefore suffice, for a total of N-4=2n-3 bits when n>=2.
This bound is sharp for every such n. The two possible encoded
states O_n and O_(n-2) concatenated with (2,0) differ first at bit
N-4 of P, hence at observation time N-5. K is a permutation, so
both occur. At n=1 there is only one aligned state. Prescribing
any subset of aligned observations in (3) gives an ordinary
polynomial-time Dyck path completion count by position and height.

## 4. A limitation of trace compression

Let L=lcm(N,p_n) and w=P(R_n). The cyclic length-h factors in the
current at bond zero over one Q-lap are all distinct. Otherwise
the reconstruction in section 3 would give a repeated starting
ring state before its return. Thus the binary current has primitive
period L, even when N and p_n share factors.

If a straight-line concatenation grammar with g binary joins writes
one lap, one additional join writes two copies. For h>=2 the number
of distinct length-h factors is at most (g+1)(h-1). Each factor
has a smallest containing join in a parse tree and crosses that
join at one of h-1 offsets. When h<=L, every cyclic factor occurs
in two copies. When h>L, the same inequality L<=(g+1)(h-1)
already holds trivially. This lower bound concerns a
literal binary output. A scalar period algorithm could avoid it.

Run `python -m unittest test_cut_time_current` for direct run,
transfer, packet and recovery checks, including every subcritical
ring through length eleven and all one-packet words through n=6.
