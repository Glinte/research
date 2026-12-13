# Prefix returns with a depth cap and a complete list of their widths

Use the [depth-limited sweep](../../../depth-layers.md) A at any positive cap K.
For all-one words O_r, write L for the first positive terminal-one
time. Call r a kernel at K if the capped erasure record is

    0^(L-1) 1^r,

where erasure means sweeping and then deleting a final one when present.
There is an exact weighted first return on the entire section O_r||u,
for any nonempty capped Catalan suffix u. Put c equal to the first
occupancy after L-1 independent capped sweeps of u. Then the clock is

    L+2r-2+min(c, K+1-r).                                        (1)

In particular, when r>=K, the period from all ones at every width
n>r is divisible by **L+r+K-1**. For example K=2 gives the factor
160 for all n>16, K=9 gives 256, K=11 gives 460 and K=15 gives 466.

The table gives every kernel at every K>=2. Entries are L. An empty
entry means that r is not a kernel, and no r outside the table occurs.

| r | K=2 | 3 | 4 | 5,6 | 7 | 8 | 9 | 10 | 11 | 12 | K>=13 |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 | 2 |
| 3 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 |
| 4 | 5 | 6 | 6 | 6 | 6 | 6 | 6 | 6 | 6 | 6 | 6 |
| 8 | | 14 | 41 | 16 | 16 | 16 | 16 | 16 | 16 | 16 | 16 |
| 16 | 143 | | | | 38 | | 232 | | 434 | | 436 |

At K=1 precisely r=2^a-2^b with integers a>b>=0 work, and L=2^b.
Thus the only positive uniform cap admitting arbitrarily long
single-run prefix kernels is one, where the dynamics are linear.

This generalizes the [ordinary kernel](../../../unimodal-return-kernels.md)
and gives a second finite proof of its classification. The [code](../../../pulse_lift_caps.py)
also computes the exact suffix endpoint and terminal count. The
capped section may still require many returns, and the original
uncapped problem does not inherit the fixed-cap divisibilities.

## 1. Factoring the interaction

For a word with initial height b, add a-1 at each occupancy a. The
height must remain between 0 and K and end at zero. Write A_b for
the cap sweep on this domain, so A=A_0. At a gate (a,v) with current
height h just before it, only the usual pull changes. For a=1 it gives

    (1+v-e,e),       e=[h+v>K].

Indeed h+v-1<=K, and the previous cut resets to the smaller of h+v
and K. This is the cyclic height rule from the depth layers.

Define U_0 empty and U_j=A^(-1)(U_(j-1)||1). By reversibility U_r
is exactly the unique r-word with r consecutive erasures. Thus at a
kernel the state of O_r after L-1 independent sweeps is U_r. All
earlier positive steps leave zero terminal occupancy, so the suffix
evolves independently. A repeated all-one prefix before L is
impossible since O_r ends with a one.

Write v=A^(L-1) u=(c,z), where 1<=c<=K+1. Define

    d=max(0,r+c-K-1),        S=2r-1-d.

After these L-1 sweeps the next **S** sweeps run z independently
by A_(c-1). The next **c** sweeps inject into the suffix. More
precisely set

    y=(0, A_(c-1)^S z).

For b=c-1,c-2,...,0, replace y by A_b(y+e_0), adding a head unit.
The full endpoint is O_r||y. If c=K+1 the intermediate notation
(0,z') uses initial height K+1, but the first injection reduces that
height to K before applying any gate. Every actual sweep is legal.

To check the formula, start with U_r||(c,z). After j=0,...,r
collapse steps, the displayed prefix through site r (zero-based) is

    U_(r-j) || (min(c+j,K+1)) || 1^e || 0^(j-e),
    e=max(0,c+j-K-1).                                          (2)

When j=r and e=r the last displayed one is an incoming carry at
the first tail gate. Its further processing belongs to the first
injection. For the induction, U_(r-j) produces U_(r-j-1)||1,
which pulls the pile one place left. Below saturation it leaves
zero. At saturation it leaves a one and propagates through the run
of ones at height K, adding one to that run. Its encounter with a
zero leaves the two values unchanged. The height before z stays
c-1 through these independent steps.

If d<r, (2) at j=r gives a head pile and d filled pipeline
positions. Exactly r-1-d additional head pushes fill the pipeline
through site r-1, leaving the head c+1 and site r empty. Each
of these pushes goes straight through the existing ones, stops
at the first zero and gives another independent step of z.
This accounts for S=r+(r-1-d) steps. Each of the remaining c
pushes lowers the height before site r by one and supplies one
head unit to the suffix, exactly the stated injections. If d=r
then c=K+1. The first r-1 collapse steps already give S. The
final collapse propagates one into site r, starting the injections
immediately. Its prefix is (c,1^(r-1)), so c-1 more pushes finish.

Before the last injection the head remains greater than one
during the push stage. During the collapse there is always a
pile of at least two in the prefix after the first step. This
proves first return, with clock L-1+S+c as in (1). When r>=K,
c>=1 makes the minimum in (1) constant. Summing these clocks
through a section lap from O_n gives the divisibility claim.

To count terminal visits in (start,end], sum the post-sweep last
coordinates during the L-1 independent full suffix steps, the S
steps of z and the c injections. Empty z contributes zero since
the last site is then zero during those S steps. Thus no full-width
clock replay is needed after a suffix calculation.

## 2. Finite classification at K>=2

Fix T. For increasing n keep the first T deletion bits W(n) of O_n,
padding the record by zeros after extinction. Appending a singleton
to the initial word gives a deterministic rule W(n+1)=P(W(n)).
Indeed the balanced-prefix law survives the cap. A zero boundary
stays inactive. A one is exactly a one prepended to the next word
before its capped sweep, with initial height zero just before the
one. The cap therefore uses the same height as in the original
calculation. This proves the [singleton queue rule](../../../erasure-bulk.md)
without requiring any statement about ring predecessors.

Here is the complete certificate procedure.

1. Start W(0)=0^T. To obtain the next word start a queue at (1).
   For each input bit b, sweep (1^b)||queue, emit its last bit
   and delete its final one if present. An empty queue copies bits.
2. Stop at the first repetition W(v)=W(u), u<v. The entire
   sequence is then known to be periodic after u.
3. For each distinct record other than W(0), take the first run
   of ones. It exists. Its length l satisfies l<=n. If l=n this
   width is a kernel. Otherwise the certificate checks that a
   zero following the run is already present in the record.
   Thus the first run is too short. No width at its next or any
   later occurrence can qualify either. In the l=n case ensure
   the following zero is also visible before using this last
   argument. Here all successful runs finish strictly before T.

| K | T | u | v |
|---:|---:|---:|---:|
| 2 | 180 | 48 | 64 |
| 3 | 60 | 32 | 48 |
| 4 | 120 | 64 | 80 |
| 5 | 1760 | 32 | 64 |
| 6 | 550 | 32 | 64 |
| 7 | 60 | 48 | 64 |
| 8 | 70 | 32 | 48 |
| 9 | 260 | 32 | 64 |
| 10 | 175 | 32 | 48 |
| 11 | 470 | 32 | 64 |
| 12 | 320 | 16 | 48 |
| 13 through 80 | 460 | 32 | 64 |

In all rows u>0, excluding W(0) from the periodic part.
For K>80 the first 80 widths have exactly the same histories as
at K=80, since every n-cell Catalan surplus is at most n-1.
This includes the repeated record. Determinism of P for the
chosen K then forces precisely the same infinite record sequence.
No unrestricted search over widths or times is needed.

## 3. Cap one

With h_i the prefix heights and h_0=0 put z_i=1+h_i over F_2.
The inverse update on all interior cuts is z'_i=z_i+z_(i-1).
The forward update is prefix summation. From all ones (all
z_i=1), the forward value after t ticks is binom(t+i,i) modulo
two. Removing a terminal one leaves all earlier values unaffected
since these prefixes evolve autonomously.

At width n a terminal one means z_(n-1)=1. In binary, this is
equivalent to t AND (n-1)=0. Indeed over F_2 the factors
(1+x)^(2^j)=1+x^(2^j) show that the coefficient of x^i in
(1+x)^(t+i) is odd exactly when i uses only set bits of t+i,
equivalently when addition has no carry. The first positive t
is d, the lowest set bit of n.

For n consecutive erasures we need every integer from d to
H=d+n-1 to use only set bits of H. This holds precisely when H
is a string of ones. Otherwise some zero bit i below the highest
one has 2^i<n (as H<2n). Then H-2^i lies in the interval and
uses that zero bit, a contradiction. Thus n+d=2^a, proving the
classification.

Run `python -m unittest pulse_lift_caps_tests`. The tests verify
the finite search, the cap-one formula, the inverse gate rule and
the section endpoints and terminal counts. Additional cases
force c=K+1 so that the last collapse and first injection coincide.
