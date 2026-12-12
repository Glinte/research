# Weighted removals compose, and changing the two powers cannot restart them

Use the [reservoir](terminal-recursion-family.md) with arbitrary
nonnegative integer parameters d,q. It has first return

    F(d,q) = P^d A^q E,      clock a+d+q,

where a is the input head, P sweeps the tail and E replaces the
head by zero and injects its a units one by one. Test a removal
of k physical sites as follows.

1. In dimension k+1 begin at the all-one physical row with empty
   reservoir and q free sweeps pending. This is the end of the
   initial packed release.
2. Let L be the first tick on which the terminal site clears.
3. Count this as the first fall. Require k consecutive left moves
   of the last occupied site and a reservoir pull due immediately
   afterwards.

Call this a successful removal. At the end of the k falls the
physical row is packed. Each pull has added one unit to the
rightmost pile and k+1 is the total mass.

The following statements hold.

* Each success gives another weighted family F(d+2k,L-1) by an
  exact first return. Successive removals of k and j are equivalent
  to a single removal of k+j whenever the k removal succeeds.
  Their **total** width is at most 1306, even for an arbitrary seed.
* For q >= 435 the only success is k=16, q=451, at every d.
* At residual dimension m >= 32, no choice of d,q that reproduces
  even the **first packed endpoint** of F(31,435) admits a removal.
  This still holds if the endpoints need only agree up to an
  arbitrary ordinary power on the tail.

These are limitations of the specified contact and descent mechanism.
They permit other sections, exchanges involving reversals, or
preserving only the final count. There is no general lower bound
on the counting problem here.

## Return identity

At the start of releases, read the reservoir contents into the
empty head. In dimension k+m induce on inputs of the form

    (a+k, 0^k, z),        a >= 1,   |z| = m-1.

The first k injections fill the prefix with ones and leave the
suffix at (0,A^k z). The remaining a preserve the k ones and
give the suffix E(a,A^k z). For another L-1 ticks the prefix
behaves as in the test. Its effective final site stays zero on
every such sweep, since a positive value would have pulled the
test singleton or pushed into it, the latter violating the
terminal bound. This also covers a tail-only tick that leaves
the first physical site empty. Meanwhile the suffix sweeps
freely to

    v = A^(L-1) E(a,A^k z).

Its head is positive. The next tick pulls that head onto the last
prefix site. The following k-1 falls carry the pile all the way
to the first physical site. Indeed any extra units on a pulled
pile follow each pull and change no earlier gate. The reservoir
schedule through those falls agrees with the test. This uses
the fact that the marked pile only reaches the first site at
the end.

The next pull loads k+v_0 and starts d tail-only ticks. From
the first contact the old suffix head stays empty and its
remaining sites have been sweeping freely. Thus the raw return is

    (k+v_0, 0^k, A^(k+d) v_tail),       clock a+2k+d+L-1.

Before contact, intervening release starts cannot qualify since
the suffix head stays positive. During the falls the pile sits
among the required zeros until the final fall. Hence this is
the first return. Dropping k units and k zeros, then normalizing
the tail by P^k, gives the claimed family and clock.

In fact from the end of the initial release the physical suffix
follows the reduced reservoir timing exactly. There are L-1 free
ticks. Then its first site is cleared and the remaining tail runs
alone for k+d+k ticks, the last k being the initial filling of
the upper prefix. This is followed by v_0 injections. Repeat from
the rebuilt all-one prefix. Terminal visits therefore agree
throughout a packed lap, including m=1.

This proves the composition statement as well. In a system with
k+j+1 sites, the first j falls of a putative full descent are
exactly the j falls in the smaller test. After them the marked
pile is at the head of the suffix. It can leave that site for
the upper prefix only at a reduced pull. Such a pull necessarily
starts the certified k falls and leads to the upper pull. The
[arbitrary-control certificate](mass-kernel-suffix.md) forbids
a single success with k >= 1307, hence also any chain removing
that many sites.

## The large free exponent

For q >= 435, the first 435 ticks are ordinary sweeps.
If k mod 16 is r > 0, the [isolated block rule](unimodal-return-kernels.md)
gives first contact within 16 ticks. All earlier whole blocks of
16 remain isolated through tick 435. If there is such a block,
the positive trailing system of r+1 sites cannot leave its own
interval during the r+1 required falls. For k=r the putative
descent would finish by tick 30, well before a pull is due.

Suppose k is a multiple of 16 at least 32. Just before tick 436
the row is copies of B_435 followed by one, in the notation of
the [certificate](mass-kernel-suffix.md). Its last requirement
is just 28 entries before the final singleton. Those entries
exclude the reservoir head, so tick 436 clears the terminal site
and only seven further falls are possible, even when q=435.

For k=16 and q>=436 the ordinary first contact is at tick 436.
For q=435 the same holds. The first reservoir pull changes the
initial occupancy of B_435 from two to zero if d>0, or to one
for an immediate injection if d=0. Either isolated sweep still
ends in one, by the explicit B_435 row. Thus the desired pull
must be due just after tick 451. If the first pull is earlier,
the following q free ticks alone preclude another pull there.
This forces q=451, which works by the ordinary width-16 kernel.

## Testing alternative exponents at the packed input

Let O_m be the all-one row. The first packed step produces
P^d A^q O_m. Two candidate results can agree up to a power of
P only if their heads agree and their tails are on the same
ordinary orbit. The target A^435 O_m begins with two copies of

    B_435 = (2,0,4,0,0,1,1,0,2,0,2,0,2,1,1,0)

for m >= 32. For q>=435 the only removable option q=451
already fails at the head. The [collapse of the first 16
sites](unimodal-return-kernels.md) makes that head at least 17.

For q<=435 the row begins with two copies of B_q. The following
finite tests use just these blocks.

| Necessary condition | q remaining |
|---|---:|
| Head two, tail beginning in zero followed by a positive site | 54 |
| Same isolated six-site orbit after those first two entries | 27 |
| Next eight-site block eventually has a positive terminal site in isolation | 3 |
| Same sixteen-site suspension membership after the first eight entries | 1 |

The first condition holds throughout the target tail orbit because
its leading zero persists and the first positive site stays positive.
The next six entries (4,0,0,1,1,0) form an isolated cycle of period
six whose terminal site stays zero. Thus every target tail phase
has this six-site factor, and the rest of the tail evolves independently.

In that remainder the first eight entries of the target would
sweep in isolation to a positive terminal site in one tick. A
candidate with a permanently empty terminal site in this block
cannot reach the target, since that block stays independent and
silent. The survivors are 7, 15 and 435. For these three, remove
the first eight entries of the full row. The remainder is Catalan
because the removed prefix is balanced. At 7 and 15 it belongs to
the [sixteen-site suspension](section-prefix-recognizer.md).
At 435 it is outside. This invariant separates both remaining
alternatives from the target.

## Computation

Run `python mass_kernel_family.py` for the four filters and
`python -m unittest mass_kernel_family_test mass_kernel_suffix_test`
for the checks. The [implementation](mass_kernel_family.py)
includes the direct weighted test and the large-parameter shortcuts.
For example a genuine reduction outside the physical family is

    from arithmetic_return_family import Family
    from mass_kernel_family import reduce
    assert reduce(Family(2, 0), 25) == Family(52, 13170)

The direct test terminates because the full release from the packed
root lies on the finite reservoir cycle, which eventually clears
the terminal site. For q < 435, long d waits are accelerated by
detecting an ordinary tail cycle without a contact. There are
at most Catalan(k+1) release starts to inspect by the
[family permutation](arithmetic-induction-closure.md), and fewer
than 4^(k+1) occupancy rows per autonomous wait by composition
counting. Thus the direct test here costs exp(O(k)) times a
polynomial in the parameter bit length. The absolute bound on
k gives a finite decision scheme with potentially very large
constants. These reductions do not bound the period after the
last success.
