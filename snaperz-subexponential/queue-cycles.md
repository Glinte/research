# The cycles of a driven erasure queue are ring histories

Write Q_x for the [queue](lazy-deletion-counting.md) starting at a
nonempty Catalan word x. On an input bit a it sweeps (1^a)||x, emits
the last bit b and retains G((1^a)||x). An empty queue copies the
input. Q_x acts on t-bit words for every t, and on infinite streams.
Composition satisfies Q_(x||y) = Q_y Q_x. In particular P=Q_(1)
inserts a singleton and P^n(0...) is the all-one deletion stream.

**Theorem.** Suppose x is primitive as a spatial word. The cycles of
Q_x on t bits are in bijection with rotation classes of primitive
periodic words y whose t-th [ring image](ring-predecessors.md) is x
as a periodic word, up to rotation. Use primitive representatives
throughout. For x=(1) require **first** arrival at all ones at t.
A representative of length d|x| corresponds to a cycle of length d,
always a power of two. Deleting the final bit corresponds exactly to
applying the ring rule once.

Here an inverse ring history may increase spatial period even when
computed from the same x. The [constructor](queue_cycles.py) only
needs two passes over the current queues per vertex. It explores all
cycles, including those inaccessible from zero input. For example P
has just one cycle on 303 bits and **two** on 304 bits. At 452 bits
the cycle lengths are 32 and 16. The least spatial period of the actual
[all-one background](erasure-bulk.md) at a given t sees only one of
these cycles.

## Lift one more bit

Take a cycle of length d on t-bit words, oriented in order of Q_x.
Let q_j be the queue after processing word j, for j modulo d. Then

    W = q_0 || ... || q_(d-1)       has length d|x|.

In fact the input and output lengths in ones over this cycle agree,
and their difference measures the change of total queue width. Each
factor is Catalan, possibly empty. To extend the cycle, pass a single
bit a through all these queues in order. Record the bit at entry to
each queue, and all updated queues. Let f(a) be the outgoing bit.

* A constant f gives one lift of length d. Begin with that constant.
* The identity gives two lifts of length d.
* A flip gives one lift of length 2d. Join the two passes, starting
  at zero and continuing at one.

The new bit of each input word is just the corresponding recorded
entry bit. Any orbit on t+1 bits projects onto an orbit on t bits,
and a cycle projects onto a cycle. Once on this base cycle, returning
to its starting phase takes exactly d steps. This proves completeness
and explains why all cycle lengths are dyadic. Moreover if a particular
orbit has cycle length d_s at depth s, its transient length at depth
t is at most

    sum_(0<=s<t, f_s constant) d_s <= (t-log_2 d_t) d_t.

For a bijective f the lift is already cyclic. Otherwise one circuit
suffices. The sum uses just the path of that orbit. For length L=|x|
one lifting computation takes O(d L) coordinate operations, by charging
one plus each queue length. Enumerating explicit words also requires
writing their bits. This is a fixed-horizon algorithm.

## Why this gives exactly the ring predecessors

Use F for the inverse-flux rule on a ring. For any Catalan tile W
of length N, passing a bit through its factors gives, by composition,
the terminal bit of A((1^a)||W). The new concatenation on a closed
pass is G((1^a)||W). If a=0 this is A W with terminal zero. If a=1
the output starts with the emission from the wraparound gate. Thus
its rotation placing that emission last is the closed-carrier
predecessor of W with initial carrier a, just before consuming W[0].
In the flip case apply this argument over W||W.

Conversely every nonconstant ring predecessor arises with carrier
zero or one at this very cut. To see it, normalize cyclic prefix
heights h of the predecessor y to minimum zero. Write i for the last
site before the start of W. The [parking identity](ring-parking.md)
gives the image height at i as

    h_i - (y_i [y_(i+1)=0] - [y_i>0]).

It is zero by the Catalan cut. An incoming carrier of at least two
would require y_i and y_(i+1) both positive, making this height
positive. Hence only zero and one are possible. The constant
all-one predecessor has the exceptional normalization and is
excluded precisely as in the theorem.

Begin with W=x at depth zero. Inductively W is primitive. A closed
lift of length d gives another primitive tile, because F commutes
with rotation and its image already has least period N. A doubled
lift has least period 2N. Indeed the only other possibility is N,
which would repeat the carrier at the same cut, contrary to the flip.
The two lifts for the identity cannot be rotations of one another:
after aligning their images, a rotation would fix primitive W, hence
be zero modulo N and give the very same carrier. For completeness
the [spatial-period lemma](ring-spatial-basin.md) bounds every
primitive predecessor by N or 2N. The two choices of starting bit in
the doubled case describe rotations of one cycle. This proves the
bijection inductively, including the absence of duplicates between
different parents since F is a function.

For a nonprimitive input x=u^r with u primitive, Q_x=Q_u^r. Each
d-cycle above splits into gcd(d,r) cycles of length d/gcd(d,r),
without any further cycle points. The empty queue is the identity
and is excluded here.

## Infinite inputs and synchronization

Truncate the orbit of any stream b at each depth t. Its eventual
cycle has a unique phase c_t such that, for all sufficiently large j,
Q_x^j b and Q_x^j c_t have the same first t bits. Namely subtract j
in the finite cycle from the phase reached. These c_t are compatible
under truncation. Thus there is a unique stream c with every prefix
cyclic and with the orbits of b and c eventually agreeing to each
fixed precision. Equivalently

    c = lim_(j -> infinity) Q_x^(2^j) b.

This projection is continuous, depends only on the corresponding
prefix at each precision, and commutes with Q_x.

For primitive x every path through the tree of cycles has one of
two forms.

* Unbounded d_t. Choose compatible starting phases. The coherent
  points on the path have coordinates j mod d_t, and the map adds
  one. These are precisely the 2-adic integers, since every power of
  two occurs. Each orbit is dense in this set by cycling at every
  finite depth. At a doubling the new input bit complements under
  advancing d_t positions. Hence recording the bits at just the
  doubling steps is another bijective coordinate system. Under
  uniform phase these bits are independent and fair, by successive
  two-to-one lifts.
* Bounded d_t. Eventually the primitive width is constant. There
  are finitely many rotation classes there, so following F from a
  repeated one shows that all earlier classes are on its cycle.
  The spatial period must then have been constant from the start.
  Thus d_t=1 throughout, and this is a fixed stream.

In particular P has no periodic streams, and each orbit closure
after discarding transient points is a binary adding machine. The
number of doubling digits through t on **every** P path is at least
log_2(log_4(t+1)) for t>=1: t+1 distinct ancestor classes must fit
among fewer than 4^d length-d weak compositions on the final width
d. This also follows with the improved necklace bound on the
canonical path. The path of zero input is a single one of these
adding machines. Its finite cyclic phases are exactly the eventual
values of D_t(n) in the width variable n.

For a general nonempty x other than an all-one word, a periodic input
stream exists if and only if its primitive spatial root u is periodic
under F. It is then a **unique fixed stream**. Indeed the only path
with d_t=1 forever follows the unique predecessor on the finite ring
cycle. Periodicity up to rotation implies labelled periodicity by
taking a further finite multiple. Passing to Q_u^r preserves the
fixed point and gives no finite periods on the unbounded paths.
For example, no nonsilent Catalan word can become silent merely by
taking a positive concatenation power: such a power would make zero
a periodic input of the original queue, hence already fixed.

If the entire F-cycle of u has cyclic height range at least two,
there is just one predecessor at every step. The t-bit map Q_u
therefore synchronizes **all** inputs to the unique fixed prefix
after at most t iterations. The fixed stream is eventually periodic
in its bit index: its successive closed passes, with the marked cut,
are deterministic on a finite set of length-|u| words on the ring
cycle. The same conclusion holds when that cycle has branching, by
choosing the unique continuing edge on the cycle. This does not
give a fast constructor for a large F-cycle.

## Checks and scope

Run `python -m unittest test_queue_cycles`. The tests enumerate every
input through six bits on every nonempty Catalan tile through width
six, check primitive lifts for eight levels against the independent
ring predecessor constructor, and replay both 452-bit cycles.

The time variable t remains a row count. The ordinary closed map on
deletion streams drops a bit and applies P when that bit was one.
It does not simply iterate a single fixed queue. Neither the adding
machine nor its cycle enumeration gives a subexponential ordinary
period counter.
