# Rotating selected bits on a circular tape

For a width-n Catalan row x write W(x) for its [Dyck word](binary-sweep-transducer.md),
one block of \(x_j\) ones followed by a zero per site. Use inverse
ordinary sweeps I. Take a circular tape of \(L=2n+1\) slots with n ones.
The update G rotates a sublist of bits one place to the left, leaving
all other positions alone. The sublist consists of **all positions
immediately following old zeros**, in their circular order. Then

    G(0 W(x)) = W(I x) 0.                                         (1)

Consequently the first return up to rotation of a single run of n
ones gives the packed period. A constant number of whole-word
operations implements a full sweep. The [counter](mass_kernel_tape.py)
still uses a full period of sweeps.

There is also a polynomial counting problem here. At each successive
bit position sample the number of ones through that position. Before
each sample either advance one inverse sweep or stay at the same
time. The choice can use **all earlier samples**. The resulting
increments are a Dyck word and, for *any* such policy, each Dyck word
occurs on exactly one initial row. Hence even with an arbitrary set
of increments unobserved, one can count the possible initial rows
using \(O(n^2)\) additions. The policy need not be evaluated to count.

One register of this rotation, observed for all time, has very
different behavior. On an orbit with ordinary period p the register
has period \(P=Lp/\gcd(L,p)\), and **all P cyclic windows of length
\(2L-1\) are distinct**. This obstructs one possible use of
concatenation grammars for the packed period.

## The rotation

Let \(b_i\) be the current bits with indices increasing to the right.
Let \(u_i\) be the bit after the first zero weakly to the right of i.
Write \(b'_i\) for the new bit. Then

    u_(i−1) = b_i    if b_(i−1)=0,       u_i otherwise,
    b'_i    = u_i    if b_(i−1)=0,       b_i otherwise.            (2)

Thus \(u_i\) is the bit that would arrive at i on an exchange. A
selected i receives the old bit at the next selected slot, including
the case of a one-element list. These registers also give a temporal
rotation. On a periodic orbit, at the times with \(b_{i-1}=0\) the
outgoing \(u_{i-1}\) is the preceding selected value of \(u_i\),
since \(b_i\) holds that value until the next exchange. At all other
times the two registers agree. In particular every slot sees the
same total number of register ones over a period.

Put the first zero of \(0W(x)\) at slot zero, and \(m=2n\). Then
\(u_m=u_{m-1}=0\) because the last and first bits are zero.
For \(1≤k≤m\), the k output bits at slots 0 through k−1 are given
by a **reverse Fredkin sweep** on the string

    b_1 b_2 … b_(k−1) u_(k−1).                                    (3)

Indeed in (2), given the ordered pair \((b_i,u_i)\), the output
\((u_{i-1},b'_i)\) is obtained by swapping just when \(b_{i-1}=1\).
Read i from k−1 down to one. The control at zero is idle and the
first output bit is \(u_0\). At k=m the string (3) is exactly W(x).
The [Fredkin description](facilitated-sweep.md) proves (1).

Every tape of these counts is a unique rotation of some such
\(0W(x)\), by the same minimum-cut proof as for W(x)0. Thus G is
a permutation. A return to a rotation occurs precisely after a
multiple of p updates and the displacement equals the time modulo
L. This gives the labelled period P.

### A whole-word sweep

Represent W as an integer b, left end most significant. The prepended
zero occupies the next unused bit. With bitwise notation compute

    starts = (b << 1) & ~b
    u      = (b XOR (b + (starts << 1))) >> 1
    old    = b >> 1
    result = ((b & old) | (u & ~old)) >> 1.

The second line extracts the carries in adding \(b\mathbin{\rm OR}
\mathrm{starts}\) and starts. Indeed their XOR is b and their sum
is b plus twice starts. At a zero bit the carry out is precisely
the bit to its right. At a one it copies the carry from the right.
The initial carry is zero, giving exactly the register word in (2).
The last shift removes the final zero in (1). Tracking the parity
of visits with the second lowest bit set gives the
[terminal parity](canonical-membership-counting.md) for \(n>1\).
At width one use zero.

## Counting observations across changing times

Choose the time increments \(d_i\) one by one in \(\{0,1\}\).
Put \(s_k=\sum_{i=1}^k d_i\), \(q_0=0\), and let \(q_k\) count
ones in the first k bits of \(W(I^{s_k} x)\). Write \(v_k=q_k-q_{k-1}\).
The register argument proves that each increment is a bit. In fact
to reconstruct the current k-bit prefix z from the preceding prefix

* append \(v_k\) if \(d_k=0\),
* append \(v_k\) and perform a reverse Fredkin sweep of this k-bit
  string if \(d_k=1\).

In the second case (3) applies to the row before advancing. The
reverse sweep preserves weight, so \(v_k\) is precisely the appended
register. Each \(q_k\) is the prefix count of a Dyck word, so
\(2q_k≥k\) and \(q_m=n\). Thus v itself is a Dyck word. The
reconstruction gives \(I^{s_m} x\), and then \(s_m\) ordinary forward
sweeps recover x. All choices of the policy can be replayed as
the prefix grows. This proves injectivity and hence bijectivity.

For a pattern in \(0,1,?\) of length m, start one walk at height zero.
At each bit add the count from each current height to the next
height one higher on an allowed one and one lower on an allowed zero.
Suppress negative heights. The final count at zero answers the query.
All counts have \(O(n)\) bits. Even for a policy depending on hidden
increments the bijection is on the *complete* words, so this same
calculation applies.

For instance, on the eight-bit pattern below the call counts the
matching width-four starting rows for every rule, including the
specified one.

    from mass_kernel_tape import completions, observe, restore
    rule = lambda prefix: prefix.count('1') % 2
    word = observe((2, 1, 1, 0), rule)
    assert restore(word, rule) == (2, 1, 1, 0)
    print(completions('1?0???00'))

## A fixed register remembers every phase

Observe \(u_0\) in the unrotated slots of the evolving tape. Start
with \(0W(x)\). At time \(t<m\) the observed bit is the register
at index t of \(0W(I^t x)\) by (1). Thus the first m bits are
precisely the increments for the always-advance rule. Denote this
bijection by \(\theta\). At time m the observed bit is zero.
Over P ticks the complete record therefore consists of blocks

    θ(I^(rL) x) 0,       0 ≤ r < P/L.

They are distinct by the definition of p. Every other slot gives
the same construction starting at a suitable time in the cycle.

In any window of length L, take partial sums with a one worth +1
and a zero worth −1. Their **first minimum** is the end of the
current block, counting a window starting at a boundary as beginning
a fresh block. Indeed each complete block has sum −1 with every
proper prefix nonnegative. From an interior start the remaining
suffix first attains its minimum at the block end and the next
partial block cannot lower it further. Thus any \(2L-1\) consecutive
bits locate a complete block as well as the offset within the
starting block. They determine the phase, proving the claimed
window and period bounds.

A binary concatenation grammar of size g for one period has at most
\(O(gk)\) distinct cyclic length-k substrings for \(k≤2P\). Use
three copies and charge each substring to the first concatenation
it crosses and its offset at that join. Here \(k=2L-1\) gives
\(g=\Omega(p/\gcd(p,L))\). This concerns one register on the
*labelled tape orbit*. It does not impose a lower bound on
algorithms that count without constructing that record.

Run `python3 -m unittest mass_kernel_tape_test` for direct rotations
through ten slots, whole-word sweeps through width nine, packed
counts through width 30, adaptive reconstructions and the register
windows on every orbit through width seven.
