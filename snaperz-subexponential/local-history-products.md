# An exponential lap with short individual site histories

For **every sufficiently large width n** there is a Catalan input
of occupancy at most six throughout its ordinary orbit with

* primitive period \(p=2^{\Theta(n)}\),
* a period \(O(n\log^2 n)\) at each individual site,
* [occupancy substring ratio](local-history.md) \(D=O(n\log^2 n)\)
  and [rank contact count](rank-merge.md) \(J=O(n^2\log^3 n)\).

Here the two statistics refer to the first lap from the given input.
One may delete the initial phase, reverse time, or include cyclic
factors for the substring bound. In contrast, the word of **joint**
rows has p distinct letters, so any ordinary binary concatenation
grammar for that word needs at least p rules.

The construction uses permanently silent joins. It is off the packed
orbit and gives no bound on packed periods. It separates individual
histories from the whole lap, leaving the relation between D and J
on interacting trajectories open.

## Choosing the blocks

Use the [period spectrum theorem](period-spectrum.md). For each
\(b\ge 2\) it gives silent Catalan blocks of a common width
\[
    N_b = 995344813118 b - 418899251208
\]
with primitive periods \(K_b q\) for every \(1\le q\le 2^b\).
Here \(K_b=O(b^2)\) is a multiple of three. Silence means that the
last site is always empty. All entries stay at most six.

Put \(b=\lfloor\log_2 n\rfloor\), \(L=2^b\) and
\(r=\lfloor(n-4)/N_b\rfloor\). For large n this gives
\(r=\Theta(n/\log n)\). Select r distinct primes at most L.
For each selected prime take its largest power q at most L.

To see there are enough primes, the same
[elementary lcm estimate](period-spectrum.md#3-order-and-linear-representations)
gives \(\operatorname{lcm}(1,\ldots,L)\ge 2^{L-1}\).
The lcm is the product of the largest allowed powers of the primes
through L. Each contributes at most b bits to its base-two logarithm,
so there are at least \((L-1)/b\) primes. This is more than r since
\(L>n/2\) and \(N_b>4b\). Each q exceeds \(\sqrt L\). Indeed if
the prime exceeds that threshold then so does q, and otherwise
multiplying q by the prime would still fit if \(q\le\sqrt L\).

Concatenate the r blocks and use the period-three silent padding
of the same theorem for the remaining \(n-rN_b\ge4\) sites. The
padding is made of blocks of widths 4 through 7. Every joining
gate sees a zero on the left after the isolated left sweep.
Consequently each block evolves independently on the whole orbit.
Returning to the initial row requires and suffices for all the
blocks to return. By coprimality the resulting period is
\[
   \operatorname{lcm}(K_b q_1,\ldots,K_b q_r,3)
       = K_b\prod_{j=1}^r q_j
       > 2^{br/2}.
\]
The upper bound follows from the Catalan state count. Prime selection
by sieving, construction from the spectrum program and this period
calculation all take polynomial bit work in n.

## What stays small

Each individual site repeats after its own block period, at most
\(K_b L=O(n\log^2 n)\). At any length there are at most this many
substrings, one per local phase. A grammar for a complete site
history can store one local period literally, then use doubling and
concatenation to repeat it to the required length, costing \(O(\log p)\)
more rules. Even the sum of all individual grammar sizes is polynomial.

At every join, the left block's final site is empty and the right
block starts with a positive head. The rank gap is therefore at
least two forever. No interval witnessing J can include that cut
as an internal cut. A block of width w and period P offers at most
\(w^2 P\) candidate lists by specifying the rank range and its
final local phase. Summing over the blocks gives the claimed bound.
