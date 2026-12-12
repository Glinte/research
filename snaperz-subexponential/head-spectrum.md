# The canonical countdown forces pairs of prime powers into one frequency

Let h(t) be the first occupancy at time t from the root of width n.
Write p for its primitive period. Every **pair** of full prime powers
in p divides the order of some single nonzero Fourier coefficient of
h. In particular, if p has only two distinct prime factors then the
primitive p-th roots occur. This uses the dynamics after the unique
maximum and strengthens the [individual
prime-power bound](linear-orbit-obstruction.md#3-even-the-head-readout-has-a-cyclotomic-bound).

For an exact characteristic-zero linear realization of the head with
d coordinates this gives

    log p = O(d^(1/4) sqrt(log(d+1))).

Thus d log²(d+1) = o(n^4) suffices for subexponential direct simulation,
including the midpoint test. The result gives no such upper bound on
d. A counter which only outputs the period need never realize h.

## A short witness

For n>=2, h(0)=n occurs once per lap. If h(t)>1 then h(t+1)=h(t)-1.
If h(t)=1 then h(t+1)>=2 since the second occupancy is positive.
For **any** two nonzero shifts a,b modulo p, the difference

    h(t)-h(t+a)-h(t+b)+h(t+a+b)                            (1)

is nonzero somewhere in 0<=t<=n-2. Indeed, if it vanishes at zero,
the fourth term h(a+b) is strictly smaller than both middle terms,
and at most n-2. The four counts decrease together until the fourth
reaches one. On the next tick the fourth resets while the other
three still decrement. This proves the claim at t=h(a+b).

For example, even a sum of two shorter divisor-period sequences that
reproduces only the first lap is impossible for p>=6n. The two
periods can be taken to be p divided by distinct primes (or use
primitivity if a single proper divisor suffices). Their sum is at
most 5p/6, so the witness stays within that lap.

Let a=p/q and b=p/r for any prime divisors q,r of p, allowing equality.
A term of order k in the Fourier expansion is killed by (1) if k
divides a or b. At least one order survives, so it contains the full
powers of both q and r. Here surviving means its coefficient and the
two difference multipliers are nonzero. Rationality of h gives every
primitive frequency of that order by cyclotomic irreducibility. The
positive mean separately gives order one. For n=1 only the mean is
needed.

## Exact minimum for the pair condition

Write w_i=phi(q_i^a_i) for the full prime powers of p. Discard a weight
one if there are other weights, as its factor 2 can be attached to
every odd order at no cost. Sort the rest increasingly. Define

    B(p) = sum w_i                                  for 0 or 1 weights
         = sum_{i<j} w_i w_j - correction           otherwise,

where the correction is four if there are at least three remaining
weights and the first two are both two, and zero otherwise.

Then **d >= 1+B(p)**. The cyclic Hankel matrix has rank the total number
of frequencies, since Fourier transformation diagonalizes the matrix
after reversing the column order. Its rank is unchanged on extending
the rational coefficient field. Any linear realization factors the
matrix through d coordinates.

To compute the minimum number of nonconstant frequencies subject
only to the pair and singleton conditions, each order covers a set of
full prime powers and costs at least the product of their weights.
For at least two weights, assign a charge w_i w_j to each pair,
except that in the correction case the pair of twos gets charge zero.
Every set costs at least the charges of its internal pairs.

* For three weights with at most one two this is
  1/a+1/b+1/c<=1 since a>=2 and b,c>=4. For 2,2,c the charge
  is exactly 4c.
* To append a weight w>=4 to a group of size at least three, its
  previous charge C is at least twice the sum of the previous
  weights. This follows by summing incident pair products at each
  vertex, including for 2,2,c with the edge of charge zero.
  Thus w C >= C + w sum(previous weights).
* For pairs and smaller sets the inequality is immediate.

Summing gives the lower bound. Conversely use all individual pairs
as the orders, replacing the three pairs on 2,2,c by their triple in
the correction case. This attains B. It proves sharpness for the
covering condition alone. Actual head ranks can be higher.

To get the asymptotic consequence, omit the largest remaining weight
W and call the sum of the rest S. Then

    S² <= W S + 2 sum_{i<j, both remaining after omission} w_i w_j
       <= 2(B+4).

Each prime power is at most twice its weight and W<=B whenever W
exists. The omitted prime power and possible free 2 contribute only
O(log(d+1)) to log p. Of the rest, the powers up to L have product
dividing lcm(1,...,L)<=8^L by the [elementary lcm
estimate](linear-orbit-obstruction.md#4-binary-linear-dynamics-with-an-unrestricted-state-decoder).
There are at most 2S/L larger ones, each at most 2d. Take
L=ceil(d^(1/4) sqrt(log(d+1))) to obtain the stated estimate.

## Fixed-length base-b readouts

For b>=2 let Q be the largest divisor of p coprime to b. Exact linear
matrix products reading the digits of t and outputting h(t) need
width **1+B(Q)** at one cut, even with arbitrary position-dependent
matrices. This extends the [prime odd-part
result](binary-time-obstruction.md#3-a-prime-odd-part-also-obstructs-linear-head-readouts).

Let M be the least positive power of b at least p, and U the least
positive power at least Q. Form the Q by p matrix

    h(M(U+i)+j),      0<=i<Q, 0<=j<p.

All queries are O_b(p²), with equal prefix length, equal suffix
length and legal leading digits. The digit cut factors this matrix
through the width. Reading in reverse order gives the transpose.
Fourier transformation in j leaves one nonzero scaled column
((z^M)^i)_i for each active frequency z. By Vandermonde independence
the rank is the smaller of Q and the number of distinct z^M.

An active order k produces all primitive roots of order k/gcd(k,M)
after taking powers. This follows by lifting units modulo a divisor
to units modulo k, using the Chinese remainder theorem. Full prime
powers in Q are unaffected. The collapsed orders therefore cover
every pair and singleton for Q and the mean remains. Also 1+B(Q)<=Q
by taking all Q frequencies. This proof works even when p/Q does
not divide M.

| Width | p | Earlier individual bound | Pair bound | Binary digit bound |
| --- | ---: | ---: | ---: | ---: |
| 26 | 4692 | 43 | 505 | 429 |
| 28 | 7520 | 67 | 985 | 185 |
| 31 | 115318 | 8243 | 49417 | 49417 |
| 37 | 386156 | 5101 | 101637 | 91441 |

[Code](head_spectrum.py) uses trial division of an already supplied
period for diagnostics. Run `python -m unittest test_head_spectrum`
to compare with an independent all-divisor cover optimization through
2000, test every shift pair through width 15 and compare with exact
canonical spectral supports through width 30.
