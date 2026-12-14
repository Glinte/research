# The canonical countdown forces triples of prime powers into one frequency

Let h(t) be the first occupancy at time t from the root of width n.
Write p for its primitive period. Every **triple** of full prime powers
in p divides the order of some single nonzero Fourier coefficient of
h. In particular, if p has at most three distinct prime factors
then the primitive p-th roots occur. The proof gives a stronger
uniqueness result. A sum of any four translates of the head word
determines the four shifts modulo p, with multiplicities.

For an exact characteristic-zero linear realization of the head with
d coordinates this gives

    log p = O(d^(1/6) sqrt(log(d+1))).

Thus d log³(d+1) = o(n^6) suffices for subexponential direct simulation,
including the midpoint test. The result gives no such upper bound on
d. A counter which only outputs the period need never realize h.

## Recovering the renewal times in a sum of four shifts

Take n>=5. Split the head into countdowns from a reset to the next
one, with the first tick of a countdown included and the first tick
of the next excluded. By the [four-site kernel](unimodal-return-kernels.md)
the lengths are successive groups

    H, 2, 4, 2       with H>=5 varying between groups.

Indeed the section starts with head H and four zeros, returns after
H+8 ticks and contains the packed start. The head decreases to one
on the first H ticks. From the all-one four-site prefix at tick H-1,
the next eight heads are 2,1,4,3,2,1,2,1. These follow from the
six-tick isolated return and the two steps after the first pull,
before the pulled pile reaches the head.

Define a(t) to be the age in the current countdown, starting at one.
It equals the length of the initial positive run. A reset makes the
second site zero. Each following head push goes through the positive
run, filling the first hole and clearing the site after it if present.
By [reflection of the head](mass-shell-reflections.md#1-every-d-fixed-word-has-a-bounded-peeling-step)
and [packed reversal](family-reversal.md), a(t)=h(n-1-t).

Suppose two sums of four translates of h agree. Write D for their
signed sum of translation operators. Then Da=0 too. Indeed in Fourier
coordinates Dh=0 says the multiplier of D vanishes on the support of
h, and a real periodic word and its reversal have the same support.
Consequently D annihilates both pulse sequences

    J(t)=h(t)-h(t-1)+1,        K(t)=a(t-1)-a(t)+1.

They vanish outside reset times. At a reset J gives the new length
and K the preceding length.

Let G mark the starts of the **larger** countdowns, those of length
at least four. At such a start t, let A(t), B(t) be the current and
previous larger lengths. Set both to zero elsewhere. Exactly one
of the two lengths is four. The intervening countdown of length two
gives

    J(t)=A(t)+2G(t+2),         K(t)=2G(t)+B(t+2).

We claim DG=0. Otherwise let d=max |DG|>0. At an attaining tick t,
interchange signs if necessary so that P positive and N negative
translates have a larger start there with P-N=d. Everywhere
|DA|,|DB|<=2d. If N=0 then DA(t)>=4d. If N=1 the negative start
has value four on one side, giving DA(t) or DB(t) at least 4d.
Hence N>=2, P>=3 and d<=2.

At t-2 and t+2 respectively, DA and DB equal -2d. Both ticks
therefore have a larger start. Each needs a positive translate
there, since entirely negative starts give |DA|+|DB|>=9>4d.
No translate has two larger starts within four ticks. The three
ticks together need at least P+2 positive translates, impossible.
This proves the claim. In particular D annihilates the indicator
G(t)+G(t+2) of **all** starts.

## Recovering the intervals

Lift all eight translated lists of countdowns to the integer line.
For u<v write c(u,v) for the signed number of copies of [u,v).
Both row and column sums are zero by the start indicators.
Length-weighted row and column sums are zero by J and K. All
counts repeat under simultaneous shift by p.

Suppose some entry is nonzero. Write U,V for the nonzero rows and
columns. At each cut just **before** an integer w, at most eight
intervals with multiplicity survive cancellation, counting u<w<=v.
For one row u sum over its entries

    |c(u,v)| times the number of V points in (u,v].

The sum is at least eight. The two zero sums require at least three
distinct targets and even total absolute multiplicity at least four.
Four targets cost at least 1+2+3+4. With three targets and total
multiplicity at least six the cost is at least 4+2+3. In the remaining
case the middle target must be the average of the others and have
multiplicity two, giving at least 1+2+2+3.

Summing over a period, each cut before a V point contributes at most
eight. Thus U has at most as many points per period as V. Reversing
the line and the intervals gives the opposite inequality by counting
U points in [u,v). Equality holds throughout.

Each row therefore uses the next three V points with signed entries
s,-2s,s for s=1 or -1. Each column uses the preceding three U points
with the same form. Matching entries of magnitude two gives an
increasing bijection between U and V. Hence successive rows shift
their three targets by one place. In a shared column the middle and
outer entries have opposite signs, so s is **the same in every row**.
Now every row contributes strictly with that sign to

    sum_(u modulo p) sum_(v>u) (v-u)^2 c(u,v)

by strict convexity at the middle target. Yet the sum vanishes since
every translated list has the same sum of squared lengths per period.
Thus c vanishes. The unique length-n countdown starts at the packed
root, so the two shift multisets coincide.

For n=1 through 4 the respective words 1, 21, 32121 and 432121
have full cyclic rank by direct calculation. The same uniqueness
holds there too.

## The triple condition

Apply three differences with shifts p/q, p/r, p/s for distinct prime
divisors q,r,s of p. Expansion gives two sums of four translates.
Only one contains shift zero by reduction modulo the full prime
powers. Hence the difference is nonzero. A surviving Fourier order
contains all three full powers. Using just one or two differences
and adding identical terms on both sides covers smaller sets too.

Discard at most three prime powers of totient below four. A frequency
order covering k>=3 remaining powers costs at least the product of
their totients, since all primitive roots of that order occur by
rationality. This pays for the sum of products on all triples among
them, since binom(k,3)<=4^(k-3). Hence d bounds this triple sum on
the entire remaining list. Order the totients increasingly and let S
be their sum excluding the largest two. Then S^3<=6d. Indeed for any
sorted indices i<=j<=k in the shorter list, the triple i,j+1,k+2
has at least the corresponding product, and these triples are distinct.

Each individual prime power is at most 2d. As in the pair estimate
below, split the shorter list at L=ceil(d^(1/6) sqrt(log(d+1))).
The small powers divide lcm(1,...,L)<=8^L, and at most 2S/L powers
exceed L. Adding the bounded number of discarded terms gives the
claimed estimate.

### A numerical lower bound for any supplied period

Write w_i for the full prime powers' totients in increasing order.
Drop one weight one if there are other weights, since the free
factor two can be attached to all orders. Define T(p) to be zero
for an empty list and the product for one through three weights.
Otherwise put

    K = max(1, sum_(i=1)^4 1/w_i),
    T(p) = max(product of three largest weights,
               ceil(sum_(i<j<k) w_i w_j w_k / K)).

Then **d>=1+T(p)**. For a group of m>=3 powers covered by one
order, divide the sum of its triple products by the cost of the
group, the product of its weights. The ratio is the elementary
symmetric sum of degree m-3 in the reciprocal weights. It is at
most K for m=3,4. Adding a further weight in sorted order for
m>=4 multiplies the ratio by at most

    (sum of the first m reciprocal weights in the group)/(m-2)
    + 1/4 <= (m+2)/(4(m-2)) + 1/4 <= 1.

Indeed the ratio of successive elementary symmetric sums is at
most the sum of the variables divided by the higher degree, by
counting each product once per factor. There are at most two
weights two and all others are at least four. Thus every order
pays for its share of the triple sum divided by K. The largest
triple and the constant mode are required independently.

For four weights this is the exact minimum nonconstant cost under
the triple condition alone. Choose the cheaper of one group or
all individual triples. The bound is also exact for that condition
with fewer weights or with K=1.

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
width **at least 1+T(Q)** at one cut, even with arbitrary position-dependent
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
every triple, pair and singleton for Q and the mean remains. Also 1+T(Q)<=Q
by taking all Q frequencies. This proof works even when p/Q does
not divide M.

| Width | p | Individual bound | Pair bound | Triple bound | Binary digit bound |
| --- | ---: | ---: | ---: | ---: | ---: |
| 26 | 4692 | 43 | 505 | 1409 | 705 |
| 28 | 7520 | 67 | 985 | 2945 | 185 |
| 31 | 115318 | 8243 | 49417 | 49417 | 49417 |
| 37 | 386156 | 5101 | 101637 | 182881 | 91441 |

[Code](head_spectrum.py) uses trial division of an already supplied
period for diagnostics. Run `python -m unittest test_head_spectrum`
to compare with an independent all-divisor cover optimization through
2000, test every shift pair through width 15, every sum of four shifts
through width nine and the reset and triple-order claims through width
30 using exact canonical laps.
