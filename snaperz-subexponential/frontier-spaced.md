# Polynomial counting with superpolynomial periods near mass equal to width

The [spaced carrier counter](frontier_spaced.py) gives a family of
ordinary Snaperz states of unbounded width n with the following
properties simultaneously.

* Every prefix has at least as much mass as its length.
* The mass M is n + O(n/sqrt(log n)).
* The primitive period is at least exp(Omega(sqrt(n log n))).
* A deterministic algorithm constructs the states and counts the
  primitive period and terminal-one visits in polynomial bit cost in n.

The mass excess is positive. These states differ from the packed
canonical root. The result gives an exact fast count on long cycles
at density tending to one and leaves the canonical question open.

## 1. An active entry followed by k ones

Use q>=2 boxes v_0,...,v_(q-1), a carrier bit c, and any integer k>=2.
Write delta=k+2, h=3k+2. In [triangular coordinates](frontier-rotation.md)
take the code

    (4+delta v_0, 1^k, ..., 4+delta v_(q-2), 1^k,
     0, e, f),      e=2+delta v_(q-1),    f=k+delta c.

Let C=sum(v)+c. The physical state is (1,) followed by the decoded
tail. It has

    n = (q-1)(k+1)+4,      M = q(k+4)+delta C.                  (1)

The code satisfies every prefix bound because all entries are positive
apart from a single zero following an entry at least four. The tail
after its first entry also satisfies every prefix bound when q>=3.
For q=2 it may have a deficit of one at the zero, covered by the
initial surplus. Indeed the inverse gate preserves any common shifted
prefix bound, since it is the inverse of a permutation of this finite
bounded set on a mass shell. The same holds for the nested inverse
sweeps in K, as each is made of such gates on the original positions.
Consequently the physical state satisfies the prefix bounds as well.

The block from one active entry to the next consists of k+1 head-one
returns. Its first step pops x=2+delta v_0 and shifts e+2 into the
active part of the list. The last two code entries become G_2 R(x,(f))
by the collision rules in the rotation proof. Each of the k ones then
rotates through the prefix, applying G_3 to the last two entries.
Thus the combined output is G_h R(x,(f))=(b,g), where

    g = (h-f) mod (x+f),        b = x+f-g.

Here f>0 and K is the identity on the pair. For c=0 the denominator
is delta(v_0+1), while h-f=2delta-2. The output bit is one precisely
when v_0>0. For c=1 we have h-f=k and the bit becomes zero. In both
cases b=2+delta(v_0+c-c') and g=k+delta c'. This is one
[cyclic carrier tick](frontier-carrier.md). Each intermediate section
phase has a one at the front of the code, proving that the primitive
carrier period gives the primitive block period.

Let the carrier period be P, the number of idle ticks N, and the number
of pickups U=(P-N)/2. The clock of one block is delta(3+v_0).
By the box moment identity in the [ordinary carrier
application](frontier-boxes.md), the primitive sweep period is

    delta (3P + (PC-U)/q).                                      (2)

## 2. Terminal-one counts

The shortening of the terminal observation in Section 3 of the
[ordinary carrier proof](frontier-boxes.md) uses positive code entries
before the fixed zero. It still applies when these entries include
ones. In that proof the j=0 contribution is t(I(e,f)), with t
testing a terminal one. Move this contribution cyclically to the
preceding step, so the pair is the output of that step.

For an inactive one, the other contributions are t(e,f) and
t(A(e,f)). Its output pair is A³(e,f), so the moved contribution
is t(A²(e,f)). For the active step, f>=2 and x>=2. Its contributions
apart from the moved term total one. Its output pair is A²(f,x),
so the moved term is t(A(f,x)). Combining all k+1 steps, the
contribution to the lap sum is therefore

    1 + sum_(j=1..h-1) t(A^j(f,x))
      = 1 + floor((x+h-2)/(x+f)).

The second entry is x+j modulo x+f, and x>=2. For a pickup or drop
the quotient's floor is one. At an idle tick it is two. Thus the exact
terminal-one count is 2P+N. Equations (1) and (2) and the polynomial
carrier algorithm suffice even for binary-sized box occupancies.

## 3. Long periods from distinct pair sums

Take integers r>=2 and q>=2r+1. Start the carrier empty with boxes

    (0, 1,0, 2,0, ..., r,0, 0,...,0).

The first tick is idle. The idle word has a removable sequence of
adjacent pairs (j,0), j=r,r-1,...,1. Normalization subtracts nothing.
In the notation of the carrier proof each layer has a single mark
and modulus

    p_j = 1 + j(q-2r+j-1),        1<=j<=r,        p_0=1.

Indeed at the j-th lift the word has length q-1-2(r-j) and mass
j(j+1)/2. Starting at P_0=N_0=1, J_0=0, let P_j,N_j,J_j be the
lifted tick, idle and moved-mass sums after j layers. Put

    D_j = j P_(j-1) - 2 J_(j-1),
    g_j = gcd(D_j,p_j),          L_j = p_j/g_j.

The elimination proof gives

    P_j = L_j P_(j-1) + 2 D_j/g_j,
    J_j = L_j J_(j-1) + j D_j/g_j,
    N_j = L_j N_(j-1).

The crucial fact is that **g_j divides N_(j-1)**. To prove this,
write d_j=D_j/N_(j-1) and d_0=0. The formulas imply d_1=1 and

    d_(j+1)-d_j = P_j/N_j,
    d_(j+1)-2d_j+d_(j-1) = 2d_j/p_j.

Since p_j has constant second difference two, subtraction gives
the discrete Wronskian identity

    p_(j-1) d_j - p_j d_(j-1) = 1

for every j, by induction from j=1. Multiply by N_(j-1), which
clears both denominators. This proves the divisibility.

If a prime divides both p_i and p_j with i<j, it divides
(j-i)(1-ij) by eliminating q. Both factors are nonzero and of
absolute value at most r². Thus any prime larger than r² occurs
in at most one modulus and cannot be canceled by the corresponding
g_j, since N_(j-1) divides the product of the preceding moduli.
Writing large(x) for the part of x supported on primes greater
than r², we obtain

    P_r >= N_r >= product_(j=1..r) large(p_j).                  (3)

## 4. Finding a large product in polynomial time

Let 2<=k<=r, Q=r² k, and consider q uniform in [Q,2Q). The letter
Q here denotes a search bound only. For each fixed j,

    E log(p_j/large(p_j)) <= 2 log r + O(1).                   (4)

Here is a short elementary estimate. For a prime l<=r² the fraction
of q for which l^a divides p_j is at most 1/l^a+1/Q. This follows
by one congruence when l does not divide j, and divisibility is
impossible otherwise. Also p_j<=3rQ. Put X=r². The expectation is
at most

    sum_(l<=X prime) log(l)/(l-1) + pi(X) log(3rQ)/Q.

The first term is at most log X+O(1). Indeed the sum with denominator
l differs by a bounded amount, and X times that sum is bounded by
log(X!) plus theta(X)=sum_(l<=X prime) log(l), by counting factors
of X!. The elementary bound theta(X)=O(X) follows by grouping
primes in dyadic intervals (m,2m], whose product divides binom(2m,m)
for integer m. Splitting at sqrt(X) gives pi(X)=O(X/log X), so the
second term is bounded too. This proves (4).

Every q in the search interval has p_j >= j Q/2. Therefore

    sum_j log p_j >= r log(Q/2) + log(r!)
                  >= 3r log r + r log k - O(r).

Together with (3) and (4), some q has log N_r >= r log r - O(r).
The implementation simply maximizes N_r by the exact arithmetic
recursion over this polynomial-size interval. It uses no factoring
and no orbit enumeration.

Finally take k of order sqrt(log r), as in `long_example`. Then
C=r(r+1)/2, n=Theta(r² k²), and M-n=3q+k-3+delta C=O(r² k).
The period from (2) is at least N_r, proving the claimed lower bound.
Alternatively k of order log r gives M-n=O(n/log n) and a period
of at least exp(Omega(sqrt(n))).

## 5. Checks

```python
from frontier_spaced import long_example

x = long_example(30)
assert (x.width, x.mass, x.count().period.bit_length()) == (10651, 23160, 453)
```

Run `python -m unittest test_frontier_spaced test_frontier_boxes test_frontier_carrier`.
The [spaced tests](test_frontier_spaced.py) compare the coded step,
ordinary period, return count and terminal sum on small instances,
and compare the staircase recursion to general carrier elimination
for all r through twenty at three queue lengths each.
