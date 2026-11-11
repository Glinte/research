# Small common clock periods cannot compress a long primitive lap

The [modular decision-program route](modular-pulse-filters.md) now has an
exact complete checker, but its construction needs more than familiar
small-period motifs. This note gives a representation bound for any
piecewise periodic description of a primitive state lap.

It is separate from the earlier [single-floor clock obstruction](modular-clock-obstruction.md),
which uses the canonical alternating reset heights to limit one-floor
charts even with arbitrarily large moduli. The bound here permits general
decoders of many residue clocks and constrains their common period.

## 1. The interval-period bound

Suppose a primitive lap x(0),...,x(p-1) is described using constant leaves,
ordinary time comparisons t<c, and arbitrary tests or functions of t mod m
for a finite collection of positive moduli. Let q be the number of distinct
relevant time cut points strictly between 0 and p. Let L be the least
common multiple of all the coordinate descriptions' moduli; use L=1
when there are none. Then

```
p <= (q+1)L.
```

To prove this, partition the time interval at the q cut points. On each
piece every time comparison is fixed, and every coordinate is periodic
with period L. If a piece contains more than L integer times, its first
state equals the state L steps later. A primitive lap has distinct states,
so this is impossible. Each of at most q+1 pieces has length at most L.

The sharper form uses a different L_j on each piece, taking the lcm only
of modular tests remaining after its interval comparisons are simplified.
Every piece must individually have length at most L_j. If it does not,
the first time and the time L_j later are an exact repeated-state witness.
This check costs polynomial work in the supplied program size and integer
bit lengths. It never enumerates all global pulse truth patterns.

All branches of an unresolved modular test may be retained when collecting
moduli: that can enlarge L_j but cannot invalidate the bound. The check
therefore does not need a hard reachability oracle for modular branches.

## 2. Consequence for subexponential counting proposals

If q=exp(o(n)) and log L=o(n), the bound already implies p_n=exp(o(n)).
Literal simulation would then be subexponential as well. Thus a small
piecewise description with a subexponential common clock period cannot
improve the asymptotic classification of simulation. This conclusion does
not assume an exponential lower bound for the canonical period.

In particular, suppose every modular clock is at most M=o(n). Then
L divides lcm(1,...,M), and log L=O(M). Here is an elementary bound that
does not need a prime-distribution estimate. For a power of two N,

```
lcm(1,...,N) divides binomial(N,N/2) lcm(1,...,N/2).
```

For any prime, its exponent in the lcm can increase by at most one when
the range doubles. If it increases, the new prime power lies in (N/2,N],
so the factorial valuation formula gives at least one factor of that prime
in the central binomial coefficient. Iterating and using binomial(N,N/2)
<=2^N gives log_2 lcm(1,...,N)<2N. Choose the smallest power of two N>=M,
which is less than 2M unless M=1. Hence log_2 L<4M.

For interval-only programs L=1, so at least p_n-1 cut points are needed.
The paid reference constructor is in exactly this class. Adding sharing,
many separate coordinates, arbitrary branching, or arithmetic combinations
of the periodic values does not change the argument.

This bound is distinct from the local verification parameter k. Many
different clocks may be spread among the coordinates while each gate
depends on only a few. This common-period argument alone allows large
global L and small local k. The later
[sparse-pulse mass theorem](sparse-pulse-mass-obstruction.md) shows that
the single-residue interface still has subexponential p_n when q is
subexponential and k=o(n), even with unbounded moduli. That stronger result
does not extend to all of the dense residue tests covered by this note.

The argument also covers modular interval tests, even though the current
CRT counting engine only supports single-residue pulses. It does not cover
unrestricted arithmetic dependence on the unbounded time variable, or
representations whose purported cut points themselves move with time.

## 3. Implemented filter

[modular_lap_certificates.py](modular_lap_certificates.py) implements the
per-interval repeated-state check before its full gate checks. It computes
the common clock only until it reaches the interval length; larger values
cannot yield a duplicate witness within that interval. This avoids growing
an unnecessary integer. Inactive interval branches are excluded.

The long false family consisting of a root-expansion prefix followed by
a repeated foreign three-cycle is rejected immediately: the suffix has
clock period three, so times n and n+3 represent the same state. This is
a deterministic rejection of a claimed primitive lap. With this early
filter explicitly disabled, the full local-equation checker independently
locates the incorrect transition at time n-1.

Neither bound excludes all arithmetic certificates or establishes the
growth of the true canonical period. Within the sparse-pulse interface,
a small-description existence theorem would now prove a short-period
bound directly. Denser clock predicates and other representations need
their own construction and verification arguments.
