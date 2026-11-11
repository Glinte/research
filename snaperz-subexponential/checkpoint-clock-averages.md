# Checkpoint clock averages: exact defects and a minimum-mean obstruction

The user's invariant suggestions single out predictable changes and
orbit averages. For the leading-one return F=EP there are now explicit
nonnegative defects giving, on every cycle at lower width n>=2,

    5/2 <= mean(x_0+1) <= (n+7)/3.                             (1)

Both inequalities follow from static formulas and telescoping potentials.
Equality in the upper bound is completely classified: exactly 125 states
over widths 5 through 17, organized by rotation of three integers in
{0,1,2,3,4}. No cycle attains that upper bound at width eighteen or above.

Equality in the lower bound has a different character. At every width
n>=7 a simple invariant family has mean exactly 5/2 while carrying
**unrestricted ordinary tail dynamics**. At every n>=13, two explicit
states have the same entire clock stream (2,3) repeated but return-map
periods six and eight. Thus all normalized clock moments, and even the
whole infinite clock stream, fail to determine the period on this
minimum-mean family.

The obstruction concerns general inputs to F. Their physical lifts
1||x have a shielded prefix and are outside the physical canonical
orbit and erodible domain. It does not settle
the original canonical counting problem. The new ingredient relative
to the earlier [head-observation obstruction](head-observation-obstruction.md)
is that the hidden dynamics survives **at the globally minimum possible
clock mean**, not merely at some conveniently constant observation.

## 1. Specify the map and two elementary identities

Here F is the first return defined by

    A_(n+1)^(a+1)(1 || x) = 1 || F(x),    a=x_0.              (2)

Its physical duration is c(x)=a+1. This F is neither the ordinary A_n
nor the separate sixteen-zero map F_(31,435).

Let z(x) be the index of the first zero, using an implicit zero after
the word when x=1^n. Let b(x)=(F x)_0. Then

    z(F x)=a,
    b(x)= 1             if x_1=0,
          x_2+2         if x_1=1,
          x_1           if x_1>=2.                           (3)

Use x_2=0 at width two. The first identity is the established checkpoint
degree/first-zero exchange, and admits a direct proof from F=EP.
After the tail sweep P, E removes the head a and injects one unit at
the front a times. After k injections the first k cells are positive,
and cell k is zero when k<n. On the next injection, each positive cell
receives and passes one unit without changing. The first zero becomes
one, absorbs the following cell, and leaves the next zero. This proves
the first-zero assertion by induction. For a=n, the final mass and
positivity force the all-one state.

The first injection fixes E's head at one plus its input second cell;
later injections leave it unchanged. The preceding tail gate gives
exactly the three cases for b in (3).

## 2. Two nonnegative static defects

Define

    ell(x) = a+b-3,
    d(x)   = n+4-z-a-b.                                      (4)

For ell>=0, if a>=2 then b>=1. If a=1, Catalan validity gives x_1>=1,
and (3) gives b>=2. Thus a+b>=3 in both cases.

For d>=0, separate the cases in (3):

* If x_1=0, z=b=1 and a+z+b=a+2<=n+2.
* If x_1>=2, the z positive cells contain at least a+x_1+z-2 units.
  Since b=x_1, a+z+b<=n+2.
* If x_1=1 and x_2=0, z=b=2 and n>=a+1, so a+z+b<=n+3.
* If x_1=1 and x_2>=1, then z>=3 and
  n>=a+1+x_2+(z-3)=a+x_2+z-2. Since b=x_2+2,
  a+z+b<=n+4.

Only the last case can have d=0. Equality requires every remaining
positive cell before the first zero to be one, and all cells after it
to be zero. Thus the zero set is exactly

    T(a,b,c)=(a,1,b,1^c,0^(a+b-2)),
    a,b>=1, c>=0, n=a+b+c+1.                                (5)

The b in (5) is a template parameter, not the function b(x) in (3).
For clarity, below we use the full T notation whenever parameters are
being rotated. In the last case above, d is precisely the excess mass
above those mandatory ones, plus all mass after the first zero.

## 3. Exact potential identities and cycle totals

Put V(x)=a-z. Equation (3) gives V(Fx)=b-a, hence

    3c(x) = n+7-d(x)+V(x)-V(Fx),
    2c(x) = 5+ell(x)+a-(Fx)_0.                              (6)

These are integer identities at every state. The potentials telescope
on any closed F cycle C. Writing r=|C| and p=sum_(x in C)c(x),

    3p=(n+7)r-sum_C d,
    2p=5r+sum_C ell.                                        (7)

Nonnegativity proves (1). Width one has its separate one-state return
with duration two, so the lower bound in (1) deliberately excludes it.

For the canonical return cycle, p is the ordinary canonical period at
physical width n+1. Formula (7) supplies bounds and an alternative
aggregate expression; it does not supply r or either defect sum.

## 4. Classify every cycle attaining the upper bound

Such a cycle must have d=0 at every state. Every state therefore has
form (5). Since its successor has first zero at index a and must also
have zero defect, necessarily a>=3.

For a>=3, direct evaluation of the first three injections gives

    F(T(a,b,c))[:3] = (b+2, 1, 1+min(c,4)).                  (8)

This is a uniform local calculation. The first three positive outputs
are fixed after three injections. Together with the initial tail sweep,
they depend only on the first seven input coordinates. The cases
c=0,1,2,3 give third output 1,2,3,4, while every c>=4 has the same
relevant prefix and gives five. The variable b>=1 is absorbed into the
first output and cannot affect the other two. The shorter widths five
and six are the four direct base cases of the same calculation.

The first-zero identity in (3) and total mass now give

    d(F(T(a,b,c))) = max(c-4,0).                            (9)

When c<=4, the first a positive cells already require the entire mass
n: their first three values in (8), followed by a-3 ones, sum to n.
Consequently all remaining coordinates vanish, proving the full formula

    F(T(a,b,c)) = T(b+2,c+1,a-3),       a>=3, c<=4.          (10)

An all-zero-defect cycle must obey c<=4 at every phase. Applying (10)
twice then forces a<=7 and b<=5 as well. Conversely these three bounds
are preserved by (10). Setting

    (u,v,w)=(a-3,b-1,c) in {0,...,4}^3

turns F into (u,v,w)->(v,w,u), and n=5+u+v+w. Therefore the number of
upper-equality states at width n is the coefficient of t^(n-5) in
(1+t+...+t^4)^3. For widths 5,...,17 the counts are

    1, 3, 6, 10, 15, 18, 19, 18, 15, 10, 6, 3, 1.

There are five fixed states and forty cycles of length three, with 125
states in total. These are not canonical F cycles: none contains R_n.
This finite support is an all-width theorem, not a small-n pattern
extrapolated past its valid range.

## 5. Minimum mean still contains arbitrary tail dynamics

Use the two seven-cell prefixes

    U=(1,2,0,3,0,1,0),    W=(2,0,3,1,0,1,0).

The physical eight-cell state 1||U has this primitive 5-cycle:

    (1,1,2,0,3,0,1,0)
    (2,0,1,4,0,0,1,0)
    (1,2,0,3,1,0,1,0)
    (3,0,0,2,1,2,0,0)
    (2,1,0,1,1,2,1,0).

Every state ends in zero, and the leading-one visits are phases zero
and two. For any Catalan tail y, the boundary gate remains inactive,
so the actual first returns are

    F(U||y)=W||A^2 y,       clock 2,
    F(W||y)=U||A^3 y,       clock 3.                         (11)

Thus F^2(U||y)=U||A^5 y. This proves minimum mean 5/2 on an invariant
family with 2 C_(n-7) states at every n>=7, including an empty tail at
n=7. All its normalized clock moments are known: the average of any
function h(c) is (h(2)+h(3))/2.

If y has primitive ordinary period q, the full return period and physical
period are nevertheless

    return steps = 2q/gcd(q,5),
    physical sweeps = lcm(q,5).                            (12)

The two distinct prefixes force an even number of return steps, and
the tail then returns exactly when q divides the elapsed 5j sweeps.
This proves minimality, not merely a possible return time.

At each tail width m>=6, the existing
[shielded-cycle constructor](modular-invariant-obstruction.md#2-coprime-cycles-at-every-length-at-least-four)
supplies periods three and four. In (12) these give return periods six
and eight, and physical periods fifteen and twenty, at the same width
n=m+7. Their clock streams from U are identical for all future time.
Taking arbitrary repeated 3-cycle tails versus a canonical root tail
also gives an unbounded period ratio along suitable growing widths,
using the established p_m>=2m-2; no exponential-growth assumption is
needed.

Hence a decoder receiving only width and any collection of normalized
clock averages cannot determine the full period, even if promised the
globally minimum mean. The whole infinite clock word does not fix it
either. A complete-lap word with its number of repetitions supplied
would contain the missing period information and is a different input.

This is a specialized strengthening of the earlier observation-interface
obstruction, not a new canonical hardness theorem. The permanent
eight-cell prefix excludes physical erodibility and canonical-root
membership. Do not transfer that claim to the reduced coordinates:
U and W themselves are erodible seven-cell words, whereas 1||U and
1||W are shielded eight-cell words.

## 6. Consequence for the active counting objective

The clock balance is exact, but the canonical defect sum is not a sparse
correction in the completed checks:

| Physical width | F visits r | Physical period p | sum d | States with d=0 |
|---:|---:|---:|---:|---:|
| 18 | 112 | 468 | 1,284 | 2 |
| 32 | 1,568 | 6,590 | 39,814 | 2 |
| 50 | 104,832 | 439,822 | 4,551,126 | 2 |

Those counts came from full traversals and are explicitly charged.
Nothing here computes the unknown aggregates in (7) faster. The upper
equality family is finite and contains no canonical return cycle; the
infinite lower equality family retains hidden dynamics. Thus these
particular homomesies do not replace the missing counting construction.

The useful requirement for a future average or cocycle is stronger:
its canonical aggregate must be derivable without a full orbit, and
its combination with other retained data must determine the requested
count. Known averages on a large invariant family are insufficient by
(11)--(12). The main k=o(n) countable-membership target and the original
subexponential objective remain open.

## 7. Verification

```sh
python -m unittest test_checkpoint_clock_average
python checkpoint_clock_average_audit.py results/checkpoint-clock-average.json
```

Eight tests compare static identities to literal physical first returns,
check complete small cycles and the entire extremal classification,
verify large-parameter template controls, and independently replay the
all-tail identities and different-period clock aliases. The audit
enumerates all C_n for 2<=n<=12, checks all 125 upper-extremal states,
and independently compares the three canonical profiles with complete
physical root laps. Its source hashes, table construction work, clocks,
caps, and short certificates are saved in
[the result artifact](results/checkpoint-clock-average.json).

The full-domain audit checks 290,510 states and spends 10,670,332 local
gates constructing their F tables. The canonical return profiles cost
21,210,038 gates, and the independent physical comparisons add 446,880
sweeps and 21,763,524 gates. These are diagnostic costs, not a speedup.
The artifact also saves twelve short different-period controls and
eight direct source hashes.
