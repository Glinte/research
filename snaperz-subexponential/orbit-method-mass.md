# A fixed-width dichotomy for the ordinary root period

Write $P_w(M)$ for the primitive period of $(M,0^{w-1})$ in width
$w\ge2$ under the ordinary sweep A. Assume $M\ge w$. For every fixed
w, one of the following holds.

* $P_w(M)=aM+b$ for all sufficiently large M, with integer a,b.
* $P_w(M)/M$ tends to infinity.

There is an exact criterion using an orbit on positive compositions with
$k=w-1$ parts and first part one. A finite orbit gives the affine formula,
its valid mass threshold and a full-state algorithm for arbitrary times
in this range. Width 12 is the first infinite orbit. At widths 12 and 20
the second case has the stronger lower bound $\Omega(M^2)$ at **every**
sufficiently large mass.

The constants can be costly to find as w grows. The construction gives
no subexponential bound on the diagonal $M=w$.

## Two involutions

Use the [stopped marker](orbit-method-scattering.md) on a composition q.
Let $d_1,\ldots,d_k$ be its one-based drop times, $u(q)=d_1-1$,
$s(q)=d_k$ and $m(q)=\sum q_i$. Recall the involution

    J q = (1, d_k-d_(k-1), ..., d_2-d_1).

It has mass $s(q)-u(q)$. The second involution L uses [particle
retiming D](family-reversal.md) on width w. Define

    Y_M(q) = q || (M-m(q)),                M > m(q)
    (L q) || 1 = A^k D(q || 1).

To check L, let B denote injection, $Bz=A(z+e_0)$. For any positive
word x of length $k+1$, the head of Dx is $k+x_{k+1}$ using one-based
indexing. The rest does not depend on $x_{k+1}$. Indeed the creation
rule $D(a,z)=B^a(0,Dz)$ gives, for $a>0$ and $Dz=(h,v)$,

    D(a,z) = (h+1) || B^(a-1)(0,A v).                       (1)

The first injection pulls h onto a singleton and sweeps v. Every later
injection leaves the positive head unchanged and injects into the tail.
This proves the claim inductively from length one.

The first k sweeps of Dx now reduce its head to $x_{k+1}$ and apply
k injections to the length-k tail. This tail becomes positive by
[injection saturation](binary-mass-retiming.md). Since $A^k D$ is
an involution, its last coordinate on a positive x must be $x_1$.
This proves L well-defined, mass-preserving and involutive. Every
additional unit in the last pile of $Y_M(q)$ gives one extra initial
head unit in $D Y_M(q)$. Once the tail is positive, each additional
sweep passes this unit to the end. Consequently

    A^(M-m(q)+k-1) D Y_M(q) = Y_M(L q).                     (2)

The head stays strictly above one until this final endpoint.

## Lifting a composition step

Let $Q=LJ$. For each q and $M>\max(m(q),m(Jq))$ the ordinary orbit
contains the following passage with exact sweep counts. This mass
condition is necessary for the two indicated positive completions
to exist.

    Y_M(q)  -- s(q) -->  D Y_M(J q)  -- M-m(J q)+k-1 -->  Y_M(Q q).

Its duration is $M+k-1+u(q)$. The second arrow is (2). For the first,
mark the final pile and track it through the ordinary sweeps. Write the
current state as prefix, marked pile b, tail z. As long as b stays
positive, the prefix follows the stopped marker. The effective last
prefix value r after its internal sweep has three cases.

* At $r=1$ the marker moves one place left and gains one unit.
  Its new tail is $(0,A z)$.
* At $r\ge2$ the marker receives one unit, then injects into z if
  nonempty. The tail becomes Bz.
* At $r=0$ it receives nothing. If z is nonempty and $b\ge2$,
  it injects into z and loses one unit. An empty tail costs nothing.

Exactly $s(q)-m(q)$ steps have $r=0$, since every other step loses
one unit of prefix mass. Before the first drop the tail is empty,
so zero steps do not cost anything. Write c for their number before
that drop. The other $u(q)-c$ preceding steps each **increase** b.
At the drop itself b increases by one. Even subtracting all the
remaining zero steps, the resulting lower bound is

    M-m(q) + u(q)-c + 1 - (s(q)-m(q)-c) = M-m(Jq)+1.

This is at least two. The marked pile therefore remains large enough
to inject on every later zero step.

At the first drop the tail is (0). Between drops $d_i,d_{i+1}$ it
gets $d_{i+1}-d_i-1$ injections. At the next drop it becomes $(0,A z)$.
This is exactly the recurrence in (1), applied from the last part of
$Jq$ through its first part one. In detail the bottom of the recursion
is the single pile $M-m(Jq)$ with empty tail. Prepending a part a
creates the tail $(0,A z)$ followed by $a-1$ injections. At the end,
the head is determined by mass conservation. This proves the first
arrow directly.

The special state $Y_M(1^k)$ cannot occur **strictly inside** this
passage. After the first drop the marked pile is before the final
site and above one. The second arrow has head above one before its
end. Before the first drop a positive prefix after a sweep would
require every effective value in the prefix to be at least two.
A pull would leave a zero in the next position or drop the marker,
and an effective zero would stay zero. So the preceding prefix would
also have been positive with head above one. Tracing back to q
contradicts its first part. This exclusion concerns the specific
state $Y_M(1^k)$ and need not exclude all other positive prefixes.

## Returning to the packed root

Starting at the packed root, $M-1$ sweeps yield $Y_M(1^k)$ by injection
saturation. These two states have the same primitive period.

Iterate Q starting at $q_0=1^k$. If it returns after exactly a steps,
the lifted passages give a closed lap for all $M\ge1+\max_{i<a}m(q_i)$,
since $m(Jq_i)=m(q_{i+1})$.
The exclusion above and the distinct composition endpoints prove that
its primitive period is

    a M + sum_(i<a) (k-1 + u(q_i)).

If it never returns, then for every r the first r passages eventually
lift for all M beyond a fixed threshold depending on r. They have
total duration at least rM and avoid the special state after departing.
This proves the dichotomy.

[The evaluator](orbit_method_mass.py) finds the finite cases below by
searching at most fourteen steps. Each stopped scan is charged in full,
as is every retiming. At fixed w after a finite lap has been found,
reading an arbitrary phase requires only the finite scan up to one
stopped time, or a head decrement and a bounded injection power.
This includes the ordinary midpoint when the period is even. The
evaluation cost is polynomial in the bit lengths of time and mass
with width-dependent constants.

| w | slope | intercept | valid from M |
|--:|--:|--:|--:|
| 2 | 1 | 0 | 2 |
| 3 | 1 | 2 | 3 |
| 4 | 1 | 2 | 4 |
| 5 | 1 | 8 | 5 |
| 6 | 2 | 12 | 10 |
| 7 | 2 | 14 | 9 |
| 8 | 2 | 14 | 10 |
| 9 | 1 | 22 | 9 |
| 10 | 2 | 30 | 24 |
| 11 | 4 | 62 | 23 |
| 13 | 14 | 224 | 23 |
| 14 | 5 | 140 | 42 |
| 17 | 1 | 450 | 17 |
| 18 | 2 | 466 | 452 |
| 19 | 4 | 906 | 451 |

On the diagonal $M=w$ there is room only for $1^k$ on both ends.
Thus this positive-completion argument alone applies exactly at the
six widths one above the [kernel widths](unimodal-return-kernels.md).

## Certificates of escape

The following tables suppress the common $1^{w-4}$ prefix. In each
table x is an arbitrary nonnegative integer. The last row returns
to the first variable row with a fixed positive increment in x.

| w=12, q | Jq | Qq | s | u |
|---|---|---|---:|---:|
| 1,1,1 | 13,1,1 | 3,1,11 | 23 | 0 |
| 3,1,11+x | 17+x,15,9 | 11,23+x,7 | 55+x | 6 |
| 11,23+x,7 | 35+x,9,9 | 5,41+x,7 | 73+x | 12 |
| 5,41+x,7 | 47+x,9,15 | 11,1,59+x | 85+x | 6 |
| 11,1,59+x | 73+x,15,1 | 3,1,85+x | 111+x | 14 |

| w=20, q | Jq | Qq | s | u |
|---|---|---|---:|---:|
| 1,1,1 | 433,1,1 | 405,29,1 | 451 | 0 |
| 405,29,1 | 29,1,1 | 1,25,5 | 451 | 404 |
| 1,25,5 | 403,5,25 | 427,1,5 | 451 | 2 |
| 427,1,5 | 435,1,37 | 9,433,31 | 919 | 430 |
| 9,433+x,31 | 443+x,1,455 | 427,441+x,31 | 925+x | 10 |
| 427,441+x,31 | 869+x,1,37 | 9,867+x,31 | 1351+x | 428 |

The [finite verifier](orbit_method_mass_drift.py) checks these identities
using pairs $(c,r)$ for $c+rx$. Each gate comparison must hold for every
$x\ge0$, otherwise verification fails. Once the marker prefix is positive
with the variable in the first part, x more sweeps simply remove x
from that part, by unit transfer along the whole prefix. This happens
at sweep 31 in the first table and 467 in the second, before the clock
has acquired any x term. The remaining marker scan is constant. The
retiming computation verifies every use of injection saturation and
every ordinary gate in L. Hence the certificates cover all x.

At width 12 each full four-step block adds 74 to x and costs $4M+78$.
At width 20 the corresponding figures are 434 and $2M+474$. This gives

    P_12(M) > M+10   + (1+floor((M-98)/74))   (4M+78),     M>=98
    P_20(M) > 4M+908 + (1+floor((M-924)/434)) (2M+474),    M>=924.

Both bounds are uniform over residue classes. The independent
[four-coordinate counter](peak-gap-four-count.md) computes the exact
period at these widths. The bounds here come from an initial segment
and make no assertion about the remaining lap.

Run `python3 -m unittest test_orbit_method_mass test_orbit_method_mass_drift`.
The tests check the passage formula on first-part-one compositions
through mass nine, compare sampled phases of the finite laps against
ordinary sweeps and check the escape bounds against the independent
counter, including a 41-digit mass.
