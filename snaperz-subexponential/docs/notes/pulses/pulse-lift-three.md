# All three-particle cycles are arithmetic rotations

For three particles in the [corner family](pulse-lift.md) G(k,s),
write

    M=k+1,       h=s-1,       g=gcd(M,2s-1).

There are exactly g cycles. The packed period is

    M(3M-1)/2           if g=1,
    M(3M+g+2)/(2g)      otherwise.

The number of packed visits to the maximal final position 2k is
M for g=1 or 3, and zero otherwise. For example, k=4 gives packed
periods 35,35,11,35,35 as s goes from 1 to 5. At every even k>=4
the central choice s=k/2+1 has period 2k+3 and never reaches 2k.
These formulas have bit cost polynomial in log(k+1).

## 1. Return to a section of size k+1

In the original corner coordinates use the states (0,0,a) for
0<=a<=k. Put

    z=(a-h) mod M,       d=(h-z) mod M.

The next section point has

    a' = k-d = a-(2s-1) mod M,        clock = 1+2z+d.           (1)

Here and below modular representatives are in [0,k].

To verify (1), first give a direct rank form of the corner
equation. For an input rank at x=w_j(t) write

    A=w_(j-1)(t+1),      H=k+w_(j-1)(t+s).

Then A<=x and A<=H as positions decrease by at most one per tick
and h<=k. These inequalities follow from the preceding-rank
and right-site tests respectively. If A<x<=H the bit at x-1
rises, putting the new position at x-1. If x>H the guard prevents
this and the position stays x. If A=x the fall at x and successive
sites continues to min(H,w_(j+1)(t)), using the external upper
boundary for the last rank. Hence for a row (0,x_t,y_t),

    x_(t+1) = x_t-1 if x_t>0, else min(k,y_t),
    y_(t+1) = k+x_(t+s)                       if y_t=x_(t+1),
              y_t - [y_t<=k+x_(t+s)]         otherwise.          (2)

The forward references have the unique interpretation from the
corner equation. We construct a whole history satisfying them.

Starting at the section at time zero, take rows at times t=1+j
for j=0,...,2z+d as follows.

    x_(1+j) = (a-j) mod M,
    y_(1+j) = k+z-max(0,j-z).

The final row is (0,0,k-d). Repeat the construction with its
new a. Since (1) is a rotation these rows extend cyclically.
They obey the x update. While y>=k this is just a countdown
modulo M. When y<k the countdown runs from d to zero without
an earlier reset. Also 2z+d>=h since z+d>=h, so x_s=z,
verifying the first jump of y.

For j<z the future x at the guard is z-j-1, with no section
crossing because j+1+h<=2z+d. This blocks a decrease. For
z<=j<2z a decrease needs

    x_(1+j+s) >= 2z-j.

If this future index is still within the displayed rows, the left
side is (z-j-1) mod M, which suffices since z<=k. Otherwise the
next row after the section starts at k-d and x can decrease by
at most one per tick. The resulting lower bound is
k-h+2z-j, again sufficient. For the last d decreases y<=k,
so the guard always permits them. The updated x stays strictly
below the old y during all decreases. Before them y>k whenever
z>0. These observations check (2) and exclude an intermediate
section point. The sole visit pattern at 2k occurs for z=k and
then lasts M ticks.

## 2. Completeness and all periods

The rotation has g orbits, each of size q=M/g. Sum the clocks
over the section. Both z and d permute [0,k], so their total is

    M + 3Mk/2 = M(3M-1)/2,

equal to the number of triples 0<=x<=k, x<=y<=2k.
The first-return segments on these orbits are disjoint by
permutation and first return, proving completeness.

In the class a=r modulo g, 0<=r<g, put b=(r-h) mod g.
The z values run through that residue b, and d=k-a' runs
through residue g-1-r. Summing (1) gives

    P_r = q ((3M-g)/2 + 2b-r).

It is integral because g is odd and q=M/g. This class has M
terminal visits exactly when r=h-1 modulo g, the criterion for
z=k. At the packed class r=0, b=0 if g=1 and b=(g+1)/2
otherwise. The terminal criterion becomes g dividing three.

The [code](../../../pulse_lift_oriented.py) evaluates every section clock
and orbit formula. Run `python -m unittest pulse_lift_oriented_tests`
for direct comparisons with corner histories at k<=9 and an
arithmetic case k=10^120.
