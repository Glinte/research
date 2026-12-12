# A tree decomposition and a rationality classification for fixed sweep counts

Let F_n(d) count all width-n Catalan states fixed by d ordinary sweeps.
Include the empty state at width zero. For each d>=1 put
F(z)=sum F_n(d) z^n. Then

* F(z) is rational **exactly for d<=3**.
* For every d a single polynomial P(z,Y), with P(0,Y)=Y-1, defines
  F by P(z,F(z))=0. Its degree and construction cost are exp(O(d)).
* F_n(d) modulo a prime l can be computed in
  exp(O(d)) poly(l,log(n+2)) bit work. The exact count takes
  exp(O(d)) poly(n+1) bit work.

In particular the exact fixed-state count is subexponential in n
whenever the supplied duration d is o(n), with all preprocessing charged.
The [earlier general transfer](short-cycle-counting.md) gives algebraicity
from a matrix system. The [single-exponential particle
transfer](particle-contact-transfer.md) deals with the erodible set alone.
Here the single-exponential bound includes all states, with arbitrary
erasure cores. This does not distinguish an unknown canonical period,
which is at least 2n-2 for n>=2.

## 1. Factor a state at permanently empty cells

Append one zero to a Catalan input x. It remains zero and the rest
evolves as before. Cut immediately after **every** cell that remains
zero at all times. A permanent zero cannot have received a positive
value from its left during the sweep. That would make its final
occupancy positive. Its outgoing gate is therefore inert. Consecutive
pieces of this factorization evolve independently. Each piece ends in
a permanent zero with no other permanent zero. Call such a standalone
word a block. Its total mass m is allowed to differ from its width w.

Conversely, concatenating any list of blocks gives exactly those
independent systems. Each internal updated last cell is zero, so
the first following gate is idle. No checks on adjacent blocks
are needed. A trajectory of this concatenation has primitive period
the lcm of its block periods. Every block has nonnegative proper
prefix surpluses. Indeed the first descent below zero, if present,
is a zero after a Catalan word and is permanent even with arbitrary
following cells. Thus it can only occur at the last cell.

Give the block degree k=m-w+1>=0. For x||0 the sequence of degrees
is the preorder child-count word of a plane rooted tree. Its running
sum of k-1 is nonnegative until the last block and ends at -1.
Conversely, take any such tree with a block at each vertex whose
degree matches its child count. Concatenating the blocks in preorder
gives a first descent to -1 at the last position, including inside
each block by the proper prefix bound. Removing that last zero
gives a Catalan word of width the sum of the vertex masses. Its
permanent cuts recover the original blocks and hence the tree.

A degree-zero block is exactly an erodible state followed by a zero,
including the empty state. A permanent zero in a Catalan word implies
a nonempty silent balanced prefix. To see this, take the height minima
at each cut on the closed orbit. At the permanent zero the minimum
falls by one, so the preceding minimum is positive. The [contact
theorem](periodic-contact-transfer.md) excludes erodibility. Conversely
a nonempty surviving prefix ends in a permanent zero.

## 2. Why nonrationality starts at four

Restrict the block inventory to words fixed by d sweeps. By the
decomposition just proved,

    F(z) = sum_blocks z^m F(z)^k.                             (1)

The only mass-zero block is the single zero, of degree zero.
For d>=4 the [signed packets](signed-packets.md) supply a word
fixed by d sweeps with mass greater than width and a permanent
last zero. Factoring it at all permanent zeros yields at least
one block of mass m>0 and degree k>=2. Thus F has infinitely
many positive coefficients and F(z)>=z^m F(z)^2 for positive z
inside its radius of convergence R.

The integer counts are at most Catalan numbers, so 1/4<=R<=1.
The inequality bounds F(z) by z^(-m) up to R. Nonnegative coefficients
then give absolute convergence on the whole closed disk of radius R.
If F were rational in reduced form, it would have a pole somewhere
on that circle. Absolute convergence bounds its values uniformly
inside the disk, a contradiction.

For d=1,2,3 the series are respectively 1+z, 1+z+2z² and
(1-z²)/(1-z-3z^4), by the transfer below or the [original
period-three calculation](short-cycle-counting.md).
The first nonrational example is especially simple.

    F(z) = 1+z+2z² + 4 z^6 F(z)^2 / (1-z² F(z))     for d=4.  (2)

The graph has eight useful rotation classes in that case.
Its first returns to the initial vertex give the three leaf
terms in (2) and four degree-two options of mass six, each with
any number of repetitions adding mass two and degree one.

## 3. Normalize every cut by its temporal minimum

Use the [ordinary temporal-column transfer](short_cycle_count.py)
at duration d. A vertex consists of a signed flux f(t) and the
requirements it imposes on the next column, over t modulo d.
The initial vertex 0 has flux zero and no requirements. For the
incoming f and proposed occupancy column x(t), let b=x(t)+f(t).
The outgoing flux g and next-cell requirements are as follows.

| Effective b | Outgoing g(t) | Next-cell requirement |
| --- | --- | --- |
| 0 | 0 | free |
| 1 | -a for a>=0 | a |
| >=2 | 1 | free |

Require b>=0 and x(t+1)=b-g(t). Every flux has zero sum by temporal
periodicity of the prefix. Thus g(t)<=1 gives g(t)>=1-d. As in
the original transfer, occupancies are bounded by d. An effective
value at most one produces at most d, larger values never increase
the old occupancy, and some effective value at most one occurs.

A path from 0 back to 0 is exactly a d-periodic word ending in a
permanent zero, also allowing the empty path. A return to 0 means
effective zero at every time, hence the cell is permanently zero.
Conversely a final permanent zero gives precisely those outgoing
conditions. The time-zero word determines its entire history, so
there is no extra multiplicity. First returns are exactly the blocks.

For any zero-sum f let H_f be the profile with minimum zero satisfying

    H_f(t+1)=H_f(t)-f(t).

It is the [normalized surplus](periodic-contact-transfer.md). Give
the edge the integer label

    b_i = x(t) + H_f(t) - H_g(t),                            (3)

independent of t by the update. Taking a time with H_g=0 shows
b_i>=0. A time with H_f=0 shows b_i<=d. The labels sum to mass on
any path from 0 back to 0 by telescoping. For an actual word, (3)
is one plus the rise from the preceding cut minimum to the next.

**Zero labels are precisely edges into 0.** If the minimum falls
by one, take a time reaching the lower minimum. The cell is empty
and its left cut is at its own minimum. In the next sweep the updated
left cut is at least that high. The effective value must therefore
be zero, retaining the lower minimum. This repeats forever and
forces a permanent zero. Conversely a permanent zero makes the
minimum fall by one. This argument uses only the two periodic
profiles, so it applies even to a partial path.

Rotate the two vertex words in time together. The labels are
rotation invariant, and the number of outgoing edges of each label
into each rotation class is the same at each representative.
Store one representative and these multiplicities. Paths from 0
back to 0 are counted exactly by weighted paths on the quotient.
Indeed every partial path has the prescribed number of choices
for its next edge. The final vertex 0 has no phase ambiguity.
Remove vertices with no path back to 0. For example the sizes are

| d | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 |
| --- | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: | ---: |
| Vertices | 2 | 4 | 5 | 8 | 12 | 18 | 23 | 47 | 63 |
| Polynomial terms | 3 | 4 | 5 | 9 | 16 | 29 | 46 | 170 | 337 |

## 4. A single polynomial

For D quotient vertices, form T with each edge of label b contributing
its multiplicity times z^b Y^(b-1). Put

    P(z,Y) = Y det(I-T).                                    (4)

Only the column for vertex 0 can have a negative power. Multiplying
that column by Y makes (4) a polynomial, with degree in each variable
at most d D+1. At z=0 the result is Y-1 from the single all-zero
loop. Removing vertex 0 leaves a matrix whose entries vanish at z=0.
The Schur complement at 0 is therefore one minus the sum of the
weights of first returns as formal series. These returns have weights
z^m Y^(k-1) by (3). Equation (1) gives P(z,F(z))=0, and P(0,Y)=Y-1
gives uniqueness coefficient by coefficient.

For the exact count one can also do a direct path computation,
tracking height by adding b-1 at every edge. Count first hits
of -1 after n+1 edges starting at 0. The label sum and permanent
cut properties prove this is the tree count in section 1.
Alternatively use (3) and the fact that Catalan inequalities at
one time imply them throughout the lap.

## 5. Bit complexity and binary widths

The number of possible vertices before rotation is at most 5^d.
Indeed the letters 1-f(t) have sum d, are nonnegative, and
only letter one has two possible requirements. The coefficient
of u^d in (1/(1-u)+u)^d is at most 5^d by evaluating at u=1/2.
Even the [existing temporal-column search](short_cycle_count.py)
takes exp(O(d)) work per vertex. A partial candidate with s<=d
chosen temporal steps has

    sum_(t<s) (1-g(t)) = s - sum_(t<s) f(t) + x(s)-x(0) <= 3d.

There are at most binom(4d,d) such weak compositions for fixed s,
and d+1 choices of x(0). Each determines the partial occupancy
sequence, including all requirements. The direct path algorithm
uses polynomially many layers and heights in n and d, with at
most O(nd+1) bits per path count. For the determinant, compute
traces through power D with a variable marking total label.
Newton identities recover the coefficient at length j and label
sum m, contributing to z^m Y^(1+m-j) in (4). These polynomial
operations have degrees, counts and intermediate bit lengths
bounded by exp(O(d)), including exact divisions.

There is also a digit algorithm for n in binary. Write G=F-1 and
Q(z,y)=P(z,1+y). G is the diagonal of the rational series

    y Q_y(xy,y) / (Q(xy,y)/y).

The denominator is a polynomial with constant one. To verify the
claim factor Q(z,y)=(y-G(z))U(z,y) with U(0,y)=1. The displayed
series splits into y²/(y-G(xy)) and y² U_y(xy,y)/U(xy,y).
The latter has no diagonal. In the former, expand
y sum_j (G(xy)/y)^j and keep j=1.

Modulo a prime l, for a digit a let C_a keep only powers whose
two exponents are both a modulo l, then subtract a and divide
both exponents by l. For a fixed denominator B the numerator N
changes by

    N -> C_a(N B^(l-1))

because B(x,y)^l=B(x^l,y^l). Apply the base-l digits of n from
least significant to most significant. The final constant term
is the diagonal coefficient. Treat n=0 separately for F.
Each numerator degree stays at most the initial maximum of the
numerator and denominator degrees. Thus the bit cost is
exp(O(d)) poly(l,log(n+2)), including construction. For example
at d=4 the count at width 10^100+37 is six modulo seven.

Run `python -m unittest test_periodic_tree test_signed_packets`.
The [code](periodic_tree.py) checks the general counts against
the older transfer, the determinant equations through d=7, the
explicit fourth equation through width 100, modular coefficients,
and tree factorizations on all Catalan cycles through width nine.
