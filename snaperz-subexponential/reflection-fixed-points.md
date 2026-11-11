# Recursive fixed points and a polynomial count of reversible cycles

The [family reversor](family-reversal.md) admits exact recursive fixed-point
construction. This gives polynomial-time counts, membership tests, ranking
and unranking without constructing any orbit. It also counts how many
F_(d,q) cycles are preserved by that reversor. The answer depends only on
the parities of d and q, although the individual cycle lengths need not.

These are aggregate counts, not the canonical period. For the width-50
canonical computation, the residual width is 34 and C_31 has
22580402265772 fixed states; the canonical family cycle has only 936
states. The constructor does not tell us which fixed endpoint belongs to
the root or the elapsed clock reaching it. Full enumeration of these
candidates has exponential growth rate 2 sqrt(2), independently of any
assumption about canonical period growth.

Implementation: [reflection_fixed_points.py](reflection_fixed_points.py).

## 1. Two reflections and a parked forest

Write D for particle retiming and H=A^-1 D. Both are involutions. Define

    f_n = |Fix(D) on C_n|,
    h_n = |Fix(H) on C_n|,        f_0=h_0=1.

For any integer s, A^s D is conjugate to D if s is even and to H if s is
odd. Explicitly, A^k D A^-k=A^(2k)D and
A^k H A^-k=A^(2k-1)D. Thus the counts depend only on s modulo two;
coordinate construction still pays for the appropriate ordinary power.

A parked forest is a nonnegative word whose every suffix has mass at
most its length. It has a unique decomposition

    z=y_0 ||0|| y_1 ||0|| ... ||0|| y_k,

with Catalan blocks y_j, possibly empty. If its mass is M, its width is
M+k. The separating zeros occur when prefix surplus reaches a new
minimum. Each A or I sweep preserves the separators and acts separately
on the blocks. The particle retiming formula gives

    A^s D(z) = A^s D(y_0) ||0|| A^(s+|y_0|)D(y_1) || ... . (1)

The phase advances by preceding **mass**, not by spatial width. Hence a
forest is fixed if and only if every block is fixed with its assigned
phase. Let g(M,k,s) count these forests; only s mod 2 affects the count.
Then

    g(M,0,s) = f_M if s even, h_M if s odd,
    g(M,k,s) = sum_(j=0)^M b(j,s) g(M-j,k-1,s+j),          (2)

where b(j,s) denotes the relevant f_j or h_j.

## 2. Two exhaustive recursive constructors

Let L add a head unit and J=A L. The proved creation identities are
D L=J D and D J=L D.

### H-fixed states: remove one head unit

Every x in C_n can be uniquely written x=Lz, where z is a parked forest
of width n, mass n-1 and exactly one separator. Moreover

    H L=A^-1 D L=L D.

Therefore x is H-fixed precisely when z is D-fixed. This gives

    h_n = g(n-1,1,0).                                    (3)

The constructor builds that forest and adds one head unit. Its inverse
removes that unit and decomposes the forest. No cycle is traversed.

### D-fixed states: peel matched creation and injection

On words with positive head, L and J commute: J preserves the head and
injects into the tail. Consequently K=LJ commutes with D on that domain,
and

    K(a,z)=(a+1,Jz).

For width at least two, the recursion D(a,z)=J^a(0,Dz) shows that a
positive word's transformed head equals one plus the transformed head
of its tail. In particular, D-fixed head one forces the second coordinate
to be zero. Such a word is not Catalan unless its width is one.

More explicitly, on C_n let ell(x) be the number of initial positive
coordinates, using ell=n for the all-one state. Then

    head(Dx)=ell(x),       ell(Dx)=head(x).

The first identity follows by recursing to the first zero, or through
the all-one word; the second follows from D^2=id. Thus D exchanges two
concrete combinatorial statistics, rather than merely preserving its
own implicitly defined fixed set.

Suppose a D-fixed Catalan word x has head a>=2. Its second coordinate is
positive. The inverse K^-1 is therefore legal and has positive head
a-1. Since K is injective and commutes with D, this inverse image is
again D-fixed. Repeat a-1 times to obtain

    (1,0,z),       |z|=n-2,       mass(z)=n-2a+1.

The identity

    D(1,0,z)=(1,0,A D z)

shows that z must be fixed by A D. It is also a parked forest: the tail
of a Catalan word is parked, inverse injection is inverse sweep followed
by deletion of a head unit, and both operations preserve its suffix
inequalities. The number of separators in z is 2a-3.

Conversely, given any such AD-fixed parked forest z, construct

    x=(a, J^(a-1)(0,z)).                                 (4)

The base (1,0,z) is D-fixed and each K preserves fixedness. The tail
stays parked during the injections: adding a head unit preserves all
proper suffix bounds, total mass never exceeds width, and A preserves
the forest. Its final mass is n-a, so x is Catalan. All operations are
invertible on these branches, proving both completeness and uniqueness.
Thus

    f_1=1,
    f_n = sum_(a=2)^floor((n+1)/2) g(n-2a+1,2a-3,1), n>=2. (5)

The right sides of (3) and (5) only use fixed-point counts of smaller
mass. They are a well-founded recursion, including empty blocks.

## 3. Polynomial counting, membership and exact ranks

Equations (2)--(5) construct all g(M,k,s) with M+k<=n in O(n^3)
integer arithmetic operations. Each integer has O(n) bits: all counted
forests inject into a Catalan domain of width at most n+1. This is a
polynomial bit bound too, including schoolbook multiplication. The
stored integer table uses O(n^3) bits.

Choose head branches in increasing order and forest first-block masses
in increasing order. For a selected mass j, the first block's rank and
the remaining forest's rank are obtained by quotient and remainder
using the suffix count in (2). Applying the relevant phase conjugacy
then produces the actual state. Inverting these operations gives its
rank, or rejects it if it is not fixed. All branch counts are exact.

This gives an exact uniform sampler by selecting a uniform integer rank,
although the implementation exposes rank/unrank rather than selecting
randomness itself. There is no orbit or complete-state lookup table.
The recursive size decreases at every nonempty block. With bounded
supplied phase, one output takes polynomial work; a coarse bound is
O(n^3) local gates and polynomial arithmetic work. A large binary phase
does not get free coordinate access: all requested powers are literal
and recorded. Counting alone needs only its parity.

## 4. An algebraic generating function

The recursions yield closed generating functions, not just a counting
table. Put F(x)=sum f_n x^n and H(x)=sum h_n x^n. Split each into its
even and odd parts F=E+O, H=G+P, and form

    T(x) = [[E,O], [P,G]].

Then g(M,k,s) is the coefficient of x^M in row s of T^(k+1) times the
all-one column. Equations (3) and (5) become

    H = 1 + x [T^2 1]_0,
    F = 1 + x [(I-x^2 T^2)^-1 1]_1.                      (6)

These equations have the unique coefficients already constructed by
the decreasing-mass recursion. Their solution has P=O and

    G=E+2xO,
    O=x(E^2+O^2),
    (E-1)(1-2xO)=2x^2 O^2.                              (7)

For a direct verification, put U=xO. Then E=1+2U^2/(1-2U) and
U(1-U)=x^2 E^2. Substitution into the first equation of (6) gives its
even and odd parts. For the second, the determinant of I-x^2 T^2
simplifies to (1-U)^2/E^2; its second row gives exactly E+O. All the
denominators have nonzero constant term. Uniqueness proves (7).

Writing t=x^2, U(t) is the unique zero-constant solution of

    t(1-2U+2U^2)^2 = U(1-U)(1-2U)^2.                    (8)

Equivalently, with the square roots taking constant term one,

    V(t) = sqrt((1-2t+sqrt(1-8t))/(2(1+t))),
    U(t) = (1-V(t))/2,
    E(x) = (V(x^2)+1/V(x^2))/2,
    O(x) = U(x^2)/x,
    F=E+O,                H=E+O+2U(x^2).                (9)

The implementation extracts coefficients from the quartic using exact
integers; it does not evaluate floating-point radicals. Maintaining the
coefficients of U^2,U^3,U^4 gives O(n^2) integer operations through width
n. In particular,

    f_n: 1,1,0,1,2,6,8,29,46,166,272,...
    h_n: 1,1,2,1,4,6,20,29,104,166,604,...

where the lists start at n=0. Odd-width counts agree; at positive even
width, h_n-f_n=2 f_(n-1).

## 5. Both family reflection sets and their cycle census

For C_d(a,z)=(a,A^d Dz), a head a leaves a forest of mass n-a and
a-1 separators. Consequently

    c_n(d)=|Fix(C_d)|=sum_(a=1)^n g(n-a,a-1,d).           (10)

The same forest constructor ranks and unranks this fixed set. Its
generating function, by parity s=d mod 2, is

    C_s(x)=[(I-xT)^-1 1]_s-1.                           (11)

Its coefficients also take O(n^2) integer operations once F and H are
known, by the equation v=1+xTv.

The other involution used by half-lap counting is equally accessible:

    W=F_(d,q) C_d = P^d A^q D P^-d.                     (12)

Indeed E P^d B=E B P^-d=D P^-d. Thus its fixed set is
P^d Fix(A^q D), with count b(n,q). The constructor covers both the
fixed-vertex and fixed-edge stopping conditions; neither supplies the
time required to reach the selected endpoint.

Let s_n(d,q) be the number of F_(d,q) cycles preserved as sets by C_d.
Then

    s_n(d,q) = (c_n(d)+b(n,q))/2.                        (13)

On a preserved cycle, write F as phase increment and C_d as t -> c-t.
Fixed phases of C_d and F C_d solve 2t=c and 2t=c+1 modulo the cycle
length. There are exactly two incidences in total: one for each when
the length is odd, or two for one and none for the other when even.
A singleton contributes two incidences at the same state. On exchanged
cycles neither involution has a fixed point. Summing proves (13).

Equivalently, the graph of the two involutions has path components and
alternating cycle components. Paths correspond to the preserved F cycles;
closed components correspond to pairs of exchanged F cycles. Counting
path components from their endpoints does not determine the length or
weight of the path containing the canonical root.

Thus (13) is a polynomial-time count of a precisely specified class of
cycles, depending only on d and q modulo two. It is not the number of
all cycles, an orbit-membership test, or a computation of the root period.

## 6. Candidate growth and the remaining clock problem

Formula (9) gives an exact radius argument. As a function of t, V is
analytic for |t|<1/8: the inner square root is analytic, its displayed
quotient is nonzero there, and the outer branch starts at one. At
t=1/8 it has a genuine square-root singularity, with V=1/sqrt(3).
Both U and E have nonzero derivatives with respect to V there, so their
radii are exactly 1/8. The coefficient-radius formula therefore gives

    limsup_(n->infinity) f_n^(1/n)=2 sqrt(2),
    limsup_(n->infinity) h_n^(1/n)=2 sqrt(2).             (14)

This is a growth-rate statement; no unproved period-growth assumption
or fitted asymptotic is used. The family fixed counts have the same
radius r=1/(2 sqrt(2)). For the upper direction, the nonnegative matrix
rT(r) has maximum row sum less than 7/8, so (11) has no new pole inside
that disk. Here E(r)=2/sqrt(3)<7/6, U= (1-1/sqrt(3))/2<1/4, and r<3/8
give that bound directly. For the lower direction, the head-one term
of (10) is b(n-1,d), already having radius r. Hence

    limsup_(n->infinity) c_n(d)^(1/n)=2 sqrt(2).          (15)

Any method that explicitly lists **all** C_d-fixed candidates therefore
cannot have exp(o(n)) worst-case work. This applies to the actual d=31
family at residual width n-16. It does not exclude implicit use of the
recursion, stronger sound membership restrictions, or a construction
that directly finds the particular canonical endpoint and its clock.

For example, the width-50 canonical half-lap endpoint has rank
9474616509235 among 22580402265772 C_31-fixed states in residual width
34. Unranking that supplied integer is inexpensive; discovering it and
the elapsed weight is not accomplished by this theorem. Even at residual
width three, (2,1,0) is fixed by C_31 and by F_(31,435), but lies outside
the root cycle {(3,0,0),(1,2,0)}. Fixedness does not certify membership.

The next construction must retain a relation to that root path and its
clock. The new recursion and algebraic cycle census are usable structural
information; expanding their exponentially many endpoint candidates is
not a productive replacement for the half-lap traversal.

## 7. Independent audit

The [saved audit](results/reflection-fixed-points.json) records nine
source hashes and keeps construction work separate from literal orbit
verification. Its checks cover:

* Every Catalan source through width ten at five signed phases: 118570
  state/phase cases, including 3878 fixed members and 114692 correctly
  rejected nonmembers. Every fixed-set rank is generated and inverted.
* 17577 arbitrary words of mass at most width through width eight,
  using independent suffix inequalities to identify forests; 27668
  parked state/phase cases and 4020 exact fixed-forest ranks.
* Complete permutations at 72 family instances through width nine:
  55336 source/parameter cases and 6251 cycles. Literal cycle labels
  agree with the preserved-cycle formula; both reflection fixed sets
  agree with their recursive generators and ranks.
* Agreement between independent forest recurrences and algebraic
  coefficients through width 200. Coefficients through width 1000 obey
  Catalan-domain bounds and all four cycle-census integrality checks.
  The width-1000 D/H counts have 447 digits, and C_d counts have 448.
* 36 supplied-rank queries at widths 64,100,200, including both endpoint
  types. Construction plus inverse ranking uses 1127748 local gates;
  independent verification is charged separately. No period is supplied
  or discovered for these queries.
* Six actual canonical half-lap endpoints, including original widths
  50 and 69, ranked and reconstructed exactly. Their original discovery
  work is retained: these are not cold canonical endpoint algorithms.

At residual width 34, the hard F_(31,435) family has exactly
14720822736828 cycles preserved by C_31. This is an aggregate theorem,
verified by the recursive/algebraic formulas, not a literal enumeration
of those cycles. At residual width 53 the corresponding count is
2760155747643202707176. Neither count gives the root cycle's length.

Eight dedicated unittest tests pass. The combined fixed-point,
family-reversal, crossing-duality and common-reversal suites pass
twenty-eight tests.
