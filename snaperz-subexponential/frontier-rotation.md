# Rotation one unit above the canonical shell

At the ordinary head-one section (1,z), assume z has positive head.
There are coordinates w in which the return is **left rotation whenever
w is positive**. The domain in these coordinates is unrestricted apart
from mass and nonnegativity. At width n the positive region starts
at mass n+1 and occupies a fraction tending to one uniformly for
M/n² tending to infinity. Certain words with a single zero also rotate
after explicit shifts. One family of them reaches the shell M=n.

The [algorithm](frontier_rotation.py) computes the ordinary primitive
period and the integer number of terminal-one visits on these regions
in polynomial work in n and log(M+2). The classification also gives
a bound for **every** nonnegative word of width n>=4 and mass M>=2,

    p <= max(M+2n, 3(n-1)(n-2) M binom(M+n-6,n-4)).             (1)

In particular this is O_n(M^(n-3)) at any fixed width. The packed
canonical root is outside the rotation regions at n>=4. Bound (1)
remains exponential along M=n.

## 1. Coordinates at the section

Use n>=3, r=n-1, d=n-2. Let A be the ordinary sweep, I its inverse,
J(x)=A(x+e_0). Use the [tail triangle](frontier-retention.md)

    K(a || v) = a || I K(v),    K(())=(),    U=K^(-1).

Thus U reads the first entry and continues on A of the rest.
Put F=I K and C=U A² K within this note. Define

    w = (z_0-1) || U A(z[1:]),      z = (w_0+1) || F(w[1:]).    (2)

The codes w are exactly all nonnegative length-r vectors of mass M-2.
For an ordinary state with positive head, the next head-one phase is
obtained by applying J^(head-1) to the tail. A section state with z_0=0
has an independent fixed prefix (1,0) and can be shortened by two.
If z_0>0, the first sweep pulls z_0 and the next z_0 sweeps send it
back one unit at a time. This gives

    T(z)=J^(z_0)(0 || A z[1:]),     clock=z_0+1.

The next tail head is again positive. For w=(a,c,b), with b possibly
empty, the return in code coordinates is

    V(a,c,b) = (c, R(a,b)),    R(a,b) = U A J^a(0 || K b),
    clock=a+2.                                                    (3)

Indeed the first injection in T gives (c+1,0,K b), and each subsequent
injection leaves the positive head fixed and acts by J on the rest.
This is also the [weighted zero-section map](weighted_return.py)
conjugated by U on its tail. The step immediately after (1,z) is
(w_0+2,0,K w[1:]).

## 2. Passing positive entries and meeting a zero

The following formulas include empty residuals.

    R(a,())=(a),
    R(0,b)=(0,C b),
    R(a,(h,b))=(h,R(a,b))              if a>=1, h>=1,
    R(a,(0))=(a,0)                     if a>=1,
    R(1,(0,b))=(1,0,U A³ K b),
    R(a,(0,h,b))=(h+2,0,C R(a-2,b))    if a>=2.                  (4)

For the third line, one injection pulls h, leaving a zero and K b.
The other a-1 injections act on (0,K b). Thus the following A sees
head h+1 and leaves

    (h, J^a(0,K b)).

Applying U proves the claim. For the last line the state before A
is (1,h+1,Y) with Y=J^(a-2)(0,K b). The sweep gives (h+2,0,A Y),
and U gives (h+2,0,U A³ Y). For the preceding line use the same
calculation with h+1 replaced by zero and Y=K b. The other lines
follow directly by reading the initial cells.

In particular, if the first zero of w has index i>=2, the first
zero of V(w) also has index i. If the first two entries are both
zero they stay zero. If exactly one is zero they alternate the zero
between them, since R(a,b) has positive head whenever a>0. The
first zero thus gives invariant regions without a mass assumption.

The only extra identity needed below is

    C(v) = v-2e_0+2e_last    if v>0 throughout and v_0>=3.        (5)

For width one C is the identity for every entry. To prove (5), first
note J F(v)=F(v+e_last) for every positive v. At length one this is
immediate. For b>0 and nonempty y of positive head,

    J I(b,y) = (b+1,y) = I(b,J y).

Indeed I(b,y)=(b+1,I y-e_0). Induction using
F(v)=I(v_0,F(v[1:])) now proves the identity. At length at least
two, A² K(v) has head v_0-2 and tail J² F(v[1:]). The inverse
triangle on this word returns the stated head and
F^(-1) J² F(v[1:]), giving (5).

## 3. Rotation regions

The letters below are the entries of w. Let rot move the first entry
to the end. In each line the specified labels rotate by one place.
An orbit of labels with least rotation period k has k times the
indicated stride in section returns. Its physical period is the sum
of its first k labels plus twice its number of section returns.

* **Positive.** All letters are positive. Take w itself as labels.
  By (4) they rotate in one return. At r=2 the swap holds even with
  zeros. In either case the period divides M+2n-4.
* **Terminal zero.** Let r>=3. A single zero at position d stays
  there. All other letters rotate in one return by (4). The period
  divides M+2n-6.
* **Interior zero.** A single zero is at i with 2<=i<d. Delete it to
  get b of length d. Use labels b+2e_i, all required to be at least
  three. They rotate in one return. The period divides M+2n-4.
* **Front zero.** Let r>=3. A single zero is at 0 or 1. If at 1,
  move forward one return by plain rotation to put it at 0.
  Delete the initial zero and write b for the remaining d entries.
  Subtract two from every strictly interior entry of b and require
  all resulting labels positive. They rotate in two returns. The
  period divides M+2n-2.

For the interior rule, the entry following the zero is b_i.
The active first letter is at least three. In (4) its collision
with the zero emits b_i+2 and zero. The remaining call R(a-2,...)
passes through positive entries and appends a-2. If there are
entries after b_i, the first is at least three, and C moves two
units from that first entry to the last by (5). If there are none,
C leaves the singleton a-2 unchanged. In either case the new compact
word is

    rot(b) + 2e_(i-1) - 2e_i.

This is precisely rotation of the labels. For a front zero at 0,
the two returns give the new compact word (C(b[1:]), b_0).
Equation (5) applies when d>2, and at d=2 there is just a swap.
This proves the shift rule. The elapsed time for these two returns
is b_0+4, and the zero has switched positions at the intermediate
phase. The two-return stride is therefore necessary. The other
three cases have elapsed time equal to the initial label plus two.
The label conversions are injective at the specified phase, proving
the primitive-period statements.

At M=n the code has r-1 units, so a terminal zero with all other
letters one gives a period-three state for every n>=4. The packed
root instead visits (1,n-1,0,...,0), giving code (n-2,0,...,0)
with multiple zeros at n>=4. For this component one can read an
exact two-return reduction from (4). On (a,0,0,b,v) with a>=2,
the pair of returns gives

    (b+2,0,0,C² R(a-2,v)),             clock=a+4.

Here C(0,y)=(0,C y) by the triangle definitions. The leading
pattern is preserved, but the remaining C² operation need not be
a rotation.

## 4. Size and period bound

For n>=3 and M>=n+1 there are binom(M-3,n-2) positive codes.
Over all their section towers the number of ordinary states is

    (M+2n-4) binom(M-3,n-2)/(n-1).                              (6)

Indeed the mean first entry is (M-2)/(n-1) by symmetry. Dividing
(6) by binom(M+n-1,n-1) gives

    (M+2n-4)/(M+n-1) times
    product_(j=0..n-3) (1-(n+1)/(M+n-2-j)).

This is at least 1-(n-2)(n+1)/M. At n>=4 this chamber includes
the earlier [shifted-coordinate chamber](rotation-chamber.md).
For that earlier guard every nonterminal entry of z is at least d.
Reading U A on its tail subtracts one from each nonterminal entry
and adds d-1 to the last. This follows by successively peeling
the leading entry of a sweep on a word whose nonterminal entries
are at least two. The resulting code is positive.

Now remove any leading zeros and any independent fixed (1,0)
prefixes encountered at head-one normalization. Width and mass
can only decrease. Widths one to three have period at most M+2n
by the direct two-cell cycle and the swap rule. At larger width,
if one classified section occurs then its period is at most M+2n.
Otherwise every section code contains a zero and another distinct
entry at most two, by the four regions. With r=n-1 and M-2 code
units, specify the ordered pair of positions, the value 0,1,2 at
the second, and distribute the remaining units among r-2 entries.
This gives at most

    3(n-1)(n-2) binom(M+n-6,n-4)

possible codes. Each is visited at most once in a primitive orbit,
and its elapsed clock is at most M. Both factors in the resulting
bound are nondecreasing in width and mass, so the estimate also
applies after shortening. This proves (1).

## 5. Terminal visits and verification

For a section tail z, count its own terminal one. The other
pre-step terminal values come from J^j(0,A z[1:]) for 0<=j<z_0.
At j>=r-1 their values are j-r+1 by saturation. Thus at most r
explicit injections and one comparison count the whole interval.
At most 2r section steps suffice within the stated families. With
the triangle evaluations and the initial normalization the work is
O(n³) arithmetic operations on O(log(M+n+2))-bit values. No time
loop has length proportional to binary mass.

Run `python -m unittest test_frontier_rotation`. The tests compare
the new coordinates with the ordinary head-one return, verify all
collision rules, replay small shells and one-zero rotations, and
check primitive label clocks with 201-digit entries.
