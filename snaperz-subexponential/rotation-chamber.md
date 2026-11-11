# A closed rotation chamber with exact clocks at binary mass

At fixed physical width N, almost every nonnegative state has primitive
period M+2N-4 as total mass M tends to infinity. Here N>=2 is fixed;
this is **not** a statement along the canonical diagonal M=N.

The proof constructs a closed family conjugate to a weighted suspension
of cyclic rotation. It gives exact orbit membership, least connecting
times, long powers, terminal-one counts, and a complete period census
inside that family, without discovering any orbit by simulation.
The same construction gives the full mass-shell cycle asymptotic

    # ordinary cycles on W_(N,M)
       = M^(N-2)/(N-1)! + O_N(M^(N-3)),      N>=3.       (1)

Implementation: [rotation_chamber.py](rotation_chamber.py).
These results complement the exact count of reflection-preserved cycles
in [mass-shell-reflections.md](mass-shell-reflections.md).

## 1. A first return that rotates shifted coordinates

Put r=N-1. On the head-one section write x=(1,z), with |z|=r. Its
positive first return has duration z_0+1 and tail

    T(z)=J^z_0 A_r(0,z_1,...,z_(r-1)),                   (2)

where J adds a unit at the head and then sweeps. Indeed the first sweep
makes the head z_0+1 and clears the next cell. Each subsequent sweep
decreases that head by one and injects a unit into the tail. It reaches
one again after exactly z_0 further sweeps. This standard section is
not itself the new reduction.

For r>=2 restrict to

    z_0,...,z_(r-2) >= r-1,       z_(r-1)>=0.             (3)

Define a nonnegative word

    u=(z_0-r+1,...,z_(r-2)-r+1,z_(r-1)).                 (4)

For r=1 set u=z, with no restriction. The exact return rule is

    u -> (u_1,...,u_(r-1),u_0),       clock r+u_0.        (5)

In particular (3) is invariant under the return, and all ordinary states
between its section visits form a closed union of ordinary cycles.

### Gate proof

For r>=3, one ordinary sweep of (z_1,...,z_(r-1)) gives
(z_1-1,z_2,...,z_(r-2),z_(r-1)+1): every nonterminal
coordinate after the first receives a unit before being processed.
During the next r-1 injections into (0,v), the zero moves one place
right per injection. Its first pull leaves v_0+1; each interior pull
leaves the original corresponding v_i, since its preceding sweep
decreased it by one. The final pull leaves v_(r-2)+r-2. Explicitly,

    J^(r-1)(0,v)
      =(v_0+1,v_1,...,v_(r-3),v_(r-2)+r-2,0).           (6)

For r=3 the middle list is empty. This calculation is valid when the
interior v_1,...,v_(r-3) are at least two; our hypothesis supplies that
margin. All additional injections increment only the final coordinate.
Substituting v=A_(r-1)(z_1,...,z_(r-1)) proves

    T(z)=(z_1,...,z_(r-2),z_(r-1)+r-1,z_0-r+1).         (7)

At r=2, directly J^a(0,c)=(c+1,a-1) for a>=1, giving (7) again.
At r=1 the section is a singleton and its return clock is 1+z_0.
These cases prove (5) at every width.

## 2. Exact period, address and observations

Let u have least rotational period d dividing r. Each of its d section
states has positive weight r+u_j. Thus its primitive ordinary period is

    p = d*r + sum_(j=0..d-1) u_j
      = (d/r)(M+2r-2).                                 (8)

There is no earlier return inside an excursion, because its head is
strictly greater than one. Different cyclic words modulo rotation give
different ordinary cycles. The least rotation supplies a canonical
orbit name; prefix sums of the d weights give the phase address.

An arbitrary positive-head state x reaches its next head-one section
after exactly x_0-1 sweeps, with tail J^(x_0-1)(x_tail). Compute this
tail using saturated injection, and test (3). If it passes, decode u
and subtract x_0-1 from that section's phase modulo (8). If it fails,
the original state is outside the chamber union: a cycle meeting an
invariant section orbit cannot later leave it. This proves membership
without an orbit catalogue or a guessed clock.

For random access, reduce the time modulo p and find its section
interval by weight prefix sums. At elapsed time j within an excursion,
return the section state if j=0; otherwise perform its first sweep,
apply J^(j-1) to the tail, and subtract j-1 from the new head. The
injection shortcut bounds actual sweep work independently of j.
Locating and evaluating states uses O(N^2) coordinate work on integers
of O(log(M+2)) bits, plus arithmetic on the supplied time. The simple
least-rotation implementation also uses O(N^2) coordinate comparisons.

### Terminal-one observations

These unrestricted words may have final occupancy above one; we count
the indicator that it equals one, not the occupancy sum. Put c=u_last
and w=r+u_0. During pre-return times 0<=j<w the terminal values are

    c                         at j=0;
    c+j                       at 1<=j<=r-2;
    c+r-2                     at j=r-1, if r>=2;
    j-r                       at j>=r.                 (9)

Only applicable ranges are included. The r=1 case has the first and
last lines. The moving zero used in (6) proves these values: the last
pile grows until the penultimate step, stays fixed for that step, is
pulled left, then receives one unit per injection.

Consequently there are at most four candidate terminal-one times in
one excursion: 0 if c=1, 1 if r>=3 and c=0, r-1 if r>=2 and
c+r-2=1, and r+1. Count only those before the requested endpoint.
Precompute their counts on d section intervals, then use whole laps
and two prefix queries for any binary duration. The endpoint, elapsed
time and terminal-one parity are all obtained with polynomial work.

## 3. Reflection becomes word reversal

On the head-one section, H=A^-1 D acts by H(1,z)=(1,Dz), from H L=L D
and the leading-zero identity. In chamber coordinates,

    D_r z=(z_last+r-1,z_(r-2),...,z_1,z_0-r+1),
    H: u -> reverse(u).                                (10)

For r>=3 prove this by induction using D(a,v)=J^a(0,Dv) and (6).
The shorter tail satisfies its chamber inequalities; its reflected
interior entries still supply the required margin in (6). The r=1,2
cases are immediate. Therefore an ordinary cycle is preserved by D
(equivalently H) exactly when its necklace agrees with its reversal.

For example, at width four and mass eight the words u=(2,1,0) and
u=(2,0,1) give distinct period-twelve cycles. Reflection exchanges them.
Their section states are (1,4,3,0) and (1,4,2,1).

## 4. Exact census without enumerating the necklaces

Let S=M-1-(r-1)^2. There is no chamber if S<0. Otherwise its section
words are all nonnegative r-tuples of sum S. With B=binom(S+r-1,r-1),
the section size, ordinary state count and cycle count are

    section states = B,
    ordinary states = (M+2r-2) B/r,
    cycles = (1/r) sum_(e | gcd(r,S))
                    phi(e) binom(S/e+r/e-1,r/e-1).      (11)

The state count sums the weights r+u_0; symmetry makes the sum of u_0
equal to SB/r. For the cycle count, average the number of words fixed
by each rotation. A rotation of order e fixes precisely e repeated
copies of a word of length r/e and sum S/e, and there are phi(e) such
rotations. This also proves (11), rather than assuming a necklace formula.

For each d|r with r/d dividing S, let s=Sd/r. The number of cycles with
section period exactly d, and hence ordinary period dr+s, is

    (1/d) sum_(e | gcd(d,s))
                    mu(e) binom(s/e+d/e-1,d/e-1).        (12)

This is inclusion-exclusion on the possible repeat factors of a d-word.
It gives the full period distribution with only divisor and binomial
calculations. The implementation's elementary divisor loops are
polynomial in the explicit width, not in the bit length of width.

The number of reflection-preserved chamber cycles simplifies further:

    reversible cycles = binom(floor(S/2)+floor(r/2),
                              floor(r/2)).              (13)

To prove it, average fixed words of the r reflections. Each reversible
necklace contributes r fixed-word/reflection incidences, including
necklaces with a nontrivial rotational stabilizer. At odd r=2p+1 every
reflection has one singleton and p pairs, giving binom(floor(S/2)+p,p).
At even r=2p, half have two singletons and p-1 pairs and half have p
pairs only. Summing their coefficients in (1-t)^-2(1-t^2)^-(p-1)
and (1-t^2)^-p, then dividing by two, gives the same binomial expression.
This includes r=1 and r=2. The other cycles occur in exchanged pairs.

## 5. Consequences for the entire fixed-width mass shell

At positive head, every ordinary cycle meets the head-one section.
That section has binom(M+r-2,r-1) states. For fixed r>=2, its complement
to (3) has O_r(M^(r-2)) states: violating (3) fixes one of its first
r-1 entries in the finite range 0,...,r-2. Thus there are at most that
many positive-head cycles outside the chamber.

The identity rotation in (11) contributes M^(r-1)/r!+O_r(M^(r-2));
all other rotations contribute O_r(M^(r-2)). Zero-head cycles are
exactly the ordinary cycles at width N-1 and mass M. Induction proves
(1), starting with two cycles at width two and positive mass. At width
three the complement section is the single fixed state (1,0,M-1),
so in fact every cycle is covered by this chamber, that fixed state,
or a leading-zero two-cell system. Its exact total is floor(M/2)+3
for M>=1. Mass zero is separately a single zero state at every width.

The ordinary state count in (11) is M^r/r!+O_r(M^(r-1)), the same
leading term as the full mass-shell size binom(M+r,r). Nonprimitive
section words account for O_r(M^(r-2)) words, hence O_r(M^(r-1))
ordinary states. Therefore a uniformly selected mass-shell state has
primitive period exactly M+2N-4 with probability 1-O_N(1/M). At N=2
this follows directly from its one positive-head M-cycle and one
zero-head fixed point.

There is also a uniform finite bound. For r>=2, put c=1+(r-1)^2 and
assume M>=c, so S=M-c>=0. The exact chamber density is

    (M+2r-2)/(M+r) * product_(j=1..r-1) (1-c/(M+j)).

The first factor is at least one. The product is at least
1-(r-1)c/(M+1). Every nonprimitive word satisfies u_0=u_j for some
1<=j<r. Merging those two equal coordinates injects that set into the
weak compositions of S into r-1 parts. A union bound gives a
nonprimitive fraction at most (r-1)^2/(S+r-1). Since that set is
rotation invariant, its mean u_0 is S/r, so the same fraction applies
after weighting by ordinary excursion lengths. Hence

    Pr[primitive period = M+2N-4]
       >= 1 - (r-1)c/(M+1) - (r-1)^2/(S+r-1).           (14)

The bound can be negative at small mass, but is valid as stated. In
particular the probability tends to one uniformly whenever M/N^3
tends to infinity. This stronger regime still excludes M=N.

Together with the earlier mass-shell reflection formulas, (1) also
shows that at every fixed N>=4 the fraction of all cycles preserved
by D tends to zero. The preserved count has degree at most
floor((N-1)/2), strictly below the degree N-2 of the total cycle count.

## 6. Canonical scope and verification

The family requires M>=1+(N-2)^2. For M=N this is impossible at N>=4.
Even at N=3 the chamber omits the fixed state described above. The
large-mass density theorem must not be used as evidence that typical
canonical phases admit the reduction. The main subexponential pulse
problem is still open. This is a fully solved dynamics family and a
fixed-width asymptotic theorem, useful as a building block and control.

It also cannot hide a long inactive boundary when N>=5. In that case
r>=4, and (9) has terminal value at least two throughout times
2,...,r-1. Its only later low values are 0,1 at times r,r+1. If the
excursion ends there or earlier, the next section starts with the
successive values u_0,u_0+1,... instead. In all cases the high values
are separated by at most three sweeps. Thus every three consecutive
states in this chamber contain a terminal occupancy at least two.
Any independent-prefix boundary with threshold one or two must interact
within three sweeps. The fast-power regime does not resolve the long
quiet-prefix waits identified in the canonical counter.

Eight tests check actual first returns, the independent retiming
reflection, complete small necklace/physical-cycle censuses, membership
on entire small mass shells, partial terminal counts, exchanged cycles,
the finite density bound, and mass above 1000 bits with 1001-digit times.
Large controls compare adjacent
states against forward and inverse gates and a separate 1000-sweep replay.

The [independent audit](rotation_chamber_audit.py), saved in
[results/rotation-chamber.json](results/rotation-chamber.json), checks
6434 section words, all 50043 ordinary states in those chamber domains,
2966 partial count queries and 49525 three-state boundary windows. It
also enumerates 64 complete mass shells, containing 26312 states and
1804 cycles, comparing the chamber census and the earlier full-shell
reflection count independently. The two small reference replays charge
358931 and 98012 local gates, respectively; reflection and constructor
work have separate ledgers.

Binary controls at widths 9,33,65 use 1001-bit entries and duration
10^1200. All constructors, locators, power and membership queries in
these controls use 40248 local gates in total; three separate 1000-sweep
reference intervals are charged independently. Their endpoints and
large counts have hashes. All six source hashes verify. The density
rows use exact integer counts and rounded display fractions; the
asymptotic assertions are proved above, not inferred from those rows.
All 58 related tests pass across the new chamber, retiming, mass-shell
counts, family reversal, crossing duality and the earlier reflection
constructions.

```sh
python -m unittest test_rotation_chamber -q
python -m unittest test_rotation_chamber test_binary_mass_retiming test_mass_shell_reflections test_family_reversal test_crossing_duality test_reflection_fixed_points test_reflection_order test_reflection_products -q
python rotation_chamber_audit.py
```
