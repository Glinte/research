# Potential corrections do not compress a shared integer rooted counter

**Theorem.** Let a common autonomous factor support both the ordinary
sweep A_n and the leading-one return F_n=E_n P_n on all of C_n. Suppose
it preserves the count of visits to R_n, using integer weights, even only
up to an arbitrary state potential. Then it is injective. An explicit
common table still requires C_n states and exponential construction work.

This removes the exact per-step root-readout requirement from the
[previous theorem](joint-factor-obstruction.md). The weights may be
negative and the potential may be real, unbounded, and unrelated to the
representation. Only the closed-cycle totals must be preserved by the
weighted quotient. No assumption on canonical-period growth is used.

The theorem does **not** cover an arbitrary aggregate period formula,
an implicit arithmetic representation, or an integer counter required
to work only on the canonical cycle. It also does not establish an
all-width obstruction for duration alone after a potential correction.
The distinction between integer and rational quotient charges is real.

## 1. What allowing a potential changes

Write X=C_n and let phi:X -> Q be a finite-image representation with

    phi(A x)=U(phi(x)),       phi(F x)=V(phi(x)).          (1)

Here F=E P is the first-return map on the larger physical leading-one
section: A_(n+1)^(x_0+1)(1||x)=(1)||F(x). It is not the ordinary
width-n sweep. The two maps in (1) are jointly transitive on X, so their
common representation fibres all have one size h, as proved in the
[uniform-fibre lemma](joint-factor-obstruction.md#2-uniform-fibres-and-the-singleton-readout-theorem).

For a clock c:X -> R, allow a quotient weight w and a potential H with

    c(x)=w(phi(x))+H(x)-H(F x).                          (2)

The potential need not be recoverable from phi. Its differences cancel
over every closed cycle. Thus (2) is strictly weaker than recovering c
at each step. For example a two-cycle with clocks 2,3 admits a one-state
rational clock 5/2 and potential values 0,1/2. The width-two Snaperz F
cycle is exactly such an example.

Equivalently, one can require only that the sum of c on each original
cycle equal the sum of w along its projected traversal, counting every
projected step with multiplicity. For a permutation, these identities
are sufficient to construct H separately on each cycle. Replacing that
traversal by just one quotient lap, or supplying an external winding
multiplier, changes the contract.

## 2. An isolated unit cycle cannot wrap an integer weighted quotient

The following statement applies to any finite jointly transitive family
of permutations, not just Snaperz. Choose one generator F. Suppose an
integer charge c has total m != 0 on exactly one F-cycle C, and total
zero on every other F-cycle. Assume (2) with integer quotient weights w.

Let D be the quotient cycle containing phi(C), and let

    p=|C|,       d=|D|,       k=p/d,       S=sum_(q in D) w(q).

The projection of C traverses D exactly k times. Summing (2) gives

    m=k S,       S is an integer and S != 0.             (3)

No other original F-cycle can project to D. If C' did so with winding
k'>=1, its charge would be k' S != 0, contradicting the isolated-charge
assumption. Consequently phi^(-1)(D)=C. Each fibre over D contains
exactly k states, so uniform fibres give h=k. Equation (3) proves

    h divides |m|,       |phi(X)| >= |X|/gcd(|X|,|m|).   (4)

For m=1, h=1. Taking c(x)=1[x=R_n] gives precisely one unit on the
canonical F-cycle and zero on all others. Hence phi is injective on
all C_n, and

    |phi(C_n)|=C_n >= 4^n/((n+1)(2n+1)).                (5)

The same proof works with the ordinary A generator and its root marker.
It does not require a duration decoder, an exactly retained root bit,
a bounded potential, or nonnegative quotient weights. It only requires
integer aggregate root charges and both autonomous updates on the full
jointly reachable domain.

A root-containing domain closed under both maps is already C_n. A
scheduled interface or a representation used only for F can have a
smaller reachable domain, so those cases are not silently included.
Requiring (2) only on the canonical cycle excludes wrapping of that
cycle for m=1, but does not exclude unmarked cycles from its fibres;
the all-C_n conclusion would then be unjustified.

## 3. Denominators quantify an actual escape

If quotient weights lie in (1/B) Z for an integer B>=1, the same proof
gives

    h divides B|m|,       |phi(X)| >= |X|/gcd(|X|,B|m|). (6)

Thus even allowing denominators with a common multiple B=exp(o(n))
leaves an exponential explicit-table lower bound for a unit charge.
This is a bound on the common denominator itself, not its bit length.
Different small individual denominators can have a large least common
multiple. A denominator of exponential magnitude can have O(n) bits.
No arithmetic-description lower bound follows from (6).

The integrality condition cannot simply be dropped. On X=Z/6Z, take
F(i)=i+1, A(i)=i+2, and phi(i)=i mod 3. The action is jointly transitive,
every fibre has size two, and the sole F-cycle wraps its quotient twice.
For c=1[i=0], a rational quotient clock with total 1/2 admits a potential,
whereas an integer one cannot. For c=2*1[i=0], an integer quotient total
one does work. The latter attains h=|m|=2 in (4). Exact certificates for
both cases are in the [audit](results/potential-factor-obstruction.json).

## 4. Exact criterion for duration-only potential compression

There is a complete finite criterion when no root charge is requested.
For each x, define the F-cycle mean

    mu(x)=sum_(y in cycle_F(x)) c(y) / |cycle_F(x)|.

**Criterion.** A supplied autonomous F-factor admits rational weights
and a rational potential in (2) if and only if mu is constant on each
representation fibre. With integer quotient weights there is one more
condition: for each quotient cycle D of length d, d*mu must be an integer.

For necessity, a lift cycle C of length k d has clock total k times
the quotient total, so its mean is S/d. All lift cycles of D have the
same mean, including cycles through any two points of one fibre.
For rational sufficiency, assign w(q)=mu on D and set H at a chosen
start of each original cycle to zero, then recursively set

    H(F x)=H(x)+w(phi(x))-c(x).

The mean identity makes this consistent on closing the cycle. For
integer weights, place the integer total d*mu at one state of D and
zero at its other states, then use the same construction. When c is
integer, that construction also gives an integer H. Nonnegative original
clocks permit nonnegative quotient clocks in both constructions.
Allowing real weights or potentials does not enlarge the feasible
factors for rational c: necessity still holds, and the construction
already supplies a rational solution.

It follows that the coarsest shared A/F factor preserving duration up
to an arbitrary rational potential is exactly the coarsest common
autonomous factor retaining mu. Iterated finite partition refinement
computes it from explicit permutation tables. This characterizes the
representation contract, but computing mu by following all F-cycles
already enumerates the domain; it is not a counting shortcut.

Because common fibres have size h, every mean level is a union of
fibres. Therefore

    h divides gcd( #{x:mu(x)=a} : a occurs ).             (7)

For Snaperz duration c(x)=x_0+1, complete checks through width twelve
give gcd one at widths 1,3,5,...,12, and gcd two at widths 2 and 4.
Common refinement separates all fourteen states at width four too.
The coarsest rational potential-clock factor therefore has C_n states
for every checked n=3,...,12. Width two has a genuine one-state rational
factor; its required clock 5/2 is not an integer.

These are finite results. No all-width duration-only injectivity or
group-primitivity claim follows from them. Independently, an integer
duration quotient obeys h | C_n and h | C_(n+1), because the first-return
tower gives sum_(x in C_n)(x_0+1)=C_(n+1), and potentials sum to zero.
This only yields the all-width bound

    |phi(C_n)| >= C_n/gcd(C_n,C_(n+1))
                  = (n+2)/gcd(n+2,6),                  (8)

which is linear, not exponential. It must not be promoted to (5).

The [checkpoint clock-average theorem](checkpoint-clock-averages.md)
now gives universal mean bounds 5/2 and (n+7)/3, and classifies all
upper-equality cycles. Their state count is at most nineteen at any
one width, but that level is empty for n>=18, so it cannot yield an
all-width factor bound through (7). The lower-equality class instead
contains arbitrary tail dynamics. These mean results do not close the
duration-only representation question.

## 5. Verification and research consequence

The [implementation](potential_factor.py) builds and independently
checks exact rational potential certificates for supplied finite
factors. Seven focused tests cover a successful clock collapse,
different lift-cycle lengths, unequal-mean rejection, the sharp isolated
charge example, quotient-cycle integrality, complete small Snaperz
domains, and damaged-certificate rejection.

The [reproducible audit](potential_factor_audit.py) constructs complete
A and F tables for all 290511 states through width twelve. For every
input, an independent larger physical simulation checks the positive first return, duration,
and endpoint, using 1033410 physical sweeps and 11994318 local gates.
Common refinement examines 2598290 rows and 5196580 successor labels;
the separate A and F table constructors charge their own sweep and gate
work. The audit records mean-level cardinalities, common refinement
sizes, successful exact certificates, and the principal construction
and verification operation counts. Source hashes are saved with the
results. All seven source digests match, and 24 focused tests pass across
the potential, shared-factor, and recursive-invariant modules. This is an
exhaustive finite diagnostic, not a cheap constructor. The operation
ledger is not a complete bit-complexity analysis.

The result closes a specific escape from the shared-table obstruction:
moving the root marker into a telescoping integer counter does not help.
It remains reasonable to seek a return-only or scheduled representation,
or a directly countable canonical predicate needing no root-marked
dynamic quotient. Duration-only compression by a potential has a precise
test now, but no constructive all-width compression emerged. The general
subexponential counting problem remains unresolved.
