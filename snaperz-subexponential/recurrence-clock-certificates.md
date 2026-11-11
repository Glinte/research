# Polynomial recurrences expose a finite clock as an integer root

A linear recurrence with polynomial coefficients can describe a permanent
terminal-bit change with an extremely short formula. Unlike the uniform
algebraic models excluded in the preceding notes, it can have a delayed
singularity. The useful question is whether such a recurrence determines
the clock, and whether obtaining its coefficients actually avoids the wait.

**Result.** There is an exact polynomial-time readout of all permanent-step
clocks compatible with a supplied dense polynomial-coefficient recurrence.
It isolates integer roots and checks a bounded number of transition
equations; it does not step through the time horizon. It reports ambiguity
instead of selecting an unsupported clock. The recurrence's validity for
Snaperz is a separate proof obligation, and no fast constructor for the
hard instances has been found.

A complementary theorem closes a different use of these recurrences:
an exact recurring root marker of primitive period p has no nonzero
homogeneous polynomial-coefficient recurrence of order below p, regardless
of coefficient degree. Time-dependent polynomial coefficients therefore
do not shorten its explicit recurrence state. Binary-encoded large shifts
and implicit evaluators have a different cost model and are not excluded.

## 1. The last nonzero sample reveals a necessary integer root

Fix an integer H>=1 and the class of sequences

    b_t(tau)=1[t<tau],       1<=tau<=H, t>=0.                 (1)

Suppose a nonzero recurrence is supplied:

    sum_(j=0..r) a_j(t)*b_(t+j)=0 for every integer t>=0,     (2)

where each a_j is an explicitly represented integer polynomial. Rational
coefficients can be cleared by a common denominator. Let ell be the first
nonzero coefficient index and h the last one.

Every tau<=ell satisfies (2): all sampled bits are already zero. For
tau>ell, evaluate (2) at t=tau-ell-1. Exactly one sampled bit is nonzero,
the one multiplying a_ell. Hence

    a_ell(tau-ell-1)=0.                                     (3)

Thus all compatible clocks belong to the finite set

    {1,...,min(ell,H)} union
    {ell+1+z : z an integer root of a_ell,
                 0<=z<=H-ell-1}.                           (4)

There are at most ell+deg(a_ell) candidates. A zero recurrence must be
rejected: it gives no such finite-degree constraint.

The same last-sample argument applies to any finite-support scalar
sequence whose last nonzero index L is at least ell, even if its earlier
values are not Boolean: a_ell(L-ell)=0. A sequence supported entirely
before ell is unconstrained by (2). The special form (1) permits the
complete sufficiency check below.

## 2. Check every candidate without expanding its prefix

For tau>ell put delta=tau-ell, R=h-ell, and

    c_j=a_(ell+j),       S(t)=sum_(j=0..R) c_j(t).

Substituting the proposed step sequence into (2) leaves only:

1. S(t)=0 for 0<=t<delta-R, when delta>R;
2. sum_(j=0..delta-t-1) c_j(t)=0 for
   max(0,delta-R)<=t<delta.

For t>=delta every sampled bit is zero. These conditions are therefore
both necessary and sufficient.

The first interval can be enormous, but its check is cheap. If S is
identically zero it is automatic. Otherwise, more than deg(S) consecutive
roots reject the candidate immediately. In the remaining case there are
at most deg(S) evaluations. The transition interval has at most R points.
All arithmetic uses integers whose sizes are polynomial in the input
coefficient sizes, degrees, and log(H+1).

To construct (4), remove repeated polynomial factors and apply Sturm
root counts to integer bins. Subdivide an interval of candidate integers
[L,U] only when there is a real root in (L-1,U]. At a singleton bin {k},
accept only if a_ell(k)=0. Noninteger roots may cause a leaf visit but
cannot cause an accepted integer. There are O(D log(H+1)) visited
intervals for D=deg(a_ell), up to constant factors, since at each depth
only intervals containing one of at most D real roots branch.

This uses the standard exact Sturm theorem, not floating-point roots;
see the independent formalizations by
[Narkawicz, Muñoz and Dutle](https://shemesh.larc.nasa.gov/fm/pvs/Sturm/)
and [Eberl](https://isa-afp.org/entries/Sturm_Sequences.html).
The implementation removes rational contents by positive scaling so that
the Sturm signs are preserved. Its endpoint convention counts distinct
roots in a semi-open interval, including a root at U and excluding one
at L-1. Standard dense rational polynomial arithmetic gives polynomial
bit cost; the audit's operation counts are not claimed to be bit counts.

Combining isolation with the candidate checks proves:

**Clock-readout theorem.** Given (2) and H, all sequences (1) satisfying
(2) can be listed in time polynomial in the dense recurrence encoding
and log(H+1). The list may be empty, a singleton, or ambiguous.

The implementation returns `inconsistent`, `unique_candidate`, or
`ambiguous`. A unique candidate is not labelled a verified physical
clock: the routine has not proved that the physical trace obeys (2).

## 3. What this would require for a Snaperz count

On the proved stopped root basin, the terminal bit of P^t(u||1) is exactly
(1), with tau the first erasure time and H=4^|u| a valid bound. A valid
recurrence with one compatible clock would determine that wait without
literal iteration. This alone does not provide its endpoint or bound
the number of return queries in a complete counter.

There is a scalar formulation of the **whole requested pulse count** as
well. Follow the physical extender from the fully extended state, and
make an auxiliary flag permanently zero at its first retraction. This
flag is exactly 1[t<T_n]. The termination theorem and
T_n=(1+epsilon_n)p_n-n+1 give the safe bound H=2*4^n. Consequently, a
uniform construction and proof of a recurrence for this flag, with a
unique compatible clock, would directly give T_n through the theorem.
No separate midpoint or section-parity readout would then be needed.

If the recurrence's dense encoding and its proved construction have
exp(o(n)) total cost, this readout also costs exp(o(n)). No such
construction is supplied. The auxiliary flag is defined by the original
physical execution; defining it does not make its recurrence available.

The representation-size issue alone is vacuous here. For any already
known positive clock tau,

    (t-tau+1)*(b_t-b_(t+1))=0                              (5)

is an order-one, degree-one identity whose only compatible finite clock
is tau. It needs only O(log(tau+1)) bits. Its first coefficient literally
contains the answer. Thus tiny recurrences exist for every instance,
while constructing a proved unique-clock recurrence is polynomial-time
equivalent to computing the clock itself under this dense interface.
One direction is the readout theorem; the other writes (5) from the
computed clock and proves it from the step definition.

This does not say that deriving a higher-degree polynomial whose root is
the answer is impossible. It identifies exactly what such a derivation
must establish. In particular, learning (5) from a supplied completed
trace is not a clock constructor, and a long all-one prefix cannot
identify tau: every later clock gives the same observed bits.

### Ambiguity is a substantive failure

Let C(t)=(t-3)(t-10). The recurrence

    C(t)*(b_t-b_(t+1))=0

has both tau=4 and tau=11 as compatible finite clocks. It also permits
the all-one sequence, which is excluded only by the physical finite-event
promise. Returning the earliest singularity would incorrectly select a
clock without evidence that the physical change occurs there.

A necessary root can also fail the remaining equations. The recurrence

    (t-7)*b_t+b_(t+1)=0

has the sole candidate tau=8 from (3), but its all-one equations fail.
There is no compatible step sequence. The extractor checks these equations
instead of accepting a singularity on its own.

## 4. Recurring root markers still require recurrence order p

Let a_t be nonzero exactly when p divides t, for all sufficiently large
t. Its nonzero values may be arbitrary, so the result covers a rational
decoder numerator as well as the Boolean marker itself.

**Order theorem.** If

    sum_(j=0..r) P_j(t)*a_(t+j)=0

holds eventually with polynomial coefficients, and r<p, then every P_j
is identically zero.

**Proof.** Fix j. At every sufficiently large t=kp-j, exactly one term
can be nonzero, because all the shifts 0,...,r are distinct modulo p.
It follows that P_j(kp-j)=0 for infinitely many k. A polynomial with
infinitely many roots is zero. Apply this to every j. QED.

The lower bound is sharp: a Boolean period-p marker satisfies
b_(t+p)-b_t=0. With polynomial forcing Q(t) on the right, order below
p-1 is still impossible. There is then a residue with no nonzero sampled
marker, forcing Q to vanish identically; the previous argument applies.
Order p-1 is attained by sum_(j=0..p-1) b_(t+j)=1.

Rational functions of t as coefficients do not help: clear denominators
and discard the finitely many excluded times. No coefficient-degree or
coefficient-size bound is used in this order theorem.

For the canonical root marker, the necessary homogeneous orders at
widths 35 and 50 are therefore 201661 and 439822. An evaluator that
explicitly stores its order-r state or initial window costs at least r;
such a model can be subexponential only when the physical period is
subexponential already. This does **not** give an encoding-size lower
bound for sparse large shifts: writing b_(t+p)=b_t with binary-encoded p
is short when p is supplied. Its construction has already specified the
unknown period, and a genuinely implicit evaluator requires separate
analysis.

The permanent-step interface in Sections 1--3 is a real escape from this
order bound, as (5) shows. It relocates the clock to polynomial roots;
it does not derive those roots' defining coefficients from n.

## 5. Verification and decision

`recurrence_clocks.py` implements exact integer-root isolation and the
complete candidate classification. Its explicit audit caps are degree
and recurrence order 64, input coefficient and endpoint size 4096 bits,
and 600000 subdivision intervals. An exhausted cap gives no partial
clock conclusion. The mathematical readout theorem has no such fixed caps.

Eight tests compare root lists against exhaustive small integer checks,
cover repeated and noninteger roots and exact interval boundaries, and
compare candidate sets with literal step substitution for every tested
small recurrence. They also check ambiguous and inconsistent models,
omitted initial shifts, and a 61-digit supplied delay with no tick scan.

An analytic constructor is available for the existing root-cone control:
from R_m, m>=2, the first erasure time is m-1. This follows from
A^t R_m=(m-t,1^t,0^(m-t-1)) through t=m-1. It therefore supplies (5)
with coefficient t-m+2 directly from m. This is a test of the certificate
interface, not a new long-time Snaperz transformation.

The saved hard stopped clocks are used only in explicitly preencoded
controls: their recurrences are built from their already known delays.
They show that readout is cheap once the clock is in a coefficient;
they provide no evidence of a cheap coefficient constructor.

Reproduce the audit with:

```sh
python -m unittest test_recurrence_clocks
python recurrence_clock_audit.py > results/recurrence-clock-certificates.json
```

Run these commands from this directory. The audit checks all nine source
hashes of the prior stopped-clock artifact and all six of the prior
period artifact before reusing their labels. Its only new Snaperz work
is independent root-cone verification at widths 2--20: 190 sweeps and
2470 local gates. Prior discovery, stopped, erasure, and period costs
remain explicit, rather than being credited as free construction.

For the preencoded width-69 delay 254160, extraction uses 273 interval
visits, one integer-leaf check, one transition equation, and no scan of
the all-one prefix. The supplied 61-digit control uses 665 interval
visits and the same single boundary check. These are conditional readout
operation counts only. They do not measure a physical clock constructor.

Close the readout subtask here. The next useful recurrence result must
derive a valid coefficient polynomial from a hard input without visiting
the event first, and either isolate one compatible clock or supply a
separate sound selector. More fitted low-order timers or faster root
isolation alone do not advance the original counting problem.
