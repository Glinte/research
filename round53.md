# Round 53: revisit whirling without repeating the old experiment

Date: 2026-09-14.

**Outcome:** no new identification or counting algorithm. All four named
ordinary-whirling candidates fail at n=3, even with arbitrary coordinate
order and a separate choice of forward/inverse direction at each coordinate.
They share one five-state obstruction; these are not four independent
hardness results. The older guarded-swap factorization is recovered and
proved below. The review packet is corrected to acknowledge that prior work.

The user points out that whirling has already received substantial effort.
The preceding review packet missed source files in the sibling simulator's
`research/audit/` directory. In particular, `r14b.c` studied ordinary
bounded winching, local defects, rotating-frame states and binary linear
complexity; `r14c.c` exposed an incorrect factorization, and `r14d.c`
implemented its corrected guard. These are prior work, not new discoveries
from this round. The new packet must acknowledge them.

## Bounded question

Could ordinary whirling on another standard Catalan encoding identify the
Snaperz action despite the known failure in cumulative coordinates?

Test four explicitly defined families: cumulative Catalan coordinates,
Dyck area sequences, preorder subtree endpoints, and restricted-growth
words of noncrossing partitions. Compare exact full cycle multisets, both
coordinate orders, and both directions at each nonconstant coordinate.
The smallest useful obstruction is length three, where Snaperz is a
single five-cycle. This is a recognition test, not a proposed algorithm.

Reconstruct the older guarded-swap factorization in simple cumulative
coordinates, and prove exactly what it does and does not imply. Do not
repeat the older rotating-frame measurements or describe their failure
as new independent evidence.

## Stop condition

Reject each candidate as soon as its cycle multiset differs. An exact
all-length conjugacy needs an explicit formula; matching small data alone
is insufficient. If all named candidates fail, close this bounded test
and update the outreach question with the existing lazy-winching work.
Do not restart a generic whirling, defect-density, or sparse-correction
search without an additional mathematical mechanism.

## 1. Exact recovery of the older factorization

For x in C_n, gate i acts on (a,b)=(x_i,x_(i+1)). Set

    P=sum_(j<i) x_j,  s=a+b,  ell=max(0,i+1-P).

The Catalan condition gives ell in {0,1}. Holding every other cumulative
coordinate fixed, the legal left occupancies are precisely ell,...,s.
Let W_i be ordinary **inverse** whirling on this fibre:

    W_i(a,b) = (a-1,b+1) if a>ell;
               (s,0) otherwise.

Let S_i exchange the states (0,s) and (1,s-1) if ell=0 and s>=1,
and fix everything else. Then the Snaperz gate is exactly

    G_i = W_i o S_i.

**Proof.** If ell=1, zero is not legal and W_i is already the desired
positive-occupancy cycle. If ell=0 and s>=1, input a=0 is first changed
to 1 and then decremented back to 0; input a=1 is first changed to 0
and then wrapped to s; inputs a>=2 simply decrement. If s=0 all maps
fix the state. These exhaust the possibilities. QED.

Under the reversed staircase coordinates in `r14d.c`, this bottom swap
is the previously established guarded top swap. The guard is essential;
`r14b.c`'s earlier unguarded claim was corrected by the later audit. The
present proof and notation do not constitute a new whirling connection.

There is already a global effect at n=3. For O=W_1 o W_0, the cycles are

    300 -> 201 -> 120 -> 300,
    111 -> 210 -> 111.

Since S_1 exchanges 210 and 201, conjugating it across W_0 gives

    A_3 = O o (300 111).

That one transposition joins the two O-cycles into Snaperz's five-cycle.
It changes which ordinary orbits communicate; it is not a time shift
within either old orbit.

Nor can a fixed power of each ordinary local whirl repair the action:
W_1=(210 201)(111 120) has order two, whereas G_1=(111 120). Thus no
integer k satisfies G_1=W_1^k, already at n=3. This excludes that precise
local replacement. It does not exclude longer words of different whirls,
larger state spaces, or state-dependent scheduling.

## 2. Four encodings tested

Ordinary whirling means cycling through **all** legal values at one
coordinate while fixing the other coordinates, in increasing cyclic
order. Its inverse cycles in decreasing order. This is Definition 2.3
and Remark 2.8 of [Joseph, Propp and Roby](https://dmtcs.episciences.org/17067).
The specific state families tested here are:

| Encoding | Exact state family |
| --- | --- |
| Cumulative | (s_0,...,s_n), s_0=0, s_n=n, s_i>=i, s_i<=s_(i+1) |
| Area | (a_0,...,a_(n-1)), a_0=0, 0<=a_(i+1)<=a_i+1; heights before successive up-steps |
| Subtree endpoints | (e_0,...,e_n), e_0=n, i<=e_i<=n, and e_j<=e_i whenever i<j<=e_i; inclusive endpoints in preorder |
| Noncrossing restricted-growth words | f_0=1, 1<=f_i<=1+max_(j<i) f_j, with no i<j<k<l satisfying f_i=f_k != f_j=f_l |

The first three are generated directly from Catalan states. The last is
generated by appending permitted letters and rejecting new crossings.
The implementation checks distinctness and Catalan cardinality through
n=8. No identification of these particular actions with Snaperz is assumed.

## 3. A five-state certificate for the entire bounded rejection

Each family has two nonconstant coordinates at n=3. Label its states
a,b,c,d,e using the table below. All tuples use zero-based coordinates.
The final column gives the coordinate indices of the two forward whirls
u and v, respectively.

| Family | a | b | c | d | e | (u,v) coordinates |
| --- | --- | --- | --- | --- | --- | --- |
| Cumulative | 0333 | 0133 | 0233 | 0223 | 0123 | (1,2) |
| Area | 012 | 010 | 011 | 001 | 000 | (2,1) |
| Subtree endpoints | 3223 | 3323 | 3123 | 3133 | 3333 | (1,2) |
| Noncrossing RG | 123 | 121 | 122 | 112 | 111 | (2,1) |

In every row, direct coordinate cycling gives

    u=(a b c)(d e),    v=(b e)(c d).

In particular v=v^(-1). The only two forward-order products to consider are

    u v     = (a b d)(c e),
    u^(-1)v = (a c e)(b d).

Reversing either product's order gives a conjugate permutation. Thus
every order and direction choice gives one two-cycle and one three-cycle.
All 8 choices for each of the 4 families fail Snaperz's single five-cycle.
The certificate is a finite mathematical obstruction to these uniform
identifications, even if an arbitrary relabelling of their states is allowed.

It also excludes obtaining this five-cycle as a first-return map on a
subset of any one of these five-state actions: such a return map cannot
join distinct base cycles, each of which has at most three states.
Lifts or different size parameters require a separate argument and are
not covered by this statement.

The families share the same two-generator diagram at this size. Reporting
them as four unrelated failures would overstate the evidence. Larger
encodings, modified whirls, repeated coordinate schedules, and a theory
of the guarded action itself remain outside the experiment.

## 4. Reproduction and decision

```sh
python3 whirling_recognition.py > results/round53-whirling-recognition.json
.venv/bin/python -m pytest -q test_whirling_recognition.py -W error
```

The recorded audit checks 13,466 local factorization instances over all
Catalan states through n=8, and rejects all 32 n=3 schedules. The original
`r14d.c` factorization routine was separately compiled and called over the
same sizes: 13,466 checks, zero failures. The old long-orbit measurements
were not rerun. New tests compare the compiled fibre maps with literal
modular whirling, check the encodings against their intrinsic constraints,
and verify the explicit five-state certificate.

This round closes the stated recognition test. The next outside question
should describe **the already-known guarded/lazy modification** and ask
whether that exact action has been studied. Another generic suggestion to
try whirling, or another simulation of its rotating-frame defects, would
repeat prior work. No evidence here justifies a probability of success or
a general hardness claim for computing the canonical period.
