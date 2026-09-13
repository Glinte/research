# Recognizing a Catalan permutation and computing its canonical return

Review draft, 14 September 2026. This packet was prepared with AI assistance.
No external expert has reviewed it. Novelty and general computational hardness
are not established. The name “Snaperz” identifies the originating piston
mechanism, not a claim that this is a recognized mathematical problem.

## The exact problem

For n>=1, let

    C_n = {x in Z_(>=0)^n : sum(x)=n,
           x_0+...+x_(k-1) >= k for 1<=k<=n}.

These are Catalan objects: x encodes the Dyck word
U^(x_0) D U^(x_1) D ... U^(x_(n-1)) D. In particular
|C_n| = binom(2n,n)/(n+1).

On adjacent coordinates apply

    G(0,b) = (0,b),
    G(1,b) = (b+1,0),
    G(a,b) = (a-1,b+1)  if a>=2.

Let G_i act on coordinates i,i+1, and set

    A_n = G_(n-2) o ... o G_1 o G_0.

Thus a sweep visits gates from left to right, with each gate reading the
updated state. At n=1 the sweep is the identity. Each G_i permutes C_n:
with the other coordinates fixed, positive left occupancies cycle through
1,...,a+b, and a permitted zero left occupancy is fixed. Only one prefix
sum changes, and the prefix constraint permits exactly these cases.

Put R_n=(n,0,...,0) and

    p_n = min{t>0 : A_n^t(R_n)=R_n}.

**Recognition question:** is this precise family of permutations, or its
canonical orbit, already studied under another encoding or name?

**Algorithmic question:** can an exact, uniform algorithm compute the
physical count T_n below from n alone in exp(o(n)) bit operations?
Computing p_n in that time is a central intermediate target. The size
parameter is n; this is not a subexponential-in-log(n) requirement.
Arbitrary starting states are not part of the requested input.

The project's pulse reduction is

    epsilon_n = 1 if p_n is even and (A_n^(p_n/2)(R_n))_(n-1)>0;
                0 otherwise,
    T_n = (1+epsilon_n)*p_n - (n-1).

The origin is a drive period of 12 game ticks; that physical period is
different from p_n. The supplied data cover other drive periods too, but
this question concerns only the displayed model. The reduction is part of
the project's theory, not a new result certified by this review packet.
The standalone checker compares it to the separate block-containing pulse
model on small lengths. The period question is meaningful independently
of this physical interpretation.

Since p_n<=|C_n|<4^n, the output has O(n) bits. Scalar simulation takes
O(n*p_n) local gate operations and O(n log n) working bits, with a second
half-lap when the midpoint is required. An exponential upper bound on the
state space or long measured orbits does not prove exponential hardness.

## Fingerprints for recognition

| n | 1 | 2 | 3 | 4 | 5 | 6 | 7 | 8 | 9 | 10 | 11 | 12 |
| --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- | --- |
| p_n | 1 | 2 | 5 | 6 | 13 | 14 | 28 | 30 | 31 | 32 | 64 | 34 |
| epsilon_n | 0 | 1 | 0 | 1 | 0 | 1 | 0 | 0 | 0 | 0 | 0 | 1 |
| T_n | 1 | 3 | 3 | 9 | 9 | 23 | 22 | 23 | 23 | 23 | 54 | 57 |

At n=3 the root cycle is

    300 -> 210 -> 111 -> 201 -> 120 -> 300.

At n=4 the entire permutation has cycle lengths 6,5,3. These are useful
tests of a proposed conjugacy; sharing the Catalan state count is not enough.
For another equivalent description set s_0=0,
s_i=sum_(j=0)^(i-1) x_j, and s_n=n. Gate G_(i-1) updates only s_i:

    s_i stays fixed            if s_i=s_(i-1);
    s_i becomes s_(i+1)        if s_i=s_(i-1)+1;
    s_i decreases by one       otherwise.

Here neighbors have their current values. In a slack coordinate fibre
this fixes the bottom value and cycles the positive differences. This
differs from ordinary whirling on the whole legal coordinate fibre; see
[the definition-level comparison](literature.md).
The project already studied its exact guarded-swap factorization and
rotating-frame defects in Round 14. The recognition question concerns
that modified action; ordinary winching is not a newly proposed approach.

## Results worth reviewing first

The [proof appendix](proofs.md) gives precise hypotheses and arguments.

1. Distinct Catalan states have different complete branch itineraries
   within 2n-3 sweeps. Consequently an ordinary binary straight-line
   grammar for a canonical return word needs Omega(p_n/n^2) rules.
2. A reusable fixed-entry, single-exit binary rotor gadget implementing
   isolated positive pair gates for all masses through B requires
   Omega(B) reachable switches. This follows from a common-period theorem.
3. Two charge arguments exclude specific ways of separating data storage
   from control. They apply to their stated interfaces, not to all rotor
   simulations. The strongest finite search likewise concerns one template.
4. Exact marked-edge counts reduce to ARRIVAL decisions with only a
   constant treewidth increase. A faithful small-width Snaperz encoding
   is still missing; there is no complete reduction or fast algorithm.

We have no general exp(O(n))-versus-exp(o(n)) lower bound and no established
hardness reduction for the length-only canonical family. Several failed
experiments are variations of the same representation and should not be
counted as independent evidence of deep hardness.

## The requested first response

The most useful initial review would identify an existing dynamical model,
a relevant theorem whose hypotheses actually match, or a flaw in the
itinerary/common-period arguments. A pointer or a counterexample is enough;
the initial request is not to solve the whole counting problem or audit the
entire experimental history. A hardness result for arbitrary initial states
would need a separate argument before applying it to this canonical family.

Run `python3 check.py` from this packet to reproduce its small fingerprints
and definition checks using only the Python standard library.
