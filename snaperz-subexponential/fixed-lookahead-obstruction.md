# Fixed spatial lookahead leaves exponentially many temporal profiles

The [contact transfer](periodic-contact-transfer.md) represents a periodic
trajectory one spatial column at a time. Its first-row explosion survives
**every fixed depth of exact spatial lookahead**. This includes joint
checks of entire time circles, not just a fixed number of time steps.

There is also a rooted version: at supplied period `2 p_n`, exponentially
many profiles pass fixed-depth lookahead, visit the width-n root at the
specified phase, and have primitive temporal period `2 p_n`. None is a
complete width-n trajectory. Thus a root marker alone does not repair
this explicit-profile construction on all supplied-period inputs.

This is a representation/construction obstruction. It is not a lower
bound for computing the scalar `p_n`, and it does not assume exponential
growth of `p_n`.

## 1. The excluded construction

Fix an integer `k>=1`, independently of n and the supplied period t.
A temporal prefix strip consists of periodic rows

    (x_1(s), ..., x_k(s); b(s)),       0 <= s < t.

The first k cells are retained; b supplies the right neighbor for their
last gate. A valid strip satisfies:

1. Applying the k ordinary gates to a row gives the first k cells of
   the next row. The next value of b is external and need not follow its
   own gate equation.
2. Every prefix of the displayed row has nonnegative Catalan surplus.
3. For each cut j<=k, its surplus attains zero somewhere in the circle.

These are exact witnesses for k nonterminal contact-transfer columns,
including the next-prefix inequality at the final cut. Temporal closure
and all correlations among the retained columns are imposed jointly.
When an ambient width n is supplied, we additionally impose that each
displayed row extends to some Catalan state of width n.

The excluded construction explicitly retains every first-column profile
that has such a witness, optionally identifying time rotations. Equivalently,
it prunes by failure of a bounded number of future spatial columns, then
materializes the surviving profiles. Increasing the fixed number of
columns, or chaining arbitrarily many tests sound for this same strip
relation, does not escape the theorem.

This does not cover symbolic sets of profiles, a depth growing with n,
global suffix feasibility, or additional restrictions not implied by the
strip relation. In particular, a proof about the entire remaining suffix
can reject a strip even when all its displayed equations hold. The
[terminal-forcing rule](contact-profile-obstruction.md) remains useful;
it does not give a general size bound for this stronger lookahead relation.

## 2. Two interchangeable temporal blocks

Let O_m=1^m and let p_m be its canonical period. For any m>=k+1, follow
the full canonical cycle from O_m and retain its first k+1 cells in each
row. This gives a valid prefix loop of length p_m, starting and ending
with the same displayed state 1^(k+1).

Every cut j<=k has contact at this common endpoint. The last checked
gate has its actual right neighbor because m>=k+1.

Take u=k+1, v=k+2 and

    L = lcm(p_u, p_v).

Repeat each projected loop to length L, obtaining blocks B_0 and B_1.
Their head histories differ: B_1 contains head v when its full reference
cycle visits R_v, whereas B_0 has head at most u.

For every binary word w of length r, concatenate the corresponding
blocks. All equations survive the joins because the retained k+1 cells
agree there. Every cut still has contact. The resulting `2^r` head
histories are distinct: the blocks have equal length and are different.

For a head history h beginning at 1, its first-cut flux

    f(s) = h(s) - h(s+1)

recovers h uniquely. Hence the first-column profiles are also distinct.
At period t=rL there are at least `2^r/t` time-rotation classes.
No assertion that mixed blocks admit a complete spatial suffix is used.

## 3. Padding to every sufficiently large canonical period

The previous argument only supplies multiples of L. A finite padding
bank removes that restriction for the canonical periods without assuming
any conjecture about their arithmetic.

Define

    d = gcd {p_m : m>=k+1}.

A finite subset of these periods already has gcd d: successive gcds are
decreasing positive divisors and eventually stabilize. Include p_u and
p_v in this finite bank. Let M be its largest reference width.

There is a constant C such that every multiple of d at least C is a
nonnegative integer combination of the bank periods. Here is an
elementary construction. Divide the periods by d and let a be their
minimum. Their residues generate all of Z/aZ. For each residue rho,
choose a nonnegative combination of total D_rho with that residue.
Set C=d max D_rho. Any larger multiple of d is the appropriate residue
representative plus a nonnegative multiple of d*a.

For n>=k+1, t=p_n is divisible by d, as is L. Once t>=C, put

    r = floor((t-C)/L),        s = t-rL.

Then C<=s<C+L and s is a multiple of d. Choose one fixed padding word
of projected bank loops with total duration s. Prefix this word by any
r binary blocks B_0/B_1. This gives `2^r` valid strips of period t.
The padding is identical for all choices, so injectivity is unchanged.

All rows come from a fixed finite bank of widths at most M. For n>M,
each displayed row extends to a width-n Catalan state: take its original
full reference row and append the root R_(n-m). This is a pointwise
extension, not a consistent dynamical suffix.

Consequently, for each fixed k and all sufficiently large n, at t=p_n
there are

    2^floor((p_n-C)/L) / p_n = exp(Omega_k(p_n))

rotation classes passing this exact k-column test and the ambient mass
bound. Since p_n>=n, this is also exp(Omega_k(n)). These strips have
bounded head values and do not meet a width-n root marker. The next
construction addresses that limitation at a different supplied period.

The finite-bank stabilization argument establishes existence of constants;
it does not provide an algorithm that recognizes the eventual gcd. A
particular supplied finite bank gives an effective padding certificate
for every period divisible by that bank's gcd. Gcd one is sufficient
for all large periods, but is not assumed in the theorem.

## 4. Rooted, primitive false positives at period 2 p_n

Let n>M and set t=p_n large enough for the preceding construction.
First use the actual projected width-n canonical loop, of length t.
Then append any of the `2^r` variable strips of length t. All blocks
start and end at the displayed all-one state, so the result is a valid
k-column strip of length 2t. Its rows have the same width-n extension
property as before.

The width-n reference loop visits head n exactly once: total mass n
makes that state uniquely R_n, and the reference loop is primitive.
Every appended bank row has head at most M<n. Thus the combined head
history has **exactly one occurrence of n**. Rotate every strip by the
same reference phase to put this occurrence at time zero.

At time zero the displayed prefix is (n,0,...,0). Its mass already
forces every undisplayed cell to be zero too. These are therefore
width-specific root-anchored candidates, not just candidates matching
a weaker head-color test.

A periodic word with a symbol occurring exactly once is primitive.
Thus the head words have primitive period 2t. Their flux words are
primitive too: a shorter flux period would have sum zero over that
period and would force the same shorter head period. Distinct anchored
words cannot be time rotations of one another, since their unique
maximum is at the same phase.

It follows that there are at least

    2^floor((p_n-C)/L) = exp(Omega_k(n))

distinct, primitive first-column profiles at supplied period 2p_n,
even after rotation identification and exact k-column root-anchored
lookahead. All are false positives for complete width-n dynamics:
determinism from R_n forces the actual p_n-cycle repeated twice, with
two root visits, whereas every constructed word has one.

This rules out a subexponential worst-case guarantee for the stated
explicit-profile feasibility constructor even when it incorporates the
root marker and rejects nonprimitive temporal words. It does not show
that a canonical counting algorithm must query period 2p_n, enumerate
these profiles, or represent failed candidates explicitly. In particular,
it is not an impossibility theorem for all rooted periodic algorithms.

## 5. Research consequence

Fixed-depth exact lookahead can improve individual instances but cannot
bound the size of a general explicit frontier constructor. The remaining
constructive routes need either a representation that counts many profiles
together, an increasing spatial depth with controlled cost, or genuinely
global canonical constraints. The exponential families above themselves
have a small concatenation description; their existence does not obstruct
such symbolic representations.

The later [symbolic suffix counter](symbolic-suffix-counting.md) implements
one such family contraction. It checks the entire remaining suffix in
exp(O(w)) times a polynomial in the supplied circuit size, where w is
that suffix's width. It rejects a stitched width-twenty family with
2^(10^100) members using fourteen suffix states. This is not a small-cost
repair when k is fixed and w=n-k grows linearly; its value depends on
constructing a useful prefix representation with a small remaining suffix.

The witnesses use paid reference cycles. They are lower-bound certificates,
not a method for obtaining an unknown canonical period or history.

## 6. Reproducible certificates

The [constructor](fixed_lookahead_obstruction.py) computes projected loops,
constructs a finite-bank padding certificate using shortest paths on
residues, and emits any selected rooted witness. Its verifier applies
the ordinary reference sweep to each displayed row, checks every retained
gate including temporal joins, and checks all contacts and ambient mass
bounds. It never treats a capped reference lap as a certificate.

The [audit](fixed_lookahead_audit.py) records seven families in
[the saved results](results/fixed-lookahead-obstruction.json), with three
selected choice words per family. For depth sixteen and width fifty it
uses bank widths 17,18,19, with periods 467,468,936. The two equal-length
blocks come from widths 18 and 19, so L=936; the bank gives C=218088.
Since p_50=439822, there are 236 independent binary blocks and therefore
2^236 distinct rooted profiles at period 879644. Each sampled profile
passes 14074304 local gate checks and has exactly one root-head visit.
The construction pays 441693 reference sweeps and 21583554 reference gates.

Five focused tests independently compare padding against coin reachability,
check all two-block choices at depths one through eight, and exhaust all
66 rooted choices in three smaller families. They verify primitive flux
periods, distinct time-rotation classes, nonunit bank gcds, and rejection
of invalid/capped inputs. Together with the existing contact-transfer,
coaccessibility, prefix-completion, and profile tests, **29 tests pass**.
The three source hashes in the saved audit match the checked files.

These finite checks validate the implementation. The exponential family
counts and the all-n fixed-depth conclusions follow from Sections 2--4;
the audit does not enumerate the large families or identify the eventual
gcd of the infinite period sequence.
