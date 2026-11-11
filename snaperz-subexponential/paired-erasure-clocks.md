# Exact paired erasure and clock parity on the even sector

Let x be an erodible Catalan state of even width n=2m in the established
alternating sector S_0 union S_1. In S_0 aligned pairs are good; in S_1
the head is positive and even, the last coordinate is zero, and staggered
pairs are good. Here (a,b) is good when a=0 and b is even, or both a,b
are odd. The ordinary sweep exchanges the sectors. Put sigma=x_0 mod 2.

**Theorem.** If C(x)=(d_1,...,d_(2m)) is its deletion code, then

    d_(2i)=d_(2i-1)+1,                1<=i<=m,
    d_j = j+sigma (mod 2),            1<=j<=2m,
    H(x) = sigma (mod 2).                              (1)

In particular every gap after the first arrival is even, and every gap
between the two members of a deletion pair is zero. These are exact
residue rules, evaluated from the sector phase without computing the
erasure trajectory. Erodibility remains a promise; the parity rule does
not assert that an arbitrary sector state is erodible.

## 1. Why erasure events pair up

The head of an S_0 Catalan state is odd, and the head of an S_1 state
is even. Every balanced prefix of an S_1 state has even length: at an
odd cut its mass is the even head plus complete good-pair masses, hence
is even and cannot equal the odd cut length.

Track the eroding prefix inside the ordinary trajectory. A first
deletion from an even prefix leaves an odd balanced prefix. The full
ordinary state must therefore be in S_0 at that tick. One tick later
the full state lies in S_1, which has no odd balanced prefix, so the
retained prefix must delete another cell. The two deletions are adjacent.
Repeating from the remaining even prefix proves the pairing. The first
tick of each pair is an odd-head phase, yielding d_(2i-1)+sigma odd;
the second tick has the opposite parity. This proves (1).

There is also a direct proof of the final parity: immediately before
emptying, the eroding prefix is (1). The full ordinary state then has
odd head. Since head parity alternates every sweep, H(x)=x_0 mod 2.

Two all-width consequences cover the standard initial states:

    H(O_n) is odd,   H(R_n)=n (mod 2),                 n>=1.

For even n, O_n lies in S_0, so its erasure time is odd. For m>=1,
G(O_(2m+1))=G(O_(2m))=(2,0)^m. The odd all-one source deletes at
the first tick, while the even source does not, giving the exact code
identity

    C(O_(2m+1))=(1) followed by C(O_(2m)).

They have equal erasure times. The one-cell case is direct. Finally,
H(R_n)=n-1+H(O_(n-1)) for n>=2, and H(R_1)=1, proving the root parity.
This does not determine the parity of an odd-width canonical period.

## 2. A closed paired erasure map

Normalize to S_1 by setting xbar=A^sigma x. If sigma=1, this first
sweep has terminal zero and causes no deletion. Write K=A^2 on S_1,
and allow the empty state as a fixed point. Define

    Gamma(y) = K(y) with its final (2,0) removed,
                  if K(y) ends in (2,0);
               K(y), otherwise.                        (2)

**Theorem.** Gamma(y)=G^2(y) for every S_1 state. It preserves the
union of S_1 domains over even widths, with a drop of either zero or
two cells at each step.

To prove this, if the first sweep has terminal zero, neither of the
two sweeps deletes: the second ordinary image is in S_1 and ends in
zero. If the first sweep has terminal one, it has the form w||1||1,
where w is a balanced S_0 prefix, possibly empty. Its next ordinary
image is A(w)||(2,0), because A(w) ends in zero. Erasing the two
terminal cells instead leaves A(w). Conversely, an ordinary second
image ending in (2,0) has an inverse-sweep predecessor ending in one,
as is seen at the last inverse gate. Thus the terminal-pair test in
(2) is exactly the first deletion test.

Removing (2,0) from an S_1 state leaves S_1 or empty. For a nonempty
remainder, the preceding coordinate must be zero because its staggered
pair with the 2 is good. This also proves closure directly.

If e_1<...<e_m are the Gamma deletion times of xbar, then

    d_(2i-1)=sigma+2e_i-1,
    d_(2i)  =sigma+2e_i,
    H(x)=sigma+2H_Gamma(xbar).                          (3)

This is an exact compressed code with m events. It does not compute
the unknown e_i merely by dividing a known formula by two.

## 3. The completion assembler closes on paired arrivals

Put R_2=(2,0). The growing closed suffix from the
[completion assembly theorem](completion-from-deletion-code.md) receives
its cells in adjacent pairs. After normalization, each gap between pairs
has even length. The suffix is in S_1 at each completed pair.

For every such suffix z, including empty, two consecutive singleton
arrivals satisfy

    A(1 || A(1 || z)) = A^2(R_2 || z)=K(R_2 || z).       (4)

Indeed A(R_2||z)=1||A(1||z): the first gate sends (2,0) to (1,1),
and its second singleton becomes the leftmost input of the suffix.
Applying the next sweep proves (4). Prepending R_2 preserves S_1.

Consequently the completion can be assembled from the paired code by
ordinary K powers and the arrival operation z -> K(R_2||z). For
e_0=0 and gamma_i=e_i-e_(i-1)-1, the recurrence is

    z_0=empty,
    z_i=K(R_2 || K^gamma_i(z_(i-1))).                   (5)

Its physical clock is sigma+2e_m. On a K step, only the intermediate
S_0 state can have terminal one; the final S_1 state has terminal zero.
Summing that intermediate bit over every gap and arrival in (5) gives
the full completion terminal count. The initial normalization sweep,
when present, contributes zero.

The final endpoint is again in S_1. In particular the even canonical
completion counter starts at R_(2m) in S_1 and stays there at every
completion. It needs only the paired clock data, while retaining the
same expensive waiting-time problem in Gamma.

### 3.1 A sharper conditional assembly bound

The closure also improves the earlier 2^n poly(n) assembly bound on this
domain. Put

    F_k = binom(3k,k)/(2k+1),    F_0=1,
    alpha=27/4.

After k paired deletions, the remaining eroder is an S_1 state of width
2(m-k). Until its next deletion, Gamma agrees with the permutation K.
Its first positive deletion therefore occurs within at most F_(m-k)
paired steps: otherwise its K cycle would contain no deletion event,
contradicting erodibility. Thus

    gamma_(k+1) <= F_(m-k)-1.                         (6)

The assembled suffix is in S_1 at width 2k, and its K period P is at
most F_k. Its ordinary A period is exactly 2P, since A exchanges the
two disjoint sectors. Paid ordinary-cycle discovery for an even power
2 gamma uses at most min(2 gamma,4P-2) literal sweeps: both the requested
power and the remainder after complete periods are even. Consequently
the existing paired assembler, without a new power oracle, uses at most

    2m^2 + sum_(k=1..m-1) (2k-1)
              min(2(F_(m-k)-1), 4F_k-2)               (7)

local gates. Here 2m^2 is the exact gate count for the m paired arrivals;
the first empty-suffix wait has no gates.

The elementary binomial bound F_k<=alpha^k and a geometric sum on either
side of k=m/2 give

    O(n alpha^floor(n/4)+n^2) local gates,
    (27/4)^(n/4) poly(n) bit work.                    (8)

The exponential base in physical width is (27/4)^(1/4), approximately
1.612. All supplied valid clock coordinates have O(n) bits, because (6)
also gives H(x)<=sigma+2 sum_(j=1..m) F_j. Arithmetic on event times and
terminal counts therefore adds only polynomial factors.

This is a stricter bound for assembling one completion from a valid
even-sector deletion code. It neither constructs that code nor bounds
the number of completion queries in a full canonical count. Arbitrary
paired arrival schedules remain evaluable, but need not obey (6).

## 4. Scope and relation to the older even-length reduction

The even sector and its K=A^2 ternary-tree/Fuss–Catalan description are
already in [the research ledger](notes.md#39-even-lengths). They are not
new here. The new statements are the paired deletion code, the exact
erasure closure (2), and its weighted completion assembly (5).

This does not identify K with an ordinary Snaperz sweep on m cells.
Already at physical width four, its canonical period is three, whereas
the ordinary width-two period is two. The changed state domain and map
must be retained in any recursive construction. The sector contains
exponentially many Fuss–Catalan states, so halving the event count alone
does not provide a subexponential bound.

The parity rule also has limited scope. At width three, the canonical
state (2,0,1) has H=7, whose parity differs from its head. Inside the
even canonical sector, equal heads do not fix the next clock bit:
(2,1,1,1,1,0) and (2,0,2,0,2,0) have H=10 and H=8. Thus (1) is not
a formula for H modulo four, or for the required larger adaptive
suffix-period residues. A new construction must resolve those remaining
paired times, not treat the one-bit phase rule as a complete oracle.

## 5. Implementation and independent checks

[paired_erasure_clocks.py](paired_erasure_clocks.py) provides the promised
erasure-parity query, paired erasure, code conversion, and the weighted
paired assembler. Sector and Catalan validation take a linear coordinate
scan; once the promised domain is known, the parity evaluation reads only
the head. No orbit or erasure trajectory is used for that query.

The paired-code evaluator normalizes the phase and then evaluates two
ordinary sweeps per Gamma step. It has an explicit paired-step cap and
returns no erasure clock when the cap is reached. Its completed audit
records retain both the paired code and the decoded ordinary code for
comparison. The paired assembler also has a physical-sweep budget and
charges the cycle discovery used by every suffix power. It records the
full physical clock, including a possible one-tick normalization offset.

Six new tests cover both sectors, arbitrary supplied pair schedules,
the scope examples, caps, input validation, and the root/all-one
corollaries. All 45 tests pass with the preceding six suites. The
[audit](results/paired-erasure-clocks.json) enumerates 226,386 Catalan
states at even widths through twelve to obtain the complete sector
domains. Their 3,544 states include 1,772 staggered states, all checked
against two independently implemented scalar erasure steps. All 716
erodible sector states have their full code, clock residues, completion
endpoint, and terminal count checked. The sector sizes agree with the
already-known Fuss–Catalan numbers; no new counting formula is inferred.

The small finite-code checks use 27,958 physical paired-code sweeps and
217,328 gates. Paired assembly adds 13,896 sweeps and 70,560 gates.
Separate scalar ordinary and erasure references each use 27,958 sweeps,
with 293,536 and 213,346 gates, respectively. The transition-only checks,
classifier, and forty root/all-one controls retain separate work ledgers.

Six long controls use the three saved width-50 completion sources and
their immediate inverse-sweep predecessors. The predecessors cover the
opposite sector: they add one to every deletion time, preserve the
normalized paired code, and have the same completion endpoint and
terminal count. The paired-code construction takes 879,647 physical
sweeps and 41,457,335 gates; its assemblers use 8,092 sweeps and
213,812 gates. The three inverse constructors add 147 gates.

Thus the formulas settle the parity coordinates and halve the number of
event coordinates, while this implementation still replays the erasure
waiting time. The audit preserves source and input-fixture hashes and
does not infer a higher-modulus oracle from these results.

```sh
python -m unittest test_paired_erasure_clocks test_completion_from_code test_erasure_completion_counter test_erasure_marginal_clock test_balanced_prefix_erasures test_all_one_erasure test_eroding_prefix
python paired_erasure_audit.py results/paired-erasure-clocks.json
```
