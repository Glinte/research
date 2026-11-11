# A nonnegative period clock supported on erasure delays

Let E_n be the erodible Catalan states of width n, and H(x) the time
to empty under G. Put H(empty)=0. For x in E_n define

    omega(x) = H(x)-H(x[:-1])   if x_last=1,
               0               otherwise.                 (1)

**Theorem.** This is a nonnegative integer statistic, and every ordinary
erodible cycle Q satisfies

    sum_(x in Q) omega(x) = |Q|.                           (2)

Thus its cycle average is exactly one. On the canonical cycle, its sum
is p_n. It can be much more sparsely supported than the terminal-one
indicator: at width 50 there are 71,672 terminal-one states, but only
three with positive weight. Their weights are 70,968, 366,482 and 2,372,
whose sum is 439,822.

This is an exact replacement for the period *readout*. It is not yet
a cheap way to find the positive-weight states or compute their weights.
Zero weight does not mean zero elapsed physical time. The first-return
map on these states and the parity of the skipped terminal visits
remain necessary for a complete counter.

## 1. The clock identity

The erodible domain is invariant under A, and appending or removing a
terminal one preserves erodibility. Hence every H in (1) is finite.
Since x[:-1] is a balanced prefix of x, prefix coupling gives
H(x[:-1])<=H(x); this proves nonnegativity.

Write y=A(x). If y_last=0, G(x)=y and H(x)=1+H(y). If y_last=1,
write y=u||1. Then G(x)=u and H(x)=1+H(u). In both cases,

    1 = H(x)-H(Ax)+omega(Ax).                             (3)

Summing around an ordinary cycle cancels the H terms and proves (2).
The same formula works on all erodible cycles, not just the canonical
one. The nonnegative weight is supported on a smaller section

    S_n^+ = {x in E_n : x_last=1 and H(x)>H(x[:-1])}.

Every erodible cycle meets S_n^+, since its positive length is the sum
of its weights.

For a partial interval the potential correction must be retained:

    t = H(x)-H(A^t x)+sum_(j=1..t) omega(A^j x).           (4)

In particular the individual omega values are not ordinary return
durations between successive positive-weight states. Their total is
the correct period only after closing the cycle.

## 2. Structural facts about the support

First, for n>=2, if x=u||1 and A(x) also ends in one, then omega(x)=0.
The final coordinate of A(u) is zero or one. If it is one, the boundary
gate against the appended one sets the full terminal coordinate to
zero. Otherwise it is zero, the boundary gate is idle, and

    G(x)=A(u)=G(u).

In the latter case the two erasure trajectories merge in one step, so
H(x)=H(u). Therefore positive weights occur only at the ends of positive
terminal runs. The converse is false: at width 18 there are 218 such
run ends, but only one positive weight.
At n=1 the unique state instead has weight one and is fixed; the
run-end statement does not apply to that exceptional one-cell case.

Second, let h=H(u), and put z=G^h(u||1). Prefix monotonicity gives
H(u||1)>=h. The erasure clock then satisfies

    omega(u||1) = H(z).                                  (5)

Consequently the weight is positive exactly when the appended state
still survives after its prefix has completely erased. If the weight
is zero, the two trajectories have coalesced by that time; if positive,
the residual eroder z accounts for the entire weight. This describes
the support exactly, but computing h and z still has a cost.

Third, for n>=3, every positive residual in (5) starts with

    z=(a,0,0,...), a>=3,
    omega(u||1)>=5.                                      (5a)

To prove this, h=H(u)>=2. Exactly two ticks before u empties, its
state is (2,0): it has remaining erasure time two, hence width at
most two; the one-cell state takes one tick, and (1,1) takes three.
If the full
trajectory has positive delay, it has not coalesced with this prefix.
Its state at that time is therefore (2,0,b,...) with b>=1, by the
Catalan condition on the remaining balanced suffix. The next two
sweeps leave first three coordinates (1,b+1,0), then (b+2,0,0).
Terminal deletion cannot remove any of those three cells.

If a=3, the balanced prefix R_3 has erasure time five, so H(z)>=5.
If a>=4, either |z|>=5 and H(z)>=|z|>=5, or z=R_4 and H(z)=6.
This proves (5a), and consequently every erodible width-n cycle Q,
for n>=3, has

    |Q intersect S_n^+| <= floor(|Q|/5).                  (5b)

The bound is sharp already at width three. Positive weights need not
be at least the input width: x=(1,1,2,1,0,1) has H(x)=13,
H(x[:-1])=8, and residual R_3. This is only a constant-factor support
bound; it does not explain the much greater observed sparsity.

## 3. The distinguished canonical contribution and the period excess

Let U_0=empty and U_m=A_m^-1(U_(m-1)||1). Then G(U_m)=U_(m-1), so
H(U_m)=m. Conversely, H(x)>=m for every x in E_m, because at most one
cell is removed per tick. Equality requires a deletion at every tick;
reversing those steps recovers U_m uniquely.

The established [inverse root-cone identity](deletion-code-counting.md) gives

    U_n=A_n^-n R_n,
    J_n=U_(n-1)||1=A_n^(-(n-1)) R_n.

The first n-1 positive steps from J_n to R_n have terminal zero, so G
and A agree during that interval. Therefore

    H(J_n)=n-1+H(R_n),
    omega(J_n)=H(R_n).                                   (6)

For n=1 the same conclusion holds directly. J_n has a polynomial-time
constructor from the inverse gates; it is not located by traversing
the canonical orbit. Equations (2) and (6) yield

    p_n = H(R_n)
          + sum_(x canonical, x != J_n) omega(x).         (7)

This gives an exact nonnegative decomposition of the excess over the
known root-erasure lower bound. In particular,

    p_n=H(R_n)  iff  J_n is the only positive-weight
                       state on the canonical cycle.    (8)

The statement does not supply a fast test of that uniqueness. Also,
computing the known state's weight H(R_n) still requires its erasure
clock or another proved way to obtain it.

## 4. Evaluating the statistic without erasing every full-width state

Suppose s and s' are consecutive terminal-one states on an erodible
ordinary cycle, separated by tau positive sweeps. The first deletion
of s occurs at that next section visit and leaves u'=s'[:-1]. Hence

    H(s)=tau+H(u'),
    omega(s)=tau+H(u')-H(s[:-1]).                         (9)

An audit can therefore compute all weights from one literal section
lap and erasure clocks of the smaller prefixes. It need not separately
erase every n-cell state. The gap traversal and all prefix erasures
must still be charged. A memoized prefix classifier is a discovery
evaluator, not a free H oracle.

At width 50, starting the phase at O_50, the positive states occur at
phases 434, 73086 and 439724. The last is J_50. Equation (9) gives:

| Phase | Next section gap | H(s[:-1]) | H(s'[:-1]) | omega(s) |
| ---: | ---: | ---: | ---: | ---: |
| 434 | 1402 | 1889 | 71455 | 70968 |
| 73086 | 293552 | 205 | 73135 | 366482 |
| 439724 | 98 | 49 | 2323 | 2372 |

The next section states in this table need not have positive weight.
The corresponding residuals in (5) have widths 48,50,50; the last is
R_50. The first two are exactly the width-48 and width-50 states in the
earlier [long-wait audit](results/deletion-job-scope.json), including
every coordinate. Thus even this three-term decomposition still contains
the same hard erasure job at the original width. It does not reduce every
term's dimension.

## 5. What a complete sparse-section counter would need

A constructor could count the canonical period by enumerating only
the positive section, summing its omega weights, and stopping on the
first return to J_n. To recover the physical pulse count it must also
retain the parity of the number of ordinary terminal-one visits between
successive positive-section states. The parity of the number of positive
states is insufficient: at width three it is one, while v_3=2.

The constructor must actually find those successors and their skipped
visit parities, certify the support tests, and pay for every H query.
An oracle for those tasks is not supplied by (3). A bounded number of
positive weights in a finite experiment does not prove an all-n bound.

The useful new target is a constructive rule for these positive erasure
delays, including the residual state in (5). The theorem concentrates
the exact period weight on them; it does not by itself remove the long
waits already isolated by the lazy deletion counter.

## 6. Verification and construction cost

The implementation is [erasure_marginal_clock.py](erasure_marginal_clock.py).
Its discovery procedure streams a complete ordinary lap, memoizes prefix
erasure clocks, and stores the positive events. Each event retains both
its weight and the actual number of sweeps and terminal visits to the
next positive event. A sweep or state-budget exhaustion returns an
incomplete record without a period or pulse count.

Seven tests check the local identity, unique minimum eroder, residual
identity and shape, canonical root contribution, parity, and incomplete-run
behavior. All twenty-seven tests pass when combined with the balanced-prefix,
all-one-erasure, and eroding-prefix suites. The [charged audit](results/erasure-marginal-clock.json)
checks all 23,713 Catalan states through width ten: their 7,461 erodible
states form 117 cycles, each with nonnegative weights summing to its
length. Every positive residual in this domain is also constructed and
checked, including its head restriction and the five-sweep bound at
widths at least three. It compares the canonical result at widths 1--40 and 50 with
a separate in-place scalar implementation using the midpoint definition.

| n | p_n | Terminal-one visits | Positive weights |
| ---: | ---: | ---: | ---: |
| 3 | 5 | 2 | 1 |
| 16 | 466 | 2 | 2 |
| 18 | 468 | 218 | 1 |
| 35 | 201661 | 56320 | 32 |
| 50 | 439822 | 71672 | 3 |

The canonical discovery runs take 2,022,961 ordinary sweeps and
1,195,216 memoized prefix-erasure sweeps. Their gate counts are
78,199,208 and 41,786,793, respectively, with another 11,056 inverse
gates to construct the distinguished states. Independent midpoint
checks take 2,924,722 sweeps and 113,640,768 gates. These are separate
construction and validation costs, not a speedup claim.

At width 50 alone, discovery takes 439,822 ordinary sweeps and 288,338
prefix-erasure sweeps, storing 288,339 erasure states. Constructing
the three residuals takes another 2,143 sweeps, in addition to 2,143
sweeps for their independently evaluated prefix clocks. Scalar erasure
of the residuals takes 439,822 sweeps in total and verifies all three
weights. The audit also compares their endpoints with the saved jobs
and retains source and fixture hashes. Reproduce it with:

```sh
python -m unittest test_erasure_marginal_clock test_balanced_prefix_erasures test_all_one_erasure test_eroding_prefix
python erasure_marginal_audit.py results/erasure-marginal-clock.json
```
