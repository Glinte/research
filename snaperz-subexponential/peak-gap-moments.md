# What full Catalan growth would force at the right boundary

Write S_n for the [stopped basin](peak-gap-stopped.md) size, C_n for
the nth Catalan number, and

    P = sum_(r>=1) S_r / 4^r.

Here 1/2 < P < 1. The rows with all gaps zero or one contribute
1/2 and omit some basin rows. All nonempty Catalan rows contribute
one and include some nonbasin rows.

Consider the following probability law on **finite** rows. Draw
a basin row y of mass r with probability 4^(-r)/P for each y.
Use the ordinary lap of y to read the last particle's position
relative to its initial position, for all positive and negative times.

* For uniform Catalan rows as n tends to infinity, this is the limit
  law of the terminal motion on every fixed time interval.
* If limsup S_n^(1/n) = 4, the **same law** holds along an explicit
  sequence of probability mixtures of uniform basin rows with mass
  tending to infinity. In those mixtures the actual [last cut to make
  contact](mass-kernel-launch.md) leaves exactly this distribution of
  finite suffixes in the limit. The mean number of admissible launches
  per row tends to **1/P > 1**.
* Conversely, if the launch counts W_n satisfy
  limsup W_n/S_n < 1/P, the basin has growth strictly below four.
  No assumption on consecutive ratios or on polynomial corrections
  to exponential growth is needed.

This concerns a moving particle. The earlier [critical Catalan
mixture](terminal-boltzmann-law.md) concerns occupancy of the last
physical site, which can stay empty even when the last particle moves.
[Direct checks](peak_gap_moments_test.py) cover all Catalan rows through
mass eight at six horizons.

This isolates a problem with using only short observations to bound
launches. In the hypothetical full-growth mixtures, even after taking
an arbitrarily large **fixed** observation time, a mean of at least
1/P further sites would still be reachable. We give the exact formula
below. No assertion here requires or establishes full basin growth.

## A suffix over a fixed observation interval

Positions are numbered from zero. A cut makes contact on a row if
the gap across it is at most one. For T>=1 let A_(T,r) be the number
of mass-r rows with every cut making contact somewhere in the first
T rows, including time zero. These are basin rows. They have every
initial gap at most T, since the right particle is fixed until first
contact and the left one moves at most one site per step. Hence

    A_(T,r) <= 2^(r-1) (1+1/2+...+2^(-T))^(r-1).

Indeed the initial gaps sum to at most r-1. Thus the growth is
strictly below four at every fixed T. Put P_T=sum_r A_(T,r)/4^r.
Then P_1=1/2 and P_T increases to P.

In a row with an uncontacted cut, take the rightmost such cut c.
Write x for the first c particles, q for the next position and y
for the remaining r particles translated by -q. Through time T-1
the two sides evolve independently. Every cut of y has made contact.
In particular y is Catalan. To see the last statement, the maximal
positions over this interval, starting from zero, increase by at
most one per rank. At an active gap this is immediate. Until the
first contact the right particle is fixed, and if it moves left at
contact it ends tied with the preceding particle.

Let b(x) be the last position, B(x) its maximum on the full lap
and M_T(x) the maximum up to time T-1. The choices of q are exactly

    M_T(x)+2 <= q <= c                  on all Catalan rows,
    M_T(x)+2 <= q <= B(x)+1             on basin rows.

The lower bound keeps the cut free. The first upper bound is the
Catalan constraint at rank c+1, which suffices since y is Catalan.
For the second use the [one-particle extension](peak-gap-tree.md).
Projection supplies necessity. For sufficiency, the prefix through
q belongs to the basin. Its internal initial holes eventually fill
even with a suffix attached, since first activation of a zero under
inverse sweeps depends only on the prefix through that zero.
Within the suffix, every internal cut makes contact before time T,
so no initially empty interior site is permanently empty there either.

Write R_n for C_n or S_n, and H_(T,c) for the corresponding sum of
the numbers of choices of q over x, with H_(T,0)=1. This gives

    R_n = sum_(r=1..n) H_(T,n-r) A_(T,r).                    (1)

For each fixed y counted by A_(T,r) the number of occurrences as
this suffix is exactly H_(T,n-r). The last particle follows the
isolated motion of y up to translation. More generally, for any
statistic of that motion the generating series over the two classes,
divided by their respective nonempty counting series, are identical
as formal series. They both equal the statistic series over the
covered rows divided by the covered counting series.

## Moment averages that preserve shifts and suppress middle splits

Here are details of the limiting argument. Suppose s_n=S_n/4^n has
radius one. It is summable by comparison with C_n/4^n. We construct
positive averages

    L(f) = sum_(n>=1) n^k u^n f_n / Z,      Z=sum n^k u^n s_n,

along a sequence of pairs (k,u), with k>=1, 0<u<=1. Thus L(s)=1.
For any nonnegative f_n bounded by a constant times s_n+s_(n+1)
we have the following properties.

1. L(f) stays bounded. Exponentially decreasing sequences have
   average tending to zero. A fixed integer shift of f changes its
   average by o(1), with out-of-range terms set to zero.
2. In L applied to a convolution sum over c+r=n with summands
   bounded by a constant times (s_c+s_(c+1)) s_r, the terms with
   both c and r larger than K have vanishing contribution as first
   the averaging sequence and then K tend to infinity.

For the proof put B_j(u)=sum n^j u^n s_n / j!. If some B_j(1) is
infinite, take the first such j as k, and let u tend to one from
below. Then Z diverges. All positive splits of k have

    sum_(i=1..k-1) B_i(u) B_(k-i)(u) / B_k(u) -> 0.          (2)

If instead all moments are finite, use u=1 and take k at successive
strict records of D_k=(k² B_k(1))^(1/k). These records go to
infinity, since any positive radius for the B_j series would imply
a finite exponential moment for s. In (2) each summand is bounded by

    k² / (i² (k-i)²).

This is summable uniformly away from the ends, and each fixed i or
fixed k-i gives a term tending to zero by the record condition.
This proves (2) in either case.

For boundedness, the moment of s_(n+1) is at most 1/u times that
of s_n. In the fixed-k case normalized mass on any fixed finite
set vanishes, and shifts preserve the weights asymptotically on
the tail. In the growing-k case, for any fixed a the portion
n<=a k, even with either weight shifted by a fixed number of
indices, is negligible. Indeed Z=k! D_k^k/k² and the numerator
there is at most a constant times (a k+O(1))^k. On n>a k the
ratios of shifted weights differ from one by O(1/a) for large a.
An exponentially decreasing sequence has jth moment divided by j!
at most exponential in j, proving the remaining claim in part 1.

Finally expand (c+r)^k by the binomial theorem. The mixed terms
are negligible by (2), also for s_(c+1) by the same 1/u bound.
In the pure terms one factor carries no power. Its summable tail
above K tends to zero and the other factor has bounded normalized
moment. This proves part 2.

## The last joining cut

Consider the [launch decomposition](mass-kernel-launch.md). Write
F for the least t with all cuts covered at times 0 through t. A
nontrivial row splits at the rightmost last cut. Its prefix x and
head q form a launch with first meeting time tau>=max(1,F(x)),
and its translated suffix y is a basin row with F(y)<tau.
Conversely all these choices are valid. Write w_c=W_c/4^c.
By one-particle extension, w_c<=4s_(c+1). The contribution with
c+r=n is at most w_c s_r after dividing by 4^n.

For fixed c, tau is bounded by 4^c. Hence these terms have
exponentially small averages, by the bound on A_(T,r) at fixed T.
For fixed r and a specified basin row y, all launches are allowed
except possibly those with tau<=F(y), which force F(x)<=F(y).
There are at most c choices of q per such x. Again the error is
exponentially small. Thus the probability of y under the averages
is 4^(-r) L(w)+o(1), by shift invariance. The trivial rows with
F=0 have vanishing probability too.

Part 2 of the moment argument excludes loss to splits with both
parts large. Summing and taking limits gives

    L(w) -> 1/P,            Pr(suffix = y) -> 4^(-r)/P.        (3)

The mixtures in the theorem put probability n^k u^n s_n/Z on mass
n, then choose a uniform basin row. They escape every bounded mass
range. Thus (3) also proves the stated sufficient condition for
strictly smaller growth. With probability tending to one the first
meeting has not occurred in any fixed observation interval. This
proves the motion claim forward in time. Stationarity of the
uniform laws on each lap gives the claim for two-sided intervals.

## Fixed windows and the Catalan comparison

For basin rows apply part 1 to (1), with h_c=H_(T,c)/4^c for
c>=1. We have h_c<=4s_(c+1). Part 2 excludes middle splits, and
bounded c contributes negligibly. Thus L(h) tends to 1/P_T.
Equivalently the limiting probability of each fixed suffix y
covered in the first T rows is 4^(-r)/P_T.

For the Catalan case the all-n limit can be obtained without
moment averages. We include the details to justify the fixed-window
statement at the start. In the tree of Catalan rows, extensions at
each step can place the new particle at any q from b through c.
For current slack d=c-1-b, the new value of the slack ranges from 0 to d+1. Consequently
the probability of slack d at mass n tends to (d+1)/2^(d+2). Indeed
the count is

    binom(2n-2-d,n-1) - binom(2n-2-d,n)

by the ballot count for paths ending in exactly d+1 down steps,
or directly by the extension recurrence. For each fixed d and
each fixed list of subsequent gap increments the limiting
probability exists, by C_(n-j)/C_n -> 4^(-j). The displayed
probabilities sum to one, so the joint law of any fixed number
of final gaps converges.

Use inverse sweeps to observe the terminal motion. For a fixed
number of inverse steps its relative positions are determined by
a bounded neighborhood of the last occupied site. The inverse has
radius one and the last site moves at most one per step. To justify
using finitely many final gaps, a terminal window of h sites
contains at least m particles only if the last m-1 gaps have sum
at most h-1. Under the uniform Catalan law its probability has
limsup at most

    binom(h+m-2,m-1) 4^(-(m-1)),

by deleting m-1 particles. This tends to zero for fixed h. Hence
the motion law converges, also for forward windows by stationarity
and time translation. In particular E[M_T-b] converges since
0<=M_T-b<T, and E[n-1-b] tends to two by the extension count.

It follows that H_(T,c)/C_c = E[c-1-b-(M_T-b)] has a limit. In (1)
the bound H_(T,c)<=C_(c+1) and exponential decay of A_(T,r)/4^r
allow passage to the limit after division by C_n. For r<=n/2
the Catalan ratio is O(4^(-r)), and the remaining exponential
tail beats the O(n^(3/2)) loss. The limit must be 1/P_T.
Thus again the limiting probability of each y is 4^(-r)/P_T.
Letting T increase gives the law 4^(-r)/P for any fixed interval
of motion, since the sets of allowed y increase to all basin rows.

In particular both limits have the same quantitative formula

    E[M_T-b] -> 2 - 1/P_T                 (T fixed).          (4)

For the basin mixtures use the extension identity
sum_(x in S_n)(B-b)=S_(n+1)-2S_n and part 1, so that E[B-b]
tends to two. The right side in (4) increases to 2-1/P. The
difference is O(1/sqrt(log T)), since every row of mass below
log_4 T has period below T and the omitted Catalan tail has this
bound. This identifies the order of the limits that a stronger
estimate on launches must control. A fixed window leaves the
strictly positive remainder 1/P_T even as the mass grows.
