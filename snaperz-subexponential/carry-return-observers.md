# Global observations on separate bit histories

A period may be exponentially long and one bare bit history may have
exponentially many different short factors, while this method still
counts in polynomial time. The example below is a circuit of counters.
For the packed Snaperz orbit the required growth bound remains open.

## A bounded number of terms even for a large observer

Let a tick of a Boolean computation on \(N\) bits consist of \(m\)
ordered gates. Gate \(j\) reads and rewrites a fixed tuple of at most
\(b\) distinct sites, leaving the rest alone. The gates may erase
information. Let \(h\) be an extra observation immediately before a
gate. Its update
\[
             h'=F_{j,u}(h)
\]
can depend on the input tuple \(u\) of this gate. Suppose each such
map has indegree at most \(D\). Only forward evaluation is needed.
For each gate \(j\) and each tape site \(i\), keep the following binary
histories, one for each observed key.
\[
      C_{j,i,h,u,v}(t)=[\text{observation }h,\ \text{gate input }u,\
                         \text{bit at }i\text{ equal to }v].
\]
All fields refer to the instant before this gate in tick \(t\). If
the gate reads \(i\), the bit \(v\) must agree with the corresponding
entry of \(u\).

Let \(S\) be the number of keys on the trace. Write \(Z\) for the
largest number of distinct length-\(k\) factors divided by \(k\)
over all histories and lengths. With \(b,D\) fixed, the
[observer learner](carry_return_observers.py) constructs a trace of
length \(T\) in polynomial bit work in \(N,m,S,Z,\log(T+2)\) and
the cost of handling one observation and gate. It returns the final
configuration and stores a separate grammar for each binary word.
For a periodic initial pair of tape and observation, the same statement
holds for finding the first return, measuring \(S,Z\) on one period
and replacing \(T\) by that period. As usual, keep descriptions and
gate evaluation uniformly affordable. The actual number of observation
values is allowed to be much smaller than the size of their formal
domain.

Two tests suffice, besides checking the first offered tick literally.

* At fixed gate, observation and inputs, equate the sums over \(v\) at
  sites \(i\) and \(i+1\). These equations use at most four terms.
* At each gate, aggregate the outgoing records by
  \((i,h',v')\), where \(v'\) is the post-gate bit. Equate each sum to
  the incoming sum at the next gate for the same site, observation and
  bit. From the last gate to the first, shift the latter sum one tick
  forward. The incoming side has at most \(2^b\) terms. The outgoing
  side has at most \(D2^b\). Indeed, for each \(u\) the old observation
  has at most \(D\) possibilities and the old bit is determined by
  \(u\) inside the gate or \(v'\) outside.

Assume the preceding gate correct, including at a tick boundary.
The second tests give exactly one active record per site, with its
correct bit and observation. The first tests force a common input tuple.
Its entries agree with the sites read by the gate since every generated
key has consistent fields. This forces the entire gate. By induction the
first failed equation, charging a shifted comparison to its later tick,
finds the first wrong tick. Use the [sum algorithm](carry-return-linear.md)
and only equations touched by known keys. Absent keys stand for zero,
including those for previously unseen observations. There is no need to
synchronize the histories into a word of observations.

The remaining analysis is the [sparse indicator argument](carry-return-patterns.md#discovery-and-termination).
A new key is learned on its first literal hit with a compressed prefix
of zeros. In a periodic trace, the active first-gate records of tick zero
recognize the initial configuration. Intersecting prefix matches in
their histories therefore finds the first return. Doubling reads fewer
than four periods, increasing factor counts by at most \(k-1\) for the
boundary-crossing windows. For a finite trace the trace routine stops
at the prescribed length and makes no periodicity assumption.

## Specializing to Snaperz

Use \(N=2n\) and the [Fredkin gates](facilitated-sweep.md) of the
ordinary sweep. Any integer weights \(w_i\) give the observation
\(h=\sum_i w_i x_i\) of the instantaneous bit tape \(x\), optionally
reduced modulo a positive integer. Its change at gate \(j\) is
\[
        (x'_{j+1}-x_{j+1})(w_{j+1}-w_{j+2}).
\]
Thus \(D=1\), and each equation has at most 16 terms, even if the
weights encode an entire selected set of bits using powers of two.
The observation repeats on return to the root. The input bit at
\(2n-2\) of the half-period tick gives the pulse bit for even periods.
This uses a single lookup among the first-gate keys with this site.

~~~python
from carry_return_observers import Weighted

n = 6
counter = Weighted(range(2*n), modulus=3)
print(counter.packed())
~~~

For \(s=o(n)\) sampled bits there are at most \(O(n^2 2^s)\) keys.
The same subexponential key bound holds with an arbitrary modulus
of size \(\exp(o(n))\). In either case it suffices to bound \(Z\)
subexponentially for some uniformly available observation. If a
favorable subset of size \(o(n)\) exists but is unknown, enumerate
subsets by increasing size and dovetail the counters. The favorable
subset has index \(\exp(o(n))\). The [tests](test_carry_return_observers.py)
compare against ordinary packed counts and against gate-by-gate traces
including erasing gates, and inject both individual bit errors and
coordinated changes of observation.

## A control with exponential period and polynomial cost

Take \(m\) counters \(c_i\) advancing by one modulo distinct primes
\(q_i\) between \(m\) and \(m^2\), for large \(m\). Such primes
can be found by a polynomial search. Indeed the largest binomial
coefficient of order \(2r\) is at least \(2^{2r}/(2r+1)\), and a
prime \(\ell\) contributes at most \(2r\) to it. In the factorial
valuation formula each power of \(\ell\) up to \(2r\) contributes
at most one to the exponent. Hence \((2r)^{\pi(2r)}\) bounds this
binomial coefficient above. Taking \(r=\lfloor m^2/2\rfloor\)
gives more than \(2m\) primes up to \(m^2\) for sufficiently large
\(m\).

A selector \(s\) advances by one modulo \(m\), and the tape includes
an output bit \(B=[c_s=0]\). Initially all counters and the selector
are zero and \(B=1\). The period is \(p=m\prod_i q_i\). A fixed
circuit of bounded gates on \(N=\Theta(m\log m)\) bits suffices.
Update each binary counter separately by comparison and increment
with reusable scratch bits cleared afterwards. Advance the selector,
clear \(B\), then visit each \(i\) and set \(B\) if the new selector
equals \(i\) and its new counter is zero. Comparisons, binary carries
and resets use bounded gates and polynomially many steps. All scratch
bits are clear at the tick boundary.

The uncoloured word of \(B\) alone has exponential factor ratio.
Take windows of length \(k=m\max_i q_i\) at starts divisible by
\(m\). The positions of residue \(i\) in a window show the zero
test of counter \(i\) at least \(q_i\) times at stride \(m\).
Since \(m\) is invertible modulo \(q_i\), the window recovers every
counter phase. The starts give \(\prod_i q_i\) distinct windows
before discarding at most \(k\) wrapping ones. The ratio is
\(\exp(\Omega(N))\).

Use as observation the **starting selector** throughout one tick,
advancing it on the final gate. This is a permutation and stays
synchronized with the selector at tick boundaries. On ticks of one
fixed starting selector, each tape bit at any fixed gate depends on
at most one starting counter. This holds for the old output, the
partially computed new output, every counter and its scratch space.
A gate tuple together with one arbitrary remote bit therefore depends
on at most \(b+1\) starting counters once the observation is fixed.
Every indicator has period dividing
\(m\prod_{i\in I}q_i\) for some \(|I|\le b+1\), a polynomial
bound. The number of keys is polynomial as well. This gives
polynomial counting for this circuit despite the long lap and
exponentially complex output. The example concerns the general
circuit criterion and supplies no such decomposition of the Snaperz
dynamics.

## General wired observations

There is a useful sufficient condition without a single observation
transported through all gates. Unroll the gates of one tick into an
acyclic Boolean circuit, naming each wire value separately. Cover its
wires by a family of bags. Store one indicator for each observed
assignment to each bag. Suppose the following comparisons are available.

* Each gate, including inputs and outputs, is contained in some bag.
* A connected graph of within-tick comparisons equates projections
  onto shared wires. For each wire, the bags carrying it are connected
  by comparisons retaining it.
* Across adjacent ticks equate projections from output wires to their
  corresponding next inputs, with every input linked at least once.

Assume each projection has at most a fixed number of preimages among
possible bag records. Forgetting a bounded number of Boolean wires
suffices. A correct prior tick forces unit count on every receiving
bag. Connectivity propagates this to all bags. The selected records
therefore agree on each wire, and every gate is correct because
generated records come from genuine frames. The inputs are forced by
the temporal links, so the circuit has exactly the prescribed run.
The graph may have cycles. The same sparse learner and complexity
argument apply if literal record generation and construction of the
comparisons have polynomial cost. A path of intermediate bags, each
replacing one wire by another, can thus change a large sample without
ever summing over the entire sample in a test. The additional indicator
histories of the intermediate bags must also be charged.
