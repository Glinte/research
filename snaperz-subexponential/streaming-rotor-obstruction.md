# A reusable stateless rotor controller cannot create nonlinear input features

Data-dependent routing inside a rotor network does not by itself give a
reusable Boolean or sweep-query processor. If each query injects an
encoded token vector, drains all tokens, and retains the switch bits,
then a stateless additive readout must respect **every additive relation
between input codes**. Arbitrary internal feedback, graph size, signed
internal-edge observables, and telescoping memory corrections do not
remove this restriction.

Three consequences are proved below.

* With a fixed affine or separable dual-rail input code, AND cannot be
  correct on every two-query stream. This is an impossibility of reuse,
  not a size lower bound or a claim that one-shot AND is impossible.
* A sweep-query processor whose input code is a sum of arbitrary
  prefix-aware pair features cannot correctly report even coordinate 11
  after every query on all four-query streams of canonical inputs, at
  every width 16q,16q+1,16q+2. No autonomous-clock assumption is needed.
* Arbitrary time-dependent affine input codes escape the short identical-
  code witness, but encoding H independent AND queries still needs at
  least H bits of aggregate-input distinguishability. With N switches,
  at most N input sites, and at most 2^N total injected tokens, a necessary
  condition is H<=N(N+1). Thus this universal compiler cannot cover
  H=2^n independent queries using exp(o(n)) switches.

These are universal-query interfaces. A closed simulation restricted to
one canonical Snaperz trajectory need not implement them. No exponential
growth of p_n or unrestricted counting lower bound is asserted.

## 1. Interface and exact order independence

Fix a finite directed graph of binary alternating switches and absorbing
exits, with an initial rotor memory independent of the query stream.
Each logical input x has a nonnegative integer injection vector E(x),
possibly including fixed clock tokens or complementary reservoirs.
For each query, route all its tokens to exits before accepting the next
query. Retain every rotor bit; there are no external resets or rewrites.
The graph may contain arbitrary internal feedback and conditional paths.
Only the executions being compared need to halt.

**Lemma.** Two completed query streams with equal total injection vectors
have identical total use of every directed port, identical exit counts,
and identical final rotor memory.

**Proof.** Regard all tokens of a stream as available initially, but
choose the legal routing order that delays later frames. At each vertex,
the initial bit defines a fixed alternating stack of outgoing ports.
Consider two complete legal executions with the same initial tokens and
rotor bits, and let v_i be the number of firings at vertex i in the second.
If the first execution is about to exceed v at any vertex for the first
time, it has fired that vertex i exactly v_i times and every other vertex
at most its v_j times. Every incoming stack prefix therefore contributes
at most as many tokens to i as in the second execution. The available
tokens at i are at most its final token count in the second execution,
which is zero. The next firing is impossible. Thus the first firing vector
is at most v; reversing the argument gives equality. Port counts and
final bits are determined by these common stack-prefix lengths. QED.

The argument also works for fixed routing stacks more general than binary
alternation. It does not assume an acyclic graph, recurrent memory,
bounded invocation length, or any particular schedule of internal steps.
An externally programmed change of routing rules is outside the model.

## 2. The input-feature theorem, including relaxed markers

Suppose a fixed rational linear combination W of port-use counts reports
a stateless logical function f(x) on each query. Allow the more general
identity

    f(x_j) = W(traffic_j) + F(r_(j+1))-F(r_j),             (1)

where F is any fixed function of the entire boundary memory. The desired
f(x_j) is independent of earlier queries. A finite set of admitted inputs
may contain only canonical states; every sequence over that set is allowed.

If two words u and v have equal injection totals, the lemma gives the
same total port traffic and final memory. Summing (1) therefore gives

    sum_(x in u) f(x) = sum_(x in v) f(x).                (2)

Arbitrary nonlinear F does not help: both its initial and final values
are identical in the two runs. Internal edge readout also does not help:
the lemma fixes the whole edge-use vector, not just absorbing totals.

For a finite admitted alphabet, write the integer matrix whose columns
are E(x). If (1) holds on all finite words, every integer relation between
these columns annihilates the corresponding f-values. Rational row-space
duality gives

    f(x) = lambda dot E(x)                               (3)

for some rational lambda, when f is rational-valued. To see this without
an assumption on signs, split any integer kernel vector into its positive
and negative parts and apply (2); rational kernel vectors can be cleared
of denominators. Equation (3) is a necessary condition, not a sufficient
construction theorem for nonnegative token outputs.

For comparisons restricted to equal word lengths, append a constant one
to the input code; the conclusion is an affine function of E. Fixed
per-frame clock inputs already cancel in all equal-length witnesses below.
If E is affine in the logical bits, f must be affine in those bits. If
E is a sum of arbitrary functions on certain scopes, f must lie in their
linear span. Retained rotor memory cannot make a stateless reusable
processor compute a new interaction absent from its input features.

## 3. Two-query witnesses and positive controls

For AND, compare

    u=((0,0),(1,1)),           v=((0,1),(1,0)).

Every affine code, and every code E(a,b)=C+L(a)+R(b), gives the same
aggregate injections on u and v. The desired output totals are one and
zero. Hence no graph implements both two-query streams correctly under
(1), irrespective of its size. Boolean dual rails and fixed clock tokens
are included. The argument can follow any common warm-up prefix.

A one-shot AND is possible. Use a switch whose even port wastes a token
and whose odd port signals one, starting even. Inject a+b tokens. For
a,b in {0,1}, the signal count is floor((a+b)/2)=ab. To use a constant
two-token dual-rail code, send 2-a-b extra tokens to a separate waste
switch. Reusing this graph without a reset makes u output (0,1), while
v also outputs (0,1), failing its second query. This is precisely the
history dependence that a stateless interface forbids.

The rotor is still a valid carry accumulator. If r is its bit and k is
the incoming count, its signal output obeys

    signal = k/2 + (r_before-r_after)/2.

Removing the memory correction exposes the linear input function k/2,
not AND. An affine function such as a can be reported indefinitely by
direct routing. AND can also be reported if the input encoding already
contains ab as a separate feature; that encoder has performed the missing
nonlinear computation and must be implemented and charged.

For the positive Snaperz pair gate, compare input streams

    ((1,0),(2,1)),            ((1,1),(2,0)).

Every separately encoded occupancy has the same aggregate code, even
with arbitrary one-hot tables. Their updated left occupancies sum to two
and three. A reusable stateless pair-query component therefore fails
within two queries at maximum admitted pair mass three.

## 4. Canonical-only full-sweep inputs with much richer codes

Let x_t=A_n^t(1^n), for n=16q+r, q>=1 and r in {0,1,2}. Use the two
four-query words whose inputs are the states at times

    u: 71,177,203,379;          v: 103,169,247,347.        (4)

The [integral cube certificate](pair-charge-clock-obstruction.md) says
that these words have identical signed marginals for every one or two
augmented cells (x_i,s_i), where s_i is prefix mass. Consequently they
have equal injection totals for every nonnegative code of the form

    E(x)=C+sum_i E_i(x_i,s_i)+sum_(i<j) E_ij(x_i,s_i,x_j,s_j).

The component functions may be arbitrary, vector-valued, and have signed
entries as long as each complete admitted E(x) is nonnegative. They may
depend on width, and the graph may be arbitrarily large.

But the updated coordinate with zero-based index 11 has values

    u: (1,1,0,3), total 5;     v: (3,2,3,1), total 9.     (5)

The sixteen-cell block lift holds through time 435, so both the input
identity and these successor values hold at every stated width. All
individual queries are actual canonical states. Equations (2), (4), and
(5) contradict correctness for both streams, even with signed internal
readout and arbitrary telescoping memory corrections.

The queried states are presented in arbitrary order; the words in (4)
are **not** claimed to be successive canonical sweeps. Thus this rules
out a reusable canonical-state query service, not every closed canonical
simulator. This distinction is essential to the remaining research target.

Randomizing a fixed graph, encoding, or initial memory independently of
the input stream does not give success probability above one half on
both complete witness words. Couple the same initial randomness: the
outputs coincide sample by sample, while the required totals differ.
Fresh external random rewrites or time-varying codes are different models.

## 5. Time-dependent codes have an information requirement

Suppose frame t has its own affine code E_t(a_t,b_t), and a fixed graph
must compute the total sum_t a_t b_t for all two H-bit strings a,b.
Let the total nonnegative injection vector be

    U(a,b)=u_0+P a+Q b.

By the lemma the full aggregate edge traffic and final memory depend only
on U. Here the final readout may even be an arbitrary function of those
results, rather than a fixed linear observable. It must not separately
recompute the answer from the original bit strings or their ordered trace.

**Injection lemma.** The map a -> U(a,0) must be injective. Otherwise two
distinct a,a' give equal injections for every common b. Select b supported
on one coordinate where a and a' differ. The desired inner products
differ, contradicting the identical network results.

If there are m input sites and the aggregate input count at site i is at
most T_i on every admitted word, this proves

    2^H <= product_i (T_i+1).                             (6)

If total injections are at most T, the sharper count of nonnegative
vectors gives 2^H <= binomial(T+m,m). In particular, with m<=N and
T<=2^N, (6) implies H<=N(N+1). With only a per-frame bound 2^N, use
T<=H*2^N instead to obtain

    H <= N (N + log_2 H + 1).                            (7)

Both require N=Omega(sqrt(H)) as H grows. For H=2^n this is exponential
in n, without any hypothesis on the actual Snaperz period. Very large
token multiplicities can evade a small-graph conclusion only by paying
the corresponding input bit capacity. A fixed phase clock with reused
codes has the stronger short-word obstruction in section 3 whenever a
phase occurs twice and those two inputs can be chosen independently.

## 6. Research consequence

Do not repair the rotor construction by composing indefinitely reusable,
stateless Boolean or sweep-query modules through affine or pair-feature
token inputs. Internally data-dependent routing and relaxed markers do
not rescue that interface. A surviving construction must use genuinely
history-dependent joint state, exploit restrictions of the single
canonical execution, supply richer input features through a charged
mechanism, or use a different nonabelian model. The recurrent-flow readout
theorem remains valid if such a faithful closed simulator can be built.
