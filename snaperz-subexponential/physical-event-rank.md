# Whole-cell first-event relations also require exponential rank

**Theorem.** For r>=1, k>=6r+1, and n>=6k+13r+20, the exact first-event
relation

    J_n(x,y)=[y=A_n^tau(x) x],
    tau(x)=min{t>=1:(A_n^t x)_last=1},

has separated linear rank at least **2^r** across the cut after
`2k+2r+9` aligned physical cells, over every field. Every cross input
and output is Catalan with chi=eta=0, and every input has first event
**exactly k**. Supplying the delay k does not remove the bound.

For every n>=81, use r=floor((n-32)/49), k=6r+2, and padding to obtain
rank at least 2^r. For k>=15 every input also lies exactly in the known
sixteen-zero section. Complete erodibility is not asserted.

This excludes universal exact low-bond matrix-product first-event
relations in the natural whole-cell order, including position-dependent
matrices and signed weights. Ambiguous nondeterministic one-way pair
recognizers also need at least 2^r states at the cut. It extends the
[whole-cell power theorem](physical-power-rank.md) to a stopping-event
interface; it does not infer a scalar clock lower bound. Indeed, every
target in the construction has fibre clock **q=2k**.

## 1. Embed the powered relation without changing its physical cut

The [guard and timer theorem](first-deletion-obstruction.md) applies to
every Catalan z of width m, including shielded z. Define

    Z_k(z)=(k+3,0^(k+1)) || z || (0) || R_(k+1).

Its width is m+2k+4, its first terminal-one event is exactly k, and
its full before-deletion endpoint is

    E_k(A^k z)=(3,1^k,0) || A^k z || (0) || 1^(k+1).       (1)

The input and output left contexts both have k+2 physical cells. Their
right contexts are also fixed and equal in physical length. Thus a
whole-cell relation cut in the inner state shifts by exactly k+2.

Write the whole-cell inverse-power family as

    x_sigma=P_sigma || Q,
    I^k x_sigma=U || V_sigma,
    c=|P_sigma|=|U|=k+2r+7.

Here Q,U are fixed and both signature-indexed families are distinct.
Apply Z_k to the forward-power inputs `U||V_sigma`. Their event outputs
are E_k(x_sigma). Use the aligned pair prefixes

    row sigma: ((k+3,0^(k+1))||U,  (3,1^k,0)||P_sigma),

and suffixes

    column tau: (V_tau||(0)||R_(k+1),  Q||(0)||1^(k+1)).

Each cross input is the genuine input Z_k(I^k x_tau), and each cross
output is the genuine endpoint E_k(x_sigma). Both are Catalan and have
both colors zero. By (1) the coefficient is one precisely when
sigma=tau. This gives an identity submatrix of size 2^r at cut
k+2+c=2k+2r+9. The outer width is at least

    (4k+13r+16)+2k+4=6k+13r+20.

As in the power theorem, linear rank and accepting-path splicing give
the two representation bounds. No behavior outside the promised domain
is used. Removing the known final one translates the relation to the
actual post-deletion endpoint without changing the internal cut.

For k>=15 the initial guard has a head at least eighteen and at least
sixteen following zeros. Removing those zeros and subtracting sixteen
from the head leaves a Catalan residual. The existing guard theorem
certifies that this is exactly the sixteen-zero return section, without
any additional width or long-time constructor. This restriction still
does not establish c=0 or a canonical-origin promise.

## 2. Why the scalar fibre clocks remain simple

In fact, for every Catalan z and k>=1,

    q(E_k(z))=2k.                                         (2)

The target ends in a maximal run of k+1 ones. Its balanced prefix is

    u=(3,1^k,0)||z||(0).

For 0<=j<=k, the inverse sweep acts as

    I^j u=(3+j,1^(k-j),0^(j+1)) || I^j z || (0).           (3)

The left guard always ends in zero, so its inverse boundary with z is
inert. The final gate between z and the extra zero is inert because a
Catalan terminal cell is zero or one. The guard's displayed evolution
then follows by one inverse sweep. This proves (3) by induction.

In particular, u has terminal zero at every required time j=0,...,k-1.
The [exact minimum-clock criterion](scalar-fibre-polynomial.md) with
L=k+1 gives (2). Thus endpoint-relation complexity and scalar fibre-clock
complexity remain separate even in whole-cell coordinates. The full
fibre cardinality, including all possible earlier inputs, is 2k; this
is not merely the supplied k-step delay of one constructed input.

## 3. Audit and scope

[physical_event_rank.py](physical_event_rank.py) composes the explicit
physical power constructor with the existing guard. The
[audit](results/physical-event-rank.json) checks every signature and
cross pair through r=8, a padded family, and a minimum-delay family.
Every first event is independently replayed, so the verifier does not
assume the supplied time. The minimum-clock test checks every output,
with its prefix inverse sweeps charged separately. The tests also
verify (2) against independent full forward endpoint fibres for small
arbitrary inner Catalan states.

```sh
python physical_event_rank.py results/physical-event-rank.json
python -m unittest test_physical_event_rank
```

The universal whole-cell relation escape is now closed for both powers
and first events. An erodible-only whole-cell rank bound remains open,
as do canonical-only representations, nonlinear implicit evaluators,
different variable groupings, nonlinear contractions, and scalar aggregates.
The later [layout-independent extension](layout-independent-rank.md)
rules out every ordering and every binary tree of paired whole cells
for this universal exact endpoint interface. It still does not supply
erodible-only or scalar hardness. The subsequent
[bit-layout theorem](bit-layout-rank.md) extends this to individual
positional-binary input/output variables and bounds explicit universal
interfaces in every binary contraction order of a tensor network.
Conditional simplification and different encodings remain open. These
particular event clocks are linear in width and can be evaluated in
polynomial time. No exponential canonical period or counting-time
lower bound follows.
