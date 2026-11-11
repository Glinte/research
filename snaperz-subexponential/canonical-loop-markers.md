# Canonical loop markers and a one-completion counter

The general loop marker belongs to a Catalan monoid, but canonical loop
markers are much more restricted. They vanish at every phase except
possibly the last n-1 phases before the root returns. The exceptions,
their erasure-clock excesses, and the one-point completion-cycle case
have exact descriptions.

This is a structural refinement and a concrete early exit for the exact
counter. Constructing the root completion is still charged. No
subexponential time bound follows.

## 1. Any prime visit kills all proper markers

For a Catalan state x and h ordinary sweeps, let M_(x,h)(k) be the remaining
width of G^h(x[:k]), for each initially balanced prefix length k, including
zero. The prefix-coupling lemma says this eroding state is the prefix of
A^h x of that remaining width.

Suppose the ordinary orbit visits a prime state, meaning a state with no
proper nonempty balanced prefix. Every initially proper marker must have
emptied by the next prime visit: its width never increases, so it cannot
be the full width there. Therefore over one ordinary period p,

    M_(x,p)(k)=0 for all balanced k<n.                    (1)

Only the full marker can survive. If the cycle is erodible, its remaining
width is less than n and the loop map squares to zero. If the cycle is
silent, the full marker stays at n and the loop map is idempotent. These
are the two cases of the prime-state dichotomy. This applies to every
phase of any cycle containing a prime, not only to the canonical orbit.

After indexing the b positive balanced lengths, the map has form
(0,0,...,0,j), with 0<=j<=b. In the erodible case j<b. This does not bound
the deletion times carried by a weighted profile.

## 2. The last terminal-one phase is explicit

Fix n>=2. Write R=R_n, p=p_n, x_t=A^t R for 0<=t<p, and h=H(R).
The previously proved root-erasure bound is h<=p. Put

    s=p-n+1.

Then x_s is the last terminal-one state before the root returns.

Here is a direct inverse-sweep proof. Define U_0 empty and
U_(j+1)=A_(j+1)^(-1)(U_j||1). For 0<=j<=n-1,

    A_n^(-j) R = U_j || (n-j) || 0^(n-j-1).              (2)

To pass from j to j+1, the rightmost active inverse gate changes
(n-j,0) to (1,n-j-1); the remaining leading inverse gates produce
U_(j+1). This proves (2) inductively. The inverse states have distinct
rightmost occupied positions j, so p>=n. At j=n-1 the last coordinate
is one. At 0<=j<n-1 it is zero. Thus s is indeed the last section visit,
and the following n-1 sweeps contribute no terminal visits.

Constructing and comparing these at most n inverse-tail states costs
O(n^2) coordinate and local-gate work. This does not require p.

## 3. Exact canonical loop map and erasure excess

Every proper marker vanishes over a lap by (1). The full marker satisfies

    G^p(x_t) = empty,                 0<=t<s,
    G^p(x_t) = G^t(R),                s<=t<p.              (3)

For the first case, a terminal-one state occurs after phase t and before
the next root. The full eroder has therefore lost at least one cell by
that root visit. Any surviving marker would be a proper balanced prefix
of R, which is impossible. For t>=s there is no terminal-one state in
the next p-t sweeps. No deletion occurs, so G^(p-t)(x_t)=R. Applying
another t eroding steps proves the second case.

The same argument gives clock information:

    H(x_t) <= p-t,                    0<=t<s,
    H(x_t) = p-t+h,                   s<=t<p.              (4)

Consequently, with

    e=max(0,h-s)=max(0,h-p+n-1),

the nonzero canonical loop maps occur at exactly the e phases
s,s+1,...,h-1. In particular e<=n-1, independent of p. Equivalently,

    H(x_t)>p  iff  s<=t<h,
    sum_(t=0)^(p-1) max(H(x_t)-p,0) = e(e+1)/2.           (5)

The excess clocks at those phases are e,e-1,...,1. At every phase,
H(x_t)<=p+n-1. If e>0 the maximum is exactly p+e; if e=0 only the bound
H(x_t)<=p follows. It would be incorrect to assert equality in that case.

Thus a large catalogue of abstract loop marker shapes is not the main
canonical difficulty. The ordinary clock and the ordered deletion times
remain to be constructed. Formula (3) uses an already known period;
it is not an independent way to discover that period.

## 4. Exactly when one completion determines the answer

Let B(x)=A^H(x)x be the completion map. Its canonical directed cycle has
winding one by the earlier synchronization theorem. It is a single
fixed point if and only if

    p-h <= n-1.                                         (6)

To prove this, a fixed point must have H(x)=p. For phases t<s, (4)
permits this only at t=0 with h=p. For phases t>=s, (4) makes H(x_t)=p
equivalent to t=h. If h=p the root is fixed; otherwise such a phase
exists exactly when s<=h<p. Conversely those states are fixed. In every
case satisfying (6), the fixed point is B(R).

There is a useful test that does not need p. Construct one exact weighted
root completion, obtaining its clock h, endpoint z=B(R), and positive-time
terminal count v through that interval. Compare z with A^(-j)R for
0<=j<=n-1. If a match occurs, then

    p=h+j,        v_n=v.                                (7)

Indeed h+j is a positive ordinary return time, so a positive multiple of
p. Since h<=p and j<=n-1<p, it is less than 2p and therefore equals p.
The remaining j sweeps lie in the silent final segment proved in (2),
so they add no terminal visits. Hence the ordinary period and section
parity, and thus the physical pulse count, are already known.

The match occurs exactly in the one-point completion-cycle case (6).
If it fails, use the already computed endpoint as the anchor for the
general completion-cycle counter. Its successful seed is reused, not
recomputed. At n=1 the answer and exceptional parity are handled directly.

This early exit saves the otherwise redundant full completion lap in
the one-point case. Its root-code and endpoint-assembly costs remain.
When (6) fails, the only new cost is the bounded inverse-tail test.
