# Contact episodes and the extinction boundary

The canonical permanent-front conjecture remains open. This note proves
that a fixed strict interior contact cannot protect the canonical cap
forever, and identifies the exact bulk condition for one-step extinction.
It does not rule out a changing set of contacts or a fixed cap contact
that repeatedly reaches the cap's right endpoint.

Use the admissible infinite streams and inverse sweep F defined in
[the cap-cancellation proof](cap_cancellation.md). The canonical stream at
width m is c^(m)=F^m(1,1,...). A contact at k means that the first k symbols
form a Catalan state. Write F_k for the finite opposite inverse sweep.

## 1. A contact's forward and backward boundary rules

Suppose c=P||q has a contact after the k-cell Catalan prefix P. In the
streaming inverse sweep, after processing the first k-1 gates the current
prefix is F_k(P). Its last coordinate a is either 0 or 1. Moreover q_0>=1,
since c is admissible and the potential is zero at the cut.

If a=0, the boundary gate J(0,q_0)=(0,q_0) preserves the cut. Thus

    pref_k F(c) = F_k(P).

If a=1, the boundary gate emits 2 and the first k output symbols have mass
k+1. The contact disappears. These alternatives are independent of the
rest of the tail.

Conversely, suppose an output stream d=F(c) has a Catalan prefix P with
P_(k-1)=0. The zero output forces the carry just before that boundary gate
to be zero. Reverse the preceding k-1 gates, beginning with this zero
carry. They uniquely reconstruct

    pref_k c = F_k^(-1)(P),

which is Catalan. Therefore a newly appearing contact must have last
coordinate 1. This backward statement does not assume that c previously
had a contact.

## 2. Exact finite lifetime of a canonical contact episode — proved

A contact episode at k is a maximal consecutive interval of widths on
which k is a contact of the actual infinite carrier. At its initial width
s, the prefix P ends in 1: either s=0 and P=E_k, or the backward boundary
rule applies to a newly appearing contact.

Let

    tau(P) = min {t>=1 : (F_k^t P)_(k-1)=1}.

This minimum exists. The finite sweep is a permutation, so its cycle
returns to P, which itself ends in 1. If p(P) is that cycle's period,

    1 <= tau(P) <= p(P) <= Catalan(k).

The forward boundary rule now gives the exact episode:

    contact at s, s+1, ..., s+tau(P)-1;
    no contact at s+tau(P).

Throughout the episode the prefix is F_k^t(P). At the first loss its mass
is exactly k+1.

Consequently, for every fixed k>=1 and every M, there is an m>=M at which
k is not a canonical carrier contact. No fixed positive carrier contact
is eventually permanent. Equivalently, no canonical contact prefix can
belong to a finite F_k-cycle whose terminal coordinate is always zero.

This is an all-width theorem; it does not assume a bound on the bulk
period. It makes no assertion that the front itself ever disappears.

## 3. What this says about cap contacts

Write K=u 0^h, with |u|=mu and |K|=n. A strict interior cap contact k<n
must lie before mu: for mu<=k<n the cap's potential is n-k>0. Therefore
every strict interior cap contact is a contact of the actual carrier.

It follows that a fixed k cannot be a cap contact with n_m>k for all
sufficiently large m. More precisely, if k is a cap contact at every
sufficiently large width, then

    n_m = k infinitely often.

Otherwise it would eventually be a fixed strict interior carrier contact,
contradicting section 2. The case n_m=k is essential: the completed cap's
endpoint need not be an actual carrier contact.

For example, permanently retaining the cap contact 128 would require
the cap to return to size 128 infinitely often. A proof that this contact
remains forever deep inside a cap of size roughly 4,000 is impossible.
The reported common contacts through width 2,000,000 are finite evidence
and are consistent with this theorem.

The recovered 46-cell factor is an interior block, not the entire
canonical prefix. Its zero-terminal cycle therefore does not contradict
section 2. But protection that requires a fixed contact at each side of
that block forever cannot follow merely from the block's own cycle.

## 4. A two-lap test for decreasing the front — proved

For a normalized parent lasso u||C^infinity with mu>0, let a be the carry
after scanning the transient prefix. Let M_C be the carry map obtained by
scanning one complete period of the driver C.

The first positive driver symbol b maps every carry into {b-1,b}; later
maps cannot increase image size. Thus M_C has image size at most two.
Its periodic points are exactly the a satisfying M_C^2(a)=a.

By future-output observability, established in the cap-cancellation proof,
the emitted stream is periodic immediately upon entering C if and only
if the entering carry is already periodic. Hence

    lambda = 0  <=>  M_C^2(a)=a.

Using mu'=mu-1+lambda, the front decreases exactly under this condition;
when it decreases, it decreases by exactly one. Otherwise mu'>=mu.

In particular the exact extinction condition is

    mu=1 and M_C^2(u_0)=u_0.

This test uses only two laps of the actual bulk and the entering carry;
it does not expand the child's transient trajectory.

## 5. The shape of an extinction candidate — proved

When mu=1, write u=(k). Then h=k-1, the cap is R_k, and k<=rho because
h<rho. Let r be the final positive symbol of C, followed by z zeros, and
put q=r-z. The potential just before r is 1-q. Since the minimum cycle
potential is -(k-1), we have q<=k.

After any lap, the carry lies in

    {max(q-1,0), max(q,0)}.

If q<k, carry k cannot be periodic, so extinction is impossible. If z=0,
q=k would make the last cycle symbol equal the one-symbol prefix k,
contradicting minimality of the parent lasso. Thus extinction requires

    mu=1,  K=R_k,  k<=rho,  z>=1,  r-z=k,

and, in addition, the two-lap test. Equivalently, the last positive symbol
must follow a global minimum of the cycle potential. This necessary
geometric condition alone is not sufficient: for

    u=(2), C=(1,0,1,3,0),

both M_C(2) and M_C^2(2) equal 1, so the front survives despite r-z=2.

This specifies the joint cap/bulk configurations a positivity invariant
must exclude. It is a reduction of the proof obligation, not its solution.

## 6. Coherent bulk evolution alone does not ensure permanence

Start from the purely periodic admissible stream with primitive cycle

    (1,1,1,3,0,0,1,1).

Under repeated F, without ever replacing the tail, its minimal spatial
period stays 8 for the following 107 steps. Its preperiod is zero at
steps 0 and 1, positive at every step 2 through 106, and zero again at
step 107. At step 106 the lasso is

    (2) || (0,2,1,1,0,4,0,0)^infinity.

One sweep gives the purely periodic cycle

    (1,2,2,0,1,0,1,1).

The entering carry 2 is fixed by the parent driver lap. This is a finite
counterexample to permanence for general coherent power-of-two-period
streams. Its initial stream is not the canonical all-ones stream.

## 7. A concrete positive target: the three-cell barrier

More generally, fix b>=1. Because mu can decrease only by one, the
following condition proves mu_m>=b for every m>=M:

1. mu_M>=b;
2. whenever a canonical state at m>=M has mu_m=b, its entering carry a
   satisfies M_C^2(a)!=a.

This follows by induction: a state above the barrier cannot cross it in
one step, and a state on the barrier cannot decrease under condition 2.

Take M=436 and b=3. Initialization is verified by the independently
reconstructed lasso. The remaining infinite statement concerns only
canonical states with three transient symbols. It is stronger than
nonemptiness, and is not proved here.

A particularly simple sufficient check uses the last positive driver
symbol r and its following z zeros. Put q=r-z as above. If

    a not in {max(q-1,0), max(q,0)},

then a is outside the entire image of M_C and cannot be periodic. Thus
the front cannot decrease. This condition works at the two three-cell
canonical states found from width 436 through 5,000:

| Width | Transient | Entering a | Periodic carry envelope |
| --- | --- | --- | --- |
| 436 | (1,2,2) | 1 | {2,3} |
| 437 | (2,2,2) | 1 | {3,4} |

This is a check of two states, not a classification of all future boundary
states. A useful next lemma would classify the reachable triples and
rooted bulk phases at mu=3 and prove the two-lap mismatch there. It must
remain valid if the bulk period doubles.

[Round 56's boundary normal form](boundary_ancestry.md) now classifies
decreasing caps when C[-1]=h+1 and M_C(h)=M_C(h+1)=h+1: at mu=3 only
the root cap can decrease. Both displayed states lie in that sector and
have non-root caps. Canonical closure at future boundary visits is still
unproved; exact same-bulk root-cap counterexamples have noncanonical seeds.

## 8. Reproduction and remaining target

`contact_obstruction.py` audits the contact rules against canonical
streams, enumerates finite Catalan cycles, records the coherent reentry,
and computes a concrete contact-loss prediction. From the saved width
250,000 carrier, its 56-cell prefix first reaches terminal coordinate 1
after 116,776 finite sweeps. The actual carrier contact at 56 therefore
first disappears at width 366,776, regardless of future bulk changes.

The checker and [focused tests](test_contact_obstruction.py) distinguish
these statements from the unproved permanent-front target. The next
positive proof needs either a changing contact certificate or a canonical
invariant excluding section 5's extinction configurations. The boundary
classification in section 7 is a more specific sufficient target.
