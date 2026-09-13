# Cap cancellation and the exact non-growing boundary transition

Written proof, 14 September 2026. This proves the equal-size conjecture
from ledger section 35 in a larger class than the canonical stream. It
does not prove that the canonical front remains nonempty for all widths.
The argument is not formalized in Lean.

## 1. Streams, inverse gates, and the canonical width extension

Write the inverse pair gate as J(a,b)=(d,a'):

    a=0:         d=0,   a'=b;
    a>0, b=0:   d=1,   a'=a-1;
    a>0, b>0:   d=a+1, a'=b-1.

In every case d+a'=a+b. For an infinite nonnegative stream c, define
F(c)=d by starting a_0=c_0 and applying

    (d_t,a_(t+1))=J(a_t,c_(t+1)),   t>=0.

For finite Catalan states, F denotes the corresponding left-to-right
inverse sweep, retaining the last carry. Thus F=overleftarrow(A)^(-1).

The canonical carrier streams are c^(0)=111... and c^(m+1)=F(c^(m)).
To check the connection to the ledger's transducer, reverse the universal
word U_(m+1)=A^(-1)(U_m,1). A spatial scan starts with carrier 1 and
at each old cell a and incoming carrier c emits the new cell and carrier

    (c,0) if a=0;
    (a-1,1) if a>0,c=0;
    (c-1,a+1) otherwise.

The outgoing carrier is appended to form W_(m+1). The extra cell starts
with the first parent carrier, and at successive times sees the remaining
parent carriers. Reading its output down the column is exactly F above.
This also fixes the time shift: a positive parent preperiod contributes
mu-1 common output symbols before the old periodic driver begins.

## 2. The admissible class and its cap

Assume c is ultimately periodic with mean-one cycle, its mass potential

    H_c(t)=sum_(j<t) c_j - t

is nonnegative, and H_c(t)=0 infinitely often. Use its minimal lasso

    c = u || C C C ...,
    mu=|u|, rho=|C|, h=sum(u)-mu.

Then h>=0 and h=-min_(0<=j<=rho) sum_(i<j)(C_i-1). In particular h<rho.
The completed cap is K=u 0^h, a Catalan state of size n=mu+h=sum(u).
The cap is empty exactly when mu=0. The initial stream 111... is admissible.

**Preservation.** The stream F(c) is admissible. Conservation gives

    H_d(t)=H_c(t+1)+1-a_t.

If a_t=0, the right side is at least one and emitting zero leaves a
nonnegative next height. Emitting one leaves height unchanged. Emitting
a_t+1 raises the height by a_t. Thus all output heights are nonnegative.

At any positive parent contact r, the displayed identity implies
a_(r-1) is either 0 or 1. In the latter case d has a contact at r-1.
In the former case its height there is one; the next output is zero,
so d has a contact at r. Infinitely many parent contacts therefore give
infinitely many output contacts.

For ultimate periodicity, pair the carry with the periodic driver's phase.
At a positive driver symbol b the new carry is either b or b-1. Hence
one driver lap maps all initial carries into at most two values. A carry
cycle has one or two laps, and repetition is reached within three laps.
Conservation makes the output cycle mean one. This proves preservation
and makes exact lasso construction finite.

## 3. Output observability and the preperiod convention

An output stream cannot end in infinitely many ones: every emitted one
requires a zero input and decreases the nonnegative carry by one.
Consequently every output position has a later output different from one.

If d_t,...,d_(t+ell-1) are ones and d_(t+ell)!=1, reversing the gate gives

    a_t = ell + (0 if d_(t+ell)=0 else d_(t+ell)-1).

The input is then recovered by

    c_0=a_0,
    c_(t+1)=a_(t+1)     if d_t=0;
               0       if d_t=1;
               a_(t+1)+1 if d_t>=2.

If d is periodic from mu', the reconstructed input is periodic from
mu'+1. Minimality therefore gives mu'>=max(mu-1,0). In particular the
child's transient contains the mu-1 common outputs when mu>0.

This also justifies using carrier preperiods for the full finite-width
transducer. The output determines the last cell's present value by the
formula above and reconstructs the incoming carrier stream. Repeating
this argument toward the left determines all cells. A periodic output
tail thus forces the full state trajectory to be periodic from that same
time, while periodic full states plainly force periodic output. Their
minimal periods and preperiods agree. This is an observability argument,
not a claim that this inverse reconstruction is a fast counting algorithm.

## 4. Recovering the cap transition without a large simulation

Let mu>0. Scan the parent's transient u: the first mu-1 outputs form v,
and a is the carry entering the periodic driver C. Write the child
preperiod as mu'=mu-1+lambda and its remaining transient output as w,
so |w|=lambda. By the previous section its cap is

    K'=v w 0^h'.

Completing the old transient with h zeros instead of the actual periodic
driver drains the carry one unit at a time. Since the finite inverse
sweep preserves Catalan states, its final coordinate is at most one;
therefore a<=h+1. With r=h-a+1>=0 we obtain

    F(K)=v 1^a 0^r.

Conservation during the transient gives sum(v)=n-a. Since cap size equals
the mass of its transient, we have the exact size-change identity

    n'-n = sum(w)-a.                         (* outer cap mass *)

This identity supplies the hypothesis of the next elementary lemma.

## 5. Emission-threshold lemma

Start the inverse-gate stream with any integer carry a>=0, process any
finite nonnegative input word, and let w be its output. Put b=sum(w).
Then

    b<a  =>  w=1^|w| and |w|=b<a;
    b=a  =>  |w|>=a and w=1^a 0^(|w|-a).

**Proof.** Until the first positive input or exhaustion of the initial
carry, the output is one and the carry decreases by one. Suppose a
positive input arrives after j<a such zero inputs. The next emitted
value is a-j+1, so total emission immediately becomes j+(a-j+1)=a+1.
Subsequent nonnegative outputs cannot lower it.

If total emission is at most a, this event cannot occur. Either the word
ends during the initial drain, yielding exactly 1^|w| with |w|<a, or the
first a outputs are all ones. In the latter case any remaining outputs
must all be zero to keep the total at most a. This includes a=0. QED.

No periodicity, canonical reachability, period bound, or special block
language is used in this lemma.

## 6. Cancellation theorem and its stronger shrinking form

**Theorem.** For any admissible parent stream with mu>0:

    n'=n  =>  K'=F(K).

More generally, if n'<=n, then

    K'=pi^(n-n') F(K),

where pi deletes the rightmost Dyck peak. In these transitions the deleted
peaks are precisely a suffix of the terminal run of ones in v 1^a 0^r.

**Proof.** If n'=n, (*) gives sum(w)=a. The threshold lemma gives
w=1^a 0^(lambda-a). Also h'=n-mu'=h+1-lambda. Combining the zero tails
gives K'=v 1^a 0^(h+1-a)=F(K).

If n'<n, put b=sum(w)<a. The lemma gives w=1^b and lambda=b. Thus
h'=(n-a+b)-(mu-1+b)=h-a+1=r, so

    K'=v 1^b 0^r,    F(K)=v 1^a 0^r.

Deleting a-b=n-n' rightmost peaks transforms the second word into the
first. QED. Empty child caps are allowed.

## 7. Which synchronization events can avoid growth?

Let z be the number of initial zeros in the parent cycle C. Then

    n'<=n  iff  lambda<=z.

Thus non-growing transitions synchronize during the driver's initial
zero run. Growth requires continuing past that run.

For the forward implication, the threshold lemma forces all first a
inputs to be zero if the drain finishes. While further outputs remain
zero, the carry remains zero before each such step. The only possible
positive input in w is therefore its very last one, which would load
carry c from zero. This cannot be a first synchronization event: every
periodic predecessor producing carry c at positive input c must also
have had carry zero. The walk would already have synchronized one step
earlier. Output observability makes synchronization of the output and
of the carry/driver-phase pair equivalent. Hence all lambda inputs are
zero, and lambda<=z. The reverse implication follows by draining along
zeros: total emission is min(a,lambda)<=a.

This characterizes the non-growing surgery using actual synchronization,
without a fixed bulk-period assumption. It does not determine lambda
from the cap alone or prove a permanent contact.

## Verification scope

`test_transposed_caps.py` checks the threshold lemma on all words of
length at most six over {0,1,2,3}, with initial carries 0 through 8.
It also checks 2,799 admissible small lassos, including both growing and
shrinking transitions, using literal Dyck-peak deletion as a separate
check. Full finite-width state orbits and the existing inverse sweep
implementation independently validate the carrier conventions.

`cap_audit.py` reconstructs the canonical streams through width 250,000.
The observed onsets and positive front agree with the supplied ledger.
Those computations support the implementation; the all-width cancellation
statement follows from the proof above, not from extrapolating that run.
