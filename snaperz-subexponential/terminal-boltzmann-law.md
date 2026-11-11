# Terminal laws: exact cancellation and a critical Catalan mixture

The polynomial cancellation observed in the
[terminal-window counts](terminal-window-counts.md) holds at **every**
horizon. Include the empty state, with constant terminal observation
zero. For every binary word w of length k there is an integer polynomial
Q_w of degree at most k such that

    sum_(n>=0) N_w(n) z^n = C(z) Q_w(z).                (1)

Thus the old correction P_w is exactly -1 for w=0^k and zero otherwise.
There are no exceptional positive widths. A path matching polynomial
gives Q_w directly from the inverse-cone suffix counts.

There is also a more substantial probabilistic consequence. The
stationary terminal process obtained as the fixed-window limit of a
uniform width-n Catalan state is exactly the following process:

    choose a finite Catalan state x with probability 4^(-|x|)/2;
    run its ordinary permutation orbit and observe its last coordinate.

The empty state has probability one half and gives the all-zero history.
Consequently the limiting law is concentrated on periodic histories,
is not ergodic, has zero entropy rate, and has no finite-order Markov
or finite-state homogeneous hidden Markov representation. Its periodic
components have unbounded primitive periods.

This concerns the **full Catalan ensemble**. It does not identify the
canonical cycle, imply convergence of finite-width period distributions,
or give a subexponential counter. The new compiler saves repeated cone
work but still has exponential worst-case cost in k.

## 1. A killed geometric walk and its survival function

Fix 0<r<1/2 and set

    z=r(1-r),  q=r/(1-r),  C(z)=1/(1-r).

Read occupancies a independently with probability (1-r)r^a. Their
right-to-left deficit walk has increment 1-a. Kill it on entering a
negative height. Its survival probability from h>=0 is

    f_r(h)=1-q^(h+2).                                  (2)

Indeed extend f_r to zero at negative heights. Direct finite geometric
summation verifies the harmonic equation

    sum_(a=0..h+1) (1-r)r^a f_r(h+1-a)=f_r(h).

The function is bounded and tends to one as h grows. Stop the walk
at a negative height or at height M>h. This exit occurs almost surely:
from the finite interval there is a uniformly positive chance of enough
successive upward steps to exit. The upward jump is at most one, so
bounded optional stopping gives

    f_r(h)=f_r(M) Pr_h(hit M before being killed).

Let M tend to infinity. A path killed at finite time has a finite
maximum; a surviving path cannot remain in any bounded interval.
This proves (2), rather than merely assuming that a harmonic function
equals the survival probability.

Conditioning on survival gives the Doob transition

    (1-r)r^a f_r(h+1-a)/f_r(h),  0<=a<=h+1.            (3)

The unconditioned drift is positive, so a surviving path tends to
infinity almost surely and has a last visit to each attained height.

## 2. Last exits produce independent Catalan blocks

Start the conditioned walk at height zero. Its segment up to the last
visit to zero is the reversal of a Catalan state x, possibly empty.
After that segment, the next occupancy is zero, taking the height to
one; the remaining path never goes below one.

For a specified x of width n, the probability of this event before
conditioning is

    z^n (1-r) f_r(0).

The Catalan segment has n cells and mass n, the separating zero has
probability 1-r, and the translated future has survival probability
f_r(0). Dividing by the conditioning probability gives

    Pr(x)=(1-r)z^n = z^n/C(z).                         (4)

These probabilities sum to one. The same argument for successive last
exits shows that the leftward stream consists of independent Catalan
blocks, each with law (4), separated by one zero:

    ... || x_2 || 0 || x_1 || 0 || x_0 || 0.

The rightmost displayed zero is a fixed boundary; the observed cell is
the one immediately before it.

Each separator is permanent under both ordinary and inverse sweeps.
For a Catalan block, its last coordinate is zero or one. The gate
against its extra zero is therefore idle, and the gate from that zero
to the following block is also idle. Internal block evolution remains
Catalan. Thus the entire terminal history at the marked boundary is
the history of x_0 alone. If x_0 is empty, the observed cell is the
preceding permanent zero and its history is constant zero.

This requires the **extra separator zero**. An ordinary trailing zero
inside a Catalan state need not be permanent.

Equation (4) is the Catalan Boltzmann distribution. It is invariant
under A because A is a permutation separately at every width. Therefore
forward chronological window probabilities equal reversed inverse
window probabilities, just as in the finite-width counting argument.

## 3. Every suffix weight is a polynomial

Let s be a valid ballot suffix of k cells, with mass m and deficit
h=k-m. Under (3), its probability is

    (1-r)^k r^m f_r(h)/f_r(0)
      = z^(k-h) D_h(z),                               (5)

where

    D_h(z) = ((1-r)^(h+2)-r^(h+2))/(1-2r)
           = sum_(j=0..floor((h+1)/2))
               (-1)^j binom(h+1-j,j) z^j.             (6)

These polynomials have D_0=1, D_1=1-z, and

    D_h=D_(h-1)-z D_(h-2),  h>=2.

They are the signed matching polynomials of paths with h+1 vertices:
the binomial coefficient counts j disjoint path edges. Thus the
geometric-walk calculation also has a direct path-matching connection.
The recurrence follows either by inspecting the first path edge or by
using that r and 1-r have sum one and product z.

Let a_(w,h) be the complete inverse-cone suffix counts from the previous
theorem, with observations reversed into chronological order. Summing
(5) gives the exact formula

    Q_w(z)=sum_(h=0..k) a_(w,h) z^(k-h) D_h(z).        (7)

Every exponent is nonnegative and every degree is at most k. On the
other hand, the permanent-separator argument identifies this same
probability with

    sum_n N_w(n) z^n / C(z).

Equality on 0<z<1/4 proves the power-series identity (1). In particular
all small-width correction terms are determined by the same polynomial;
they no longer need an independent construction.

The suffix transition itself can be written entirely in these
polynomials:

    Pr_z(a | h)=z^a D_(h+1-a)(z)/D_h(z).              (8)

Its normalization is the finite identity
sum_(a=0..h+1) z^a D_(h+1-a)=D_h. At z=1/4,
D_h=(h+2)/2^(h+1), recovering the previously proved critical kernel.

## 4. The critical mixture and the order of limits

At z=1/4 the Catalan series is finite, C(1/4)=2. Nonnegative dominated
convergence extends (1) and the Boltzmann interpretation to this point.
The earlier all-width theorem gives

    lim_(n->infinity) N_w(n)/C_n
      = Q_w(1/4)
      = sum_(x Catalan, including empty)
          4^(-|x|)/2 * [x has terminal word w].        (9)

This holds simultaneously for every finite word, so the limiting
stationary process is exactly the countable mixture in (9). Its sampled
state is finite almost surely; its ordinary orbit and terminal history
are therefore periodic. The singleton contributes probability 1/8 to
the constant-one history, while the empty state contributes probability
1/2 to the constant-zero history. Other states can contribute to those
same histories as well. Nonergodicity follows immediately.

The sampled width M has the exact tail

    Pr(M>m)=binom(2m+2,m+1)/4^(m+1).                  (10)

To verify (10), put b_m=binom(2m,m)/4^m. Then
b_m-b_(m+1)=C_m/(2*4^m), which telescopes. The central binomial
coefficient is at least the average of its row, so the tail in (10)
is at least 1/(2m+3). Hence E M is infinite. Sampling the whole critical Catalan state is **not** a
finite-expected-work replacement for the polynomial-work cone sampler.

Truncating this mixture at width m loses exactly the mass (10), giving
that bound on distributional error for any terminal observable of the
limiting process, including whole histories. This does not give the
error between a fixed large-width process and the limiting process.
Finite-window convergence alone does not permit swapping the limits
of width and observation horizon, or replacing a finite-width period
by the period of a sampled small state. No total-variation convergence
claim for those finite-width history laws is made.

## 5. Zero entropy and infinitely many periodic components

The critical limiting process has entropy rate zero. There is also a
quantitative bound. Its k-bit block entropy H_k, in bits, satisfies

    H_k <= min(k, 3 k^(2/3)+5).                        (11)

For a cutoff m, separate the event M<=m from its complement. There
are fewer than 4^(m+1) possible states below the cutoff. With tail
mass delta, the chain rule gives

    H_k <= 1+2(m+1)+delta*k.

The elementary bound b_j<=1/sqrt(j+1) follows by induction from
b_(j+1)/b_j=(2j+1)/(2j+2). Apply (10) and take m=ceil(k^(2/3))
to obtain (11). At a subcritical parameter, the state itself has finite
entropy, so the block entropies are even uniformly bounded in k.

Despite this zero entropy rate, the process has no finite-order Markov
law. For any proposed order r, it has positive mass on the constant-zero
history and positive probability of the word 0^r1. The latter follows
from the known canonical gap 2n-2 before O_n: take n large enough and
use that every finite state has positive Boltzmann weight. A finite-order
Markov chain would give a positive exit probability from context 0^r,
making the probability of remaining zero forever equal to zero. This
contradicts the constant-zero atom. The same argument applies at every
0<z<=1/4.

More generally, no finite-state, time-homogeneous hidden Markov model
has this exact law. A stationary finite hidden chain has finitely many
closed irreducible classes. The output from each such class is ergodic:
the long-run frequencies of every finite output word are fixed by the
class. If that output is almost surely periodic, those frequencies
determine one periodic orbit of words, with its uniform phase law.
Hence finitely many hidden classes can yield only finitely many
periodic ergodic components. The elementary finite-chain decomposition
is described in [Levin and Peres, *Markov Chains and Mixing Times*](https://pages.uoregon.edu/dlevin/MARKOV/mcmt2e.pdf).

Our law has infinitely many such components. A terminal word containing
a first-return gap g has primitive period at least g. The canonical
gap 2n-2 is unbounded, and the corresponding states all have positive
weight in (9). Thus the component periods are unbounded. A model with
a nonstationary hidden initialization but stationary output does not
escape: Cesaro averaging its hidden initial distributions yields a
stationary hidden initialization with the same finite output laws.

This is an obstruction to a fixed finite model of the **ensemble law**,
not to arbitrary counting algorithms or growing-state models. The
subsequent [correlation natural-boundary theorem](terminal-correlation-boundary.md)
also excludes finite signed linear representations and every finite
polynomial-coefficient recurrence in time for the ensemble correlation.
It uses positivity of the cycle spectral measures and unbounded
canonical root ramps. Neither theorem settles the main counting goal
or proves a recurrence obstruction for p_n as a function of width.

The missing canonical information is explicit even in the full-state
Boltzmann model. The root R_n has the easy probability z^n/C(z), but
its invariant orbit has total probability p_n z^n/C(z). The root's
conditional frequency on that orbit is 1/p_n. The unknown component
mass therefore still contains the desired period; the unconditional
root probability cannot be inverted to obtain it. The ensemble identity
does not supply that component mass or a canonical membership test.

## 6. An incremental inverse frontier

The [new compiler](terminal_boltzmann.py) constructs (7) without the
small-width tables or a separate full inverse triangle for every leaf.
Read the initial suffix from right to left. A temporal frontier stores
the carrier of each already initialized inverse-sweep layer. On adding
an occupancy a, pass it through the frontier using the inverse pair
gate. At each layer retain the left output as its new carrier and feed
the right output into the next layer. The last output initializes one
new layer and is exactly the newly exposed terminal observation.

This visits each node of the ballot-suffix tree once. For an unrestricted
horizon k it makes exactly

    sum_(j=1..k) C_(j+1) frontier extensions,
    sum_(j=1..k) (j-1) C_(j+1) inverse gates.

The old leaf-by-leaf cone construction alone used
k(k-1)C_(k+1)/2 gates, plus small-width enumeration. The new gate bound
is O(k C_(k+1)), versus O(k^2 C_(k+1)). Live frontier storage is O(k^2)
integer entries; the word/deficit tables and coefficient arithmetic
are charged separately. No subexponential construction follows.

A specified word can be pruned as each new bit is exposed. The output
polynomials still need richer information than their current scalar
value: Q_01=Q_10=z^2, but Q_010=z^2-z^3 and Q_100=z^3. Thus Q_w alone,
even as a complete polynomial and with the horizon known, cannot
determine both one-bit extensions. This explains why the cancellation
does not itself close a one-polynomial recursion.

Seven tests compare the frontier with full cones, the direct polynomial
formula with the previous all-width constructor, the geometric kernel
with exact rational identities, target pruning, permanent separators,
tail probabilities, and explicit resource caps. The
[independent audit](terminal_boltzmann_audit.py) and
[saved results](results/terminal-boltzmann-law.json) additionally check:

* All 22,506 word-count queries on the complete domains through width
  ten, including the empty state: 23,714 states, 213,426 forward sweeps,
  and 1,831,734 gates. Truncated Boltzmann mixtures at two parameters
  are enclosed using their exact missing mass.
* The infinite-forest law through suffix length eight at r=1/5,1/3,1/2,
  using a separate Catalan-block recursion, not the Doob kernel. A
  sufficiently long last block is counted by the previous ballot
  generating function; a shorter block exposes a zero and recursively
  requests the preceding block. This verifies 20,748 suffix cases with
  29,169 cached forest queries and 157,086 split checks.
* The canonical gap 2n-2 at every width 2--64, using 4,032 inverse
  sweeps and 170,688 gates. These are gap controls, not full period
  computations.

At horizon ten the new all-word constructor uses 708,888 inverse gates
and 2,502 coefficient updates. The old constructor used 2,645,370 cone
gates plus 471,258 small-width gates. New frontier extensions number
82,498, whereas the old constructor generated 58,786 suffixes and
6,917 small states; these are different construction units, not a
universal runtime ratio. The new live frontier has at most 55 integer
entries, in addition to the accumulated word and polynomial tables.

For the gap-nine word 1000000001, pruning uses 3,536 gates and 431
frontier attempts. The all-zero word still uses 387,074 gates: pruning
does not remove the exponential worst case. The three-periodic prefix
1101101101 has just one accepted suffix and takes 108 gates. This last
case suggests a possible structural continuation using the known sharp
three-periodic witness family. The subsequent
[three-periodic window theorem](terminal-three-windows.md) now proves
the unique frontier at every horizon and supplies closed polynomials,
endpoint families, and uniqueness of the extremizers. The general
arbitrary-word compiler retains its exponential worst case.

    python -m unittest test_terminal_boltzmann -v
    python terminal_boltzmann_audit.py
