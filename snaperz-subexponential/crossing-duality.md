# Crossing times evolve by the opposite Snaperz sweep

There is an exact correspondence between the first-passage times of an
inverse trajectory and the states of a forward trajectory. It gives a
polynomial-work particle retiming involution D and the canonical identity

    position_m(A^t R_n) = position_m(A^(n-m-t) R_n),
    1<=m<=n.                                                (1)

Each ordered mass unit has its own reflection center. The m=n case is
the known rightmost-particle/height symmetry. The all-particle statement
and the first-passage interpretation are the content of this detour;
existence of a reversing involution was already established.

The transformation preserves width and elapsed sweeps. It supplies an
exact event-time/state correspondence, not a subexponential period
algorithm or a reduction to a smaller return problem.

## 1. Monotone clocks from prefix masses

Let I=A^(-1), x_t=I^t x, and S_i(x)=sum_(j=0)^i x_j. Define

    Q_i(t)=t+1-S_i(x_t),   0<=i<n,
    Q_(-1)(t)=t+1.

These are sheared versions of the [parking heights](ring-parking.md).
They are ordered Q_(-1)>Q_0>=...>=Q_(n-1), with

    t+1-n <= Q_i(t) <= t-i,   Q_(n-1)(t)=t+1-n.             (2)

The inverse current identity gives, simultaneously for i<n-1,

    Q_i(t+1) = Q_i(t)+1       if Q_i(t)=Q_(i-1)(t);
               Q_(i-1)(t)    if Q_i(t)<Q_(i-1)(t)
                               and Q_i(t)=Q_(i+1)(t);
               Q_i(t)        otherwise.                    (3)

The final clock always advances by one. Indeed equality with the left
clock means x_i=0; equality with the right means x_(i+1)=0. Substituting
these conditions in the inverse flux formula proves (3). Every clock
is nondecreasing in time, even though the full configuration map is
not order-preserving in its initial data.

## 2. First-passage times form Catalan states

For k>=1 let

    T_i(k)=min{t>=0 : Q_i(t)>=k},   T_(-1)(k)=k-1.

The bounds (2) imply

    k+i <= T_i(k) <= k+n-1,
    T_(n-1)(k)=k+n-1.                                      (4)

The clocks are spatially ordered, so these times are nondecreasing in i.
Their differences

    Y_i(k)=T_i(k)-T_(i-1)(k)                               (5)

are nonnegative, sum to n, and have prefix masses at least i+1. Thus
Y(k) belongs to C_n.

### Exact crossing recurrence

Write a_i=T_i(k), b_i=T_i(k+1), and b_(-1)=k. Then

    b_i = a_i+1       if a_i=b_(i-1)-1;
          a_(i+1)+1   if a_i=b_(i-1);
          a_i         if a_i>b_(i-1),                      (6)

for i<n-1; the final time increases by one. No other case occurs.

Here is the local proof. At time a_i the i-th clock first reaches k.

- If a_i<b_(i-1), both that clock and its left neighbour equal k.
  Rule (3) advances it immediately to k+1. Spatial ordering forces
  b_(i-1)<=a_i+1, so a_i=b_(i-1)-1 and b_i=a_i+1.
- If a_i>b_(i-1), the left clock was already at least k+1 before
  time a_i. The first crossing cannot be a unit increment from equality
  at k-1; it must jump to the left clock. It therefore crosses k+1
  at the same time: b_i=a_i.
- If a_i=b_(i-1), the i-th clock reaches exactly k, while its left
  neighbour reaches at least k+1. It then stays at k until its right
  neighbour first reaches k, at a_(i+1). The next update jumps it to
  at least k+1, giving b_i=a_(i+1)+1.

Now compare (6) with a forward sweep of Y(k). Just before gate i,
the left occupancy is a_i-b_(i-1)+1. If it is zero, the proper prefix
mass stays unchanged; if one, it becomes the next prefix mass; if at
least two, it decreases by one. Accounting for the change of origin
from k-1 to k gives exactly (6). Consequently

    Y(k+1)=A Y(k).                                         (7)

Define D(x)=Y(1). Equations (5)--(7) give the first-passage formula

    T_i(k)=k-1+S_i(A^(k-1)D(x)).                           (8)

The long forward power in (8) must still be computed or supplied. The
formula does not conceal its cost.

## 3. A particle diagonal is an involution

Let r_m(x) be the position of mass unit m in increasing spatial order,
with m starting at one. Since S_i(Dx)=T_i(1),

    r_m(Dx)<=i
      iff T_i(1)>=m
      iff Q_i(m-1)<1
      iff S_i(I^(m-1)x)>=m.

Therefore

    r_m(Dx)=r_m(I^(m-1)x).                                (9)

This computes D from a diagonal of n consecutive particle snapshots,
using n-1 inverse sweeps and O(n^2) coordinate work, without traversing
a cycle. The output is Catalan by the first-passage proof.

Shifting the source once gives Q_(Ix)(t)=Q_x(t+1)-1, hence
T_(Ix),i(1)=T_x,i(2)-1. Equations (5) and (7) imply

    D I=A D,   equivalently I D=D A.                       (10)

These identities and (9) prove involutivity without assuming it:

    r_m(D^2 x)=r_m(I^(m-1)D x)
              =r_m(D A^(m-1)x)
              =r_m(I^(m-1)A^(m-1)x)=r_m(x).

Thus D^2=id and D is an explicit reversing bijection.

### Canonical particle reflection

The actual inverse ramp I^j R_n=(u_j,n-j,0...) has |u_j|=sum u_j=j.
It gives T_i(1)=i+1, so D(R_n)=O_n. Since O_n=A^(n-1)R_n, (9)--(10)
give (1) for every integer t. Equivalently, each prefix threshold word
satisfies

    [S_i(A^t R_n)>=m]=[S_i(A^(n-m-t)R_n)>=m].              (11)

The temporal shift depends on the mass threshold m, not on the spatial
cut i. This is stronger than a single reflection of the last coordinate.
It does not give a new period: the last particle already distinguishes
the unique retracted state and has the full canonical period.

### What is preserved on other cycles

More generally,

    r_m(A^s D x)=r_m(I^(s+m-1)x).                          (12)

D maps a cycle to a cycle of the same primitive length, preserving the
complete marginal distribution of every particle position. Therefore
it also preserves every prefix-mass marginal distribution and the
mean occupancy at every site. It need not preserve the whole cycle:

    x=(1,2,1,0,1,2,1,0),
    D x=(3,0,1,0,2,2,0,0)

lie on two disjoint three-cycles. Joint distributions need not agree;
the time shifts in (12) differ between particles.

## 4. Exact interval transformation with terminal parity

Taking m=n in (9) gives

    (Dx)_last=(I^(n-1)x)_last.                             (13)

Suppose z=I^T x is a supplied valid inverse interval, and V is its
terminal-one count over source times 0,...,T-1. Let

    B(x)=sum_(j=0)^(n-2) (I^j x)_last.

The corresponding forward interval goes from Dx to Dz, has duration T,
and has terminal-one count

    V_dual=V+B(z)-B(x).                                   (14)

This follows by shifting the observation interval by n-1 using
(10) and (13); the two short end windows telescope. It is valid even
when T<n-1 or T=0. B is obtained during the same retiming constructor.
For a complete cycle the correction vanishes, preserving both the
section count and its parity. Width one has B=0.

`transpose_interval` implements this conditional transformation. It
does not establish that the supplied endpoints are reachable in T
steps or discover a missing T or V. A caller must supply a valid
interval, just as with the parking-current endpoint identity.

## 5. Connection and computational scope

The elementary relation

    [Q_i(t)>=k]=[t>=T_i(k)]

is generalized-inverse duality for monotone integer paths. Threshold
kernels also underlie Siegmund's pathwise duality; see Sturm--Swart,
[Section 3.1](https://arxiv.org/pdf/1510.06284). Here monotonicity is in
time along one trajectory. We do not apply their monotone Markov-process
theorem to the Snaperz configuration map. The model-specific content is
that the inverse paths' crossing differences obey exactly the forward
Snaperz sweep, proved in (6)--(7).

The constructor uses exactly (n-1)^2 inverse gates. Equation (8) changes
a first-passage query into a forward-state query at time k-1, with
T_i(k) between k+i and k+n-1. This exchanges two descriptions of a
long computation; it does not shrink its asymptotic time parameter.
Likewise (14) preserves endpoint, elapsed time and parity but leaves
width and duration unchanged. A counting advance still needs a
reduction that closes on smaller or otherwise cheaper problems.

The implementation is `crossing_duality.py`. Its tests use literal
crossings, independent inverse gates, full small cycles, exact interval
counts and a disjoint-cycle witness. Reversibility is established prior
work; the result here makes its relation to crossing clocks explicit.

## 6. Independent audit

The [saved audit](results/crossing-duality.json) records constructor work,
independent verification work and six source hashes. Its checks include:

- Every Catalan source through width nine: 6917 states, 1084165 literal
  first-passage coordinates and 118558 complete level recurrences.
- 10266 supplied inverse intervals through width eight, with exact
  forward endpoints and terminal counts. Of these, 2486 require nonzero
  boundary corrections; the observed corrections range from -7 to 7.
- Every cycle on the 23713 Catalan states through width ten, including
  46 pairs of distinct dual cycles and all particle marginal profiles.
- Complete canonical orbits at widths 1,2,3,4,8,16,21,35,50: 643867
  literal sweeps and 29096329 particle-reflection checks. The byte
  histories, gate counts and periods are explicitly charged. This is
  verification, not an accelerated counter.
- A width-1000 product of the silent three-cycle (1210,3010,2200), with
  both source and dual periods checked directly. The readout computes
  all 1000 first crossings of level 10^120+173. Their minimality is
  independently checked at T_i-1 and T_i using the certified period.
  The retiming construction costs 999 inverse sweeps and 998001 gates;
  the period checks cost another 5994 gates. The example is noncanonical.

All nineteen tests in the combined suite pass, including seven dedicated tests:

```sh
python -m unittest test_crossing_duality test_common_reversal test_ring_parking
python crossing_duality_audit.py
```
