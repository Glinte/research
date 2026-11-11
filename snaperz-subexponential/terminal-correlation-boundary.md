# A natural boundary for the terminal autocorrelation

Fix 0<z<=1/4. Sample a finite Catalan state x with probability
z^|x|/C(z), including the empty state, and set B_t to its terminal bit
after t ordinary sweeps. The [Catalan Boltzmann theorem](terminal-boltzmann-law.md)
identifies this stationary process with the terminal window law already
constructed by inverse cones. At z=1/4 it is the uniform-large-width
window limit. Define

    c_t(z) = E_z[B_0 B_t],
    F_z(s) = sum_(t>=0) c_t(z) s^t.

**Theorem.** For every such z, the unit circle is a natural boundary
of F_z: there is no analytic continuation across any point of it.
Consequently c_t(z) satisfies no nontrivial finite linear recurrence
with polynomial coefficients in t, even if the recurrence need hold
only for sufficiently large t. In particular F_z is neither rational,
algebraic, nor D-finite in s.

This is an exact obstruction for the full ensemble correlation, allowing
signed or complex recurrence coefficients and arbitrary finite order
and degree. It is not a statement about recurrences in the width n for
p_n, nor about the complexity of computing that period. At every fixed
width, and at every finite width cutoff, the correlation generating
function is rational. No width/time interchange is used here.

The proof connects the finite permutation cycles to Fourier analysis
and the singularity test for non-holonomic sequences. It uses neither
experimental period growth nor an exponential lower bound on p_n.

## 1. A positive pure-point spectral measure

On an ordinary cycle Q of width n and length p, write its terminal
word as w_0,...,w_(p-1), and let

    hat(w)_j = (1/p) sum_(a=0..p-1) w_a exp(-2 pi i j a/p).

The total sampling probability of Q is pi_Q=p z^n/C(z), and the phase
conditional on Q is uniform. Finite Fourier inversion gives

    (1/p) sum_a w_a w_(a+t)
      = sum_j |hat(w)_j|^2 exp(2 pi i j t/p).

Thus, on the unit circle, the finite positive measure

    mu_z = sum_Q pi_Q sum_j |hat(w)_j|^2 delta_(exp(2 pi i j/p))

satisfies

    c_t(z) = integral lambda^t d mu_z(lambda),
    F_z(s) = integral 1/(1-s lambda) d mu_z(lambda), |s|<1.    (1)

All weights are nonnegative. Parseval gives total mass c_0(z)=z:
terminal-one states of width n are in bijection with C_(n-1), by
deleting their last one. Consequently the sum and the integral in
(1) converge absolutely in the open unit disk. The empty state adds
no spectral mass. Every nonzero Fourier weight of every finite cycle
survives in mu_z; other cycles cannot cancel it.

## 2. The supported root orders are unbounded

The canonical root at width n has terminal history beginning with
n-1 zeroes followed by one. This is the explicit expansion
R_n -> ... -> (1,...,1), not a period computation. Its terminal word
therefore has primitive period at least n.

The primitive period of a finite periodic word is the least common
multiple of the orders of its nonzero Fourier frequencies. If all
orders occurring anywhere in mu_z were bounded by K, every canonical
terminal word would have period dividing lcm(1,...,K). The arbitrarily
long initial zero runs contradict this. Hence the supported orders
are unbounded.

There is also an arithmetic constraint on each supported order q.
For W(X)=sum_a w_a X^a, with integer coefficients, either W vanishes
at every primitive q-th root or it vanishes at none. Indeed any such
root has the same irreducible cyclotomic minimal polynomial Phi_q
over Q. Therefore when one primitive q-th root occurs in mu_z, every
primitive q-th root occurs with positive weight. The weights need not
be equal. Irreducibility and positivity, rather than equality of
weights, are what the argument needs.

The same argument applies to any probability mixture of the canonical
cycles alone, provided every width has positive weight and the phase
within each cycle is uniform. No foreign cycles are needed to force
unbounded frequency orders. This is a statement about that aggregate
law; constructing its phase averages still requires information about
the individual unknown canonical cycles.

## 3. Unbounded complete primitive classes are dense

Here is an elementary density proof, including the number-theoretic
estimate. For a fixed interval 0<=a<b<=1, inclusion-exclusion gives

    #{a q<j<=b q : gcd(j,q)=1}
      = (b-a) phi(q) + E,        |E|<=2^omega(q).          (2)

The product formula for phi gives phi(q)>=sqrt(q/2). To check this,
each prime-power factor of phi(q)^2/q is at least one except for the
single factor from 2^1, which equals 1/2. Also

    2^omega(q) <= 64 q^(1/4):

there are only six primes below 16, and for every larger prime
2<=p^(1/4). Hence 2^omega(q)/phi(q) tends to zero. Equation (2) is
positive for all sufficiently large q, for any fixed nonempty arc.

Section 2 supplies arbitrarily large supported orders and their entire
primitive classes. Their union, and therefore the atom set of mu_z,
is dense in the unit circle.

## 4. Every atom forces a radial singularity

For any atom lambda_0 of mu_z, dominated convergence in (1) gives

    lim_(r up to 1) (1-r) F_z(r conjugate(lambda_0))
       = mu_z({lambda_0}) > 0.                            (3)

Indeed the integrand (1-r)/(1-r conjugate(lambda_0) lambda) has
absolute value at most one, tends to one at lambda_0, and tends to
zero at every other lambda. Thus F_z is unbounded on a radius ending
at conjugate(lambda_0). The singularities are dense, so analytic
continuation through any boundary point is impossible.

These are radial singularities; the argument does not call them
isolated meromorphic poles in the presence of accumulating atoms.
It proves a natural boundary directly. Subtracting the mean term
z^2/(1-s) gives the centered covariance generating function and leaves
the same natural boundary, since only the frequency-one contribution
changes.

## 5. What recurrence classes this excludes

A power series satisfying a linear differential equation with
polynomial coefficients can be continued along paths avoiding the
finitely many zeros of its leading coefficient. A natural boundary
therefore excludes D-finiteness. Polynomial-coefficient recurrences
in t are equivalent to D-finiteness of the ordinary generating
function; allowing a finite exceptional prefix adds only a polynomial.
These standard facts, and the singularity method, are described in
[Flajolet, Gerhold and Salvy, Theorem 1 and introduction (2005)](https://algo.inria.fr/flajolet/Publications/FlGeSa05.pdf).

Explicitly, there are no complex polynomials P_0,...,P_d, not all zero,
such that for every sufficiently large t,

    sum_(j=0..d) P_j(t) c_(t+j)(z) = 0.                    (4)

This includes constant-coefficient recurrences and signed finite
linear transfers. A finite weighted-automaton realization of every
terminal window probability would also imply a rational correlation:
for t>=1 it gives alpha M_1 (M_0+M_1)^(t-1) M_1 beta. Thus even allowing
negative or complex weights does not repair the earlier finite-HMM
proposal for this ensemble.

The result does not exclude nonlinear or divide-and-conquer formulas,
growing representations, approximation, or algorithms targeting p_n
directly. In particular it does not prove that p_n itself is not
P-recursive in n. The parameter z=0 is excluded: its correlation is
identically zero. The original subexponential counting goal is open.

## 6. Explicit nonsingular observation minors without a period oracle

There is a useful finite certificate behind the spectral statement.
Let T_m=(c_|i-j|(z))_(0<=i,j<m), the Gram matrix of B_0,...,B_(m-1).
Use only the first m distinct canonical phases at width m. They each
have sampling weight z^m/C(z). If b_t is the root terminal sequence,
their observation matrix is

    H_(i,j)=b_(i+j), 0<=i,j<m.

Since b_0,...,b_(m-2)=0 and b_(m-1)=1, H is antitriangular with
antidiagonal one. Therefore det H=(-1)^(m(m-1)/2), and

    T_m >= (z^m/C(z)) H^*H > 0.                           (5)

All finite sets of consecutive terminal observables are linearly
independent in L^2 of the mixture. This statement concerns actual
random-variable observations, not the rank of an arbitrary one-sided
scalar recurrence's Toeplitz matrix.

Reversing the columns of H gives a unit lower triangular Toeplitz
matrix with binary coefficients a_0=1,a_1,...,a_(m-1). Its inverse
coefficients obey u_0=1 and u_k=-sum_(j=1..k) a_j u_(k-j). Induction
gives |u_k|<=2^(k-1) for k>=1, so both the row and column norm of the
inverse are at most 2^(m-1). Consequently

    lambda_min(T_m) >= z^m / (C(z) 4^(m-1)).               (6)

At criticality this is 1/(8*16^(m-1)). This conservative bound is
strictly positive at every size. Constructing H needs only 2m-2
literal root sweeps, or 2(m-1)^2 gates; it never requests p_m.

## 7. Exact finite controls and scope

[terminal_correlation.py](terminal_correlation.py) computes the spectrum
of a supplied explicit binary cycle word using rational arithmetic.
For its autocorrelation counts r_t=sum_a w_a w_(a+t), the mass on
primitive order q is

    (1/p^2) sum_(t=0..p-1) r_t Ramanujan_q(t),
    Ramanujan_q(t)=sum_(d divides gcd(q,t)) d mobius(q/d).

Cyclotomic division independently verifies precisely which masses
vanish. The implementation also constructs the finite ramp certificate
and the correlation polynomials using the existing inverse-cone
compiler. The latter retains its exponential worst-case construction;
the former costs quadratic gates. Supplied words, literal cycle
construction, pair counts, and polynomial operations are charged.

Seven tests exhaust short binary spectra, verify all small physical
correlations, and compare exact Gram matrices with (6). Finite spectra
illustrate the theorem; the unbounded-order and density proofs above
establish the natural boundary for every z, rather than extrapolating
it from a list of observed periods.

The [independent audit](terminal_correlation_audit.py), with
[saved results](results/terminal-correlation-boundary.json), includes:

* All 827 cycles on the 23,714 Catalan states through width ten,
  including empty. Their literal construction uses 23,714 sweeps and
  203,526 gates. Their spectra agree with an independent residue-energy
  constructor. They exhibit 93 supported root orders and 4,460 distinct
  frequencies; the largest circular angular gap is 1/381 of a turn.
* 110 comparisons of the correlation polynomials with complete
  finite-width counts. The inverse-cone compiler uses 708,888 gates;
  the cycle spectral calculations use 242,636 pair contributions and
  598,777 polynomial coefficient updates, separately charged.
* Canonical cycles through width 24, explicitly constructed in 9,250
  sweeps and 177,684 gates, with independent spectral controls. Their
  histories are supplied to the spectrum calculation, not obtained
  from an uncharged period or Fourier oracle.
* Root observation certificates through width 64, constructed in
  4,032 sweeps and 170,688 gates, with the same literal physical costs
  paid separately for verification. No full periods are queried here.
* Thirty exact Gram-matrix checks at three rational parameters,
  thirty finite-mixture enclosures, and 4,096 inclusion-exclusion
  checks for the primitive-root density lemma.

All 21 tests pass when combined with the Boltzmann and three-periodic
window suites. The finite checks verify the implementation and proof
ingredients; they do not prove infinite density or a natural boundary.

    python -m unittest test_terminal_correlation
    python terminal_correlation_audit.py
